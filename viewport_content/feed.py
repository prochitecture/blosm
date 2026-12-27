"""A single validated envelope atomically binds the body, validators and last check."""
import json
import os
from pathlib import Path
import tempfile
import time

from ..downloads import Request
from ..map_overlay.cache import validators
from .model import LIMIT, CHANNELS, enabled, parse

URL = 'https://prochitecture.com/blosm/news/v1/feed.json'
DAY = 86400
STATE = 'news-state.json'
CACHE = 'news-v1.cache'


def writable(path):
    """Atomic replacement needs a writable directory and replaceable files."""
    if path is None:
        return False
    try:
        path.mkdir(exist_ok=True)
        for target in (path/STATE,path/CACHE):
            if target.exists() and (not target.is_file() or not os.access(target,os.W_OK)):
                return False
        with tempfile.TemporaryFile(dir=path):
            return True
    except OSError:
        return False


def atomic(path, content):
    path.parent.mkdir(parents=True,exist_ok=True)
    f = tempfile.NamedTemporaryFile(dir=path.parent,delete=False)
    temp = Path(f.name)
    try:
        with f:
            f.write(content)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


class Feed:
    def __init__(self, path, legacy=None):
        self.path = path
        self.read, self.dismissed = [],[]
        self.checked = self.retry = self.failures = 0
        self.feed,self.body,self.headers = None,b'',{}
        self.owner = None
        self.status = ''
        self.revision = 0
        # Seed missing files independently. Never replace an existing data
        # directory cache or remove files used by older Blender installations.
        def source(name):
            return legacy/name if legacy and not (path/name).exists() else path/name

        try:
            state_path = source(STATE)
            with state_path.open('rb') as f:
                state = json.load(f)
            for attr in ('read','dismissed'):
                values = state[attr]
                if isinstance(values,list):
                    ids = [s for s in values if isinstance(s,str) and len(s)<=100]
                    setattr(self,attr,ids[-256:] if attr=='read' else ids)
            if state_path!=path/STATE:
                self.save_state()
        except (OSError,ValueError,TypeError,KeyError,RecursionError):
            pass
        try:
            cache_path = source(CACHE)
            with cache_path.open('rb') as f:
                info = json.loads(f.readline(8192))
                body = f.read(LIMIT+1)
            checked = float(info['checked'])
            headers = validators(info['headers'])
            self.feed = parse(body)
            self.headers,self.body = headers,body
            self.checked = checked if 0<checked<=time.time() else 0
            if cache_path!=path/CACHE:
                self.save_feed(self.checked,info['headers'],body)
        except (OSError,TypeError,ValueError,KeyError,AttributeError,RecursionError,OverflowError):
            pass

    def save_state(self):
        atomic(self.path/STATE,json.dumps(dict(read=self.read,dismissed=self.dismissed)).encode())

    def save_feed(self,checked,fields,body):
        info = json.dumps(dict(checked=checked,headers=fields)).encode()
        atomic(self.path/CACHE,info+b'\n'+body)

    def mark(self, ids, dismiss=False):
        items = self.dismissed if dismiss else self.read
        new = [key for key in ids if key not in items]
        if not new:
            return
        items.extend(new)
        if dismiss:
            self.revision += 1
        else:
            # Read history is recent. Dismissals last for the lifetime of the ID.
            del items[:-256]
        try:
            self.save_state()
        except OSError:
            pass

    def refresh(self, queue, prefs, online, manual=False, now=None):
        now = time.time() if now is None else now
        if not online or self.owner is not None:
            return False
        if not manual and (not any(enabled(prefs,k) for k in CHANNELS)
                or now<self.retry or (self.feed and now<self.checked+DAY)):
            return False
        headers = {'User-Agent':'Blosm/News (+https://prochitecture.com/)',
                   'Cache-Control':'max-age=0','Accept':'application/json'}
        if self.body and (self.path/CACHE).is_file():
            headers.update(self.headers)
        request = Request(URL,headers,decode_gzip=True,timeout=12.,max_bytes=LIMIT,retry=False)
        if queue.offer(('feed',self.revision),request,
                       lambda response,error:self.finish(queue,response,error),2):
            self.manual = manual
            self.owner = queue
            self.status = 'Checking for updates…'
            return True
        return False

    def cancel(self, queue):
        if self.owner is queue:
            queue.retain('feed')
            self.owner = None
            self.status = ''

    def finish(self, queue, response, error):
        if self.owner is not queue:
            return
        self.owner = None
        try:
            if error or response.status not in (200,304):
                raise ValueError()
            stale = response.status==304
            body = self.body if stale else response.body
            data = self.feed if stale and self.feed else parse(body)
            if not body:
                raise ValueError()
            checked = time.time()
            fields = dict(response.headers)
            if stale:
                for k,v in (('ETag','If-None-Match'),('Last-Modified','If-Modified-Since')):
                    if v in self.headers:
                        fields.setdefault(k,self.headers[v])
            self.save_feed(checked,fields,body)
            self.headers,self.body,self.feed = validators(fields),body,data
            self.checked,self.retry,self.failures = checked,0,0
            self.status = 'Update check complete'
            self.revision += 1
        except Exception:
            self.failures += 1
            self.retry = time.time()+min(DAY,300*2**min(8,self.failures-1))
            self.status = 'Could not refresh news. Try again later'
