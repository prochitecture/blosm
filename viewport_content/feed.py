"""A single validated envelope atomically binds the body, validators and last check."""
import json
from pathlib import Path
import tempfile
import time

from ..downloads import Request
from ..map_overlay.cache import validators
from .model import LIMIT, CHANNELS, enabled, parse

URL = 'https://prochitecture.com/blosm/news/v1/feed.json'
DAY = 86400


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
    def __init__(self, path):
        self.path = path
        self.read, self.dismissed = [],[]
        self.checked = self.retry = self.failures = 0
        self.feed,self.body,self.headers = None,b'',{}
        self.owner = None
        self.status = ''
        self.revision = 0
        try:
            with (path/'news-state.json').open('rb') as f:
                state = json.loads(f.read(256<<10))
            for attr in ('read','dismissed'):
                values = state[attr]
                if isinstance(values,list):
                    setattr(self,attr,[s for s in values if isinstance(s,str) and len(s)<=100][-256:])
        except (OSError,ValueError,TypeError,KeyError,RecursionError):
            pass
        try:
            with (path/'news-v1.cache').open('rb') as f:
                info = json.loads(f.readline(8192))
                body = f.read(LIMIT+1)
            checked = float(info['checked'])
            headers = validators(info['headers'])
            self.feed = parse(body)
            self.headers,self.body = headers,body
            self.checked = checked if 0<checked<=time.time() else 0
        except (OSError,TypeError,ValueError,KeyError,AttributeError,RecursionError,OverflowError):
            pass

    def mark(self, ids, dismiss=False):
        items = self.dismissed if dismiss else self.read
        new = [key for key in ids if key not in items]
        if not new:
            return
        items.extend(new)
        del items[:-256]
        if dismiss:
            self.revision += 1
        try:
            atomic(self.path/'news-state.json',json.dumps(dict(read=self.read,dismissed=self.dismissed)).encode())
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
        if self.body and (self.path/'news-v1.cache').is_file():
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
            info = json.dumps(dict(checked=checked,headers=fields)).encode()
            atomic(self.path/'news-v1.cache',info+b'\n'+body)
            self.headers,self.body,self.feed = validators(fields),body,data
            self.checked,self.retry,self.failures = checked,0,0
            self.status = 'Update check complete'
            self.revision += 1
        except Exception:
            self.failures += 1
            self.retry = time.time()+min(DAY,300*2**min(8,self.failures-1))
            self.status = 'Could not refresh news. Try again later'
