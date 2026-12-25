"""Plan only the current rectangle. Decode at most one visible tile per turn."""
from collections import OrderedDict
from dataclasses import replace
from hashlib import sha256
from time import monotonic
from urllib.parse import urlsplit
from ..downloads.preview import message
from .cache import Cache, validators
from .sources import TILES


class Tiles:
    def __init__(self, session, queue, path, upload):
        self.session, self.queue, self.upload = session, queue, upload
        self.cache = Cache(path)
        self.textures = OrderedDict()
        self.visible, self.failed = {}, {}
        self.sent, self.ready = set(), {}
        self.after = 0

    def plan(self, view, source, layer, prefs, *, delay=0):
        previous = getattr(self,'source',None)
        self.source, self.prefs = source, prefs
        self.after = monotonic()+delay
        # A change in the configured Standard server is also a style change.
        variant = ''
        if source.id=='osm' and not source.unavailable(prefs):
            server = urlsplit(getattr(prefs,'mapTiles',TILES))
            variant = sha256((server.netloc+server.path).encode()).hexdigest()[:16]
        if previous is not None and (previous.size != source.size or not previous.cache and previous is not source):
            for ref in self.textures.values():
                ref.release()
            self.textures.clear()
        self.capacity = min(192,(48<<20)//(4*source.size**2))
        prefix = ('tile',source.id,source.style,variant,layer)
        self.visible = {(*prefix,*cell):r for cell,r in view.cells(self.capacity).items()}
        if not source.cache:
            for key in list(self.textures):
                if key not in self.visible:
                    self.textures.pop(key).release()
        self.queue.retain('tile', self.visible)
        self.sent.intersection_update(self.visible)
        for items in (self.failed,self.ready):
            for key in list(items):
                if key not in self.visible:
                    del items[key]
        for key in self.visible:
            if key in self.textures:
                self.textures.move_to_end(key)
        self.evict()

    def evict(self):
        while len(self.textures)>self.capacity:
            self.textures.popitem(last=False)[1].release()

    def retry(self):
        self.failed.clear()

    def complete(self, ticket, key, response, error):
        self.sent.discard(key)
        if key not in self.visible or not self.session.accepts(ticket):
            return
        if error:
            self.failed[key] = message(error)
        else:
            self.ready[key] = response
        self.session.invalidate()

    def prepare(self, online, budget):
        until = monotonic()+budget
        if self.ready:
            key,response = self.ready.popitem()
            headers,body = response.headers,response.body
            if response.status == 304:
                _,cached,body = self.cache.get(key)
                headers = {**cached, **headers}
            self.decode(key,body,headers)
            return True
        if monotonic()<self.after:
            return False
        for key in self.visible:
            if key in self.textures or key in self.failed or key in self.sent:
                continue
            if len(self.sent)>=8 or monotonic()>=until:
                return True
            try:
                fresh, headers, body = self.cache.get(key) if self.source.cache else (False,{},None)
                if body and (fresh or not online):
                    self.decode(key,body,None)
                    return True
                if not online:
                    self.failed[key] = 'Offline in Blender'
                    continue
                request = self.source.request(self.prefs,*key[4:])
                request = replace(request, headers={**request.headers,**validators(headers)})
                ticket = self.session.ticket(key)
                if self.queue.offer(key,request,lambda r,e,t=ticket,k=key:self.complete(t,k,r,e)):
                    self.sent.add(key)
            except Exception:
                self.failed[key] = 'Check map settings'
        return bool(self.sent)

    def decode(self, key, body, headers):
        try:
            self.textures[key] = self.upload(body,self.source.size)
            self.evict()
            if headers is not None and self.source.cache:
                self.cache.put(key, headers, body)
        except Exception:
            if self.source.cache:
                self.cache.remove(key)
            self.failed[key] = 'Invalid map image'
        self.session.invalidate()

    def draw(self, painter):
        for key, rect in self.visible.items():
            ref = self.textures.get(key)
            if ref:
                painter.image(ref,rect,fit='stretch')

    def close(self):
        self.cache.close()
        for ref in self.textures.values():
            ref.release()
        self.textures.clear()
        self.ready.clear()
