"""Plan only the current rectangle. Decode at most one visible tile per turn."""
from collections import OrderedDict
from dataclasses import replace
from hashlib import sha256
from time import monotonic, time
from urllib.parse import urlsplit
from ..downloads.preview import message
from .cache import expiry, validators
from .sources import TILES
from .google import Google, cache_deadline


class Tiles:
    fade_seconds = .18
    pan_interval = .10

    def __init__(self, session, queue, cache, upload):
        self.session, self.queue, self.upload = session, queue, upload
        self.cache = cache
        self.textures = OrderedDict()
        self.visible, self.failed = {}, {}
        self.sent, self.ready = set(), {}
        self.fades = {}
        self.transient = set()
        self.outgoing = {}
        # Idle Google textures share the map budget, but cannot be drawn
        # until the new viewport and the tile's freshness are checked.
        self.idle = OrderedDict()
        self.reuse = {}
        self.restored = False
        self.frame = []
        self.panning = False
        self.next_batch = 0.

    def plan(self, view, source, layer, prefs, *, panning=False, motion=None):
        previous = getattr(self,'source',None)
        if isinstance(previous,Google) and previous is not source:
            previous.stop(self.queue)
            self.discard_requests()
        self.source, self.prefs = source, prefs
        self.panning = panning
        # A change in the configured Standard server is also a style change.
        variant = ''
        if source.id=='osm' and not source.unavailable(prefs):
            server = urlsplit(getattr(prefs,'mapTiles',TILES))
            variant = sha256((server.netloc+server.path).encode()).hexdigest()[:16]
        if previous is not None and previous is not source and (
                previous.size != source.size or not previous.cache or isinstance(source,Google)):
            self.release_all()
        self.capacity = min(192,(48<<20)//(4*source.size**2))
        prefix = ('tile',source.id,source.style,variant,layer)
        same_grid = prefix==getattr(self,'prefix',None)
        self.prefix = prefix
        self.level = view.zoom
        self.visible = {(*self.prefix,*cell):r for cell,r in view.cells(self.capacity).items()}
        if isinstance(source,Google):
            source.plan(self.visible)
        # A zoom can finish before the first reply. Keep the displayed
        # Google tiles and their attribution through the replacement fade.
        for key in list(self.textures):
            if key not in self.transient:
                continue
            if key in self.visible:
                self.outgoing.pop(key,None)
            elif (same_grid and isinstance(source,Google) and source.credit
                  and (motion or key in self.outgoing)):
                self.outgoing.setdefault(key,source.credit)
            else:
                self.retire(key)
        self.queue.retain('tile', self.visible, grace=.25 if same_grid else 0.)
        self.sent.intersection_update(self.visible)
        for items in (self.failed,self.ready):
            for key in list(items):
                if key not in self.visible:
                    del items[key]
        for key in self.visible:
            if key in self.textures:
                self.textures.move_to_end(key)
        self.evict()

    def retire(self, key):
        self.outgoing.pop(key,None)
        self.fades.pop(key,None)
        self.transient.discard(key)
        ref = self.textures.pop(key)
        if key in self.reuse:
            self.idle[key] = ref
        else:
            ref.release()

    def release(self, key):
        self.reuse.pop(key,None)
        if key in self.idle:
            self.idle.pop(key).release()
        else:
            self.retire(key)

    def release_all(self):
        for key in [*self.textures,*self.idle]:
            self.release(key)
        self.restored = False
        self.frame.clear()

    def evict(self, reserve=0):
        while len(self.textures)+len(self.idle)+reserve>self.capacity:
            # Keep visible validators paired with their textures during a 304.
            key = next((k for k in self.idle if k not in self.visible),None)
            self.release(key if key is not None else next(iter(self.textures)))

    def discard_requests(self):
        # A replacement key can have exactly the same style and cell IDs.
        self.queue.retain('tile')
        self.sent.clear()
        self.ready.clear()
        self.failed.clear()

    def retry(self):
        if isinstance(getattr(self,'source',None),Google):
            self.source.retry(self.queue)
            self.discard_requests()
            self.release_all()
            self.session.invalidate()
        else:
            self.failed.clear()

    def complete(self, ticket, key, response, error):
        self.sent.discard(key)
        if key not in self.visible or not self.session.accepts(ticket):
            return
        if error:
            self.failed[key] = message(error)
            self.session.invalidate()
        else:
            self.ready[key] = response,time()

    def remember(self, key, headers, received):
        self.reuse.pop(key,None)
        if not self.source.gpu_cache:
            return
        deadline = cache_deadline(headers,received)
        if deadline is not None:
            # A validating response supplies its own Date and Age.
            keep = {k:v for k,v in headers.items()
                    if k in ('Cache-Control','Expires','Vary','ETag','Last-Modified')}
            self.reuse[key] = deadline,keep

    def restore(self, key):
        self.textures[key] = self.idle.pop(key)
        self.transient.add(key)
        if self.outgoing:
            self.fades[key] = 0.
        self.restored = True

    def reuse_visible(self, until):
        now = time()
        for key in self.visible:
            if key not in self.idle or key in self.failed or key in self.sent or key in self.ready:
                continue
            deadline,headers = self.reuse[key]
            if now>=deadline:
                if not validators(headers):
                    self.release(key)
                continue
            if monotonic()>=until:
                break
            if self.source.covers(*key[-3:]):
                self.restore(key)
            else:
                self.failed[key] = 'No imagery here. Zoom out'

    def prepare(self, online, budget):
        until = monotonic()+budget
        if isinstance(self.source,Google):
            self.restored = False
            if self.source.needs_reset(online):
                self.retry()
            if not self.visible or not self.source.prepare(self.queue,self.session,online):
                return bool(self.source.pending)
            if self.idle:
                self.reuse_visible(until)
                if self.restored:
                    self.session.invalidate()
                    return True
        if self.ready:
            # The visible grid is ordered from the center out, even after a pan.
            key = next(k for k in self.visible if k in self.ready)
            response,received = self.ready.pop(key)
            headers,body = response.headers,response.body
            if response.status == 304:
                if isinstance(self.source,Google):
                    if key in self.idle:
                        self.remember(key,{**self.reuse[key][1],**headers},received)
                        self.restore(key)
                    else:
                        self.failed[key] = 'Invalid map reply'
                    self.session.invalidate()
                    return True
                _,cached,body = self.cache.get(key)
                headers = {**cached, **headers}
            self.decode(key,body,headers,received)
            return True
        # A continuous drag can last for seconds. Throttle batches from their
        # start, never postpone a visible request on every mouse move.
        waiting = self.panning and monotonic()<self.next_batch
        for key in self.visible:
            if key in self.textures or key in self.failed or key in self.sent:
                continue
            if len(self.sent)>=8 or monotonic()>=until:
                return True
            try:
                if isinstance(self.source,Google) and not self.source.covers(*key[-3:]):
                    self.failed[key] = 'No imagery here. Zoom out'
                    continue
                fresh, headers, body = self.cache.get(key) if self.source.cache else (False,{},None)
                if key in self.idle:
                    headers = self.reuse[key][1]
                if body and (fresh or not online):
                    self.decode(key,body,None)
                    return True
                if not online:
                    self.failed[key] = 'Offline in Blender'
                    continue
                if waiting:
                    return False
                request = self.source.request(self.prefs,*key[4:])
                request = replace(request, headers={**request.headers,**validators(headers)})
                ticket = self.session.ticket(key)
                if self.queue.offer(key,request,lambda r,e,t=ticket,k=key:self.complete(t,k,r,e)):
                    self.sent.add(key)
                    self.next_batch = monotonic()+self.pan_interval
            except Exception:
                self.failed[key] = 'Check map settings'
        return bool(self.sent)

    def decode(self, key, body, headers, received=None):
        try:
            if key in self.idle:
                self.release(key)
            self.evict(reserve=1)
            self.textures[key] = self.upload(body,self.source.size)
            # The first nonzero fade frame requests its own redraw. Drawing
            # at zero opacity can delay that frame on a busy 3D View.
            self.fades[key] = 0.
            if not self.source.cache or (headers is not None and expiry(headers,0) is None):
                self.transient.add(key)
            if isinstance(self.source,Google) and headers:
                self.remember(key,headers,time() if received is None else received)
            elif headers is not None and self.source.cache:
                self.cache.put(key, headers, body)
        except Exception:
            if self.source.cache:
                self.cache.remove(key)
            self.failed[key] = 'Invalid map image'
            self.session.invalidate()

    def advance(self, seconds):
        for key,alpha in list(self.fades.items()):
            alpha += seconds/self.fade_seconds
            if alpha>=1:
                del self.fades[key]
            else:
                self.fades[key] = alpha

    @property
    def transition_credit(self):
        return ' · '.join(dict.fromkeys(c for c in self.outgoing.values() if c!=self.source.credit))

    def retire_covered(self,view,motion):
        # Only the part intersecting the current viewport needs backing.
        # Visible cells at one zoom partition the canvas without gaps.
        missing = [r for k,r in self.visible.items() if k not in self.textures or k in self.fades]
        for key in list(self.outgoing):
            rect = view.tile_rect(*key[-3:])
            if (not rect.overlaps(view.rect) or not self.visible or
                    (not motion and not any(rect.overlaps(r) for r in missing))):
                self.retire(key)

    def compose(self, view, motion=None):
        """Build a bounded draw list from resident textures only. No fallback IO."""
        self.frame.clear()
        if self.outgoing:
            self.retire_covered(view,motion)
        if not self.visible:
            return
        if not motion and not self.fades and self.textures.keys() >= self.visible.keys():
            self.frame.extend((k,r,1.) for k,r in self.visible.items())
            return

        # Reproject only matching, resident imagery.
        grid = {}
        for key in self.textures:
            if key[:-3]!=self.prefix:
                continue
            z,x,y = key[-3:]
            if abs(z-view.zoom)>8:
                continue
            rect = view.tile_rect(z,x,y)
            if not rect.overlaps(view.rect):
                continue
            grid[z,x,y] = key,rect

        # Blend by displayed scale, independent of the direction or destination
        # of a wheel burst. Each child covers part of exactly one ancestor.
        # Where no ancestor is available, the child is the only coverage.
        lowest = min((z for z,_,_ in grid),default=0)
        backing = {}
        for z,x,y in sorted(grid):
            key,rect = grid[z,x,y]
            opacity = self.fades.get(key,1.)
            if z>view.zoom:
                for parent in range(z-1,lowest-1,-1):
                    d = z-parent
                    ancestor = grid.get((parent,x>>d,y>>d))
                    if ancestor:
                        # For a gap of several levels switch at the midpoint,
                        # with no lingering translucent labels at integer zoom.
                        opacity *= min(1.,max(0.,view.zoom-(parent+z)//2))
                        if ancestor[0] in self.fades and opacity<1:
                            # Zooming out: keep the finer image *behind* an
                            # incoming parent too. Reversing mid-fade must
                            # never expose the backdrop between the two.
                            backing.setdefault(ancestor[0],[]).append((key,rect,self.fades.get(key,1.)))
                        break
            # Keep even a zero-opacity new tile as a slot for its backing.
            if opacity or key in self.fades:
                self.frame.append((key,rect,opacity))
        if backing:
            layers = self.frame
            self.frame = []
            for item in layers:
                self.frame.extend(backing.get(item[0],()))
                self.frame.append(item)

    def draw(self, painter):
        for key,rect,opacity in self.frame:
            ref = self.textures.get(key)
            if ref and opacity:
                painter.image(ref,rect,fit='stretch',opacity=opacity)

    def close(self):
        if isinstance(getattr(self,'source',None),Google):
            self.source.stop(self.queue)
        self.cache.close()
        self.release_all()
        self.ready.clear()
