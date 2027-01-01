"""Transient Mapillary vector coverage for the native OSM area map."""
from copy import copy
from pathlib import Path
from time import monotonic

from ..downloads.preview import message
from .cache import coverage_cache, tile_request, TILE_URL
from .credentials import get_token
from .coverage_geometry import CAMERA_ZOOM, CoverageTile
from .tiles import MAX_TILE_BYTES, ZOOM


def credential(prefs):
    try:
        token = get_token(getattr(prefs,'mapillaryAccessToken',''))
    except RuntimeError:
        token = ''
    return '' if any(c.isspace() for c in token) else token


class Coverage:
    id = 'mapillary'
    name = 'Mapillary coverage'
    credit = ('Mapillary','https://www.mapillary.com/')
    response_limit = MAX_TILE_BYTES
    minimum = 6  # First zoom with sequence lines. Skip the overview point tiles.

    @staticmethod
    def available(source,prefs):
        # Allow only the built-in OSM source. Keys never go to raster servers.
        from ..map_overlay.sources import maps
        scope = coverage_cache.authorize(credential(prefs))
        return scope if source is maps.default else None

    @staticmethod
    def create_overlay(session,queue,prefs):
        from .coverage_draw import Renderer
        from ..viewport.raster import Raster
        icon = Path(__file__).with_name('mapillary.png').read_bytes()
        return Overlay(session,queue,credential(prefs),Renderer(),Raster(icon,(120,120,1)))


class Overlay:
    def __init__(self,session,queue,token,renderer,logo):
        self.session,self.queue,self.token = session,queue,token
        self.scope = coverage_cache.authorize(token)
        self.renderer,self.logo = renderer,logo
        self.visible = {}
        self.sent = set()
        self.pending = {}
        self.parts = {}
        self.failed = {}
        self.current = self.decoder = self.reader = None
        self.level = None
        self.resume = 0.
        self.error = self.stopped = ''

    @property
    def loading(self):
        return not self.stopped and (self.decoder is not None or
            len(self.parts)+len(self.failed)<len(self.visible))

    def stop_decode(self):
        if self.decoder is not None:
            self.decoder.close()
            self.reader.close()
            self.current = self.decoder = self.reader = None

    def close(self):
        self.queue.retain('coverage')
        self.stop_decode()
        self.pending.clear()
        self.parts.clear()
        self.logo.release()
        self.renderer = self.token = None

    def plan(self, view, panning):
        # Overscale the z14 parent tiles instead of requesting finer levels.
        grid = copy(view)
        grid.zoom = min(view.zoom,ZOOM)
        grid.size = view.size << (view.zoom-grid.zoom)
        # An empty grid also retires any pending requests, decoder and GPU
        # batches when zooming out, without losing the user's layer choice.
        self.visible = grid.cells() if view.zoom>=Coverage.minimum else {}
        self.queue.retain('coverage',{('coverage',t) for t in self.visible})
        self.sent.intersection_update(self.visible)
        for group in (self.pending,self.parts,self.failed):
            for t in group.keys()-self.visible.keys():
                del group[t]
        # Increase sampling density in steps. Limit total GPU allocation even
        # on very large displays. A record occupies 6 vertices x 16 bytes.
        level = view.zoom if view.zoom<ZOOM else min(CAMERA_ZOOM,view.zoom//2*2)
        budget = min(32768 << max(0,level-ZOOM-2),524288//max(1,len(self.visible)))
        if level!=self.level or budget<self.budget:
            self.parts.clear()
            self.stop_decode()
            self.level,self.budget = level,budget
        if self.current not in self.visible:
            self.stop_decode()
        if panning:
            self.resume = monotonic()+.12
        self.error = (self.stopped or next(iter(self.failed.values()),'')) if self.visible else ''

    def retry(self):
        self.failed.clear()
        self.error = self.stopped = ''

    def reply(self,tile,response,error):
        self.sent.discard(tile)
        if tile not in self.visible or not self.token:
            return
        if error or response.status!=200:
            self.failed[tile] = self.error = 'Mapillary · '+message(error)
            # A missing tile is local. Stop repeated traffic on authentication,
            # rate-limit or service failures until the user explicitly retries.
            if getattr(error,'code',None) not in (404,422):
                self.stopped = self.error
                self.queue.retain('coverage')
                self.sent.clear()
        else:
            coverage_cache.put(self.scope,tile,response)
            self.pending[tile] = response.body
        self.session.invalidate()

    def prepare(self,until):
        """One cooperative reader, at most two pending or in-flight bodies."""
        if not self.stopped and monotonic() >= self.resume:
            for tile in self.visible:
                if tile in self.parts or tile in self.failed or tile in self.sent or tile in self.pending:
                    continue
                if len(self.sent)+len(self.pending)>=2:
                    break
                data = coverage_cache.get(self.scope,tile)
                if data is not None:
                    self.pending[tile] = data
                    continue
                req = tile_request(TILE_URL.format(z=tile[0],x=tile[1],y=tile[2]),self.token,self.scope)
                if self.queue.offer(('coverage',tile),req,lambda r,e,t=tile:self.reply(t,r,e),1):
                    self.sent.add(tile)
        if self.current is None and self.pending:
            tile = next(t for t in self.visible if t in self.pending)
            self.current = tile
            self.parts[tile] = ([],[])
            self.reader = CoverageTile(self.pending.pop(tile),tile)
            self.decoder = self.reader.geometry(self.level,self.budget)
        if self.decoder is None:
            return False
        while monotonic()<until:
            try:
                item = next(self.decoder)
                if item:
                    lines,data = item
                    self.parts[self.current][lines].append(self.renderer.batch(data))
                    self.session.invalidate()
            except StopIteration:
                self.stop_decode()
                break
            except (ValueError,OverflowError,RuntimeError,IndexError):
                tile = self.current
                self.stop_decode()
                self.parts.pop(tile,None)
                coverage_cache.discard(tile)
                self.failed[tile] = self.error = 'Mapillary · Invalid tile'
                break
        return True

    def draw(self,painter,view):
        if self.parts and view.zoom>=Coverage.minimum:
            self.renderer.draw(painter,view,self.parts)
