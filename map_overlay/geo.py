"""WGS84 degrees, normalized Web Mercator and bottom-left logical UI pixels."""
from copy import copy
from dataclasses import dataclass
from math import asinh, atan, ceil, degrees, floor, isfinite, log2, pi, radians, sinh, tan

from ..viewport.ui import Rect

LIMIT = degrees(atan(sinh(pi)))


@dataclass(frozen=True)
class GeoPoint:
    lat: float
    lon: float

    def valid(self):
        return -LIMIT <= self.lat <= LIMIT and -180 <= self.lon <= 180


@dataclass(frozen=True)
class GeoBounds:
    west: float
    south: float
    east: float
    north: float

    def error(self):
        if not all(map(isfinite, (self.west,self.east,self.south,self.north))):
            return 'Coordinates must be finite'
        if self.west > self.east:
            return 'Reversed longitudes or dateline crossing'
        if not (-180 <= self.west <= self.east <= 180):
            return 'Outside the map. Dateline crossing is unsupported'
        if self.north <= self.south or self.west == self.east:
            return 'Draw an area with positive width and height'
        if self.south < -LIMIT or self.north > LIMIT:
            return 'Outside Web Mercator (±85.0511°)'
        return ''


def project(p):
    return ((p.lon+180)/360, unit((1-asinh(tan(radians(p.lat)))/pi)*.5))


def inverse(x,y):
    # Outside the finite world, return out-of-domain coordinates for validation.
    return GeoPoint(degrees(atan(sinh(pi*(1-2*max(-2,min(3,y)))))), x*360-180)


def unit(x):
    return min(1.,max(0.,x))


class View:
    def __init__(self, canvas, center=GeoPoint(40,0), zoom=2):
        self.rect, self.center, self.zoom = canvas, project(center), zoom
        self.size, self.minimum, self.maximum = 256, 0, 19

    def configure(self, source):
        self.size, self.minimum, self.maximum = source.size, source.minimum, source.maximum
        self.zoom = min(self.maximum,max(self.minimum,self.zoom))

    @property
    def span(self):
        # A display frame can have fractional zoom. Request grids stay integral.
        return self.size*2.**self.zoom

    def offset(self, x, y):
        r = self.rect
        return (x-r.x-r.width*.5)/self.span, (r.y+r.height*.5-y)/self.span

    def point(self, x, y):
        dx,dy = self.offset(x,y)
        return inverse(self.center[0]+dx, self.center[1]+dy)

    def screen(self, p):
        x,y = project(p)
        r = self.rect
        return (r.x+r.width*.5+(x-self.center[0])*self.span,
                r.y+r.height*.5+(self.center[1]-y)*self.span)

    def pan(self, dx, dy):
        self.center = unit(self.center[0]-dx/self.span), unit(self.center[1]+dy/self.span)

    def wheel(self, x, y, steps):
        self.zoom_at(x,y,self.zoom+steps)

    def zoom_at(self, x, y, level):
        dx,dy = self.offset(x,y)
        self.zoom = min(self.maximum,max(self.minimum,level))
        a,b = self.offset(x,y)
        self.center = unit(self.center[0]+dx-a), unit(self.center[1]+dy-b)

    def tile_rect(self, z, x, y):
        """Project one resident XYZ cell at the current display scale."""
        n = 1<<z
        s = self.span/n
        r = self.rect
        return Rect(r.x+r.width*.5+(x-self.center[0]*n)*s,
                    r.y+r.height*.5+(self.center[1]*n-y-1)*s,s,s)

    def fit(self, bounds, *, top=85, bottom=85):
        if bounds.error():
            raise ValueError(bounds.error())
        x,y = project(GeoPoint(bounds.north,bounds.west))
        a,b = project(GeoPoint(bounds.south,bounds.east))
        scale = min(max(1,self.rect.width-112)/max(1e-14,a-x),
                    max(1,self.rect.height-top-bottom)/max(1e-14,b-y))
        self.zoom = min(self.maximum,max(self.minimum, floor(log2(scale/self.size))))
        # Tile Y grows south. A taller toolbar shifts the fitted area down.
        self.center = (x+a)*.5, unit((y+b)*.5-(top-bottom)*.5/self.span)

    def cells(self, limit=192):
        r,n,s = self.rect,1<<self.zoom,self.size
        cx,cy = self.center[0]*n,self.center[1]*n
        ox,oy = r.x+r.width*.5-cx*s,r.y+r.height*.5+cy*s
        def visible(c, size):
            d = size/(2*s)
            return range(max(0,floor(c-d)),min(n,ceil(c+d)))
        if min(r.width,r.height) <= 0:
            return {}
        cells = [(x,y) for x in visible(cx,r.width) for y in visible(cy,r.height)]
        cells.sort(key=lambda t:(t[0]+.5-cx)**2+(t[1]+.5-cy)**2)
        return {(self.zoom,x,y):Rect(ox+x*s,oy-(y+1)*s,s,s) for x,y in cells[:limit]}


class Zoom:
    """Interpolate a display view without producing intermediate request grids."""
    duration = .21

    def __init__(self, start, target):
        self.start = copy(start)
        self.display = copy(start)
        self.target = target
        self.elapsed = 0.

    def advance(self, seconds):
        self.elapsed += seconds
        t = min(1., self.elapsed/self.duration)
        weight = 1-(1-t)**3
        a,b = self.start,self.target
        if t==1:
            self.display = copy(b)
            return True
        delta = b.zoom-a.zoom
        self.display.zoom = a.zoom+delta*weight
        # Center tracks inverse scale, so the location under the wheel stays
        # fixed throughout the move, even when retargeted mid-animation.
        k = (1-2**(-delta*weight))/(1-2**(-delta)) if abs(delta)>1e-8 else weight
        self.display.center = tuple(x+(y-x)*k for x,y in zip(a.center,b.center))
        return False

    def pan(self, dx, dy):
        # Translate the zoom anchor by the same screen distance at every scale.
        for view in (self.start,self.target,self.display):
            view.pan(dx,dy)
