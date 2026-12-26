"""Area editing and measurements. No dependency on a scene or importer."""
from dataclasses import astuple, dataclass
from math import cos, radians, sin
from struct import pack, unpack

from .geo import GeoBounds, GeoPoint
from ..viewport.ui import Rect

RADIUS = 6371008.8


def read(settings):
    return GeoBounds(settings.minLon,settings.minLat,settings.maxLon,settings.maxLat)


def write(settings, bounds):
    for name,value in zip(('minLon','minLat','maxLon','maxLat'),astuple(bounds)):
        if getattr(settings,name) != value:
            setattr(settings,name,value)


def stored(bounds):
    # Blender FloatProperties round to binary32. Check the actual transaction first.
    return GeoBounds(*unpack('4f',pack('4f',*astuple(bounds))))


def distance(m):
    return f'{m/1000:.2f} km' if m>=1000 else f'{m:.1f} m'


def dimensions(b):
    south,north = radians(b.south),radians(b.north)
    arc = RADIUS*radians(b.east-b.west)
    area = RADIUS*arc*(sin(north)-sin(south))
    width,height = arc*cos((south+north)/2), RADIUS*(north-south)
    size = f'{area/1e6:.2f} km²' if area >= 1e6 else f'{area:.0f} m²'
    return f'≈ {distance(width)} × {distance(height)}  ·  {size}'


@dataclass(frozen=True)
class Footer:
    canvas: Rect
    bar: Rect
    details: Rect
    credit: Rect
    apply: Rect
    cancel: Rect
    scale: Rect | None


def actions(right, y, width=160):
    """Keep OK and Cancel together, including in the compact layout."""
    width = min(160,width)
    gap = 6
    ok = (width-gap-12)/2
    cancel = width-gap-ok
    return Rect(right-width,y,ok,32), Rect(right-cancel,y,cancel,32)


def footer(r, credit_width):
    """Reserve a stable strip outside the projection, even for an invalid draft."""
    x,y,w,h = r.x,r.y,r.width,r.height
    credit_width = max(112,credit_width)
    if w < max(374,credit_width+165) or h < 280:
        return None
    right = x+w-10
    scale = None
    if w >= credit_width+354+160+40:
        height = 60
        details = Rect(x+10,y+5,354,50)
        apply,cancel = actions(right,y+14)
        credit = Rect(apply.x-10-credit_width,y+29,credit_width,27)
        scale = Rect(credit.x+(credit.width-112)/2,y+2,112,27)
    elif w >= max(160,credit_width)+330:
        height = 72
        credit = Rect(right-credit_width,y+40,credit_width,27)
        apply,cancel = actions(right,y+5)
        details = Rect(x+10,y+11,min(354,min(credit.x,apply.x)-x-20),50)
    else:
        height = 90
        details = Rect(x+10,y+39,w-20,50)
        credit = Rect(x+10,y+7,credit_width,27)
        apply,cancel = actions(right,y+5,w-credit_width-30)
        if apply.x >= credit.x+credit.width+124:
            scale = Rect(credit.x+credit.width+6,credit.y,112,27)
    return Footer(Rect(x,y+height,w,h-height),Rect(x,y,w,height),details,credit,apply,cancel,scale)


class Draft:
    def __init__(self, original):
        self.original = self.bounds = original
        self.mode = 'Draw'
        self.action = ''

    def error(self):
        return self.bounds.error() or stored(self.bounds).error()

    def geometry(self, view):
        b = self.bounds
        if b.error():
            return None,{}
        x,y = view.screen(GeoPoint(b.south,b.west))
        u,v = view.screen(GeoPoint(b.north,b.east))
        handles = {end+side:(i,j) for side,i in (('w',x),('',(x+u)/2),('e',u))
                   for end,j in (('s',y),('',(y+v)/2),('n',v)) if side or end}
        return Rect(x,y,u-x,v-y),handles

    def begin(self, view, x, y):
        self.before = self.bounds
        self.start = view.point(x,y)
        rect,handles = self.geometry(view)
        self.action = 'new'
        if rect:
            for name,(i,j) in handles.items():
                if abs(i-x)<=8 and abs(j-y)<=8:
                    self.action = name
                    return
            if rect.contains(x,y):
                self.action = 'move'

    def drag(self, p):
        a,b = self.start,self.before
        k = self.action
        if k == 'new':
            w,e = sorted((a.lon,p.lon))
            s,n = sorted((a.lat,p.lat))
        elif k == 'move':
            dx,dy = p.lon-a.lon,p.lat-a.lat
            w,e,s,n = b.west+dx,b.east+dx,b.south+dy,b.north+dy
        else:
            w,e = (p.lon if 'w' in k else b.west), (p.lon if 'e' in k else b.east)
            s,n = (p.lat if 's' in k else b.south), (p.lat if 'n' in k else b.north)
        self.bounds = GeoBounds(w,s,e,n)

    def use_view(self, view):
        r = view.rect
        pad = min(70, r.height*.2, r.width*.2)
        a,b = view.point(r.x+pad,r.y+pad),view.point(r.x+r.width-pad,r.y+r.height-pad)
        self.bounds = GeoBounds(a.lon,a.lat,b.lon,b.lat)

    def draw(self, painter, view):
        rect,handles = self.geometry(view)
        if not rect:
            return
        x,y,w,h = rect.x,rect.y,rect.width,rect.height
        painter.rect(rect,(.1,.42,.99,.16))
        ink = (.04,.35,.92,1)
        for edge in (Rect(x,y,w,2),Rect(x,y+h-2,w,2),Rect(x,y,2,h),Rect(x+w-2,y,2,h)):
            painter.rect(edge,ink)
        for i,j in handles.values():
            if view.rect.contains(i,j):
                painter.rounded_rect(Rect(i-5,j-5,10,10),(1,1,1,1),2,outline=ink)
