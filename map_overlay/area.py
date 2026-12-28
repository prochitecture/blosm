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
    scale: Rect


def actions(r, inset, ok_width, cancel_width):
    """Reserve room for search and join both segments at a shared edge."""
    right,y = r.x+r.width-10,r.y+r.height-42
    compact = r.width-inset < 320+ok_width+cancel_width
    if compact:
        ok_width = cancel_width = 30
    cancel = Rect(right-cancel_width,y,cancel_width,32)
    ok = Rect(cancel.x-ok_width,y,ok_width,32)
    return ok,cancel,compact


def footer(r, credit_width):
    """Reserve a stable strip outside the projection, even for an invalid draft."""
    x,y,w,h = r.x,r.y,r.width,r.height
    credit_width = max(112,credit_width)
    if w < max(374,credit_width+142) or h < 280:
        return None
    right = x+w-10
    if w >= credit_width+354+112+40:
        height = 40
        credit = Rect(right-credit_width,y+6,credit_width,28)
        scale = Rect(x+10,y+6,112,28)
        details = Rect(x+132,y+6,w-credit_width-152,28)
    else:
        height = 60
        credit = Rect(right-credit_width,y+4,credit_width,26)
        scale = Rect(x+10,y+4,112,26)
        details = Rect(x+10,y+30,w-20,28)
    return Footer(Rect(x,y+height,w,h-height),Rect(x,y,w,height),details,credit,scale)


class Draft:
    def __init__(self, original):
        self.original = self.bounds = original
        self.action = ''

    def error(self):
        return self.bounds.error() or stored(self.bounds).error()

    def geometry(self, view):
        b = self.bounds
        if b.error():
            return None,{}
        x,y = view.screen(GeoPoint(b.south,b.west))
        u,v = view.screen(GeoPoint(b.north,b.east))
        return Rect(x,y,u-x,v-y),{'sw':(x,y),'nw':(x,v),'se':(u,y),'ne':(u,v)}

    @staticmethod
    def move_handle(rect, canvas):
        x = rect.x+rect.width/2
        y = rect.y+rect.height/2
        # Leave space for the edge and corner targets on tiny selections.
        if min(rect.width,rect.height)<42:
            y = rect.y+rect.height+23
            if y+12>canvas.y+canvas.height:
                y = rect.y-23
        return Rect(x-12,y-12,24,24)

    def hit(self, view, x, y, *, draw=False):
        """Resolve hover and press against the same finite edges in logical pixels."""
        if draw:
            return 'new'
        rect,corners = self.geometry(view)
        if not rect:
            return 'pan'
        left,bottom = corners['sw']
        right,top = corners['ne']
        # Pick the nearer side when small selections have overlapping targets.
        dx,side = min((abs(x-left),'w'),(abs(x-right),'e'))
        dy,end = min((abs(y-bottom),'s'),(abs(y-top),'n'))
        if dx<=8 and dy<=8:
            return end+side
        if dx<=5 and bottom<=y<=top:
            return side
        if dy<=5 and left<=x<=right:
            return end
        return 'move' if self.move_handle(rect,view.rect).contains(x,y) else 'pan'

    def begin(self, view, x, y, *, draw=False):
        self.action = self.hit(view,x,y,draw=draw)
        if self.action=='pan':
            return
        self.before = self.bounds
        self.start = view.point(x,y)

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
        grip = self.move_handle(rect,view.rect)
        if view.rect.overlaps(grip):
            white = (1,1,1,1)
            painter.rounded_rect(grip,ink,12,outline=white)
            painter.icon(Rect(grip.x+2,grip.y+2,20,20),'MOVE',white)
