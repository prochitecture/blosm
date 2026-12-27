"""Measured copy and a clipped, locally scrolling list of cards."""
from .ui import Widget, ClickDrag, Rect, HANDLED, PASS_THROUGH


def lines(value, measure, width, limit=None):
    """Wrap the complete text unless a maximum line count is supplied."""
    rows = []
    rest = value
    while rest and (limit is None or len(rows)<limit):
        if measure(rest)<=width:
            rows.append(rest)
            break
        suffix = '…' if len(rows)+1==limit else ''
        lo,hi = 1,len(rest)
        while lo+1<hi:
            mid = (lo+hi)//2
            if measure(rest[:mid]+suffix)<=width:
                lo = mid
            else:
                hi = mid
        if suffix:
            rows.append(rest[:lo]+suffix)
            break
        n = rest.rfind(' ',0,lo+1)
        n = n if n>0 else lo
        rows.append(rest[:n])
        rest = rest[n:].lstrip()
    return rows


class Scroll(Widget):
    """Subclass supplies contents, rebuilds visible geometry on scroll and owns actions."""
    def __init__(self,key):
        super().__init__(key)
        self.offset = self.maximum = 0
        self.actions = []
        self.press = None
        self.hover = None

    def track(self):
        r = self.body
        return Rect(r.x+r.width-11,r.y,11,r.height)

    def knob(self):
        r = self.track()
        height = max(20,r.height*r.height/(r.height+self.maximum))
        return Rect(r.x+2,r.y+(r.height-height)*(1-self.offset/self.maximum),6,height)

    def scroll(self,to):
        self.offset = min(self.maximum,max(0,to))
        self.reflow()

    def hit(self,x,y):
        return next((action for rect,action in self.actions if rect.contains(x,y)),None)

    def handle(self,event,router):
        if 'MOUSE' not in event.type and not event.type.startswith('TRACKPAD'):
            return PASS_THROUGH
        x,y = event.x,event.y
        self.hover = self.hit(x,y)
        if event.type in ('WHEELDOWNMOUSE','WHEELUPMOUSE'):
            self.scroll(self.offset+(55 if event.type=='WHEELDOWNMOUSE' else -55))
        elif event.type=='LEFTMOUSE' and event.value=='PRESS':
            self.press,router.capture = ClickDrag(event,4),self
            self.drag_bar = self.maximum and self.track().contains(x,y)
            if self.drag_bar and not self.knob().contains(x,y):
                self.scroll(self.maximum*(1-(y-self.body.y)/self.body.height))
            self.origin,self.pressed = self.offset,self.hover
        elif router.capture is self and self.press:
            if event.type=='MOUSEMOVE' and self.press.move(x,y):
                delta = y-self.press.press.y
                if self.drag_bar:
                    delta *= -self.maximum/max(1,self.body.height-self.knob().height)
                self.scroll(self.origin+delta)
            elif event.type=='LEFTMOUSE' and event.value=='RELEASE':
                router.capture = None
                if (self.press.release(x,y) and not self.drag_bar and self.hover
                        and self.pressed==self.hover):
                    self.activate(self.hover)
                self.press = None
        return HANDLED

    def draw_scrollbar(self,painter):
        if self.maximum:
            painter.rounded_rect(self.knob(),(*painter.theme.panel.text[:3],.48),3)
