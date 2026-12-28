"""Provider-independent layout and controls. Coordinates are logical pixels.

No Blender imports: layout, focus, clipping and drag behavior are testable in
ordinary Python. Containers own children; the session owns the single router.
"""
from dataclasses import dataclass

HANDLED = 'HANDLED'
PASS_THROUGH = 'PASS_THROUGH'


@dataclass(frozen=True)
class Rect:
    x: float
    y: float
    width: float
    height: float

    def contains(self, x, y):
        return self.x <= x < self.x+self.width and self.y <= y < self.y+self.height

    def overlaps(self, other):
        return (max(self.x, other.x) < min(self.x+self.width, other.x+other.width)
                and max(self.y, other.y) < min(self.y+self.height, other.y+other.height))


@dataclass(frozen=True)
class Frame:
    region: Rect
    available: Rect
    scale: float
    revision: int = 0


@dataclass(frozen=True)
class InputEvent:
    type: str
    value: str
    x: float = 0.
    y: float = 0.
    shift: bool = False
    ctrl: bool = False
    alt: bool = False
    text: str = ''
    oskey: bool = False


class ClickDrag:
    """Capture a pointer press and distinguish a click from a deliberate drag.

    Coordinates and threshold use the same units (normally logical pixels).
    Once crossed, the threshold stays crossed even if the pointer returns to
    its starting position. Checking release also handles coalesced move events.
    Modifier keys belong to the press, so releasing Shift early is harmless.
    """
    def __init__(self, press, threshold):
        self.press = press
        self.threshold = max(0., threshold)
        self.last = (press.x, press.y)
        self.dragging = False

    def move(self, x, y):
        if not self.dragging:
            if max(abs(x-self.press.x), abs(y-self.press.y)) <= self.threshold:
                return None
            self.dragging = True
        dx, dy = x-self.last[0], y-self.last[1]
        self.last = (x, y)
        return dx, dy

    def release(self, x, y):
        self.move(x, y)
        return not self.dragging


def shell_layout(rect):
    """Responsive canvas/toolbar/card example shared by current consumers."""
    pad = min(12., rect.width/10, rect.height/10)
    width = max(0., rect.width-2*pad)
    toolbar = Rect(rect.x+pad, rect.y+pad, width, min(78., max(0., rect.height-2*pad)))
    card = (Rect(rect.x+rect.width-232-pad, rect.y+112, 232., max(0., rect.height-140))
            if rect.width >= 850 and rect.height >= 360 else None)
    return toolbar, card


class Widget:
    focusable = False
    edits_text = False
    def __init__(self, key, rect=None):
        self.key, self.rect = key, rect or Rect(0,0,0,0)
        self.visible, self.enabled = True, True

    def contains(self, x, y):
        return self.rect.contains(x, y)

    def handle(self, event, router):
        return PASS_THROUGH

    def draw(self, painter, router):
        pass

    def dispose(self):
        pass


class Button(Widget):
    focusable = True
    def __init__(self, key, label, action, *, icon=None, corners=(1,1,1,1), primary=False):
        super().__init__(key)
        self.label, self.action = label, action
        self.icon, self.corners = icon, corners
        self.primary = primary

    def handle(self, event, router):
        if event.type == 'LEFTMOUSE' and event.value == 'PRESS':
            router.capture = self
            return HANDLED
        if event.type == 'LEFTMOUSE' and event.value == 'RELEASE':
            captured = router.capture is self
            router.capture = None
            if captured and self.contains(event.x,event.y):
                self.action()
            return HANDLED
        if event.type in {'RET','SPACE'} and event.value == 'PRESS':
            self.action()
            return HANDLED
        return PASS_THROUGH

    def draw(self, painter, router):
        painter.button(self.rect, self.label, router.state(self), icon=self.icon,
                       corners=self.corners, primary=self.primary)


class Checkbox(Button):
    """Use the host's current value, including changes made outside the overlay."""
    def __init__(self, key, label, get_value, set_value):
        self.get_value = get_value
        super().__init__(key, label, lambda: set_value(not get_value()))

    def draw(self, painter, router):
        painter.checkbox(self.rect, self.label, self.get_value(), router.state(self))


class Slider(Widget):
    focusable = True
    def __init__(self,key,label,get_value,set_value):
        super().__init__(key)
        self.label,self.get_value,self.set_value = label,get_value,set_value

    def handle(self,event,router):
        if event.type == 'LEFTMOUSE' and event.value == 'PRESS':
            router.capture = self
        elif event.type == 'LEFTMOUSE' and event.value == 'RELEASE':
            router.capture = None
            return HANDLED
        elif event.type == 'MOUSEMOVE' and router.capture is self:
            pass
        elif event.type in {'LEFT_ARROW','RIGHT_ARROW'} and event.value == 'PRESS':
            self.set_value(max(0.,min(1.,self.get_value()+(.05 if event.type=='RIGHT_ARROW' else -.05))))
            return HANDLED
        else:
            return PASS_THROUGH
        self.set_value(max(0.,min(1.,(event.x-self.rect.x)/max(1.,self.rect.width))))
        return HANDLED

    def draw(self,painter,router):
        painter.slider(self.rect, self.label, self.get_value(), router.state(self))


class Container(Widget):
    """Ordered composition. Later children draw/hit-test above earlier ones."""
    def __init__(self,key,children=()):
        super().__init__(key)
        self.children = list(children)

    def leaves(self):
        for child in self.children:
            if child.visible:
                if isinstance(child,Container):
                    yield from child.leaves()
                else:
                    yield child

    def hit(self,x,y):
        if not self.visible or not self.rect.contains(x,y):
            return None
        for child in reversed(self.children):
            if not child.visible or not child.enabled:
                continue
            if isinstance(child,Container):
                hit = child.hit(x,y)
                if hit is not None: return hit
            elif child.contains(x,y):
                return child
        return None

    def draw(self,painter,router):
        with painter.clip(self.rect):
            for child in self.children:
                if child.visible: child.draw(painter,router)

    def dispose(self):
        for child in self.children: child.dispose()
        self.children.clear()


class Router:
    def __init__(self,root):
        self.root = root
        self.capture = self.focus = self.hover = None
        self.keyboard_focus = False

    def state(self, widget):
        if not widget.enabled:
            return 'DISABLED'
        if self.capture is widget:
            return 'PRESSED'
        if self.capture is None and (self.hover is widget or (self.keyboard_focus and self.focus is widget)):
            return 'HOVER'
        return 'NORMAL'

    def reset_capture(self):
        self.capture = self.hover = None
        if self.focus not in tuple(self.root.leaves()): self.focus = None

    def handle(self,event):
        if self.capture is not None and not (self.capture.visible and self.capture.enabled):
            self.reset_capture()
        if event.type == 'TAB' and event.value == 'PRESS':
            controls = [w for w in self.root.leaves() if w.focusable and w.enabled]
            if controls:
                index = controls.index(self.focus) if self.focus in controls else (-1 if not event.shift else 0)
                self.focus = controls[(index+(-1 if event.shift else 1)) % len(controls)]
                self.keyboard_focus = True
            return HANDLED
        self.hover = self.root.hit(event.x,event.y)
        target = self.capture
        if self.focus is not None and (not self.focus.enabled or self.focus not in self.root.leaves()):
            self.focus = None
        if event.type == 'LEFTMOUSE' and event.value == 'PRESS' and not target:
            self.focus = None
        if (target is None and self.focus and self.focus.edits_text
                and 'MOUSE' not in event.type and not event.type.startswith(('TIMER','TRACKPAD','NDOF'))):
            target = self.focus
        if target is None and event.type in {'RET','SPACE','LEFT_ARROW','RIGHT_ARROW'}:
            target = self.focus
        if target is None: target = self.hover
        if target is not None and target.enabled and target.visible:
            if event.type=='LEFTMOUSE' and event.value=='PRESS':
                self.keyboard_focus = False
                self.focus = target
            return target.handle(event,self)
        return PASS_THROUGH
