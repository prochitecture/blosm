"""Responsive ordered and directional navigation. No provider or RNA dependencies."""
from math import pi

from .ground import DIRECTIONS, GroundPad, directions
from .ui import Button, Container, HANDLED, PASS_THROUGH, Rect, Router, Slider

PANEL = (.035, .05, .075, .94)
ACCENT = (.12, .42, .69, 1.)
KEYS = {'UP_ARROW':'forward', 'DOWN_ARROW':'back', 'LEFT_ARROW':'left', 'RIGHT_ARROW':'right'}
ORDERED = {'previous':'left', 'next':'right'}
HINTS = {'previous':'Previous (Alt + Left)', 'next':'Next (Alt + Right)',
         'forward':'Move forward', 'back':'Move back', 'left':'Move left', 'right':'Move right'}


class ExitButton(Button):
    def contains(self, x, y):
        r = self.rect
        radius = r.width/2
        return (x-r.x-radius)**2 + (y-r.y-radius)**2 <= radius**2

    def draw(self, painter, router):
        painter.exit_button(self.rect, router.hover is self)


class Arrow(Button):
    def draw(self, painter, router):
        active = self in (router.hover, router.capture)
        painter.rect(self.rect, ACCENT if active else (.08, .13, .19, .96))
        painter.arrow(self.rect, ORDERED[self.key], (.96, .98, 1., 1.))


class GroundArrow(Button):
    pad = None
    direction = None

    def contains(self, x, y):
        return self.pad is not None and self.pad.contains(self.direction, x, y)

    def draw(self, painter, router):
        painter.ground_arrow(self.pad, self.direction, self in (router.hover, router.capture))


class BrowseControls:
    """The provider supplies an ordered list label and available moves.

    A target is opaque to the UI. A different provider can supply links instead
    of scene objects, and a different ordered list need not be a sequence.
    """
    def __init__(self, move, close, get_opacity, set_opacity, credit, retry, cancel):
        self.move = move
        self.close = ExitButton('close', 'Exit viewer (Esc)', close)
        self.slider = Slider('opacity', 'Opacity', get_opacity, set_opacity)
        self.credit = Button('credit', '', credit)
        self.retry = Button('retry', 'Retry', retry)
        self.cancel = Button('cancel', 'Cancel', cancel)
        self.arrows = {key: (Arrow if key in ORDERED else GroundArrow)(
            key, '', lambda k=key: self.go(k)) for key in (*ORDERED, *DIRECTIONS)}
        self.root = Container('viewer', [self.close, self.slider, self.credit, self.retry,
                                        self.cancel, *self.arrows.values()])
        self.router = Router(self.root)
        self.moves = {}
        self.directions = {}
        self.image = self.pad = None
        self.details = {}
        self.title = self.status = self.caption = ''
        self.enabled = True
        self.order = self.toolbar = self.message = Rect(0,0,0,0)

    def go(self, key):
        if self.enabled and key in self.moves:
            self.move(self.moves[key])

    def set_moves(self, moves, title, details=None, bearings=None):
        held = self.router.capture
        if held and held.key in self.arrows and moves.get(held.key) != self.moves.get(held.key):
            self.router.reset_capture()
        self.moves, self.title = moves, title
        self.details = details or {}
        self.directions = directions({key:(bearings or {}).get(key, i*pi/2)
                                      for i,key in enumerate(DIRECTIONS) if key in moves})

    def layout(self, available, *, ready, enabled, credit, caption, status,
               pending, failed, image=None):
        self.root.rect = available
        self.status, self.caption, self.enabled = status, caption, enabled
        pad = min(12., available.width/10, available.height/10)
        x, y = available.x+pad, available.y+pad
        w, h = available.width-2*pad, available.height-2*pad
        cx, top = x+w/2, y+h
        # Anchor to the usable area, including when a sidebar covers the region.
        size = min(36, w, h)
        self.close.visible = size >= 24
        self.close.rect = Rect(x+w-size, top-size, size, size)
        reserve = size+8

        wide = w >= 680
        self.slider.visible = ready and self.slider.set_value is not None and w >= 144 and h >= 86
        tw = min(w, 190)
        self.toolbar = Rect(x, y, tw, 42) if self.slider.visible else Rect(0,0,0,0)
        self.slider.rect = Rect(x+5, y+5, tw-10, 32)

        together = w >= 390 or not self.slider.visible
        self.credit.visible = w >= 145 and h >= (104 if together else 200)
        self.credit.label = credit
        cw = min(w, 236 if wide else 185)
        self.credit.rect = Rect(x+w-cw, y+5 if together else y+46, cw, 32)
        # Shift the sequence strip left only when centering would cover Exit.
        ordered = bool(self.title) and h >= 86 and w-reserve >= 128
        ow = min(w-reserve, 236)
        ox = min(cx-ow/2, x+w-reserve-ow)
        self.order = Rect(ox, top-36, ow, 36) if ordered else Rect(0,0,0,0)
        self.arrows['previous'].rect = Rect(self.order.x, top-36, 36, 36)
        self.arrows['next'].rect = Rect(self.order.x+ow-36, top-36, 36, 36)

        row_top = top-42
        has_message = bool(status) and w >= 105 and row_top-y >= (124 if not together else 84)
        mw = min(w,540)
        self.message = Rect(cx-mw/2, row_top-38, mw, 36) if has_message else Rect(0,0,0,0)
        self.retry.visible = has_message and failed
        self.cancel.visible = has_message and pending and ready
        self.cancel.label = 'Dismiss' if failed else 'Cancel'
        self.cancel.rect = Rect(self.message.x+self.message.width-75, self.message.y+3, 72, 30)
        self.retry.rect = Rect(self.cancel.rect.x-(64 if self.cancel.visible else -10), self.message.y+3, 60, 30)
        if self.retry.visible and self.cancel.visible and w < 144:
            self.retry.visible = False
        for key in ORDERED:
            self.arrows[key].visible = enabled and ordered and key in self.moves
        self.ground_top = row_top-(40 if has_message else 0)
        self.obstacles = [self.toolbar] if self.slider.visible else []
        if self.credit.visible:
            r = self.credit.rect
            self.obstacles.append(Rect(r.x, r.y, r.width, r.height+(24 if self.caption else 0)))
        self.image = None
        self.fit_ground(image or available)

    def fit_ground(self, image):
        """Track the last drawn image frame, also used to hit-test the next click."""
        if image == self.image:
            return
        self.image = image
        self.pad = GroundPad.fit(image, self.root.rect, self.ground_top, self.obstacles)
        for key in DIRECTIONS:
            arrow = self.arrows[key]
            arrow.visible = self.enabled and self.pad is not None and key in self.moves
            arrow.pad = self.pad if arrow.visible else None
            if arrow.visible:
                arrow.direction = self.directions[key]
                arrow.rect = self.pad.bounds(arrow.direction)
        for attr in ('focus','hover','capture'):
            widget = getattr(self.router, attr)
            if widget and not widget.visible:
                setattr(self.router, attr, None)

    def covers(self, x, y):
        return (self.toolbar.contains(x,y) or self.order.contains(x,y)
                or self.message.contains(x,y) or self.root.hit(x,y) is not None)

    def handle(self, event):
        if event.type == 'TAB':
            return PASS_THROUGH
        if (self.enabled and event.type in KEYS and not event.ctrl and not event.shift
                and self.router.capture is None):
            key = KEYS[event.type]
            if event.alt:
                key = 'next' if key in ('forward','right') else 'previous'
            if event.value == 'PRESS':
                self.go(key)
            return HANDLED
        previous = self.router.hover
        if self.router.handle(event) == HANDLED:
            return HANDLED
        if event.type == 'MOUSEMOVE' and previous is not self.router.hover:
            return HANDLED
        if event.type == 'LEFTMOUSE' and self.covers(event.x, event.y):
            return HANDLED
        return PASS_THROUGH

    def draw(self, painter):
        if self.slider.visible:
            painter.rect(self.toolbar, PANEL)
        r = self.order
        if r.width:
            painter.rect(r, PANEL)
            margin = 39 if 'next' in self.moves or 'previous' in self.moves else 6
            title = self.title
            if r.width < 214:
                title = title.split('  ')[-1]
            painter.text(title, r.x+margin, r.y+11, max_width=r.width-2*margin, center=True)
        if self.credit.visible and self.caption and self.root.rect.width >= 680:
            r = self.credit.rect
            painter.rect(Rect(r.x, r.y+32, r.width, 24), PANEL)
            painter.text(self.caption, r.x+8, r.y+39, size=12, max_width=r.width-16)
        r = self.message
        if r.width:
            painter.rect(r, PANEL)
            end = self.retry.rect.x if self.retry.visible else (
                self.cancel.rect.x if self.cancel.visible else r.x+r.width)
            painter.text(self.status, r.x+8, r.y+11, max_width=end-r.x-12)
        self.root.draw(painter, self.router)
        hover = self.router.hover
        if hover is self.close and self.router.capture is None:
            r = self.close.rect
            a = self.root.rect
            # Prefer the same row, away from loading notices and image content.
            if r.x-142 >= max(a.x, self.order.x+self.order.width):
                tip = Rect(r.x-136, r.y+(r.height-26)/2, 128, 26)
            elif r.x+r.width-128 >= a.x and r.y-32 >= a.y:
                tip = Rect(r.x+r.width-128, r.y-32, 128, 26)
            else:
                return
            painter.rect(tip, PANEL)
            painter.text(hover.label, tip.x+5, tip.y+7, size=12, max_width=tip.width-10, center=True)
        elif hover and hover.key in self.moves and hover.visible and not self.message.width:
            detail = self.details.get(self.moves[hover.key])
            hint = HINTS[hover.key] + ('  ·  '+detail if detail else '')
            a = self.root.rect
            width = min(296, a.width-12)
            # Keep destination information off the road and away from the arrows.
            y = self.order.y-31 if self.order.width else self.ground_top-26
            lower = self.pad.y+self.pad.scale*.65 if self.pad else a.y+42
            if y >= lower:
                tip = Rect(a.x+(a.width-width)/2, y, width, 26)
                painter.rect(tip, PANEL)
                painter.text(hint, tip.x+5, tip.y+7, size=12, max_width=tip.width-10, center=True)
