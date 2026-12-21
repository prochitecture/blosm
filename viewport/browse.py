"""Responsive ordered and directional navigation. No provider or RNA dependencies."""
from dataclasses import dataclass
from math import pi

from .ground import DIRECTIONS, TURNS, GroundPad, directions
from .ui import Button, Checkbox, Container, HANDLED, PASS_THROUGH, Rect, Router, Slider, Widget

KEYS = {'UP_ARROW':'forward', 'DOWN_ARROW':'back', 'LEFT_ARROW':'left', 'RIGHT_ARROW':'right'}
ORDERED = {'previous':'left', 'next':'right'}
HINTS = {'previous':'Previous (Alt + Left)', 'next':'Next (Alt + Right)',
         'turn_left':'Turn left', 'turn_right':'Turn right', 'turn_around':'Turn around',
         'forward':'Move forward', 'back':'Move back', 'left':'Move left', 'right':'Move right'}


def navigation_fade(elapsed, duration, *, continuing=False, queued=False):
    """Return the endpoint to draw (True for destination) and its opacity."""
    fade = min(.1, duration/2)
    if fade <= 0:
        return True, 1.
    remaining = duration-elapsed
    incoming = remaining <= fade and not queued
    if incoming:
        alpha = 1.-remaining/fade
    else:
        alpha = 0. if continuing else 1.-elapsed/fade
    alpha = max(0., min(1., alpha))
    return incoming, alpha*alpha*(3.-2.*alpha)


class ExitButton(Button):
    def contains(self, x, y):
        r = self.rect
        radius = r.width/2
        return (x-r.x-radius)**2 + (y-r.y-radius)**2 <= radius**2

    def draw(self, painter, router):
        painter.button(self.rect, '', router.state(self), icon='CLOSE', circle=True)


class SourceAction(Button):
    """Reuse the normal button's focus, capture and release handling."""
    as_link = False
    link_size = 11

    def draw(self, painter, router):
        if self.as_link:
            painter.link(self.rect, self.label, router.state(self), self.link_size)
        else:
            super().draw(painter, router)


class GroundArrow(Button):
    pad = None
    direction = None

    def contains(self, x, y):
        return self.pad is not None and self.pad.contains(self.direction, x, y)

    def draw(self, painter, router):
        painter.ground_arrow(self.pad, self.direction, self in (router.hover, router.capture), self.key)


@dataclass(frozen=True)
class Attribution:
    """Optional source action, caption and always-readable attribution line."""
    action: str = ''
    caption: str = ''
    compact: str = ''
    text: str = ''
    required: bool = False
    as_link: bool = False


class BrowseControls:
    """The provider supplies an ordered list label and available moves.

    A target is opaque to the UI. A different provider can supply links instead
    of scene objects, and a different ordered list need not be a sequence.
    """
    def __init__(self, move, close, get_opacity, set_opacity, credit, retry, cancel,
                 *, get_lock=None, set_lock=None):
        self.move = move
        self.close = ExitButton('close', 'Exit viewer (Esc)', close)
        self.slider = Slider('opacity', 'Opacity', get_opacity, set_opacity)
        self.lock = Checkbox('lock', 'Lock camera', get_lock, set_lock) if set_lock else None
        self.credit = SourceAction('credit', '', credit, icon='EXTERNAL')
        self.retry = Button('retry', 'Retry', retry)
        self.cancel = Button('cancel', 'Cancel', cancel)
        self.arrows = {key: Button(key, '', lambda k=key: self.go(k), icon=direction.upper(),
                                   corners=(1,0,0,1) if key=='previous' else (0,1,1,0))
                       for key, direction in ORDERED.items()}
        self.arrows.update({key: GroundArrow(key, '', lambda k=key: self.go(k))
                            for key in DIRECTIONS + TURNS})
        self.counter = Widget('counter')
        self.navigation = Container('navigation', [self.counter, *self.arrows.values()])
        self.root = Container('viewer', [self.close, self.slider, self.credit, self.retry,
                                        self.cancel, self.navigation])
        if self.lock:
            self.root.children.append(self.lock)
        self.router = Router(self.root)
        self.navigation_alpha = 1.
        self.incoming = False
        self.shortcuts = None
        self.moves = {}
        self.turn_in_place = None
        self.directions = {}
        self.image = self.pad = None
        self.details = {}
        self.hints = {}
        self.title = self.status = self.caption = ''
        self.enabled = True
        self.attribution = Attribution()
        self.credit_box = Rect(0,0,0,0)
        self.order = self.toolbar = self.message = self.source_box = Rect(0,0,0,0)

    def set_shortcuts(self, moves=None):
        """While moving, route keys independently of the fading, inert buttons."""
        self.shortcuts = moves
        self.navigation.visible = moves is None
        if moves is None:
            self.navigation_alpha = 1.
            self.incoming = False
        else:
            for attr in ('focus', 'hover', 'capture'):
                if getattr(self.router, attr) in self.navigation.children:
                    setattr(self.router, attr, None)

    def go(self, key):
        if not self.enabled:
            return
        if self.shortcuts is not None:
            if key in self.shortcuts:
                self.move(self.shortcuts[key])
        elif key == 'turn_around' and self.turn_in_place:
            self.turn_in_place()
        elif key in self.moves:
            self.move(self.moves[key])

    def set_moves(self, moves, title, details=None, bearings=None, hints=None, *, turn_in_place=None):
        held = self.router.capture
        if held and held.key in self.arrows and moves.get(held.key) != self.moves.get(held.key):
            self.router.reset_capture()
        self.moves, self.title = moves, title
        self.turn_in_place = turn_in_place
        self.details = details or {}
        self.hints = dict(hints or {})
        angles = {key:(bearings or {}).get(key, i*pi/2)
                  for i,key in enumerate(DIRECTIONS) if key in moves}
        turns = set(TURNS).intersection(moves)
        if turn_in_place:
            turns.add('turn_around')
            self.hints['turn_around'] = 'Turn around  ·  180° in place'
        self.directions = directions(angles, turns)

    def layout(self, available, *, ready, enabled, status, pending, failed,
               image=None, credit='', caption='', attribution=None, measure=None):
        """Return whether all required credits fit, before rendering the image."""
        info = self.attribution = attribution or Attribution(credit, caption)
        credit, caption = info.action, info.caption
        credit_width = None
        if info.compact:
            compact = available.width < 468
            credit = info.compact if compact else credit
            credit_width = 168 if compact else 252
        self.credit.as_link = info.as_link
        self.root.rect = self.navigation.rect = available
        self.status, self.caption, self.enabled = status, caption, enabled
        pad = min(12., available.width/10, available.height/10)
        x, y = available.x+pad, available.y+pad
        w, h = available.width-2*pad, available.height-2*pad
        cx, top = x+w/2, y+h
        # Anchor to the usable area, including when a sidebar covers the region.
        size = min(30, w, h)
        self.close.visible = size >= 24
        self.close.rect = Rect(x+w-size, top-size, size, size)
        reserve = size+8
        left = x
        if self.lock:
            self.lock.visible = ready and h >= 68 and w-reserve >= 30
            width = 126 if w-reserve >= 126 else 30
            self.lock.label = 'Lock camera' if width > 30 else ''
            self.lock.rect = Rect(x,top-28,width,28)
            if self.lock.visible:
                left += width+8

        self.slider.visible = ready and self.slider.set_value is not None and w >= 144 and h >= 86
        tw = min(w, 184)
        self.toolbar = Rect(x, y, tw, 34) if self.slider.visible else Rect(0,0,0,0)
        self.slider.rect = Rect(x+5, y+5, tw-10, 24)

        # A report link and its optional capture date share a single row.
        # Reserve a full pointer target even though the text is small.
        link = info.as_link
        show_caption = caption and w >= 680 and h >= 100
        date_width = 16 + measure(caption) if link and show_caption else 0
        if link:
            credit_width = 14 + measure(credit, self.credit.link_size) + date_width
        together = w >= max(390, tw+8+(credit_width or 0)) or not self.slider.visible
        self.credit.visible = bool(credit) and w >= 145 and h >= (86 if together else 128)
        self.credit.label = credit
        cw = min(w, credit_width or (218 if w >= 680 else 180))
        cy = y if together else y+40
        left_edge = x+w-cw
        if link:
            self.caption_rect = Rect(left_edge, cy, date_width, 24 if date_width else 0)
            self.credit.rect = Rect(left_edge+date_width, cy, max(0, cw-date_width), 24)
            source_height = 24
        else:
            caption_height = 21 if self.credit.visible and show_caption else 0
            self.caption_rect = Rect(left_edge, cy+31, cw, caption_height)
            self.credit.rect = Rect(left_edge+5, cy+5, cw-10, 24)
            source_height = 34+caption_height
        self.source_box = Rect(left_edge, cy, cw, source_height) if self.credit.visible else Rect(0,0,0,0)
        # Center the sequence in the view while keeping both corner controls clear.
        has_steps = enabled and any(key in self.moves for key in ORDERED)
        cap = 24 if has_steps else 0
        # Reserve a digit cell per character so layout and pointer hits do
        # not depend on access to Blender's drawing context.
        ow = min(210, 2*cap + 16 + 8*len(self.title))
        ordered = (bool(self.title) and h >= 86 and x+w-reserve-left >= ow
                   and not (self.lock and self.lock.get_value()))
        ox = max(left, min(cx-ow/2, x+w-reserve-ow))
        self.order = Rect(ox, top-22, ow, 22) if ordered else Rect(0,0,0,0)
        self.counter.rect = Rect(ox+cap, top-22, ow-2*cap, 22)
        self.counter.visible = ordered
        self.arrows['previous'].rect = Rect(ox, top-22, cap, 22)
        self.arrows['next'].rect = Rect(ox+ow-cap, top-22, cap, 22)
        # Keep the counter centered at sequence endpoints. The inactive end
        # cap is drawn disabled and never participates in input or focus.
        for key in ORDERED:
            self.arrows[key].visible = ordered and has_steps
            self.arrows[key].enabled = key in self.moves

        row_top = top-36
        lower = max(y+self.toolbar.height, self.source_box.y+self.source_box.height)
        fits = not info.action or (self.credit.visible and (not credit_width or w >= credit_width))
        self.credit_box = Rect(0,0,0,0)
        if info.text:
            width = 24 + measure(info.text)
            # Stack the attribution above other controls when space is tight.
            ax, ay = x, y
            if self.slider.visible:
                ax, ay = x+w-width, lower+5
                if link and together and ax >= x+tw+8:
                    ay = cy+source_height+5
            elif self.credit.visible and w < width+12+cw:
                ay = lower+5
            if width <= w and ay+32 <= row_top:
                self.credit_box = Rect(ax, ay, width, 28)
                lower = max(lower, ay+28)
            else:
                fits = False
        has_message = bool(status) and w >= 105 and row_top-lower >= 40
        actions = (64 if failed else 0) + (76 if pending and ready else 0)
        mw = min(w, 540, 24 + 7*len(status) + actions)
        self.message = Rect(cx-mw/2, row_top-28, mw, 28) if has_message else Rect(0,0,0,0)
        self.retry.visible = has_message and failed
        self.cancel.visible = has_message and pending and ready
        self.cancel.label = 'Dismiss' if failed else 'Cancel'
        self.cancel.rect = Rect(self.message.x+self.message.width-77, self.message.y+3, 72, 22)
        self.retry.rect = Rect(self.cancel.rect.x-(64 if self.cancel.visible else -12), self.message.y+3, 60, 22)
        if self.retry.visible and self.cancel.visible and w < 144:
            self.retry.visible = False
        # Loading, retry and travel messages share the same overlay row.
        # Keep their appearance independent of arrow size and position.
        self.ground_top = row_top
        self.obstacles = [self.toolbar] if self.slider.visible else []
        if self.credit.visible:
            self.obstacles.append(self.source_box)
        if self.credit_box.width:
            self.obstacles.append(self.credit_box)
        self.image = None
        self.fit_ground(image or available)
        return fits or not info.required

    def fit_ground(self, image):
        """Track the last drawn image frame, also used to hit-test the next click."""
        if image == self.image:
            return
        self.image = image
        self.pad = GroundPad.fit(image, self.root.rect, self.ground_top, self.obstacles,
                                 around='turn_around' in self.directions)
        for key in DIRECTIONS + TURNS:
            arrow = self.arrows[key]
            arrow.visible = self.enabled and self.pad is not None and key in self.directions
            if arrow.visible:
                arrow.direction = self.directions[key]
                arrow.rect = self.pad.bounds(arrow.direction)
                # On short views keep the message and its buttons unobstructed.
                arrow.visible = not arrow.rect.overlaps(self.message)
            arrow.pad = self.pad if arrow.visible else None
        for attr in ('focus','hover','capture'):
            widget = getattr(self.router, attr)
            if widget and not (widget.visible and widget.enabled):
                setattr(self.router, attr, None)

    def covers(self, x, y):
        return (self.toolbar.contains(x,y) or (self.navigation.visible and self.order.contains(x,y))
                or self.source_box.contains(x,y) or self.credit_box.contains(x,y)
                or self.message.contains(x,y) or self.root.hit(x,y) is not None)

    def handle(self, event):
        if event.type == 'TAB':
            return PASS_THROUGH
        if (self.enabled and event.type in KEYS and not event.ctrl and not event.shift
                and self.router.capture is None):
            key = KEYS[event.type]
            if event.alt:
                key = 'next' if key in ('forward','right') else 'previous'
            elif 'turn_'+key in (self.shortcuts if self.shortcuts is not None else self.moves):
                key = 'turn_'+key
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
            painter.panel(self.toolbar)
        if self.navigation_alpha:
            with painter.fade(self.navigation_alpha):
                if self.order.width:
                    painter.panel(self.order)
                    painter.label(self.counter.rect, self.title)
                # Detached from normal drawing and hit testing during motion.
                if not self.navigation.visible:
                    self.navigation.draw(painter, self.router)
        if self.credit.visible:
            painter.panel(self.source_box)
            if self.caption_rect.height:
                painter.label(self.caption_rect, self.caption, small=True)
        box = self.credit_box
        if box.width:
            painter.panel(box)
            painter.text(self.attribution.text, box.x+10, box.y+9, size=12, color=painter.theme.panel.text)
        r = self.message
        if r.width:
            painter.panel(r)
            end = self.retry.rect.x if self.retry.visible else (
                self.cancel.rect.x if self.cancel.visible else r.x+r.width)
            painter.label(Rect(r.x+2, r.y, end-r.x-2, r.height), self.status, center=False, small=True)
        self.root.draw(painter, self.router)
        hover = self.router.hover
        if hover is None or self.router.capture is not None:
            return
        if hover is self.close:
            r = self.close.rect
            a = self.root.rect
            # Prefer the same row, away from loading notices and image content.
            left = self.lock.rect.x+self.lock.rect.width if self.lock and self.lock.visible else a.x
            if r.x-142 >= max(left, self.order.x+self.order.width):
                tip = Rect(r.x-136, r.y+(r.height-26)/2, 128, 26)
            elif r.x+r.width-128 >= a.x and r.y-32 >= a.y:
                tip = Rect(r.x+r.width-128, r.y-32, 128, 26)
            else:
                return
            hint = hover.label
        elif hover.visible and not self.message.width and (hover.key in self.hints or hover.key in self.moves):
            hint = self.hints.get(hover.key)
            if not hint:
                detail = self.details.get(self.moves[hover.key])
                hint = HINTS[hover.key] + ('  ·  '+detail if detail else '')
            a = self.root.rect
            width = min(320, a.width-12, 20+7*len(hint))
            # Keep destination information off the road and away from the arrows.
            y = self.order.y-31 if self.order.width else self.ground_top-26
            lower = self.pad.y+self.pad.scale*.65 if self.pad else a.y+42
            if y < lower:
                return
            tip = Rect(a.x+(a.width-width)/2, y, width, 26)
        else:
            return
        if not tip.overlaps(self.message) and not any(tip.overlaps(r) for r in self.obstacles):
            painter.tooltip(tip, hint)
