"""Small single-line editor and selectable popup. Clipboard and font metrics are injected."""
from .ui import Widget, Rect, HANDLED, PASS_THROUGH, ClickDrag


class TextField(Widget):
    focusable = edits_text = True

    def __init__(self, key, placeholder, changed, submit, navigate, clipboard, limit=240, *, corners=(1,1,1,1)):
        super().__init__(key)
        self.corners = corners
        self.placeholder, self.changed, self.submit = placeholder, changed, submit
        self.navigate, self.clipboard, self.limit = navigate, clipboard, limit
        self.value = ''
        self.anchor = self.caret = self.start = 0
        self.measure = lambda s: len(s)*8

    @property
    def selection(self):
        return sorted((self.anchor, self.caret))

    def move(self, to, select=False):
        self.caret = min(len(self.value), max(0, to))
        if not select:
            self.anchor = self.caret
        self.start = min(self.start, self.caret)
        # Keep the insertion point visible even in narrow fields.
        if self.measure(self.value[self.start:self.caret]) > self.rect.width-18:
            self.start = self.caret
        while self.start and self.measure(self.value[self.start-1:self.caret]) <= self.rect.width-18:
            self.start -= 1

    def replace(self, text):
        a, b = self.selection
        room = self.limit - len(self.value) + b-a
        text = ''.join(c for c in text[:self.limit] if c.isprintable())[:room]
        value = self.value[:a]+text+self.value[b:]
        if self.value != value:
            self.value = value
            self.move(a+len(text))
            self.changed(value)

    def set(self, value):
        self.anchor, self.caret = 0, len(self.value)
        self.replace(value)
        self.move(len(self.value))

    def index(self, x):
        x -= self.rect.x+7
        if x < 0:
            return self.start-1
        lo, hi = self.start, len(self.value)
        while lo < hi:
            mid = (lo+hi)//2
            left = self.measure(self.value[self.start:mid])
            right = self.measure(self.value[self.start:mid+1])
            if x < (left+right)*.5:
                hi = mid
            else:
                lo = mid+1
        return lo

    def handle(self, event, router):
        key = event.type
        if key == 'LEFTMOUSE':
            if event.value == 'PRESS':
                router.capture = self
                self.move(self.index(event.x), event.shift)
            elif event.value == 'RELEASE':
                router.capture = None
            return HANDLED
        if key == 'MOUSEMOVE' and router.capture is self:
            self.move(self.index(event.x), True)
            return HANDLED
        if router.focus is not self or 'MOUSE' in key or key.startswith(('TIMER','TRACKPAD','NDOF')):
            return PASS_THROUGH
        if event.value != 'PRESS':
            return HANDLED
        command = (event.ctrl or event.oskey) and not event.alt
        a, b = self.selection
        if command and key == 'A':
            self.anchor = 0
            self.move(len(self.value), True)
        elif command and key in ('X', 'C'):
            if a != b:
                self.clipboard(self.value[a:b])
                if key == 'X':
                    self.replace('')
        elif command and key == 'V':
            self.replace(self.clipboard() or '')
        elif key in ('RET','NUMPAD_ENTER'):
            self.submit()
        elif key in ('UP_ARROW', 'DOWN_ARROW'):
            self.navigate(1 if key == 'DOWN_ARROW' else -1)
        elif key in ('HOME','END'):
            self.move(0 if key == 'HOME' else len(self.value), event.shift)
        elif key in ('LEFT_ARROW','RIGHT_ARROW','BACK_SPACE','DEL'):
            direction = -1 if key in ('LEFT_ARROW','BACK_SPACE') else 1
            to = self.caret+direction
            if command:
                s = self.value[:self.caret][::-1] if direction < 0 else self.value[self.caret:]
                to = self.caret+direction*(len(s)-len(s.lstrip())+len(s.lstrip().partition(' ')[0]))
            if key in ('BACK_SPACE','DEL'):
                if a == b:
                    self.move(to, True)
                self.replace('')
            elif a != b and not event.shift:
                self.move(a if direction < 0 else b)
            else:
                self.move(to, event.shift)
        elif event.text and not command:
            self.replace(event.text)
        return HANDLED

    def draw(self, painter, router):
        r = self.rect
        focused = router.focus is self
        style = painter.theme.button['HOVER' if focused else 'NORMAL']
        painter.rounded_rect(r, style.background, 4, outline=style.outline, corners=self.corners)
        with painter.clip(r):
            def pos(i):
                return r.x+7+self.measure(self.value[self.start:max(i,self.start)])
            if focused:
                a, b = self.selection
                painter.rect(Rect(pos(a), r.y+4, pos(b)-pos(a), r.height-8), (.2,.45,.85,.55))
                painter.rect(Rect(pos(self.caret), r.y+5, 1, r.height-10), style.text)
            label = self.value[self.start:] if self.value else ('' if focused else self.placeholder)
            painter.label(r, label, center=False, color=style.text)


class Choices(Widget):
    """Fixed-height rows. The caller may keep keyboard focus on a text field."""
    def __init__(self, key, choose):
        super().__init__(key)
        self.choose = choose
        self.reset([])

    def reset(self, labels, disabled=()):
        self.labels, self.disabled = labels, set(disabled)
        self.selected, self.first, self.press = -1, 0, None
        self.visible = bool(labels)

    def layout(self, rect, row=30):
        self.row = row
        self.count = max(0, min(len(self.labels), int(rect.height//row)))
        height = self.count*row
        self.rect = Rect(rect.x, rect.y+rect.height-height, rect.width, height)
        self.first = min(self.first, len(self.labels)-self.count)
        if self.count and self.selected>=0:
            self.first = max(self.selected-self.count+1,min(self.first,self.selected))
        self.visible = self.count > 0

    def index(self, y):
        return self.first+int((self.rect.y+self.rect.height-y)//self.row)

    def navigate(self, step):
        if not self.visible:
            return
        i = self.selected if self.selected >= 0 else (-1 if step > 0 else 0)
        for _ in self.labels:
            i = (i+step)%len(self.labels)
            if i not in self.disabled:
                self.selected = i
                self.first = max(i-self.count+1, min(i, self.first))
                return

    def handle(self, event, router):
        if 'MOUSE' not in event.type and not event.type.startswith('TRACKPAD'):
            return PASS_THROUGH
        i = self.index(event.y)
        if event.type in ('WHEELUPMOUSE','WHEELDOWNMOUSE'):
            self.first = min(len(self.labels)-self.count,
                             max(0, self.first+(1 if event.type=='WHEELDOWNMOUSE' else -1)))
        elif event.type == 'LEFTMOUSE' and event.value == 'PRESS':
            self.press, router.capture = ClickDrag(event, 4), self
        elif self.press and router.capture is self:
            if event.type == 'MOUSEMOVE':
                self.press.move(event.x, event.y)
            elif event.type == 'LEFTMOUSE' and event.value == 'RELEASE':
                router.capture = None
                if (self.press.release(event.x, event.y) and self.contains(event.x,event.y)
                        and self.index(self.press.press.y) == i and i not in self.disabled and i < len(self.labels)):
                    self.choose(i)
                self.press = None
        return HANDLED

    def draw(self, painter, router):
        r = self.rect
        painter.rounded_rect(r, (*painter.theme.panel.background[:3],1.), 4)
        for j in range(self.count):
            i = self.first+j
            row = Rect(r.x, r.y+r.height-(j+1)*self.row, r.width, self.row)
            self.draw_row(painter, router, row, i)

    def draw_row(self, painter, router, row, i):
        style = painter.theme.button['DISABLED' if i in self.disabled else
                                     'PRESSED' if i == self.selected else 'NORMAL']
        if i == self.selected:
            painter.rect(row, style.background)
        painter.label(row, self.labels[i], center=False, color=style.text)
