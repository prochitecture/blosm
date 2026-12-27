"""Left-side news column or compact popup inside the map viewport."""
from collections import OrderedDict
from dataclasses import dataclass
from datetime import datetime, timezone
import bpy

from ..viewport.cards import Scroll,lines
from ..viewport.raster import Raster
from ..viewport.ui import Button, Rect
from .model import CHANNELS,enabled,thumbnail
from .runtime import current,cards


@dataclass
class CardLayout:
    kind: str
    tag_width: float
    picture_height: int
    title: list
    description: list
    height: float


def placement(r, font):
    column = min(max(280,20*font),max(228,round(.30*r.width)))
    # Leave room for the map controls and a 224-high canvas even with the
    # two-row footer (72) and Google attribution (44).
    if r.width>=440+column and r.height>=340:
        return 'column',column
    return 'compact',column


class NewsButton(Button):
    release_available = False

    def draw(self,painter,router):
        super().draw(painter,router)
        if self.release_available:
            r = self.rect
            painter.rounded_rect(Rect(r.x+r.width-10,r.y+r.height-10,9,9),
                                 (1.,.51,.12,1.),4.5,outline=painter.theme.panel.background)


class News(Scroll):
    def __init__(self,host):
        super().__init__('news')
        self.host = host
        self.button = NewsButton('news','',self.toggle,icon='NEWS')
        self.data = current()
        self.stories = cards(self.data,host.prefs)
        # Point picking keeps its own layout and never counts as area selection.
        self.collapsed = host.point is None or not self.stories
        self.popup = False
        self.images = OrderedDict()
        self.broken = set()
        self.rows = []
        self.snapshot = self.identity()
        self.check_due = True
        self.pending_dismissals = []
        self.anchor = None

    def identity(self):
        return (self.data.revision,datetime.now(timezone.utc).date(),
                tuple(enabled(self.host.prefs,k) for k in CHANNELS))

    def toggle(self):
        if self.style=='compact':
            self.popup = not self.popup
        else:
            self.collapsed = not self.collapsed
        self.host.layout(self.host.session.frame)

    def layout(self,r,footer_height=0,*,restore=None):
        self.style,size = placement(r,self.host.font)
        self.visible = False
        self.button.visible = False
        self.host.news_width = 0
        if not self.stories or r.width<365 or r.height<270:
            self.popup = False
            self.button.release_available = False
            self.rows,self.actions = [],[]
            return r
        canvas = r
        if restore:
            self.collapsed = self.style=='compact'
            self.popup = self.collapsed and restore=='compact'
        if self.style=='column':
            if self.popup:
                # Keep an explicitly opened compact list visible across resize.
                self.popup = False
                self.collapsed = False
            if not self.collapsed:
                self.rect = Rect(r.x,r.y,size,r.height)
                canvas = Rect(r.x+size,r.y,r.width-size,r.height)
                self.visible = True
        elif self.popup:
            # Keep the map exit accessible even on the narrowest supported view.
            w = min(r.width-140,size)
            bottom = footer_height or 60
            self.rect = Rect(r.x,r.y+bottom,w,r.height-bottom)
            self.visible = True
        if not self.visible:
            self.button.visible = True
            self.host.news_width = 37
            self.button.rect = Rect(canvas.x+10,canvas.y+canvas.height-43,32,32)
            self.button.release_available = any(c.kind=='update' for c in self.stories)
            self.hint = 'Blosm update available' if self.button.release_available else "What's new"
        if self.visible:
            self.reflow(rewrap=True)
        return canvas

    def wrap(self,c,width):
        h = self.host
        scale = h.session.frame.scale
        def small(value):
            return h.session.painter.measure(value,scale,h.font-1)

        kind = c.severity+' update' if c.severity else c.kind.replace('_',' ').title()
        tag_width = small(kind)+14
        picture_height = 118 if c.image and c.id not in self.broken else 0
        # Without a thumbnail, the tag and dismiss button flank the title.
        if c.severity and not picture_height and h.measure(c.title)>width-tag_width-40:
            kind = c.severity
            tag_width = small(kind)+14
        title_width = width if picture_height else width-tag_width-28
        title = lines(c.title,h.measure,title_width-12,2)
        description = lines(c.description,small,width-12,3)
        heading = (picture_height+5+self.line if picture_height else max(24,self.line))
        heading += (len(title)-1)*self.line
        # Vertical padding, heading, body copy, gap above actions and buttons.
        height = 12+heading+2+len(description)*self.line+6+26
        return CardLayout(kind,tag_width,picture_height,title,description,height)

    def reflow(self,*,rewrap=False):
        r = self.rect
        self.rows,self.actions = [],[]
        self.body = Rect(r.x,r.y,r.width,r.height-42)
        self.close = Rect(r.x+8,r.y+r.height-35,28,28)
        self.actions.append((self.close,('close',)))
        # Scrolling only moves cards. Reuse the measured lines and heights.
        if rewrap:
            self.line = max(17,self.host.font+5)
            self.layouts = [self.wrap(c,r.width-21-18) for c in self.stories]
        sizes = [layout.height+8 for layout in self.layouts]
        self.maximum = max(0,sum(sizes)+5-self.body.height)
        if self.anchor:
            index = next((i for i,c in enumerate(self.stories) if c.id==self.anchor),0)
            self.offset = sum(sizes[:index])
            self.anchor = None
        self.offset = min(self.maximum,self.offset)
        top = self.body.y+self.body.height+self.offset
        for c,layout in zip(self.stories,self.layouts):
            box = Rect(r.x+8,top-3-layout.height,r.width-21,layout.height)
            if box.overlaps(self.body):
                self.prepare(c,box,layout)
            top -= layout.height+8

    def prepare(self, c, box, layout):
        x,y,w,height = box.x+9,box.y+6,box.width-18,box.height-12
        top = y+height
        tag = Rect(x,top-23,layout.tag_width,22)
        close = Rect(x+w-24,top-24,24,24)
        if self.body.contains(close.x,close.y) and self.body.contains(close.x,top-1):
            self.actions.append((close,('dismiss',c.id)))
        picture = None
        if layout.picture_height:
            picture = Rect(x,top-layout.picture_height,w,layout.picture_height)
            top = picture.y-5
        text = []
        for i,label in enumerate(layout.title):
            line = self.line if picture or i else max(24,self.line)
            top -= line
            rect = Rect(x,top,w,line) if picture else Rect(x+tag.width,top,w-tag.width-28,line)
            text.append((rect,label,False))
        top -= 2
        for label in layout.description:
            top -= self.line
            text.append((Rect(x,top,w,self.line),label,True))
        buttons = [Rect(x+i*(w+4)/len(c.links),y,(w+4)/len(c.links)-4,26)
                   for i in range(len(c.links))]
        for button,(_,url) in zip(buttons,c.links):
            if button.y>=self.body.y and button.y+button.height<=self.body.y+self.body.height:
                self.actions.append((button,('link',c.id,url)))
        self.rows.append((c,box,picture,text,buttons,close,tag,layout.kind))

    def activate(self,action):
        if action[0]=='link':
            bpy.ops.wm.url_open(url=action[2])
        elif action[0]=='dismiss':
            self.pending_dismissals.append(action[1])
        else:
            if self.popup:
                self.popup = False
            else:
                self.collapsed = True
            self.host.layout(self.host.session.frame)
        self.host.session.invalidate()

    def flush(self):
        if self.pending_dismissals:
            self.data.dismiss(self.pending_dismissals)
            self.pending_dismissals.clear()

    def tick(self, allow_images):
        h = self.host
        if self.check_due:
            self.check_due = False
            self.data.refresh(h.queue,h.prefs,h.online)
        self.flush()
        state = self.identity()
        if not any(state[-1]) and not getattr(self.data,'manual',False):
            self.data.cancel(h.queue)
        if self.snapshot!=state and not h.capturing:
            # At the top, show newly arrived releases above cached stories.
            if self.rows and self.offset>0:
                self.anchor = self.rows[0][0].id
            self.stories = cards(self.data,h.prefs)
            self.snapshot = state
            if not self.stories:
                # When a new story arrives, show the button without moving the map.
                self.collapsed = True
                self.offset = 0
                self.anchor = None
            for ref in self.images.values():
                if ref:
                    ref.release()
            self.images.clear()
            self.broken.clear()
            h.layout(h.session.frame)
            h.session.invalidate()
        if not self.visible:
            return False
        if allow_images:
            # Pin at most eight visible thumbnails even on very tall screens.
            # Cycling a ninth through the cache would redraw forever at idle.
            visible = [c for c,box,picture,*_ in self.rows if picture and picture.overlaps(self.body)][:8]
            for c in visible:
                if c.id in self.images:
                    self.images.move_to_end(c.id)
                    continue
                if len(self.images)>=8:
                    pinned = {entry.id for entry in visible}
                    victim = next(key for key in self.images if key not in pinned)
                    self.images.pop(victim).release()
                try:
                    self.images[c.id] = Raster(*thumbnail(c.image))
                except Exception:
                    self.broken.add(c.id)
                    self.reflow(rewrap=True)
                h.session.invalidate()
                return True
        return False

    def draw(self,painter,router):
        r = self.rect
        # Only the background extends behind Blender's header. Keep the title,
        # collapse arrow and scroll targets inside the interactive area.
        region = painter.frame.region
        painter.backdrop((*painter.theme.panel.background[:3],1),
                         Rect(r.x,r.y,r.width,region.y+region.height-r.y))
        painter.label(Rect(r.x+44,r.y+r.height-38,r.width-54,34),"What's new",center=False)
        with painter.clip(self.body):
            for c,box,picture,text,buttons,close,tag,kind in self.rows:
                painter.rounded_rect(box,(*painter.theme.button['NORMAL'].background[:3],.48),6)
                if picture and self.images.get(c.id):
                    painter.image(self.images[c.id],picture)
                painter.rounded_rect(tag,(*painter.theme.panel.background[:3],.96),5)
                painter.label(tag,kind,small=True)
                for rect,label,small in text:
                    painter.label(rect,label,small=small,center=False)
                for rect,(label,url) in zip(buttons,c.links):
                    painter.button(rect,label,'HOVER' if self.hover==('link',c.id,url) else 'NORMAL')
                painter.button(close,'',icon='CLOSE')
            self.draw_scrollbar(painter)
        painter.button(self.close,'',icon='LEFT')

    def dispose(self):
        self.flush()
        self.data.cancel(self.host.queue)
        for ref in self.images.values():
            if ref:
                ref.release()
        self.images.clear()
