"""Responsive news column, single horizontal story, or explicit compact popup."""
from collections import OrderedDict
from datetime import datetime, timezone
from time import monotonic
import bpy

from ..viewport.cards import Scroll,lines
from ..viewport.raster import Raster
from ..viewport.ui import Button, Rect
from .model import CHANNELS,enabled,thumbnail
from .runtime import current,cards


def placement(r, font):
    column = max(280, 20*font)
    strip = max(100, 5*font+32)
    if r.width>=640+column and r.height>=420:
        return 'column',column
    if r.width>=640 and r.height>=420+strip:
        return 'strip',strip
    return 'compact',0


class NewsButton(Button):
    unread = False

    def draw(self,painter,router):
        super().draw(painter,router)
        if self.unread:
            r = self.rect
            painter.rounded_rect(Rect(r.x+r.width-10,r.y+r.height-10,9,9),
                                 (1.,.51,.12,1.),4.5,outline=painter.theme.panel.background)


class News(Scroll):
    def __init__(self,host):
        super().__init__('news')
        self.host = host
        self.button = NewsButton('news','',self.toggle,icon='NEWS')
        self.data = current()
        self.stories = cards(host.prefs)
        self.collapsed = not self.stories
        self.popup = False
        self.images = OrderedDict()
        self.broken = set()
        self.rows = []
        self.horizontal = False
        self.snapshot = self.identity()
        self.check_due = True
        self.since = monotonic()
        self.pending = []
        self.anchor = None

    def identity(self):
        return (self.data.revision,datetime.now(timezone.utc).date(),
                tuple(enabled(self.host.prefs,k) for k in CHANNELS))

    def toggle(self):
        if self.popup:
            self.popup = False
        elif self.style in ('compact','strip') and not (self.style=='strip' and self.collapsed):
            self.popup = True
        else:
            self.collapsed = not self.collapsed
        self.host.layout(self.host.session.frame)

    def layout(self,r,footer_height=0):
        self.style,size = placement(r,self.host.font)
        self.visible = False
        self.button.visible = False
        self.host.news_width = 0
        if not self.stories or r.width<365 or r.height<270:
            self.popup = False
            self.rows = []
            return r
        canvas = r
        if not self.collapsed and self.style=='column':
            self.rect = Rect(r.x,r.y,size,r.height)
            canvas = Rect(r.x+size,r.y,r.width-size,r.height)
            self.visible = True
            self.popup = False
        elif not self.collapsed and self.style=='strip':
            self.rect = Rect(r.x,r.y+r.height-size,r.width,size)
            canvas = Rect(r.x,r.y,r.width,r.height-size)
            self.visible = True
        if self.popup:
            canvas = r
            w = min(r.width-28,338)
            bottom = max(60,footer_height+4)
            self.rect = Rect(r.x+r.width-w-12,r.y+bottom,w,r.height-bottom-57)
            self.visible = True
        self.horizontal = self.style=='strip' and not self.popup
        if self.popup or not self.visible or self.horizontal:
            self.button.visible = True
            self.host.news_width = 37
            self.button.rect = Rect(canvas.x+canvas.width-79,canvas.y+canvas.height-42,32,32)
            self.badge()
        if self.visible:
            self.reflow()
        return canvas

    def badge(self):
        unseen = any(c.severity or c.id not in self.data.read for c in self.stories)
        self.button.unread = unseen
        self.hint = 'Unread news or update available' if unseen else "What's new"

    def reflow(self):
        r = self.rect
        h = self.host
        self.rows,self.actions = [],[]
        self.since = monotonic()
        self.line = max(17,h.font+4)
        head = 0 if self.horizontal else 42
        self.body = Rect(r.x,r.y,r.width,r.height-head)
        self.close = Rect(r.x+r.width-36,r.y+r.height-35,28,28)
        self.actions.append((self.close,('close',)))
        if self.horizontal:
            self.maximum = 0
            self.prepare(self.stories[0],Rect(r.x+8,r.y+6,r.width-52,r.height-12))
            return
        sizes = []
        for c in self.stories:
            picture = 122 if c.image and c.id not in self.broken else 0
            sizes.append(61+picture+self.line*(3 if c.severity=='Patch' else 6))
        self.maximum = max(0,sum(sizes)+5-self.body.height)
        if self.anchor:
            index = next((i for i,c in enumerate(self.stories) if c.id==self.anchor),0)
            self.offset = sum(sizes[:index])
            self.anchor = None
        self.offset = min(self.maximum,self.offset)
        top = self.body.y+self.body.height+self.offset
        for c,size in zip(self.stories,sizes):
            box = Rect(r.x+8,top-size+5,r.width-21,size-8)
            if box.overlaps(self.body):
                self.prepare(c,box)
            top -= size

    def prepare(self, c, box):
        x,y,w,height = box.x+9,box.y+6,box.width-18,box.height-12
        picture = None
        if c.image and c.id not in self.broken:
            if self.horizontal:
                picture = Rect(x,y,140,height)
                x,w = x+152,w-152
            else:
                picture = Rect(x,y+height-118,w,118)
                height -= 122
        measure = self.host.measure
        line = self.line
        text = []
        top = y+height
        if self.horizontal:
            w -= 134
            buttons = [Rect(x+w+10,y+height/2-13+(len(c.links)-1)*16-i*32,124,27)
                       for i in range(len(c.links))]
            close = None
        else:
            buttons = [Rect(x+i*(w+4)/len(c.links),y,(w+4)/len(c.links)-4,26)
                       for i in range(len(c.links))]
            close = Rect(x+w-24,top-23,24,24)
            if self.body.contains(close.x,close.y) and self.body.contains(close.x,top-1):
                self.actions.append((close,('dismiss',c.id)))
            y += 30
        kind = c.severity+' update' if c.severity else c.kind.replace('_',' ').title()
        for value,count,small in ((kind,1,True),(c.title,1 if self.horizontal or c.severity=='Patch' else 2,False),
                                  (c.description,3,True)):
            for s in lines(value,measure,w-10-(26 if close and value==kind else 0),count):
                if top-line<y-2:
                    break
                top -= line
                text.append((Rect(x,top,w,line),s,small))
        for button,(_,url) in zip(buttons,c.links):
            if button.y>=self.body.y and button.y+button.height<=self.body.y+self.body.height:
                self.actions.append((button,('link',c.id,url)))
        self.rows.append((c,box,picture,text,buttons,close))

    def activate(self,action):
        if action[0]=='link':
            self.pending.append((action[1],False))
            bpy.ops.wm.url_open(url=action[2])
        elif action[0]=='dismiss':
            self.pending.append((action[1],True))
        else:
            if self.popup:
                self.popup = False
            else:
                self.collapsed = True
            self.host.layout(self.host.session.frame)
        self.host.session.invalidate()

    def flush(self):
        while self.pending:
            key,dismiss = self.pending.pop()
            self.data.mark([key],dismiss)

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
            self.snapshot = state
            if self.rows and not self.horizontal:
                self.anchor = self.rows[0][0].id
            self.stories = cards(h.prefs)
            for ref in self.images.values():
                if ref:
                    ref.release()
            self.images.clear()
            self.broken.clear()
            h.layout(h.session.frame)
            h.session.invalidate()
        if not self.visible:
            return False
        if self.since and monotonic()-self.since>1:
            self.data.mark([c.id for c,box,*_ in self.rows
                            if box.y+box.height/2>=self.body.y and box.y+box.height/2<=self.body.y+self.body.height])
            self.since = None
            self.badge()
            h.session.invalidate()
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
                    self.reflow()
                h.session.invalidate()
                return True
        return False

    def draw(self,painter,router):
        r = self.rect
        painter.rounded_rect(r,(*painter.theme.panel.background[:3],1),6)
        if not self.horizontal:
            painter.label(Rect(r.x+10,r.y+r.height-38,r.width-54,34),"What's new",center=False)
        with painter.clip(self.body):
            for c,box,picture,text,buttons,close in self.rows:
                painter.rounded_rect(box,(*painter.theme.button['NORMAL'].background[:3],.48),6)
                if picture and self.images.get(c.id):
                    painter.image(self.images[c.id],picture)
                for rect,label,small in text:
                    painter.label(rect,label,small=small,center=False)
                for rect,(label,url) in zip(buttons,c.links):
                    painter.button(rect,label,'HOVER' if self.hover==('link',c.id,url) else 'NORMAL')
                if close:
                    painter.button(close,'',icon='CLOSE')
            self.draw_scrollbar(painter)
        painter.button(self.close,'',icon='CLOSE')

    def dispose(self):
        self.flush()
        self.data.cancel(self.host.queue)
        for ref in self.images.values():
            if ref:
                ref.release()
        self.images.clear()
