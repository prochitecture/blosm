"""One opaque map in the invoking 3D View. All IO and decoding happens in tick."""
from copy import copy
from math import cos, radians, log10, floor, tau
from time import monotonic

import bpy
from ..downloads.preview import Queue
from ..imagery.image_data import image_info
from ..progressive.blender import is_busy
from ..viewport.fields import Choices
from ..viewport.raster import Raster
from ..viewport.session import Surface
from ..viewport_content.panel import News
from ..viewport.ui import Button, ClickDrag, Container, HANDLED, PASS_THROUGH, Rect, Router
from .area import Draft, RADIUS, dimensions, distance, footer, read, stored, unchanged
from .geo import View, Zoom, project, inverse
from .google import Google, STYLES, api_key
from .runtime import preferences, tile_cache, target
from .sources import maps, layers, unavailable
from .tiles import Tiles
from .search import Bar


def upload(data, side):
    info = image_info(data)
    if info[:2] != (side,side):
        raise ValueError('Incorrect tile dimensions')
    return Raster(data,info)


class Map(Surface):
    zoom_delay = .08
    close_label = 'Cancel map selection'
    escape_inside_only = True
    applying = False
    drag = tiles = queue = None
    status = ''
    layer = ''
    blocked = False

    def __init__(self, *, source='osm', layer='', point=None, provider=None, center=None):
        if source not in maps.entries:
            raise ValueError('Map provider unavailable')
        self.source = maps.entries[source]
        self.point,self.provider,self.center = point,provider,center
        self.requires_object_mode = provider is not None
        self.layer = layer
        self.view = None
        self.motion = None

    @property
    def display(self):
        return self.motion.display if self.motion else self.view

    @property
    def animating(self):
        return bool(self.zooming or (self.tiles and self.tiles.fades))

    @property
    def zooming(self):
        # A new selection must stay under the pointer until it is released.
        return self.motion is not None and (not self.drag or self.tiles.panning)

    def attach(self, session):
        super().attach(session)
        session.hide_view_controls()
        settings = session.scene.blosm
        self.owner = target(settings)
        if not self.owner and not self.point:
            raise RuntimeError('Choose an import that uses an extent')
        self.draft = None if self.point else Draft(read(settings))
        self.prefs = preferences()
        self.google = ()
        self.confirm = None
        self.queue = Queue(settings.downloadWorkers if settings.concurrentDownloads else 1, keep_alive=30.)
        self.tiles = Tiles(session,self.queue,tile_cache(self.prefs),upload)
        if self.point:
            self.point.attach(session,self.queue)
        self.root = Container('map')
        self.router = Router(self.root)
        def button(key,label,fn,icon=None):
            b = Button(key,label,fn,icon=icon)
            self.root.children.append(b)
            return b
        self.exit = button('exit','',session.request_close,'CLOSE')
        self.credit = button('credit','',lambda:bpy.ops.wm.url_open(url=self.source.attribution[1]))
        self.zoom_in = button('plus','+',lambda:self.zoom(1))
        self.zoom_out = button('minus','−',lambda:self.zoom(-1))
        self.retry = button('retry','Retry',self.retry_map)
        self.source_button = button('source','Map',self.source_menu,'DOWN')
        self.mode = button('mode','Pan',self.toggle)
        self.fit = button('fit','Fit',self.fit_draft)
        self.use = button('use','Use view',self.use_view)
        self.apply = button('apply','Select area',self.commit,'CHECK')
        self.news = News(self)
        self.root.children.append(self.news.button)
        self.menu = Choices('sources', self.choose)
        self.search = Bar(self)
        self.root.children.append(self.search)
        self.root.children.append(self.menu)
        self.root.children.append(self.news)
        self.online = bpy.app.online_access
        self.services = None

    @property
    def capturing(self):
        return bool(self.drag or self.router.capture)

    def validation(self):
        if self.point:
            return self.point.status
        settings = self.session.scene.blosm
        if target(settings) != self.owner:
            return 'Import target changed. Reopen the map'
        if not unchanged(settings,self.draft.original):
            return 'Extent edited elsewhere. Reopen the map'
        error = self.draft.error()
        if not error:
            check = getattr(self.owner[1],'validate_extent',None)
            if check:
                try:
                    error = check(stored(self.draft.bounds))
                except Exception:
                    return 'Unsupported area for this provider'
        return error

    def commit(self):
        if self.point or self.validation():
            return
        self.applying = True
        try:
            with self.session.context():
                bpy.ops.blosm.apply_map_extent()
        finally:
            self.applying = False

    def toggle(self):
        self.draft.mode = self.mode.label
        self.mode.label = 'Draw' if self.draft.mode == 'Pan' else 'Pan'

    def fit_draft(self):
        if not self.draft.error():
            start = copy(self.display)
            self.fit_bounds()
            self.move_from(start)

    def fit_bounds(self):
        if self.footer:
            self.view.fit(self.draft.bounds,top=92,bottom=18)
        else:
            self.view.fit(self.draft.bounds)

    def use_view(self):
        self.draft.use_view(self.display)
        self.refresh()

    def source_menu(self):
        self.search.service.clear()
        self.confirm = None
        self.options = [(s,('✓ ' if s is self.source else '')+s.name,unavailable(s,self.prefs))
                        for s in maps.all()+self.google]
        self.options += [(l,('✓ ' if l.id==self.layer else '')+l.name,
                          '' if l.id in self.source.layers else 'Unsupported on this map') for l in layers.all()]
        self.menu.reset([name+(' · '+reason if reason else '') for _,name,reason in self.options],
                        [i for i,(_,_,reason) in enumerate(self.options) if reason])
        self.layout_menu()

    def choose(self,i):
        if self.confirm:
            item,self.confirm = self.confirm,None
            self.menu.reset([])
            if i not in (2,3,4) or item not in self.google or item.unavailable(self.prefs):
                return
            item.confirmed = True
            item.gpu_cache = i in (2,3)
            item.viewport_cache = i==3
        else:
            item = self.options[i][0]
            if item in self.google and not item.confirmed:
                self.confirm = item
                self.menu.reset(['Confirm permitted use and caching',item.name+' for area selection',
                                 'Session GPU cache only','Session GPU and viewport cache',
                                 'Open without caching','Cancel'],[0,1])
                self.layout_menu()
                return
        self.menu.reset([])
        self.status = ''
        if item in maps.all()+self.google:
            self.source = item
        elif item in layers.all():
            self.layer = '' if self.layer==item.id else item.id
        self.layout(self.session.frame)

    def layout_menu(self):
        r = self.view.rect
        self.menu.layout(Rect(r.x+10,r.y+4,min(345,r.width-20),max(0,r.height-91)),
                         row=30 if r.height>=211 else 22)

    def measure(self, text):
        return self.session.painter.measure(text,self.session.frame.scale,self.font)

    def layout(self, frame):
        self.font = bpy.context.preferences.ui_styles[0].widget.points+1
        self.root.rect = frame.available
        key = '' if self.point else api_key(self.prefs)
        if key!=(self.google[0].key if self.google else ''):
            self.google = tuple(Google(style,key) for style in STYLES) if key else ()
            self.menu.reset([])
        if self.source not in self.google:
            self.source = maps.entries.get(self.source.id) or maps.default
        if self.layer and (self.layer not in layers.entries or self.layer not in self.source.layers):
            self.status,self.layer = 'Layer unavailable on this map',''
        services = self.identity()
        self.credit.label = self.source.attribution[0]
        cw = self.measure(self.credit.label)+22
        # A floating news list uses the full width above the area controls.
        self.footer = footer(frame.available,cw) if self.draft else None
        r = self.news.layout(frame.available,self.footer.bar.height if self.footer else 0)
        if self.draft and r != frame.available:
            self.footer = footer(r,cw)
        canvas = self.footer.canvas if self.footer else r
        self.copyright = None
        if isinstance(self.source,Google) and self.footer and canvas.height>=224:
            self.copyright = Rect(canvas.x,canvas.y,canvas.width,44)
            canvas = Rect(canvas.x,canvas.y+44,canvas.width,canvas.height-44)
        if self.view is None:
            self.view = View(canvas)
            self.view.configure(self.source)
            if self.center and self.center.valid():
                self.view.center = project(self.center)
                self.view.zoom = 15
            elif self.draft and not self.draft.error():
                self.fit_bounds()
        if self.motion and (self.view.rect!=canvas or services!=self.services):
            self.motion = None
        self.services = services
        self.view.rect = canvas
        self.view.configure(self.source)
        x,y,w,h = r.x,r.y,r.width,r.height
        right,top = x+w-10,y+h-10
        self.blocked = w < cw+20 or h < 180
        self.exit.rect = Rect(max(x,right-32),max(y,top-32),min(32,w),min(32,h))
        if self.footer:
            self.credit.rect = self.footer.credit
            self.apply.rect = self.footer.apply
            self.scale_box = self.footer.scale
        else:
            self.credit.rect = Rect(x+10,y+10,min(cw,w-20),27)
            self.apply.rect = Rect(right-124,y+(10 if w>cw+165 else 43),124,32)
            self.scale_box = Rect(x+16+cw,y+10,112,27) if w>cw+320 else None
        self.credit.visible = not self.blocked
        self.mode.rect = Rect(x+10,top-71,62,29)
        self.fit.rect = Rect(x+75,top-71,50,29)
        self.use.rect = Rect(x+128,top-71,86,29)
        self.source_button.label = self.source.name if self.source in self.google and w>=445 else 'Map'
        self.source_button.rect = Rect(x+218,top-71,158 if self.source_button.label!='Map' else 75,29)
        self.zoom_in.rect = Rect(right-32,top-74,32,31)
        self.zoom_out.rect = Rect(right-32,top-107,32,31)
        for b in (self.mode,self.use,self.fit,self.zoom_in,self.zoom_out,self.source_button):
            b.visible = not self.blocked and h>=220 and w>=285
        self.apply.visible = not self.blocked and h>=180
        self.source_button.visible &= w>=360 and bool(self.google or len(maps.all())>1 or layers.all())
        if self.point:
            self.mode.visible = self.fit.visible = self.use.visible = self.apply.visible = False
            self.source_button.visible &= self.provider is None
        self.notice = Rect(x+10,top-109,min(365,w-60),30)
        self.retry.rect = Rect(self.notice.x+self.notice.width-68,self.notice.y+2,66,26)
        self.search.service.configure(self.source)
        self.search.layout()
        self.layout_menu()
        if self.router.focus not in self.root.leaves():
            self.router.focus = None
        self.plan()

    def identity(self):
        key_changed = not self.point and api_key(self.prefs)!=(self.google[0].key if self.google else '')
        return (self.source,self.layer,maps.all(),layers.all(),getattr(self.prefs,'mapTiles',None),key_changed,
                unavailable(self.source,self.prefs))

    def plan(self, *, panning=False):
        self.tiles.plan(self.view,self.source,self.layer,self.prefs,panning=panning,motion=self.motion)
        if self.blocked or self.services[-1]:
            self.queue.retain('tile')
            self.tiles.sent.clear()
            self.tiles.ready.clear()
            self.tiles.visible.clear()
        self.tiles.compose(self.display,self.motion)
        self.refresh()
        if not panning:
            self.session.next_poll = 0.

    def refresh(self):
        old = getattr(self,'message',None)
        self.warning = self.validation()
        self.apply.enabled = self.draft is not None and not self.warning
        self.fit.enabled = self.draft is not None and not self.draft.error()
        failure = next(iter(self.tiles.failed.values()),'')
        if isinstance(self.source,Google):
            failure = self.source.error or failure
        retry = (self.point and self.point.retryable) or (failure and not self.warning)
        self.retry.visible = bool(retry) and not self.blocked and self.root.rect.height>=260
        self.message = self.warning or self.status or self.services[-1] or (
            'Waiting for import…' if self.queue.waiting else failure)
        if isinstance(self.source,Google) and not self.message:
            if not self.online:
                self.message = 'Offline in Blender'
            elif self.source.pending and self.source.coverage!=self.source.target:
                self.message = 'Loading '+self.source.name+'…'
        if self.message != old:
            self.session.invalidate()

    def retry_map(self):
        if self.point and self.point.retryable:
            self.point.select(self.point.current)
            self.refresh()
            return
        self.tiles.retry()
        self.status = ''
        self.plan()

    def zoom(self,steps,at=None):
        r = self.view.rect
        x,y = at or (r.x+r.width/2,r.y+r.height/2)
        level = min(self.view.maximum,max(self.view.minimum,self.view.zoom+steps))
        if level==self.view.zoom:
            return
        start = self.display
        self.view = copy(start)
        self.view.zoom_at(x,y,level)
        self.move_from(start,wheel=True)

    def move_from(self,start,*,wheel=False):
        # A local Fit or search can share the wheel transition. Jump directly
        # when moving to a distant city, where no resident imagery overlaps.
        end = self.view
        nearby = (abs(start.zoom-end.zoom)<=3 and
                  max(abs(a-b) for a,b in zip(start.center,end.center)) *
                  min(start.span,end.span) <= max(end.rect.width,end.rect.height))
        changed = start.zoom!=end.zoom or start.center!=end.center
        was_animating = self.animating
        self.motion = Zoom(start,end) if changed and (wheel or nearby) else None
        self.plan()
        if self.motion and not was_animating:
            self.session.request_animation()

    def animate(self,seconds):
        if self.zooming:
            elapsed = self.motion.elapsed
            if self.motion.advance(seconds):
                self.motion = None
            if not self.motion or elapsed < self.zoom_delay <= self.motion.elapsed:
                self.session.next_poll = 0.
        self.tiles.advance(seconds)
        self.tiles.compose(self.display,self.motion)
        self.session.invalidate()

    def tick(self, budget_seconds):
        if self.provider:
            from ..imagery import is_selected
            if not is_selected(bpy.context,self.provider.id) or self.source not in maps.all():
                self.session.request_close('PROVIDER_CHANGED')
                return .2
        if self.point and self.point.handoff(bpy.context):
            return .2
        self.search.service.configure(self.source)
        self.search.service.tick()
        if self.identity()!=self.services or self.online != bpy.app.online_access:
            self.menu.reset([])
            self.tiles.retry()
            self.online = bpy.app.online_access
            self.layout(self.session.frame)
        until = monotonic()+budget_seconds
        # Poll in-flight work first so a ready image can reach the GPU this
        # turn. Keep a single upload budget across disk hits and live replies.
        busy = is_busy()
        polled = bool(self.queue.active)
        if polled:
            self.queue.step(busy,until=until)
        # Coalesce rapid wheel steps, then overlap the destination grid with
        # the remaining animation. Never request the interpolated display grid.
        stable = not self.motion or (self.zooming and self.motion.elapsed>=self.zoom_delay)
        remaining = until-monotonic()
        drawable = not isinstance(self.source,Google) or self.copyright is not None
        work = stable and drawable and (remaining<=0 or self.tiles.prepare(self.online,remaining))
        if work and (self.tiles.fades or self.tiles.restored):
            self.tiles.compose(self.display,self.motion)
        art = self.news.tick(not work and not self.motion)
        if not polled or (self.queue.todo and not self.queue.active):
            self.queue.step(busy)
        self.refresh()
        self.preparing = (work and (bool(self.tiles.ready) or not self.queue)) or art
        return .01 if self.preparing else .05 if self.queue or self.tiles.panning else .2

    def end_drag(self):
        self.drag = None
        if self.tiles.panning or self.motion:
            self.tiles.panning = False
            self.session.next_poll = 0.
            self.session.request_animation()

    def cancel_gesture(self):
        if self.drag:
            self.end_drag()
        self.router.reset_capture()

    def pointer_leave(self):
        if self.router.hover:
            self.router.hover = None
            self.session.invalidate()

    def escape(self):
        if self.capturing:
            if self.drag and not self.panning:
                self.draft.bounds = self.draft.before
            self.cancel_gesture()
            self.refresh()
        elif self.menu.visible:
            self.menu.reset([])
        elif self.search.escape():
            return HANDLED
        elif self.news.popup:
            self.news.toggle()
        else:
            return PASS_THROUGH
        return HANDLED

    def handle(self, event):
        key = event.type
        if key.startswith('TIMER'):
            return PASS_THROUGH
        x,y = event.x,event.y
        if self.drag:
            if key=='MOUSEMOVE' or (key==self.drag.press.type and event.value=='RELEASE'):
                delta = self.drag.move(x,y)
                if delta:
                    if self.panning:
                        (self.motion or self.view).pan(*delta)
                        if not self.tiles.panning:
                            self.session.next_poll = 0.
                            self.session.request_animation()
                        self.plan(panning=True)
                    else:
                        if self.footer:
                            y = max(y,self.view.rect.y+8)
                        self.draft.drag(self.display.point(x,y))
                        self.refresh()
                if key!='MOUSEMOVE':
                    if self.point and key=='LEFTMOUSE' and self.drag.release(x,y) and self.view.rect.contains(x,y):
                        self.point.select(self.display.point(x,y))
                        self.refresh()
                    self.end_drag()
            return HANDLED
        if key=='LEFTMOUSE' and event.value=='PRESS' and self.exit.contains(x,y) and not self.capturing:
            return self.router.handle(event)
        if self.menu.visible and key=='LEFTMOUSE' and event.value=='PRESS' and not self.menu.contains(x,y):
            self.menu.reset([])
            return HANDLED
        if not self.router.capture and self.search.outside(event):
            return HANDLED
        if self.news.popup and key=='LEFTMOUSE' and event.value=='PRESS' and not self.news.contains(x,y):
            self.news.toggle()
            return HANDLED
        if self.router.handle(event)==HANDLED:
            return HANDLED
        if self.router.capture or ((any(w.contains(x,y) for w in self.root.leaves())
                                   or self.search.hint and self.search.info.contains(x,y))
                                   and ('MOUSE' in key or key.startswith('TRACKPAD'))):
            return HANDLED
        if self.blocked or not self.view.rect.contains(x,y):
            return HANDLED if 'MOUSE' in key else PASS_THROUGH
        if key in ('WHEELUPMOUSE','WHEELDOWNMOUSE'):
            self.zoom(1 if key=='WHEELUPMOUSE' else -1,(x,y))
        elif key in ('LEFTMOUSE','MIDDLEMOUSE') and event.value=='PRESS':
            threshold = bpy.context.preferences.inputs.drag_threshold_mouse/self.session.frame.scale
            self.drag = ClickDrag(event,threshold)
            self.panning = key=='MIDDLEMOUSE' or self.point is not None or self.draft.mode=='Pan'
            if not self.panning:
                self.draft.begin(self.display,x,y)
        elif 'MOUSE' not in key and not key.startswith(('TRACKPAD','NDOF')):
            return PASS_THROUGH
        return HANDLED

    def draw_google_credit(self,painter):
        # Never show imagery under truncated, absent or obscured attribution.
        if self.news.popup:
            return False
        bar = self.copyright
        if not bar:
            painter.label(self.view.rect,'Enlarge view for Google Maps')
            return False
        text = self.source.credit
        if not text:
            return False
        outgoing = self.tiles.transition_credit
        if outgoing and outgoing!=text:
            text = outgoing+' · '+text
        width = bar.width-20
        lines = [text]
        if len(text)>512 or self.measure(text)>width:
            split = text.rfind(' ',0,len(text)//2+1)
            if split>0:
                lines = [text[:split],text[split+1:]]
            if any(len(line)>512 or self.measure(line)>width for line in lines):
                painter.label(bar,'Enlarge view for attribution')
                return False
        painter.panel(bar)
        height = bar.height/len(lines)
        for i,line in enumerate(lines):
            painter.label(Rect(bar.x,bar.y+bar.height-(i+1)*height,bar.width,height),line,small=True)
        return True

    def draw(self, frame, painter):
        painter.backdrop((.29,.32,.35,1))
        r = self.view.rect
        if self.blocked:
            painter.label(r,'Enlarge view or press Esc')
        else:
            show = not isinstance(self.source,Google) or self.draw_google_credit(painter)
            with painter.clip(r):
                if show:
                    self.tiles.draw(painter)
                if self.draft:
                    self.draft.draw(painter,self.display)
                if self.message and (self.footer or r.height>235):
                    n = self.notice
                    painter.panel(n)
                    painter.label(Rect(n.x,n.y,n.width-(70 if self.retry.visible else 0),n.height),
                                  self.message,center=False,small=True)
            if self.footer:
                painter.rect(self.footer.bar,(*painter.theme.panel.background[:3],1))
                d = self.footer.details
                if not self.draft.error():
                    b = self.draft.bounds
                    painter.label(Rect(d.x,d.y+24,d.width,24),dimensions(b))
                    coords = f'{b.south:.5f}, {b.west:.5f}   →   {b.north:.5f}, {b.east:.5f}'
                    painter.label(Rect(d.x,d.y+2,d.width,22),coords,small=True)
                else:
                    painter.label(d,'Draw an area on the map')
            if self.scale_box:
                self.draw_scale(painter)
        self.root.draw(painter,self.router)
        if self.news.button.visible and (self.router.hover is self.news.button or
                self.router.keyboard_focus and self.router.focus is self.news.button):
            b = self.news.button.rect
            painter.tooltip(Rect(b.x-191,b.y-32,223,28),self.news.hint)

    def draw_scale(self,painter):
        box = self.scale_box
        lat = inverse(*self.display.center).lat
        m = tau*RADIUS*cos(radians(lat))/self.display.span
        base = 10**floor(log10(max(1e-8,100*m)))
        step = max(k*base for k in (1,2,5) if k*base<=100*m)
        painter.panel(box)
        painter.label(box,distance(step),small=True)
        painter.rect(Rect(box.x+6,box.y+3,step/m,2),painter.theme.panel.text)

    def detach(self, reason):
        if self.point and hasattr(self.point,'queue'):
            self.point.cancel()
        if self.queue is not None:
            self.queue.close()
        if self.tiles:
            self.tiles.close()
        if hasattr(self,'root'):
            self.root.dispose()
