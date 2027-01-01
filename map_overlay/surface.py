"""One opaque map in the invoking 3D View. All IO and decoding happens in tick."""
from copy import copy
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
from .area import Draft, actions, bottom_panes, dimensions, read, stored, write
from .geo import View, Zoom, project
from .google import Google, MAX_CREDIT_ROWS, STYLES, api_key, credit_panes
from .runtime import NO_OVERLAY, area_choice, area_overlay_choice, preferences, tile_cache, target
from .sources import maps, layers, unavailable
from .tiles import Tiles
from .search import Bar

# Allow a docked column by default. Only restore a popup left open by the user.
# None means collapsed. Shared across windows and .blend files for this session.
_area_news_layout = 'column'
DRAW_HINT = 'Shift-drag to draw an area'
PANE_CLEARANCE = 48  # Minimum bottom inset for fitting the selection.
BOTTOM_PANE_CORNERS = (0,0,1,1)

AREA_CURSORS = {
    'pan':'HAND', 'move':'SCROLL_XY', 'new':'CROSSHAIR',
    'w':'MOVE_X', 'e':'MOVE_X', 's':'MOVE_Y', 'n':'MOVE_Y',
    'sw':'SCROLL_XY', 'se':'SCROLL_XY', 'nw':'SCROLL_XY', 'ne':'SCROLL_XY',
}


def upload(data, side):
    info = image_info(data)
    if info[:2] != (side,side):
        raise ValueError('Incorrect tile dimensions')
    return Raster(data,info)


class LayerMenu(Choices):
    """Radio buttons pick one base map. Checkboxes toggle additional layers."""
    def __init__(self, choose):
        super().__init__('sources',lambda row:choose(self.indices[row]))

    def populate(self, options, base_count):
        # Headings scroll with the items but never get an action index.
        self.indices = list(range(len(options)))
        if len(options)>base_count:
            self.indices.insert(base_count,None)
            self.indices.insert(0,None)
        self.radios,self.checked = set(),set()
        self.pointer_y = None
        labels,disabled = [],[]
        for row,index in enumerate(self.indices):
            if index is None:
                labels.append('Overlays' if row else 'Base map')
                disabled.append(row)
                continue
            item,active,reason = options[index]
            labels.append(item.name+(' · '+reason if reason else ''))
            if index<base_count:
                self.radios.add(row)
            if active:
                self.checked.add(row)
            if reason:
                disabled.append(row)
        self.reset(labels,disabled)

    def handle(self,event,router):
        self.pointer_y = event.y
        return super().handle(event,router)

    def draw_row(self,painter,router,row,i):
        theme = painter.theme
        x,y,w,h = row.x,row.y,row.width,row.height
        if self.indices[i] is None:
            ink = theme.panel.text[:3]
            if i:
                painter.rect(Rect(x+8,y+h-1,w-16,1),(*ink,.22))
            painter.label(Rect(x+3,y,w-6,h),self.labels[i],small=True,center=False,color=(*ink,.76))
            return
        disabled = i in self.disabled
        hover = (not disabled and router.hover is self and self.pointer_y is not None
                 and self.index(self.pointer_y)==i)
        if hover:
            painter.rounded_rect(Rect(x+3,y+1,w-6,h-2),theme.button['HOVER'].background,4)
        ink = theme.button['DISABLED' if disabled else 'NORMAL'].text
        checked,radio = i in self.checked,i in self.radios
        style = theme.primary['NORMAL'] if checked else theme.button['NORMAL']
        box = Rect(x+10,y+h/2-7,14,14)
        painter.rounded_rect(box,style.background,7 if radio else 3,
                             outline=style.outline if checked else (*ink[:3],.65))
        if checked:
            if radio:
                painter.rounded_rect(Rect(box.x+4,box.y+4,6,6),style.text,3)
            else:
                painter.icon(box,'CHECK',style.text)
        painter.label(Rect(x+26,y,w-30,h),self.labels[i],center=False,color=ink)


class OverlayCredit(Button):
    """The overlay owns its mark. Keep both attribution links clickable."""
    def draw(self,painter,router):
        r = self.rect
        painter.button(r,'',router.state(self),corners=BOTTOM_PANE_CORNERS)
        painter.image(self.logo,Rect(r.x+5,r.y+2,r.height-4,r.height-4))
        painter.label(Rect(r.x+r.height,r.y,r.width-r.height,r.height),self.label)


class Map(Surface):
    zoom_delay = .08
    close_label = 'Cancel map selection'
    escape_inside_only = True
    draft = None
    writing = panel_pending = False
    drag = tiles = queue = None
    status = ''
    layer = ''
    blocked = False

    def __init__(self, *, source=None, layer='', point=None, provider=None, center=None):
        if source is not None and source not in maps.entries:
            raise ValueError('Map provider unavailable')
        self.source = maps.default if source is None else maps.entries[source]
        self.restore_source = source is None and point is None and not layer
        self.overlay = self.overlay_choice = self.overlay_scope = None
        self.pending_choice = None
        self.point,self.provider,self.center = point,provider,center
        self.requires_object_mode = provider is not None
        self.layer = layer
        self.view = None
        self.fitted = None
        self.motion = None
        self.zoom_anchor = None
        self.pointer = self.cursor = None
        self.previous_map = self.failed_map = None
        self.dismissed_error = None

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
        if not self.point and not target(settings):
            raise RuntimeError('Choose an import that uses an extent')
        self.draft = None if self.point else Draft(read(settings))
        if self.draft:
            cursors = bpy.types.Window.bl_rna.functions['cursor_modal_set'].parameters['cursor'].enum_items
            self.grab_cursor = 'HAND_CLOSED' if 'HAND_CLOSED' in cursors else 'HAND'
        self.prefs = preferences()
        self.area_choice = area_choice(self.prefs) if self.draft else None
        self.overlay_preference = area_overlay_choice(self.prefs) if self.draft else None
        self.google = ()
        limit = max([2<<20]+[l.response_limit for l in layers.all() if hasattr(l,'create_overlay')])
        self.queue = Queue(settings.downloadWorkers if settings.concurrentDownloads else 1,
                           keep_alive=30.,response_limit=limit)
        self.tiles = Tiles(session,self.queue,tile_cache(self.prefs),upload)
        if self.point:
            self.point.attach(session,self.queue)
        self.root = Container('map')
        self.router = Router(self.root)
        def button(key,label,fn,icon=None,*,primary=False):
            b = Button(key,label,fn,icon=icon,primary=primary)
            self.root.children.append(b)
            return b
        self.credit = button('credit','',lambda:bpy.ops.wm.url_open(url=self.source.attribution[1]))
        self.credit.corners = BOTTOM_PANE_CORNERS
        self.overlay_credit = OverlayCredit('overlay_credit','',
            lambda:bpy.ops.wm.url_open(url=self.overlay_choice.credit[1]))
        self.overlay_credit.visible = False
        self.root.children.append(self.overlay_credit)
        self.zoom_in = button('plus','+',lambda:self.zoom(1))
        self.zoom_out = button('minus','−',lambda:self.zoom(-1))
        self.zoom_in.corners = (0,0,1,1)
        self.zoom_out.corners = (1,1,0,0)
        self.retry = button('retry','Retry',self.retry_map)
        self.dismiss = button('dismiss_error','',self.dismiss_error,'CLOSE')
        self.source_button = (button('source','',self.source_menu,'LAYERS') if self.draft else
                              button('source','Map',self.source_menu,'DOWN'))
        self.use = button('use','',self.use_view)
        self.use.corners = (1,0,0,1)
        self.fit = button('fit','',self.fit_draft)
        self.fit.corners = (0,1,1,0)
        self.apply = button('apply','OK',self.commit,'CHECK',primary=True)
        self.apply.corners = (1,0,0,1)
        self.cancel = button('cancel','Cancel',session.request_close)
        # A previous picker may have been replaced during viewport.open().
        self.pending_news_layout = _area_news_layout if self.point is None else None
        self.news = News(self)
        self.root.children.append(self.news.button)
        self.menu = LayerMenu(self.choose)
        self.search = Bar(self)
        self.root.children.append(self.search)
        self.root.children.append(self.menu)
        self.root.children.append(self.news)
        self.root.children.append(self.news.divider)
        self.online = bpy.app.online_access
        self.services = None

    @property
    def capturing(self):
        return bool(self.drag or self.router.capture)

    def publish(self):
        """Preview a map edit in RNA without feeding its four updates back into the map."""
        settings = self.session.scene.blosm
        self.writing = True
        try:
            write(settings,self.draft.bounds)
        finally:
            self.writing = False
        # Match Blender's float precision. Keep out-of-domain gestures invalid
        # even when a property would silently clamp them to the edge of the map.
        if not self.draft.bounds.error():
            self.draft.bounds = read(settings)
        self.panel_pending = False
        self.refresh()
        self.session.invalidate()

    def panel_edit(self, settings):
        if self.writing:
            return
        self.pending_news_layout = None
        self.draft.bounds = read(settings)
        # Paste and From active write four properties in a row. Reframe once
        # after all of them have arrived, outside the RNA update callback.
        if not self.panel_pending:
            self.panel_pending = True
            self.session.next_poll = 0.
            self.session.request_animation()

    def show_panel_edit(self):
        self.panel_pending = False
        if self.drag and not self.panning:
            self.end_drag()
        if not self.draft.error():
            box,_ = self.draft.geometry(self.view)
            r = self.view.rect
            if (box.x < r.x+8 or box.x+box.width > r.x+r.width-8 or box.y < r.y+self.fit_bottom()
                    or box.y+box.height > r.y+r.height-self.fit_top() or max(box.width,box.height) < 20):
                self.fit_draft()
        self.refresh()
        self.update_cursor()
        self.session.invalidate()

    def validation(self):
        if self.point:
            return self.point.status
        owner = target(self.session.scene.blosm)
        error = self.draft.error()
        if not error and owner:
            check = getattr(owner[1],'validate_extent',None)
            if check:
                try:
                    error = check(stored(self.draft.bounds))
                except Exception:
                    return 'Unsupported area for this provider'
        return error

    def commit(self):
        if self.draft and not self.validation():
            with self.session.context():
                bpy.ops.blosm.apply_map_extent()

    def fit_draft(self):
        if not self.draft.error():
            start = copy(self.display)
            self.fit_bounds()
            self.move_from(start)

    def fit_top(self):
        # Leave room for the status strip and Retry when they cover the map.
        if self.view.rect.height>235 and (not self.online or getattr(self,'message','')):
            return 126
        return 92

    def fit_bottom(self):
        if self.copyright:
            return max(PANE_CLEARANCE,self.copyright.y+self.copyright.height+10-self.view.rect.y)
        return PANE_CLEARANCE

    def fit_bounds(self):
        self.view.fit(self.draft.bounds,top=self.fit_top(),bottom=self.fit_bottom())
        self.fitted = self.draft.bounds,self.view.center,self.view.zoom

    def use_view(self):
        self.draft.use_view(self.display)
        self.publish()

    def overlay_options(self):
        if not self.draft or isinstance(self.source,Google):
            return ()
        return tuple((l,key) for l in layers.all() if hasattr(l,'create_overlay')
                     and (key:=l.available(self.source,self.prefs)))

    def sync_overlay(self):
        # Only a checkbox click changes the saved preference. Resolve it
        # against the current map and credentials each time they change.
        preferred = self.overlay_preference.value if self.overlay_preference else None
        choice,scope = next(((item,key) for item,key in self.overlay_options()
                             if item.id==preferred),(None,None))
        if self.overlay and (choice is not self.overlay_choice or scope!=self.overlay_scope or not self.online):
            self.overlay.close()
            self.overlay = None
        self.overlay_choice,self.overlay_scope = choice,scope
        if scope and self.online and not self.overlay:
            try:
                self.overlay = self.overlay_choice.create_overlay(self.session,self.queue,self.prefs)
            except Exception:
                self.status = 'Could not start map overlay'
        self.overlay_credit.visible = False
        if self.overlay:
            self.overlay_credit.label = self.overlay_choice.credit[0]
            self.overlay_credit.logo = self.overlay.logo
        else:
            self.overlay_credit.logo = None

    def source_menu(self):
        self.search.service.clear()
        sources = maps.all()+self.google
        self.options = [(s,s is self.source,unavailable(s,self.prefs)) for s in sources]
        self.options += [(l,l.id==self.layer,'' if l.id in self.source.layers else 'Unsupported on this map')
                         for l in layers.all() if not hasattr(l,'create_overlay')]
        self.options += [(l,l is self.overlay_choice,'' if self.online else 'Offline')
                         for l,_ in self.overlay_options()]
        self.menu.populate(self.options,len(sources))
        self.layout_menu()

    def choose(self,i):
        item = self.options[i][0]
        self.menu.reset([])
        if item is self.source and self.dismissed_error:
            self.retry_map()
            return
        self.dismissed_error = None
        if item in maps.all()+self.google:
            self.select_map(item)
        elif hasattr(item,'create_overlay'):
            self.overlay_preference.save(NO_OVERLAY if self.overlay_choice is item else item.id)
            self.status = ''
            self.layout(self.session.frame)
        elif item in layers.all():
            self.failed_map = None
            self.status = ''
            self.layer = '' if self.layer==item.id else item.id
            self.layout(self.session.frame)

    def select_map(self,item):
        if isinstance(item,Google) and (item not in self.google or item.unavailable(self.prefs)):
            return
        self.status = ''
        self.failed_map = None
        if not isinstance(item,Google):
            self.previous_map = None
        elif self.source is not item and not self.previous_map:
            self.previous_map = self.source,self.layer
        self.source = item
        if self.draft:
            self.pending_choice = item
        self.layout(self.session.frame)
        self.check_choice()

    def check_choice(self):
        # Only a deliberate selection can replace the preference. A session
        # token or valid attribution alone doesn't mean the imagery loaded.
        if self.pending_choice is not self.source or not self.credit.visible:
            return
        tiles = self.tiles
        if not tiles.visible or tiles.failed or not tiles.visible.keys()<=tiles.textures.keys():
            return
        if isinstance(self.source,Google) and (self.source.coverage!=self.source.target
                or self.source.error or self.credit_rows is None):
            return
        self.area_choice.save(self.source.id)
        self.pending_choice = None

    def check_map_switch(self):
        # Keep a way back until the first usable tile, including when a
        # remembered map opens directly. Consume the fallback only once.
        if not self.previous_map:
            if self.failed_map and isinstance(self.source,Google) and self.source.error:
                # Retry must now address the visible map's own failure.
                self.failed_map = None
                self.status = ''
            return
        if not self.tiles.textures.keys().isdisjoint(self.tiles.visible):
            self.previous_map = None
            return
        google = isinstance(self.source,Google)
        error = self.source.error if google else self.services[-1]
        if not error and self.tiles.visible and self.tiles.failed.keys()>=self.tiles.visible.keys():
            error = next(iter(self.tiles.failed.values()))
        if not error:
            return
        self.failed_map = self.source
        self.status = (self.source.style.title() if google else self.source.name)+' · '+error
        self.source,self.layer = self.previous_map
        self.previous_map = self.pending_choice = None
        self.layout(self.session.frame)
        self.session.invalidate()

    def layout_menu(self):
        r = self.view.rect
        if not self.source_button.visible:
            self.menu.reset([])
            return
        x,width,top = r.x+10,min(345,r.width-20),r.y+r.height-87
        bottom = r.y+4
        if self.draft:
            # Open beside the layers button, leaving the zoom column clear.
            b = self.source_button.rect
            widest = max((self.measure(label) for label in self.menu.labels),default=0)
            width = min(max(180,widest+46),345,b.x-6-x)
            x = b.x-6-width
            # On short maps raise the menu above the credit without covering
            # the toolbar. Keep it aligned to the icon when space permits.
            bottom = r.y+self.fit_bottom()-4
            top = min(top,max(b.y+b.height,bottom+len(self.menu.labels)*22))
        height = max(0,top-bottom)
        # Fit the last overlay into short pickers before resorting to scrolling.
        row = min(30,max(22,int(height/max(1,len(self.menu.labels)))))
        self.menu.layout(Rect(x,bottom,width,height),row=row)

    def measure(self, text):
        return self.session.painter.measure(text,self.session.frame.scale,self.font)

    def layout_selection_actions(self):
        x = self.view.rect.x+10
        y = self.zoom_in.rect.y+3
        space = self.zoom_in.rect.x-6-x
        # Reduce padding before shortening either label on very narrow maps.
        for left,right in (('Select visible area','Zoom to selection'),('Select view','Show selection')):
            a,b = self.measure(left),self.measure(right)
            if a+b+24<=space:
                break
        pad = min(20,(space-a-b)/2)
        self.fit.visible = self.use.visible = self.zoom_in.visible and not self.news.popup and pad>=12
        self.use.label,self.fit.label = left,right
        self.use.rect = Rect(x,y,a+pad,29)
        self.fit.rect = Rect(x+self.use.rect.width,y,b+pad,29)

    def layout(self, frame):
        self.zoom_anchor = None
        self.font = bpy.context.preferences.ui_styles[0].widget.points+1
        self.root.rect = frame.available
        key = '' if self.point else api_key(self.prefs)
        if key!=(self.google[0].key if self.google else ''):
            if self.failed_map:
                self.status = ''
            self.previous_map = self.failed_map = None
            self.google = tuple(Google(style,key) for style in STYLES) if key else ()
            self.menu.reset([])
        if self.source not in self.google:
            self.source = maps.entries.get(self.source.id) or maps.default
        if self.view is None and self.restore_source:
            preferred = self.area_choice.value
            item = next((s for s in maps.all()+self.google if s.id==preferred),None)
            if (item is not None and item is not maps.default and (self.online or item.cache)
                    and not unavailable(item,self.prefs)):
                self.previous_map = maps.default,''
                self.source = item
        if self.pending_choice is not self.source:
            self.pending_choice = None
        if self.layer and (self.layer not in layers.entries or self.layer not in self.source.layers):
            self.status,self.layer = 'Layer unavailable on this map',''
        self.sync_overlay()
        services = self.identity()
        self.credit.label = self.source.attribution[0]
        self.credit_width = self.measure(self.credit.label)+16
        self.pane_height = self.font+10
        self.credit_row = self.font+5
        # Only the compact news popup needs clearance for stacked credits.
        bottom = self.pane_height+10 if self.draft else 60
        if isinstance(self.source,Google):
            bottom += 6+MAX_CREDIT_ROWS*self.credit_row
        r = self.news.layout(frame.available,bottom,restore=self.pending_news_layout)
        self.pane_area = r
        self.details_text = self.copyright = self.credit_text = self.credit_rows = None
        canvas = r
        if self.news.popup:
            inset = self.news.rect.width
            canvas = Rect(canvas.x+inset,canvas.y,canvas.width-inset,canvas.height)
        # On the first opening an uncached feed can arrive after the initial
        # fit. Fit to the remaining canvas just as for a cached column.
        showing_news = self.pending_news_layout is not None and self.news.visible
        if showing_news or self.news.button.visible:
            self.pending_news_layout = None
        if self.view is None or showing_news:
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
        # Preserve a deliberate pan or zoom. A fitted view can shrink enough
        # on a UI scale change to put its lower handles behind the panes.
        shorter = canvas.height<self.view.rect.height
        self.view.rect = canvas
        self.view.configure(self.source)
        if (shorter and self.draft and not self.drag
                and self.fitted==(self.draft.bounds,self.view.center,self.view.zoom)
                and self.draft.geometry(self.view)[0].y<canvas.y+PANE_CLEARANCE):
            self.fit_bounds()
        x,y,w,h = r.x,r.y,r.width,r.height
        right,top = x+w-10,y+h-10
        self.blocked = w < self.credit_width+20 or h < 180
        self.apply.visible = self.draft is not None and not self.blocked
        if self.apply.visible:
            self.apply.rect,self.cancel.rect,compact = actions(
                canvas,self.news_width,max(58,self.measure('OK')+self.font+25),
                max(66,self.measure('Cancel')+16))
            self.apply.label = '' if compact else 'OK'
            self.cancel.corners = (0,1,1,0)
        else:
            compact = True
            self.cancel.corners = (1,1,1,1)
            self.cancel.rect = Rect(max(x,right-32),max(y,top-32),min(32,w),min(32,h))
        self.cancel.label = '' if compact else 'Cancel'
        self.cancel.icon = 'CLOSE' if compact else None
        self.credit.visible = not self.blocked and (not isinstance(self.source,Google) or h>=280)
        for b in (self.zoom_in,self.zoom_out,self.source_button):
            b.visible = not self.blocked and h>=220 and w>=285
        self.source_button.visible &= bool(self.google or len(maps.all())>1 or self.overlay_options()
                                           or any(not hasattr(l,'create_overlay') for l in layers.all()))
        self.zoom_in.rect = Rect(right-32,top-74,32,31)
        self.zoom_out.rect = Rect(right-32,self.zoom_in.rect.y-31,32,31)
        if self.point:
            self.fit.visible = self.use.visible = False
            self.source_button.visible &= w>=360 and self.provider is None
            self.source_button.rect = Rect(x+218,top-71,75,29)
        else:
            self.layout_selection_actions()
            if self.source_button.visible:
                self.source_button.rect = Rect(right-32,self.zoom_out.rect.y-40,32,32)
        self.notice = Rect(x+10,top-109,min(365,w-60),30)
        self.dismiss.rect = Rect(self.notice.x+self.notice.width-28,self.notice.y+2,26,26)
        self.retry.rect = Rect(self.dismiss.rect.x-69,self.dismiss.rect.y,66,26)
        self.search.service.configure(self.source)
        self.search.layout()
        self.layout_menu()
        if self.router.focus not in self.root.leaves():
            self.router.focus = None
        self.plan()
        self.update_cursor()

    def identity(self):
        key_changed = not self.point and api_key(self.prefs)!=(self.google[0].key if self.google else '')
        return (self.source,self.layer,maps.all(),layers.all(),self.overlay_options(),
                getattr(self.prefs,'osmRasterTilesUrlTemplate',None),key_changed,unavailable(self.source,self.prefs))

    def plan(self, *, panning=False):
        if panning:
            self.zoom_anchor = None
        self.tiles.plan(self.view,self.source,self.layer,self.prefs,panning=panning,motion=self.motion)
        if self.blocked or self.services[-1]:
            self.queue.retain('tile')
            self.tiles.sent.clear()
            self.tiles.ready.clear()
            self.tiles.visible.clear()
        if self.overlay:
            self.overlay.plan(self.view,panning)
        self.tiles.compose(self.display,self.motion)
        self.refresh()
        if not panning:
            self.session.next_poll = 0.

    def refresh(self):
        if self.overlay:
            label = self.overlay_choice.credit[0]
            if self.view.zoom<getattr(self.overlay_choice,'minimum',0):
                label += ' · Zoom in'
            elif self.overlay.loading:
                label += '…'
            if self.overlay_credit.label!=label:
                self.overlay_credit.label = label
                self.details_text = None
        self.update_panes()
        old = getattr(self,'message',None)
        self.warning = self.validation()
        self.apply.enabled = self.draft is not None and not self.warning
        self.fit.enabled = self.draft is not None and not self.draft.error()
        failure = next(iter(self.tiles.failed.values()),'')
        if self.overlay:
            failure = failure or self.overlay.error
        if isinstance(self.source,Google):
            failure = self.source.error or failure
        retry = (self.point and self.point.retryable) or ((failure or self.failed_map) and not self.warning)
        self.message = self.warning or self.status or self.services[-1] or (
            'Waiting for import…' if self.queue.waiting else failure)
        if isinstance(self.source,Google) and not self.online and not self.message:
            self.message = 'Offline in Blender'
        if self.dismissed_error:
            if retry and self.dismissed_error==(self.message,self.point and self.point.generation):
                self.message = ''
                retry = False
            else:
                self.dismissed_error = None
        self.retry.visible = self.dismiss.visible = bool(retry) and not self.blocked and self.root.rect.height>=260
        if self.message != old:
            self.session.invalidate()

    def dismiss_error(self):
        if self.failed_map:
            self.failed_map = None
            self.status = ''
        else:
            # Keep the failed request stopped while hiding its notice across ticks.
            self.dismissed_error = (self.message,self.point and self.point.generation)
        self.refresh()

    def retry_map(self):
        if self.failed_map:
            self.select_map(self.failed_map)
        elif self.point and self.point.retryable:
            self.point.select(self.point.current)
            self.refresh()
            return
        self.tiles.retry()
        if self.overlay:
            self.overlay.retry()
        self.status = ''
        self.plan()

    def zoom(self,steps,at=None):
        r = self.view.rect
        x,y = at or (r.x+r.width/2,r.y+r.height/2)
        level = min(self.view.maximum,max(self.view.minimum,self.view.zoom+steps))
        if level==self.view.zoom:
            return
        start = self.display
        candidate = copy(start)
        candidate.zoom_at(x,y,level)
        if level>self.view.zoom and isinstance(self.source,Google) and not self.source.allows_zoom(candidate):
            return
        self.view = candidate
        self.move_from(start,anchor=(x,y))

    def move_from(self,start,*,anchor=None):
        self.zoom_anchor = anchor
        # A local Fit or search can share the wheel transition. Jump directly
        # when moving to a distant city, where no resident imagery overlaps.
        end = self.view
        nearby = (abs(start.zoom-end.zoom)<=3 and
                  max(abs(a-b) for a,b in zip(start.center,end.center)) *
                  min(start.span,end.span) <= max(end.rect.width,end.rect.height))
        changed = start.zoom!=end.zoom or start.center!=end.center
        was_animating = self.animating
        self.motion = Zoom(start,end) if changed and (anchor or nearby) else None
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
            self.update_cursor()
        self.tiles.advance(seconds)
        self.tiles.compose(self.display,self.motion)
        if isinstance(self.source,Google):
            self.update_panes()
        self.session.invalidate()

    def tick(self, budget_seconds):
        if self.panel_pending:
            self.show_panel_edit()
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
        if (isinstance(self.source,Google) and self.source.limited_to is not None
                and (not self.drag or self.panning)):
            # A late metadata reply may lower the ceiling after a rapid zoom,
            # a map switch or a pan. Keep the point under the wheel fixed.
            r = self.view.rect
            x,y = self.zoom_anchor or (r.x+r.width/2,r.y+r.height/2)
            self.motion = None
            self.view.zoom_at(x,y,self.source.limited_to)
            self.plan(panning=bool(self.drag))
            self.update_cursor()
            self.session.invalidate()
        # Coalesce rapid wheel steps, then overlap the destination grid with
        # the remaining animation. Never request the interpolated display grid.
        stable = not self.motion or (self.zooming and self.motion.elapsed>=self.zoom_delay)
        remaining = until-monotonic()
        drawable = self.credit.visible
        work = stable and drawable and (remaining<=0 or self.tiles.prepare(self.online,remaining))
        if work and (self.tiles.fades or self.tiles.restored):
            self.tiles.compose(self.display,self.motion)
        vectors = (self.overlay and self.overlay_credit.visible and stable
                   and self.display.zoom>=getattr(self.overlay_choice,'minimum',0)
                   and self.overlay.prepare(until))
        art = self.news.tick(not work and not vectors and not self.motion)
        if not polled or (self.queue.todo and not self.queue.active):
            self.queue.step(busy)
        self.check_map_switch()
        self.refresh()
        self.check_choice()
        self.preparing = bool(vectors) or (work and (bool(self.tiles.ready) or not self.queue)) or art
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
        self.news.divider.cancel()
        self.pointer_leave()

    def pointer_leave(self):
        self.pointer = None
        self.set_cursor(None)
        if self.router.hover:
            self.router.hover = None
            self.session.invalidate()

    def set_cursor(self, cursor):
        if self.cursor==cursor:
            return
        window = self.session.window
        if self.cursor:
            try:
                window.cursor_modal_restore()
            except ReferenceError:
                pass  # The owning window may already be gone during teardown.
            self.cursor = None
        if cursor:
            window.cursor_modal_set(cursor)
            self.cursor = cursor

    def over_control(self, x, y):
        return (any(w.contains(x,y) for w in self.root.leaves())
                or self.copyright and self.copyright.contains(x,y)
                or self.details and self.details.contains(x,y)
                or self.message and self.view.rect.height>235 and self.notice.contains(x,y)
                or self.search.hint and self.search.info.contains(x,y))

    def update_cursor(self):
        if not self.pointer:
            return
        x,y,shift = self.pointer
        # Restoring Blender's previous cursor here can bring back a region
        # resize arrow. Keep an explicit pointer until we leave the overlay.
        cursor = 'DEFAULT' if self.draft and self.root.rect.contains(x,y) else None
        divider = self.news.divider
        if self.drag:
            # Keep the press action even when crossing a handle or control.
            if self.draft:
                cursor = self.grab_cursor if self.panning else AREA_CURSORS[self.draft.action]
        elif self.router.capture is divider or (not self.router.capture and divider.visible and divider.contains(x,y)):
            cursor = 'MOVE_X'
        elif (self.draft and not self.blocked and self.view.rect.contains(x,y)
              and not self.router.capture and not self.menu.visible and not self.news.popup
              and not self.search.popup.visible and not self.search.hint and not self.over_control(x,y)):
            cursor = AREA_CURSORS[self.draft.hit(self.display,x,y,draw=shift)]
        self.set_cursor(cursor)

    def escape(self):
        if self.capturing:
            if self.drag and not self.panning:
                self.draft.bounds = self.draft.before
                self.publish()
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
        result = self.route(event)
        if not self.session.closed and ('MOUSE' in event.type or event.type in ('LEFT_SHIFT','RIGHT_SHIFT')):
            self.pointer = (event.x,event.y,event.shift)
            self.update_cursor()
        return result

    def route(self, event):
        key = event.type
        if key.startswith('TIMER'):
            return PASS_THROUGH
        # A late feed must not shift the map once work on the selection has begun.
        if event.value=='PRESS' or key.startswith('TRACKPAD'):
            self.pending_news_layout = None
        if self.panel_pending:
            self.show_panel_edit()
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
                        self.draft.drag(self.display.point(x,y))
                        self.publish()
                if key!='MOUSEMOVE':
                    if self.point and key=='LEFTMOUSE' and self.drag.release(x,y) and self.view.rect.contains(x,y):
                        self.point.select(self.display.point(x,y))
                        self.refresh()
                    self.end_drag()
            return HANDLED
        if (key=='LEFTMOUSE' and event.value=='PRESS' and not self.capturing
                and any(b.visible and b.contains(x,y) for b in (self.apply,self.cancel))):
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
        if self.router.capture or (('MOUSE' in key or key.startswith('TRACKPAD')) and self.over_control(x,y)):
            return HANDLED
        if self.blocked or not self.view.rect.contains(x,y):
            return HANDLED if 'MOUSE' in key else PASS_THROUGH
        if key in ('WHEELUPMOUSE','WHEELDOWNMOUSE'):
            self.zoom(1 if key=='WHEELUPMOUSE' else -1,(x,y))
        elif key in ('LEFTMOUSE','MIDDLEMOUSE') and event.value=='PRESS':
            threshold = bpy.context.preferences.inputs.drag_threshold_mouse/self.session.frame.scale
            self.drag = ClickDrag(event,threshold)
            self.panning = key=='MIDDLEMOUSE' or self.point is not None
            if not self.panning:
                self.draft.begin(self.display,x,y,draw=event.shift)
                self.panning = self.draft.action=='pan'
        elif 'MOUSE' not in key and not key.startswith(('TRACKPAD','NDOF')):
            return PASS_THROUGH
        return HANDLED

    def update_panes(self):
        # Resize the bottom panes without changing the map projection.
        details = ''
        if self.draft:
            details = DRAW_HINT if self.draft.error() else dimensions(self.draft.bounds)
        text = None
        if isinstance(self.source,Google) and self.credit.visible:
            text = self.tiles.visible_credit
        if (details,text)==(self.details_text,self.credit_text):
            return
        self.details_text,self.credit_text = details,text
        width = self.measure(details)+16 if details else 0
        self.details,self.credit.rect = bottom_panes(self.pane_area,width,self.credit_width,self.pane_height)
        if self.overlay and self.credit.visible:
            mark = self.overlay_credit
            # Reserve the ellipsis width so the button stays put during loading.
            caption = mark.label if mark.label!=self.overlay_choice.credit[0] else mark.label+'…'
            w = self.measure(caption)+self.pane_height+16
            right = self.credit.rect.x-4
            if right-w >= self.view.rect.x+10:
                mark.rect = Rect(right-w,self.credit.rect.y,w,self.pane_height)
            else:
                mark.rect = Rect(self.credit.rect.x+self.credit_width-w,
                                 self.credit.rect.y+self.pane_height+2,w,self.pane_height)
            mark.visible = mark.rect.x >= self.view.rect.x and not (
                self.news.visible and (self.news.rect.overlaps(mark.rect)
                                       or self.news.rect.overlaps(self.credit.rect)))
            if self.details and self.details.overlaps(mark.rect):
                self.details = None
        if text is not None:
            def measure(value):
                return self.session.painter.measure(value,self.session.frame.scale,self.font-1)
            self.credit.rect,self.copyright,self.credit_rows = credit_panes(
                text,self.credit.rect,self.pane_area.x+10,self.details,self.credit_row,measure)
        if self.menu.visible:
            self.layout_menu()
        self.session.invalidate()

    def draw_copyright(self,painter):
        box = self.copyright
        corners = BOTTOM_PANE_CORNERS if box.y==self.pane_area.y else (1,1,1,1)
        painter.panel(box,corners=corners)
        height = box.height/len(self.credit_rows)
        for i,line in enumerate(self.credit_rows):
            y = box.y+box.height-(i+1)*height
            painter.label(Rect(box.x,y,box.width,height),line,small=True)

    def draw(self, frame, painter):
        painter.backdrop((.29,.32,.35,1))
        r = self.view.rect
        if self.blocked:
            painter.label(r,'Enlarge view or press Esc')
        else:
            # Never show imagery under truncated, absent or obscured attribution.
            google = isinstance(self.source,Google)
            obscured = self.copyright and self.news.visible and self.news.rect.overlaps(self.copyright)
            show = not google or (self.credit.visible and self.source.coverage is not None
                                  and self.credit_rows is not None and not obscured)
            with painter.clip(r):
                if show:
                    self.tiles.draw(painter)
                    if self.overlay and self.overlay_credit.visible:
                        self.overlay.draw(painter,self.display)
                if self.draft:
                    self.draft.draw(painter,self.display)
                if self.message and r.height>235:
                    n = self.notice
                    painter.panel(n)
                    width = self.retry.rect.x-n.x-2 if self.retry.visible else n.width
                    painter.label(Rect(n.x,n.y,width,n.height),
                                  self.message,center=False,small=True)
            if google and (not self.credit.visible or self.credit_rows is None or obscured):
                painter.label(r,'Enlarge view for attribution')
            elif self.copyright:
                self.draw_copyright(painter)
            if self.details:
                painter.panel(self.details,corners=BOTTOM_PANE_CORNERS)
                painter.label(self.details,self.details_text)
        self.root.draw(painter,self.router)
        if self.draft:
            for button,hint,short in (
                    (self.fit,'Center and zoom the map to show the entire selection rectangle.',
                     'Show the entire selection.'),
                    (self.use,'Replace the selection with the currently visible map area, leaving a small margin.',
                     'Select the view with a small margin.')):
                if button.visible and self.router.state(button)=='HOVER':
                    x = self.use.rect.x
                    y = self.notice.y if self.message and r.height>235 else button.rect.y
                    space = self.zoom_in.rect.x-6-x
                    if self.measure(hint)+18>space:
                        hint = short
                    width = min(space,self.measure(hint)+18)
                    painter.tooltip(Rect(x,y-33,width,28),hint)
                    break
            for button,hint in ((self.apply,'OK · Keep current coordinates'),
                                (self.cancel,'Cancel · Restore original coordinates')):
                if button.visible and self.router.state(button)=='HOVER':
                    width = min(frame.available.width,self.measure(hint)+18)
                    # Keep the controls below Cancel visible.
                    b = self.cancel.rect
                    x = max(frame.available.x,self.zoom_in.rect.x-6-width)
                    painter.tooltip(Rect(x,b.y-32,width,28),hint)
                    break
            if self.source_button.visible and not self.menu.visible and self.router.state(self.source_button)=='HOVER':
                b = self.source_button.rect
                hint = 'Map layers · '+self.source.name
                width = min(self.measure(hint)+18,b.x-frame.available.x-12)
                painter.tooltip(Rect(b.x-6-width,b.y+2,width,28),hint)
        if self.news.button.visible and not self.news.popup and (self.router.hover is self.news.button or
                self.router.keyboard_focus and self.router.focus is self.news.button):
            b = self.news.button.rect
            painter.tooltip(Rect(b.x,b.y-32,223,28),self.news.hint)

    def detach(self, reason):
        global _area_news_layout
        self.set_cursor(None)
        if self.draft and reason!='START_FAILED':
            _area_news_layout = self.news.style if self.news.visible else None
        if self.draft and reason != 'APPLIED':
            try:
                write(self.session.scene.blosm,self.draft.original)
            except ReferenceError:
                pass  # The owning scene has been removed.
        if self.point and hasattr(self.point,'queue'):
            self.point.cancel()
        if self.overlay:
            self.overlay.close()
            self.overlay = None
        if self.queue is not None:
            self.queue.close()
        if self.tiles:
            self.tiles.close()
        if hasattr(self,'root'):
            self.root.dispose()
