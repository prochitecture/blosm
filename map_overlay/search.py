"""Search composition. This component shares the surface router and task queue."""
from copy import copy
import bpy
from ..geocoding import Search
from ..viewport.ui import Button, Container, Rect
from ..viewport.fields import Choices, TextField
from .geo import project
from .runtime import geocoder_choice


def clipboard(value=None):
    if value is None:
        return bpy.context.window_manager.clipboard
    bpy.context.window_manager.clipboard = value


class Bar(Container):
    def __init__(self, host):
        super().__init__('search')
        self.host = host
        self.service = Search(host.session,host.queue,host.prefs,self.publish,self.center,
                              choice=geocoder_choice(host.prefs))
        self.provider = Button('provider','',self.providers,icon='DOWN',corners=(1,0,0,1))
        self.input = TextField('place','Place or lat, lon',self.service.edit,
                               self.submit,self.navigate,clipboard)
        self.go = Button('submit','',self.submit,icon='SEARCH',corners=(0,1,1,0))
        self.popup = Choices('places',self.pick)
        self.credit = Button('credit','',self.open_credit)
        self.children = [self.provider,self.input,self.go,self.popup,self.credit]
        self.popup.visible = self.credit.visible = False
        self.rows,self.hint,self.showing = [],'',False
        self.service.configure(host.source)

    def publish(self, results, hint):
        self.rows,self.hint,self.showing = results,hint,False
        self.popup.reset([p.label for p in results])
        self.update()

    def update(self):
        if self.host.view:
            self.layout()
        self.host.session.invalidate()

    def providers(self):
        self.service.clear()
        self.showing = True
        self.rows = self.service.identity[2]
        self.popup.reset([p.name+(' · '+reason if reason else '') for p,reason in self.rows],
                         [i for i,(_,reason) in enumerate(self.rows) if reason])
        self.host.router.focus = self.input
        self.update()

    def navigate(self, step):
        self.popup.navigate(step)

    def submit(self):
        if self.popup.visible and self.popup.selected>=0:
            self.pick(self.popup.selected)
        else:
            self.service.submit()

    def pick(self,index):
        if self.showing:
            self.service.configure(self.host.source,self.rows[index][0].id)
        else:
            self.service.select(self.rows[index])

    def center(self, result):
        start = copy(self.host.display)
        view = self.host.view
        if result.bounds:
            view.fit(result.bounds)
        else:
            view.center = project(result.point)
            view.zoom = min(view.maximum,max(view.minimum,15))
        self.host.router.focus = None
        self.host.move_from(start)
        self.host.session.invalidate()

    def open_credit(self):
        if self.service.provider:
            bpy.ops.wm.url_open(url=self.service.provider.attribution[1])

    def layout(self):
        h = self.host
        r = self.rect = h.view.rect
        x,y = r.x+10+h.news_width,r.y+r.height-42
        actions_left = h.apply.rect.x if h.apply.visible else h.cancel.rect.x
        w = min(462,actions_left-x-12)
        # Retain search at the same minimum viewport size with icon actions.
        self.visible = not h.blocked and r.width-h.news_width>=235 and r.height>=180
        if not self.visible:
            return
        p = self.service.provider
        self.provider.visible = self.service.multiple_providers
        self.provider.label = p.name if p else ''
        self.input.placeholder = 'Place or lat, lon' if p else 'Latitude, longitude'
        self.input.corners = (0,0,0,0) if self.provider.visible else (1,0,0,1)
        self.input.measure = h.measure
        left = min(h.measure(self.provider.label)+38,w*.42) if self.provider.visible else 0
        self.provider.rect = Rect(x,y,left,32)
        self.go.rect = Rect(x+w-32,y,32,32)
        self.input.rect = Rect(x+left,y,w-left-self.go.rect.width,32)
        self.input.move(self.input.caret,True)
        self.popup.layout(Rect(x,r.y+72,w,max(0,y-r.y-102)))
        self.credit.visible = bool(self.popup.visible and not self.showing and p)
        self.credit.rect = Rect(x,self.popup.rect.y-26,w,25)
        self.credit.label = p.attribution[0] if p else ''
        self.info = Rect(x,y-33,w,31)
        self.input_hint = ''
        if p and not self.provider.visible:
            self.layout_hint(p.name)

    def layout_hint(self, name):
        h = self.host
        x,y = self.input.rect.x,self.input.rect.y-38
        w = self.info.width
        if h.point and h.source_button.visible:
            w = min(w,h.source_button.rect.x-x-6)
        elif h.fit.visible:
            b = h.fit.rect
            beside = max(x,b.x+b.width+6)
            space = h.zoom_in.rect.x-6-beside
            if h.measure(name)+18<=space:
                x,w = beside,min(w,space)
            else:
                y = b.y-34
        short = f'Search with {name}'
        for hint in (short+' or enter latitude, longitude',short,name):
            width = h.measure(hint)+18
            if width<=w:
                break
        self.input_hint = hint
        self.hint_rect = Rect(x,y,min(w,width),28)

    def escape(self):
        if self.popup.visible or self.hint or self.service.pending:
            self.service.clear()
        elif self.host.router.focus is self.input:
            self.host.router.focus = None
        else:
            return False
        return True

    def focus(self):
        self.host.router.focus = self.input

    def outside(self,event):
        if event.type=='MOUSEMOVE':
            self.hover = self.popup.index(event.y) if self.popup.visible and self.popup.contains(event.x,event.y) else -1
        if event.type=='LEFTMOUSE' and event.value=='PRESS' and (self.popup.visible or self.hint):
            if not any(w.contains(event.x,event.y) for w in self.leaves()):
                self.service.clear()
                self.host.router.focus = None
                return True
        return False

    def draw(self,painter,router):
        super().draw(painter,router)
        if self.hint:
            painter.panel(self.info)
            painter.label(self.info,self.hint,center=False)
        elif (self.input_hint and router.hover is self.input and router.focus is not self.input
              and not router.capture and not self.popup.visible):
            painter.tooltip(self.hint_rect,self.input_hint)
        i = getattr(self,'hover',-1)
        if self.showing and self.popup.visible and i in self.popup.disabled:
            r = self.popup.rect
            painter.tooltip(Rect(r.x,r.y-29,r.width,28),self.rows[i][1])
