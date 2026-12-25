"""Offline test of text focus, key routing and nested Escape in the actual host."""
from pathlib import Path
import json
import sys
import traceback
import bpy

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
import viewport
from viewport.session import Surface
from viewport.fields import TextField, Choices
from viewport.ui import Container, Rect, Router, HANDLED

folder = Path(sys.argv[sys.argv.index('--artifacts')+1])
window = bpy.context.window
area = next(a for a in window.screen.areas if a.type=='VIEW_3D')
region = next(r for r in area.regions if r.type=='WINDOW')
bpy.context.preferences.filepaths.temporary_directory = str(folder)


class Mock(Surface):
    def attach(self, session):
        super().attach(session)
        self.results = Choices('places', self.choose)
        self.field = TextField('query', 'Find', lambda _: None, self.submit, self.results.navigate,
                               lambda: 'Québec 東京')
        self.root = Container('mock', [self.field, self.results])
        self.router = Router(self.root)

    def layout(self, frame):
        self.root.rect = frame.available
        self.field.rect = Rect(50,150,180,32)
        self.results.layout(Rect(50,50,180,95))

    def submit(self):
        self.results.reset(['One','Two'])
        self.layout(self.session.frame)

    def choose(self, i):
        self.field.set(self.results.labels[i])

    def escape(self):
        if self.results.visible:
            self.results.reset([])
        elif self.router.focus:
            self.router.focus = None
        else:
            return super().escape()
        return HANDLED

    def draw(self, frame, painter):
        painter.backdrop((.1,.12,.15,1))
        self.root.draw(painter, self.router)

    def handle(self, event):
        return self.router.handle(event)


def key(kind, **kwargs):
    s = session.frame.scale
    for value in ('PRESS','RELEASE'):
        if value == 'RELEASE':
            kwargs.pop('unicode', None)
        window.event_simulate(type=kind, value=value,
            x=region.x+round(s*80), y=region.y+round(s*170), **kwargs)


def scenario():
    global session
    window.event_simulate(type='ESC', value='PRESS')
    window.event_simulate(type='ESC', value='RELEASE')
    yield
    mock = Mock()
    session = viewport.open(bpy.context, mock)
    key('LEFTMOUSE')
    yield
    key('V', ctrl=True)
    yield
    assert mock.field.value == 'Québec 東京', mock.field.value
    key('A', ctrl=True)
    yield
    key('B', unicode='東')
    yield
    assert mock.field.value == '東', mock.field.value
    key('RET')
    yield
    key('DOWN_ARROW')
    yield
    assert mock.results.selected == 0
    key('ESC')
    yield
    assert not mock.results.visible and not session.closed
    key('ESC')
    yield
    assert mock.router.focus is None and not session.closed
    key('ESC')
    yield
    assert session.closed and not session.error


steps = scenario()
def tick():
    try:
        with bpy.context.temp_override(window=window, area=area, region=region):
            next(steps)
        return .25
    except StopIteration:
        report = dict(status='passed')
    except Exception:
        report = dict(status='failed', error=traceback.format_exc())
    (folder/'controls.json').write_text(json.dumps(report,indent=2))
    viewport.unregister()
    bpy.ops.wm.quit_blender()


viewport.register()
bpy.app.timers.register(tick,first_interval=.6)
