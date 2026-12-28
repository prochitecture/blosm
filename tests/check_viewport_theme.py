"""Offline Blender UI regression. Run only with an isolated factory profile.

Use --enable-event-simulate and pass -- --artifacts <directory>. This changes
the test process's theme and scale without saving preferences.
"""
import argparse
import json
from pathlib import Path
import sys
import time
import traceback

import bpy
import gpu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import viewport
from viewport.example import Example
from viewport.ui import Rect

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
folder = parser.parse_args(sys.argv[sys.argv.index('--')+1:]).artifacts
folder.mkdir(parents=True, exist_ok=True)
prefs = bpy.context.preferences
prefs.filepaths.temporary_directory = str(folder)
window = bpy.context.window
area = next(a for a in window.screen.areas if a.type == 'VIEW_3D')
region = next(r for r in area.regions if r.type == 'WINDOW')
report = dict(blender=bpy.app.version_string, backend=gpu.platform.backend_type_get(), samples={})


class Compare(Example):
    """Draw the same theme swatch via UNIFORM_COLOR and the widget shader."""
    def draw(self, frame, painter):
        super().draw(frame, painter)
        r = self.toolbar
        self.reference_rect = Rect(r.x+6, r.y+42, 130, 26)
        state = self.router.state(self.close)
        painter.rect(self.reference_rect, painter.theme.button[state].background)
        for i, key in enumerate(('NORMAL', 'HOVER', 'PRESSED', 'DISABLED')):
            painter.button(Rect(r.x+150+i*98, r.y+42, 94, 26), key.title(), key)
        self.primary = painter.theme.primary
        painter.button(Rect(r.x+550,r.y+42,80,26),'OK',state,icon='CHECK',primary=True)
        self.last_draw = (frame.scale, state, painter.theme.button[state])


def pointer(rect, fraction, kind='MOUSEMOVE', value='NOTHING'):
    scale = viewport.current().frame.scale
    window.event_simulate(type=kind, value=value,
                          x=region.x+round((rect.x+fraction*rect.width)*scale),
                          y=region.y+round((rect.y+rect.height/2)*scale))


def capture(surface, name, state):
    for _ in range(20):
        if hasattr(surface,'last_draw') and surface.last_draw[1] == state:
            break
        yield
    scale, actual, style = surface.last_draw
    assert state == actual, (state, actual)
    primary = surface.primary
    assert primary['NORMAL'].background == tuple(prefs.themes[0].user_interface.wcol_tool.inner_sel)
    assert primary['NORMAL'].background != primary['HOVER'].background
    assert primary['PRESSED'].background != primary['NORMAL'].background
    assert primary['DISABLED'].background == tuple(prefs.themes[0].user_interface.wcol_tool.inner)
    path = folder/(name+'.png')
    bpy.ops.screen.screenshot(filepath=str(path))
    # Read the saved display pixels, not the pre-display framebuffer. A
    # missing or double sRGB transform is particularly visible on dark gray.
    screenshot = bpy.data.images.load(str(path), check_existing=False)
    try:
        screenshot.colorspace_settings.name = 'Non-Color'
        def sample(rect, fraction):
            x = region.x + round((rect.x+fraction*rect.width)*scale)
            y = region.y + round((rect.y+rect.height/2)*scale)
            index = 4*(y*screenshot.size[0]+x)
            return [round(v*255) for v in screenshot.pixels[index:index+3]]
        base = sample(surface.reference_rect, .06)
        button = sample(surface.close.rect, .06)
        slider = [sample(surface.slider.rect, f) for f in (.08, .92)]
    finally:
        bpy.data.images.remove(screenshot)
    report['samples'][name] = dict(scale=scale, reference=base, widget=button, slider=slider)
    assert max(abs(a-b) for a,b in zip(base, button)) <= 4, (base, button)
    assert max(abs(a-b) for a,b in zip(*slider)) > 15, slider
    return style


def scenario():
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='ESC', value=value)
    yield
    surface = Compare()
    session = viewport.open(bpy.context, surface)
    yield
    original = session.frame.scale
    pointer(surface.toolbar, .01)
    yield
    normal = yield from capture(surface, 'dark', 'NORMAL')
    pointer(surface.close.rect, .5)
    yield
    hover = yield from capture(surface, 'hover', 'HOVER')
    assert normal.background != hover.background
    pointer(surface.close.rect, .5, 'LEFTMOUSE', 'PRESS')
    yield
    pressed = yield from capture(surface, 'pressed', 'PRESSED')
    assert pressed.background != hover.background
    pointer(surface.toolbar, .01, 'LEFTMOUSE', 'RELEASE')
    yield
    assert viewport.current() is session
    preset = next(p for d in bpy.utils.preset_paths('interface_theme')
                  if (p := Path(d)/'Blender_Light.xml').exists())
    bpy.ops.script.execute_preset(filepath=str(preset), menu_idname='USERPREF_MT_interface_theme_presets')
    prefs.view.ui_scale = 1.2
    session.invalidate()
    for _ in range(5):
        yield
    assert session.frame.scale != original and session.frame.scale == prefs.system.ui_scale
    pointer(surface.slider.rect, .25, 'LEFTMOUSE', 'PRESS')
    yield
    pointer(surface.slider.rect, .4)
    yield
    pointer(surface.slider.rect, .4, 'LEFTMOUSE', 'RELEASE')
    pointer(surface.toolbar, .01)
    yield
    light = yield from capture(surface, 'light', 'NORMAL')
    assert abs(surface.opacity-.4) < .01
    assert light.background[0] > normal.background[0] and light.text[0] < normal.text[0]
    prefs.themes[0].user_interface.wcol_tool.roundness = 1.
    session.invalidate()
    yield
    assert surface.last_draw[2].radius(surface.close.rect) == surface.close.rect.height/2
    assert viewport.current() is session and session.error is None


steps = scenario()
start = time.monotonic()


def tick():
    try:
        assert time.monotonic()-start < 90
        with bpy.context.temp_override(window=window, area=area, region=region):
            next(steps)
        return .25
    except StopIteration:
        report['status'] = 'passed'
    except Exception:
        report.update(status='failed', error=traceback.format_exc())
    (folder/'theme.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report), flush=True)
    viewport.unregister()
    bpy.ops.wm.quit_blender()


viewport.register()
bpy.app.timers.register(tick, first_interval=.6)
