"""Isolated UI test on the *benchmark copy* and a local ordinary preview."""
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
import traceback

import bpy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent))
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
folder = parser.parse_args(sys.argv[sys.argv.index('--')+1:]).artifacts
out = folder/'ui'
out.mkdir(exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(out)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
addon = importlib.import_module(ROOT.name)
addon.register()
heading = importlib.import_module(ROOT.name+'.mapillary.heading')
ui = importlib.import_module(ROOT.name+'.viewport.ui')
photo, viewport, runtime = heading.photo, heading.viewport, heading.runtime
window = bpy.context.window
identity = '4097830626906446'
building = 'berlin_karl_marx_allee.osm_buildings'
frames = json.loads((folder/'observations.json').read_text(encoding='utf-8'))
observations = frames[identity]
checks = []
state = dict(phase='open', started=time.monotonic())


def check(name, ok):
    if not ok:
        raise AssertionError(name)
    checks.append(name)


def finish(error=None):
    if runtime.active:
        runtime.active.close(silent=True)
    addon.unregister()
    report = dict(status='failed' if error else 'passed', error=error, checks=checks,
                  elapsed=time.monotonic()-state['started'], blender=bpy.app.version_string)
    (out/'ui.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report), flush=True)
    bpy.ops.wm.quit_blender()


def open_view():
    assert bpy.ops.blosm.align_mapillary_heading('EXEC_DEFAULT', mesh_name=building)=={'FINISHED'}
    view = viewport.current().surface
    assert view.valid()
    return view


def click(view, xy):
    view.handle(ui.InputEvent('LEFTMOUSE','PRESS', *xy))
    view.handle(ui.InputEvent('LEFTMOUSE','RELEASE', *xy))


def mark(view):
    marks = observations['marks']
    for row in marks:
        i = next(k for k,(group,xy,*_) in enumerate(view.edges)
                 if np.linalg.norm(np.subtract(xy, row['xy'])) < .005)
        p = view.before[i][len(view.before[i])//2]
        click(view, view.screen(p))
        assert view.selected == i, (row['vertex'], view.selected, i)
        click(view, view.screen(row['clicks'][0]))
    check('eight mesh picks matched to original photo pixels', len(view.marks)==8)
    check('proposed yaw within observed range', .005 < view.solution < .04)
    check('explicit preview required', not view.apply.enabled)
    click(view, (view.preview.rect.x+12, view.preview.rect.y+12))
    check('proposed overlay is active', view.after and view.apply.enabled)


def test(context):
    phase = state['phase']
    scene = context.scene
    if phase=='open':
        window.event_simulate(type='ESC',value='PRESS')
        window.event_simulate(type='ESC',value='RELEASE')
        check('test copy opens in the saved camera view',
              context.space_data.region_3d.view_perspective == 'CAMERA' and
              scene.camera.get('mapillary_image_id') == '3936857016421517')
        state['opacity'] = photo.opacity(scene)
        photo.set_opacity(scene, .67)
        context.view_layer.objects.active = scene.camera
        scene.objects[building].select_set(True)
        context.space_data.region_3d.view_camera_zoom = 8.
        context.space_data.overlay.show_extras = False
        context.area.tag_redraw()
        state['phase'] = 'native'
    elif phase=='native':
        bpy.ops.screen.screenshot(filepath=str(out/'original.png'))
        bpy.ops.blosm.mapillary_lens('EXEC_DEFAULT', True, corrected=True)
        state['phase'] = 'compare'
    elif phase=='compare' and not runtime.active:
        check('Berlin view corrected', bool(photo.photo_background(scene.camera).image.get('mapillary_rectification')))
        state['phase'] = 'capture'
    elif phase=='capture':
        bpy.ops.screen.screenshot(filepath=str(out/'corrected.png'))
        photo.set_opacity(scene, state['opacity'])
        context.space_data.overlay.show_extras = True
        scene.objects[building].select_set(False)
        # The two actual towers in the saved view disagree by several
        # degrees. Inspecting that proposal must not enable Apply.
        view = open_view()
        for row in frames['3936857016421517']['marks']:
            xy = tuple(row['xy'])
            view.marks[xy] = heading.Mark(row['building'], row['corner'], xy, [row['clicks'][0]])
        view.update_fit()
        view.toggle()
        check('conflicting facades cannot be applied', not view.apply.enabled and
              (view.solution is None or 'Unstable' in view.message))
        view.cancel()
        camera = next(o for o in scene.objects if o.get('mapillary_image_id')==identity)
        context.view_layer.objects.active = camera
        img = photo.load_photo((folder/(identity+'.jpg')).read_bytes(), identity,
                                json.loads(camera['mapillary_metadata'])['creator']['username'])
        photo.show_photo(context, camera, img)
        state['original'] = list(camera.rotation_quaternion)
        state['location'] = list(camera.location)
        bpy.context.preferences.edit.use_global_undo = True
        bpy.ops.ed.undo_push(message='Before lens')
        bpy.ops.blosm.mapillary_lens('EXEC_DEFAULT', True, corrected=True)
        state['phase'] = 'cancel'
    elif phase=='cancel':
        check('cooperative correction running', bool(runtime.active))
        bpy.ops.blosm.cancel_progressive()
        check('cancel retains source', not photo.photo_background(scene.camera).image.get('mapillary_rectification'))
        bpy.ops.blosm.mapillary_lens('EXEC_DEFAULT', True, corrected=True)
        state['phase'] = 'correct'
    elif phase=='correct' and not runtime.active:
        check('corrected background committed', bool(photo.photo_background(scene.camera).image.get('mapillary_rectification')))
        bpy.ops.ed.undo()
        check('undo lens', not photo.photo_background(scene.camera).image.get('mapillary_rectification'))
        bpy.ops.ed.redo()
        check('redo lens', bool(photo.photo_background(scene.camera).image.get('mapillary_rectification')))
        state['phase'] = 'guide'
    elif phase=='guide':
        view = open_view()
        state['view'] = view
        check('optical view retains original source', view.image_ref.image==photo.cached_image(identity))
        for w,h,s in [(1100,720,1.), (725,920,1.5), (1920,1080,2.)]:
            rect = ui.Rect(0.,0.,w/s,h/s)
            view.layout(ui.Frame(rect,rect,s,1))
            for zoom in (1.,1.75,3.):
                view.zoom = zoom
                view.pan = np.array((32.,-41.))
                view.position()
                pos = (611.,902.)
                assert np.allclose(view.pixel(*view.screen(pos)),pos)
        check('three frame sizes and zoom/pan mapping', True)
        view.zoom = 1.
        view.layout(view.session.frame)
        mark(view)
        state['phase'] = 'preview'
    elif phase=='preview':
        view = state['view']
        check('draw completed', viewport.current() is view.session and not view.session.error)
        check('preview is non-destructive', list(scene.camera.rotation_quaternion)==state['original'])
        bpy.ops.screen.screenshot(filepath=str(out/'preview.png'))
        view.cancel()
        check('cancel leaves camera unchanged', not viewport.current() and heading.RECORD not in scene.camera)
        state['phase'] = 'apply'
    elif phase=='apply':
        bpy.ops.ed.undo_push(message='Before alignment')
        view = open_view()
        mark(view)
        click(view, (view.apply.rect.x+10,view.apply.rect.y+10))
        check('Apply records a heading only', heading.RECORD in scene.camera
              and list(scene.camera.location)==state['location'] and all(scene.camera.lock_rotation)
              and list(scene.camera.rotation_quaternion)!=state['original'])
        check('handler released', not viewport.current() and view.on_change not in bpy.app.handlers.depsgraph_update_post)
        state['phase'] = 'undo'
    elif phase=='undo':
        bpy.ops.ed.undo()
        check('one undo restores original', list(scene_after_undo().camera.rotation_quaternion)==state['original'])
        bpy.ops.ed.redo()
        camera = scene_after_undo().camera
        check('redo reapplies', heading.RECORD in camera)
        after = camera.rotation_quaternion.copy()
        camera.rotation_quaternion.x += .02
        check('manual edit protected', bpy.ops.blosm.reset_mapillary_heading()=={'CANCELLED'})
        camera.rotation_quaternion = after
        check('reset recovers original', bpy.ops.blosm.reset_mapillary_heading('EXEC_DEFAULT',True)=={'FINISHED'}
              and list(camera.rotation_quaternion)==state['original'] and heading.RECORD not in camera)
        state['phase'] = 'invalidate'
    elif phase=='invalidate':
        view = open_view()
        target = scene.objects[building]
        target.data.vertices[0].co.x += .1
        target.data.update()
        context.view_layer.update()
        state['phase'] = 'changed'
    elif phase=='changed':
        if viewport.current():
            viewport.current().surface.tick(.004)
        check('mesh edit invalidates guide', viewport.current() is None)
        open_view()
        context.view_layer.objects.active = scene.objects[building]
        viewport.current().surface.tick(.004)
        check('camera switch invalidates guide', viewport.current() is None)
        return True


def scene_after_undo():
    return bpy.context.window.scene


def tick():
    try:
        if time.monotonic()-state['started']>90:
            raise TimeoutError(state['phase'])
        area = next(a for a in window.screen.areas if a.type=='VIEW_3D')
        region = next(r for r in area.regions if r.type=='WINDOW')
        with bpy.context.temp_override(window=window,area=area,region=region):
            done = test(bpy.context)
        if done:
            finish()
            return None
        return .15
    except Exception:
        finish(traceback.format_exc())
        return None


bpy.app.timers.register(tick, first_interval=.6)
