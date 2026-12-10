"""Isolated UI test on the *benchmark copy* and a local ordinary preview."""
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
import traceback

import bpy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent))
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
parser.add_argument('--output', default='ui')
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
out = folder/args.output
out.mkdir(exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(out)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
addon = importlib.import_module(ROOT.name)
addon.register()
photo = importlib.import_module(ROOT.name+'.mapillary.photo')
runtime = photo.runtime
window = bpy.context.window
identity = '4097830626906446'
building = 'berlin_karl_marx_allee.osm_buildings'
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
        camera = scene_after_undo().camera
        check('lens keeps camera pose', list(camera.location)==state['location']
              and list(camera.rotation_quaternion)==state['original'])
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
