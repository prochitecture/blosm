"""Opt-in background Blender integration and cost probe on a copy of Berlin."""
import argparse
import ctypes
import importlib
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch

import bpy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent))
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--scene', required=True, type=Path)
parser.add_argument('--artifacts', required=True, type=Path)
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(exist_ok=True, parents=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
addon = importlib.import_module(ROOT.name)
addon.register()
photo = importlib.import_module(ROOT.name+'.mapillary.photo')
rc = importlib.import_module(ROOT.name+'.mapillary.rectification')
from mathutils import Quaternion
report = dict(version=bpy.app.version_string, checks=[])


def check(name, condition):
    if not condition:
        raise AssertionError(name)
    report['checks'].append(name)


def memory():
    if sys.platform != 'win32':
        return 0
    class Counters(ctypes.Structure):
        _fields_ = [('size', ctypes.c_ulong), ('faults', ctypes.c_ulong)] + [
            (name, ctypes.c_size_t) for name in ('peak', 'current', 'a', 'b', 'c', 'd', 'e', 'f')]
    counters = Counters()
    if not ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(-1), ctypes.byref(counters),
                                                   ctypes.sizeof(counters)):
        raise OSError('GetProcessMemoryInfo')
    return counters.current


def save(name):
    path = folder/name
    assert path.resolve() != args.scene.resolve()
    bpy.ops.wm.save_as_mainfile(filepath=str(path), copy=True, check_existing=False)
    return path.stat().st_size


def compare(source, derived, lens):
    original = np.empty(lens.width*lens.height*4, dtype=np.float32)
    actual = np.empty_like(original)
    source.pixels.foreach_get(original)
    derived.pixels.foreach_get(actual)
    original = original.reshape(lens.height, lens.width, 4)
    actual = actual.reshape(lens.height, lens.width, 4)
    for row in (0, 175, 680, 943, lens.height-1):
        expected, _ = rc.remap_rows(lens, original, row, row+1)
        assert np.abs(actual[row]-expected[0]).max() < 1.1/255
    check('nontrivial pixel remap', np.mean(abs(original-actual)) > .01)


def run():
    bpy.ops.wm.open_mainfile(filepath=str(args.scene), load_ui=False)
    scene = bpy.context.scene
    camera = scene.camera
    bpy.context.view_layer.objects.active = camera
    identity = camera['mapillary_image_id']
    source = photo.cached_image(identity)
    assert source == photo.photo_background(camera).image
    # Store both comparison copies with the relevant camera in view.
    area = next(a for a in bpy.context.window.screen.areas if a.type == 'VIEW_3D')
    photo.show_photo(bpy.context, camera, source, area=area)
    lens = rc.calibration(camera, source)
    # Independent Blender pinhole projection after mapping out lens distortion.
    graph = bpy.context.evaluated_depsgraph_get()
    for width, height in ((2048,1536), (1024,768), (640,480)):
        projection = np.array(camera.calc_matrix_camera(graph, x=width, y=height))
        for x,y in ((0.,0.), (.3,-.2), (-.6,.45)):
            clip = projection @ (x,-y,-1.,1.)
            uv = (clip[:2]/clip[3]*(1.,-1.)+1.)*(lens.width,lens.height)*.5-.5
            assert np.linalg.norm(uv-lens.rectified(*lens.project(x,y))) < .01
    check('native camera matrix agrees with rectified rays', True)
    cache_key = rc.key(camera, source, lens)
    matrix = camera.matrix_world.copy()
    bg = photo.photo_background(camera)
    old_opacity = photo.opacity(scene)
    initial = len(bpy.data.images)
    report['baseline_bytes'] = save('baseline.blend')
    # Include the first cold source-buffer allocation. Later trials can
    # reuse pages released by cancelling the first two jobs.
    start_mem = peak_mem = memory()
    task = rc.Rectify(bpy.context, camera, source, lens, cache_key)
    task.job.step(max_steps=2)
    peak_mem = max(peak_mem, memory())
    assert task.row > 0
    task.cancel()
    check('cancel without scene mutation', task.job.cancelled and not task.revision
          and bg.image == source and len(bpy.data.images) == initial)
    other = next(o for o in scene.objects if o.type=='CAMERA' and o != camera)
    task = rc.Rectify(bpy.context, camera, source, lens, cache_key)
    task.job.step(max_steps=2)
    bpy.context.view_layer.objects.active = other
    task.job.step()
    check('stale selection prevents publication', bool(task.job.error) and bg.image == source)
    bpy.context.view_layer.objects.active = camera
    shared = camera.copy()
    scene.collection.objects.link(shared)
    bpy.context.view_layer.update()
    bpy.context.view_layer.objects.active = camera
    other_data = shared.data
    task = rc.Rectify(bpy.context, camera, source, lens, cache_key)
    times = []
    start = time.perf_counter()
    while not task.job.done:
        before = time.perf_counter()
        task.job.step()
        times.append(time.perf_counter()-before)
        peak_mem = max(peak_mem, memory())
    if task.job.error:
        raise task.job.error
    report.update(seconds=time.perf_counter()-start, ticks=len(times),
                  max_step_ms=1000*max(times), p95_ms=1000*float(np.percentile(times,95)),
                  sampled_working_set_increase_MB=(peak_mem-start_mem)/1.e6)
    corrected = photo.photo_background(camera).image
    check('shared data isolated', camera.data != other_data and photo.photo_background(shared).image == source)
    bpy.data.objects.remove(shared, do_unlink=True)
    check('corrected image packed', corrected != source and corrected.packed_file and
          not corrected.use_fake_user and rc.reusable(corrected, cache_key, lens))
    check('cache retrieves original', photo.cached_image(identity) == source)
    check('optics preserve pose', camera.matrix_world == matrix and all(camera.lock_location))
    check('source credit', corrected.get('mapillary_creator') == source.get('mapillary_creator'))
    compare(source, corrected, lens)
    report.update(coverage=corrected['mapillary_frame_coverage'], packed_bytes=corrected.packed_file.size)
    photo.set_opacity(scene, .67)
    check('shared opacity', abs(photo.photo_background(camera).alpha-.67)<1.e-5)
    photo.set_opacity(scene, old_opacity)
    check('original switch', bpy.ops.blosm.mapillary_lens(corrected=False)=={'FINISHED'}
          and photo.photo_background(camera).image == source)
    with patch.object(rc, '_write_preview', side_effect=AssertionError('remapped twice')):
        bpy.ops.blosm.mapillary_lens(corrected=True)
        check('derivative reused', photo.photo_background(camera).image == corrected)
    before = camera.data.shift_x
    camera.data.shift_x = .1
    check('edited lens rejected', rc.current_image(camera, source) == source)
    camera.data.shift_x = before
    report['corrected_bytes'] = save('corrected.blend')
    bpy.ops.wm.open_mainfile(filepath=str(folder/'corrected.blend'), load_ui=False)
    scene = bpy.context.scene
    camera = scene.camera
    bpy.context.view_layer.objects.active = camera
    source = photo.cached_image(identity)
    corrected = photo.photo_background(camera).image
    check('reopen keeps source and derivative', source != corrected and
          rc.current_image(camera, source) == corrected and source.packed_file and corrected.packed_file)
    compare(source, corrected, rc.calibration(camera, source))
    rotation = list(camera.rotation_quaternion)
    check('heading guide removed', not hasattr(bpy.types, 'BLOSM_OT_AlignMapillaryHeading')
          and not hasattr(bpy.types, 'BLOSM_OT_ApplyMapillaryHeading'))
    check('ordinary camera has no reset', not bpy.ops.blosm.reset_mapillary_heading.poll())
    camera.rotation_quaternion = Quaternion((0,0,1), np.radians(1.)) @ camera.rotation_quaternion
    camera['mapillary_heading_alignment'] = json.dumps(dict(
        version=1, image=identity, before=rotation, after=list(camera.rotation_quaternion),
        location=list(camera.location), yaw_degrees=1.))
    save('reset_test.blend')
    bpy.ops.wm.open_mainfile(filepath=str(folder/'reset_test.blend'), load_ui=False)
    camera = bpy.context.scene.camera
    bpy.context.view_layer.objects.active = camera
    source = photo.cached_image(identity)
    after = camera.rotation_quaternion.copy()
    camera.rotation_quaternion.x += .02
    check('manual rotation protected', bpy.ops.blosm.reset_mapillary_heading()=={'CANCELLED'})
    camera.rotation_quaternion = after
    assert bpy.ops.blosm.reset_mapillary_heading()=={'FINISHED'}
    check('heading reset after reopen', list(camera.rotation_quaternion) == rotation)
    bpy.ops.blosm.mapillary_lens(corrected=False)
    check('reopened original switch', photo.photo_background(camera).image == source)
    check('no leftover temporary files', not list(folder.glob('blosm-lens-*')))


try:
    run()
    report['passed'] = True
finally:
    text = json.dumps(report, indent=2)
    (folder/'integration.json').write_text(text, encoding='utf-8')
    print(text)
    addon.unregister()
