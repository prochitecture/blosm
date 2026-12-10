"""Optional offline test using the saved camera scene and a separate-object OSM import."""
import argparse
from collections import Counter
import hashlib
import importlib
import json
from pathlib import Path
import random
import sys
import time
from unittest.mock import patch

import numpy as np

import addon_utils
import bpy

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT.parent))
parser = argparse.ArgumentParser()
parser.add_argument('--scene', type=Path, required=True)
parser.add_argument('--osm', type=Path, required=True)
parser.add_argument('--artifacts', type=Path, required=True)
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(parents=True, exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
addon_utils.enable(ROOT.name, default_set=True)
context = bpy.context
context.preferences.addons[ROOT.name].preferences.dataDir = str(folder)
analysis = importlib.import_module(ROOT.name+'.visibility.analysis')
visibility = importlib.import_module(ROOT.name+'.visibility.blender')

digest = hashlib.sha256(args.scene.read_bytes()).digest()
bpy.ops.wm.open_mainfile(filepath=str(args.scene), load_ui=False)
scene = context.scene
camera = scene.camera
assert camera['mapillary_image_id'] == '3936857016421517'
initial = camera.matrix_world.copy()
images = {image.as_pointer() for image in bpy.data.images}
# The example has one joined mesh. Work in memory and keep the original intact.
joined = scene.objects.get('berlin_karl_marx_allee.osm_buildings')
if joined:
    bpy.data.objects.remove(joined, do_unlink=True)
settings = scene.blosm
settings.dataType = 'osm'
settings.osmSource = 'file'
settings.osmFilepath = str(args.osm)
settings.setupScript = ''
settings.mode = '3Dsimple'
settings.progressiveImport = settings.singleObject = False
settings.coordinatesAsFilter = settings.loadMissingMembers = False
settings.relativeToInitialImport = True
settings.terrainObject = 'Terrain' if scene.objects.get('Terrain') else ''
for key in ('buildings','water','forests','vegetation','highways','railways'):
    setattr(settings,key,key=='buildings')
random.seed(1729)
assert bpy.ops.blosm.import_data() == {'FINISHED'}
buildings = [o for o in scene.objects if o.type=='MESH' and analysis.tagged_building(o)]
print('Tagged buildings',len(buildings))
assert len(buildings) > 10
context.view_layer.update()
layer = context.view_layer
options = scene.blosm_visibility
options.create_collection = True
options.distance, options.minimum = 200.,20.
settings.dataType = 'mapillary'
report = dict(buildings=len(buildings), cameras=sum(o.type=='CAMERA' for o in scene.objects),
              blender=bpy.app.version_string, runs=[])


def query(obj, reference=False):
    obj.select_set(True)
    layer.objects.active = obj
    start = time.perf_counter()
    task = analysis.Analysis(context, visibility._provider)
    ticks = []
    while not task.job.done:
        t = time.perf_counter()
        task.job.step()
        ticks.append(time.perf_counter()-t)
    if task.job.error:
        raise task.job.error
    publish = time.perf_counter()
    task.commit()
    publication_ms = 1000*(time.perf_counter()-publish)
    elapsed = time.perf_counter()-start
    assert layer.objects.active==obj and scene.camera==camera
    assert set(context.selected_objects)=={obj,*task.matches}
    col = visibility.current_result(context)
    assert col and set(col.objects)=={obj,*task.matches}
    if obj.type=='CAMERA':
        assert col['mapillary_image_id']==obj['mapillary_image_id']
        assert obj['mapillary_image_id'] in col.name
    result = dict(source=obj.name, candidates=len(task.targets), matched=len(task.matches),
                  reference=reference, outside_frame=task.culled,
                  kinds=dict(Counter(o.get('mapillary_camera_model','building') for o in task.matches)),
                  skipped=task.skipped, seconds=elapsed, publication_ms=publication_ms,
                  turns=len(ticks), max_ms=1000*max(ticks))
    print(result,flush=True)
    report['runs'].append(result)
    return set(task.matches)


def compare(obj):
    with patch.object(analysis.Frustum, 'intersects', lambda _, boxes: np.ones(len(boxes), dtype=bool)):
        expected = query(obj, reference=True)
    actual = query(obj)
    assert actual == expected and report['runs'][-1]['outside_frame'] > 0
    return actual


forward = compare(camera)
assert {'51961333', '221679027', '288224757'} == {str(o.get('id')) for o in forward}
print('First matches',[(o.name,o.get('id','')) for o in sorted(forward,key=lambda x:x.name)[:15]])
target = next(o for o in forward if str(o.get('id',''))=='288224757')
reverse = query(target)
assert camera in reverse
# Try all camera models, even when the saved scene had a photo filter.
bpy.ops.blosm.reset_mapillary_filters()
layer.update()
unfiltered = query(target)
assert reverse <= unfiltered
assert not any(o.get('mapillary_camera_model') in ('spherical', 'equirectangular') for o in unfiltered)
sample = next(o for o in sorted(unfiltered, key=lambda o: o.name) if o.get('mapillary_camera_model')=='fisheye')
assert target in compare(sample)
assert query(camera)==forward
assert initial == camera.matrix_world and images <= {im.as_pointer() for im in bpy.data.images}
dest = folder/'berlin_visibility.blend'
assert args.scene.resolve()!=dest.resolve()
for area in context.screen.areas:
    if area.type == 'VIEW_3D':
        space = area.spaces.active
        space.use_local_camera = False
        space.camera = camera
        space.overlay.show_overlays = True
        space.overlay.show_extras = False
        space.region_3d.view_perspective = 'CAMERA'
        space.region_3d.view_camera_zoom = 22.
camera.data.show_passepartout = True
camera.data.passepartout_alpha = 1.
photo = importlib.import_module(ROOT.name+'.mapillary.photo')
photo.set_opacity(scene, .6)
bpy.ops.wm.save_as_mainfile(filepath=str(dest), copy=True, check_existing=False)
assert digest==hashlib.sha256(args.scene.read_bytes()).digest()
report.update(status='passed',source_unchanged=True)
(folder/'berlin.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
