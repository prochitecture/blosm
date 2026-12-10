"""Synthetic building visibility, collection safety and projection tests in Blender."""
import argparse
import importlib
import json
from pathlib import Path
import sys

import addon_utils
import bpy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT.parent), str(ROOT/'tests')]
from visibility_fixtures import active, box, camera, setup_scene

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
folder = parser.parse_args(sys.argv[sys.argv.index('--')+1:]).artifacts
folder.mkdir(parents=True, exist_ok=True)
ctx = bpy.context
ctx.preferences.filepaths.temporary_directory = str(folder)
ctx.preferences.filepaths.file_preview_type = 'NONE'
assert addon_utils.enable(ROOT.name, default_set=True)
ui = importlib.import_module(ROOT.name+'.visibility.blender')
geometry = importlib.import_module(ROOT.name+'.visibility.geometry')
provider = ui._provider
checks = []


def check(title, result):
    assert result, title
    checks.append(title)


def query(title, obj, *expected):
    active(obj)
    assert bpy.ops.blosm.analyze_visibility() == {'FINISHED'}, title
    actual = set(ctx.selected_objects)
    assert actual == {obj, *expected}, (title, [o.name for o in actual])
    assert ctx.active_object == obj and scene.camera == render
    assert ctx.view_layer.active_layer_collection.collection == original_collection
    assert scene.cursor.location[:] == cursor
    checks.append(title)
    return ui.current_result(ctx)


scene, mesh = setup_scene()
opts = scene.blosm_visibility
root = scene.collection
render = scene.camera = camera(root, 'Render', (0.,100.,2.))
source = camera(root, 'Test camera')
front = box(root, mesh, 'Front', (0.,10.,2.))
back = box(root, mesh, 'Back', (0.,-10.,2.))
side = box(root, mesh, 'Side', (12.,10.,2.))
far = box(root, mesh, 'Beyond', (0.,30.,2.))
occluder = box(root, mesh, 'Untagged wall', (-5.,5.,2.), (5.,.1,9.), False)
occluder.hide_viewport = True
ctx.view_layer.update()
original_collection = ctx.view_layer.active_layer_collection.collection
cursor = scene.cursor.location[:]
check('Default filters', opts.minimum == 20. and opts.distance == 200. and not opts.create_collection)
check('No collection by default', query('Native frame, self and mutual occlusion', source, front) is None)
opts.minimum = 100.
query('Inclusive full coverage', source, front)
opts.distance = 9.
query('Near wall at 9 m, even though all its vertices are farther', source, front)
opts.distance = 8.99
query('Reject beyond wall distance', source)
opts.distance = 0.
front.scale.x *= -1.
query('Mirrored world transform', source, front)
front.scale.x *= -1.
opts.minimum = 20.
source.data.shift_x = 1.2
query('Shifted Blender camera', source, side)
source.data.shift_x = 0.
source.data.clip_end = 8.
query('Far clip plane', source)
source.data.clip_end = 100.
source.data.type = 'ORTHO'
source.data.ortho_scale = 6.
query('Orthographic frame', source, front)
occluder.hide_viewport = False
occluder.hide_select = True
opts.minimum = 40.
query('Partial obstruction by an unselectable mesh', source, front)
opts.minimum = 60.
query('A half-obscured wall fails 60 percent', source)
occluder.location.x = 0.
opts.minimum = 0.
query('Fully hidden fails even at zero percent', source)
source.data.type = 'PERSP'
source.data.clip_start = 6.
query('A blocker before the near plane does not obscure a wall', source, front)
source.data.clip_start = .1
occluder.hide_viewport = True
query('Hidden obstacle ignored', source, front)
front.hide_select = True
query('Unselectable buildings still block farther ones', source)
front.hide_select = False
front.hide_viewport = True
query('Invisible targets are not obstacles', source, far)
front.hide_viewport = False
del front['building']
front['building:part'] = 'yes'
query('Tagged building part', source, front)
del front['building:part']
query('No untagged mesh selected by default', source)
manual = bpy.data.collections.new('My models')
nested = bpy.data.collections.new('Nested')
manual.children.link(nested)
root.children.link(manual)
nested.objects.link(front)
opts.buildings = manual
query('Collection override with children', source, front)
front['building'] = 'yes'
opts.buildings = None
opts.minimum = 20.
identity = '9007199254740993123'
source['mapillary_image_id'] = identity
source['mapillary_camera_model'] = 'perspective'
source['mapillary_camera_parameters'] = '[0.75, -0.04, 0.005]'
source['mapillary_upright_width'], source['mapillary_upright_height'] = 1200, 800
source.data.shift_x = 1.2
opts.create_collection = True
collision = bpy.data.collections.new('Mapillary '+identity+' — Visible Buildings')
root.children.link(collision)
original = set(front.users_collection)
result = query('Source photo calibration independent of current render framing', source, front)
check('Photo ID and name collision', result != collision and result['mapillary_image_id'] == identity
      and identity in result.name and not collision.objects)
check('Original memberships retained', set(result.objects) == {source, front}
      and set(front.users_collection) == original | {result})
source.name = 'Renamed photo'
result.name = 'Renamed result'
opts.distance = 1.
check('Reuse renamed result and remove stale links',
      query('Empty result contains source', source) == result and set(result.objects) == {source})
opts.distance = 200.
query('Refresh same photo', source, front)
other = camera(root, 'Other')
other['mapillary_image_id'] = '9007199254740993124'
other['mapillary_camera_model'] = 'fisheye'
other['mapillary_camera_parameters'] = '[0.75,0,0]'
other['mapillary_upright_width'], other['mapillary_upright_height'] = 1024, 1024
second = query('Calibrated fisheye', other, front)
check('Distinct results coexist', result != second and set(result.objects) == {source, front})
missing = camera(root, 'Unknown')
missing['mapillary_image_id'] = '111'
missing['mapillary_camera_model'] = 'perspective'
pano = camera(root, 'Panorama')
pano['mapillary_image_id'] = '222'
pano['mapillary_camera_model'] = 'spherical'
for obj in (missing, pano):
    active(obj)
    check('Unsupported source '+obj.name, bpy.ops.blosm.analyze_visibility()=={'CANCELLED'}
          and set(ctx.selected_objects)=={obj})
reverse = query('Reverse direction skips panoramas and unknown calibration', front, source, other)
check('Reverse source retained', set(reverse.objects) == {front, source, other}
      and '2 skipped' in opts.last_result)
other.hide_set(True)
query('Reverse respects hidden cameras', front, source)
other.hide_set(False)
check('Remove reverse collection', bpy.ops.blosm.remove_visibility_result() == {'FINISHED'})
active(other)
check('Remove second photo result', bpy.ops.blosm.remove_visibility_result() == {'FINISHED'}
      and other.name in scene.objects and set(result.objects) == {source, front})
active(source)
child = bpy.data.collections.new('User child')
result.children.link(child)
check('Do not remove collections with user children', bpy.ops.blosm.remove_visibility_result()=={'CANCELLED'})
result.children.unlink(child)
# Test save/reload and links that have become the only remaining membership.
loose = box(result, mesh, 'Manually moved', (400.,400.,2.))
ctx.view_layer.update()
dest = folder/'synthetic.blend'
bpy.ops.wm.save_as_mainfile(filepath=str(dest), check_existing=False)
bpy.ops.wm.open_mainfile(filepath=str(dest), load_ui=False)
scene = ctx.scene
source = scene.objects['Renamed photo']
active(source)
result = ui.current_result(ctx)
check('Exact ID and ownership survive reopen', result.name=='Renamed result'
      and result.get('blosm_visibility_source')==source and result['mapillary_image_id']==identity)
check('Remove saved result', bpy.ops.blosm.remove_visibility_result()=={'FINISHED'})
check('Rescue objects with no original link', 'Manually moved' in scene.collection.objects)
check('Original memberships and colliding name intact', len(scene.objects['Front'].users_collection)==2
      and 'Mapillary '+identity+' — Visible Buildings' in scene.collection.children
      and 'Renamed result' not in scene.collection.children and source.name in scene.objects)

# Verify the conservative photo envelope across portrait, fisheye and
# non-monotonic radial models. No accepted ray may be culled.
rng = np.random.default_rng(408)
directions = np.column_stack((rng.uniform(-3,3,(8192,2)), -np.ones(8192)))
for fisheye in (False, True):
    for focal, k1, k2 in ((.42,0.,0.),(.6,-.12,.04),(.8,-.24,.12),(.68,.1,-.04),(.5,-.6,0.)):
        for w, h in ((1200,800),(800,1200)):
            frame = provider.PhotoFrame(provider.Perspective(w,h,focal,k1,k2), fisheye)
            view = geometry.Camera(np.zeros(3),np.eye(3),.01,10.,frame)
            boxes = np.stack((directions, directions),axis=1)
            valid = frame.contains(directions)
            assert valid.any() and geometry.Frustum(view).intersects(boxes)[valid].all()
checks.append('Conservative frame rejection for 20 radial lens and aspect combinations')
addon_utils.disable(ROOT.name, default_set=True)
check('Unregister releases scene and panel', not hasattr(bpy.types.Scene,'blosm_visibility')
      and not hasattr(bpy.types,'BLOSM_PT_Visibility'))
report = dict(status='passed', checks=checks, blender=bpy.app.version_string)
(folder/'synthetic.json').write_text(json.dumps(report, indent=2),encoding='utf8')
print('Passed', len(checks), 'visibility checks')
