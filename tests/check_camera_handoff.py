"""Blender UI replay of the Berlin previous-photo step, using offline photos.

Record the actual 3D projection on redraw. Comparing just the two photo textures
misses a jump in the scene behind them. Never write the supplied .blend file.
"""
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
import traceback

import bpy
from mathutils import Matrix

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT.parent))
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--scene',required=True,type=Path)
parser.add_argument('--previews',required=True,type=Path)
parser.add_argument('--artifacts',required=True,type=Path)
parser.add_argument('--compare',type=Path,help='Earlier handoff.json for this same scene and layout')
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(parents=True,exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
addon = importlib.import_module(ROOT.name)
addon.register()
from blosm import viewport
from blosm.mapillary import photo

bpy.ops.wm.open_mainfile(filepath=str(args.scene),load_ui=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
photo.get_token = lambda *_:''
window = bpy.context.window_manager.windows[0]
area = max((a for a in window.screen.areas if a.type=='VIEW_3D'),key=lambda a:a.width*a.height)
region = next(r for r in area.regions if r.type=='WINDOW')
space = area.spaces.active
scene = window.scene
layer = window.view_layer
rv = space.region_3d
start = time.monotonic()
source_id = '3936857016421517'
report = dict(blender=bpy.app.version_string,checks=[],frames=[],area=area.type,
              camera=scene.camera.name if scene.camera else '',sidebar=space.show_region_ui,
              view=rv.view_perspective, opacity=photo.opacity(scene))
phase = 'opening'
handler = None


def check(label, condition):
    assert condition,label
    report['checks'].append(label)


def ready(key):
    image = photo.cached_image(key)
    if not image:
        image = photo.load_photo((args.previews/(key+'.jpg')).read_bytes(),key,'')
    return tuple(image.size)


def on_draw():
    if bpy.context.region != region or not viewport.current():
        return
    s = viewport.current().surface
    report['frames'].append(dict(phase=phase, time=time.monotonic()-start,
        key=s.identity,weight=s.motion.weight if s.motion else None, mode=rv.view_perspective,
        zoom=rv.view_camera_zoom,offset=tuple(rv.view_camera_offset),
        camera=space.camera.name if space.camera else '',
        size=(region.width,region.height), lens=space.lens,
        view=[tuple(row) for row in rv.view_matrix],
        projection=[tuple(row) for row in rv.window_matrix]))


def wait(predicate):
    until = time.monotonic()+15
    while not predicate():
        if time.monotonic()>until:
            raise TimeoutError(phase)
        yield


def redraw(name):
    global phase
    phase = name
    area.tag_redraw()
    yield from wait(lambda:report['frames'] and report['frames'][-1]['phase']==name)
    return report['frames'][-1]


def errors(frame, stable):
    """Reproject 25 fixed 3D points 30 m in front of the settled photo.

    Use the visible part of the actual camera border and double precision.
    Reversing the full clip matrix in single precision loses accuracy along Z.
    """
    import numpy as np
    w, h = stable['size']
    p = np.array(stable['projection'])
    view = np.array(frame['view']) @ np.linalg.inv(np.array(stable['view']))
    projection = np.array(frame['projection']) @ view
    x0, y0, x1, y1 = report['grid']
    result = []
    for u in np.linspace(x0,x1,5):
        for v in np.linspace(y0,y1,5):
            x = (2*u/w-1.+p[0,2])/p[0,0]
            y = (2*v/h-1.+p[1,2])/p[1,1]
            point = projection @ (30*x,30*y,-30,1)
            result.append(float(np.hypot((point[0]/point[3]+1)*w/2-u,
                                         (point[1]/point[3]+1)*h/2-v)))
    return result


def click_previous(s):
    arrow = s.controls.arrows['previous']
    assert arrow.visible
    r, scale = arrow.rect, s.session.frame.scale
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='LEFTMOUSE',value=value,
            x=round(region.x+scale*(r.x+r.width/2)),y=round(region.y+scale*(r.y+r.height/2)))


def path_error(record, start, end):
    """This pair has the same lens and frame. Only its pose should move."""
    weight = record['weight']
    a, b = [Matrix(r['view']).inverted() for r in (start, end)]
    pose = Matrix.LocRotScale(a.translation.lerp(b.translation,weight),
                               a.to_quaternion().slerp(b.to_quaternion(),weight),None)
    return max(errors(record,dict(start,view=pose.inverted())))


def scenario():
    global handler,phase
    yield
    src = next(o for o in scene.objects if o.get('mapillary_image_id')==source_id)
    report['source_size'] = ready(source_id)
    layer.objects.active = src
    src.select_set(True)
    check('open source', bpy.ops.blosm.view_mapillary_photo('EXEC_DEFAULT',True)=={'FINISHED'})
    s = viewport.current().surface
    yield from wait(lambda:s.cameras.index and s.session.frame.available.x<1)
    target_id = s.controls.moves['previous']
    target = s.cameras.objects[target_id]
    report.update(target_id=target_id,target_size=ready(target_id),source_lens=src.data.lens,
                  target_lens=target.data.lens,scale=s.session.frame.scale,frame=vars(s.session.frame.available))
    handler = bpy.types.SpaceView3D.draw_handler_add(on_draw,(),'WINDOW','POST_VIEW')
    original = yield from redraw('source')
    border = s.photo_rect(s.session.frame)
    report['grid'] = [v*s.session.frame.scale for v in (
        border.x+.05*border.width, border.y+.05*border.height,
        border.x+.95*border.width, border.y+.95*border.height)]
    bpy.ops.screen.screenshot(filepath=str(folder/'source.png'))
    phase = 'previous'
    click_previous(s)
    yield from wait(lambda:s.identity==target_id)
    yield from redraw('arrived')
    steady = yield from redraw('steady')
    track = [r for r in report['frames'] if r['phase']=='previous' and r['weight'] is not None]
    check('previous animates between the requested photos', len(track)>1)
    report['motion_errors'] = [path_error(r,original,steady) for r in track]
    check('click lands on previous camera',scene.camera==target and rv.view_perspective=='CAMERA')
    s.move(source_id)
    yield from wait(lambda:s.identity==source_id)
    original = yield from redraw('repeat')
    s.move(target_id)
    for t,name in ((0.,'outgoing'),(.999999,'incoming'),(1.1,'native')):
        step = s.motion
        step.clock = lambda:step.started+t*step.duration
        s.animate(0.)
        frame = yield from redraw(name)
        if name=='outgoing':
            report['start_errors'] = errors(frame,original)
        if name=='incoming':
            last = frame
        if name!='outgoing':
            bpy.ops.screen.screenshot(filepath=str(folder/(name+'.png')))
    steady = yield from redraw('settled')
    report['end_errors'] = errors(last,steady)
    report['settling_errors'] = errors(frame,steady)
    if args.compare:
        previous = json.loads(args.compare.read_text(encoding='utf8'))
        assert previous['target_id']==target_id and previous['frame']==report['frame']
        def earlier(name):
            return next(r for r in previous['frames'] if r['phase']==name)
        report['comparison'] = {'original':errors(earlier('incoming'),earlier('native')),
                                'current':report['end_errors']}
    for key in ('start_errors','end_errors','settling_errors','motion_errors'):
        check(key+' below one pixel', max(report[key]) < 1.)


steps = scenario()
def tick():
    try:
        with bpy.context.temp_override(window=window,area=area,region=region):
            next(steps)
        return .04
    except StopIteration:
        report.update(status='passed')
    except Exception:
        report.update(status='failed',error=traceback.format_exc())
    if handler:
        bpy.types.SpaceView3D.draw_handler_remove(handler,'WINDOW')
    (folder/'handoff.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print(json.dumps({k:v for k,v in report.items() if k in ('status','checks','error')}),flush=True)
    if viewport.current():
        viewport.current().close('USER')
    addon.unregister()
    bpy.ops.wm.quit_blender()


bpy.app.timers.register(tick,first_interval=.6)
