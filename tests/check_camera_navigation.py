"""Isolated Blender UI regression for both Mapillary viewer entry points.

Run with --enable-event-simulate. No network or developer credentials used.
Optionally pass --scene <berlin_visibility.blend> to inspect real camera links.
"""
import argparse
import importlib
import json
import math
from pathlib import Path
import struct
import sys
import time
import traceback
from urllib.parse import parse_qs, urlsplit
import zlib

import bpy
import gpu

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT.parent))
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--artifacts',type=Path,required=True)
parser.add_argument('--scene',type=Path)
parser.add_argument('--previews',type=Path)
parser.add_argument('--panorama',type=Path,help='Packed photos to pair with a real camera import')
parser.add_argument('--count',type=int,default=0)
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(parents=True,exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
addon = importlib.import_module(ROOT.name)
addon.register()
from blosm import viewport
from blosm.mapillary import photo
from blosm.imagery import photos
from blosm.viewport.ui import InputEvent, HANDLED, PASS_THROUGH
from blosm.viewport import visibility

if args.scene:
    bpy.ops.wm.open_mainfile(filepath=str(args.scene),load_ui=False)
    bpy.context.preferences.filepaths.temporary_directory = str(folder)
    bpy.context.preferences.filepaths.file_preview_type = 'NONE'

runtime = photo.runtime
runtime.show_result = lambda *_:None
photo.get_token = lambda *_:'fixture-token'
window = bpy.context.window_manager.windows[0]
area = next(a for a in window.screen.areas if a.type=='VIEW_3D')
region = next(r for r in area.regions if r.type=='WINDOW')
space = area.spaces.active
scene = window.scene
layer = window.view_layer
report = dict(blender=bpy.app.version_string,backend=gpu.platform.backend_type_get(),checks=[])
checks = report['checks']
transports = []
start = time.monotonic()


def check(label,condition):
    assert condition,label
    checks.append(label)


def png(color, width=320, height=160):
    def chunk(key,payload):
        return struct.pack('>I',len(payload))+key+payload+struct.pack('>I',zlib.crc32(key+payload)&0xffffffff)
    rows = (b'\0'+bytes((*color,255))*width)*height
    return (b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',width,height,8,6,0,0,0))
            +chunk(b'IDAT',zlib.compress(rows))+chunk(b'IEND',b''))


class Transport:
    max_requests = 1

    def __init__(self,**kwargs):
        self.pending = None
        self.closed = self.release = self.failure = self.waiting = False
        transports.append(self)

    def submit(self,request):
        query = parse_qs(urlsplit(request.url).query)
        if 'image_ids' in query:
            self.identity = query['image_ids'][0]
            data = json.dumps({'data':[{'id':self.identity,'thumb_2048_url':
                                        'https://scontent.example.fbcdn.net/sample.jpg'}]}).encode()
            self.pending = (1,data,None)
        else:
            assert not request.headers
            self.waiting = True
            self.pending = (2,png((190,123,51)),None)
        return self.pending[0]

    def poll(self):
        if self.waiting and not self.release:
            return None
        result,self.pending = self.pending,None
        if result and self.failure and self.waiting:
            return result[0],None,RuntimeError('Simulated network failure')
        return result

    def close(self):
        self.closed = True


photos.DownloadTransport = Transport


def key(i):
    return str(9007199254740993+i)


def camera(i,x,y,pano=False,sequence='route',packed=True,heading=0):
    obj = bpy.data.objects.new('Test '+key(i),bpy.data.cameras.new('Test'))
    scene.collection.objects.link(obj)
    obj.location = (x,y,2)
    obj.rotation_euler = (math.pi/2,0,-math.radians(heading))
    if pano:
        obj.data.type = 'PANO'
    for name,value in dict(image_id=key(i),camera_model='spherical' if pano else 'perspective',
            metadata='{}',orientation_source='computed_rotation',exif_orientation=1,
            sequence_id=sequence,captured_at=str(1700000000000+1000*i)).items():
        obj['mapillary_'+name] = value
    if packed:
        size = (4096,2048) if args.count and i in (1,2) else (320,160)
        photo.load_photo(png((67,150,185) if pano else (151,63,61),*size),key(i),'Navigation test')
    return obj


def wait_for(predicate):
    until = time.monotonic()+15
    while not predicate():
        if time.monotonic()>until:
            raise TimeoutError('Wait after: '+str(checks[-1:]))
        yield


def pointer(item, event_type, value):
    r,s = item.rect,viewport.current().frame.scale
    assert item.visible
    window.event_simulate(type=event_type,value=value,
        x=round(region.x+s*(r.x+r.width/2)),y=round(region.y+s*(r.y+r.height/2)))


def click(item):
    for value in ('PRESS','RELEASE'):
        pointer(item,'LEFTMOUSE',value)


def open_flat(obj):
    window.view_layer.objects.active = obj
    obj.select_set(True)
    assert bpy.ops.blosm.view_mapillary_photo('EXEC_DEFAULT',True)=={'FINISHED'}
    assert viewport.current()
    return viewport.current().surface


def frame_error(viewer):
    """Signed displacement of the projected camera border in physical pixels."""
    frame = viewer.session.frame
    r = viewer.photo_rect(frame)
    a = frame.available
    return ((r.x+r.width/2-a.x-a.width/2)*frame.scale,
            (r.y+r.height/2-a.y-a.height/2)*frame.scale)


def fitted(viewer):
    frame = viewer.session.frame
    r, a = viewer.photo_rect(frame), frame.available
    gap = min(a.width-r.width, a.height-r.height)
    return max(map(abs,frame_error(viewer)))<1 and 0 <= gap < 3


def relative_framing(viewer):
    """Measure the projected image, independently of Blender's zoom formula."""
    frame = viewer.session.frame
    r, a = viewer.photo_rect(frame), frame.available
    dx, dy = frame_error(viewer)
    return (max(r.width/(a.width-2), r.height/(a.height-2)),
            dx/(frame.scale*a.width), dy/(frame.scale*a.height))


def zoom_and_pan():
    rv = space.region_3d
    # Enlarge a fitted view by 50% and move the center away from both axes.
    base = 50*math.sqrt(2.)
    rv.view_camera_zoom = (base+rv.view_camera_zoom)*math.sqrt(1.5)-base
    x, y = rv.view_camera_offset
    rv.view_camera_offset = (x/1.5+.02, y/1.5-.015)
    rv.update()
    area.tag_redraw()


def view_controls(view):
    return (view.show_gizmo_navigate, view.overlay.show_text,
            view.overlay.show_stats, view.show_region_toolbar)


def compare_lens(s, other):
    """Compare a real Berlin photo while inspecting a building in the viewer."""
    camera, original = s.obj, s.image
    building = next(o for o in layer.objects if str(o.get('id'))=='288224757')
    bpy.ops.object.select_all(action='DESELECT')
    building.select_set(True)
    layer.objects.active = building
    area.tag_redraw()
    yield
    lens = bpy.ops.blosm.mapillary_lens
    check('lens available with building active',lens.poll() and photo.imported_camera(bpy.context) is None)
    bpy.ops.screen.screenshot(filepath=str(folder/'building_original.png'))
    check('start correction with building active',lens(corrected=True)=={'FINISHED'})
    yield from wait_for(lambda:runtime.active is None)
    corrected = s.image
    check('correcting preserves building selection and view',
          corrected.get('mapillary_rectification') and scene.camera==camera
          and layer.objects.active==building and building.select_get())
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'building_corrected.png'))
    check('restore original with building active',lens(corrected=False)=={'FINISHED'}
          and s.image==original and layer.objects.active==building)
    layer.objects.active = None
    check('reuse corrected image without active object',lens(corrected=True)=={'FINISHED'}
          and s.image==corrected and layer.objects.active is None)
    other.select_set(True)
    layer.objects.active = other
    background = photo.photo_background(other).image
    check('selecting another camera still targets the displayed photo',
          lens(corrected=False)=={'FINISHED'} and s.image==original and scene.camera==camera
          and layer.objects.active==other and photo.photo_background(other).image==background)
    camera.data.show_background_images = False
    check('hidden photo has no switch',not lens.poll())
    camera.data.show_background_images = True


def check_camera_lock(s):
    ui, rv = s.controls, space.region_3d
    title = 'panorama' if s.immersive else 'photo'
    sequence = ui.title
    check(title+' begins with sequence index',ui.counter.visible and sequence)
    camera = s.obj
    pose = camera.matrix_world.copy()
    if s.immersive:
        s.handle(InputEvent('WHEELUPMOUSE','PRESS'))
        check('zoom running before external lock',s.animating)
        space.lock_camera = True
    else:
        click(ui.lock)
    yield from wait_for(lambda:space.lock_camera and not ui.enabled)
    check(title+' lock hides sequence strip',not ui.counter.visible and not ui.order.width)
    check(title+' lock hides both kinds of arrows',
          ui.lock.get_value() and not any(a.visible for a in ui.arrows.values()))
    view = s.view_state(), rv.view_camera_zoom, tuple(rv.view_camera_offset)
    for event in ('WHEELUPMOUSE','NUMPAD_MINUS','TRACKPADPAN','MIDDLEMOUSE','NUMPAD_0','UP_ARROW'):
        check(title+' blocks '+event,s.handle(InputEvent(event,'PRESS',145,175))==HANDLED)
    s.handle(InputEvent('RIGHT_ARROW','PRESS',alt=True))
    ui.go('next')
    s.move(ui.moves['next'])
    check(title+' blocks camera switches',s.obj==camera and s.target is None)
    if s.immersive:
        s.drag_look(90,40)
        check('locking stops the zoom tail',not s.animating)
    mesh = scene.objects['Cube']
    bpy.ops.object.select_all(action='DESELECT')
    mesh.select_set(True)
    layer.objects.active = mesh
    bpy.ops.object.mode_set(mode='EDIT')
    check(title+' passes mesh editing inputs',all(
        s.handle(InputEvent(k,'PRESS',145,175))==PASS_THROUGH for k in ('LEFTMOUSE','G','R','S','TAB')))
    check(title+' passes mesh select more and less',all(
        s.handle(InputEvent(k,'PRESS',ctrl=True))==PASS_THROUGH for k in ('NUMPAD_PLUS','NUMPAD_MINUS')))
    bpy.ops.mesh.select_all(action='SELECT')
    x = mesh.data.vertices[0].co.x
    bpy.ops.transform.translate(value=(.125,0,0))
    yield
    check(title+' lock remains accessible in Edit Mode',ui.lock.visible and ui.slider.visible and ui.close.visible)
    bpy.ops.screen.screenshot(filepath=str(folder/(title+'_locked.png')))
    bpy.ops.object.mode_set(mode='OBJECT')
    yield
    check(title+' allows mesh edits without moving the view',
          math.isclose(mesh.data.vertices[0].co.x,x+.125,abs_tol=1e-5)
          and camera.matrix_world==pose and viewport.current() is s.session
          and view==(s.view_state(),rv.view_camera_zoom,tuple(rv.view_camera_offset)))
    check(title+' keeps the chosen mesh active after editing',layer.objects.active==mesh)
    if s.immersive:
        click(ui.lock)
    else:
        space.lock_camera = False
    yield from wait_for(lambda:not space.lock_camera and ui.enabled)
    check(title+' unlock restores navigation',ui.arrows['next'].visible and not ui.lock.get_value())
    check(title+' unlock restores sequence index',ui.counter.visible and ui.title==sequence)


def check_turn_pixels(s):
    """Sample the projected GPU glyphs even on a hidden window with no front buffer."""
    import gpu
    from blosm.viewport.ground import DEPTH, RADIUS, SQUASH
    ui, frame = s.controls, s.session.frame
    surface = gpu.types.GPUOffScreen(region.width,region.height)
    original = gpu.state.viewport_get()
    try:
        with surface.bind():
            gpu.state.viewport_set(0,0,region.width,region.height)
            buffer = gpu.state.active_framebuffer_get()
            buffer.clear(color=(0.,0.,0.,0.))
            with s.session.painter.state(frame) as painter:
                for key in ('turn_left','turn_right','turn_around'):
                    ui.arrows[key].draw(painter,ui.router)

            def white(key,x,y):
                dx,dy = ui.directions[key]
                dx,dy = dx+RADIUS*x,dy+RADIUS*y
                scale = ui.pad.scale/(1+DEPTH*dy)
                u = int((ui.pad.x+dx*scale)*frame.scale)
                v = int((ui.pad.y+dy*scale*SQUASH)*frame.scale)
                pixel = buffer.read_color(u,v,1,1,4,0,'FLOAT')
                pixel.dimensions = 4
                return min(pixel[i] for i in range(3))>.6

            for key,sign in [('turn_left',1),('turn_right',-1)]:
                check(key+' stem and arrowhead point the correct way',
                      white(key,sign*.33,-.43) and white(key,-sign*.66,.29)
                      and not white(key,-sign*.33,-.43))
            check('U-turn has two stems, an arch and an open center',
                  white('turn_around',-.42,-.33) and white('turn_around',.42,-.33)
                  and white('turn_around',0,.57) and not white('turn_around',0,0))
    finally:
        gpu.state.viewport_set(*original)
        surface.free()


def sample_move(s, fraction):
    """Freeze the real timer at a reproducible point, including on slow GPUs."""
    move = s.motion
    move.clock = lambda:move.started+move.duration*fraction
    s.animate(0.)


def sample_travel(s, fraction):
    move = s.motion
    sample_move(s, (move.travel_start+fraction*move.travel_duration)/move.duration)


def check_lens_change(s, a, e):
    """Replay the Berlin lens ratio in both directions using actual viewport matrices."""
    rv = space.region_3d
    lenses = a.data.lens, e.data.lens
    def at(seconds):
        sample_move(s, seconds/s.motion.duration)
        return rv.view_matrix.inverted().translation, rv.window_matrix[1][1]

    s.move(key(4))
    out = s.motion
    check('wide destination has a separate zoom-out',out.zoom_duration>0 and not out.travel_start)
    _, narrow = at(0.)
    eye, halfway = at(out.travel_duration*.5)
    check('moving to a wider photo holds magnification during travel',
          (eye-a.location.lerp(e.location,.5)).length<.001 and abs(halfway-narrow)<1e-5)
    eye, middle = at(out.travel_duration+out.zoom_duration*.5)
    check('zoom-out keeps the destination pose and shows only its photo',
          (eye-e.location).length<.001 and out.weight==1 and scene.camera==a and middle<narrow)
    _, wide = at(out.duration*.99999)
    sample_move(s,1.1)
    check('arrives at full destination scale without a jump',
          scene.camera==e and wide<middle and abs(wide-rv.window_matrix[1][1])<1e-5)
    s.move(key(0))
    back = s.motion
    eye, start = at(back.zoom_duration*.5)
    check('reverse step zooms in at the original eye before blending',
          back.travel_start>0 and (eye-e.location).length<.001 and back.weight==0
          and abs(start-middle)<1e-5)
    eye, halfway = at(back.travel_start+back.travel_duration*.5)
    check('reverse step travels at the same fixed scale',
          (eye-a.location.lerp(e.location,.5)).length<.001 and abs(halfway-narrow)<1e-5)
    sample_move(s,1.1)
    check('round trip retains both native lenses and framing',
          scene.camera==a and (a.data.lens,e.data.lens)==lenses and fitted(s))


def check_blend_pixels(s):
    frame = s.session.frame
    surface = gpu.types.GPUOffScreen(region.width, region.height, format='RGBA16F')
    original = gpu.state.viewport_get()
    try:
        with surface.bind():
            gpu.state.viewport_set(0,0,region.width,region.height)
            buffer = gpu.state.active_framebuffer_get()
            with s.session.painter.state(frame) as painter:
                gpu.state.blend_set('NONE')
                for t in (0., .5, .99):
                    sample_travel(s,t)
                    s.blend.draw(painter,s.motion,.37)
                    pixel = buffer.read_color(region.width//2,region.height//2,1,1,4,0,'FLOAT')
                    pixel.dimensions = 4
                    weight = t*t*(3-2*t)
                    flat = [((a/255+.055)/1.055)**2.4 for a in (151,63,61)]
                    expected = [a+(b/255-a)*weight for a,b in zip(flat,(67,150,185))]
                    check(f'photo/panorama blend and constant opacity at {t}',
                          math.dist(tuple(pixel),(*expected,.37))<.015)
    finally:
        gpu.state.viewport_set(*original)
        surface.free()


def check_moves(s, a, b, d, e):
    rv = space.region_3d
    counts = len(bpy.data.cameras), len(bpy.data.objects)
    def released():
        return (not s.session.projection and not space.use_local_camera
                and (len(bpy.data.cameras),len(bpy.data.objects))==counts)
    initial = (a.matrix_world.copy(), b.matrix_world.copy(), a.data.lens, b.data.lens,
               scene.render.resolution_x, scene.render.resolution_y, space.lens)
    check_lens_change(s,a,e)
    # Offer another right step 1 m farther away, with a matching field of
    # view on a different sensor. The first photo remains the sequence head.
    alternative = camera(18,5,0,sequence='side')
    alternative.data.sensor_fit = 'HORIZONTAL'
    alternative.data.sensor_width = 24.
    alternative.data.lens = a.data.lens*1.04*24./a.data.sensor_width
    layer.update()
    s.cameras.invalidate()
    yield from wait_for(lambda:s.controls.moves.get('right')==key(18))
    check('index prefers comparable scale across sensors without changing sequence',
          s.controls.moves['next']==key(1))
    s.move(key(18))
    sample_move(s,.5)
    check('small lens change remains part of one continuous move',
          s.motion.zoom_duration==0 and abs(s.motion.zoom_weight-.5)<1e-5
          and s.motion.zoom_weight==s.motion.weight)
    s.cancel_load()
    alternative_data = alternative.data
    bpy.data.objects.remove(alternative,do_unlink=True)
    bpy.data.cameras.remove(alternative_data)
    s.cameras.invalidate()
    yield from wait_for(lambda:s.controls.moves.get('right')==key(4))
    s.move(key(1))
    check('prepared move retains source and both images until handoff',
          s.motion and s.obj==scene.camera==a and s.motion.target.obj==b and not transports)
    ui = s.controls
    sample_move(s,.05/s.motion.duration)
    check('source controls fade out without changing the displayed sequence number',
          not ui.navigation.visible and ui.title=='1 / 6' and abs(ui.navigation_alpha-.5)<1e-4)
    check_blend_pixels(s)
    sample_move(s,.99)
    check('incoming panorama uses its own ground layout and sequence position',
          ui.incoming and ui.title=='2 / 6' and ui.navigation_alpha>.98
          and ui.image==s.session.frame.available and ui.turn_in_place and ui.moves['forward']==key(2))
    sample_travel(s,.5)
    check('moving camera hides both navigation groups and leaves corner controls live',
          not ui.navigation_alpha and not ui.navigation.visible and ui.message.width
          and all(item in tuple(ui.root.leaves()) for item in (ui.close,ui.lock,ui.slider,ui.credit)))
    s.handle(InputEvent('RIGHT_ARROW','PRESS',alt=True))
    check('hidden sequence advances from the current target',s.motion.follow_up==key(2))
    s.handle(InputEvent('LEFT_ARROW','PRESS',alt=True))
    check('hidden sequence can remove a queued step',s.motion.follow_up is None)
    check('transient projection belongs only to the browsing viewport',
          space.use_local_camera and not space.camera.users_collection
          and space.camera!=scene.camera and space.camera!=layer.objects.active)
    snapshot = folder/'during_step.blend'
    bpy.ops.wm.save_as_mainfile(filepath=str(snapshot),copy=True)
    with bpy.data.libraries.load(str(snapshot),link=False) as (source,_):
        check('saving omits temporary camera and data',
              len(source.cameras)==counts[0] and len(source.objects)==counts[1])
    check('save resumes the same projection at the moving eye',s.owns_view() and s.motion)
    check('halfway through mixed step the real eye is midway between cameras',
          (rv.view_matrix.inverted().translation-a.location.lerp(b.location,.5)).length<.001
          and space.use_local_camera and space.camera not in (a,b) and scene.camera==a)
    check('camera poses and render settings unchanged during move',
          initial[:-1]==(a.matrix_world,b.matrix_world,a.data.lens,b.data.lens,
                         scene.render.resolution_x,scene.render.resolution_y))
    check('moving view blocks native picking and zoom',all(
          s.handle(InputEvent(k,'PRESS',145,175))==HANDLED for k in ('LEFTMOUSE','WHEELUPMOUSE')))
    space.lock_camera = True
    yield from wait_for(lambda:not s.animating)
    check('locking mid-move returns to the original photo without moving its camera',
          scene.camera==s.obj==a and not s.target and not b.hide_get()
          and rv.view_perspective=='CAMERA' and space.lens==initial[-1] and fitted(s))
    check('lock releases the temporary camera',released())
    s.set_locked(False)
    # Simulate a failure after the native action has already changed camera,
    # render size, active object, selection and the target's background slot.
    from unittest.mock import patch
    original = photo.show_photo
    def failed_handoff(*args):
        original(*args)
        raise RuntimeError('Failed camera handoff')
    with patch.object(photo,'show_photo',failed_handoff):
        s.move(key(3))
        sample_move(s,1.1)
    check('failed endpoint commit rolls back the native scene and keeps retry',
          s.failed and s.controls.retry.visible and s.obj==scene.camera==a and not d.select_get()
          and photo.photo_background(d) is None and rv.view_perspective=='CAMERA'
          and (scene.render.resolution_x,scene.render.resolution_y,space.lens)==initial[-3:])
    check('failed handoff releases the temporary camera',released())
    s.cancel_load()
    s.move(key(3))
    motion = s.motion
    sample_travel(s,.5)
    space.show_region_ui = True
    yield from wait_for(lambda:s.session.frame.available.width<s.session.frame.region.width-50)
    check('resize preserves move and both endpoints',s.motion is motion and abs(motion.weight-.5)<1e-5)
    s.move(key(1))
    s.move(key(4))
    check('only the latest request follows the active move',
          s.motion is motion and motion.follow_up==key(4) and not transports)
    sample_move(s,.98)
    check('no fade-in at skipped destination',not ui.navigation_alpha)
    sample_move(s,1.1)
    check('queued step skips intermediate portrait scene and undo edits',
          s.motion and s.motion.source.obj==s.obj==d and s.motion.target.obj==e and scene.camera==a
          and photo.photo_background(d) is None and not transports)
    check('no navigation flash at the start of the queued move',not ui.navigation_alpha)
    sample_move(s,.95)
    check('last step fades in the new sequence',ui.incoming and 0<ui.navigation_alpha<1
          and ui.title=='1 / 2' and ui.moves['next']==key(5))
    sample_move(s,1.1)
    yield from wait_for(lambda:s.obj==e)
    check('navigation active on arrival',ui.navigation.visible and ui.navigation_alpha==1
          and ui.shortcuts is None and ui.title=='1 / 2')
    check('queued step settles on final native camera',
          not s.preview and s.obj==scene.camera==e and fitted(s) and space.lens==initial[-1])
    check('successive moves release their shared projection',released())
    space.show_region_ui = False
    yield from wait_for(lambda:s.session.frame.available.width>s.session.frame.region.width-2)
    s.move(key(0))
    sample_move(s,.4)
    a.hide_set(True)
    yield from wait_for(lambda:not s.motion)
    check('hidden animated destination leaves current view intact',
          s.obj==scene.camera==e and rv.view_perspective=='CAMERA' and not s.target)
    check('destination invalidation releases the temporary camera',released())
    a.hide_set(False)
    s.cameras.invalidate()
    yield from wait_for(lambda:not s.preparing and key(0) in s.cameras.objects)
    s.move(key(0))
    yield from wait_for(lambda:s.obj==a)
    temporary = camera(17,2,2,heading=179)
    temporary.rotation_euler.rotate_axis('Z',.25)
    layer.update()
    s.cameras.invalidate()
    yield from wait_for(lambda:key(17) in s.cameras.objects)
    s.move(key(17))
    sample_move(s,.5)
    check('near-opposite headings with roll keep a normalized view rotation',
          abs(space.region_3d.view_rotation.magnitude-1)<1e-5 and s.motion.angle>3.)
    bpy.data.objects.remove(temporary,do_unlink=True)
    yield from wait_for(lambda:s.motion is None)
    check('deleting a moving target keeps the last committed photo',
          s.obj==scene.camera==a and s.target is None and rv.view_perspective=='CAMERA')


def check_photo_turns(s):
    ui = s.controls
    origin = s.obj
    # Two lenses at the same spot and an opposite-facing camera on another pass.
    left = camera(10,0,0,sequence='turns',heading=-90)
    left['mapillary_camera_model'] = 'fisheye'
    right = camera(11,0,0,sequence='turns',heading=90)
    around = camera(12,1,-2,sequence='turns',heading=178)
    back = camera(13,0,-5,sequence='turns')
    layer.update()
    yield from wait_for(lambda:'turn_left' in ui.moves)
    check('five distinct arrows, both turns replace sideways steps',
          set(ui.directions)=={'forward','turn_right','back','turn_around','turn_left'}
          and ui.moves['back']==key(13) and ui.moves['turn_around']==key(12))
    check_turn_pixels(s)
    pointer(ui.arrows['turn_left'],'MOUSEMOVE','NOTHING')
    yield from wait_for(lambda:ui.router.hover is ui.arrows['turn_left'])
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'photo_turns.png'))
    layer.blosm_mapillary_filters.fisheye = False
    bpy.ops.blosm.apply_mapillary_filters()
    yield from wait_for(lambda:'left' in ui.moves)
    check('filtering a left turn reveals left movement only',
          ui.moves['left']==key(5) and 'turn_left' not in ui.moves and 'turn_right' in ui.moves)
    bpy.ops.blosm.reset_mapillary_filters()
    yield from wait_for(lambda:'turn_left' in ui.moves)
    right.hide_set(True)
    ui.go('turn_right')
    check('stale hidden turn rejected before loading',s.obj==origin and not transports)
    yield from wait_for(lambda:'right' in ui.moves)
    check('right fallback leaves left turn available',ui.moves['right']==key(4) and 'turn_left' in ui.moves)
    right.hide_set(False)
    yield from wait_for(lambda:'turn_right' in ui.moves)
    for action, target in [('turn_left',left),('turn_right',right),('turn_around',around)]:
        click(ui.arrows[action])
        yield from wait_for(lambda:s.obj==target)
        check(action+' displays its cached photo',scene.camera==target and s.image['mapillary_image_id']==s.identity)
        s.move(key(0))
        yield from wait_for(lambda:s.obj==origin)
    for obj in (left,right,around,back):
        obj.hide_set(True)
    yield from wait_for(lambda:'turn_around' not in ui.moves)


def check_panorama_turn(s):
    ui = s.controls
    before = len(transports)
    camera, image = s.obj, s.image
    s.drag_look(36,-31)
    s.handle(InputEvent('WHEELUPMOUSE','PRESS'))
    yield from wait_for(lambda:not s.animating)
    yaw, pitch, fov = s.yaw, s.navigation.pitch, s.fov
    view = space.region_3d.view_matrix.inverted()
    around = ui.arrows['turn_around']
    check('panorama offers in-place U-turn only',around.visible
          and not ui.arrows['turn_left'].visible and not ui.arrows['turn_right'].visible)
    pointer(around,'MOUSEMOVE','NOTHING')
    yield from wait_for(lambda:ui.router.hover is around)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'panorama_turn.png'))
    click(around)
    yield from wait_for(lambda:s.animating and s.yaw!=yaw)
    check('intermediate frame during turn',abs(math.cos(s.yaw-yaw))<1.)
    yield from wait_for(lambda:not s.animating)
    turned = space.region_3d.view_matrix.inverted()
    check('opposite world bearing at the same eye, pitch and zoom',
          abs(math.cos(s.yaw-yaw)+1)<1e-10 and s.navigation.pitch==pitch and s.fov==fov
          and (view.translation-turned.translation).length<1e-4
          and (view.col[0].xyz+turned.col[0].xyz).length<1e-5)
    check('in-place turn keeps image and camera without loading',
          s.obj==camera and s.image==image and camera.hide_get()
          and s.target is None and len(transports)==before)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'panorama_reversed.png'))
    ui.go('turn_around')
    yield from wait_for(lambda:not s.animating)
    check('second turn returns to the same bearing',abs(math.cos(s.yaw-yaw)-1)<1e-10)
    ui.go('turn_around')
    space.lock_camera = True
    yield from wait_for(lambda:not s.animating and not around.visible)
    check('locking stops the turn at the displayed heading',abs(math.cos(s.yaw-yaw)-1)<1e-10)
    space.lock_camera = False
    yield from wait_for(lambda:around.visible)


def check_berlin_turn(s):
    # Both sides of the street are already packed in the Berlin fixture.
    s.move('765397781007016')
    yield from wait_for(lambda:s.identity=='765397781007016')
    ui = s.controls
    check('Berlin turn finds a nearby reverse-facing photo',ui.moves.get('turn_around')=='1231029567855093')
    yield
    arrow = ui.arrows['turn_around']
    pointer(arrow,'MOUSEMOVE','NOTHING')
    yield from wait_for(lambda:ui.router.hover is arrow)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'berlin_turn.png'))
    ui.go('turn_around')
    sample_move(s,.5)
    check('real U-turn interpolates the eye and the bearing',s.motion and s.motion.angle>2.4
          and s.status.startswith('Turn around') and s.identity=='765397781007016')
    yield
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'berlin_turn_mid.png'))
    sample_move(s,1.1)
    yield from wait_for(lambda:s.identity=='1231029567855093')
    check('Berlin U-turn displays the destination without a request',
          scene.camera==s.obj and s.image['mapillary_image_id']==s.identity and not transports)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'berlin_reversed.png'))


def scenario():
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='ESC',value=value)
    yield
    yield
    if args.panorama:
        with bpy.data.libraries.load(str(args.panorama),link=False) as (source,destination):
            destination.images = source.images
        obj = next(o for o in scene.objects if o.get('mapillary_image_id')=='1079237249490765')
        layer.objects.active = obj
        bpy.ops.blosm.view_mapillary_panorama()
        s = viewport.current().surface
        yield from wait_for(lambda:s.cameras.index is not None and s.ready)
        ui = s.controls
        report.update(indexed=len(s.cameras.index.images), moves=ui.moves, source=s.identity)
        check('cached panorama supplies real directional links',s.immersive and 'back' in ui.moves and not transports)
        s.set_opacity(1.)
        s.session.invalidate()
        yield
        yield from check_panorama_turn(s)
        action = 'back'
        arrow = ui.arrows[action]
        pointer(arrow,'MOUSEMOVE','NOTHING')
        yield from wait_for(lambda:ui.router.hover is arrow)
        yield
        bpy.ops.screen.screenshot(filepath=str(folder/'panorama_hover.png'))
        destination_id = ui.moves[action]
        click(arrow)
        yield from wait_for(lambda:s.target is not None)
        check('panorama click requests the highlighted destination',
              s.target['mapillary_image_id']==destination_id)
        ticket = s.image_ticket
        ui.go('turn_around')
        check('turning cancels a pending camera step',s.animating and s.target is None
              and not s.session.accepts(ticket) and s.obj==obj)
        s.cancel_gesture()
        ui.go(action)
        yield from wait_for(lambda:s.target is not None)
        click(ui.close)
        yield from wait_for(lambda:viewport.current() is None)
        check('panorama cross exits during loading and releases the camera',not obj.hide_get())
        return
    if args.scene:
        viewer = bpy.types.BLOSM_PT_MapillaryViewer
        scene.blosm.dataType = 'osm'
        s = open_flat(scene.camera)
        check('viewer panel hidden for OSM even with a Mapillary photo',not viewer.poll(bpy.context))
        scene.blosm.dataType = 'mapillary'
        check('viewer panel available for Mapillary',viewer.poll(bpy.context))
        yield from wait_for(lambda:s.cameras.index is not None)
        report.update(indexed=len(s.cameras.index.images), sequence=s.controls.title,
                      moves=s.controls.moves, source=s.identity)
        check('real Berlin scene supplies ordinary navigation candidates',
              s.ready and not s.immersive and s.controls.moves and not transports)
        yield
        yield
        bpy.ops.screen.screenshot(filepath=str(folder/'berlin.png'))
        if args.previews:
            yield from wait_for(lambda:s.session.frame.available.x<1)
            check('initial camera fits below viewport headers',fitted(s))
            # Use two original JPGs from the existing optics benchmark.
            source = s.identity
            previous = s.controls.moves['previous']
            right = s.controls.moves['right']
            s.set_opacity(1.)
            yield from check_berlin_turn(s)
            s.move(source)
            yield from wait_for(lambda:s.identity==source)
            yield
            for dest in (previous, right):
                if photo.cached_image(dest) is None:
                    obj = s.cameras.objects[dest]
                    creator = json.loads(obj['mapillary_metadata']).get('creator') or {}
                    photo.load_photo((args.previews/(dest+'.jpg')).read_bytes(),dest,creator.get('username',''))
            frame = s.controls.image
            space.region_3d.view_camera_zoom = 12.
            space.region_3d.view_camera_offset = (.04,0.)
            s.session.invalidate()
            yield from wait_for(lambda:abs(s.controls.image.width-frame.width)>5)
            check('spatial controls follow native zoom and pan inside the photo',
                  abs(s.controls.pad.x-(frame.x+frame.width/2))>5 and
                  all(s.controls.image.contains(a.rect.x,a.rect.y) for a in
                      s.controls.arrows.values() if a.visible and a.key in s.controls.directions))
            panned_width = s.controls.image.width
            space.region_3d.view_camera_offset = (0.,0.)
            space.region_3d.view_camera_zoom = 27.
            s.set_opacity(1.)
            s.session.invalidate()
            yield from wait_for(lambda:s.controls.image.width>panned_width*1.2)
            back = s.controls.arrows['back']
            pointer(back,'MOUSEMOVE','NOTHING')
            yield from wait_for(lambda:s.controls.router.hover is back)
            yield
            bpy.ops.screen.screenshot(filepath=str(folder/'berlin_hover.png'))
            close = s.controls.close
            pointer(close,'MOUSEMOVE','NOTHING')
            yield from wait_for(lambda:s.controls.router.hover is close)
            yield
            bpy.ops.screen.screenshot(filepath=str(folder/'berlin_exit.png'))
            space.region_3d.view_camera_zoom = 12.
            pointer(s.controls.counter,'MOUSEMOVE','NOTHING')
            yield from wait_for(lambda:s.controls.router.hover is s.controls.counter)
            yield
            check('compact sequence counter explains the current position',
                  s.controls.title=='8 / 8' and s.controls.hints['counter']=='Photo 8 of 8 in the current sequence')
            bpy.ops.screen.screenshot(filepath=str(folder/'sequence_hint.png'))
            pointer(s.controls.arrows['previous'],'MOUSEMOVE','NOTHING')
            yield from wait_for(lambda:s.controls.router.hover is s.controls.arrows['previous'])
            yield
            bpy.ops.screen.screenshot(filepath=str(folder/'previous_hint.png'))
            framing = relative_framing(s)
            s.controls.go('previous')
            for t in (0., .1, .3, .5, .7, .9, .999):
                sample_move(s,t)
                ui = s.controls
                if t == .5:
                    check('Berlin midpoint has only travel cue and persistent controls',
                          not ui.navigation.visible and not ui.navigation_alpha
                          and ui.message.width and ui.slider.visible and ui.lock.visible
                          and ui.close.visible and ui.credit.visible)
                if t == .999:
                    check('Berlin destination fades in with the previous sequence number',
                          ui.incoming and ui.title=='7 / 8' and ui.navigation_alpha>.99)
                yield
                yield
                bpy.ops.screen.screenshot(filepath=str(folder/f'berlin_step_{round(100*t):03d}.png'))
            check('real move keeps native source camera until the very end',
                  scene.camera==s.obj and s.identity==source and not transports)
            sample_move(s,1.1)
            yield from wait_for(lambda:s.identity==previous)
            check('real Berlin sequence loads a different packed photo',
                  scene.camera==s.obj and s.image['mapillary_image_id']==previous and not transports)
            yield
            bpy.ops.screen.screenshot(filepath=str(folder/'berlin_previous.png'))
            samples = []
            advance = s.advance_move
            def measure():
                samples.append(time.monotonic())
                advance()
            s.advance_move = measure
            s.controls.go('next')
            yield from wait_for(lambda:s.identity==source)
            s.advance_move = advance
            report.update(move_ticks=len(samples), move_seconds=samples[-1]-samples[0])
            check('real return preserves framing',s.identity==source and math.dist(framing,relative_framing(s))<1e-5)
            s.controls.go('right')
            yield from wait_for(lambda:s.identity==right)
            check('real Berlin spatial step',s.identity==right and s.ready and not transports)
            check('single-image sequence hides the strip',not s.controls.order.width)
            original_x = close.rect.x
            space.show_region_ui = True
            yield from wait_for(lambda:close.rect.x < original_x-50)
            sidebar = next(r for r in area.regions if r.type=='UI')
            sidebar.active_panel_category='Blosm'
            area.tag_redraw()
            yield
            # Collapse Blosm so the full viewer panel fits in the screenshot.
            scale = bpy.context.preferences.system.ui_scale
            for value in ('PRESS','RELEASE'):
                window.event_simulate(type='LEFTMOUSE',value=value,
                    x=sidebar.x+round(64*scale),y=sidebar.y+sidebar.height-round(14*scale))
            for _ in range(8):
                yield
            available = s.session.frame.available
            check('sidebar centers the zoomed photo horizontally',abs(frame_error(s)[0])<1)
            check('exit tracks sidebar and stays clear of sequence',
                  abs(close.rect.x+close.rect.width+12-available.x-available.width)<.01
                  and s.controls.order.x+s.controls.order.width<close.rect.x)
            check('viewport retains the contributor and source button with the sidebar open',
                  s.controls.credit.visible and s.controls.credit.label == 'Mapillary · CC-BY-SA'
                  and s.image['mapillary_creator'] in s.controls.caption)
            pointer(close,'MOUSEMOVE','NOTHING')
            yield from wait_for(lambda:s.controls.router.hover is close)
            yield
            bpy.ops.screen.screenshot(filepath=str(folder/'berlin_exit_sidebar.png'))
            # Jump directly across the edge without a move on the canvas.
            scale = s.session.frame.scale
            window.event_simulate(type='MOUSEMOVE',value='NOTHING',
                x=round(region.x+scale*(available.x+available.width+24)),
                y=round(region.y+scale*(close.rect.y+close.rect.height/2)))
            yield from wait_for(lambda:s.controls.router.hover is None)
            check('sidebar move clears the exit tooltip',viewport.current() is s.session)
            click(close)
            yield from wait_for(lambda:viewport.current() is None)
            check('photo cross exits with sidebar open',space.show_region_ui)
            source_camera = scene.camera
            pose, lens = source_camera.matrix_world.copy(), source_camera.data.lens
            s = open_flat(source_camera)
            yield from wait_for(lambda:s.session.frame.available.x<1 and s.cameras.index is not None)
            yield
            report['center_error_px'] = frame_error(s)
            check('opening cached photo with sidebar centers and fits both axes',fitted(s))
            bpy.ops.screen.screenshot(filepath=str(folder/'centered_sidebar.png'))
            zoom_and_pan()
            yield
            framing = relative_framing(s)
            report['manual'] = framing
            check('150 percent zoom with two-axis pan',abs(framing[0]-1.5)<1e-5
                  and min(abs(v) for v in framing[1:])>.01)
            before_width = s.photo_rect(s.session.frame).width
            bpy.ops.screen.screenshot(filepath=str(folder/'manual.png'))
            # Drag the native N-panel edge far enough to change the limiting axis.
            x, y = sidebar.x, sidebar.y + sidebar.height//2
            for kind, value, delta in [('MOUSEMOVE','NOTHING',0),('LEFTMOUSE','PRESS',0),
                                       ('MOUSEMOVE','NOTHING',140),('MOUSEMOVE','NOTHING',280),
                                       ('LEFTMOUSE','RELEASE',280)]:
                window.event_simulate(type=kind,value=value,x=x-delta,y=y)
                yield
            yield from wait_for(lambda:s.session.frame.available.width < available.width-100)
            yield
            available = s.session.frame.available
            report['wide_sidebar'] = relative_framing(s)
            check('widening sidebar scales the manually adjusted border',
                  s.photo_rect(s.session.frame).width < before_width-5
                  and math.dist(framing,report['wide_sidebar'])<1e-5)
            bpy.ops.screen.screenshot(filepath=str(folder/'wide_sidebar.png'))
            rv = space.region_3d
            rv.view_camera_offset[0] += .03
            rv.update()
            adjusted = relative_framing(s)
            check('a second manual pan moves the border',abs(adjusted[1]-framing[1])>.01)
            space.show_region_ui = False
            yield from wait_for(lambda:s.session.frame.available.width > available.width+50)
            yield
            check('closing sidebar preserves zoom and updated relative pan',
                  math.dist(adjusted,relative_framing(s))<1e-5)
            space.show_region_ui = True
            yield from wait_for(lambda:abs(s.session.frame.available.width-available.width)<1)
            yield
            check('reopening sidebar preserves relative framing without drift',
                  math.dist(adjusted,relative_framing(s))<1e-5)
            check('centering leaves camera pose and lens untouched',
                  source_camera.matrix_world==pose and source_camera.data.lens==lens)
            click(s.controls.lock)
            yield from wait_for(lambda:s.locked)
            yield from compare_lens(s,s.cameras.objects[source])
            check('lens comparison preserves camera lock',space.lock_camera and not s.controls.enabled)
            s.session.request_close()
            yield from wait_for(lambda:viewport.current() is None)
            check('closing locked photo restores original lock',not space.lock_camera)
            space.use_local_camera = True
            space.camera = layer.objects.active
            bpy.ops.blosm.mapillary_lens(corrected=True)
            yield from wait_for(lambda:runtime.active is None)
            check('local camera override targets its own photo',
                  photo.photo_background(space.camera).image.get('mapillary_rectification')
                  and not photo.photo_background(scene.camera).image.get('mapillary_rectification'))
            space.use_local_camera = False
            space.region_3d.view_perspective = 'PERSP'
            check('no lens switch outside camera view',not bpy.ops.blosm.mapillary_lens.poll())
        return

    a = camera(0,0,0)
    b = camera(1,0,4,True)
    c = camera(2,0,8,True)
    d = camera(3,0,12,packed=False)
    photo.load_photo(png((151,63,61),160,320), key(3), 'Portrait test')
    e = camera(4,4,0,sequence='other')
    a.data.lens, e.data.lens = 29.32, 17.80
    a.data.sensor_fit = e.data.sensor_fit = 'HORIZONTAL'
    f = camera(5,-4,0,True,sequence='other')
    g = camera(6,0,16,packed=False)
    h = camera(7,0,20,True,packed=False)
    hidden = camera(8,0,-2)
    for i in range(args.count):
        camera(i+20,100+i%300,100+i//300,sequence='scale',packed=False)
    layer.update()
    hidden.hide_set(True)
    space.show_gizmo_navigate = space.overlay.show_text = True
    space.overlay.show_stats = space.show_region_toolbar = True
    original_controls = view_controls(space)
    other_views = [(v, view_controls(v)) for screen in bpy.data.screens
                   for a in screen.areas for v in a.spaces if v.type=='VIEW_3D' and v!=space]
    bpy.context.preferences.edit.use_global_undo = True
    started = time.monotonic()
    s = open_flat(a)
    report['open_ms'] = (time.monotonic()-started)*1000
    yields = []
    original = s.cameras.advance
    def measured(*params):
        begin = time.monotonic()
        result = original(*params)
        yields.append(1000*(time.monotonic()-begin))
        return result
    s.cameras.advance = measured
    yield from wait_for(lambda:s.cameras.index is not None)
    report.update(index_wall_seconds=time.monotonic()-started, turns=len(yields),
                  index_ms=sum(yields), max_turn_ms=max(yields,default=0))
    s.cameras.advance = original
    report['indexed'] = len(s.cameras.index.images)
    check('visible imported cameras only',report['indexed']==8+args.count)
    yield from wait_for(lambda:not space.show_region_toolbar)
    report.update(initial=original_controls,during=view_controls(space),others=len(other_views),
                  overlays=space.overlay.show_overlays,gizmo=space.show_gizmo)
    check('photo hides only the owner controls',not any(view_controls(space))
          and space.overlay.show_overlays and space.show_gizmo
          and other_views and all(view_controls(v)==state for v,state in other_views))
    ui = s.controls
    check('native ordinary camera has ordered and directional navigation',
          scene.camera==a and ui.title=='1 / 6'
          and ui.moves==dict(next=key(1),forward=key(1),left=key(5),right=key(4)))
    # Wait for the toolbar fade and the resulting layout change before
    # computing coordinates for a simulated click.
    yield from wait_for(lambda:s.session.frame.available.x<1)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'ordinary.png'))
    yield from check_camera_lock(s)
    if not args.count:
        yield from check_moves(s,a,b,d,e)
        yield from check_photo_turns(s)
    click(ui.arrows['next'])
    yield from wait_for(lambda:s.obj==b)
    check('ordinary to panorama in one viewer',s.immersive and b.hide_get()
          and scene.camera==a and space.region_3d.view_perspective=='PERSP' and s.ready)
    check('hidden panorama replaces the ordinary camera as active object',
          layer.objects.active==b and bpy.context.object==b and not b.visible_get()
          and not a.select_get() and scene.camera==a)
    check('temporary hide keeps sequence position',ui.title=='2 / 6')
    check('panorama handoff keeps the toolbar and labels hidden',not any(view_controls(space)))
    yield from check_camera_lock(s)
    space.lock_camera = True
    bpy.ops.wm.save_as_mainfile(filepath=str(folder/'during_view.blend'),copy=True)
    check('save resumes the live camera lock',space.lock_camera)
    space.lock_camera = False
    yield
    yield from wait_for(lambda:not space.show_region_toolbar)
    check('saving keeps the live viewer clean',not any(view_controls(space)))
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'panorama.png'))
    yield from check_panorama_turn(s)
    s.set_opacity(.64)
    before = ui.arrows['forward'].direction
    s.drag_look(-80,10)
    yaw, pitch = s.navigation.yaw, s.navigation.pitch
    check('turning rotates the projected direction toward the target',
          before != ui.arrows['forward'].direction and ui.moves['forward']==key(2))
    click(ui.arrows['forward'])
    yield from wait_for(lambda:s.obj==c)
    check('panorama step carries look direction and transfers temporary hiding',
          s.obj==c and not b.hide_get() and c.hide_get()
          and abs(s.navigation.yaw-yaw)<1e-5 and abs(s.navigation.pitch-pitch)<1e-5)
    check('panorama step activates the hidden destination and keeps unrelated selection',
          layer.objects.active==c and bpy.context.object==c and not c.visible_get()
          and scene.objects['Cube'].select_get() and scene.camera==a)
    check('look sensitivity after a move uses logical pixels',
          (s.navigation.width,s.navigation.height)==(s.session.frame.region.width,s.session.frame.region.height))
    check('eye moves to the requested panorama',(space.region_3d.view_matrix.inverted().translation-c.location).length<1e-4)
    s.move(key(1))
    sample_move(s,.5)
    check('moving between panoramas preserves heading, pitch, field of view and source visibility',
          (space.region_3d.view_matrix.inverted().translation-c.location.lerp(b.location,.5)).length<.001
          and abs(s.look.dot(space.region_3d.view_rotation))>.99999 and c.hide_get() and not b.hide_get()
          and abs(s.fov-2*math.atan(1./space.region_3d.window_matrix[1][1]))<.001)
    s.cancel_load()
    check('cancel while moving restores panorama at original eye',
          s.obj==c and c.hide_get() and (space.region_3d.view_matrix.inverted().translation-c.location).length<.001)
    check('cancel preserves the active panorama',layer.objects.active==c)
    if args.count:
        import gc
        import weakref
        check('two maximum-size packed panoramas',tuple(s.image.size)==(4096,2048)
              and tuple(photo.cached_image(key(1)).size)==(4096,2048))
        total = len(bpy.data.images)
        refs = []
        for i in (1,2,1,2):
            s.move(key(i))
            refs.extend((weakref.ref(s.motion), weakref.ref(s.motion.source.ref)))
            yield from wait_for(lambda:s.identity==key(i))
        gc.collect()
        check('repeated large steps release previous texture references',
              len(bpy.data.images)==total and all(ref() is None for ref in refs) and not transports)
    space.show_region_ui = True
    yield from wait_for(lambda:s.session.frame.available.width < s.session.frame.region.width-50)
    s.handle(InputEvent('RIGHT_ARROW','PRESS',alt=True))
    yield from wait_for(lambda:s.obj==d)
    check('panorama to ordinary restores visibility and native camera state',
          s.obj==scene.camera==d and layer.objects.active==d and not c.hide_get()
          and not s.immersive and not visibility._leases and space.region_3d.view_perspective=='CAMERA')
    check('flat background inherits panorama opacity',abs(photo.photo_background(d).alpha-.64)<1e-5)
    check('panorama to portrait photo fits the visible area',fitted(s))
    zoom_and_pan()
    portrait_framing = relative_framing(s)
    s.move(key(0))
    yield from wait_for(lambda:s.obj==a)
    check('portrait to wide photo preserves relative framing',
          math.dist(portrait_framing,relative_framing(s))<1e-5)
    space.show_region_ui = False
    yield from wait_for(lambda:s.session.frame.available.width > s.session.frame.region.width-2)
    check('closing sidebar refits the wide image at the same relative zoom and pan',
          math.dist(portrait_framing,relative_framing(s))<1e-5)
    click(ui.arrows['right'])
    yield from wait_for(lambda:s.obj==e)
    check('spatial move crosses sequences',ui.title=='1 / 2' and scene.camera==e)
    s.move(key(0))
    yield from wait_for(lambda:s.obj==a)
    check('already packed images never start downloads',not transports)

    settings = layer.blosm_mapillary_filters
    settings.panoramic = False
    bpy.ops.blosm.apply_mapillary_filters()
    yield from wait_for(lambda:ui.moves.get('next')==key(3))
    check('live filter skips panoramas in both navigation paths',
          ui.moves==dict(next=key(3),forward=key(3),right=key(4)))
    bpy.ops.blosm.reset_mapillary_filters()
    yield from wait_for(lambda:ui.moves.get('next')==key(1))
    e.hide_set(True)
    s.handle(InputEvent('RIGHT_ARROW','PRESS'))
    check('newly hidden targets rejected even before the next refresh',s.obj==a)
    yield from wait_for(lambda:'right' not in ui.moves)
    s.move(key(3))
    yield from wait_for(lambda:s.obj==d)
    s.handle(InputEvent('UP_ARROW','PRESS',alt=True))
    yield from wait_for(lambda:transports[-1].waiting)
    old = transports[-1]
    check('uncached request keeps original native view',s.target==g and scene.camera==s.obj==d)
    check('navigation stays active during download',ui.navigation.visible and ui.navigation_alpha==1)
    s.handle(InputEvent('UP_ARROW','PRESS'))
    check('repeating a spatial step leaves the same transfer running',len(transports)==1 and not old.closed)
    s.handle(InputEvent('UP_ARROW','PRESS',alt=True))
    yield from wait_for(lambda:transports[-1].waiting)
    check('rapid next cancels obsolete request and skips to the next destination',
          old.closed and len(transports)==2 and transports[-1].identity==key(7))
    transports[-1].release = True
    yield from wait_for(lambda:s.motion or s.failed)
    check('delayed download enters the same animation path',s.motion and s.obj==scene.camera==d)
    yield from wait_for(lambda:s.obj==h or s.failed)
    check('newest download wins and switches to panorama',s.obj==h and h.hide_get()
          and not photo.cached_image(key(6)) and s.immersive and not s.failed)
    check('downloaded panorama is active and hidden',layer.objects.active==h and not h.visible_get())
    around = ui.arrows['turn_around']
    original_turn = around.rect
    s.handle(InputEvent('DOWN_ARROW','PRESS',alt=True))
    yield from wait_for(lambda:transports[-1].waiting)
    check('previous photo download keeps the panorama turn button fixed',
          around.visible and around.rect==original_turn and ui.cancel.visible)
    transports[-1].failure = transports[-1].release = True
    yield from wait_for(lambda:s.failed)
    check('retry message keeps the panorama turn button fixed',
          around.visible and around.rect==original_turn)
    check('failure leaves panorama, credit and controls usable',
          s.obj==h and s.ready and s.identity==key(7) and ui.retry.visible and h.hide_get())
    check('failed request keeps the active panorama',layer.objects.active==h)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'error.png'))
    click(ui.retry)
    yield from wait_for(lambda:len(transports)==4 and transports[-1].waiting)
    g.hide_set(True)
    yield from wait_for(lambda:transports[-1].closed)
    check('hiding the pending camera stops its load',s.obj==h and s.target is None)
    yield from wait_for(lambda:ui.moves.get('previous')==key(3))
    g.hide_set(False)
    yield from wait_for(lambda:ui.moves.get('previous')==key(6))
    s.handle(InputEvent('DOWN_ARROW','PRESS',alt=True))
    yield from wait_for(lambda:transports[-1].waiting)
    transports[-1].release = True
    yield from wait_for(lambda:s.obj==g)
    check('downloaded ordinary view releases the old hide',scene.camera==g and not h.hide_get()
          and not s.immersive and not visibility._leases)
    missing = camera(9,-4,16,packed=False)
    layer.update()
    yield from wait_for(lambda:s.controls.moves.get('left')==key(9))
    s.controls.go('left')
    yield from wait_for(lambda:transports[-1].waiting)
    space.lock_camera = True
    yield from wait_for(lambda:s.target is None)
    check('external lock cancels pending navigation',s.obj==g and transports[-1].closed)
    space.lock_camera = False
    yield from wait_for(lambda:s.controls.enabled)
    s.controls.go('left')
    yield from wait_for(lambda:transports[-1].waiting and not transports[-1].closed)
    bpy.data.objects.remove(missing, do_unlink=True)
    yield from wait_for(lambda:s.target is None)
    check('deletion while loading keeps the displayed camera',s.obj==scene.camera==g and transports[-1].closed)
    s.controls.go('previous')
    yield from wait_for(lambda:s.obj==d)
    check('cached ordinary step after deletion',s.obj==d)
    s.move(key(0))
    sample_move(s,.35)
    check('undo begins with a live local projection',space.use_local_camera)
    proxy = space.camera.name
    space.lock_camera = True
    bpy.ops.ed.undo()
    check('undo restores the prior camera lock',not space.lock_camera)
    check('undo closes viewer and restores previous camera',viewport.current() is None
          and not visibility._leases and window.scene.camera.get('mapillary_image_id')==key(6))
    check('undo removes local projection and leaves no camera behind',
          not space.use_local_camera and not bpy.data.objects.get(proxy)
          and not bpy.data.cameras.get(proxy))
    yield from wait_for(lambda:space.show_region_toolbar)
    check('undo restores the initial viewport controls',view_controls(space)==original_controls)
    yield
    space.show_region_toolbar = space.overlay.show_text = False
    yield from wait_for(lambda:not space.show_region_toolbar)
    mixed = view_controls(space)
    yield
    # Open an already cached panorama through the original panel operator.
    current = bpy.data.objects['Test '+key(1)]
    window.view_layer.objects.active = current
    space.lock_camera = True
    bpy.ops.blosm.view_mapillary_panorama()
    s = viewport.current().surface
    yield from wait_for(lambda:s.cameras.index is not None)
    yield
    check('direct panorama hides controls',not any(view_controls(space)))
    check('direct panorama is active and hidden',
          window.view_layer.objects.active==current and current.hide_get() and not current.visible_get())
    check('prelocked panorama opens with controls locked',s.ready and s.locked and not s.controls.enabled)
    space.lock_camera = False
    s.handle(InputEvent('DOWN_ARROW','PRESS',alt=True))
    yield from wait_for(lambda:s.identity==key(0))
    check('direct panorama entry can step back into a native camera',
          s.obj==window.scene.camera and s.identity==key(0) and not current.hide_get())
    space.region_3d.view_perspective = 'PERSP'
    yield from wait_for(lambda:viewport.current() is None)
    check('leaving camera view ends ordinary browsing',not visibility._leases)
    check('exit restores a previously enabled lock',space.lock_camera)
    space.lock_camera = False
    yield
    yield from wait_for(lambda:not space.show_region_toolbar)
    check('previously hidden toolbar and text stay hidden',view_controls(space)==mixed)
    space.show_region_toolbar = True
    space.overlay.show_stats = False
    yield from wait_for(lambda:space.show_region_toolbar)
    prior = view_controls(space)
    s = open_flat(window.scene.camera)
    yield from wait_for(lambda:not space.show_region_toolbar and s.session.frame.available.x<1)
    click(s.controls.close)
    yield from wait_for(lambda:viewport.current() is None)
    yield from wait_for(lambda:space.show_region_toolbar)
    check('Exit viewer restores toolbar and preserves disabled statistics',view_controls(space)==prior)
    yield
    bpy.ops.screen.screenshot(filepath=str(folder/'after_exit.png'))
    s = open_flat(window.scene.camera)
    yield from wait_for(lambda:s.cameras.index is not None)
    s.move(key(1))
    sample_move(s,.45)
    # A shifted camera frame can only be kept in CAMERA mode. Esc releases
    # the projection and keeps its actual pose and angular FOV in PERSP.
    pose = space.region_3d.view_matrix.inverted()
    focal = space.region_3d.window_matrix[1][1]
    window.event_simulate(type='ESC',value='PRESS')
    window.event_simulate(type='ESC',value='RELEASE')
    yield from wait_for(lambda:viewport.current() is None)
    retained = space.region_3d.view_matrix.inverted()
    check('Escape keeps intermediate eye without committing target',
          (retained.translation-pose.translation).length<.001
          and abs(retained.to_quaternion().dot(pose.to_quaternion()))>.99999
          and abs(space.region_3d.window_matrix[1][1]-focal)<.001
          and space.region_3d.view_perspective=='PERSP' and not space.use_local_camera
          and not s.motion and not s.blend
          and window.scene.camera.get('mapillary_image_id')==key(0) and not current.hide_get())
    yield from wait_for(lambda:space.show_region_toolbar)
    check('Escape restores the same viewport controls',view_controls(space)==prior)
    if not args.count:
        s = open_flat(window.scene.camera)
        yield from wait_for(lambda:s.cameras.index is not None)
        s.move(key(3))
        sample_move(s,.3)
        proxy = space.camera.name
        window.scene['concurrent_edit'] = 1
        bpy.ops.ed.undo_push(message='Intervening edit while navigating')
        sample_move(s,1.1)
        check('handoff releases projection before undo',not bpy.data.objects.get(proxy))
        bpy.ops.ed.undo()
        check('undoing to a mid-move edit recovers only the temporary projection',
              window.scene.get('concurrent_edit')==1 and window.scene.camera.get('mapillary_image_id')==key(0)
              and not bpy.data.objects.get(proxy) and not bpy.data.cameras.get(proxy))
        bpy.ops.ed.redo()
        check('redo retains the final camera without a projection',
              window.scene.camera.get('mapillary_image_id')==key(3)
              and not bpy.data.objects.get(proxy) and not bpy.data.cameras.get(proxy))


steps = scenario()


def tick():
    try:
        if time.monotonic()-start>120:
            raise TimeoutError('Test exceeded two minutes')
        with bpy.context.temp_override(window=window,area=area,region=region):
            next(steps)
        return .06
    except StopIteration:
        report.update(status='passed')
    except Exception:
        report.update(status='failed',error=traceback.format_exc())
    report['elapsed'] = time.monotonic()-start
    (folder/'navigation.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print(json.dumps(report),flush=True)
    if viewport.current():
        viewport.current().close('USER')
    if runtime.active:
        runtime.active.close(silent=True)
    addon.unregister()
    bpy.ops.wm.quit_blender()


bpy.app.timers.register(tick,first_interval=.6)
