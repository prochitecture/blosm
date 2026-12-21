"""Isolated UI exercise for imagery providers. Never uses a network or existing preferences."""
import argparse
import io
import json
import math
from pathlib import Path
import struct
import sys
import time
import traceback
from unittest.mock import patch
from urllib.error import HTTPError
import zlib

import bpy
import gpu
import addon_utils
from mathutils import Vector
from bpy_extras.view3d_utils import location_3d_to_region_2d

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
parser.add_argument('--extension', type=Path)
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(parents=True, exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
blosm = addon_utils.enable('blosm', default_set=True)
assert blosm
from blosm import imagery, viewport
from blosm.imagery import tiled
from blosm.viewport.ui import InputEvent
from blosm.util.transverse_mercator import TransverseMercator

window = bpy.context.window_manager.windows[0]
area = next(a for a in window.screen.areas if a.type == 'VIEW_3D')
region = next(r for r in area.regions if r.type == 'WINDOW')
space = area.spaces.active
scene = window.scene
settings = scene.blosm
report = dict(version=bpy.app.version_string, backend=gpu.platform.backend_type_get(), checks=[])
transports = []


def check(label, condition):
    if not condition:
        raise AssertionError(label)
    report['checks'].append(label)


def jpeg(w):
    """Use Blender's own encoder to test in-memory JPEG preview decoding."""
    fmt = scene.render.image_settings
    before = fmt.file_format, fmt.color_mode
    image = bpy.data.images.new('Fixture',width=w,height=w)
    path = folder/'preview.jpg'
    try:
        fmt.file_format, fmt.color_mode = 'JPEG','RGB'
        image.save_render(str(path),scene=scene)
        return path.read_bytes()
    finally:
        fmt.file_format, fmt.color_mode = before
        bpy.data.images.remove(image)


def png(x, y, z):
    def chunk(name, data):
        return struct.pack('>I',len(data))+name+data+struct.pack('>I',zlib.crc32(name+data)&0xffffffff)
    w = 512 if args.extension else 128
    color = (60+x*33%180, 90+y*48%155, 80+z*28)
    rows = (b'\0'+bytes(color)*w)*w
    return (b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB', w,w,8,2,0,0,0)) +
            chunk(b'IDAT',zlib.compress(rows))+chunk(b'IEND',b''))


class Fixture:
    id, name = 'fixture', 'Test panoramas'

    def describe(self, target):
        yield imagery.request('https://fixture/metadata')
        return imagery.Panorama(target or 'first', tuple((104<<z,52<<z) for z in range(6)),
            128, 128, links=(('second',0.),), copyright='Synthetic tiles')

    def tile(self, spec, z, x, y):
        return imagery.request(f'https://fixture/tiles/{z}/{x}/{y}')


class Local(imagery.CameraProvider):
    """Entirely independent camera provider using local Blender images."""
    id = 'local_test'
    name = credit = 'Local'

    def key(self, obj):
        return obj['local_id']

    def image_key(self, image):
        return image.get('local_id')

    def matches(self, obj, filters):
        return obj.type == 'CAMERA' and 'local_id' in obj

    def is_panorama(self, obj):
        return obj.data.type == 'PANO'

    def cached_image(self, key):
        return bpy.data.images.get(key)

    def capture(self, obj):
        return imagery.Capture(self.key(obj), obj.location.x, obj.location.y, 0.,
                               self.is_panorama(obj), '', None)


class MemoryTransport:
    def __init__(self, max_requests, **kwargs):
        self.max_requests = max_requests
        self.jobs, self.requests = {}, []
        self.closed = self.hold = self.fail = False
        transports.append(self)

    def submit(self, request):
        assert len(self.jobs) < self.max_requests
        self.requests.append(request)
        self.jobs[len(self.requests)] = request
        return len(self.requests)

    def poll(self):
        if self.hold or not self.jobs:
            return
        i, req = self.jobs.popitem()
        if self.fail == 'invalid-key':
            body = b'{"error":{"details":[{"reason":"API_KEY_INVALID"}],"message":"private-test-key"}}'
            return i, None, HTTPError('', 400, 'private-test-key', {}, io.BytesIO(body))
        if self.fail:
            return i, None, RuntimeError('private-test-key')
        path = req.url.split('?')[0]
        if path.endswith('createSession'):
            assert json.loads(req.body)['mapType'] == 'streetview' and req.method == 'POST'
            body = json.dumps(dict(session='temporary', expiry=4000000000)).encode()
        elif path.endswith('metadata'):
            key = 'second' if 'panoId=second' in req.url else 'first'
            body = json.dumps(dict(panoId=key, imageWidth=13312, imageHeight=6656,
                lat=52.51844 if key == 'first' else 52.51854, lng=13.42981,
                tileWidth=512, tileHeight=512, heading=0, tilt=90, roll=0,
                date='2024-06', copyright='Synthetic tiles', reportProblemLink='https://maps.google.com/report',
                links=[dict(panoId='second', heading=0)])).encode()
        else:
            z, x, y = map(int, path.split('/')[-3:])
            body = self.preview if z == 0 else png(x,y,z)
        return i,body,None

    def close(self):
        self.jobs.clear()
        self.closed = True


def wait(predicate, seconds=15):
    until = time.monotonic()+seconds
    while not predicate():
        if time.monotonic() > until:
            raise TimeoutError('Timed out waiting for viewer')
        yield


def screenshot(name):
    for _ in range(4):
        area.tag_redraw()
        yield
    bpy.ops.screen.screenshot(filepath=str(folder/(name+'.png')))


def verify_projection(session, lat, lng, z):
    a, r = session.frame.available, session.frame.region
    nav = session.surface.navigation
    rv = space.region_3d
    rv.update()
    view = rv.view_matrix.inverted()
    projection = TransverseMercator(lat=scene['lat'], lon=scene['lon'])
    x, y, _ = projection.fromGeographic(lat, lng)
    m = rv.window_matrix
    cx, cy = (1-m[0][2])*r.width/2, (1-m[1][2])*r.height/2
    check('eye at projected metadata location and ground height',
          (view.translation-Vector((x,y,z))).length < .002)
    check('optical center and field of view match usable viewport',
          abs(cx-a.x-a.width/2) < .1 and abs(cy-a.y-a.height/2) < .1 and
          abs(m[1][1]*r.height*math.tan(nav.fov/2)-a.height) < .1)
    check('upright look follows navigation',
          (view.to_3x3().col[2]-Vector(tuple(row[2] for row in nav.matrix()))).length < .0001)


def slide(surface, value):
    slider = surface.controls.slider
    x = slider.rect.x + slider.rect.width*value
    y = slider.rect.y + slider.rect.height/2
    surface.handle(InputEvent('LEFTMOUSE','PRESS',slider.rect.x+slider.rect.width/2,y))
    surface.handle(InputEvent('MOUSEMOVE','NOTHING',x,y))
    surface.handle(InputEvent('LEFTMOUSE','RELEASE',x,y))
    check('shared opacity slider at %s' % value,
          abs(settings.mapillaryPhotoOpacity-value*100) < .001 and not surface.capturing)


def selection_checks(session):
    """Send actual Blender events through the off-axis tiled camera view."""
    surface = session.surface
    page = surface.stream.current
    nav = surface.navigation
    layer = bpy.context.view_layer
    cube, camera = scene.objects['Cube'], scene.camera
    original = cube.matrix_world.copy(), camera.matrix_world.copy()
    cube.location = page.position + Vector((-2, 10, 1))
    camera.location = page.position + Vector((2, 10, 1))
    camera.rotation_euler = (math.pi/2, 0, 0)
    cube.select_set(False)
    layer.objects.active = None
    layer.update()
    yield from screenshot('picking')

    def event(kind, value, point, shift=False):
        x, y = point
        window.event_simulate(type=kind, value=value, x=round(region.x+x),
                              y=round(region.y+y), shift=shift)

    def click(point, *, shift=False, dx=0):
        end = point + Vector((dx, 0))
        if shift:
            event('LEFT_SHIFT','PRESS',point)
        event('MOUSEMOVE','NOTHING',point,shift)
        event('LEFTMOUSE','PRESS',point,shift)
        if dx:
            event('MOUSEMOVE','NOTHING',end,shift)
        event('LEFTMOUSE','RELEASE',end,shift)
        if shift:
            event('LEFT_SHIFT','RELEASE',end)
        for _ in range(4):
            yield
        check('selection keeps the same projection', viewport.current() is session
              and surface.stream.current is page and session.projection.owns_view()
              and scene.camera == camera)

    def point(obj):
        return location_3d_to_region_2d(region, space.region_3d, obj.matrix_world.translation)

    left, right = point(cube), point(camera)
    empty = (left+right)/2
    yield from click(left, dx=1)
    check('click with small jitter picks a mesh', bpy.context.object == cube and cube.select_get())
    yield from click(right, shift=True)
    check('Shift-click adds a camera', set(bpy.context.selected_objects) == {cube,camera}
          and bpy.context.object == camera)
    yield from click(right, shift=True)
    check('Shift-click toggles the camera off', set(bpy.context.selected_objects) == {cube})
    box = surface.controls.credit_box
    yield from click(Vector((box.x+10,box.y+10))*session.frame.scale)
    check('attribution blocks picking', cube.select_get())
    yield from click(empty)
    check('clicking empty space clears selection', not bpy.context.selected_objects)
    camera.hide_select = True
    yield from click(right)
    check('native selection restrictions apply', not bpy.context.selected_objects)
    camera.hide_select = False
    yaw = nav.yaw
    yield from click(left, dx=48)
    check('drag rotates without selecting', not bpy.context.selected_objects and nav.yaw != yaw)
    nav.yaw = yaw
    surface.refresh()
    space.lock_camera = True
    yield from wait(lambda: surface.locked and not surface.controls.moves)
    yield from click(left)
    check('locked camera still permits native selection', bpy.context.object == cube and cube.select_get())
    for mode in ('EDIT_MESH','OBJECT'):
        event('TAB','PRESS',left)
        event('TAB','RELEASE',left)
        yield from wait(lambda: session.closed or bpy.context.mode == mode)
        check('keeps panorama in ' + mode, not session.closed and bpy.context.mode == mode)
    surface.set_locked(False)
    cube.matrix_world, camera.matrix_world = original
    layer.update()


def scenario():
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='ESC', value=value)
    yield
    yield
    settings.dataType = 'mapillary'
    check('saved data type and new label', settings.bl_rna.properties['dataType'].enum_items['mapillary'].name
          == 'panoramas and photos')
    check('single built-in provider', settings.imageryProvider == 'mapillary' and len(imagery.providers()) == 1)
    space.show_region_ui = True
    sidebar = next(r for r in area.regions if r.type == 'UI')
    yield from wait(lambda: sidebar.width > 100 and sidebar.active_panel_category)
    for _ in range(5):
        yield
    sidebar.active_panel_category = 'Blosm'
    yield from screenshot('one')
    MemoryTransport.preview = jpeg(512 if args.extension else 128)
    before = len(bpy.data.images), len(scene.objects), scene.camera, bpy.context.view_layer.objects.active
    ids_before = len(bpy.data.objects), len(bpy.data.cameras)
    if args.extension:
        sys.path.insert(0,str(args.extension.parent))
        ext = addon_utils.enable(args.extension.name, default_set=True)
        assert ext
        provider = ext._provider
        host = bpy.context.preferences.addons['blosm'].preferences
        own = bpy.context.preferences.addons[args.extension.name].preferences
        # A factory profile is mandatory. Never read or overwrite live credentials.
        host.googleMapsApiKey, host.cesiumIonAccessToken = '', 'ion-fixture'
        own.api_key = ''
        check('ion token is never a fallback', not provider.key(bpy.context)[0])
        host.googleMapsApiKey = 'google-fixture'
        own.api_key = '  '
        check('empty extension preference tries direct key', provider.key(bpy.context)[0] == 'google-fixture')
        own.api_key = 'dedicated-fixture'
        check('dedicated setting wins',provider.key(bpy.context)[0]=='dedicated-fixture')
    else:
        provider = Fixture()
        imagery.register_provider(provider)
    check('second provider registered', len(imagery.providers()) == 2 and settings.imageryProvider == 'mapillary')
    yield from screenshot('two')
    settings.imageryProvider = provider.id
    check('provider selection hides Mapillary tools', imagery.active_provider(settings) is provider and
          not any(p.poll(bpy.context) for p in (bpy.types.BLOSM_PT_MapillaryViewer,
                  bpy.types.BLOSM_PT_MapillaryFilters, bpy.types.BLOSM_PT_Visibility)))
    yield from screenshot('provider')
    if args.extension:
        assert bpy.ops.google_street_view.open() == {'FINISHED'}
    else:
        imagery.open_tiled(bpy.context, provider, provider)
    session = viewport.current()
    surface = session.surface
    for key in ('N', 'LEFT_SHIFT', 'LEFT_CTRL', 'TAB'):
        check(key+' preserves the loading viewer',
              surface.handle(InputEvent(key,'PRESS')) == 'PASS_THROUGH' and not session.closed)
    fail = surface.fail
    def record(exc):
        report['last_error'] = traceback.format_exc()
        fail(exc)
    surface.fail = record
    transport = transports[-1]
    if args.extension:
        transport.fail = 'invalid-key'
        yield from wait(lambda: surface.failed)
        check('session error is specific and safe before location lookup',
              surface.status == 'Session – Invalid API key (HTTP 400)' and
              len(transport.requests) == 1 and surface.controls.retry.visible)
        check('failed request leaves origin unset', 'lat' not in scene and 'lon' not in scene)
        check('modifier keys leave retry available',
              surface.handle(InputEvent('LEFT_SHIFT','PRESS')) == 'PASS_THROUGH' and not session.closed)
        yield from screenshot('session_error')
        report.pop('last_error', None)
        transport.fail = False
        surface.retry_load()
    yield from wait(lambda: surface.failed or session.closed or (surface.stream.current and
                    len(surface.stream.current.textures)>1 and not surface.preparing))
    assert not session.closed and not surface.failed, (session.error, surface.status)
    stream = surface.stream
    check('only visible tiles after fallback', 1 < len(stream.current.textures) < 26*13)
    check('preview and detail levels both resident', (0,0,0) in stream.current.textures
          and max(stream.current.textures)[0]>0 and not stream.current.failed)
    check('no linked camera, image or selection changes', before == (len(bpy.data.images),len(scene.objects),
          scene.camera,bpy.context.view_layer.objects.active))
    check('arrow uses provider link',surface.controls.moves['forward']=='second')
    yield from screenshot('panorama')
    check('panorama and credits fit the viewport',surface.can_draw)
    report['initial_tiles'] = len(stream.current.textures)
    check('GPU projection succeeded', not session.error and not session.closed)
    if args.extension:
        controls = surface.controls
        check('capture month reaches the shared attribution UI', controls.caption == '2024-06')
        link = controls.credit
        check('compact report link shares one row with the capture date',
              link.as_link and link.visible and controls.source_box.height == 24
              and not controls.caption_rect.overlaps(link.rect))
        with patch.object(link, 'action') as report_click:
            for value in ('PRESS', 'RELEASE'):
                surface.handle(InputEvent('LEFTMOUSE', value, link.rect.x+8, link.rect.y+12))
            check('report link consumes the click exactly once', report_click.call_count == 1
                  and not surface.capturing)
        location = bpy.context.window_manager.street_view_location
        check('initial user coordinates anchor new scene',
              (scene['lat'],scene['lon']) == (location.latitude,location.longitude))
        verify_projection(session,52.51844,13.42981,2.)
        check('slider and attribution do not overlap',
              controls.slider.visible and controls.slider.get_value() == .3
              and not controls.toolbar.overlaps(controls.source_box)
              and not surface.controls.credit_box.overlaps(controls.toolbar)
              and not surface.controls.credit_box.overlaps(controls.source_box))
        check('detail coverage masks the preview', stream.current.mask is not None)
        for value in (0., .5, 1.):
            slide(surface, value)
            yield from screenshot('alpha%d' % (value*100))
        slide(surface, .4)
        space.lock_camera = True
        yield from wait(lambda: surface.locked and not surface.controls.moves)
        check('locked view hides arrows but retains opacity', not controls.moves and controls.slider.visible)
        surface.set_locked(False)
        yield from selection_checks(session)
    else:
        with patch.object(session, 'select_object') as pick:
            for value in ('PRESS', 'RELEASE'):
                surface.handle(InputEvent('LEFTMOUSE', value, 250, 250))
            check('standalone click cannot pick through the image', not pick.called)
        check('standalone provider stays opaque', not surface.controls.slider.visible and not session.projection)
    old = set(stream.current.textures)
    surface.navigation.yaw = 2.98
    surface.navigation.pitch = 1.4
    surface.refresh()
    yield from wait(lambda: set(stream.current.textures)==set(stream.current.rects))
    check('pole and seam update coverage', old!=set(stream.current.textures))
    yield from screenshot('pole')
    if args.extension:
        verify_projection(session,52.51844,13.42981,2.)
    surface.navigation.yaw = surface.navigation.pitch = 0.
    surface.refresh()
    for _ in range(9):
        surface.handle(InputEvent('WHEELUPMOUSE','PRESS',250,250))
    yield from wait(lambda: not surface.animating)
    check('zoom settles', surface.navigation.fov < 1.047)
    if args.extension:
        yield from wait(lambda: max(stream.current.textures)[0]>max(old)[0])
        check('zoom requests a higher resolution', max(stream.current.textures)[0]>max(old)[0])
    # Toggle through Blender's keymap. Setting show_region_ui directly bypasses
    # the modal viewer's event routing, which used to close the panorama on N.
    nav = surface.navigation
    original_width = nav.width
    page = stream.current
    pose = nav.yaw, nav.pitch, nav.fov
    for visible in (False, True):
        x, y = region.x + region.width//4, region.y + region.height//2
        window.event_simulate(type='MOUSEMOVE', value='NOTHING', x=x, y=y)
        for value in ('PRESS', 'RELEASE'):
            window.event_simulate(type='N', value=value, x=x, y=y)
        yield from wait(lambda: session.closed or (space.show_region_ui == visible and
                        (nav.width == original_width if visible else nav.width > original_width+40)))
        action = 'opening' if visible else 'closing'
        check(action + ' sidebar with N keeps the same panorama',
              viewport.current() is session and not session.closed and not transport.closed
              and stream.current is page and surface.can_draw)
        check(action + ' sidebar preserves view and fits available space',
              pose == (nav.yaw, nav.pitch, nav.fov) and nav.width == session.frame.available.width)
        yield from screenshot('sidebar_open' if visible else 'sidebar_closed')
        if args.extension:
            verify_projection(session,52.51844,13.42981,2.)
    transport.fail = True
    surface.move('second')
    yield from wait(lambda:surface.failed)
    check('failed move retains source and redacts errors', stream.current.spec.key == 'first'
          and 'private-test-key' not in surface.status and surface.controls.retry.visible)
    report.pop('last_error', None)
    transport.fail = False
    surface.retry_load()
    yield from wait(lambda:surface.motion is not None)
    check('fading arrows are inert', not surface.controls.navigation.visible)
    yield from wait(lambda:stream.current.spec.key == 'second')
    check('destination controls restored', surface.controls.navigation.visible
          and surface.controls.navigation_alpha == 1.)
    check('animated handoff retains heading', abs(surface.navigation.yaw)<.001)
    if args.extension:
        verify_projection(session,52.51854,13.42981,2.)
        check('opacity follows link', abs(surface.controls.slider.get_value()-.4) < .001)
    transport.hold = True
    surface.move('first')
    yield
    surface.cancel_load()
    transport.hold = False
    yield from wait(lambda: not surface.preparing)
    check('cancel ignores late responses',stream.current.spec.key=='second')
    if args.extension:
        check('session uses extension key', 'key=dedicated-fixture' in transport.requests[0].url)
        from blosm.viewport import session as sessions
        sessions._before_save()
        check('save suspends temporary camera', ids_before == (len(bpy.data.objects),len(bpy.data.cameras)))
        sessions._after_save()
        verify_projection(session,52.51854,13.42981,2.)
        session.close('USER')
        check('exit keeps perspective without temporary IDs', space.region_3d.view_perspective=='PERSP'
              and ids_before == (len(bpy.data.objects),len(bpy.data.cameras)))
        # A second launch must honor an existing origin and a hidden terrain.
        scene['lat'],scene['lon'] = 52.51844,13.42981
        cube = scene.objects['Cube']
        settings.terrainObject = cube.name
        cube.hide_viewport = True
        yield
        assert bpy.ops.google_street_view.open() == {'FINISHED'}
        session = viewport.current()
        surface = session.surface
        transport = transports[-1]
        yield from wait(lambda: surface.failed or session.closed or surface.stream.current)
        check('existing origin preserved with hidden terrain', not session.closed and not surface.failed
              and (scene['lat'],scene['lon']) == (52.51844,13.42981))
        verify_projection(session,52.51844,13.42981,3.)
        cube.hide_viewport = False
        settings.terrainObject = ''
        host.googleMapsApiKey = host.cesiumIonAccessToken = own.api_key = ''
        addon_utils.disable(args.extension.name, default_set=True)
    else:
        imagery.unregister_provider(provider.id)
    check('unregister releases session and transport',session.closed and transport.closed and not viewport.current())
    check('temporary camera IDs removed on unload',ids_before==(len(bpy.data.objects),len(bpy.data.cameras)))
    check('removed selection falls back to Mapillary',settings.imageryProvider=='mapillary' and
          bpy.types.BLOSM_PT_MapillaryViewer.poll(bpy.context))
    check('viewer leaves scene unchanged',before==(len(bpy.data.images),len(scene.objects),
          scene.camera,bpy.context.view_layer.objects.active))
    local = Local()
    imagery.register_provider(local)
    settings.imageryProvider = local.id
    pair = []
    for kind, y in (('PERSP', 0), ('PANO', 8)):
        camera = imagery.create_camera('Local '+kind, (0,y,2), ((1,0,0),(0,0,-1),(0,1,0)),
                                       camera_type=kind)
        key = 'local-'+kind
        image = bpy.data.images.new(key, width=256, height=128)
        camera['local_id'] = image['local_id'] = key
        scene.collection.objects.link(camera)
        pair.append(camera)
    bpy.context.view_layer.update()
    session = imagery.open_camera(bpy.context, local, pair[0])
    viewer = session.surface
    yield from wait(lambda: viewer.ready and viewer.controls.moves)
    check('local provider opens a native background', scene.camera==pair[0] and
          not viewer.immersive and not viewer.controls.slider.visible)
    viewer.move('local-PANO')
    yield from wait(lambda: viewer.immersive and viewer.ready)
    check('local provider navigates to a panorama', viewer.obj==pair[1] and pair[1].hide_get())
    settings.imageryProvider = 'mapillary'
    check('provider switch closes camera and restores visibility',session.closed and not pair[1].hide_get())
    imagery.unregister_provider(local.id)


steps = scenario()
mock = patch.object(tiled, 'DownloadTransport', MemoryTransport)
mock.start()
start = time.monotonic()


def tick():
    try:
        if time.monotonic() - start > 70:
            raise TimeoutError('Scenario timeout')
        with bpy.context.temp_override(window=window, area=area, region=region):
            next(steps)
        return .06
    except StopIteration:
        report.update(status='passed')
    except Exception:
        report.update(status='failed', error=traceback.format_exc())
    mock.stop()
    (folder/'imagery.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print(report,flush=True)
    if viewport.current():
        viewport.current().close('USER')
    bpy.ops.wm.quit_blender()


bpy.app.timers.register(tick,first_interval=.6)
