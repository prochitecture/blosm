"""Isolated UI test. All raster traffic is synthetic. Use --enable-event-simulate."""
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
import traceback
import struct
import zlib
import bpy
import gpu

root = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root.parent))
addon = importlib.import_module(root.name)
viewport = addon.viewport
api = addon.map_overlay
surface = importlib.import_module(root.name+'.map_overlay.surface')
from blosm.map_overlay.area import read
from blosm.map_overlay.runtime import target
from blosm.viewport.ui import InputEvent
from blosm.viewport_content import runtime as news
from blosm.viewport_content.model import parse
from blosm.map_overlay.sources import Standard
from blosm.downloads import Request
from blosm.downloads.transport import _live,reap

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts',type=Path,required=True)
parser.add_argument('--layouts',action='store_true')
parser.add_argument('--local',action='store_true')
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(parents=True,exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(folder)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
window = bpy.context.window
area = next(a for a in window.screen.areas if a.type=='VIEW_3D')
region = next(r for r in area.regions if r.type=='WINDOW')
report = dict(blender=bpy.app.version_string, backend=gpu.platform.backend_type_get(),
              renderer=gpu.platform.renderer_get(),checks=[])
start = time.monotonic()
server = None
ticks = []
phases = {}
original_tick = surface.Map.tick


def timed(self,budget):
    a = time.perf_counter()
    phase = ('handoff' if self.point and self.point.result is not None else
             'tile' if self.tiles.ready else 'network' if self.queue else 'local')
    result = original_tick(self,budget)
    ticks.append((time.perf_counter()-a)*1000)
    phases[phase] = max(phases.get(phase,0),ticks[-1])
    return result


surface.Map.tick = timed


def tile():
    def chunk(name, data):
        return struct.pack('>I',len(data))+name+data+struct.pack('>I',zlib.crc32(name+data)&0xffffffff)
    def color(x,y):
        if 160<x<206 and abs(y-78)<28:
            return (180,213,167)
        if abs(x-y-72)<8:
            return (168,206,227)
        if x%64<6 or y%64<5:
            return (255,252,238)
        return (231,228,219)
    data = b''.join(b'\0'+b''.join(bytes(color(x,y)) for x in range(256)) for y in range(256))
    return (b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',256,256,8,2,0,0,0))+
            chunk(b'IDAT',zlib.compress(data))+chunk(b'IEND',b''))


def setup_local():
    import subprocess
    import socket
    from blosm.downloads.transport import python_executable
    from blosm.viewport_content import feed
    from blosm.geocoding import Nominatim
    global server
    with socket.socket() as sock:
        sock.bind(('127.0.0.1',0))
        port = sock.getsockname()[1]
    directory = folder/'http'
    directory.mkdir(exist_ok=True)
    (directory/'tile.png').write_bytes(tile())
    (directory/'feed.json').write_bytes((root/'docs/map_overlay/feed.example.json').read_bytes())
    (directory/'search').write_bytes(b'[{"display_name":"Berlin","lat":"52.52","lon":"13.41"}]')
    server = subprocess.Popen([python_executable(),'-I','-B','-m','http.server',str(port),'--bind','127.0.0.1'],
                              cwd=directory,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    url = 'http://127.0.0.1:%s/'%port
    feed.URL = url+'feed.json'
    Standard.request = lambda self,*args:Request(url+'tile.png')
    Nominatim.request = lambda self,*args:Request(url+'search',retry=False)
    surface.storage = lambda:folder/'local'
    news.storage = surface.storage


def settle(s):
    for _ in range(120):
        yield
        m = s.surface
        assert not s.closed,(s.error,report)
        if m.tiles.failed and args.local:
            raise AssertionError(str(m.tiles.failed))
        if not m.queue and not m.tiles.ready and not m.preparing and (not args.local or m.tiles.textures):
            yield
            yield
            return
    raise AssertionError('Did not settle')


def screenshot(name):
    # Hidden Windows desktops can have a blank front buffer. Capture the
    # actual viewport immediately after the map's POST_PIXEL draw handler.
    import numpy as np
    captured = []
    def capture():
        if bpy.context.region != region or captured:
            return
        x,y,w,h = gpu.state.viewport_get()
        buffer = gpu.state.active_framebuffer_get().read_color(x,y,w,h,4,0,'FLOAT')
        captured.append((w,h,np.array(buffer,dtype=np.float32).reshape(-1)))
    handler = bpy.types.SpaceView3D.draw_handler_add(capture,(),'WINDOW','POST_PIXEL')
    try:
        area.tag_redraw()
        bpy.ops.wm.redraw_timer(type='DRAW_WIN_SWAP', iterations=1)
    finally:
        bpy.types.SpaceView3D.draw_handler_remove(handler,'WINDOW')
    w,h,pixels = captured[0]
    assert np.ptp(pixels[::4])>.1, 'Blank Blender viewport: '+name
    path = folder/(name+'.png')
    # POST_PIXEL has already encoded the viewport in display space.
    image = bpy.data.images.new('Map test capture',w,h)
    try:
        image.pixels.foreach_set(pixels)
        image.file_format = 'PNG'
        image.filepath_raw = str(path)
        image.save()
    finally:
        bpy.data.images.remove(image)


def layouts():
    before = state()
    initial_images = set(bpy.data.images.keys())
    initial_objects = set(bpy.data.objects.keys())
    data = news.current()
    if args.local:
        s = api.open_area(bpy.context)
        first = time.perf_counter()
        yield from settle(s)
        report['initial_seconds'] = time.perf_counter()-first
        check('fresh feed stays compact until click or reopen',data.feed and not s.surface.news.visible)
        m = s.surface
        m.search.input.set('Berlin')
        m.search.submit()
        yield from settle(s)
        check('local geocoder',len(m.search.rows)==1)
        m.search.pick(0)
        check('selection only centers',m.draft.bounds==read(window.scene.blosm))
        report['initial_requests'] = m.queue.submissions
        s.request_close()
    else:
        data.feed = parse((root/'docs/map_overlay/feed.example.json').read_bytes())
    s = api.open_area(bpy.context)
    m = s.surface
    report['layouts'] = []
    for name,scale in (('wide',.75),('tall',.9),('compact',1.1),('hidpi',1.45)):
        bpy.context.preferences.view.ui_scale = scale
        s.invalidate()
        for _ in range(5):
            yield
        yield from settle(s)
        panel = m.news
        report['layouts'].append((name,panel.style,s.frame.scale,s.frame.available.width,s.frame.available.height))
        bar = m.footer
        check('measurements outside canvas '+name,bar and not bar.details.overlaps(m.view.rect))
        d = bar.details
        original = m.draft.bounds,m.view.center,m.view.zoom
        dispatch(s,'WHEELDOWNMOUSE','PRESS',d.x+10,d.y+10)
        dispatch(s,'LEFTMOUSE','PRESS',d.x+10,d.y+10)
        dispatch(s,'MOUSEMOVE','NOTHING',d.x+80,d.y+90)
        dispatch(s,'LEFTMOUSE','RELEASE',d.x+80,d.y+90)
        check('footer ignores gestures '+name,original==(m.draft.bounds,m.view.center,m.view.zoom))
        screenshot(name)
        r = m.view.rect
        dispatch(s,'LEFTMOUSE','PRESS',r.x+42,r.y+95)
        dispatch(s,'MOUSEMOVE','NOTHING',r.x+305,d.y+5)
        check('stable while dragging '+name,m.footer==bar and m.draft.bounds!=original[0]
              and m.draft.geometry(m.view)[0].y>=r.y+4.99)
        if name=='wide':
            s.invalidate()
            yield
            screenshot('drag')
        m.escape()
        s.invalidate()
        check('cancel restores draft '+name,m.draft.bounds==original[0])
        if panel.visible:
            check('visible art '+name,any(panel.images.values()))
            r = panel.rect
            old = m.view.zoom
            dispatch(s,'WHEELDOWNMOUSE','PRESS',r.x+28,r.y+28)
            check('scroll stays in news',m.view.zoom==old)
    check('layouts',len(set(row[1] for row in report['layouts']))==3)
    panel.toggle()
    yield
    check('temporary list',panel.popup and not panel.rect.overlaps(m.footer.bar))
    links = []
    original = panel.activate
    panel.activate = links.append
    if not any(a[0]=='link' for _,a in panel.actions):
        check('offscreen links have no targets',panel.maximum>0)
        panel.scroll(175)
    for action_rect,action in panel.actions:
        if action[0]=='link':
            cx,cy = action_rect.x+6,action_rect.y+6
            dispatch(s,'LEFTMOUSE','PRESS',cx,cy)
            dispatch(s,'MOUSEMOVE','NOTHING',cx+20,cy)
            dispatch(s,'LEFTMOUSE','RELEASE',cx,cy)
            check('drag cannot activate a link',not links)
            dispatch(s,'LEFTMOUSE','PRESS',cx,cy)
            dispatch(s,'LEFTMOUSE','RELEASE',cx,cy)
            check('one deliberate link click',links==[action])
            break
    panel.activate = original
    panel.toggle()
    check('link reached by scrolling',links)
    inputs = []
    sent = m.queue.submissions
    for i in range(30):
        then = time.perf_counter()
        m.zoom(1 if i%2 else -1)
        inputs.append((time.perf_counter()-then)*1000)
    yield from settle(s)
    report.update(wheel_max_ms=max(inputs),wheel_count=len(inputs))
    check('no intermediate requests',m.queue.submissions==sent)
    m.fit_draft()
    yield from settle(s)
    check('fit clears controls after resize',all(m.view.rect.contains(x,y)
          and not any(w.contains(x,y) for w in m.root.leaves())
          for x,y in m.draft.geometry(m.view)[1].values()))
    screenshot('fit')
    bpy.ops.wm.save_as_mainfile(filepath=str(folder/'open.blend'),copy=True)
    check('unchanged scene after save',state()==before)
    report.update(submissions=m.queue.submissions,peak=m.queue.peak,tiles=len(m.tiles.textures))
    # Leave the old area override before opening a file. Loading invalidates
    # the whole screen. Quit only after Blender has a new window context.
    yield 'reopen'
    bpy.ops.wm.open_mainfile(filepath=str(folder/'open.blend'))
    check('load tears down map',s.closed and not viewport.current() and not _live and not reap())
    report.update(original_images=sorted(initial_images),saved_images=list(bpy.data.images.keys()))
    check('no transient IDs saved',set(bpy.data.images.keys())<=initial_images
          and set(bpy.data.objects.keys())==initial_objects)


def check(label, condition):
    assert condition,label
    report['checks'].append(label)


def state():
    c = bpy.context
    return (c.scene.camera.name if c.scene.camera else None,tuple(c.scene.cursor.location),
            tuple(sorted(o.name for o in c.selected_objects)),c.view_layer.active_layer_collection.name,
            c.scene.get('lat'),c.scene.get('lon'),len(bpy.data.images), len(bpy.data.objects))


def dispatch(session, key, value, x, y):
    return session.surface.handle(InputEvent(key,value,x,y))


def click(session, b):
    r,s = b.rect,session.frame.scale
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='LEFTMOUSE',value=value,
            x=region.x+round(s*(r.x+r.width/2)),y=region.y+round(s*(r.y+r.height/2)))


def scenario():
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='ESC',value=value)
    yield
    if args.layouts:
        yield from layouts()
        return
    settings = window.scene.blosm
    before = state()
    for kind in ('osm','overlay','3d-tiles','terrain','mapillary'):
        settings.dataType = kind
        check('extent available '+kind, target(settings))
        ss = api.open_area(bpy.context)
        ss.request_close()
    settings.dataType = 'osm'
    settings.osmSource = 'file'
    settings.coordinatesAsFilter = False
    check('file without filter',target(settings) is None)
    settings.coordinatesAsFilter = True
    b = read(settings)
    settings.minLon = b.east+1
    s = api.open_area(bpy.context)
    check('invalid draft',not s.surface.apply.enabled and s.surface.view.zoom==2)
    s.request_close()
    check('preserved original invalid bounds',settings.minLon>b.east)
    settings.minLon = b.west
    s = api.open_area(bpy.context)
    settings.minLat += .0001
    s.surface.commit()
    check('manual edit wins',not s.closed and settings.minLat!=b.south)
    s.request_close()
    settings.minLat = b.south
    bpy.ops.ed.undo_push(message='Original bounds')
    check('sidebar operator',bpy.ops.blosm.select_extent()=={'FINISHED'})
    s = viewport.current()
    m = s.surface
    for _ in range(5):
        yield
    check('live map',not s.closed and not s.error)
    m.search.input.set('48.86, 2.35')
    m.search.submit()
    check('local latitude, longitude',m.view.zoom==15 and m.draft.bounds==b and not m.queue)
    m.fit_draft()
    area.spaces.active.show_region_ui = True
    for _ in range(4):
        yield
    check('sidebar remains available',s is viewport.current())
    area.spaces.active.show_region_ui = False
    for _ in range(4):
        yield
    r = m.view.rect
    x,y = r.x+r.width*.5,r.y+r.height*.5
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'MOUSEMOVE','NOTHING',x+32,y+30)
    dispatch(s,'LEFTMOUSE','RELEASE',x+32,y+30)
    check('moved private selection',m.draft.bounds!=b and read(settings)==b)
    bpy.ops.screen.screenshot(filepath=str(folder/'area.png'))
    click(s,m.apply)
    yield
    yield
    check('applied bounds',s.closed and read(settings)!=b)
    check('scene unaffected',state()==before)
    bpy.ops.ed.undo()
    yield
    check('one undo restores four fields',read(window.scene.blosm)==b)
    calls = []

    def receive(context, point):
        calls.append((viewport.current(),point))
        api.open_area(context)

    s = api.open_point(bpy.context,receive)
    m = s.surface
    check('point mode controls',m.draft is None and not m.apply.visible)
    r = m.view.rect
    x,y = r.x+r.width*.5,r.y+r.height*.5
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'LEFTMOUSE','RELEASE',x+27,y+30)
    yield
    check('point drag pans',s is viewport.current() and not calls)
    expected = m.view.point(x,y)
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'LEFTMOUSE','RELEASE',x,y)
    for _ in range(4):
        yield
    check('one close-before-open handoff',s.closed and calls==[(None,expected)] and viewport.current())
    check('unchanged bounds',read(window.scene.blosm)==b)
    s = api.open_area(bpy.context)
    window.scene = bpy.data.scenes.new('Other')
    for _ in range(4):
        yield
    check('owner switch',s.closed)


steps = scenario()
def tick():
    try:
        assert time.monotonic()-start<130
        with bpy.context.temp_override(window=window,area=area,region=region):
            action = next(steps)
        if action=='reopen':
            next(steps)
        return .18
    except StopIteration:
        report['status']='passed'
    except Exception:
        report.update(status='failed',error=traceback.format_exc())
    if server:
        server.terminate()
        server.wait(timeout=5)
    if ticks:
        report.update(ticks=len(ticks),max_ms=max(ticks),p95_ms=sorted(ticks)[int(.95*len(ticks))],phases=phases)
    if sys.platform=='win32':
        import ctypes
        counters = (ctypes.c_size_t*10)()
        if ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(-1),
                ctypes.byref(counters),ctypes.sizeof(counters)):
            report.update(peak_working_set_mib=round(counters[1]/1048576,1))
    (folder/'map.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report),flush=True)
    bpy.app.timers.register(shutdown,first_interval=.4)


def shutdown():
    addon.unregister()
    bpy.ops.wm.quit_blender()


if args.local:
    setup_local()
else:
    assert not bpy.app.online_access
addon.register()
bpy.app.timers.register(tick,first_interval=.6)
