"""Isolated UI test. All raster traffic is synthetic. Use --enable-event-simulate."""
import argparse
from types import SimpleNamespace
from unittest.mock import patch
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
from blosm.map_overlay.area import read, write
from blosm.map_overlay.runtime import target
from blosm.map_overlay import runtime
from blosm.viewport.ui import InputEvent
from blosm.viewport_content import runtime as news
from blosm.viewport_content.model import CHANNELS,parse
from blosm.map_overlay.sources import Standard
from blosm.downloads import Request
from blosm.downloads.transport import _live,reap

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts',type=Path,required=True)
parser.add_argument('--layouts',action='store_true')
parser.add_argument('--local',action='store_true')
parser.add_argument('--coverage',action='store_true')
parser.add_argument('--latency',action='store_true')
parser.add_argument('--choice',choices=('save','restore'))
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
if (args.latency or args.choice or args.coverage) and not args.local:
    parser.error('--latency, --coverage and --choice require --local')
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


def png(width,height,rows):
    def chunk(name, data):
        return struct.pack('>I',len(data))+name+data+struct.pack('>I',zlib.crc32(name+data)&0xffffffff)
    data = b''.join(b'\0'+row for row in rows)
    return (b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',width,height,8,2,0,0,0))+
            chunk(b'IDAT',zlib.compress(data))+chunk(b'IEND',b''))


def tile():
    def color(x,y):
        if 94<x<115 and 135<y<150:
            return (8,64,128)
        if 160<x<206 and abs(y-78)<28:
            return (180,213,167)
        if abs(x-y-72)<8:
            return (168,206,227)
        if x%64<6 or y%64<5:
            return (255,252,238)
        return (231,228,219)
    return png(256,256,(b''.join(bytes(color(x,y)) for x in range(256)) for y in range(256)))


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
    (directory/'session').write_text(json.dumps(dict(session='local-session',expiry=int(time.time())+600,
                                                     tileWidth=256,tileHeight=256)))
    (directory/'viewport').write_text(json.dumps(dict(copyright='Map data ©2026 Test provider')))
    (directory/'satellite').write_text(json.dumps(dict(copyright='',maxZoomRects=[
        dict(maxZoom=22,west=-180,east=180,south=-90,north=90)])))
    (directory/'feed.json').write_bytes((root/'docs/map_overlay/feed.example.json').read_bytes())
    (directory/'search').write_bytes(b'[{"display_name":"Berlin","lat":"52.52","lon":"13.41"}]')
    server = subprocess.Popen([python_executable(),'-I','-B','-m','http.server',str(port),'--bind','127.0.0.1'],
                              cwd=directory,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    url = 'http://127.0.0.1:%s/'%port
    feed.URL = url+'feed.json'
    Standard.request = lambda self,*args:Request(url+'tile.png')
    surface.Google.session_request = lambda self:Request(url+'session')
    def local_get(self,path,**query):
        viewport = 'satellite' if self.style=='satellite' else 'viewport'
        return Request(url+(viewport if path.endswith('/viewport') else 'tile.png'))
    surface.Google.get = local_get
    accept = surface.Google.accept_viewport
    def local_viewport(self,data,target,headers):
        accept(self,data,target,{'Cache-Control':'private, max-age=60'})
    surface.Google.accept_viewport = local_viewport
    Nominatim.request = lambda self,*args:Request(url+'search',retry=False)
    news.storage = lambda *,create=True:folder/'local'
    if args.choice:
        # Two factory-startup processes share only the isolated Blender profile.
        runtime.AREA_SOURCE_FILE = 'test-area-source.txt'
        runtime.AREA_OVERLAY_FILE = 'test-area-overlay.txt'
    else:
        runtime.storage = news.storage
    data = runtime.storage()/'test-area-data' if args.choice else folder/'Blosm data'
    data.mkdir(exist_ok=True)
    surface.preferences = lambda:SimpleNamespace(dataDir=str(data))
    news.preferences = surface.preferences


def check_storage():
    fallback = runtime.storage()/'tiles.sqlite3'
    missing = folder/'missing'
    blocked = folder/'blocked'
    blocked.mkdir(exist_ok=True)
    (blocked/'map').touch()
    for label,path in (('unset',''),('missing',str(missing)),('blocked',str(blocked))):
        prefs = SimpleNamespace(dataDir=path)
        cache = runtime.tile_cache(prefs)
        try:
            actual = cache.db.execute('PRAGMA database_list').fetchone()[2]
            check('fallback '+label,Path(actual)==fallback)
        finally:
            cache.close()
        with patch.object(news,'preferences',return_value=prefs), patch.object(news,'_data',None):
            check('news fallback '+label,news.current().path==runtime.storage())
    with patch.object(news,'_data',None):
        stored = news.current()
        check('reuse cached feed in data directory',stored.feed and stored.path==folder/'Blosm data/map')
        with patch.object(news,'preferences',return_value=SimpleNamespace(dataDir='')):
            check('news follows changed preference',news.current().path==runtime.storage())
        check('news follows restored preference',news.current().path==stored.path)
        migrated = folder/'Migrated data'
        migrated.mkdir(exist_ok=True)
        legacy = news.Feed(folder/'legacy')
        legacy.save_feed(stored.checked,{},stored.body)
        legacy.dismiss(['dismissed'])
        with patch.object(news,'preferences',return_value=SimpleNamespace(dataDir=str(migrated))), \
                patch.object(news,'storage',return_value=legacy.path) as config:
            data = news.current()
            config.assert_called_once_with(create=False)
            check('config seeds missing data files',data.path==migrated/'map' and data.body==stored.body
                  and news.Feed(data.path).dismissed==legacy.dismissed)
    check('missing data root left alone',not missing.exists())


def settle(s):
    for _ in range(120):
        yield
        m = s.surface
        assert not s.closed,(s.error,report)
        if m.tiles.failed and args.local:
            raise AssertionError(str(m.tiles.failed))
        if (not m.queue and not m.tiles.ready and not m.preparing and not m.animating
                and not (m.overlay and m.overlay_credit.visible and m.overlay.loading)
                and (not args.local or m.tiles.textures.keys()>=m.tiles.visible.keys())):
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
        buffer = gpu.state.active_framebuffer_get().read_color(x,y,w,h,4,0,'UBYTE')
        # Read tightly packed display bytes, independent of Blender version.
        buffer.dimensions = w*h*4
        captured.append(np.frombuffer(buffer,dtype=np.uint8).reshape(h,w,4).copy())
    handler = bpy.types.SpaceView3D.draw_handler_add(capture,(),'WINDOW','POST_PIXEL')
    try:
        area.tag_redraw()
        bpy.ops.wm.redraw_timer(type='DRAW_WIN_SWAP', iterations=1)
    finally:
        bpy.types.SpaceView3D.draw_handler_remove(handler,'WINDOW')
    pixels = captured[0]
    h,w,_ = pixels.shape
    assert np.ptp(pixels[:,:,0])>25, 'Blank Blender viewport: '+name
    (folder/(name+'.png')).write_bytes(png(w,h,(row[:,:3].tobytes() for row in pixels[::-1])))
    return pixels


def check_tile_colors(m,pixels):
    """Compare settled, unobscured tile interiors to the fixture's sRGB bytes."""
    scale = m.session.frame.scale
    canvas = m.view.rect
    selection,_ = m.draft.geometry(m.display)
    colors = []
    probes = ((104,142,(8,64,128)), (180,80,(180,213,167)), (103,31,(168,206,227)),
              (83,85,(231,228,219)), (66,25,(255,252,238)))
    for u,v,source in probes:
        for _,r,alpha in m.tiles.frame:
            # PNG rows count down from the top. Framebuffer rows count up.
            x = r.x+(u+.5)*r.width/256
            y = r.y+(255.5-v)*r.height/256
            if (alpha!=1 or not canvas.contains(x,y) or m.over_control(x,y) or
                    y>canvas.y+canvas.height-130 or y<canvas.y+5 or
                    selection.x-10<x<selection.x+selection.width+10):
                continue
            sample = pixels[int(y*scale),int(x*scale),:3].tolist()
            colors.append((source,sample))
            break
    report['tile_rgb'] = colors
    check('source and viewport sRGB agree',len(colors)==len(probes) and all(
        abs(a-b)<=1 for source,sample in colors for a,b in zip(source,sample)))


def motion_checks(s):
    """Exercise the actual session timer and hold local tiles back during zoom."""
    m = s.surface
    r = m.view.rect
    x,y = r.x+r.width*.56,r.y+r.height*.46
    old = m.view.zoom
    location = m.view.point(x,y)
    original = m.draft.bounds
    animate,prepare = m.animate,m.tiles.prepare
    samples,alphas,drift = [],[],[]
    def observe(seconds):
        then = time.perf_counter()
        animate(seconds)
        if old<m.display.zoom<old+1:
            samples.append((m.display.zoom,1000*(time.perf_counter()-then)))
            u,v = m.display.screen(location)
            drift.append(max(abs(u-x),abs(v-y)))
        alphas.extend(a for _,_,a in m.tiles.frame if 0<a<1)
    m.animate = observe
    m.tiles.prepare = lambda *_:False
    sent = m.queue.submissions
    dispatch(s,'WHEELUPMOUSE','PRESS',x,y)
    check('zoom starts on displayed grid',m.display.zoom==old and m.view.zoom==old+1)
    for _ in range(8):
        yield
        if not m.motion:
            break
    check('anchored zoom frames',not m.motion and len(samples)>=2 and max(drift)<1e-5)
    report.update(zoom_frames=len(samples),zoom_frame_max_ms=max(t for _,t in samples),
                  anchor_drift_px=max(drift))
    check('old tiles cover delayed zoom',m.queue.submissions==sent and all(
        any(k[-3]==old and a==1 and rect.contains(u,v) for k,rect,a in m.tiles.frame)
        for u in (r.x+1,x,r.x+r.width-1) for v in (r.y+1,y,r.y+r.height-1)))
    screenshot('waiting')
    m.tiles.prepare = prepare
    s.next_poll = 0.
    yield from settle(s)
    check('zoom tiles faded in',alphas and all(k[-3]==old+1 and a==1 for k,_,a in m.tiles.frame))
    screenshot('loaded')
    sent = m.queue.submissions
    alphas.clear()
    dispatch(s,'MIDDLEMOUSE','PRESS',x,y)
    for i in range(1,9):
        dispatch(s,'MOUSEMOVE','NOTHING',x+i*36,y)
        yield
    check('pan loads before release',m.drag and m.queue.submissions>sent)
    yield from settle(s)
    check('pan fades visible tiles',alphas and m.tiles.textures.keys()>=m.tiles.visible.keys())
    dispatch(s,'MIDDLEMOUSE','RELEASE',x+288,y)
    report['pan_requests'] = m.queue.submissions-sent
    dispatch(s,'WHEELDOWNMOUSE','PRESS',x,y)
    check('zoom out keeps imagery',any(k[-3]==old+1 and a==1 for k,_,a in m.tiles.frame))
    yield from settle(s)
    check('motion leaves draft and returns idle',m.draft.bounds==original and not m.animating
          and not m.queue.transport)
    m.animate = animate


def latency():
    """Time input through the first and last actual draws of new tile data."""
    data = news.current()
    data.feed = parse((root/'docs/map_overlay/feed.example.json').read_bytes())
    report['navigation'] = []
    for mode in ('cold','disk'):
        s = api.open_area(bpy.context)
        m = s.surface
        if m.news.visible:
            m.news.activate(('close',))
        yield from settle(s)
        helper = m.queue.parked
        r = m.view.rect
        x,y = r.x+r.width*.5,r.y+r.height*.5
        draw,complete,step,decode = m.tiles.draw,m.tiles.complete,m.queue.step,m.tiles.decode

        def elapsed():
            return round((time.perf_counter()-origin)*1000,1)

        def observe_draw(painter):
            draw(painter)
            visible = {k:a for k,_,a in m.tiles.frame if k in added and a>0}
            if visible:
                sample.setdefault('first_ms',elapsed())
                if len(visible)==len(added) and min(visible.values())==1:
                    sample.setdefault('full_ms',elapsed())

        def observe_complete(*args):
            sample.setdefault('reply_ms',elapsed())
            complete(*args)

        def observe_decode(*args):
            decode(*args)
            sample.setdefault('upload_ms',elapsed())

        def observe_step(*args,**kwargs):
            step(*args,**kwargs)
            if m.queue.submissions>sent:
                sample.setdefault('submit_ms',elapsed())
                if m.queue.transport and m.queue.transport.authenticated:
                    sample.setdefault('connected_ms',elapsed())

        m.tiles.draw,m.tiles.complete,m.queue.step = observe_draw,observe_complete,observe_step
        m.tiles.decode = observe_decode
        for action in ('pan','pan','pan','zoom','zoom'):
            sample = dict(mode=mode,action=action)
            sent = m.queue.submissions
            before = set(m.tiles.textures)
            origin = time.perf_counter()
            if action=='pan':
                dispatch(s,'MIDDLEMOUSE','PRESS',x-128,y)
                dispatch(s,'MOUSEMOVE','NOTHING',x+128,y)
                dispatch(s,'MIDDLEMOUSE','RELEASE',x+128,y)
            else:
                dispatch(s,'WHEELUPMOUSE','PRESS',x,y)
            added = m.tiles.visible.keys()-before
            sample['tiles'] = len(added)
            report['navigation'].append(sample)
            yield from settle(s)
            sample['requests'] = m.queue.submissions-sent
            check(mode+' '+action+' visible','full_ms' in sample and
                  sample['requests']==(len(added) if mode=='cold' else 0))
        if mode=='cold':
            check('same helper between gestures',helper and m.queue.parked is helper and not helper.lease)
        s.request_close()
        check('closed idle helper',not _live)


def mapillary_coverage():
    from blosm.mapillary import coverage
    from blosm.mapillary.cache import coverage_cache
    from blosm.downloads import Response
    sys.path.insert(0,str(root/'tests'))
    from mapillary_test_support import field, vint
    def shape(kind,*values):
        return field(2,field(3,kind)+field(4,b''.join(map(vint,values))))
    line = field(1,b'sequence')+shape(2,9,0,4096,10,8192,0)
    # At z19 the east, north and panoramic samples are 104 logical pixels apart.
    def camera(offset,tag):
        geometry = b''.join(map(vint,(9,4096+offset,4144)))
        return field(2,field(2,bytes(tag))+field(3,1)+field(4,geometry))
    points = (field(1,b'image')+camera(-104,(0,0))+camera(0,(0,1))+camera(104,(1,2))
              +field(3,b'compass_angle')+field(3,b'is_pano')
              +field(4,field(5,90))+field(4,field(5,0))+field(4,field(7,1)))
    tile = field(3,line)+field(3,points)
    settings = window.scene.blosm
    settings.dataType = 'osm'
    s = api.open_area(bpy.context)
    m = s.surface
    yield from settle(s)
    m.prefs.mapillaryAccessToken = 'local-test'
    s.next_poll = 0.
    yield from settle(s)
    check('Mapillary alone enables layer menu',m.source_button.visible and not m.overlay)
    m.view.zoom = 14
    m.view.center = (8192.5/16384,8192.5/16384)
    m.plan()
    yield from settle(s)
    scope = coverage_cache.authorize('local-test')
    for cell in m.view.cells():
        coverage_cache.put(scope,cell,Response(200,{'Cache-Control':'max-age=300'},tile))
    def press(r,row=None):
        x = r.x+r.width/2
        y = r.y+r.height/2 if row is None else r.y+r.height-(row+.5)*m.menu.row
        for value in ('PRESS','RELEASE'):
            dispatch(s,'LEFTMOUSE',value,x,y)
    def toggle(active):
        press(m.source_button.rect)
        assert m.menu.visible
        index = next(i for i,(l,_,_) in enumerate(m.options) if l is coverage.Coverage)
        row = m.menu.indices.index(index)
        assert row not in m.menu.radios and (row in m.menu.checked)==active
        assert m.menu.radios & m.menu.checked=={1}
        assert m.menu.labels[0]=='Base map' and m.menu.labels[row-1]=='Overlays'
        for heading in (0,row-1):
            press(m.menu.rect,heading)
            assert m.menu.visible and bool(m.overlay)==active
        press(m.menu.rect,row)
        assert bool(m.overlay)!=active and m.source.id=='osm'
    with patch.object(coverage,'tile_request',side_effect=AssertionError('unexpected network')):
        count = m.queue.submissions
        toggle(False)
        check('loading cue appears',m.overlay_credit.label.endswith('…'))
        yield from settle(s)
        o = m.overlay
        report['coverage'] = dict(visible=len(o.visible),prepared=len(o.parts),error=o.error,
                                  loading=o.loading,credit=m.overlay_credit.visible)
        check('z14 coverage lines only',o.parts and not o.loading and not o.error and
              all(lines and not marks for marks,lines in o.parts.values()))
        check('independent attribution',m.overlay_credit.visible and m.credit.visible and
              m.overlay_credit.label=='Mapillary' and not m.credit.rect.overlaps(m.overlay_credit.rect))
        pixels = screenshot('coverage')
        toggle(True)
        yield from settle(s)
        off = screenshot('disabled')
        check('GPU draws green tracks',(pixels[:,:,0].astype(int)+40<off[:,:,0]).sum()>500)
        check('reuses base tiles',m.queue.submissions==count and not m.overlay_credit.visible)
        m.view.zoom = 18
        m.plan()
        yield from settle(s)
        plain18 = screenshot('unmarked-z18')
        m.zoom(1)
        yield from settle(s)
        plain = screenshot('unmarked')
        toggle(False)
        yield from settle(s)
        marked = screenshot('symbols')
        def drawn(dx,dy):
            r,k = m.view.rect,s.frame.scale
            x = int((r.x+r.width/2+dx)*k)
            y = int((r.y+r.height/2-48*2**(m.view.zoom-19)+dy)*k)
            return max(abs(marked[y,x,:3].astype(int)-plain[y,x,:3]))>15
        check('position dots',all(drawn(x,0) for x in (-104,0,104)))
        check('east sector',drawn(-93,0) and not drawn(-115,0) and not drawn(-104,11))
        check('north sector',drawn(0,11) and not drawn(0,-11) and not drawn(11,0))
        check('panorama ring',all(drawn(104+x,y) for x,y in ((9,0),(-9,0),(0,9),(0,-9)))
              and not drawn(118,0))
        for zoom in (17,18):
            m.zoom(zoom-m.view.zoom)
            yield from settle(s)
            parts = m.overlay.parts
            check('camera visibility at zoom '+str(zoom),m.view.zoom==zoom and parts and
                  all(lines and bool(marks)==(zoom>=18) for marks,lines in parts.values()))
            marked = screenshot('coverage-z'+str(zoom))
        plain = plain18
        check('zoom 18 dots for both camera types',all(drawn(x,0) for x in (-52,0,52)))
        check('zoom 18 hides sectors and rings',not any(
              drawn(x+dx,dy) for x in (-52,0,52) for dx,dy in ((9,0),(-9,0),(0,9),(0,-9))))
        cell = next(iter(parts))
        batches = parts[cell]
        m.zoom(1)
        yield from settle(s)
        check('zoom 19 reuses marker batches',m.overlay.parts[cell] is batches)
        minimum = coverage.Coverage.minimum
        m.view.zoom = minimum-1
        m.plan()
        yield from settle(s)
        check(f'zoom {minimum-1} suspends coverage',m.overlay and not m.overlay.visible and
              not m.overlay.parts and not m.overlay.loading and m.overlay_credit.visible and
              m.overlay_credit.label=='Mapillary · Zoom in')
        screenshot(f'coverage-z{minimum-1}')
        count = m.queue.submissions
        toggle(True)
        toggle(False)
        yield from settle(s)
        check(f'zoom {minimum-1} toggle sends no requests',m.queue.submissions==count and not m.overlay.visible)
        m.zoom(1)
        for cell in m.view.cells():
            coverage_cache.put(scope,cell,Response(200,{'Cache-Control':'max-age=300'},field(3,line)))
        yield from settle(s)
        check(f'zoom {minimum} automatically resumes sequence coverage',m.view.zoom==minimum
              and m.overlay_credit.label=='Mapillary'
              and m.overlay.parts and all(lines and not marks for marks,lines in m.overlay.parts.values()))
        screenshot(f'coverage-z{minimum}')
        m.prefs.googleMapsApiKey = 'local-key'
        s.next_poll = 0.
        yield from settle(s)
        press(m.source_button.rect)
        check('grouped base maps and independent checked layer',m.menu.visible and
              m.menu.radios=={1,2,3,4} and m.menu.checked=={1,6} and m.menu.count==7)
        screenshot('active-layer')
        press(m.menu.rect,2)
        assert m.source is m.google[0]
        m.source_menu()
        check('Google suspends and excludes coverage',not m.overlay and not m.overlay_choice and
              not m.overlay_credit.visible and not any(l is coverage.Coverage for l,_,_ in m.options))
        prefs = m.prefs
        overlay_file = Path(prefs.dataDir)/'map'/runtime.AREA_OVERLAY_FILE
        check('only the overlay ID persists on an incompatible map',overlay_file.read_bytes()==b'mapillary')
        press(m.menu.rect,0)
        yield from settle(s)
        check('OSM restores coverage after map switch',m.source.id=='osm' and m.overlay
              and m.overlay.parts and m.overlay_credit.visible)
        center = m.view.center
        s.request_close()
        check('fresh tile retained for import',bool(coverage_cache.size))
        with patch.object(surface,'preferences',return_value=prefs):
            s = api.open_area(bpy.context)
            m = s.surface
            check('Cancel and reopen restores coverage',m.overlay and m.overlay_choice is coverage.Coverage)
            m.view.center,m.view.zoom = center,minimum
            m.plan()
            yield from settle(s)
            check('reopened picker renders cached tracks',m.overlay.parts and m.overlay_credit.visible)
            toggle(True)
            check('manual toggle persists off',overlay_file.read_bytes()==runtime.NO_OVERLAY.encode('ascii'))
            m.select_map(m.google[1])
            m.select_map(surface.maps.default)
            check('disabled layer stays off after map switch',not m.overlay)
            s.request_close()
            s = api.open_area(bpy.context)
            check('disabled layer stays off after reopening',not s.surface.overlay)
            s.request_close()
    coverage_cache.clear()


def google_maps(s):
    from dataclasses import replace
    m = s.surface
    old = m.draft.bounds
    check('no key hides map menu',not m.source_button.visible)
    m.prefs.googleMapsApiKey = 'local-key'
    s.next_poll = 0.
    yield from settle(s)
    check('key enables menu with OSM default',m.source_button.visible and m.source.id=='osm')
    complete = m.tiles.complete
    def google_reply(ticket,key,response,error):
        if response and key[1].startswith('google_'):
            headers = {'Cache-Control':'private, max-age=86400, must-revalidate, no-transform',
                       'Vary':'Origin, X-Origin, Referer','ETag':'"local"'}
            response = replace(response,headers=headers)
        complete(ticket,key,response,error)
    m.tiles.complete = google_reply
    def press(rect,row=None):
        x = rect.x+rect.width/2
        y = rect.y+rect.height/2 if row is None else rect.y+rect.height-(row+.5)*m.menu.row
        for value in ('PRESS','RELEASE'):
            dispatch(s,'LEFTMOUSE',value,x,y)
    satellite = m.google[1]
    center,zoom = m.view.center,m.view.zoom
    # Serve viewport JSON in place of session data, then the reverse on Retry.
    with patch.object(satellite,'session_request',return_value=satellite.get('/tile/v1/viewport')):
        press(m.source_button.rect)
        press(m.menu.rect,2)
        yield from settle(s)
    check('bad session restores OSM',m.source.id=='osm' and m.tiles.frame and m.retry.visible
          and 'session' in m.message and m.failed_map is satellite and m.search.service.provider)
    with patch.object(satellite,'get',return_value=satellite.session_request()):
        press(m.retry.rect)
        yield from settle(s)
    check('bad viewport restores OSM',m.source.id=='osm' and m.tiles.frame and m.retry.visible
          and 'viewport' in m.message and m.failed_map is satellite and not m.tiles.transient)
    check('failed switch retains area and view',(m.draft.bounds,m.view.center,m.view.zoom)==(old,center,zoom))
    close = m.dismiss.rect
    check('separate notice actions',m.dismiss.visible and m.dismiss.icon=='CLOSE'
          and not close.overlaps(m.retry.rect) and close.x+close.width<=m.notice.x+m.notice.width
          and m.root.hit(close.x+13,close.y+13) is m.dismiss)
    screenshot('satellite-recovery')
    sent = m.queue.submissions
    press(close)
    yield from settle(s)
    check('dismiss keeps restored map without retry',not m.failed_map and not m.message
          and not m.retry.visible and not m.dismiss.visible and m.queue.submissions==sent
          and (m.source.id,m.draft.bounds,m.view.center,m.view.zoom)==('osm',old,center,zoom)
          and m.root.hit(close.x+13,close.y+13) is None)
    screenshot('satellite-dismissed')
    with patch.object(satellite,'get',return_value=satellite.session_request()):
        press(m.source_button.rect)
        press(m.menu.rect,2)
        yield from settle(s)
    check('new failure shows notice again',m.failed_map is satellite and 'viewport' in m.message
          and m.retry.visible and m.dismiss.visible)
    press(m.retry.rect)
    yield from settle(s)
    check('retry opens Satellite',m.source is satellite and m.tiles.frame and not m.failed_map
          and not m.message and not m.retry.visible and m.draft.bounds==old)
    press(m.source_button.rect)
    press(m.menu.rect,0)
    yield from settle(s)
    check('map menu works after retry',m.source.id=='osm' and m.tiles.frame and m.draft.bounds==old)
    check('switching back restores bottom OSM credit',not m.copyright
          and m.credit.visible and m.credit.label==m.source.attribution[0]
          and m.credit_rows is None and m.credit_text is None)
    for i,style in enumerate(('Roadmap','Satellite','Hybrid'),1):
        press(m.source_button.rect)
        check('menu offers '+style,m.menu.visible and m.menu.labels[i]=='Google '+style)
        check('menu marks active map before '+style,m.menu.checked=={m.menu.labels.index(m.source.name)}
              and m.menu.radios==set(range(len(m.menu.labels))))
        if i==1:
            screenshot('map_menu')
        press(m.menu.rect,i)
        check('single click opens '+style,not m.menu.visible and m.source.name=='Google '+style)
        # Inspect the pending request before the local server can reply.
        m.tiles.prepare(m.online,1)
        with patch.object(m,'online',False):
            m.refresh()
            check('offline notice '+style,m.message=='Offline in Blender')
        m.refresh()
        check('silent loading '+style,m.source.pending and m.source.coverage!=m.source.target
              and not m.message and not m.retry.visible and not m.dismiss.visible)
        yield from settle(s)
        expected = '' if style=='Satellite' else 'Map data ©2026 Test provider'
        check('display '+style,m.source.name=='Google '+style and m.source.credit==expected
              and m.source.coverage==m.source.target and not m.previous_map and not m.failed_map
              and not m.search.service.provider and m.tiles.frame
              and all(k in m.tiles.transient for k,_,_ in m.tiles.frame))
        bar,link = m.copyright,m.credit.rect
        right = m.view.rect.x+m.view.rect.width-10
        check('Google link on bottom edge '+style,m.credit.visible and m.credit.label=='Google Maps'
              and link.height==m.font+10 and link.y==m.view.rect.y==m.details.y
              and m.credit.corners==(0,0,1,1)
              and abs(link.x+link.width-right)<.01
              and m.root.hit(link.x+10,link.y) is m.credit
              and ' '.join(m.credit_rows)==expected)
        check('map fills space between panes '+style,m.details and not m.details.overlaps(link)
              and m.view.rect.y==s.frame.available.y
              and not m.over_control(link.x-4,link.y))
        if style=='Satellite':
            check('empty credit leaves only link',bar is None and abs(link.x+link.width-right)<.01)
            check_tile_colors(m,screenshot('satellite-empty-credit'))
        else:
            check('separate copyright pane '+style,bar and bar.height==link.height and bar.y==link.y
                  and abs(bar.x+bar.width+6-link.x)<.01
                  and not m.details.overlaps(bar) and m.over_control(bar.x+8,bar.y)
                  and not m.root.hit(bar.x+8,bar.y+8))
        check('coordinates only '+style,not m.search.provider.visible and not m.search.input_hint
              and m.search.input.placeholder=='Latitude, longitude' and m.search.input.corners==(1,0,0,1)
              and list(m.search.leaves())==[m.search.input,m.search.go])
        if i==1:
            b = m.source_button.rect
            dispatch(s,'MOUSEMOVE','NOTHING',b.x+16,b.y+16)
            check('layers hover after map change',m.router.hover is m.source_button)
            screenshot('roadmap_fixture')
            # Simulate different credits as the viewport changes, without
            # moving the map or making another request.
            grid = m.view.rect,m.view.center,m.source.target,m.queue.submissions
            long = 'Imagery ©2026 Test aerial surveys, national mapping services and regional providers'
            long += ' Terrain ©2026 Example terrain and elevation services '+expected
            with patch.object(m.source,'credit',long):
                m.refresh()
                bar = m.copyright
                check('two full credit lines',bar.height==2*(m.font+5)
                      and ' '.join(m.credit_rows)==long and abs(bar.x+bar.width+6-link.x)<.01
                      and not bar.overlaps(m.details) and not bar.overlaps(m.credit.rect)
                      and m.over_control(bar.x+bar.width-20,bar.y+bar.height-4))
                screenshot('google-credits-wrapped')
            combined = long+' · Imagery ©2026 Test photography, field surveys and other regional data providers'
            with patch.object(m.source,'credit',combined):
                m.refresh()
                box = m.copyright
                check('long notice preserves dimensions and link',box and box.y==link.y
                      and ' '.join(m.credit_rows)==combined and not box.overlaps(m.details)
                      and m.credit.rect==link and abs(box.x+box.width+6-link.x)<.01)
                check('fit reserves wrapped credits',m.view.rect.y+m.fit_bottom()>=box.y+box.height+10)
                press(m.source_button.rect)
                check('layers menu clears notice',m.menu.visible and not m.menu.rect.overlaps(box))
                press(m.source_button.rect)
                screenshot('google-credits-long')
            with patch.object(m.source,'credit','X'*513), patch.object(m.tiles,'draw') as draw:
                m.refresh()
                screenshot('google-credits-no-space')
                check('no imagery with clipped credits',m.credit_rows is None and not draw.called)
            m.refresh()
            check('credit changes leave grid stable',m.copyright.height==m.credit.rect.height
                  and (m.view.rect,m.view.center,m.source.target,m.queue.submissions)==grid)
        # Delay the destination beyond the easing interval in both directions.
        original = dict(m.tiles.textures)
        old_zoom = m.view.zoom
        step = -1 if i==2 else 1
        # Reproduce New York's change from no/short credits to a longer
        # imagery notice. The reverse zoom restores the original cached reply.
        imagery = 'Imagery ©2026 Aerial, Regional Surveys, Example US, Inc.'
        full = (expected,imagery,imagery+' '+expected)[i-1]
        destination = full
        accept = m.source.accept_viewport
        def zoom_credit(data,target,headers):
            accept(dict(data,copyright=destination),target,headers)
        def settle_zoom():
            during = set()
            for _ in settle(s):
                yield
                assert m.credit.rect==link,(style,link,m.credit.rect)
                box = m.copyright
                if box:
                    assert box.y==link.y and abs(box.x+box.width+6-link.x)<.01,(style,box)
                    assert len(m.credit_rows)==1,(style,m.credit_rows)
                if m.tiles.outgoing and m.source.coverage==m.source.target:
                    during.add(' '.join(m.credit_rows))
            assert ' '.join(m.credit_rows)==m.source.credit
            return during
        prepare = m.tiles.prepare
        m.tiles.prepare = lambda *_:False
        try:
            m.zoom(step)
            check('Google zoom starts with visible tiles '+style,any(k[-3]==old_zoom for k,r,a in m.tiles.frame))
            for _ in range(12):
                yield
                assert m.credit.rect==link
                if not m.motion:
                    break
            r = m.view.rect
            check('Google keeps coverage while waiting '+style,not m.motion and all(
                any(k[-3]==old_zoom and a==1 and rect.contains(r.x+u*r.width,r.y+v*r.height)
                    for k,rect,a in m.tiles.frame)
                for u in (.31,.5,.69) for v in (.31,.5,.69)))
            if i==1:
                screenshot('google_waiting')
        finally:
            m.tiles.prepare = prepare
            s.next_poll = 0.
        with patch.object(m.source,'accept_viewport',zoom_credit):
            seen = yield from settle_zoom()
        check('stable panes through zoom '+style,m.source.credit==full and seen=={full})
        check('Google retires outgoing tiles '+style,m.tiles.transient==m.tiles.visible.keys()
              and not m.tiles.outgoing and all(k[-3]==old_zoom+step for k in m.tiles.transient)
              and m.tiles.idle.keys()==original.keys())
        if style in ('Satellite','Hybrid'):
            # At higher zooms one provider drops out of the middle of the list.
            destination = full.replace('Regional Surveys, ','')
            with patch.object(m.source,'accept_viewport',zoom_credit):
                m.zoom(step)
                seen = yield from settle_zoom()
            check('one notice until the last outgoing tile fades '+style,
                  seen=={full} and m.source.credit==destination)
            m.zoom(-step)
            seen = yield from settle_zoom()
            check('one notice returning to more providers '+style,seen=={full} and m.source.credit==full)
        sent = m.queue.submissions
        m.zoom(-step)
        seen = yield from settle_zoom()
        check('stable panes through cached reverse zoom '+style,m.source.credit==expected and seen=={full})
        check('Google reverse zoom reuses GPU textures '+style,m.tiles.visible.keys()==original.keys()
              and all(m.tiles.textures[k] is ref and ref.texture is not None for k,ref in original.items()))
        check('Google reverse zoom needs no request '+style,m.queue.submissions==sent)
        if i==1:
            r = m.view.rect
            x,y = r.x+r.width*.5,r.y+r.height*.46
            dispatch(s,'MIDDLEMOUSE','PRESS',x,y)
            dispatch(s,'MOUSEMOVE','NOTHING',x+256,y)
            yield from settle(s)
            check('Google pan retires one column',bool(original.keys()-m.tiles.visible.keys()))
            sent = m.queue.submissions
            dispatch(s,'MOUSEMOVE','NOTHING',x,y)
            dispatch(s,'MIDDLEMOUSE','RELEASE',x,y)
            yield from settle(s)
            check('Google return pan reuses GPU column without request',m.queue.submissions==sent
                  and m.tiles.visible.keys()==original.keys()
                  and all(m.tiles.textures[k] is ref for k,ref in original.items()))
        check('Only the active style holds viewport data '+style,all(
              bool(source.viewports)==(source is m.source) for source in m.google))
    sources = m.google
    m.prefs.googleMapsApiKey = ''
    s.next_poll = 0.
    yield from settle(s)
    check('key removal frees GPU cache',not m.tiles.idle and not m.tiles.reuse
          and all(ref.texture is None for ref in original.values()))
    check('key removal clears viewport data',not any(source.viewports for source in sources))
    check('key removal restores OSM',m.source.id=='osm' and not m.google and not m.tiles.transient
          and m.credit.visible and not m.copyright
          and m.credit_text is None and m.credit_rows is None
          and m.draft.bounds==old and m.search.service.provider)
    m.prefs.googleMapsApiKey = 'another-local-key'
    s.next_poll = 0.
    yield from settle(s)
    press(m.source_button.rect)
    press(m.menu.rect,1)
    yield from settle(s)
    check('replacement key opens Roadmap directly',m.source.name=='Google Roadmap'
          and not m.menu.visible and m.source.viewports and m.tiles.reuse)
    original = dict(m.tiles.textures)
    m.zoom(1)
    yield from settle(s)
    sent = m.queue.submissions
    m.zoom(-1)
    yield from settle(s)
    check('replacement key also reuses tiles and viewport',m.queue.submissions==sent
          and all(m.tiles.textures[k] is ref for k,ref in original.items()))
    roadmap,satellite,_ = m.google
    with patch.object(satellite,'get',return_value=satellite.session_request()):
        press(m.source_button.rect)
        press(m.menu.rect,2)
        yield from settle(s)
    check('failed Satellite restores Roadmap',m.source is roadmap and m.tiles.frame
          and m.failed_map is satellite and m.retry.visible and roadmap.credit)
    # Neither Google style can load its attribution. Never bounce back and
    # forth indefinitely, and keep the layer menu usable on the empty map.
    with patch.object(surface.Google,'get',return_value=satellite.session_request()):
        press(m.retry.rect)
        for _ in range(120):
            yield
            if m.source is roadmap and roadmap.error and not m.queue:
                break
        check('double failure stops on Roadmap',m.source is roadmap and roadmap.error
              and not m.previous_map and not m.failed_map and not m.queue and m.retry.visible)
        sent = m.queue.submissions
        press(m.dismiss.rect)
        m.refresh()
        check('persistent error stays dismissed',not m.message and not m.dismiss.visible
              and not m.retry.visible and roadmap.error and m.queue.submissions==sent)
    press(m.source_button.rect)
    press(m.menu.rect,0)
    yield from settle(s)
    check('can leave unavailable Google maps',m.source.id=='osm' and m.tiles.frame
          and not m.message and m.draft.bounds==old)
    # A newly selected style can have less detail than the previous one.
    center,high = m.view.center,m.view.zoom
    metadata = folder/'http'/'satellite'
    data = json.loads(metadata.read_text())
    data['maxZoomRects'][0]['maxZoom'] = high-1
    metadata.write_text(json.dumps(data))
    press(m.source_button.rect)
    press(m.menu.rect,2)
    yield from settle(s)
    check('Satellite settles at local limit',m.source is satellite and m.tiles.frame
          and m.view.zoom==high-1 and m.view.center==center and m.draft.bounds==old
          and not m.message and not m.retry.visible and not m.dismiss.visible)
    r = m.view.rect
    sent = m.queue.submissions
    for _ in range(3):
        dispatch(s,'WHEELUPMOUSE','PRESS',r.x+.35*r.width,r.y+.42*r.height)
        press(m.zoom_in.rect)
    yield from settle(s)
    check('wheel and plus stop silently without requests',m.view.zoom==high-1
          and m.view.center==center and not m.motion and m.queue.submissions==sent
          and not m.message and not m.retry.visible and not m.dismiss.visible)
    press(m.zoom_out.rect)
    yield from settle(s)
    check('minus works at local limit',m.view.zoom==high-2)
    press(m.zoom_in.rect)
    yield from settle(s)
    check('plus returns to local limit',m.view.zoom==high-1 and m.tiles.frame)
    press(m.source_button.rect)
    press(m.menu.rect,0)
    yield from settle(s)
    press(m.zoom_in.rect)
    yield from settle(s)
    check('OSM ignores Satellite zoom limit',m.source.id=='osm' and m.view.zoom==high)
    m.tiles.complete = complete
    check('Google tiles never written',not m.tiles.cache.db.execute(
          "SELECT 1 FROM tiles WHERE key LIKE '%google%'").fetchone())


def check_news_cards(panel,name):
    check('cards visible '+name,bool(panel.rows))
    for c,box,picture,text,buttons,close,tag,kind in panel.rows:
        label = name+' '+c.id
        description = ' '.join(value for _,value,small in text if small)
        check('complete description '+label,description==c.description)
        check('actions follow last line '+label,all(
            4 <= text[-1][0].y-(button.y+button.height) <= 8 for button in buttons))
        heading = picture or text[0][0]
        check('tag and dismiss share heading '+label,
              heading.y <= tag.y < heading.y+heading.height and not tag.overlaps(close)
              and all(not rect.overlaps(tag) and not rect.overlaps(close) for rect,_,_ in text))


def first_news(feed):
    """Exercise the first area opening with an empty and a populated cache."""
    data = news.Feed(folder/'first-news')
    with patch.object(news,'_data',data), patch.object(news,'storage',return_value=data.path):
        with patch.object(surface,'_area_news_layout','column'):
            point = api.open_point(bpy.context,lambda *_:None)
            point.request_close()
            check('point picker leaves first area opening available',surface._area_news_layout=='column')
            s = api.open_area(bpy.context)
            m = s.surface
            yield from settle(s)
            r = m.view.rect
            center = m.view.center
            dispatch(s,'MIDDLEMOUSE','PRESS',r.x+200,r.y+125)
            dispatch(s,'MOUSEMOVE','NOTHING',r.x+235,r.y+160)
            dispatch(s,'MIDDLEMOUSE','RELEASE',r.x+235,r.y+160)
            check('panning cancels automatic expansion',center!=m.view.center and m.pending_news_layout is None)
            before = m.view.rect,m.view.center,m.view.zoom
            data.feed = feed
            data.revision += 1
            s.next_poll = 0
            yield from settle(s)
            check('delayed stories show a plain button after a pan',not m.news.visible
                  and m.news.button.visible and not m.news.button.release_available)
            check('delayed feed leaves active selection undisturbed',(m.view.rect,m.view.center,m.view.zoom)==before)
            s.request_close()
        with patch.object(surface,'_area_news_layout','column'):
            s = api.open_area(bpy.context)
            yield from settle(s)
            check('first area opening shows cached column',s.surface.news.visible
                  and s.surface.news.style=='column')
            panel = s.surface.news
            data.feed = dict(feed[0],version='2.9.1'),feed[1]
            data.revision += 1
            s.next_poll = 0
            yield from settle(s)
            check('refreshed patch appears above cached stories',panel.offset==0
                  and panel.rows[0][0].id=='release:2.9.1')
            data.feed = feed
            data.revision += 1
            s.next_poll = 0
            yield from settle(s)
            link = next(action for _,action in panel.actions if action[0]=='link')
            with patch.object(sys.modules[type(panel).__module__],'bpy') as mock:
                panel.activate(link)
                mock.ops.wm.url_open.assert_called_once_with(url=link[2])
            s.request_close()
            check('viewing and following links do not save state',not (data.path/'news-state.json').exists())
            s = api.open_area(bpy.context)
            check('open column restored after cancel',s.surface.news.visible)
            s.surface.news.activate(('close',))
            s = api.open_area(bpy.context)
            check('replacement preserves collapsed column',not s.surface.news.visible
                  and s.surface.news.button.visible and not s.surface.news.button.release_available)
            s.request_close()
    # Simulate restarting Blender by loading the saved state into a new Feed
    # and resetting the in-memory area flag only.
    data.path.mkdir(exist_ok=True)
    ids = [card.id for card in news.cards(data,None)]
    (data.path/'news-state.json').write_text(json.dumps(dict(read=ids,dismissed=[])))
    restored = news.Feed(data.path)
    restored.feed = feed
    with patch.object(news,'_data',restored), patch.object(news,'storage',return_value=data.path):
        with patch.object(surface,'_area_news_layout','column'):
            s = api.open_area(bpy.context)
            p = s.surface.news
            check('legacy read history cannot suppress first opening',p.visible
                  and [c.id for c in p.stories]==ids)
            s.request_close()
        with patch.object(surface,'_area_news_layout','column'):
            release = dict(feed[0],version='99.0.0',image='')
            restored.feed = release,[]
            s = api.open_area(bpy.context)
            p = s.surface.news
            check('release alone opens first panel',p.visible and p.stories[0].id=='release:99.0.0')
            yield from settle(s)
            check_news_cards(p,'release without artwork')
            screenshot('release-no-image')
            p.activate(('close',))
            yield from settle(s)
            check('available release shows dot',p.button.visible and p.button.release_available)
            screenshot('release-button')
            restored.feed = release,feed[1]
            restored.revision += 1
            s.next_poll = 0
            yield from settle(s)
            check('mixed feed keeps release dot',p.button.visible and p.button.release_available)
            p.toggle()
            p.activate(('dismiss','release:99.0.0'))
            s.next_poll = 0
            yield from settle(s)
            p.activate(('close',))
            check('dismissed release clears dot while stories remain',p.button.visible
                  and not p.button.release_available and [c.id for c in p.stories]==ids)
            s.request_close()


def news_controls(feed):
    from dataclasses import replace

    def press(rect):
        for value in ('PRESS','RELEASE'):
            dispatch(s,'LEFTMOUSE',value,rect.x+rect.width/2,rect.y+rect.height/2)

    bpy.context.preferences.view.ui_scale = 1.25
    for _ in range(5):
        yield
    for cached in (True,False):
        data = news.Feed(folder/'first-compact')
        with patch.object(news,'_data',data), patch.object(news,'storage',return_value=data.path), \
                patch.object(surface,'_area_news_layout','column'):
            if cached:
                data.feed = feed
            s = api.open_area(bpy.context)
            m = s.surface
            yield from settle(s)
            if not cached:
                before = m.view.rect,m.view.center,m.view.zoom
                data.feed = feed
                data.revision += 1
                s.next_poll = 0
                yield from settle(s)
                check('late compact news preserves map fit',before==(m.view.rect,m.view.center,m.view.zoom))
            p = m.news
            check('compact button only '+('cached' if cached else 'delayed'),
                  p.style=='compact' and not p.visible and not p.popup and p.button.visible
                  and p.button.release_available and m.view.rect.width==s.frame.available.width)
            if cached:
                screenshot('first-compact')
                press(p.button.rect)
                check('compact button opens list on demand',p.visible and p.popup)
                data.feed = dict(feed[0],description=('Release notes. '*33)+'Done.'),[]
                data.revision += 1
                s.next_poll = 0
                yield from settle(s)
                check_news_cards(p,'500-character patch')
                check('long patch exceeds compact panel',p.maximum>0 and
                      not any(a[0]=='link' for _,a in p.actions))
                p.scroll(p.maximum)
                check('all patch links reachable after scrolling',
                      sum(a[0]=='link' for _,a in p.actions)==len(p.stories[0].links))
                press(p.close)
                check('closing popup restores full width',m.view.rect.width==s.frame.available.width)
            s.request_close()
            yield  # Re-enter the viewport context after the screenshot redraw.

    # Exercise stories without an update before showing the full sample feed.
    feed = dict(feed[0],version='2.9.0'),feed[1]
    bpy.context.preferences.view.ui_scale = .75
    for _ in range(5):
        yield
    yield from first_news(feed)
    data = news.Feed(folder/'dismissal')
    with patch.object(news,'_data',data), patch.object(news,'storage',return_value=data.path):
        s = api.open_area(bpy.context)
        p = s.surface.news
        yield from settle(s)
        check('offline empty news hidden',not p.visible and not p.button.visible and not s.surface.news_width)
        s.request_close()
        data.feed = feed
        ids = [card.id for card in news.cards(data,None)]
        data.dismiss(ids[1:])
        s = api.open_area(bpy.context)
        p = s.surface.news
        yield from settle(s)
        check('later area opening stays collapsed',not p.visible and p.button.visible and not p.button.release_available)
        press(p.button.rect)
        check('only remaining story shown',[c.id for c in p.stories]==ids[:1] and p.visible)
        press(p.close)
        check('collapse keeps story and button',not p.visible and p.button.visible and data.dismissed==ids[1:])
        press(p.button.rect)
        check('reopen shows remaining story',p.visible and [c.id for c in p.stories]==ids[:1])
        press(next(r for r,a in p.actions if a[0]=='dismiss'))
        s.next_poll = 0
        yield from settle(s)
        check('last dismissal hides panel and button',not p.visible and not p.button.visible and not p.rows
              and not p.actions and not s.surface.news_width and not p.button.release_available
              and s.surface.view.rect.width==s.frame.available.width)
        s.request_close()

    restored = news.Feed(data.path)
    restored.feed = feed
    with patch.object(news,'_data',restored), patch.object(news,'storage',return_value=restored.path):
        s = api.open_area(bpy.context)
        p = s.surface.news
        yield from settle(s)
        check('dismissals survive reopening',set(restored.dismissed)==set(ids) and not p.stories
              and not p.visible and not p.button.visible and p.button not in s.surface.root.leaves())
        screenshot('all-dismissed')
        before = s.surface.view.rect,s.surface.view.center,s.surface.view.zoom
        fresh = replace(feed[1][0],id='new-story',title='New story')
        restored.feed = feed[0],[fresh,*feed[1]]
        restored.revision += 1
        s.next_poll = 0
        yield from settle(s)
        check('new story restores plain button only',p.button.visible and not p.button.release_available and not p.visible
              and p.button.rect.x<s.surface.search.input.rect.x
              and (s.surface.view.rect,s.surface.view.center,s.surface.view.zoom)==before)
        screenshot('new-story-button')
        press(p.button.rect)
        yield from settle(s)
        check('new story opens without dismissed items',p.visible and p.stories==[fresh]
              and set(restored.dismissed)==set(ids))
        press(p.close)
        check('ordinary story keeps button without dot',not p.visible and p.button.visible and not p.button.release_available)
        bpy.context.preferences.view.ui_scale = 1.25
        yield from settle(s)
        press(p.button.rect)
        check('new story opens in compact mode',p.popup and p.visible and p.stories==[fresh])
        s.request_close()
        s = api.open_area(bpy.context)
        p = s.surface.news
        check('manually opened compact news restored',p.visible and p.popup and p.stories==[fresh])
        bpy.context.preferences.view.ui_scale = .75
        yield from settle(s)
        check('open news docks when space returns',p.visible and not p.popup
              and p.rect.height==s.frame.available.height and p.rect.x==s.frame.available.x
              and p.rect.x+p.rect.width==s.surface.view.rect.x)
        press(p.close)
        s.surface.prefs = SimpleNamespace(**{'news'+key:False for key in CHANNELS})
        s.next_poll = 0
        yield from settle(s)
        check('disabled news stays hidden',not p.visible and not p.button.visible)
        s.request_close()


def layouts():
    def press(rect):
        for value in ('PRESS','RELEASE'):
            dispatch(s,'LEFTMOUSE',value,rect.x+rect.width/2,rect.y+rect.height/2)

    def check_search(name, multiple=False):
        bar = m.search
        provider,field,go = bar.provider,bar.input,bar.go
        left,mid,right = provider.rect,field.rect,go.rect
        widgets = [provider,field,go] if multiple else [field,go]
        check('joined search bar '+name,bar.visible and list(bar.leaves())==widgets
              and mid.y==right.y and mid.height==right.height and abs(mid.x+mid.width-right.x)<.01
              and go.corners==(0,1,1,0) and provider.visible==multiple)
        if multiple:
            check('selector attached '+name,left.y==mid.y and left.height==mid.height
                  and abs(left.x+left.width-mid.x)<.01 and provider.corners==(1,0,0,1)
                  and not any(field.corners) and not bar.input_hint)
        else:
            check('expanded search field '+name,mid.x==m.view.rect.x+10+m.news_width
                  and field.corners==(1,0,0,1) and 'Nominatim' in bar.input_hint)
            check('hint clears map controls '+name,not any(b.visible and b.rect.overlaps(bar.hint_rect)
                  for b in (m.fit,m.use,m.zoom_in,m.zoom_out,m.source_button)))
        for widget in widgets:
            r = widget.rect
            check('search hit '+widget.key+' '+name,m.root.hit(r.x+r.width/2,r.y+16) is widget)

    def check_layers(name):
        source = m.source_button
        b = source.rect
        check('compact layers icon '+name,source.visible and source.icon=='LAYERS' and not source.label
              and b.width*b.height<75*29)
        check('layers below zoom '+name,b.x==m.zoom_in.rect.x==m.zoom_out.rect.x
              and b.y+b.height<m.zoom_out.rect.y
              and not b.overlaps(m.use.rect) and not b.overlaps(m.search.go.rect)
              and b.y>=m.view.rect.y)
        press(b)
        menu = m.menu.rect
        check('layers menu beside icon '+name,m.menu.visible and m.menu.count==4
              and menu.x+menu.width<b.x and menu.x>=m.view.rect.x
              and not menu.overlaps(m.use.rect) and not menu.overlaps(m.credit.rect)
              and not menu.overlaps(m.details)
              and not menu.overlaps(m.search.input.rect))
        if name=='medium':
            screenshot('layers-menu')
        press(b)
        check('layers button closes menu '+name,not m.menu.visible)
        dispatch(s,'MOUSEMOVE','NOTHING',b.x-8,b.y+5)

    def check_news_edges(pixels,name):
        scale = s.frame.scale
        x = round(panel.rect.x*scale)
        edge = round((panel.rect.x+panel.rect.width)*scale)-1
        y = round(panel.rect.y*scale)
        top = round((panel.rect.y+panel.rect.height)*scale)-1
        background = pixels[top-3,x+4,:3]
        check('square panel corners '+name,all((pixels[row,col,:3]==background).all()
              for row in (y,top) for col in (x,edge)))
        # The framebuffer includes the space behind Blender's header.
        check('news reaches viewport top '+name,(pixels[top:,x:edge+1,:3]==background).all()
              and available.contains(panel.close.x,panel.close.y+panel.close.height))

    before = state()
    initial_images = set(bpy.data.images.keys())
    initial_objects = set(bpy.data.objects.keys())
    data = news.current()
    if args.local:
        s = api.open_area(bpy.context)
        first = time.perf_counter()
        yield from settle(s)
        report['initial_seconds'] = time.perf_counter()-first
        check('tiles in data directory',(folder/'Blosm data/map/tiles.sqlite3').is_file())
        check('news shares map cache directory',(folder/'Blosm data/map/news-v1.cache').is_file()
              and not runtime.storage().exists())
        check_storage()
        m = s.surface
        check('first area opening shows downloaded news',data.feed and m.news.visible)
        screenshot('first-download')
        press(m.news.close)
        check('first panel can be collapsed',not m.news.visible and m.news.button.visible)
        from blosm.geocoding import Nominatim,register_provider,unregister_provider
        alternate = Nominatim()
        alternate.id,alternate.name = 'test_search','Test search'
        register_provider(alternate)
        try:
            alternate.unavailable = lambda prefs,source:'Missing credentials'
            m.layout(s.frame)
            check_search('one usable provider')
            expanded = m.search.input.rect
            dispatch(s,'MOUSEMOVE','NOTHING',expanded.x+10,expanded.y+16)
            check('single provider hover',m.router.hover is m.search.input
                  and m.router.focus is not m.search.input)
            screenshot('search-hint')
            del alternate.unavailable
            m.layout(s.frame)
            check_search('multiple providers',multiple=True)
            check('field gives space to selector',abs(expanded.width-m.search.input.rect.width
                  -m.search.provider.rect.width)<.01)
            press(m.search.input.rect)
            for char in 'Berlin':
                m.handle(InputEvent(char.upper(),'PRESS',text=char))
            press(m.search.provider.rect)
            check('search selector opens',m.search.showing and m.search.popup.visible)
            screenshot('search-services')
            popup = m.search.popup
            for value in ('PRESS','RELEASE'):
                dispatch(s,'LEFTMOUSE',value,popup.rect.x+12,popup.rect.y+popup.row/2)
            check('switching retains query',m.search.service.provider is alternate
                  and m.search.input.value=='Berlin' and not m.search.popup.visible)
            check('geocoder saved beside tiles',(folder/'Blosm data/map/geocoder.txt').read_text()==alternate.id)
        finally:
            unregister_provider(alternate.id)
            m.layout(s.frame)
        check('removing alternate restores field',m.search.input.rect==expanded
              and not m.search.provider.visible and m.search.input.value=='Berlin')
        press(m.search.go.rect)
        yield from settle(s)
        check('local geocoder',len(m.search.rows)==1)
        m.search.pick(0)
        check('selection only centers',m.draft.bounds==read(window.scene.blosm))
        press(m.search.input.rect)
        m.handle(InputEvent('A','PRESS',ctrl=True))
        m.handle(InputEvent('BACK_SPACE','PRESS'))
        check('clear search by keyboard',not m.search.input.value and not m.search.service.text)
        report['initial_requests'] = m.queue.submissions
        s.request_close()
    else:
        data.feed = parse((root/'docs/map_overlay/feed.example.json').read_bytes())
        yield from news_controls(data.feed)
    s = api.open_area(bpy.context)
    m = s.surface
    check('previously collapsed news stays collapsed',not m.news.visible and m.news.button.visible)
    press(m.news.button.rect)
    report['layouts'] = []
    for name,scale in (('wide',.75),('tall',.9),('medium',1.025),('compact',1.25),('hidpi',1.45)):
        # Cover both resizing a live picker and reopening in a narrower view.
        reopen = args.local and name=='compact'
        if reopen:
            s.request_close()
        bpy.context.preferences.view.ui_scale = scale
        if not reopen:
            s.invalidate()
        for _ in range(5):
            yield
        if reopen:
            s = api.open_area(bpy.context)
            m = s.surface
        yield from settle(s)
        if reopen:
            check('docked news does not force a compact popup',m.news.button.visible
                  and not m.news.popup and m.view.rect.width==s.frame.available.width)
            bpy.ops.screen.screenshot(filepath=str(folder/'compact-window.png'))
        if name=='medium':
            s.request_close()
            s = api.open_area(bpy.context)
            m = s.surface
            yield from settle(s)
            selection = m.draft.geometry(m.view)[0]
            canvas = m.view.rect
            check('selection centered beside narrower news column',
                  m.news.rect.width<=.31*s.frame.available.width
                  and selection.x>canvas.x and selection.x+selection.width<canvas.x+canvas.width
                  and abs(selection.x+selection.width/2-canvas.x-canvas.width/2)<.01)
            bpy.ops.screen.screenshot(filepath=str(folder/'news-centered.png'))
        panel = m.news
        check_search(name)
        fit,use = m.fit.rect,m.use.rect
        check('joined selection actions '+name,m.fit.visible and m.use.visible
              and (m.fit.label,m.use.label)==('Zoom to selection','Select visible area')
              and m.fit.corners==(1,0,0,1) and m.use.corners==(0,1,1,0)
              and fit.x==m.view.rect.x+10 and fit.y==use.y and fit.height==use.height
              and fit.x+fit.width==use.x and fit.y+fit.height<m.search.input.rect.y
              and use.x+use.width<m.zoom_in.rect.x
              and all(b.rect.width>=m.measure(b.label)+12 for b in (m.fit,m.use)))
        for dx,action,other in ((-1,m.fit,m.use),(1,m.use,m.fit)):
            dispatch(s,'MOUSEMOVE','NOTHING',use.x+dx,use.y+14)
            check('independent selection hover '+action.key+' '+name,
                  m.router.state(action)=='HOVER' and m.router.state(other)=='NORMAL'
                  and m.cursor=='DEFAULT')
            if name in ('wide','hidpi'):
                screenshot('hint-'+action.key+'-'+name)
        m.pointer_leave()
        if name=='hidpi':
            field = m.search.input.rect
            check('short hint fits beside controls',m.search.hint_rect.x>=m.use.rect.x+m.use.rect.width
                  and m.search.hint_rect.y>=m.use.rect.y)
            dispatch(s,'MOUSEMOVE','NOTHING',field.x+10,field.y+16)
            screenshot('search-hint-hidpi')
            m.pointer_leave()
        report['layouts'].append((name,panel.style,s.frame.scale,s.frame.available.width,s.frame.available.height))
        available = s.frame.available
        left = available.x
        right = left+available.width
        if name in ('wide','tall','medium'):
            check('full-height left column '+name,panel.style=='column' and panel.visible
                  and panel.rect.x==left and panel.rect.x+panel.rect.width==m.view.rect.x
                  and abs(m.view.rect.x+m.view.rect.width-right)<.01
                  and panel.rect.y==available.y and panel.rect.height==available.height
                  and not panel.rect.overlaps(m.details)
                  and panel.rect.x<=panel.close.x<panel.rect.x+16 and not panel.close.overlaps(m.apply.rect))
        else:
            check('compact news on left '+name,not panel.visible and panel.button.visible
                  and left<=panel.button.rect.x<left+16 and not panel.button.rect.overlaps(m.search.input.rect))
        d = m.details
        check('dimensions on bottom left '+name,d and d.x==m.view.rect.x+10
              and d.y==available.y==m.view.rect.y and d.height==m.credit.rect.height
              and m.over_control(d.x+8,d.y)
              and d.width==m.measure(m.details_text)+16)
        ok,cancel = m.apply.rect,m.cancel.rect
        check('actions beside search '+name,m.apply.visible and m.cancel.visible and m.search.visible
              and m.apply.primary and not m.cancel.primary and m.apply.icon=='CHECK'
              and ok.y==cancel.y==m.search.go.rect.y and abs(ok.x+ok.width-cancel.x)<.01
              and m.apply.corners==(1,0,0,1) and m.cancel.corners==(0,1,1,0)
              and m.search.go.rect.x+m.search.go.rect.width<ok.x
              and abs(cancel.x+cancel.width-right+10)<.01
              and not cancel.overlaps(m.zoom_in.rect) and not ok.overlaps(d))
        check('labeled actions '+name,m.apply.label=='OK' and m.cancel.label=='Cancel' and not m.cancel.icon)
        credit = m.credit.rect
        check('attribution on bottom right '+name,not d.overlaps(credit) and not m.copyright
              and abs(credit.x+credit.width-right+10)<.01 and credit.y==d.y
              and credit.height==m.font+10 and m.credit.corners==(0,0,1,1)
              and m.root.hit(credit.x+8,credit.y) is m.credit)
        check('fitted handles clear of panes '+name,all(
              not d.contains(x,y) and not credit.contains(x,y)
              for x,y in m.draft.geometry(m.view)[1].values()))
        plus,minus = m.zoom_in.rect,m.zoom_out.rect
        check('vertical zoom segments '+name,plus.x==minus.x and plus.width==minus.width
              and abs(minus.y+minus.height-plus.y)<.01 and plus.y+plus.height<cancel.y
              and m.zoom_in.corners==(0,0,1,1) and m.zoom_out.corners==(1,1,0,0))
        if args.local:
            with patch.object(m.prefs,'googleMapsApiKey','local-key',create=True):
                m.layout(s.frame)
                check('zoom stays put with selector '+name,(m.zoom_in.rect,m.zoom_out.rect)==(plus,minus))
                check_layers(name)
                if name in ('wide','hidpi'):
                    screenshot('layers-'+name)
            m.layout(s.frame)
            check('zoom stays put without selector '+name,not m.source_button.visible
                  and (m.zoom_in.rect,m.zoom_out.rect)==(plus,minus))
        original = m.draft.bounds,m.view.center,m.view.zoom
        dispatch(s,'WHEELDOWNMOUSE','PRESS',d.x+10,d.y+10)
        dispatch(s,'LEFTMOUSE','PRESS',d.x+10,d.y+10)
        check('arrow over dimensions '+name,m.cursor=='DEFAULT')
        dispatch(s,'MOUSEMOVE','NOTHING',d.x+80,d.y+90)
        dispatch(s,'LEFTMOUSE','RELEASE',d.x+80,d.y+90)
        check('dimensions ignore gestures '+name,original==(m.draft.bounds,m.view.center,m.view.zoom))
        pixels = screenshot(name)
        if name=='wide':
            # Include Blender's composited headers above the map draw handler.
            bpy.ops.screen.screenshot(filepath=str(folder/'news-window.png'))
            for dx,action,other in ((-1,m.apply,m.cancel),(1,m.cancel,m.apply)):
                dispatch(s,'MOUSEMOVE','NOTHING',cancel.x+dx,cancel.y+16)
                check('independent segment hover '+action.key,
                      m.router.state(action)=='HOVER' and m.router.state(other)=='NORMAL' and m.cursor=='DEFAULT')
                screenshot('segment-'+action.key)
        if panel.visible:
            dispatch(s,'MOUSEMOVE','NOTHING',panel.rect.x+30,panel.rect.y+60)
            check('arrow over news '+name,m.cursor=='DEFAULT')
            check_news_cards(panel,name)
            check_news_edges(pixels,name)
        elif name=='compact':
            press(panel.button.rect)
            yield
            check('compact search beside news',panel.popup and m.search.visible
                  and not panel.divider.visible
                  and not panel.button.visible and not panel.rect.overlaps(m.search.input.rect)
                  and not m.search.go.rect.overlaps(m.apply.rect))
            dispatch(s,'MOUSEMOVE','NOTHING',panel.rect.x+30,panel.rect.y+60)
            check('arrow over compact news',m.cursor=='DEFAULT')
            check_news_cards(panel,name)
            check_news_edges(screenshot('compact-search'),name)
            press(panel.close)
            check('collapse restores search row',m.search.visible and panel.button.visible
                  and not panel.button.rect.overlaps(m.search.input.rect))
        if args.local and name=='wide':
            check_tile_colors(m,pixels)
        r = m.view.rect
        m.handle(InputEvent('LEFTMOUSE','PRESS',r.x+42,r.y+95,shift=True))
        check('Shift draws '+name,m.cursor=='CROSSHAIR' and m.draft.action=='new')
        dispatch(s,'MOUSEMOVE','NOTHING',r.x+305,r.y)
        check('draw to bottom edge '+name,m.details.x==d.x and m.details.y==d.y
              and m.details.width==m.measure(m.details_text)+16 and m.draft.bounds!=original[0]
              and m.draft.bounds==read(window.scene.blosm)
              and abs(m.draft.geometry(m.view)[0].y-r.y)<1)
        if name=='wide':
            s.invalidate()
            yield
            screenshot('drag')
        m.escape()
        s.invalidate()
        check('cancel restores draft '+name,read(window.scene.blosm)==m.draft.bounds==original[0])
        if panel.visible:
            check('visible art '+name,any(panel.images.values()))
            r = panel.rect
            old = m.view.zoom
            dispatch(s,'WHEELDOWNMOUSE','PRESS',r.x+28,r.y+28)
            check('scroll stays in news',m.view.zoom==old)
            press(panel.close)
            check('collapse news only '+name,not s.closed and not panel.visible and panel.button.visible
                  and left<=panel.button.rect.x<left+16 and m.view.rect.width==available.width
                  and not panel.button.rect.overlaps(m.search.input.rect)
                  and (m.draft.bounds,m.view.center,m.view.zoom)==original)
            press(panel.button.rect)
            check('reopen on left '+name,panel.visible and panel.rect==r and not panel.button.visible
                  and (m.draft.bounds,m.view.center,m.view.zoom)==original)
            yield from settle(s)
    press(panel.button.rect)
    yield
    check('temporary list on left',panel.popup and not panel.rect.overlaps(m.details)
          and panel.rect.x==left and panel.rect.y==m.details.y+m.details.height+10
          and not panel.rect.overlaps(m.apply.rect) and not panel.rect.overlaps(m.view.rect))
    check('narrow icon actions',not m.apply.label and not m.cancel.label and m.cancel.icon=='CLOSE'
          and abs(m.apply.rect.x+m.apply.rect.width-m.cancel.rect.x)<.01
          and m.apply.rect.width==m.cancel.rect.width==30
          and not (m.search.visible and m.search.go.rect.overlaps(m.apply.rect)))
    check_news_cards(panel,'hidpi')
    check_news_edges(screenshot('compact-news'),'hidpi')
    for action in (m.apply,m.cancel):
        dispatch(s,'MOUSEMOVE','NOTHING',action.rect.x+15,action.rect.y+15)
        check('icon hover '+action.key,m.router.hover is action)
        screenshot('hint-'+action.key)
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
    press(panel.close)
    check('compact close leaves map open',not panel.visible and not s.closed and panel.button.visible
          and m.search.visible)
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
          and not m.over_control(x,y)
          for x,y in m.draft.geometry(m.view)[1].values()))
    screenshot('fit')
    if args.local:
        bpy.context.preferences.view.ui_scale = .9
        yield
        yield
        m.fit_draft()
        yield from settle(s)
        yield from motion_checks(s)
        yield from google_maps(s)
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


def check_resize(s,settings):
    m = s.surface
    r,corners = m.draft.geometry(m.display)
    before = read(settings)
    check('four corner markers',set(corners)=={'nw','ne','sw','se'})
    for name,(x,y) in corners.items():
        dispatch(s,'MOUSEMOVE','NOTHING',x,y)
        check('four-way arrow '+name,m.cursor=='SCROLL_XY')
    x,y = r.x+r.width*.28,r.y+r.height*.33
    for side,i,j,shape,field in (
            ('w',r.x,y,'MOVE_X','west'),('e',r.x+r.width,y,'MOVE_X','east'),
            ('n',x,r.y+r.height,'MOVE_Y','north'),('s',x,r.y,'MOVE_Y','south')):
        dispatch(s,'MOUSEMOVE','NOTHING',i,j)
        check('edge hover '+side,m.cursor==shape)
        dispatch(s,'MOUSEMOVE','NOTHING',m.fit.rect.x+10,m.fit.rect.y+10)
        check('resize to arrow '+side,m.cursor=='DEFAULT')
        dispatch(s,'MOUSEMOVE','NOTHING',i,j)
        dispatch(s,'LEFTMOUSE','PRESS',i,j)
        dispatch(s,'MOUSEMOVE','NOTHING',x,y)
        after = read(settings)
        check('drag one boundary '+side,m.draft.action==side and m.cursor==shape
              and after==m.draft.bounds and after!=before
              and all(getattr(before,k)==getattr(after,k) for k in ('west','south','east','north') if k!=field))
        m.escape()
        check('cancel edge drag '+side,m.cursor is None and read(settings)==before)
    # A captured drag can cross either pane and continue to the map edge.
    grip = m.draft.move_handle(r,m.view.rect)
    for action,(i,j),pane in (
            ('sw',corners['sw'],m.details),('se',corners['se'],m.credit.rect),
            ('s',(x,r.y),m.details),('move',(grip.x+12,grip.y+12),m.credit.rect)):
        dispatch(s,'LEFTMOUSE','PRESS',i,j)
        end_x = pane.x+pane.width/2
        for end_y in (pane.y+pane.height/2,pane.y,pane.y-5):
            dispatch(s,'MOUSEMOVE','NOTHING',end_x,end_y)
            south = m.display.point(end_x,end_y).lat
            if action=='move':
                south += before.south-m.display.point(i,j).lat
            check('drag '+action+' through bottom controls '+str(end_y),m.draft.action==action
                  and read(settings)==m.draft.bounds and abs(m.draft.bounds.south-south)<1e-5)
        m.escape()
        check('cancel bottom drag '+action,read(settings)==before)
    dispatch(s,'MOUSEMOVE','NOTHING',r.x,y)
    m.pointer_leave()
    check('cursor restored on leave',m.cursor is None)
    closed = 'HAND_CLOSED' if bpy.app.version>=(5,3,0) else m.grab_cursor
    dispatch(s,'MOUSEMOVE','NOTHING',r.x,y)
    dispatch(s,'MIDDLEMOUSE','PRESS',r.x,y)
    check('middle button grabs map over edge',m.cursor==closed)
    dispatch(s,'MIDDLEMOUSE','RELEASE',r.x,y)
    check('resize after releasing middle button',m.cursor=='MOVE_X')
    check('no Pan or Draw switch',all(w.key!='mode' for w in m.root.leaves()))
    for label,i,delta in (('inside',x,20),('outside',r.x-25,-20)):
        center = m.view.center
        dispatch(s,'MOUSEMOVE','NOTHING',i,y)
        check('open hand '+label,m.cursor=='HAND')
        dispatch(s,'LEFTMOUSE','PRESS',i,y)
        dispatch(s,'MOUSEMOVE','NOTHING',i+delta,y)
        check('grab '+label,m.cursor==closed and m.panning and m.view.center!=center)
        dispatch(s,'LEFTMOUSE','RELEASE',i+delta,y)
        check('pan preserves bounds '+label,m.cursor=='HAND' and read(settings)==m.draft.bounds==before)
    dispatch(s,'MOUSEMOVE','NOTHING',m.fit.rect.x+10,m.fit.rect.y+10)
    check('arrow over controls',m.cursor=='DEFAULT')
    m.pointer_leave()
    check('release arrow outside map',m.cursor is None)


def live_bounds(settings, original):
    s = api.open_area(bpy.context)
    m = s.surface
    for name,value in (('minLon',2.30),('maxLon',2.36),('minLat',48.84),('maxLat',48.88)):
        setattr(settings,name,value)
        check('panel updates '+name,read(settings)==m.draft.bounds)
    yield from settle(s)
    _,handles = m.draft.geometry(m.display)
    check('distant panel edits brought into view',all(m.view.rect.contains(*p) for p in handles.values()))
    check_resize(s,settings)
    before = read(settings)
    x,y = handles['ne']
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'MOUSEMOVE','NOTHING',x-24,y-25)
    check('four-way arrow during corner drag',m.cursor=='SCROLL_XY')
    check('live resize',read(settings)==m.draft.bounds!=before and settings.minLon==before.west)
    m.escape()
    check('gesture Escape restores only this resize',read(settings)==m.draft.bounds==before)
    m.zoom(-1)
    yield from settle(s)
    zoom = m.view.zoom
    edge,y = m.use.rect.x,m.use.rect.y+14
    for dx in (-2,2):
        dispatch(s,'LEFTMOUSE','PRESS',edge+dx,y)
        dispatch(s,'LEFTMOUSE','RELEASE',edge-dx,y)
        check('release across selection divider '+str(dx),not m.motion
              and m.view.zoom==zoom and read(settings)==before)
    for value in ('PRESS','RELEASE'):
        dispatch(s,'LEFTMOUSE',value,edge-2,y)
    yield from settle(s)
    check('Zoom to selection changes only the view',m.view.zoom==zoom+1
          and read(settings)==m.draft.bounds==before)
    # Leave one pixel less than the full labels need with minimum padding.
    limit = m.fit.rect.x+m.measure(m.fit.label)+m.measure(m.use.label)+23
    with patch.object(m.zoom_in,'rect',SimpleNamespace(x=limit+6,y=m.zoom_in.rect.y)):
        m.layout_selection_actions()
        check('compact selection actions fit',m.fit.visible and m.use.visible
              and (m.fit.label,m.use.label)==('Show selection','Select view')
              and m.use.rect.x+m.use.rect.width<=limit)
    m.layout_selection_actions()
    view = m.view.center,m.view.zoom
    for value in ('PRESS','RELEASE'):
        dispatch(s,'LEFTMOUSE',value,edge+2,y)
    check('Select visible area changes only the bounds',read(settings)==m.draft.bounds!=before
          and (m.view.center,m.view.zoom)==view)
    edge = m.cancel.rect.x
    y = m.cancel.rect.y+16
    for dx in (-2,2):
        dispatch(s,'LEFTMOUSE','PRESS',edge+dx,y)
        dispatch(s,'LEFTMOUSE','RELEASE',edge-dx,y)
        check('release across divider leaves selection open '+str(dx),
              not s.closed and read(settings)==m.draft.bounds)
    click(s,m.cancel)
    yield
    yield
    check('Cancel resets map and panel edits',s.closed and read(settings)==original)

    scale = bpy.context.preferences.view.ui_scale
    bpy.context.preferences.view.ui_scale = 1.85
    for _ in range(5):
        yield
    s = api.open_area(bpy.context)
    settings.maxLon += .001
    check('compact cancel icon',s.surface.cancel.icon=='CLOSE' and not s.surface.cancel.label)
    click(s,s.surface.cancel)
    yield
    yield
    check('X restores original coordinates',s.closed and read(settings)==original)
    bpy.context.preferences.view.ui_scale = scale
    for _ in range(5):
        yield

    s = api.open_area(bpy.context)
    s.surface.use_view()
    r,_ = s.surface.draft.geometry(s.surface.display)
    dispatch(s,'MOUSEMOVE','NOTHING',r.x+r.width*.4,r.y)
    check('edge cursor before Escape',s.surface.cursor=='MOVE_Y')
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='ESC',value=value,x=region.x+region.width//2,y=region.y+region.height//2)
    yield
    yield
    check('Escape closes and restores coordinates and cursor',
          s.closed and read(settings)==original and s.surface.cursor is None)

    s = api.open_area(bpy.context)
    settings.maxLat += .001
    s = api.open_area(bpy.context)
    check('replacement starts at original coordinates',read(settings)==s.surface.draft.bounds==original)
    s.surface.use_view()
    edited = read(settings)
    check('select preserves open selection',bpy.ops.blosm.select_extent()=={'FINISHED'}
          and viewport.current() is s and read(settings)==edited!=original)
    bpy.ops.blosm.close_viewport()
    check('closing the viewport restores original coordinates',s.closed and read(settings)==original)

    s = api.open_area(bpy.context)
    settings.minLat += .0001
    edited = read(settings)
    s.surface.commit()
    check('OK keeps the most recent panel edit',s.closed and read(settings)==edited!=original)
    write(settings,original)

    received = []
    def capture(operator,context):
        received.append((viewport.current(),read(context.scene.blosm),read(addon.blenderApp.app)))
        return {'FINISHED'}
    with patch.object(addon.BLOSM_OT_ImportData,'importOsm',capture):
        point = api.open_point(bpy.context,lambda *_: None)
        settings.maxLon += .0001
        check('Import ignores point picker',bpy.ops.blosm.import_data()=={'FINISHED'}
              and not point.closed and received.pop()==(point,read(settings),read(settings)))
        point.request_close()
        check('point picker preserves panel edits',read(settings)!=original)
        write(settings,original)
        s = api.open_area(bpy.context)
        settings.minLat = settings.maxLat
        check('invalid import stays editable',bpy.ops.blosm.import_data()=={'CANCELLED'}
              and not received and not s.closed)
        settings.minLat = original.south
        s.surface.use_view()
        settings.maxLon += .0002
        latest = read(settings)
        check('import operator',bpy.ops.blosm.import_data('INVOKE_DEFAULT')=={'FINISHED'})
        check('close before capturing latest bounds',s.closed and read(settings)==latest
              and received==[(None,latest,latest)])
    write(settings,original)


def resize_news(s):
    from dataclasses import replace
    m = s.surface
    panel = m.news
    divider = panel.divider
    path = Path(m.prefs.dataDir)/'map'/'news-width.txt'
    original = m.draft.bounds,m.view.center,m.view.zoom
    x,y = m.view.rect.x,panel.rect.y+panel.rect.height/2
    check('docked resize target',divider.visible and m.root.hit(x,y) is divider)
    if args.choice=='restore':
        check('fresh Blender process restores width',panel.rect.width==251)
        # Send two real mouse clicks through the Blender modal operator.
        for _ in range(2):
            click(s,divider)
        for _ in range(5):
            yield
        check('double click restores automatic width',panel.rect.width==min(max(280,20*m.font),
              round(.30*s.frame.available.width)) and path.read_text()=='auto' and not m.capturing)
        yield from settle(s)
        return

    check('thumb remains draggable',panel.maximum and not panel.knob().overlaps(divider.rect))
    k = panel.knob()
    dispatch(s,'LEFTMOUSE','PRESS',k.x+3,k.y+8)
    dispatch(s,'MOUSEMOVE','NOTHING',x+20,k.y-30)
    dispatch(s,'LEFTMOUSE','RELEASE',x+20,k.y-30)
    check('scroll drag crosses divider',panel.offset>0 and m.view.rect.x==x)
    panel.scroll(0)
    dispatch(s,'MOUSEMOVE','NOTHING',x,y)
    check('horizontal resize cursor',m.cursor=='MOVE_X')
    screenshot('news-divider')
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'MOUSEMOVE','NOTHING',x-300,y)
    check('minimum docked width',panel.rect.width==228 and m.router.capture is divider
          and m.cursor=='MOVE_X' and m.view.rect.x==panel.rect.x+228)
    check_news_cards(panel,'resized')
    dispatch(s,'MOUSEMOVE','NOTHING',x+300,y)
    check('maximum docked width',panel.rect.width==max(280,20*m.font) and m.view.rect.width>=440)
    dispatch(s,'MOUSEMOVE','NOTHING',x-40,y)
    m.escape()
    check('Escape rolls back resize',not m.capturing and m.view.rect.x==x and not s.closed)
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'MOUSEMOVE','NOTHING',panel.rect.x+251,y)
    check('live resize before save',panel.rect.width==251 and divider.choice.value=='auto')
    dispatch(s,'LEFTMOUSE','RELEASE',panel.rect.x+251,y)
    check('resize preserves map and selection',not m.capturing and path.read_text()=='251'
          and (m.draft.bounds,m.view.center,m.view.zoom)==original)
    m.layout(replace(s.frame,available=replace(s.frame.available,width=681)))
    check('narrow view reserves map space',panel.rect.width==241 and m.view.rect.width==440
          and path.read_text()=='251')
    m.layout(s.frame)
    check('widening restores preference',panel.rect.width==251)
    panel.toggle()
    check('collapsed column has no resize target',not divider.visible)
    panel.toggle()
    check('reopening keeps manual width',panel.rect.width==251 and divider.visible)
    yield from settle(s)
    screenshot('news-resized')
    yield  # Restore the viewport context after Blender's forced redraw.


def map_choice():
    bpy.context.preferences.view.ui_scale = .75
    for _ in range(4):
        yield
    prefs = surface.preferences()
    prefs.googleMapsApiKey = 'local-key'
    prefs.mapillaryAccessToken = 'local-test'
    surface.preferences = lambda:prefs
    settings = window.scene.blosm
    original = read(settings)
    hybrid = 'google_hybrid'
    choice_file = Path(prefs.dataDir)/'map'/runtime.AREA_SOURCE_FILE
    def saved():
        return runtime.area_choice(prefs).value

    def choose(m,key):
        m.source_menu()
        m.choose(next(i for i,(item,_,_) in enumerate(m.options) if item.id==key))

    if args.choice=='save':
        # A previous interrupted run may have left this isolated fixture halfway through.
        from blosm.viewport_content.width import width_choice
        runtime.area_choice(prefs).save('osm')
        runtime.area_overlay_choice(prefs).save(runtime.NO_OVERLAY)
        width_choice(runtime.data_storage(prefs),runtime.storage).save('auto')
        s = api.open_area(bpy.context)
        m = s.surface
        check('first area uses OSM',m.source.id=='osm')
        choose(m,'mapillary')
        choose(m,hybrid)
        check('remember coverage while Hybrid is selected',not m.overlay and
              runtime.area_overlay_choice(prefs).value=='mapillary')
        check('pending selection is not saved',saved()=='osm')
        yield from settle(s)
        check('loaded map remembered',saved()==hybrid)
        yield from resize_news(s)
        m.use_view()
        check('changed draft before cancel',read(settings)!=original)
        s.request_close()
        check('Cancel restores bounds only',read(settings)==original and saved()==hybrid)
        check('only the source ID is stored',
              choice_file.read_bytes()==hybrid.encode('ascii'))
        s = api.open_area(bpy.context)
        check('same-session restore before requests',s.surface.source.id==hybrid and not s.surface.queue)
        check('new picker restores width',s.surface.news.rect.width==251)
        s.request_close()
        s = api.open_point(bpy.context,lambda *_:None)
        check('point picker stays independent',s.surface.source.id=='osm' and not s.surface.overlay)
        s.request_close()
        s = api.open_area(bpy.context,source='osm')
        check('explicit source wins and restores coverage',s.surface.source.id=='osm' and s.surface.overlay)
        with patch('blosm.mapillary.coverage.credential',return_value=''):
            s.next_poll = 0.
            yield from settle(s)
            check('missing token suspends coverage without clearing the choice',not s.surface.overlay
                  and runtime.area_overlay_choice(prefs).value=='mapillary')
        s.surface.layout(s.frame)
        check('returning token resumes coverage',bool(s.surface.overlay))
        s.request_close()
        check('explicit start does not replace user choice',saved()==hybrid)
        return

    s = api.open_area(bpy.context)
    m = s.surface
    check('fresh Blender process restores Hybrid',m.source.id==hybrid)
    check('restart retains suspended overlay',not m.overlay and
          runtime.area_overlay_choice(prefs).value=='mapillary')
    yield from settle(s)
    check('restored map loads with fresh session',m.source.token and m.tiles.frame)
    yield from resize_news(s)
    with patch.object(surface.Google,'session_request',lambda g:g.get('/tile/v1/viewport')):
        choose(m,'google_satellite')
        yield from settle(s)
    check('failed selection preserves working map',m.source.id==hybrid and saved()==hybrid)
    s.request_close()
    prefs.googleMapsApiKey = ''
    s = api.open_area(bpy.context)
    check('restored OSM fallback resumes coverage after restart',bool(s.surface.overlay))
    choose(s.surface,'mapillary')
    yield from settle(s)
    check('missing key temporarily uses OSM',s.surface.source.id=='osm' and saved()==hybrid)
    s.request_close()
    prefs.googleMapsApiKey = 'replacement-key'
    with patch.object(surface.Google,'request',lambda g,*_:g.session_request()):
        # Valid session and viewport, but all tiles fail image decoding.
        s = api.open_area(bpy.context)
        m = s.surface
        for _ in range(120):
            yield
            if m.source.id=='osm':
                break
        check('unusable restored imagery falls back to OSM',m.source.id=='osm' and m.failed_map.id==hybrid)
        yield from settle(s)
        check('automatic fallback does not overwrite choice',saved()==hybrid)
    s.request_close()
    s = api.open_area(bpy.context)
    check('restored provider retried on next opening',s.surface.source.id==hybrid)
    choose(s.surface,'osm')
    yield from settle(s)
    s.request_close()
    check('deliberate OSM selection persists',saved()=='osm'
          and choice_file.read_bytes()==b'osm')

    custom = Standard()
    custom.id,custom.name = 'test_source','Test map'
    api.register_source(custom)
    try:
        with patch('blosm.map_overlay.storage.atomic',side_effect=PermissionError):
            s = api.open_area(bpy.context)
            choose(s.surface,custom.id)
            yield from settle(s)
            s.request_close()
        s = api.open_area(bpy.context)
        check('read-only config retains session choice',s.surface.source is custom
              and choice_file.read_bytes()==b'osm')
        s.request_close()
        with patch.object(custom,'unavailable',return_value='Missing configuration'):
            s = api.open_area(bpy.context)
            check('unavailable source uses OSM',s.surface.source.id=='osm')
            s.request_close()
    finally:
        api.unregister_source(custom.id)
    s = api.open_area(bpy.context)
    check('unregistered map temporarily uses OSM',s.surface.source.id=='osm'
          and saved()==custom.id)
    s.request_close()


def scenario():
    for value in ('PRESS','RELEASE'):
        window.event_simulate(type='ESC',value=value)
    yield
    if args.coverage:
        yield from mapillary_coverage()
        return
    if args.latency:
        yield from latency()
        return
    if args.choice:
        from blosm.mapillary import coverage
        with patch.object(coverage,'tile_request',side_effect=AssertionError('unexpected network')):
            yield from map_choice()
        return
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
    check('Cancel available for invalid bounds',s.surface.cancel.visible and s.surface.cancel.enabled)
    settings.minLon = b.west
    s.request_close()
    check('preserved original invalid bounds',settings.minLon>b.east)
    settings.minLon = b.west
    yield from live_bounds(settings,b)
    bpy.ops.ed.undo_push(message='Original bounds')
    check('sidebar operator',bpy.ops.blosm.select_extent()=={'FINISHED'})
    s = viewport.current()
    m = s.surface
    for _ in range(5):
        yield
    check('live map',not s.closed and not s.error)
    plus = m.zoom_in.rect
    x,y = plus.x+plus.width/2,plus.y
    zoom,center = m.view.zoom,m.view.center
    dispatch(s,'LEFTMOUSE','PRESS',x,y+2)
    dispatch(s,'LEFTMOUSE','RELEASE',x,y-2)
    check('release across zoom divider does nothing',m.view.zoom==zoom)
    for dy,button,level in ((1,m.zoom_in,zoom+1),(-1,m.zoom_out,zoom)):
        dispatch(s,'MOUSEMOVE','NOTHING',x,y+dy)
        check('zoom segment hover '+button.key,m.router.hover is button)
        for value in ('PRESS','RELEASE'):
            dispatch(s,'LEFTMOUSE',value,x,y+dy)
        yield from settle(s)
        check('centered zoom '+button.key,m.view.zoom==level and m.view.center==center and read(settings)==b)
    m.search.input.set('48.86, 2.35')
    m.search.focus()
    dispatch(s,'RET','PRESS',m.search.input.rect.x+10,m.search.input.rect.y+10)
    check('local latitude, longitude',m.view.zoom==15 and m.draft.bounds==b and not m.queue)
    m.fit_draft()
    area.spaces.active.show_region_ui = True
    for _ in range(4):
        yield
    check('sidebar remains available',s is viewport.current())
    sidebar = next(r for r in area.regions if r.type=='UI')
    sidebar.active_panel_category = 'Blosm'
    m.fit_draft()
    yield from settle(s)
    bpy.ops.screen.screenshot(filepath=str(folder/'panel.png'))
    area.spaces.active.show_region_ui = False
    for _ in range(4):
        yield
    r,_ = m.draft.geometry(m.display)
    x,y = r.x+r.width*.5,r.y+r.height*.5
    dispatch(s,'MOUSEMOVE','NOTHING',x,y)
    check('selection move handle',m.cursor=='SCROLL_XY')
    center = m.view.center
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'MOUSEMOVE','NOTHING',x+32,y+30)
    check('live move updates all fields',read(settings)==m.draft.bounds!=b and m.view.center==center
          and m.draft.action=='move' and m.cursor=='SCROLL_XY')
    dispatch(s,'LEFTMOUSE','RELEASE',x+32,y+30)
    check('moved selection stays synchronized',read(settings)==m.draft.bounds!=b)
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
    check('point mode controls',m.draft is None and not m.apply.visible and m.cancel.visible
          and m.details is None and m.credit.visible
          and m.cancel.icon=='CLOSE' and not m.cancel.label and all(m.cancel.corners))
    r = m.view.rect
    x,y = r.x+r.width*.5,r.y+r.height*.5
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'LEFTMOUSE','RELEASE',x+27,y+30)
    yield
    check('point drag pans',s is viewport.current() and not calls)
    # The former scale bar beside attribution is now usable map space.
    credit = m.credit.rect
    x,y = credit.x-62,credit.y+credit.height/2
    check('point picking beside attribution',r.contains(x,y) and not m.over_control(x,y)
          and credit.y==r.y and m.credit.corners==(0,0,1,1)
          and abs(credit.x+credit.width-r.x-r.width+10)<.01 and m.over_control(credit.x+10,y))
    expected = m.view.point(x,y)
    dispatch(s,'LEFTMOUSE','PRESS',x,y)
    dispatch(s,'LEFTMOUSE','RELEASE',x,y)
    for _ in range(4):
        yield
    check('one close-before-open handoff',s.closed and calls==[(None,expected)] and viewport.current())
    check('unchanged bounds',read(window.scene.blosm)==b)
    s = api.open_area(bpy.context)
    scene = window.scene
    s.surface.use_view()
    window.scene = bpy.data.scenes.new('Other')
    for _ in range(4):
        yield
    check('owner switch',s.closed and read(scene.blosm)==b)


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
