"""Google 2D tile protocol and lifecycle with no network or credentials."""
import json
from copy import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import time
from types import SimpleNamespace
import unittest
from urllib.parse import parse_qs,urlsplit

from map_fixture import Transport,Session
from fixture.downloads import Response
from fixture.downloads.preview import Queue
from fixture.map_overlay.cache import Cache
from fixture.map_overlay.google import Google,STYLES,cache_deadline,credit_lines,credit_panes
from fixture.map_overlay.geo import View, Zoom
from fixture.map_overlay.tiles import Tiles
from fixture.viewport.ui import Rect


FRESH = {'Cache-Control':'private, max-age=86400, must-revalidate, no-transform',
         'Vary':'Origin, X-Origin, Referer','ETag':'"tile1"'}


class Attribution(unittest.TestCase):
    def test_zoom_keeps_pane_anchors_when_imagery_credits_change(self):
        # A Satellite zoom can go from no notice to imagery credits. Hybrid
        # also shows the outgoing map credit until the last old tile fades.
        data = 'Map data © Test 2026'
        imagery = 'Imagery © Test aerial surveys, national and regional providers'
        hybrid = imagery+' '+data
        frames = ('',imagery,'',data,data+' · '+hybrid,hybrid,hybrid+' · '+data,data)
        for width in (285,410,626,1100):
            details = Rect(10,10,145,22) if width>285 else None
            anchor = Rect(width-100,10,90,22)
            for text in frames:
                with self.subTest(width=width,text=text):
                    link,box,rows = credit_panes(text,anchor,10,details,17,lambda s:6*len(s))
                    self.assertEqual(link,anchor)
                    self.assertIsNotNone(rows)
                    self.assertEqual(' '.join(rows),text)
                    if not text:
                        self.assertIsNone(box)
                        continue
                    self.assertFalse((details and box.overlaps(details)) or box.overlaps(link))
                    corner = (width-10,38) if width<=410 else (anchor.x-6,10)
                    self.assertEqual((box.x+box.width,box.y),corner)

    def test_complete_credits_above_link_on_narrow_map(self):
        anchor = Rect(410,25,90,22)
        details = Rect(30,25,190,28)
        def place(text):
            return credit_panes(text,anchor,30,details,17,lambda s:6*len(s))
        self.assertEqual(place(''),(anchor,None,()))
        self.assertEqual(place('X'*513),(anchor,None,None))
        for n in (1,7,10,16):
            text = ' '.join(['Map data © Test']*n)
            link,box,rows = place(text)
            self.assertEqual(' '.join(rows),text)
            self.assertEqual(box.x+box.width,500)
            self.assertEqual(box.width,6*max(map(len,rows))+16)
            self.assertEqual(box.height,max(22,len(rows)*17))
            self.assertFalse(box.overlaps(details) or link.overlaps(details) or box.overlaps(link))
            self.assertEqual(link,anchor)
            self.assertEqual(box.y,details.y+details.height+6)
        self.assertEqual(len(rows),4)
        self.assertEqual(place(' '.join(['Map data © Test']*20)),(anchor,None,None))

    def test_short_and_empty(self):
        self.assertEqual(credit_lines('',30,len),())
        self.assertEqual(credit_lines('Map data © Test',15,len),('Map data © Test',))

    def test_wrap_whole_words_at_measured_width(self):
        measure = lambda s:len(s)+2*s.count('W')
        text = 'World view © Test'
        rows = credit_lines(text,11,measure)
        self.assertEqual(' '.join(rows),text)
        self.assertTrue(all(measure(row)<=11 for row in rows))

    def test_no_truncated_credits(self):
        self.assertIsNone(credit_lines('one two three',5,len))
        self.assertIsNone(credit_lines('W'*513,1000,len))
        self.assertEqual(credit_lines('a'*512+' b',1000,len),('a'*512,'b'))


class TileFreshness(unittest.TestCase):
    def test_explicit_lifetime_and_age(self):
        headers = {'Cache-Control':'private, max-age=60, must-revalidate, no-transform',
                   'Vary':'Origin, X-Origin, Referer','Date':'Thu, 01 Jan 1970 00:01:40 GMT',
                   'Expires':'Thu, 01 Jan 1970 00:01:40 GMT'}
        self.assertEqual(cache_deadline(headers,110),160)
        self.assertEqual(cache_deadline(dict(headers,Age='20'),110),150)
        self.assertIsNone(cache_deadline(dict(headers,Age='60'),110))
        self.assertEqual(cache_deadline({'Expires':headers['Expires']},90),100)

    def test_revalidate_or_discard(self):
        self.assertIsNone(cache_deadline({},100))
        for control in ('no-cache, max-age=60','max-age=0','max-age=60foo','max-age=1, max-age=2'):
            h = {'Cache-Control':control}
            self.assertIsNone(cache_deadline(h,100))
            self.assertLessEqual(cache_deadline(dict(h,ETag='"abc"'),100),100)
        h = {'Cache-Control':'private, max-age=60','ETag':'"abc"'}
        self.assertIsNone(cache_deadline({**h,'Cache-Control':'no-store, max-age=60'},100))
        for vary in ('*','Cookie','Origin, Accept'):
            self.assertIsNone(cache_deadline(dict(h,Vary=vary),100))


class GoogleMaps(unittest.TestCase):
    def setUp(self):
        self.prefs = SimpleNamespace(googleMapsApiKey='test+key')
        self.source = Google('Hybrid',self.prefs.googleMapsApiKey)
        self.queue = Queue(factory=Transport)
        self.addCleanup(self.queue.close)
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.tiles = Tiles(Session(),self.queue,Cache(Path(directory.name)),
                           lambda *_:SimpleNamespace(release=lambda:None))
        self.addCleanup(self.tiles.close)
        self.view = View(Rect(0,0,256,256),zoom=0)
        self.tiles.plan(self.view,self.source,'',self.prefs)
        self.session = dict(session='fake/token',expiry=str(int(time.time())+600),
                            tileWidth=256,tileHeight=256)

    def send(self):
        self.tiles.prepare(True,1)
        self.queue.step()
        return next(iter(self.queue.active.values())).request

    def reply(self,data=None,error=None,headers=None):
        body = json.dumps(data).encode()
        self.queue.transport.results.append((0,Response(200,headers or {},body),error))
        self.queue.step()

    def pan(self,x,*,credit=True):
        # A one-tile viewport translated by whole cells at a fixed zoom.
        self.view.zoom = 8
        self.view.center = ((x+.5)/256,.5/256)
        self.tiles.plan(self.view,self.source,'',self.prefs,panning=True)
        self.tiles.compose(self.view)
        if credit:
            self.source.accept_viewport(dict(copyright='Test'),self.source.target)
        return next(iter(self.tiles.visible))

    def revisit(self,headers=FRESH):
        self.source.accept_session(self.session)
        key = self.pan(0)
        self.tiles.decode(key,b'first',headers)
        ref = self.tiles.textures[key]
        self.pan(1)
        self.assertNotIn(key,self.tiles.textures)
        self.pan(0)
        self.assertFalse(self.tiles.frame)
        return key,ref

    def test_return_requires_viewport_then_reuses_texture_without_upload(self):
        t = self.tiles
        key,ref = self.revisit()
        self.pan(1)
        self.pan(0,credit=False)
        self.assertEqual(urlsplit(self.send().url).path,'/tile/v1/viewport')
        self.assertNotIn(key,t.textures)
        self.reply(dict(copyright='New credit'))
        self.assertTrue(t.prepare(True,1))
        t.compose(self.view)
        self.assertIs(t.textures[key],ref)
        self.assertEqual(t.frame,[(key,t.visible[key],1.)])
        self.assertEqual(self.source.credit,'New credit')
        self.assertEqual(self.queue.submissions,1)
        self.assertFalse(self.queue)
        self.assertFalse(t.cache.db.execute('SELECT 1 FROM tiles').fetchall())

    def test_return_to_active_viewport_does_not_wait_for_unrelated_reply(self):
        self.source.accept_session(self.session)
        t = self.tiles
        key = self.pan(0)
        t.decode(key,b'first',FRESH)
        self.pan(1,credit=False)
        self.send()
        self.assertTrue(self.source.pending)
        self.pan(0,credit=False)
        t.prepare(True,1)
        t.compose(self.view)
        self.assertIn(key,t.textures)
        self.assertEqual(self.queue.submissions,1)
        self.reply(dict(copyright='Other viewport'))
        self.assertEqual(self.source.credit,'Test')
        self.assertEqual(self.source.coverage,self.source.target)

    def visit(self,x,headers=FRESH):
        key = self.pan(x,credit=False)
        self.assertEqual(urlsplit(self.send().url).path,'/tile/v1/viewport')
        self.reply(dict(copyright='Area '+str(x),maxZoomRects=[
            dict(maxZoom=8,west=-180+x*360/256,east=-180+(x+1)*360/256,south=-90,north=90)]),
            headers=headers)
        return key

    def test_exact_return_restores_credit_coverage_and_texture_without_request(self):
        self.source.accept_session(self.session)
        t = self.tiles
        key = self.visit(0)
        t.decode(key,b'first',FRESH)
        ref = t.textures[key]
        self.visit(1)
        self.assertFalse(self.source.covers(8,0,0))
        self.pan(0,credit=False)
        t.prepare(True,1)
        self.assertEqual(self.source.credit,'Area 0')
        self.assertTrue(self.source.covers(8,0,0))
        self.assertFalse(self.source.covers(8,1,0))
        self.assertIs(t.textures[key],ref)
        self.assertFalse(self.queue)
        self.assertEqual(self.queue.submissions,2)
        # A wider grid at the same zoom must not inherit the smaller one's coverage.
        self.view.rect = Rect(0,0,768,256)
        t.plan(self.view,self.source,'',self.prefs)
        self.assertEqual(urlsplit(self.send().url).path,'/tile/v1/viewport')

    def test_viewport_requires_own_freshness(self):
        self.source.accept_session(self.session)
        for headers in ({},dict(FRESH,Age='86400'),dict(FRESH,Vary='*'),
                        {**FRESH,'Cache-Control':'no-store, max-age=60'},
                        {**FRESH,'Cache-Control':'no-cache, max-age=60'}):
            with self.subTest(headers=headers):
                self.visit(0,headers)
                self.visit(1,{})
                self.assertFalse(self.source.viewports)
                self.visit(0,{})
                self.pan(2)

    def test_viewport_expiry_eviction_and_cleanup(self):
        from unittest.mock import patch
        self.source.accept_session(self.session)
        with patch('fixture.map_overlay.google.time',return_value=time.time()-60):
            self.visit(0,{'Cache-Control':'max-age=10'})
        self.visit(1)
        self.visit(0)  # expired, fetch again
        for x in range(2,18):
            self.visit(x)
        self.assertEqual(len(self.source.viewports),16)
        self.visit(1)  # evicted
        self.tiles.retry()
        self.assertFalse(self.source.viewports)
        self.source.accept_session(self.session)
        self.visit(0)
        self.tiles.prepare(False,1)
        self.assertFalse(self.source.viewports)
        self.source.accept_session(self.session)
        self.visit(1)
        self.tiles.close()
        self.assertFalse(self.source.viewports)

    def test_viewport_bounds_and_new_session(self):
        g = self.source
        g.accept_session(self.session)
        g.max_regions = 2
        for x in range(3):
            self.visit(x)
        self.assertEqual(len(g.viewports),2)
        self.assertNotIn((8,0,0,0,0),g.viewports)
        g.accept_session(dict(self.session,session='replacement'))
        self.assertFalse(g.viewports or g.regions or g.coverage or g.credit)
        self.assertEqual(urlsplit(self.send().url).path,'/tile/v1/viewport')

    def test_304_refresh_reuses_gpu_only(self):
        t = self.tiles
        key,ref = self.revisit({**FRESH,'Cache-Control':'no-cache'})
        self.assertEqual(self.send().headers['If-None-Match'],'"tile1"')
        self.assertFalse(t.textures)
        self.queue.transport.results.append((0,Response(304,{'Cache-Control':'max-age=60'},b''),None))
        self.queue.step()
        t.prepare(True,1)
        self.assertIs(t.textures[key],ref)
        self.pan(1)
        self.pan(0)
        t.prepare(True,1)
        self.assertIs(t.textures[key],ref)
        self.assertFalse(self.queue)
        self.assertFalse(t.cache.db.execute('SELECT 1 FROM tiles').fetchall())

    def test_expired_tile_changed_on_server(self):
        released = []
        t = self.tiles
        t.upload = lambda body,_:SimpleNamespace(release=lambda:released.append(body))
        key,ref = self.revisit(dict(FRESH,Age='86400'))
        self.assertEqual(self.send().headers['If-None-Match'],'"tile1"')
        self.queue.transport.results.append((0,Response(200,dict(FRESH,ETag='"tile2"'),b'next'),None))
        self.queue.step()
        t.prepare(True,1)
        self.assertIsNot(t.textures[key],ref)
        self.assertEqual(released,[b'first'])
        self.assertEqual(t.reuse[key][1]['ETag'],'"tile2"')

    def test_no_store_drops_texture(self):
        self.revisit({**FRESH,'Cache-Control':'no-store'})
        self.assertFalse(self.tiles.idle or self.tiles.reuse)
        self.assertNotIn('If-None-Match',self.send().headers)

    def test_stale_tile_hidden_on_error_or_changed_coverage(self):
        key,_ = self.revisit({**FRESH,'Cache-Control':'max-age=0, must-revalidate'})
        self.send()
        self.reply(error=TimeoutError())
        self.tiles.prepare(True,1)
        self.assertIn(key,self.tiles.failed)
        self.assertFalse(self.tiles.textures)
        self.pan(1)
        self.pan(0)
        self.source.regions = [(8,1.,1.,2.,2.)]
        self.tiles.prepare(True,1)
        self.assertFalse(self.tiles.failed)
        self.assertFalse(self.tiles.textures or self.queue)

    def test_session_boundaries_clear_idle_and_active_textures(self):
        t = self.tiles
        for reason in ('offline','expiry','retry','style','key'):
            with self.subTest(reason=reason):
                self.source.accept_session(self.session)
                t.decode(self.pan(0),b'first',FRESH)
                t.decode(self.pan(1),b'second',FRESH)
                self.assertTrue(t.idle and t.textures)
                if reason=='offline':
                    t.prepare(False,1)
                elif reason=='expiry':
                    self.source.expiry = time.time()+10
                    self.assertEqual(self.send().method,'POST')
                    self.reply(self.session)
                elif reason=='retry':
                    t.retry()
                else:
                    self.source = Google('Satellite',self.prefs.googleMapsApiKey if reason=='style' else 'new')
                    t.plan(self.view,self.source,'',self.prefs)
                self.assertFalse(t.textures or t.idle or t.reuse or self.queue)

    def test_key_change_discards_pending_downloads_for_identical_grid(self):
        self.source.accept_session(self.session)
        self.source.accept_viewport(dict(copyright='Test'),self.source.target)
        self.send()
        self.reply()
        self.assertTrue(self.tiles.ready)
        other = Google('Hybrid','new-key')
        self.tiles.plan(self.view,other,'',self.prefs)
        self.assertFalse(self.tiles.ready or self.tiles.sent)

    def test_shared_budget_lru_and_close(self):
        self.source.accept_session(self.session)
        t = self.tiles
        live = set()
        def upload(body,size):
            live.add(body)
            self.assertLessEqual(len(live)*size**2*4,48<<20)
            return SimpleNamespace(release=lambda:live.remove(body))
        t.upload = upload
        for x in range(192):
            t.decode(self.pan(x),x,FRESH)
        self.assertEqual(t.capacity,len(live))
        self.pan(0)
        t.prepare(True,1)
        t.decode(self.pan(192),192,FRESH)
        self.assertEqual(live,set(range(193))-{1})
        self.assertEqual(len(t.idle)+len(t.textures),192)
        self.assertEqual(len(t.reuse),192)
        t.close()
        self.assertFalse(live or t.reuse or t.idle or t.textures)

    def test_zoom_uses_one_complete_notice_for_nested_providers(self):
        # New York zooms 19, 20 and 21 drop a middle provider, then the first.
        for suffix in ('',' Map data ©2026 Test'):
            a,b,c = ('Imagery ©2026 '+names+suffix for names in (
                'Aerial, Regional Surveys, Example US, Inc.',
                'Aerial, Example US, Inc.', 'Example US, Inc.'))
            for old,new,full in ((a,b,a),(b,a,a),(b,c,b),(c,b,b),(a,a,a),('',a,a),(a,'',a)):
                self.tiles.outgoing = {1:old,2:old}
                self.source.credit = new
                self.assertEqual(self.tiles.visible_credit,full)
                self.tiles.outgoing.clear()
                self.assertEqual(self.tiles.visible_credit,new)

    def test_zoom_keeps_independent_credits_intact(self):
        original = 'Imagery ©2026 Example US, Inc. Map data ©2026 Test'
        for other in ('Imagery ©2026 Example US', 'Imagery ©2025 Example US, Inc.',
                      'Map data ©2026 Example US, Inc.', 'Map data ©2025 Test',
                      'Imagery ©2026 Other Map data ©2026 Test', 'Example US, Inc.'):
            self.tiles.outgoing = {1:original,2:original}
            self.source.credit = other
            self.assertEqual(self.tiles.visible_credit,original+' · '+other)

    def test_rapid_zoom_keeps_only_the_full_notices_still_needed(self):
        data = 'Map data ©2026 Test'
        first = 'Imagery ©2026 North, South '+data
        last = 'Imagery ©2026 West '+data
        self.tiles.outgoing = {1:data,2:first,3:'Imagery ©2026 South',4:first}
        self.source.credit = last
        self.assertEqual(self.tiles.visible_credit,first+' · '+last)
        del self.tiles.outgoing[2],self.tiles.outgoing[4]
        self.assertEqual(self.tiles.visible_credit,'Imagery ©2026 South · '+last)
        del self.tiles.outgoing[3]
        self.assertEqual(self.tiles.visible_credit,last)

    def test_delayed_zoom_keeps_old_pixels_through_last_fade(self):
        t = self.tiles
        self.source.accept_session(self.session)
        self.source.accept_viewport(dict(copyright='Old map'),self.source.target)
        parent = next(iter(t.visible))
        t.decode(parent,b'old',{})
        t.advance(.2)
        start = copy(self.view)
        self.view.zoom = 1
        motion = Zoom(start,self.view)
        t.plan(self.view,self.source,'',self.prefs,motion=motion)
        t.compose(start,motion)
        motion.advance(.3)
        t.compose(self.view)
        self.assertIn(parent,t.textures)
        self.source.accept_viewport(dict(copyright='New map'),self.source.target)
        # A replan after animation must not discard the only coverage either.
        t.plan(self.view,self.source,'',self.prefs,panning=True)
        for key in t.visible:
            t.decode(key,b'new',{})
            t.advance(.09)
            t.compose(self.view)
            self.assertIn(parent,t.textures)
            self.assertTrue(any(k==parent and a==1 for k,r,a in t.frame))
            self.assertEqual(t.visible_credit,'Old map · New map')
        t.advance(.2)
        t.compose(self.view)
        self.assertEqual(t.transient,t.visible.keys())
        self.assertEqual(t.visible_credit,'New map')

    def test_delayed_zoom_out_keeps_children_behind_fading_parent(self):
        t = self.tiles
        self.source.accept_session(self.session)
        self.source.accept_viewport(dict(copyright='Test'),self.source.target)
        start = copy(self.view)
        start.zoom = 1
        t.plan(start,self.source,'',self.prefs)
        for key in t.visible:
            t.decode(key,b'child',{})
        t.advance(.2)
        t.plan(self.view,self.source,'',self.prefs,motion=Zoom(start,self.view))
        t.compose(self.view)
        self.assertEqual(len(t.frame),4)
        t.decode(next(iter(t.visible)),b'parent',{})
        t.advance(.09)
        t.compose(self.view)
        self.assertEqual([a for k,r,a in t.frame],[1.,1.,1.,1.,.5])
        t.advance(.2)
        t.compose(self.view)
        self.assertEqual(len(t.textures),1)

    def test_styles(self):
        for style in STYLES:
            source = Google(style,self.prefs.googleMapsApiKey)
            request = source.session_request()
            self.assertEqual(request.method,'POST')
            self.assertEqual(request.headers['Content-Type'],'application/json')
            self.assertEqual(parse_qs(urlsplit(request.url).query),{'key':['test+key']})
            self.assertEqual(urlsplit(request.url).path,'/v1/createSession')
            data = json.loads(request.body)
            self.assertEqual(data['mapType'],'roadmap' if style=='Roadmap' else 'satellite')
            self.assertEqual(data.get('layerTypes'),['layerRoadmap'] if style=='Hybrid' else None)
            self.assertFalse(data.get('overlay',False))

    def test_session_viewport_and_tile(self):
        self.assertEqual(self.send().method,'POST')
        self.reply(self.session)
        url = urlsplit(self.send().url)
        self.assertEqual(url.path,'/tile/v1/viewport')
        params = parse_qs(url.query)
        self.assertEqual(params['zoom'],['0'])
        self.assertEqual(params['session'],['fake/token'])
        self.assertLess(float(params['east'][0]),180)
        self.assertGreater(float(params['north'][0]),85)
        self.reply(dict(copyright='Map data © Test',maxZoomRects=[
            dict(maxZoom=15,north=90,south=-90,west=-180,east=180)]))
        url = urlsplit(self.send().url)
        self.assertEqual(url.path,'/v1/2dtiles/0/0/0')
        self.assertEqual(parse_qs(url.query),{'key':['test+key'],'session':['fake/token']})
        self.assertNotIn('fake/token',repr(self.tiles.visible))
        self.assertNotIn('test+key',repr(self.tiles.visible))
        self.reply()
        self.tiles.prepare(True,1)
        self.assertEqual(self.tiles.transient,self.tiles.visible.keys())
        self.assertFalse(self.tiles.cache.db.execute('SELECT 1 FROM tiles').fetchall())
        self.source.expiry = time.time()
        self.assertEqual(self.send().method,'POST')

    def test_no_access_and_retry(self):
        self.tiles.prepare(False,1)
        self.assertFalse(self.queue)
        self.send()
        self.reply(error=SimpleNamespace(code=403))
        self.assertIn('denied',self.source.error)
        self.tiles.prepare(True,1)
        self.assertFalse(self.queue)
        self.tiles.retry()
        self.send()
        self.reply(dict(self.session,tileWidth=512))
        self.assertIn('session',self.source.error)
        self.assertFalse(self.source.token)

    def test_satellite_explicit_empty_copyright_with_coverage(self):
        self.source = g = Google('Satellite',self.prefs.googleMapsApiKey)
        self.tiles.plan(self.view,g,'',self.prefs)
        self.send()
        self.reply(self.session)
        self.send()
        self.reply(dict(copyright='',maxZoomRects=[
            dict(maxZoom=21,west=-180,east=180,south=-90,north=90)]),headers=FRESH)
        self.assertFalse(g.error)
        self.assertEqual(g.coverage,g.target)
        self.assertEqual(urlsplit(self.send().url).path,'/v1/2dtiles/0/0/0')
        g.accept_viewport(dict(copyright='Another provider'),(1,0,0,0,0))
        self.assertTrue(g.restore_viewport())
        self.assertEqual(g.credit,'')
        self.assertEqual(g.coverage,g.target)

    def test_empty_credit_requires_explicit_satellite_coverage(self):
        rects = [dict(maxZoom=21,west=-180,east=180,south=-90,north=90)]
        for style in STYLES:
            g = Google(style,self.prefs.googleMapsApiKey)
            g.accept_session(self.session)
            for data in (dict(maxZoomRects=rects),dict(copyright=None,maxZoomRects=rects),
                         dict(copyright=' ',maxZoomRects=rects),dict(copyright='',maxZoomRects=[]),
                         dict(copyright='',maxZoomRects=[dict(maxZoom=21)]),
                         dict(copyright='',maxZoomRects=[dict(rects[0],south=91)])):
                with self.assertRaises((ValueError,KeyError)):
                    g.accept_viewport(data,self.source.target)
            if style!='Satellite':
                with self.assertRaises(ValueError):
                    g.accept_viewport(dict(copyright='',maxZoomRects=rects),self.source.target)
            self.assertIsNone(g.coverage)

    def test_satellite_attribution_formatting(self):
        self.source = Google('Satellite',self.prefs.googleMapsApiKey)
        self.tiles.plan(self.view,self.source,'',self.prefs)
        self.send()
        self.reply(self.session)
        self.send()
        self.reply(dict(copyright='Imagery\u202f©2026\u200e\nProvider A,\xa0Provider B',
                        maxZoomRects=[dict(maxZoom='21',west=-180,east=180,south=-90,north=90)]))
        self.assertEqual(self.source.credit,'Imagery ©2026 Provider A, Provider B')
        self.assertEqual(urlsplit(self.send().url).path,'/v1/2dtiles/0/0/0')

    def test_bad_metadata_blocks_only_failed_grid(self):
        self.source.accept_session(self.session)
        self.pan(1,credit=False)
        self.send()
        self.reply(dict(copyright='Test',maxZoomRects=[dict(maxZoom=20)]))
        self.assertIn('viewport',self.source.error)
        self.tiles.prepare(True,1)
        self.assertFalse(self.queue)
        self.assertFalse(self.source.coverage or self.source.viewports)
        self.pan(2,credit=False)
        self.assertEqual(urlsplit(self.send().url).path,'/tile/v1/viewport')
        self.reply(dict(copyright='Test'))
        self.assertEqual(self.source.coverage,self.source.target)
        self.assertFalse(self.source.error)

    def test_unsafe_credit_still_rejected(self):
        self.source.accept_session(self.session)
        for credit in ('\u200e\n','Provider\x00name',self.source.key,self.source.token):
            with self.assertRaises(ValueError):
                self.source.accept_viewport(dict(copyright=credit),self.source.target)
        self.assertFalse(self.source.credit)

    def test_local_zoom_limit_follows_pan_and_cached_viewport(self):
        g = self.source
        g.accept_session(self.session)
        world = dict(maxZoom=8,west=-180,east=180,south=-90,north=90)
        data = dict(copyright='Test',maxZoomRects=[world,dict(world,west=0,maxZoom=10)])
        self.pan(127,credit=False)
        g.accept_viewport(data,g.target,FRESH)
        west = copy(self.view)
        west.zoom = 9
        self.assertFalse(g.allows_zoom(west))
        self.pan(128,credit=False)
        east = copy(self.view)
        east.zoom = 9
        self.assertTrue(g.allows_zoom(east))  # Old grid cannot constrain a new area.
        g.accept_viewport(data,g.target,FRESH)
        self.assertTrue(g.allows_zoom(east))
        east.zoom = 11
        self.assertFalse(g.allows_zoom(east))
        self.pan(127,credit=False)
        self.assertTrue(g.restore_viewport())
        self.assertFalse(g.allows_zoom(west))

    def test_zoom_limit_at_coverage_boundary(self):
        g = self.source
        g.accept_session(self.session)
        self.view.zoom = 9
        self.view.center = (.5,.5)
        self.tiles.plan(self.view,g,'',self.prefs)
        world = dict(maxZoom=8,west=-180,east=180,south=-90,north=90)
        g.accept_viewport(dict(copyright='Test',maxZoomRects=[
            dict(world,west=0,maxZoom=10),world]),g.target,FRESH)
        self.assertEqual(g.limited_to,8)
        self.assertFalse(g.error)
        self.assertIsNone(g.coverage)
        self.assertFalse(g.viewports)
        self.tiles.prepare(True,1)
        self.assertFalse(self.queue)

    def test_stale_credit_and_zoom_limits(self):
        self.send()
        self.reply(self.session)
        self.send()
        self.view.zoom = 2
        self.tiles.plan(self.view,self.source,'',self.prefs)
        self.reply(dict(copyright='old'))
        self.assertFalse(self.source.credit)
        self.send()
        self.reply(dict(copyright='new',maxZoomRects=[
            dict(maxZoom=1,west=-180,east=180,south=-90,north=90)]))
        self.tiles.prepare(True,1)
        self.assertFalse(self.queue)
        self.assertFalse(self.source.error)
        self.assertEqual(self.source.limited_to,1)
        self.view.zoom = 1
        self.tiles.plan(self.view,self.source,'',self.prefs)
        self.assertIsNone(self.source.limited_to)
        self.send()
        self.reply(dict(copyright=''))
        self.assertTrue(self.source.error)
        self.assertFalse(self.source.credit)

    def test_cancelled_session(self):
        self.send()
        done = next(iter(self.queue.active.values())).done
        self.source.stop(self.queue)
        done(Response(200,{},json.dumps(self.session).encode()),None)
        self.assertFalse(self.source.token)
        self.assertFalse(self.queue)


if __name__=='__main__':
    unittest.main()
