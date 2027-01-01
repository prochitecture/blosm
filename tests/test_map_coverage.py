"""Mapillary display geometry, transient cache and map scheduling, no network."""
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from map_fixture import Session,Transport
from mapillary_test_support import field, vint
from fixture.downloads import Response
from fixture.downloads.preview import Queue
from fixture.map_overlay.sources import maps
from fixture.map_overlay.geo import View, inverse
from fixture.viewport.ui import Rect
from fixture.mapillary.cache import coverage_cache, CoverageCache
from fixture.mapillary.coverage import Coverage, Overlay
from fixture.mapillary.coverage_geometry import CoverageTile, segments

CELL = 14,8803,5373
FRESH = {'Cache-Control':'public, max-age=900','Vary':'Accept-Encoding'}


def packed(*args):
    return b''.join(vint(v) for v in args)


def path(*args):
    return field(2,field(3,2)+field(4,packed(*args)))


def point(x,y,pano=0):
    zig = lambda v: v*2 if v>=0 else -v*2-1
    tags = field(2,packed(0,pano,1,2))
    return field(2,tags+field(3,1)+field(4,packed(9,zig(x),zig(y))))


def layer(name,features):
    attrs = field(3,b'is_pano')+field(3,b'compass_angle')
    values = field(4,field(7,0))+field(4,field(7,1))+field(4,field(5,90))
    return field(3,field(1,name)+features+attrs+values+field(5,512))


SEQUENCE = layer(b'sequence',path(9,0,512,10,1024,0))
IMAGES = layer(b'image',point(128,256)+point(256,128,1)+point(-1,4)+point(128,256))


def decode(data,level=18):
    reader = CoverageTile(data,CELL)
    try:
        return [
            (chunk[0],list(chunk[1])) for chunk in reader.geometry(level,8192) if chunk]
    finally:
        reader.close()


class Geometry(unittest.TestCase):
    def test_normalization_sampling_and_heading(self):
        self.assertEqual(decode(SEQUENCE+IMAGES),[(True,[0,.5,1,.5]),
            (False,[.25,.5,90,0,.5,.25,-2,0])])
        self.assertEqual(decode(layer(b'overview',point(128,256)),4),[])
        self.assertEqual(decode(layer(b'other',point(1,1))),[])

    def test_tracks_only_until_zoom_18(self):
        for level in range(14,18):
            reader = CoverageTile(IMAGES+SEQUENCE,CELL)
            chunks = [item for item in reader.geometry(level,8192) if item]
            self.assertEqual([layer.name for layer in reader.layers],['sequence'])
            self.assertEqual([line for line,_ in chunks],[True])
            reader.close()
        for level in (18,19):
            self.assertEqual([line for line,_ in decode(SEQUENCE+IMAGES,level)],[True,False])

    def test_disconnected_paths_negative_deltas(self):
        data = packed(9,4,0,18,3,2,6,0,9,10,10,10,2,4)
        self.assertEqual(list(segments(data)),[(2,0,0,1),(0,1,3,1),(8,6,9,8)])
        for bad in ((9,0,0,10,2),(10,2,2),(9,2,2,15)):
            with self.assertRaises(ValueError):
                decode(layer(b'sequence',path(*bad)))

    def test_progressive_and_bounded(self):
        stream = CoverageTile(SEQUENCE+layer(b'image',point(1,2)*10000),CELL)
        steps = iter(stream.geometry(18,32))
        self.assertTrue(next(chunk for chunk in steps if chunk)[0])
        self.assertFalse(stream.prepared)
        self.assertGreater(sum(item is None for item in steps),150)
        stream.close()


class Caching(unittest.TestCase):
    def test_age_no_store_limits_and_scope(self):
        cache = CoverageCache(6)
        key = cache.authorize('abc')
        with patch('fixture.mapillary.cache.time',return_value=1000) as now:
            cache.put(key,CELL,Response(200,dict(FRESH,Age='899'),b'abc'))
            self.assertEqual(cache.get(key,CELL),b'abc')
            now.return_value += 2
            self.assertIsNone(cache.get(key,CELL))
            for headers in ({},{'Cache-Control':'no-store, max-age=40'},
                            {'Cache-Control':'no-cache','ETag':'xx'},dict(FRESH,Vary='Cookie')):
                cache.put(key,CELL,Response(200,headers,b'abc'))
                self.assertIsNone(cache.get(key,CELL))
            for i in (0,1):
                cache.put(key,i,Response(200,FRESH,b'abc'))
            cache.get(key,0)
            cache.put(key,2,Response(200,FRESH,b'abc'))
            self.assertEqual(list(cache.entries),[0,2])
            self.assertEqual(cache.size,6)
            new = cache.authorize('xyz')
            cache.put(key,2,Response(200,FRESH,b'abc'))
            self.assertIsNone(cache.get(new,2))
            self.assertEqual(cache.size,0)


class Scheduling(unittest.TestCase):
    def setUp(self):
        self.queue = Queue(factory=Transport,response_limit=Coverage.response_limit)
        self.view = View(Rect(0,0,320,240),inverse(8803.5/16384,5373.5/16384),19)
        self.overlay = Overlay(Session(),self.queue,'example',SimpleNamespace(batch=list),
                               SimpleNamespace(release=lambda:None))
        self.addCleanup(coverage_cache.clear)
        self.addCleanup(self.queue.close)
        self.addCleanup(self.overlay.close)

    def test_scope_and_overzoom(self):
        prefs = SimpleNamespace(mapillaryAccessToken='example')
        self.assertTrue(Coverage.available(maps.default,prefs))
        self.assertFalse(Coverage.available(SimpleNamespace(id='google_roadmap'),prefs))
        o = self.overlay
        o.plan(self.view,False)
        self.assertEqual(list(o.visible),[CELL])
        o.prepare(0)
        self.queue.step()
        transport = self.queue.transport
        request = transport.requests[0]
        self.assertIn('/14/8803/5373?',request.url)
        self.assertTrue(request.decode_gzip and request.metadata)
        transport.results.append((0,Response(200,FRESH,IMAGES+SEQUENCE),None))
        self.queue.step()
        o.prepare(float('inf'))
        self.assertTrue(o.parts[CELL][False] and o.parts[CELL][True])
        self.assertEqual(coverage_cache.get(o.scope,CELL),IMAGES+SEQUENCE)
        for level in (17,16,17,18,19,17):
            self.view.zoom = level
            o.plan(self.view,False)
            o.prepare(float('inf'))
            self.assertEqual(self.queue.submissions,1)
            self.assertTrue(o.parts[CELL][True])
            self.assertEqual(bool(o.parts[CELL][False]),level>=18)
            self.assertEqual(coverage_cache.get(o.scope,CELL),IMAGES+SEQUENCE)

    def test_skip_wide_views_and_start_requests_at_city_scale(self):
        self.assertEqual(Coverage.minimum,12)
        o = self.overlay
        with patch.object(coverage_cache,'get',side_effect=AssertionError('unexpected cache lookup')):
            for level in range(Coverage.minimum):
                self.view.zoom = level
                o.plan(self.view,False)
                self.assertFalse(o.visible or o.loading or o.error)
                self.assertFalse(o.prepare(float('inf')))
                self.queue.step()
                self.assertEqual(self.queue.submissions,0)
        self.view.zoom = Coverage.minimum
        o.plan(self.view,False)
        o.prepare(0)
        self.queue.step()
        self.assertTrue(self.queue.submissions)
        self.assertTrue(all('/12/' in r.url for r in self.queue.transport.requests.values()))
        self.view.zoom = Coverage.minimum-1
        o.plan(self.view,False)
        self.assertFalse(self.queue or o.sent or o.loading)

    def test_zooming_out_drops_decode_and_retains_full_tile(self):
        o = self.overlay
        o.plan(self.view,False)
        o.reply(CELL,Response(200,FRESH,IMAGES+SEQUENCE),None)
        o.prepare(0)
        reader = o.reader
        self.assertTrue(o.loading)
        self.view.zoom = Coverage.minimum-1
        o.plan(self.view,True)
        self.assertTrue(reader.closed)
        self.assertFalse(o.parts or o.pending or o.decoder or o.loading)
        self.assertEqual(coverage_cache.get(o.scope,CELL),IMAGES+SEQUENCE)

    def test_isolate_failed_tile_and_stop_on_denied(self):
        o = self.overlay
        self.view.zoom = 13
        o.plan(self.view,False)
        first,second,*_ = o.visible
        o.reply(first,None,SimpleNamespace(code=404))
        o.reply(second,Response(200,FRESH,SEQUENCE),None)
        o.prepare(float('inf'))
        self.assertIn(second,o.parts)
        self.assertNotIn(first,o.sent)
        self.assertNotIn(first,o.parts)
        o.reply(first,None,SimpleNamespace(code=403))
        self.view.zoom = 12
        o.plan(self.view,False)
        o.prepare(float('inf'))
        self.assertIn('Access denied',o.error)
        self.assertFalse(self.queue)
        self.assertFalse(o.loading)
        o.retry()
        o.prepare(0)
        self.assertTrue(o.loading)
        self.assertEqual(len(o.sent),2)

    def test_drop_stale_and_retry(self):
        o = self.overlay
        o.plan(self.view,False)
        o.prepare(0)
        self.view.zoom = Coverage.minimum-1
        o.plan(self.view,False)
        self.assertFalse(self.queue)
        o.reply(CELL,Response(200,FRESH,IMAGES),None)
        self.assertFalse(o.pending)
        self.view.zoom = Coverage.minimum
        o.plan(self.view,False)
        tile = next(iter(o.visible))
        o.reply(tile,Response(200,FRESH,b'\x1a\xff'),None)
        o.prepare(float('inf'))
        self.assertIn('Invalid tile',o.error)
        self.assertIsNone(coverage_cache.get(o.scope,tile))
        o.retry()
        self.assertFalse(o.error)


if __name__=='__main__':
    unittest.main()
