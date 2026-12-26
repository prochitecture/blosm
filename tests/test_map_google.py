"""Google 2D tile protocol and lifecycle with no network or credentials."""
import json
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
from fixture.map_overlay.google import Google,STYLES
from fixture.map_overlay.geo import View
from fixture.map_overlay.tiles import Tiles
from fixture.viewport.ui import Rect


class GoogleMaps(unittest.TestCase):
    def setUp(self):
        self.prefs = SimpleNamespace(googleMapsApiKey='test+key')
        self.source = Google('Hybrid',self.prefs.googleMapsApiKey)
        self.source.confirmed = True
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

    def reply(self,data=None,error=None):
        body = json.dumps(data).encode()
        self.queue.transport.results.append((0,Response(200,{},body),error))
        self.queue.step()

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
        self.source.confirmed = False
        self.tiles.prepare(True,1)
        self.assertFalse(self.queue)
        self.source.confirmed = True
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
        self.assertTrue(self.source.error)
        self.assertFalse(self.source.token)

    def test_stale_credit_and_zoom_limits(self):
        self.send()
        self.reply(self.session)
        self.send()
        self.view.zoom = 2
        self.tiles.plan(self.view,self.source,'',self.prefs)
        self.reply(dict(copyright='old'))
        self.assertFalse(self.source.credit)
        self.send()
        self.reply(dict(copyright='new',maxZoomRects=[dict(maxZoom=1)]))
        self.tiles.prepare(True,1)
        self.assertFalse(self.queue)
        self.assertIn('Zoom out',self.source.error)
        self.view.zoom = 1
        self.tiles.plan(self.view,self.source,'',self.prefs)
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
