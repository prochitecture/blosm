"""Deterministic map animation and delayed raster tests, without Blender or HTTP."""
from copy import copy
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from map_fixture import Session, Transport
from fixture.downloads import Response
from fixture.downloads.preview import Queue
from fixture.map_overlay.geo import GeoPoint, View, Zoom
from fixture.map_overlay.area import Draft
from fixture.map_overlay.sources import Standard
from fixture.map_overlay.tiles import Tiles
from fixture.map_overlay.cache import Cache
from fixture.viewport.ui import Rect


class Projection(unittest.TestCase):
    def test_wheel_and_reversal(self):
        view = View(Rect(210,98,780,560),GeoPoint(40,-74),14)
        draft = Draft(None)
        draft.use_view(view)
        bounds = draft.bounds
        for dest,anchor in ((17,(310,250)),(13,(610,309)),(15,(580,390))):
            point = view.point(*anchor)
            goal = copy(view)
            goal.zoom_at(*anchor,dest)
            move = Zoom(view,goal)
            self.assertEqual(move.display.center,view.center)
            for _ in range(5):
                self.assertFalse(move.advance(.016))
                frame = move.display
                x,y = frame.screen(point)
                self.assertAlmostEqual(x,anchor[0],places=6)
                self.assertAlmostEqual(y,anchor[1],places=6)
                self.assertNotEqual(frame.zoom,dest)
                box,_ = draft.geometry(frame)
                self.assertAlmostEqual(frame.point(box.x,box.y).lon,bounds.west)
                for key in goal.cells():
                    tile = frame.tile_rect(*key)
                    right = frame.tile_rect(key[0],key[1]+1,key[2])
                    self.assertAlmostEqual(tile.x+tile.width,right.x,places=6)
            view = move.display
        self.assertTrue(move.advance(.25))
        self.assertEqual(move.display.zoom,goal.zoom)
        self.assertEqual(move.display.center,goal.center)
        self.assertEqual(move.display.cells(),goal.cells())

    def test_pan_mid_zoom(self):
        view = View(Rect(100,50,600,400),zoom=8)
        end = copy(view)
        end.wheel(250,300,1)
        move = Zoom(view,end)
        move.advance(.06)
        p = move.display.point(250,300)
        move.pan(33,-17)
        for dt in (0,.05,.2):
            move.advance(dt)
            x,y = move.display.screen(p)
            self.assertAlmostEqual(x,283)
            self.assertAlmostEqual(y,283)


class Rendering(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.q = Queue(factory=Transport)
        self.addCleanup(self.q.close)
        self.tiles = Tiles(Session(),self.q,Cache(Path(directory.name)),
                           lambda *_:SimpleNamespace(release=lambda:None))
        self.addCleanup(self.tiles.close)
        self.source = Standard()
        self.v = View(Rect(10,30,256,256),GeoPoint(0,0),0)
        self.plan()

    def plan(self,layer='',panning=False):
        self.tiles.plan(self.v,self.source,layer,None,panning=panning)
        self.tiles.compose(self.v)

    def upload(self,headers=None):
        for key in list(self.tiles.visible):
            if key not in self.tiles.textures:
                self.tiles.decode(key,b'image',headers)
        self.tiles.advance(.2)
        self.tiles.compose(self.v)

    def test_parent_fade_and_children(self):
        t = self.tiles
        self.upload()
        parent = next(iter(t.visible))
        self.v.wheel(138,158,1)
        self.plan()
        self.assertEqual(t.frame,[(parent,Rect(-118,-98,512,512),1.)])
        self.assertFalse(self.q)
        t.prepare(True,1)
        self.q.step()
        # Leave three children outstanding. The parent stays visible under them.
        self.assertEqual(self.q.submissions,4)
        self.q.transport.results.append((2,Response(200,{},b'image'),None))
        self.q.step()
        t.prepare(True,1)
        t.advance(t.fade_seconds*.5)
        t.compose(self.v)
        self.assertEqual([a for _,_,a in t.frame],[1.,.5])
        self.assertEqual(t.frame[0][0],parent)
        self.upload()
        self.assertEqual(len(t.frame),4)
        self.assertTrue(all(k[-3]==1 and a==1 for k,r,a in t.frame))
        self.assertFalse(t.fades)
        t.release(parent)
        self.v.wheel(138,158,-1)
        self.plan()
        self.assertEqual(len(t.frame),4)
        self.assertEqual(sum(r.width*r.height for _,r,_ in t.frame),256**2)
        self.assertFalse(self.q)

    def test_cached_reversal_preserves_blend(self):
        t = self.tiles
        self.upload()
        start = copy(self.v)
        self.v.wheel(138,158,1)
        self.plan()
        self.upload()
        up = Zoom(start,self.v)
        up.advance(.055)
        t.compose(up.display,up)
        frame = list(t.frame)
        self.assertEqual(frame[0][-1],1.)
        self.assertEqual(len(frame),5)
        for key,rect,opacity in frame[1:]:
            self.assertAlmostEqual(opacity,up.display.zoom)
        back = Zoom(up.display,start)
        t.plan(start,self.source,'',None)
        t.compose(back.display,back)
        self.assertEqual(frame,t.frame)
        back.advance(.05)
        t.compose(back.display,back)
        self.assertLess(t.frame[-1][-1],frame[-1][-1])
        self.assertFalse(self.q)

    def test_finer_tiles_stay_visible_while_parent_fades(self):
        t = self.tiles
        self.v.zoom = 1
        self.plan()
        self.upload()
        self.v.zoom = 0
        self.plan()
        t.decode(next(iter(t.visible)),b'parent',None)
        t.advance(.09)
        t.compose(self.v)
        self.assertEqual([a for _,_,a in t.frame],[1.,1.,1.,1.,.5])
        end = copy(self.v)
        end.wheel(138,158,1)
        reverse = Zoom(self.v,end)
        t.plan(end,self.source,'',None)
        t.compose(reverse.display,reverse)
        self.assertEqual([a for _,_,a in t.frame],[1.,1.,1.,1.,.5])
        reverse.advance(.04)
        t.compose(reverse.display,reverse)
        self.assertEqual(sum(a==1 for _,_,a in t.frame),4)
        t.plan(self.v,self.source,'',None)
        t.advance(.1)
        t.compose(self.v)
        self.assertEqual([a for _,_,a in t.frame],[1.])

    def test_source_isolation(self):
        self.upload()
        self.v.wheel(138,158,1)
        self.plan('other')
        self.assertFalse(self.tiles.frame)
        self.source.style = 'new'
        self.plan()
        self.assertFalse(self.tiles.frame)
        self.assertFalse(self.q)

    def test_disallowed_reuse(self):
        self.upload({'Cache-Control':'no-store'})
        self.v.wheel(138,158,1)
        self.plan()
        self.assertFalse(self.tiles.textures)
        self.source.cache = False
        self.upload()
        self.v.wheel(138,158,-1)
        self.plan()
        self.assertFalse(self.tiles.textures)

    def test_pan_does_not_starve_requests(self):
        self.v.zoom = 6
        self.plan()
        self.upload()
        with patch('fixture.map_overlay.tiles.monotonic') as clock:
            for i in range(16):
                clock.return_value = 10+i*.02
                self.v.pan(40,0)
                self.plan(panning=True)
                self.tiles.prepare(True,1)
                self.q.step()
                self.assertTrue(self.tiles.sent<=self.tiles.visible.keys())
        self.assertGreaterEqual(self.q.submissions,4)
        self.assertLessEqual(self.q.peak,4)
        self.assertTrue(self.tiles.panning)
        self.assertFalse(self.tiles.fades)

    def test_retarget_reuses_fast_replies_but_cancels_stalled_batch(self):
        self.q.keep_alive = 30
        self.tiles.prepare(True,1)
        self.q.step()
        transport = self.q.transport
        transport.authenticated = True
        self.v.zoom = 1
        self.plan()
        self.tiles.prepare(True,1)
        transport.results = [(0,Response(200,{},b'obsolete'),None)]
        self.q.step()
        self.assertIs(self.q.transport,transport)
        self.assertFalse(self.tiles.ready)
        self.assertEqual(len(self.q.active),4)
        with patch('fixture.downloads.preview.monotonic') as clock:
            clock.return_value = 10
            self.v.zoom = 2
            self.plan()
            clock.return_value = 10.3
            self.plan()
            self.tiles.prepare(True,1)
            self.q.step()
        self.assertTrue(transport.closed)
        self.assertEqual(len(self.q.active),4)
        self.assertIsNot(self.q.transport,transport)

    def test_batch_prioritizes_center_and_uploads_one_per_turn(self):
        self.v.zoom = 5
        self.v.pan(40,40)
        self.plan()
        t = self.tiles
        t.prepare(True,1)
        self.q.step()
        keys = list(t.visible)
        self.assertEqual(len(keys),4)
        # Return the farthest tile first. Only the center should upload.
        self.q.transport.results = [(i,Response(200,{},b'image'),None) for i in (2,1,0,3)]
        self.q.step(until=float('inf'))
        self.assertFalse(self.q)
        self.assertEqual(len(t.ready),4)
        t.prepare(True,1)
        self.assertEqual(list(t.textures),keys[:1])
        self.assertEqual(len(t.ready),3)

    def test_eviction_during_fade(self):
        self.v.zoom = 2
        self.plan()
        self.tiles.capacity = 2
        for key in self.tiles.visible:
            self.tiles.decode(key,b'pixels',None)
        self.assertEqual(len(self.tiles.textures),2)
        self.assertEqual(self.tiles.fades.keys(),self.tiles.textures.keys())
        self.tiles.release_all()
        self.assertFalse(self.tiles.fades)
        self.assertFalse(self.tiles.frame)


if __name__ == '__main__':
    unittest.main()
