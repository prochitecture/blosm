import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from types import SimpleNamespace
from map_fixture import Transport, Session
from fixture.downloads import Request, Response
from fixture.downloads.preview import Queue
from fixture.viewport.ui import Rect
from fixture.map_overlay.geo import LIMIT, GeoPoint, GeoBounds, View
from fixture.map_overlay.sources import Standard
from fixture.map_overlay.tiles import Tiles
from fixture.map_overlay.cache import Cache, expiry, validators
from fixture.map_overlay.area import Draft, actions, bottom_panes, dimensions


class Area(unittest.TestCase):
    def test_top_right_actions(self):
        for width in (140,270,443,444,480,481,510,720):
            for inset in (0,37):
                r = Rect(15,10,width,300)
                ok,cancel,compact = actions(r,inset,58,66)
                self.assertEqual(cancel.x+cancel.width,r.x+width-10)
                self.assertEqual(ok.x+ok.width,cancel.x)
                self.assertFalse(ok.contains(cancel.x,cancel.y+16))
                self.assertTrue(cancel.contains(cancel.x,cancel.y+16))
                self.assertEqual(ok.y,cancel.y)
                self.assertEqual(ok.y+ok.height,r.y+r.height-10)
                self.assertGreaterEqual(ok.x,r.x+inset)
                self.assertEqual((ok.width,cancel.width),(30,30) if compact else (58,66))
                self.assertEqual(compact,width-inset<444)

    def test_bottom_panes(self):
        for width in (300,374,450,546,640,720,1056):
            for cw in (90,196,209):
                r = Rect(15,10,width,285)
                pane,credit = bottom_panes(r,190,cw,22)
                self.assertEqual(credit.height,22)
                self.assertEqual(credit.x+credit.width,r.x+width-10)
                self.assertEqual(credit.y,r.y)
                self.assertEqual(bool(pane),width>=190+cw+28)
                if pane:
                    self.assertEqual((pane.x,pane.y),(r.x+10,r.y))
                    self.assertFalse(pane.overlaps(credit))
        self.assertIsNone(bottom_panes(Rect(0,0,600,190),190,196,22)[0])
        pane,credit = bottom_panes(Rect(0,0,600,400),0,196,22)
        self.assertIsNone(pane)
        self.assertEqual(credit.y,0)

    def test_dimensions_only(self):
        self.assertEqual(dimensions(GeoBounds(0,0,1,1)),'≈ 111.19 km × 111.20 km')
        self.assertEqual(dimensions(GeoBounds(0,0,.001,.002)),'≈ 111.2 m × 222.4 m')

    def test_fit_above_panes(self):
        r = Rect(15,10,546,285)
        v = View(r)
        d = Draft(GeoBounds(-74.04344,40.73054,-73.95211,40.76210))
        v.fit(d.bounds,top=92,bottom=48)
        rect,_ = d.geometry(v)
        self.assertGreaterEqual(rect.y,r.y+48)
        self.assertLessEqual(rect.y+rect.height,r.y+r.height-92)
        self.assertGreater(rect.height,50)

    def test_invalid(self):
        for b in (GeoBounds(170,0,-170,10),GeoBounds(-5,9,10,9),GeoBounds(2,0,2,1),
                  GeoBounds(0,-90,1,1),GeoBounds(0,0,float('nan'),1),GeoBounds(179,0,181,1),
                  GeoBounds(100,0,100.0000001,1)):
            self.assertTrue(Draft(b).error())

    def test_drag(self):
        b = GeoBounds(0,0,1,1)
        self.assertIn('111.',dimensions(b))
        d = Draft(b)
        v = View(Rect(15,10,600,410))
        v.fit(b)
        r,handles = d.geometry(v)
        self.assertEqual(set(handles),{'nw','ne','sw','se'})
        d.begin(v,*handles['ne'])
        d.drag(GeoPoint(2,2))
        self.assertEqual(d.bounds,GeoBounds(0,0,2,2))
        d.begin(v,*v.screen(GeoPoint(1,1)))
        d.drag(GeoPoint(2,3))
        self.assertAlmostEqual(d.bounds.north,3)
        self.assertAlmostEqual(d.bounds.west,2)
        d.begin(v,*v.screen(GeoPoint(0,0)),draw=True)
        d.drag(GeoPoint(-1,-1))
        self.assertAlmostEqual(d.bounds.north,0)
        self.assertAlmostEqual(d.bounds.west,-1)
        self.assertEqual(d.original,b)

    def test_entire_edges_resize_one_axis(self):
        b = GeoBounds(0,0,1,1)
        v = View(Rect(15,10,600,410))
        v.fit(b)
        d = Draft(b)
        r,corners = d.geometry(v)
        for name,(x,y) in corners.items():
            self.assertEqual(d.hit(v,x+4,y-4),name)
        for t in (.15,.5,.75):
            x,y = r.x+t*r.width,r.y+t*r.height
            for edge,i,j,expected in (
                    ('w',r.x-4,y,GeoBounds(.2,0,1,1)),
                    ('e',r.x+r.width-3,y,GeoBounds(0,0,.2,1)),
                    ('s',x,r.y+4,GeoBounds(0,.3,1,1)),
                    ('n',x,r.y+r.height+2,GeoBounds(0,0,1,.3))):
                d = Draft(b)
                self.assertEqual(d.hit(v,i,j),edge)
                d.begin(v,i,j)
                d.drag(GeoPoint(.3,.2))
                self.assertEqual(d.bounds,expected)
        d = Draft(b)
        self.assertEqual(d.hit(v,r.x+10,y),'pan')
        self.assertEqual(d.hit(v,r.x-10,y),'pan')
        self.assertEqual(d.hit(v,r.x,r.y-20),'pan')
        self.assertEqual(d.hit(v,r.x-20,r.y),'pan')
        self.assertEqual(Draft(GeoBounds(0,0,0,0)).hit(v,x,y),'pan')

    def test_move_handle_and_redraw(self):
        d = Draft(GeoBounds(0,0,1,1))
        v = View(Rect(15,10,600,410))
        v.fit(d.bounds)
        for zoom in (v.zoom,4):
            v.zoom = zoom
            r,corners = d.geometry(v)
            grip = d.move_handle(r,v.rect)
            x,y = grip.x+12,grip.y+12
            self.assertEqual(r.contains(x,y),r.width>=42)
            self.assertEqual(d.hit(v,x,y),'move')
            self.assertEqual(d.hit(v,x,y,draw=True),'new')
            for name,p in corners.items():
                self.assertEqual(d.hit(v,*p),name)


class Foundation(unittest.TestCase):
    def test_preempt_during_lookup_cleanup(self):
        q = Queue(factory=Transport)
        done = []
        def finish(result,error):
            done.append(error)
            q.retain('point')
        q.offer(('point',1),Request('test'),finish,0)
        q.offer(('tile',1),Request('tile'),finish)
        q.step()
        t = q.transport
        q.preempt()
        self.assertTrue(t.closed)
        self.assertEqual(len(done),1)
        self.assertEqual(list(q.todo),[('tile',1)])
        q.close()

    def test_source_change_and_stale_reply(self):
        with TemporaryDirectory() as path:
            q = Queue(factory=Transport)
            t = Tiles(Session(),q,Cache(Path(path)),lambda *_:None)
            v = View(Rect(0,0,320,240),GeoPoint(0,0),3)
            source = Standard()
            t.plan(v,source,'',None)
            t.prepare(True,1)
            q.step()
            old = next(iter(q.active.values())).done
            source.style = 'new'
            t.plan(v,source,'',None)
            old(Response(200,{},b'old'),None)
            self.assertFalse(t.ready)
            self.assertFalse(q)
            t.close()

    def test_roundtrip(self):
        for z in (0,2,19):
            v = View(Rect(125,37,600,300),zoom=z)
            for lat in (-LIMIT,0,45,LIMIT):
                for lon in (-180,-10,0,180):
                    p = v.point(*v.screen(GeoPoint(lat,lon)))
                    self.assertAlmostEqual(p.lon,lon)
                    self.assertAlmostEqual(p.lat,lat)
            p = v.point(520,115)
            v.wheel(520,115,-1 if z else 1)
            self.assertAlmostEqual(v.point(520,115).lat,p.lat)
            self.assertAlmostEqual(v.point(520,115).lon,p.lon)
            v.pan(30,-11)
            self.assertAlmostEqual(v.point(550,104).lat,p.lat)

    def test_cells(self):
        v = View(Rect(0,12,512,512),GeoPoint(0,0),1)
        cells = v.cells()
        self.assertEqual(len(cells),4)
        self.assertEqual(cells[(1,0,0)],Rect(0,268,256,256))
        self.assertEqual(cells[(1,1,1)],Rect(256,12,256,256))
        v.zoom = 2
        self.assertEqual(len(v.cells()),4)
        v.zoom = 19
        v.rect = Rect(0,0,5000,4000)
        self.assertEqual(len(v.cells()),192)
        v.fit(GeoBounds(0,0,.001,.001))
        self.assertGreater(v.zoom,15)

    def test_queue(self):
        q = Queue(factory=Transport)
        seen = []
        def done(r,e): seen.append(r)
        for i in range(100):
            q.offer(('tile',i),Request(str(i)),done)
        q.offer(('news',), Request('feed'),done,2)
        q.offer(('lookup',), Request('click'),done,0)
        self.assertEqual(len(q.todo),50)
        q.step(True)
        self.assertIsNone(q.transport)
        q.step()
        t = q.transport
        self.assertEqual(t.requests[0].url,'click')
        self.assertEqual(len(q.active),4)
        q.retain('tile')
        t.results = [(0,'ok',None),(3,'stale',None)]
        q.step()
        q.step()
        self.assertEqual(seen,['ok'])
        q.preempt()
        self.assertTrue(t.closed)
        self.assertTrue(q.todo)
        q.close()
        self.assertFalse(q)

    def test_tiles(self):
        with TemporaryDirectory() as path:
            q = Queue(factory=Transport)
            def upload(body,size):
                return SimpleNamespace(release=lambda:None)
            v = View(Rect(0,0,256,256), GeoPoint(0,0),0)
            for cached in (False,True):
                t = Tiles(Session(),q,Cache(Path(path)),upload)
                t.plan(v,Standard(),' ',None)
                t.prepare(True,1)
                if cached:
                    self.assertFalse(q)
                else:
                    q.step()
                    self.assertEqual(q.transport.requests[0].url,'https://tile.openstreetmap.org/0/0/0.png')
                    q.transport.results.append((0,Response(200,{'ETag':'test'}, b'pixels'),None))
                    q.step()
                    t.prepare(True,1)
                self.assertEqual(len(t.textures),1)
                self.assertIsNone(q.transport)
                t.close()
        self.assertEqual(expiry({'Cache-Control':'max-age=20','Age':'3'},10),27)
        self.assertIsNone(expiry({'Cache-Control':'no-store'},10))
        self.assertEqual(validators({'ETag':'one'}),{'If-None-Match':'one'})

    def test_conditional_reuse(self):
        with TemporaryDirectory() as path:
            q = Queue(factory=Transport)
            uploads = []
            def upload(body, size):
                uploads.append(body)
                return SimpleNamespace(release=lambda:None)
            v = View(Rect(0,0,256,256),GeoPoint(0,0),0)
            t = Tiles(Session(),q,Cache(Path(path)),upload)
            t.plan(v,Standard(),'',None)
            key = next(iter(t.visible))
            t.cache.put(key,{'Cache-Control':'max-age=0','ETag':'old'},b'image')
            t.prepare(True,1)
            q.step()
            headers = q.transport.requests[0].headers
            self.assertEqual(headers['If-None-Match'],'old')
            self.assertNotIn('Cache-Control',headers)
            q.transport.results.append((0,Response(304,{'Cache-Control':'max-age=60'},b''),None))
            q.step()
            t.prepare(True,1)
            self.assertEqual(uploads,[b'image'])
            self.assertTrue(t.cache.get(key)[0])
            t.close()


if __name__ == '__main__':
    unittest.main()
