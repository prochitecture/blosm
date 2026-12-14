"""Run without Blender: navigation, exact IDs, sectors and overlay input."""
from decimal import Decimal
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mapillary.neighbors import Capture, Index, spatial_steps
from viewport.browse import BrowseControls
from viewport.ui import InputEvent, Rect, HANDLED, PASS_THROUGH


def point(key, x=0, y=0, heading=0, seq='a', timestamp=1, pano=False):
    return Capture(str(key), x, y, math.radians(heading), pano, seq,
                   Decimal(timestamp) if timestamp is not None else None)


def index(*points):
    data = Index()
    for p in points:
        data.add(p)
    data.finish()
    return data


class Neighbors(unittest.TestCase):
    def test_timeline(self):
        a = point('9007199254740993', timestamp=10)
        b = point('9007199254740992', timestamp=10, pano=True)
        c = point('3', timestamp=12)
        data = index(c,a,b,a,point(4,seq='b'),point(6,timestamp=None))
        self.assertEqual(data.timeline(a), (2,3,dict(previous=b.key, next=c.key)))
        self.assertEqual(data.timeline(c)[2], dict(previous=a.key))
        self.assertEqual(data.timeline(b)[2], dict(next=a.key))
        self.assertEqual(index(b,c).timeline(a), (None,2,dict(previous=b.key, next=c.key)))
        self.assertEqual(data.timeline(point(9,seq=''))[2], {})
        self.assertEqual(data.timeline(point(6,timestamp=None))[2], {})

    def test_turn_and_grid_edges(self):
        center = point(0,-1,-1)
        data = index(center,point(1,-1,2),point(2,3,-1),point(3,-1,-6),
                     point(4,-31,-1),point(5,-1,-.8),point(6,-1,30))
        links = tuple(data.nearby(center))
        self.assertEqual(len(links),4)
        self.assertEqual(spatial_steps(links,0),dict(forward='1',right='2',back='3',left='4'))
        self.assertEqual(spatial_steps(links,math.pi/2),dict(forward='2',right='3',back='4',left='1'))
        self.assertEqual(spatial_steps(links,-math.pi),spatial_steps(links,math.pi))

    def test_cross_sequence_facing(self):
        center = point(0)
        data = index(center,point(1,0,2,180),point(2,0,4,180,'b',pano=True),point(3,3,4))
        self.assertEqual(spatial_steps(data.nearby(center),0),dict(forward='2'))
        self.assertEqual(spatial_steps([],0),{})

    def test_recency_is_independent_of_sequence_order_and_source_date(self):
        origin = point(0, timestamp=1_500_000_000_000)
        old = point(1, y=4, timestamp=origin.timestamp+1000)
        recent = point(2, y=4.8, seq='b', timestamp=1_750_000_000_000, pano=True)
        data = index(origin, old, recent)
        self.assertEqual(data.timeline(origin)[2], {'next':'1'})
        self.assertEqual(spatial_steps(data.nearby(origin),0), {'forward':'2'})

    def test_age_weight_and_cap(self):
        origin = point(0)
        old = point(1, y=4, timestamp=1_500_000_000_000)
        # A year compensates for half a metre, and a decade for at most two.
        for years, extra, winner in [(1,.49,'2'), (1,.51,'1'), (10,2,'2'), (10,2.01,'1')]:
            with self.subTest(years=years, extra=extra):
                newer = point(2, y=4+extra, timestamp=old.timestamp+years*31_557_600_000)
                data = index(origin, newer, old)
                self.assertEqual(spatial_steps(data.nearby(origin),0)['forward'], winner)

    def test_only_comparable_candidates_in_same_direction_set_reference_date(self):
        origin = point(0)
        old = point(1, y=4, timestamp=1_500_000_000_000)
        newer = point(2, y=4.5, timestamp=1_560_000_000_000)
        far = point(3, y=12, timestamp=1_760_000_000_000)
        side = point(4, x=2, timestamp=1_760_000_000_000)
        for items in [(old,newer,far,side), (side,far,newer,old)]:
            data = index(origin,*items)
            self.assertEqual(spatial_steps(data.nearby(origin),0), {'forward':'2','right':'4'})

    def test_undated_cameras_remain_available(self):
        origin = point(0)
        a = point(1, y=4, timestamp=None)
        b = point(2, y=5, timestamp=None)
        dated = point(3, y=5.5, timestamp=1_700_000_000_000)
        self.assertEqual(spatial_steps(index(a,b).nearby(origin),0), {'forward':'1'})
        self.assertEqual(spatial_steps(index(a,b,dated).nearby(origin),0), {'forward':'3'})


class Controls(unittest.TestCase):
    def setUp(self):
        self.visited = []
        self.ui = BrowseControls(self.visited.append,None,lambda:.3,None,None,None,None)
        self.ui.set_moves(dict(next='B',forward='C',left='D'),'Sequence  1 / 2')

    def layout(self, w, h, enabled=True):
        self.ui.layout(Rect(13,11,w,h), ready=True, enabled=enabled,
                       close_label='Exit viewer', credit='Source', caption='2026',
                       status='',pending=False,failed=False)

    def test_shortcuts_and_resize(self):
        self.layout(1060,620)
        self.assertFalse(self.ui.arrows['back'].visible)
        for key,alt in [('UP_ARROW',False),('RIGHT_ARROW',True),('LEFT_ARROW',False)]:
            self.assertEqual(self.ui.handle(InputEvent(key,'PRESS',alt=alt)),HANDLED)
        self.assertEqual(self.visited,['C','B','D'])
        self.layout(330,330,False)
        self.assertEqual(self.ui.handle(InputEvent('UP_ARROW','PRESS')),PASS_THROUGH)
        self.layout(330,330)
        for item in self.ui.root.leaves():
            self.assertTrue(self.ui.root.rect.contains(item.rect.x,item.rect.y))
            self.assertTrue(self.ui.root.rect.contains(item.rect.x+item.rect.width,item.rect.y+item.rect.height))

    def test_destination_changes_during_press(self):
        self.layout(950,520)
        r = self.ui.arrows['next'].rect
        self.ui.handle(InputEvent('LEFTMOUSE','PRESS',r.x+5,r.y+5))
        self.ui.set_moves(dict(next='X'),'Sequence')
        self.ui.handle(InputEvent('LEFTMOUSE','RELEASE',r.x+5,r.y+5))
        self.assertFalse(self.visited)


if __name__ == '__main__':
    unittest.main()
