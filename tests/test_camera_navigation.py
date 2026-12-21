"""Run without Blender: navigation, exact IDs, sectors and overlay input."""
from decimal import Decimal
import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from imagery.neighbors import Capture, Index, photo_actions, spatial_steps, spatial_turns
from mapillary.perspective import horizontal_focal
from viewport.browse import Attribution, BrowseControls, navigation_fade
from viewport.ground import DEPTH, DIRECTIONS, RADIUS, SQUASH, directions
from viewport.ui import InputEvent, Rect, HANDLED, PASS_THROUGH


def point(key, x=0, y=0, heading=0, seq='a', timestamp=1, pano=False, focal=None):
    return Capture(str(key), x, y, math.radians(heading), pano, seq,
                   Decimal(timestamp) if timestamp is not None else None, focal)


def index(*points):
    data = Index()
    for p in points:
        data.add(p)
    data.finish()
    return data


class Neighbors(unittest.TestCase):
    def test_horizontal_focal_normalizes_sensor_and_upright_dimensions(self):
        data = SimpleNamespace(lens=27.,sensor_fit='HORIZONTAL',sensor_width=36.,sensor_height=24.)
        self.assertEqual(horizontal_focal(data,4000,3000),.75)
        data.sensor_fit='VERTICAL'
        self.assertEqual(horizontal_focal(data,3000,4000),1.5)
        data.sensor_fit='AUTO'
        self.assertEqual(horizontal_focal(data,3000,4000),1.)
        self.assertEqual(horizontal_focal(data,4000,3000),.75)
        self.assertIsNone(horizontal_focal(data,None,None))

    def test_spatial_preference_is_symmetric_bounded_and_independent_of_sequence(self):
        for start,end in ((29.32,17.8),(17.8,29.32)):
            origin = point(0,focal=start/36)
            wide_change = point(1,y=5,timestamp=2,focal=end/36)
            for distance,expected in ((6.,'2'),(7.1,'1')):
                similar = point(2,y=distance,timestamp=3,focal=start/36)
                data = index(similar,origin,wide_change)
                self.assertEqual(data.timeline(origin)[2],{'next':'1'})
                self.assertEqual(photo_actions(data.nearby(origin),0,origin.focal)[0],{'forward':expected})
            self.assertEqual(photo_actions(index(wide_change).nearby(origin),0,origin.focal)[0],
                             {'forward':'1'})

    def test_fov_applies_to_turns_and_leaves_small_or_unknown_changes_neutral(self):
        origin = point(0,focal=.8)
        similar = point(2,y=4.5,heading=90,focal=.8)
        for focal,expected in ((.5,'2'),(.78,'1'),(None,'1')):
            other = point(1,y=4,heading=90,focal=focal)
            links = tuple(index(similar,other).nearby(origin))
            self.assertEqual(spatial_turns(links,0,origin.focal),{'turn_right':expected})
            self.assertEqual(spatial_turns(links,0,None),{'turn_right':'1'})
        pano = point(3,y=4,pano=True,focal=.4)
        flat = point(4,y=4.5,focal=.8)
        self.assertEqual(spatial_steps(index(flat,pano).nearby(origin),0,origin.focal),{'forward':'3'})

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
        self.assertEqual(len(links),5)  # includes the sub-half-metre turn candidate
        self.assertEqual(spatial_steps(links,0),dict(forward='1',right='2',back='3',left='4'))
        self.assertEqual(spatial_steps(links,math.pi/2),dict(forward='2',right='3',back='4',left='1'))
        self.assertEqual(spatial_steps(links,-math.pi),spatial_steps(links,math.pi))

    def test_cross_sequence_facing(self):
        center = point(0)
        data = index(center,point(1,0,2,180),point(2,0,4,180,'b',pano=True),point(3,3,4))
        self.assertEqual(spatial_steps(data.nearby(center),0),dict(forward='2'))
        self.assertEqual(spatial_steps([],0),{})

    def test_turns_use_heading_at_same_position_and_across_north(self):
        origin = point(0,heading=170)
        data = index(origin,point(1,heading=80),point(2,heading=-100),point(3,heading=-10))
        steps, turns = photo_actions(data.nearby(origin),origin.heading)
        self.assertEqual(steps,{})
        self.assertEqual(turns,dict(turn_left='1',turn_right='2',turn_around='3'))

    def test_turn_limits_and_panorama_exclusion(self):
        origin = point(0)
        for heading,distance,eligible in [(50,15,True), (130,0,True), (49.9,1,False),
                                          (130.1,1,False), (90,15.1,False), (90,.1,True)]:
            data = index(origin,point(1,0,distance,heading),point(2,heading=90,pano=True))
            self.assertEqual(spatial_turns(data.nearby(origin),0),{'turn_right':'1'} if eligible else {})

    def test_turn_ranking_includes_heading_distance_and_recency(self):
        origin = point(0)
        old = point(1,y=4,heading=90,timestamp=1_500_000_000_000)
        for distance,heading,expected in [(5,90,'2'), (7,90,'1'), (2,128,'1')]:
            recent = point(2,x=distance,heading=heading,seq='b',timestamp=1_760_000_000_000)
            for order in [(old,recent),(recent,old)]:
                self.assertEqual(spatial_turns(index(*order).nearby(origin),0),{'turn_right':expected})

    def test_independent_lateral_fallback_and_distinct_destinations(self):
        origin = point(0)
        sides = (point(1,-5),point(2,5))
        for turn, action, fallback, expected in [(-90,'turn_left','right','2'),(90,'turn_right','left','1')]:
            data = index(origin,*sides,point(3,y=1,heading=turn),point(4,y=12))
            steps, turns = photo_actions(data.nearby(origin),0)
            self.assertEqual(turns,{action:'3'})
            self.assertEqual(steps,{fallback:expected,'forward':'4'})
        self.assertEqual(photo_actions(index(*sides).nearby(origin),0),({'left':'1','right':'2'},{}))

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
        self.ui.set_moves(dict(next='B',forward='C',left='D'),'1 / 2')

    def layout(self, w, h, enabled=True):
        self.ui.layout(Rect(13,11,w,h), ready=True, enabled=enabled,
                       credit='Source', caption='2026',
                       status='',pending=False,failed=False)

    def test_attribution_layout_and_hit_testing(self):
        ui = BrowseControls(self.visited.append, None, lambda: .3, self.visited.append,
                            None, None, None)
        info = Attribution('Report this image', '2025-08', 'Report', 'Source and copyright', True)
        def layout(width, height, item=info):
            return ui.layout(Rect(13, 11, width, height), ready=True, enabled=True,
                             status='', pending=False, failed=False, attribution=item,
                             measure=lambda text: len(text)*7)
        for width in (320, 460, 1100):
            self.assertTrue(layout(width, 420))
            box = ui.credit_box
            self.assertGreater(box.width, 0)
            self.assertFalse(box.overlaps(ui.toolbar))
            self.assertFalse(box.overlaps(ui.source_box))
            self.assertIn(box, ui.obstacles)
            self.assertTrue(ui.covers(box.x+4, box.y+4))
            self.assertEqual(ui.credit.label, 'Report' if width < 468 else 'Report this image')
        self.assertEqual(ui.caption, '2025-08')
        self.assertGreater(ui.caption_rect.height, 0)
        self.assertFalse(layout(180, 400))
        self.assertFalse(layout(480, 90))
        self.assertTrue(layout(480, 400, Attribution(text='Standalone')))
        self.assertFalse(ui.credit.visible)
        self.assertEqual(ui.source_box.width, 0)
        self.assertTrue(layout(480, 400, Attribution('Photo')))
        self.assertEqual(ui.credit_box.width, 0)

    def test_compact_report_link(self):
        ui = self.ui
        ui.slider.set_value = self.visited.append
        ui.credit.action = lambda: self.visited.append('report')
        info = Attribution('Report a problem with this image', '2025-08',
                           'Report a problem', 'Provider', required=True, as_link=True)
        for width in (260, 440, 640, 1100):
            self.assertTrue(ui.layout(Rect(0, 0, width, 420), ready=True, enabled=True,
                                      status='', pending=False, failed=False, attribution=info,
                                      measure=lambda text, size=12: 6*len(text)))
            self.assertEqual(ui.credit.label, info.compact if width < 468 else info.action)
            self.assertEqual(ui.source_box.height, 24)
            self.assertFalse(ui.source_box.overlaps(ui.toolbar))
            self.assertFalse(ui.source_box.overlaps(ui.credit_box))
            rect = ui.credit.rect
            self.assertEqual(rect.x+rect.width, width-12)
            self.assertGreaterEqual(rect.width, 6*len(ui.credit.label))
            self.assertFalse(ui.caption_rect.overlaps(rect))
            for value in ('PRESS', 'RELEASE'):
                self.assertEqual(ui.handle(InputEvent('LEFTMOUSE', value, rect.x+4, rect.y+3)), HANDLED)
        self.assertEqual(self.visited, ['report']*4)
        self.layout(1100, 420)
        self.assertFalse(ui.credit.as_link)
        self.assertEqual(ui.source_box.height, 55)

    def test_navigation_fade(self):
        for duration in (.42, .82):
            for elapsed, incoming, opacity in ((0,False,1),(.05,False,.5),(.1,False,0),
                    (duration/2,False,0),(duration-.05,True,.5),(duration,True,1)):
                endpoint, alpha = navigation_fade(elapsed, duration)
                self.assertEqual(endpoint, incoming)
                self.assertAlmostEqual(alpha, opacity)
            self.assertEqual(navigation_fade(duration-.01,duration,queued=True),(False,0))
            self.assertEqual(navigation_fade(.01,duration,continuing=True),(False,0))
        self.assertEqual(navigation_fade(0,0),(True,1))

    def test_moving_shortcuts_are_independent_of_fading_controls(self):
        ui = self.ui
        self.layout(1060,620)
        r = ui.arrows['next'].rect
        x,y = r.x+5,r.y+5
        ui.handle(InputEvent('LEFTMOUSE','PRESS',x,y))
        self.assertIs(ui.router.capture,ui.arrows['next'])
        ui.set_shortcuts(dict(next='E',turn_left='F'))
        self.assertIsNone(ui.router.capture)
        self.assertIsNone(ui.router.focus)
        self.assertIsNone(ui.router.hover)
        self.assertFalse(ui.covers(x,y))
        self.assertNotIn(ui.counter,ui.root.leaves())
        self.assertNotIn(ui.arrows['forward'],ui.root.leaves())
        ui.handle(InputEvent('LEFTMOUSE','RELEASE',x,y))
        ui.handle(InputEvent('RIGHT_ARROW','PRESS',alt=True))
        ui.handle(InputEvent('LEFT_ARROW','PRESS'))
        self.assertEqual(self.visited,['E','F'])
        ui.set_shortcuts()
        self.assertIs(ui.root.hit(x,y),ui.arrows['next'])

    def test_panorama_turn_stays_fixed_during_load_retry_and_transition(self):
        ui = self.ui
        ui.set_moves(dict(previous='B',forward='C'), '2 / 2', turn_in_place=lambda:None)
        self.layout(960,320)
        turn = ui.arrows['turn_around']
        original = turn.rect
        self.assertTrue(turn.visible)
        for status,failed,moving in [('Loading photo…',False,False), ('Failed',True,False),
                                     ('Forward  ·  383 m',False,True), ('',False,False)]:
            with self.subTest(status=status):
                ui.set_shortcuts({} if moving else None)
                ui.layout(ui.root.rect, ready=True, enabled=True, credit='Source', caption='2026',
                          status=status, pending=bool(status) and not moving, failed=failed)
                self.assertEqual(turn.rect,original)
                self.assertTrue(turn.visible)
                x,y = original.x+original.width/2,original.y+original.height/2
                self.assertIs(ui.root.hit(x,y),None if moving else turn)
        self.layout(960,420)
        self.assertGreater(turn.rect.width,original.width)

    def test_small_view_only_suppresses_arrows_overlapping_load_message(self):
        ui = self.ui
        ui.set_moves(dict(previous='B',forward='C'), '2 / 2', turn_in_place=lambda:None)
        self.layout(960,144)
        turn,forward = ui.arrows['turn_around'],ui.arrows['forward']
        original = turn.rect
        self.assertTrue(forward.visible and turn.visible)
        ui.layout(ui.root.rect, ready=True, enabled=True, credit='Source', caption='',
                  status='Loading photo…', pending=True, failed=False)
        self.assertTrue(ui.cancel.visible and turn.visible)
        self.assertEqual(turn.rect,original)
        self.assertFalse(forward.visible)
        self.assertFalse(turn.rect.overlaps(ui.message))
        self.layout(960,144)
        self.assertTrue(forward.visible)

    def test_travel_cue_does_not_move_arrows_in_a_short_view(self):
        ui = self.ui
        self.layout(960,320)
        resting = ui.pad
        self.assertIsNotNone(resting)
        ui.set_shortcuts({})
        ui.layout(ui.root.rect, ready=True, enabled=True, credit='Source', caption='2026',
                  status='Back  ·  15 m', pending=False, failed=False)
        self.assertTrue(ui.message.width)
        self.assertEqual(resting,ui.pad)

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

    def test_turn_buttons_shortcuts_and_in_place_replacement(self):
        ui = self.ui
        ui.set_moves(dict(turn_left='A',turn_right='B',turn_around='C',back='D',next='E'),'1 / 2')
        self.layout(1060,620)
        for key in ('turn_left','turn_right','turn_around'):
            r = ui.arrows[key].rect
            for value in ('PRESS','RELEASE'):
                ui.handle(InputEvent('LEFTMOUSE',value,r.x+r.width/2,r.y+r.height/2))
        for key,alt in [('LEFT_ARROW',False), ('RIGHT_ARROW',False), ('DOWN_ARROW',False), ('RIGHT_ARROW',True)]:
            ui.handle(InputEvent(key,'PRESS',alt=alt))
        self.assertEqual(self.visited,['A','B','C','A','B','D','E'])
        ui.set_moves({'left':'F','right':'G'},'',turn_in_place=lambda:self.visited.append('rotate'))
        self.layout(1060,620)
        self.assertEqual(set(ui.directions),{'left','right','turn_around'})
        ui.go('turn_around')
        self.assertEqual(self.visited[-1],'rotate')
        self.layout(1060,620,False)
        ui.go('turn_around')
        self.assertEqual(len(self.visited),8)
        self.assertFalse(ui.arrows['turn_around'].visible)

    def test_turn_pad_separation_and_fit(self):
        ui = self.ui
        for sides in [('left','right'), ('turn_left','turn_right'), ('turn_left','right')]:
            actions = ('forward','back','turn_around',*sides)
            for sign in (-1,1):
                bearings = {key:i*math.pi/2 + sign*(-1)**i*math.pi/4 for i,key in enumerate(DIRECTIONS)}
                ui.set_moves({key:key for key in actions},'',bearings=bearings)
                self.layout(340,300)
                points = list(ui.directions.values())
                self.assertEqual(len(points),5)
                for i,p in enumerate(points):
                    for q in points[i+1:]:
                        self.assertGreater(math.dist(p,q),2*RADIUS)
                for key in actions:
                    arrow = ui.arrows[key]
                    r = arrow.rect
                    self.assertTrue(arrow.visible)
                    self.assertTrue(ui.root.rect.contains(r.x,r.y))
                    self.assertTrue(ui.root.rect.contains(r.x+r.width,r.y+r.height))
                    self.assertFalse(any(r.overlaps(obstacle) for obstacle in ui.obstacles))
                    self.assertIs(ui.root.hit(r.x+r.width/2,r.y+r.height/2),arrow)
                self.assertLess(ui.arrows['turn_around'].rect.x,ui.arrows['back'].rect.x)

    def test_isolated_panorama_and_changed_turn_target(self):
        ui = self.ui
        ui.set_moves({},'',turn_in_place=lambda:self.visited.append('rotate'))
        self.layout(610,360)
        arrow = ui.arrows['turn_around']
        self.assertTrue(arrow.visible)
        self.assertEqual(set(ui.directions),{'turn_around'})
        point = arrow.rect.x+arrow.rect.width/2,arrow.rect.y+arrow.rect.height/2
        ui.handle(InputEvent('LEFTMOUSE','PRESS',*point))
        ui.set_moves({'turn_around':'photo'},'')
        self.layout(610,360)
        ui.handle(InputEvent('LEFTMOUSE','RELEASE',*point))
        self.assertFalse(self.visited)

    def test_lock_tracks_host_and_clears_arrow_hits(self):
        state = [False]
        self.ui = BrowseControls(self.visited.append,None,lambda:.3,None,None,None,None,
            get_lock=lambda:state[0],set_lock=lambda value:state.__setitem__(0,value))
        ui = self.ui
        ui.set_moves(dict(next='B',forward='C'),'1 / 2')
        for width in (114,190,290,370,940):
            self.layout(width,460)
            self.assertTrue(ui.lock.visible)
            self.assertFalse(ui.lock.rect.overlaps(ui.close.rect))
            self.assertFalse(ui.lock.rect.overlaps(ui.order))
        r = ui.lock.rect
        counter = ui.counter.rect
        for value in ('PRESS','RELEASE'):
            ui.handle(InputEvent('LEFTMOUSE',value,r.x+10,r.y+10))
        self.assertTrue(state[0])
        ui.router.hover = ui.router.capture = ui.arrows['next']
        self.layout(940,460,False)
        self.assertIsNone(ui.router.capture)
        self.assertIsNone(ui.router.hover)
        self.assertFalse(any(a.visible for a in ui.arrows.values()))
        self.assertFalse(ui.counter.visible or ui.order.width)
        self.assertFalse(ui.covers(counter.x+5,counter.y+5))
        ui.go('next')
        self.assertFalse(self.visited)
        state[0] = False
        self.assertFalse(ui.lock.get_value())
        self.layout(940,460,False)
        self.assertTrue(ui.counter.visible)  # Edit Mode with the camera unlocked

    def test_sequence_endcaps_and_tooltip_targets(self):
        self.layout(1060,620)
        left, right = (self.ui.arrows[key] for key in ('previous','next'))
        self.assertTrue(left.visible and right.visible)
        self.assertEqual(self.ui.router.state(left),'DISABLED')
        self.assertEqual(left.rect.x, self.ui.order.x)
        self.assertEqual(right.rect.x+right.rect.width, self.ui.order.x+self.ui.order.width)
        for value in ('PRESS','RELEASE'):
            self.ui.handle(InputEvent('LEFTMOUSE',value,left.rect.x+10,left.rect.y+10))
        self.assertIsNone(self.ui.router.hover)
        self.assertFalse(self.visited)
        self.ui.set_moves({'previous':'A'}, '2 / 2')
        self.layout(1060,620)
        self.assertTrue(left.enabled and not right.enabled)

    def test_compact_counter_width_hover_and_removal(self):
        self.layout(1060,620)
        width = self.ui.order.width
        self.assertLess(width,120)
        self.ui.set_moves({'next':'B'}, '12 / 123')
        self.layout(1060,620)
        self.assertGreater(self.ui.order.width,width)
        r = self.ui.counter.rect
        self.assertEqual(self.ui.handle(InputEvent('MOUSEMOVE','NOTHING',r.x+5,r.y+5)),HANDLED)
        self.assertIs(self.ui.router.hover,self.ui.counter)
        self.ui.set_moves({'left':'D'}, '')
        self.layout(1060,620)
        self.assertFalse(self.ui.counter.visible or self.ui.order.width)
        self.assertIsNone(self.ui.router.hover)
        self.assertTrue(self.ui.arrows['left'].visible)

    def test_source_card_stacking_and_input(self):
        self.ui.slider.set_value = lambda value:None
        for w,h in ((1000,600), (440,250), (325,330), (170,185), (200,100)):
            self.ui.layout(Rect(0,0,w,h), ready=True, enabled=True,
                           credit='Source', caption='2026', status='Failed', pending=True, failed=True)
            source, toolbar = self.ui.source_box, self.ui.toolbar
            if self.ui.credit.visible:
                self.assertFalse(source.overlaps(toolbar))
                self.assertTrue(self.ui.covers(source.x+3,source.y+source.height-4))
                self.assertIn(source, self.ui.obstacles)
                if self.ui.message.width:
                    self.assertLess(source.y+source.height, self.ui.message.y)
                if w>800:
                    self.assertGreater(source.height,toolbar.height)
                    self.assertTrue(self.ui.caption_rect.height)
                    self.assertFalse(self.ui.caption_rect.overlaps(self.ui.credit.rect))
                else:
                    self.assertFalse(self.ui.caption_rect.height)
            else:
                self.assertEqual(source.height,0)
            for item in self.ui.root.leaves():
                self.assertTrue(self.ui.root.rect.contains(item.rect.x,item.rect.y))
                self.assertTrue(self.ui.root.rect.contains(item.rect.x+item.rect.width,item.rect.y+item.rect.height))

    def test_exit_circle_and_release_outside(self):
        self.ui.close.action = lambda:self.visited.append('exit')
        self.layout(1060,620)
        r = self.ui.close.rect
        center = r.x+r.width/2, r.y+r.height/2
        corner = r.x+1, r.y+1
        self.assertFalse(self.ui.covers(*corner))
        self.assertEqual(self.ui.handle(InputEvent('MOUSEMOVE','NOTHING',*center)),HANDLED)
        self.assertIs(self.ui.router.hover,self.ui.close)
        self.ui.handle(InputEvent('LEFTMOUSE','PRESS',*center))
        self.ui.handle(InputEvent('LEFTMOUSE','RELEASE',*corner))
        self.assertFalse(self.visited)
        for value in ('PRESS','RELEASE'):
            self.ui.handle(InputEvent('LEFTMOUSE',value,*center))
        self.assertEqual(self.visited,['exit'])

    def test_exit_layout(self):
        self.ui.slider.set_value = lambda value:None
        for width in (960,414,330,204,150):
            for ready in (True,False):
                with self.subTest(width=width,ready=ready):
                    area = Rect(35,21,width,320)
                    self.ui.layout(area,ready=ready,enabled=False,credit='Source',caption='',
                                   status='' if ready else 'Loading',pending=not ready,failed=False)
                    r = self.ui.close.rect
                    self.assertTrue(self.ui.close.visible)
                    self.assertEqual(r.x+r.width,area.x+width-12)
                    self.assertEqual(r.y+r.height,area.y+area.height-12)
                    self.assertLess(self.ui.order.x+self.ui.order.width,r.x)
                    self.assertLess(self.ui.message.y+self.ui.message.height,r.y)
                    if self.ui.slider.visible:
                        self.assertEqual(self.ui.slider.rect.x,self.ui.toolbar.x+5)
                    else:
                        self.assertFalse(self.ui.toolbar.width)
                        if width >= 330:
                            self.assertFalse(self.ui.covers(area.x+18,area.y+18))

    def test_projected_clicks_and_empty_corners(self):
        self.ui.set_moves(dict(forward='C',back='D'),'Sequence')
        self.layout(1060,620)
        front, back = (self.ui.arrows[key] for key in ('forward','back'))
        self.assertGreater(front.rect.y,back.rect.y)
        self.assertLess(front.rect.width,back.rect.width)
        pad = self.ui.pad
        # An off-center point within the projected disc is also clickable.
        x,y = RADIUS*.8,-1.
        scale = pad.scale/(1+DEPTH*y)
        point = pad.x+x*scale,pad.y+y*SQUASH*scale
        corner = back.rect.x+1,back.rect.y+1
        self.assertFalse(self.ui.covers(*corner))
        self.ui.handle(InputEvent('MOUSEMOVE','NOTHING',*point))
        self.assertIs(self.ui.router.hover,back)
        self.ui.handle(InputEvent('LEFTMOUSE','PRESS',*point))
        self.ui.handle(InputEvent('LEFTMOUSE','RELEASE',*corner))
        self.assertFalse(self.visited)
        for value in ('PRESS','RELEASE'):
            self.ui.handle(InputEvent('LEFTMOUSE',value,*point))
        self.assertEqual(self.visited,['D'])

    def test_oblique_bearings_and_boundary_collisions(self):
        self.ui.set_moves(dict(forward='C'),'Sequence',bearings={'forward':-math.pi/6})
        self.layout(1060,620)
        arrow = self.ui.arrows['forward']
        self.assertAlmostEqual(arrow.direction[0],-.5)
        self.assertLess(arrow.rect.x+arrow.rect.width/2,self.ui.pad.x)
        for angles in [(44,46,224,226),(-44,134,136,-46),(44,46,136,226)]:
            steps = directions(dict(zip(DIRECTIONS,map(math.radians,angles))))
            points = list(steps.values())
            for i,point in enumerate(points):
                self.assertGreater(math.dist(point,points[i-1]),2*RADIUS)

    def test_image_clipping_and_keyboard_fallback(self):
        self.layout(1060,620)
        self.ui.fit_ground(Rect(-130,70,480,250))
        self.assertAlmostEqual(self.ui.pad.x,(13+350)/2)
        front = self.ui.arrows['forward']
        self.assertTrue(front.visible)
        self.ui.fit_ground(Rect(900,70,40,250))
        self.assertFalse(front.visible)
        self.assertTrue(self.ui.arrows['next'].visible)
        self.ui.handle(InputEvent('UP_ARROW','PRESS'))
        self.assertEqual(self.visited,['C'])


if __name__ == '__main__':
    unittest.main()
