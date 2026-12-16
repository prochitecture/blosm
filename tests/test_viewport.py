"""Pure layout/input and reference spherical-projection checks."""
import importlib.util
import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

ROOT=Path(__file__).resolve().parents[1]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,ROOT/path)
    result=importlib.util.module_from_spec(spec)
    sys.modules[name]=result
    spec.loader.exec_module(result)
    return result
ui=module('viewport_ui_test','viewport/ui.py')
framing=module('viewport_framing_test','viewport/framing.py')
transition=module('viewport_transition_test','viewport/transition.py')
pano=module('panorama_math_test','mapillary/panorama_math.py')


class TransitionTests(unittest.TestCase):
    def test_first_draw_excludes_camera_setup_but_later_frames_follow_wall_time(self):
        now = 41.
        motion = transition.Transition('a', 'b', .5, clock=lambda:now)
        now += .25
        motion.first_draw()
        now += .125
        self.assertFalse(motion.advance())
        self.assertAlmostEqual(motion.weight, .15625)
        now += .125
        motion.first_draw()
        self.assertFalse(motion.advance())
        self.assertAlmostEqual(motion.weight, .5)

    def test_wall_time_and_single_follow_up(self):
        now = 42.
        motion = transition.Transition('a', SimpleNamespace(key='b'), .5, clock=lambda:now)
        now += .125
        self.assertFalse(motion.advance())
        self.assertAlmostEqual(motion.weight, .15625)
        motion.request('c')
        motion.request('d')
        self.assertEqual(motion.follow_up,'d')
        self.assertEqual(motion.target.key,'b')
        motion.request('b')
        self.assertIsNone(motion.follow_up)
        now += 1.
        self.assertTrue(motion.advance())
        self.assertEqual(motion.weight,1.)
        self.assertTrue(transition.Transition('a','b',0.).advance())


class FramingTests(unittest.TestCase):
    def setUp(self):
        self.control = framing.CameraFraming()
        self.view = SimpleNamespace(view_camera_zoom=0., view_camera_offset=(0.,0.))

    def resize(self, width, height, area):
        frame = ui.Frame(ui.Rect(0,0,width,height), area, 1.)
        # A synthetic 2:1 image half the region width at native zoom zero.
        w = width * .5 * (1+self.view.view_camera_zoom/math.sqrt(5000))**2
        self.assertTrue(self.control.apply(self.view,frame,ui.Rect(0,0,w,w/2)))
        factor = (1+self.view.view_camera_zoom/math.sqrt(5000))**2
        x,y = self.view.view_camera_offset
        return (width*.5*factor/min(area.width-2,2*(area.height-2)),
                ((.5-x*factor)*width-area.x)/area.width,
                ((.5-y*factor)*height-area.y)/area.height)

    def test_relative_zoom_and_pan_across_region_and_header_changes(self):
        original = (1200,800,ui.Rect(100,50,802,602))
        self.assertLess(math.dist(self.resize(*original),(1.,.5,.5)),1e-8)
        # Zooming to native zero gives 600/800 of fit and a center at (660, 320).
        self.view.view_camera_zoom = 0.
        self.view.view_camera_offset = (-.05,.10)
        expected = (.75,560/802,270/602)
        for _ in range(25):
            for size in [(1720,460,ui.Rect(0,0,1520,390)), (840,960,ui.Rect(40,20,600,910)), original]:
                self.assertLess(math.dist(self.resize(*size),expected),1e-8)

    def test_preview_includes_native_edits_and_preserves_photo_aspect(self):
        area = ui.Rect(100,50,802,602)
        self.resize(1200,800,area)
        self.view.view_camera_zoom = 0.
        self.view.view_camera_offset = (-.05,.10)
        self.control.remember(self.view)
        frame = self.control.frame
        # (660,320) at 75% of fit before switching into a perspective view.
        self.assertLess(math.dist(self.control.preview(frame,(400,200)),(660,320,600)),1e-7)
        self.assertLess(math.dist(self.control.preview(frame,(200,400)),(660,320,225)),1e-7)
        self.assertEqual(self.view.view_camera_offset,(-.05,.10))

    def test_pan_only_and_temporary_zoom_limit(self):
        class LimitedView:
            view_camera_offset = (0.,0.)
            _zoom = 0.
            @property
            def view_camera_zoom(self):
                return self._zoom
            @view_camera_zoom.setter
            def view_camera_zoom(self,value):
                self._zoom = max(-30.,value)

        self.view = LimitedView()
        original = (1000,700,ui.Rect(0,0,1000,700))
        self.resize(*original)
        self.view.view_camera_offset = (.05,-.03)
        panned = self.resize(*original)
        self.assertAlmostEqual(panned[0],1.)
        self.assertLess(panned[1],.5)
        self.assertGreater(panned[2],.5)
        self.resize(1000,700,ui.Rect(0,0,100,700))
        self.assertEqual(self.view.view_camera_zoom,-30.)
        self.assertLess(math.dist(self.resize(*original),panned),1e-8)


class ViewportTests(unittest.TestCase):
    def test_widget_states_follow_capture_and_keyboard_focus(self):
        widgets = [ui.Button('button', 'Run', lambda:None),
                   ui.Slider('value', 'Value', lambda:.1, lambda value:None)]
        root = ui.Container('surface', widgets)
        root.rect = ui.Rect(0,0,180,60)
        router = ui.Router(root)
        for i, widget in enumerate(widgets):
            widget.rect = ui.Rect(i*90,0,90,30)
            x = i*90+10
            self.assertEqual(router.state(widget), 'NORMAL')
            router.handle(ui.InputEvent('MOUSEMOVE','NOTHING',x,10))
            self.assertEqual(router.state(widget), 'HOVER')
            router.handle(ui.InputEvent('LEFTMOUSE','PRESS',x,10))
            self.assertEqual(router.state(widget), 'PRESSED')
            router.handle(ui.InputEvent('LEFTMOUSE','RELEASE',x,45))
            self.assertEqual(router.state(widget), 'NORMAL')
        router.handle(ui.InputEvent('TAB','PRESS'))
        self.assertEqual(router.state(widgets[0]), 'HOVER')
        widgets[0].enabled = False
        self.assertEqual(router.state(widgets[0]), 'DISABLED')
        self.assertIsNone(root.hit(10,10))
        router.handle(ui.InputEvent('LEFTMOUSE','PRESS',110,10))
        widgets[1].visible = False
        router.handle(ui.InputEvent('LEFTMOUSE','RELEASE',110,10))
        self.assertIsNone(router.capture)

    def test_click_jitter_preserves_press_modifiers(self):
        press=ui.InputEvent('LEFTMOUSE','PRESS',100,200,shift=True)
        gesture=ui.ClickDrag(press,3)
        self.assertIsNone(gesture.move(102,199))
        self.assertIsNone(gesture.move(100,203))
        self.assertTrue(gesture.release(101,202))
        self.assertTrue(gesture.press.shift)

    def test_drag_threshold_and_return_to_origin(self):
        gesture=ui.ClickDrag(ui.InputEvent('LEFTMOUSE','PRESS',10,20),3)
        self.assertEqual(gesture.move(14,20),(4,0))
        self.assertEqual(gesture.move(15,22),(1,2))
        self.assertEqual(gesture.move(10,20),(-5,-2))
        self.assertFalse(gesture.release(10,20))

    def test_release_without_move_and_logical_scale(self):
        gesture=ui.ClickDrag(ui.InputEvent('LEFTMOUSE','PRESS',10,20),3/2)
        self.assertIsNone(gesture.move(11,20))
        self.assertFalse(gesture.release(12,20))

    def test_direction_landmarks(self):
        for direction,expected in [((0,0,-1),(.5,.5)),((1,0,0),(.75,.5)),((-1,0,0),(.25,.5)),
                                   ((0,1,0),(.5,1)),((0,-1,0),(.5,0))]:
            for actual,value in zip(pano.image_uv(direction),expected):self.assertAlmostEqual(actual,value)

    def test_exif_uses_project_then_pixel_rotation(self):
        # Independently construct basic camera direction from a raw SfM bearing.
        raw=(.3,.4,.5)
        raw_uv=(.5+math.atan2(raw[0],raw[2])/(2*math.pi),.5+math.atan2(raw[1],math.hypot(raw[0],raw[2]))/math.pi)
        for orientation,angle in [(1,0),(3,math.pi),(6,math.pi/2),(8,3*math.pi/2)]:
            c,s=math.cos(angle),math.sin(angle)
            x,y,z=raw
            local=(c*x-s*y,-(s*x+c*y),-z)
            u,v=raw_uv
            expected={1:(u,1-v),3:(1-u,v),6:(1-v,1-u),8:(v,u)}[orientation]
            for actual,value in zip(pano.image_uv(local,orientation),expected):self.assertAlmostEqual(actual,value)

    def test_seam_and_layout_validation(self):
        self.assertLess(pano.image_uv((1e-8,0,1))[0],1)
        self.assertGreaterEqual(pano.image_uv((-1e-8,0,1))[0],0)
        self.assertTrue(pano.valid_image_size(1024,2048,6))
        self.assertFalse(pano.valid_image_size(2048,1024,6))
        with self.assertRaises(ValueError):pano.image_uv((0,0,-1),2)

    def test_responsive_layout(self):
        for width,height in [(1200,800),(500,300),(140,100),(20,20)]:
            toolbar,card=ui.shell_layout(ui.Rect(0,0,width,height))
            self.assertLessEqual(toolbar.x+toolbar.width,width)
            self.assertLessEqual(toolbar.y+toolbar.height,height)
            if width<850:self.assertIsNone(card)

    def test_capture_focus_and_composition(self):
        values=[]
        button=ui.Button('button','Run',lambda:values.append('click'))
        button.rect=ui.Rect(0,0,50,30)
        root=ui.Container('root',[button]);root.rect=ui.Rect(0,0,100,100)
        router=ui.Router(root)
        router.handle(ui.InputEvent('LEFTMOUSE','PRESS',10,10))
        router.handle(ui.InputEvent('LEFTMOUSE','RELEASE',90,90))
        self.assertEqual(values,[])
        router.handle(ui.InputEvent('TAB','PRESS'))
        router.handle(ui.InputEvent('RET','PRESS'))
        self.assertEqual(values,['click'])
        button.visible=False;router.reset_capture()
        self.assertIsNone(router.focus)
        self.assertIsNone(root.hit(10,10))

    def test_slider_outside_drag_and_resize(self):
        values=[.5]
        slider=ui.Slider('opacity','Opacity',lambda:values[-1],values.append)
        slider.rect=ui.Rect(10,10,100,30)
        root=ui.Container('root',[slider]);root.rect=ui.Rect(0,0,200,100)
        router=ui.Router(root)
        router.handle(ui.InputEvent('LEFTMOUSE','PRESS',50,20))
        router.handle(ui.InputEvent('MOUSEMOVE','NOTHING',300,20))
        self.assertEqual(values[-1],1.)
        router.reset_capture()
        router.handle(ui.InputEvent('MOUSEMOVE','NOTHING',-50,20))
        self.assertEqual(values[-1],1.)


if __name__=='__main__': unittest.main()
