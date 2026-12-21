"""Shared Blender selection, navigation and editing gestures for scene viewers."""
import bpy

from ..viewport.ui import ClickDrag, HANDLED, PASS_THROUGH


class SceneInteraction:
    """A viewer supplies navigation, controls and update_look for its projection."""

    @property
    def capturing(self):
        return self.drag is not None or self.controls.router.capture is not None

    def cancel_gesture(self):
        self.drag = None
        if self.navigation is not None:
            self.navigation.stop_motion()
        if self.controls:
            self.controls.router.reset_capture()

    def drag_look(self, x, y):
        if self.ready and not self.locked and self.navigation.drag(x, y):
            self.update_look()

    def handle_scene_input(self, event, *, moving, credit=None):
        # The tiled attribution label is drawn outside BrowseControls. Respect
        # any existing capture even when releasing over this extra rectangle.
        if (credit and not self.capturing and event.type == 'LEFTMOUSE'
                and credit.contains(event.x, event.y)):
            return HANDLED
        if moving:
            # Keep the overlay responsive. Do not select or transform objects
            # through a moving projection or let native gestures move the eye.
            if self.controls.handle(event)==HANDLED or event.type in {
                    'LEFTMOUSE','MIDDLEMOUSE','WHEELUPMOUSE','WHEELDOWNMOUSE',
                    'TRACKPADPAN','TRACKPADZOOM','NDOF_MOTION','G','R','S'}:
                return HANDLED
            return PASS_THROUGH
        if self.locked:
            # Keep the projection fixed. Native selection, box selection and
            # mesh transforms still receive their usual mouse and key events.
            if self.mode=='EDIT_MESH' and event.ctrl and event.type in {'NUMPAD_PLUS','NUMPAD_MINUS'}:
                return PASS_THROUGH  # Select More/Less
            if event.type in {'MIDDLEMOUSE','TRACKPADPAN','TRACKPADZOOM','MOUSEROTATE',
                    'MOUSESMARTZOOM','NDOF_MOTION','WHEELUPMOUSE','WHEELDOWNMOUSE',
                    'WHEELINMOUSE','WHEELOUTMOUSE','NUMPAD_PLUS','NUMPAD_MINUS',
                    'NUMPAD_0','NUMPAD_1','NUMPAD_2','NUMPAD_3','NUMPAD_4','NUMPAD_5',
                    'NUMPAD_6','NUMPAD_7','NUMPAD_8','NUMPAD_9','NUMPAD_PERIOD',
                    'NUMPAD_SLASH','HOME','ACCENT_GRAVE','UP_ARROW','DOWN_ARROW','LEFT_ARROW','RIGHT_ARROW'}:
                return HANDLED
            if event.shift and (event.type=='B' or (event.type=='F' and self.mode=='OBJECT')):
                return HANDLED
            return self.controls.handle(event)
        # A canvas drag owns its release even when crossing a toolbar button.
        if not self.immersive:
            # Blender retains its native framing, zoom, selection and editing.
            return self.controls.handle(event)
        if self.drag is not None and event.type==self.drag.press.type and event.value=='RELEASE':
            gesture=self.drag
            self.drag=None
            # Use the final position too if Blender coalesced the last move.
            delta=gesture.move(event.x,event.y)
            if delta is not None:self.drag_look(*delta)
            if (gesture.press.type=='LEFTMOUSE' and gesture.release(event.x,event.y)
                    and self.session.frame.available.contains(event.x,event.y)
                    and not self.controls.covers(event.x,event.y)
                    and not (credit and credit.contains(event.x,event.y))):
                press=gesture.press
                self.session.select_object(press.x,press.y,toggle=press.shift)
            return HANDLED
        if self.drag is not None and event.type=='MOUSEMOVE':
            delta=self.drag.move(event.x,event.y)
            if delta is not None:self.drag_look(*delta)
            return HANDLED
        if self.controls.handle(event)==HANDLED: return HANDLED
        look_button='LEFTMOUSE' if self.mode=='OBJECT' else 'MIDDLEMOUSE'
        if event.type==look_button:
            if self.controls.covers(event.x,event.y):return HANDLED
            if event.value=='PRESS':
                # Picking starts against the currently displayed projection.
                self.navigation.stop_motion()
                # Match Blender's mouse drag threshold in physical pixels,
                # while the shared input/UI API uses logical coordinates.
                threshold=bpy.context.preferences.inputs.drag_threshold_mouse/self.session.frame.scale
                self.drag=ClickDrag(event,threshold)
            return HANDLED
        # Mesh selection, sculpt/paint strokes, and transforms belong to native
        # tools in non-Object modes. Middle-drag remains fixed-eye panorama look.
        if self.mode!='OBJECT' and event.type=='LEFTMOUSE':
            if event.value=='PRESS':self.navigation.stop_motion()
            return PASS_THROUGH
        if event.type in {'WHEELUPMOUSE','WHEELDOWNMOUSE','NUMPAD_PLUS','NUMPAD_MINUS'}:
            if self.mode!='OBJECT' and (event.ctrl or event.shift or event.alt): return PASS_THROUGH
            if self.ready and event.value=='PRESS':
                was_animating=self.animating
                self.navigation.wheel(1 if event.type in {'WHEELUPMOUSE','NUMPAD_PLUS'} else -1)
                if self.animating and not was_animating:self.session.request_animation()
            return HANDLED
        # Navigation that would move the eye is owned by this surface. Object
        # Mode transforms exit first; editing/brush shortcuts stay native.
        if event.type in {'MIDDLEMOUSE','TRACKPADPAN','TRACKPADZOOM','NDOF_MOTION'}: return HANDLED
        if event.value=='PRESS' and event.type in {'NUMPAD_0','NUMPAD_1','NUMPAD_2',
                'NUMPAD_3','NUMPAD_4','NUMPAD_5','NUMPAD_6','NUMPAD_7','NUMPAD_8',
                'NUMPAD_PERIOD','HOME','ACCENT_GRAVE'}:
            self.session.request_close()
        if self.mode=='OBJECT' and event.value=='PRESS' and event.type in {'G','R','S'}:
            self.session.request_close()
        if self.mode=='OBJECT' and event.type=='F' and event.value=='PRESS' and event.shift:self.session.request_close()
        return PASS_THROUGH
