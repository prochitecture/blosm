"""Common interaction and controls for whole-image and tiled viewers."""
import bpy

from ..viewport.browse import BrowseControls, navigation_fade
from ..viewport.session import Surface
from ..viewport.ui import PASS_THROUGH
from .interaction import SceneInteraction


class ImageryViewer(SceneInteraction, Surface):
    """The renderer owns its projection, acquisition and endpoint handoff."""
    scene_access = True
    motion = preview = controls = navigation = drag = None
    can_draw = True
    _local_lock = False

    @property
    def locked(self):
        return self.session.space.lock_camera if self.scene_access else self._local_lock

    def set_locked(self, value):
        if self.scene_access:
            self.session.space.lock_camera = value
        else:
            self._local_lock = value
        self.update_mode()

    @property
    def enabled(self):
        return self.ready and self.mode == 'OBJECT' and not self.locked

    def attach(self, session):
        super().attach(session)
        session.hide_view_controls(manage_camera_lock=self.scene_access)
        session.painter.prepare_browse_controls()
        self.mode = bpy.context.mode
        self.last_lock = self.locked
        self.controls = BrowseControls(
            self.move, session.request_close, lambda: self.opacity,
            self.set_opacity if self.scene_access and self.has_opacity else None,
            self.open_credit, self.retry_load, self.cancel_load,
            get_lock=lambda: self.locked, set_lock=self.set_locked)
        self.close, self.slider = self.controls.close, self.controls.slider

    @staticmethod
    def check_panorama_space(space):
        if space.lock_object or space.region_3d.lock_rotation or space.local_view:
            raise RuntimeError('Unlock the viewport and leave Local View before opening a panorama')

    def layout_controls(self, frame, attribution, *, pending, image=None):
        self.can_draw = self.controls.layout(
            frame.available, ready=self.ready, enabled=self.enabled, status=self.status,
            pending=pending and not self.motion, failed=self.failed, image=image,
            attribution=attribution,
            measure=lambda text, size=12: self.session.painter.measure(text, frame.scale, size))
        if not self.can_draw:
            self.controls.enabled = False
            self.controls.navigation.visible = False
            self.controls.navigation_alpha = 0.
            self.drag = None
            self.navigation.stop_motion()

    def pointer_leave(self):
        if self.controls.router.hover is not None:
            self.controls.router.hover = None
            self.session.invalidate()

    def update_mode(self):
        # The native checkbox can change independently of the overlay.
        if self.mode != bpy.context.mode or self.last_lock != self.locked:
            self.cancel_gesture()
            self.mode, self.last_lock = bpy.context.mode, self.locked
            if self.motion or (self.ready and self.target is not None and not self.enabled):
                self.cancel_load()
            self.mode_changed()
            self.refresh()

    def mode_changed(self):
        pass

    def handle(self, event):
        self.update_mode()
        if self.ready and not self.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return PASS_THROUGH
        if event.type == 'TAB':
            if self.motion or self.preview or (self.ready and self.target is not None):
                self.cancel_load()
            return PASS_THROUGH
        # A missing projection must never allow picking through an opaque screen.
        return self.handle_scene_input(event, moving=bool(self.motion or self.preview),
                                       blocked=not self.ready or not self.can_draw)

    @property
    def animating(self):
        return self.motion is not None or (self.ready and self.immersive and self.navigation.animating)

    def turn_around(self):
        if self.motion or not self.immersive or not self.enabled:
            return
        if self.target is not None:
            self.cancel_load()
        self.navigation.turn_around()
        self.session.request_animation()

    def animate(self, seconds):
        if self.ready and not self.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return
        self.update_mode()
        if self.motion:
            self.advance_move()
        elif self.ready and self.immersive and not self.locked:
            yaw = self.navigation.yaw
            if self.navigation.advance(seconds):
                self.look_changed(self.navigation.yaw != yaw)

    def look_changed(self, rotated):
        self.update_look()

    def update_navigation_fade(self):
        """Switch the inert navigation overlay only while fully transparent."""
        motion, ui = self.motion, self.controls
        incoming, ui.navigation_alpha = navigation_fade(
            motion.elapsed, motion.duration, continuing=motion.continuing,
            queued=motion.follow_up is not None)
        changed = incoming != ui.incoming
        ui.incoming = incoming
        return changed

    def detach(self, reason):
        self.cancel_gesture()
        if self.controls:
            self.controls.root.dispose()
