"""One viewport session for Mapillary camera backgrounds and immersive views."""
import bpy

from ..downloads.diagnostics import redact_text
from ..progressive import blender as runtime
from ..viewport.browse import BrowseControls, navigation_fade
from ..viewport.session import Surface
from . import photo
from .navigation import Cameras, date_label
from .tiles import identifier


class PhotoBrowser(Surface):
    """Owns the current capture and at most one requested replacement.

    The display adapter supplies view ownership, presentation and gestures.
    Keep the displayed source, attribution and visibility lease until the
    replacement has passed its final checks and is ready to display.
    """
    def __init__(self, obj, *, immersive):
        self.obj = obj
        self.identity = identifier(obj['mapillary_image_id'])
        self.immersive = immersive
        self.ready = self.failed = False
        self.status = ''
        self.task = self.controller = self.target = self.image_ticket = None
        self.motion = None
        self.mode = self.controls = None

    @property
    def close_label(self):
        return 'Exit panorama' if self.immersive else 'Exit viewer'

    @property
    def opacity(self):
        return photo.opacity(self.session.scene)

    def set_opacity(self, value):
        photo.set_opacity(self.session.scene, value)

    @property
    def locked(self):
        return self.session.space.lock_camera

    def set_locked(self, value):
        self.session.space.lock_camera = value
        self.update_mode()

    def open_credit(self):
        bpy.ops.wm.url_open(url='https://www.mapillary.com/app/?pKey='+self.identity)

    def attach(self, session):
        super().attach(session)
        session.hide_view_controls(manage_camera_lock=True)
        session.painter.prepare_browse_controls()
        self.cameras = Cameras(session)
        self.controls = BrowseControls(self.move, session.request_close, lambda: self.opacity,
                                       self.set_opacity, self.open_credit, self.retry_load,
                                       self.cancel_load, get_lock=lambda: self.locked, set_lock=self.set_locked)
        self.close, self.slider = self.controls.close, self.controls.slider
        self.mode = bpy.context.mode
        self.last_lock = self.locked
        photo.clear_pending()
        self.prepare_initial_view()
        if self.immersive:
            self.request(self.obj)
        else:
            # The ordinary photo operator already made the native undoable
            # camera/background change. Attaching the UI must not repeat it.
            self.ready = True
        self.refresh()
        self.tick(.004)

    def update_navigation_fade(self):
        """Only change the displayed choices once the outgoing group is transparent."""
        motion, ui = self.motion, self.controls
        incoming, ui.navigation_alpha = navigation_fade(
            motion.elapsed, motion.duration, continuing=motion.continuing,
            queued=motion.follow_up is not None)
        changed = incoming != ui.incoming
        ui.incoming = incoming
        return changed

    def refresh(self):
        if self.session.closed:
            return
        if self.ready:
            cursor = self.image_ticket.key if self.target is not None and not self.failed else None
            if self.motion:
                # The shortcut cursor can already be another step ahead. Freeze
                # the outgoing strip and fade in the actual destination's choices.
                cursor = self.motion.follow_up or cursor
                self.controls.set_shortcuts(self.cameras.choices(self.obj, self.yaw, cursor)[0])
                self.update_navigation_fade()
                if self.controls.incoming:
                    target = self.motion.target
                    yaw = target.navigation.yaw if target.navigation else None
                    self.controls.set_moves(*self.cameras.choices(target.obj, yaw),
                                            turn_in_place=self.turn_around if target.navigation else None)
            else:
                self.controls.set_shortcuts()
                self.controls.set_moves(*self.cameras.choices(self.obj, self.yaw, cursor),
                                        turn_in_place=self.turn_around if self.immersive else None)
        if self.session.frame:
            self.layout(self.session.frame)
        self.session.invalidate()

    @property
    def toolbar(self):
        return self.controls.toolbar

    def pointer_leave(self):
        if self.controls.router.hover is not None:
            self.controls.router.hover = None
            self.session.invalidate()

    def layout(self, frame):
        if frame is None:
            return
        self.resize_view(frame)
        creator = self.image.get('mapillary_creator','') if self.ready else ''
        caption = '  ·  '.join(part for part in (date_label(self.obj), creator) if part)
        self.controls.layout(frame.available, ready=self.ready,
            enabled=self.ready and self.mode=='OBJECT' and not self.locked,
            credit='Mapillary · CC-BY-SA', caption=caption, status=self.status,
            pending=self.target is not None and not self.motion, failed=self.failed,
            image=None if self.immersive and not self.motion else self.photo_rect(frame))

    def update_mode(self):
        # Sync Blender's native checkbox on input and idle ticks alike. The
        # cached value only detects transitions. The viewport owns the setting.
        if self.mode != bpy.context.mode or self.last_lock != self.locked:
            self.cancel_gesture()
            self.mode = bpy.context.mode
            self.last_lock = self.locked
            if self.motion or (self.locked and self.ready and self.target is not None):
                self.stop_load()
            if self.mode == 'OBJECT':
                self.settle_preview()
            self.refresh()

    def move(self, key):
        if not self.ready or self.mode != 'OBJECT' or self.locked:
            return
        if self.motion:
            self.motion.request(key)
            self.refresh()
            return
        if self.image_ticket and not self.failed and self.image_ticket.key == key:
            return  # repeated spatial input while the same image is in flight
        if self.immersive:
            self.cancel_gesture()
        if key == self.identity:
            self.cancel_load()
            return
        obj = self.cameras.destination(key)
        if obj is None:
            self.cancel_load()
            self.status = 'Camera no longer available. Updating navigation…'
            self.refresh()
            return
        self.request(obj)
        self.poll_load()
        self.refresh()

    def request(self, obj):
        self.stop_load()
        self.target = obj
        self.image_ticket = self.session.ticket(identifier(obj['mapillary_image_id']))
        self.status = 'Loading photo…'

    def stop_load(self):
        if self.motion:
            self.abort_move()
        self.session.generation += 1
        if self.controller is not None and runtime.active is self.controller:
            self.controller.close(silent=True)
        self.target = self.task = self.controller = self.image_ticket = None
        self.failed = False
        self.status = ''

    def cancel_load(self):
        self.stop_load()
        self.settle_preview()
        self.refresh()

    def retry_load(self):
        if self.ready:
            self.move(self.image_ticket.key)
        else:
            self.request(self.obj)
            self.refresh()

    def acquire(self):
        """Return a packed photo, or None while queued/downloading."""
        if self.task is not None:
            if self.controller is runtime.active:
                return None
            if self.task.job.cancelled:
                raise RuntimeError('Photo download cancelled')
            if self.task.job.error or self.task.image is None:
                raise RuntimeError(self.task.result_error or 'Photo download failed')
            return self.task.image
        image = photo.cached_image(self.image_ticket.key)
        if image is not None:
            return image
        if runtime.is_busy():
            self.status = 'Queued until the current Blosm import finishes…'
        elif self.mode != 'OBJECT':
            self.status = 'Waiting for Object Mode to load the photo…'
        else:
            from ..app.blender import app
            prefs = bpy.context.preferences.addons.get(app.addonName)
            token = photo.get_token(prefs.preferences.mapillaryAccessToken if prefs else '')
            try:
                self.task = photo.PhotoImport(bpy.context, self.target, token,
                                              activate=False, report_result=False)
                self.controller = runtime.start(self.task, bpy.context)
                self.status = 'Downloading photo…'
            except Exception as exc:
                if self.task is not None:
                    self.task.cancel()
                raise RuntimeError(redact_text(exc, headers={'Authorization':'OAuth '+token}
                                               if token else {})) from None
        return None

    def poll_load(self):
        if self.target is None or self.failed or self.motion:
            return
        try:
            if self.ready and self.cameras.destination(self.image_ticket.key) != self.target:
                self.stop_load()
                self.settle_preview()
                self.status = 'Destination hidden or removed. Updating navigation…'
                return
            if self.ready and self.mode != 'OBJECT':
                self.status = 'Return to Object Mode to change cameras'
                return
            image = self.acquire()
            if image is None or not self.session.accepts(self.image_ticket):
                return
            if not image.has_data or image.get('mapillary_image_id') != self.image_ticket.key:
                raise RuntimeError('The requested photo is no longer available')
            if self.ready and self.begin_move(image):
                return
            self.publish(image)
        except (ValueError, RuntimeError, ReferenceError) as exc:
            if self.motion:
                self.abort_move()
            self.settle_preview()
            self.failed = True
            self.status = str(exc) or 'Could not open photo'

    def publish(self, image, *, preview=False):
        self.present(self.target, image, preview=preview)
        self.obj, self.identity = self.target, self.image_ticket.key
        self.ready = True
        self.motion = None
        self.stop_load()

    @property
    def preparing(self):
        return self.cameras is not None and self.cameras.build is not None

    def tick(self, budget_seconds):
        self.update_mode()
        self.validate()
        if self.ready and not self.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return .2
        previous = self.status
        self.poll_load()
        changed = self.cameras.advance(self.obj, self.visibility is not None, budget_seconds)
        if changed and self.target is None:
            self.status = ''
        if changed or previous != self.status:
            self.refresh()
        if self.preparing:
            return .01
        if self.target is not None and not self.failed:
            return .05
        return .2

    def detach(self, reason):
        self.stop_load()
        if self.controls:
            self.controls.root.dispose()
        self.cameras = None
