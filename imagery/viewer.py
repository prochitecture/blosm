"""One shared viewport session for camera backgrounds and immersive views."""
import bpy

from ..progressive import blender as runtime
from ..viewport.browse import Attribution
from .base import ImageryViewer
from .navigation import Cameras


class PhotoBrowser(ImageryViewer):
    """Owns the current capture and at most one requested replacement.

    The display adapter supplies view ownership, presentation and gestures.
    Keep the displayed source, attribution and visibility lease until the
    replacement has passed its final checks and is ready to display.
    """
    def __init__(self, provider, obj, *, immersive):
        self.provider = provider
        self.obj = obj
        self.identity = self.provider.key(obj)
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
        return self.provider.opacity(self.session.scene)

    def set_opacity(self, value):
        self.provider.set_opacity(self.session.scene, value)

    @property
    def has_opacity(self):
        return hasattr(self.provider, 'set_opacity')

    def open_credit(self):
        self.provider.open_credit(self.identity)

    def attach(self, session):
        super().attach(session)
        self.cameras = Cameras(session, self.provider)
        self.prepare_initial_view()
        if self.immersive:
            self.request(self.obj)
        else:
            # The ordinary photo operator already made the native undoable
            # camera/background change. Attaching the UI must not repeat it.
            self.ready = True
        self.refresh()
        self.tick(.004)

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

    def layout(self, frame):
        if frame is None:
            return
        self.resize_view(frame)
        caption = self.provider.caption(self.obj, self.image) if self.ready else ''
        self.layout_controls(frame, Attribution(self.provider.credit, caption),
                             pending=self.target is not None,
                             image=None if self.immersive and not self.motion else self.photo_rect(frame))

    def mode_changed(self):
        if self.mode == 'OBJECT':
            self.settle_preview()

    def move(self, key):
        if not self.enabled:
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
        self.image_ticket = self.session.ticket(self.provider.key(obj))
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
        """Return an available photo, or None while queued/downloading."""
        if self.task is not None:
            if self.controller is runtime.active:
                return None
            if self.task.job.cancelled:
                raise RuntimeError('Photo download cancelled')
            if self.task.job.error or self.task.image is None:
                raise RuntimeError(self.task.result_error or 'Photo download failed')
            return self.task.image
        image = self.provider.cached_image(self.image_ticket.key)
        if image is not None:
            return image
        if runtime.is_busy():
            self.status = 'Queued until the current Blosm import finishes…'
        elif self.mode != 'OBJECT':
            self.status = 'Waiting for Object Mode to load the photo…'
        else:
            self.task, self.controller = self.provider.start_load(bpy.context, self.target)
            self.status = 'Downloading photo...'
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
            if not image.has_data or self.provider.image_key(image) != self.image_ticket.key:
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
        super().detach(reason)
        self.cameras = None
