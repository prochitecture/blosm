"""Tiled panorama surface with optional scene projection and transparency."""
import math
from urllib.error import HTTPError

import bpy
import blf
import imbuf
from mathutils import Matrix

from ..downloads.transport import DownloadTransport
from ..viewport.browse import BrowseControls
from ..viewport.navigation import PanoramaControls
from ..viewport.session import Surface
from ..viewport.ui import ClickDrag, HANDLED, PASS_THROUGH, Rect
from . import opacity, set_opacity
from .interaction import SceneInteraction
from .placement import PanoramaPlacement
from .pyramid import detail
from .stream import Stream
from .tile_draw import Projector, update_mask, upload


def project(page, navigation, frame, *, preview=False):
    """Transform the upright viewer rays into the possibly rolled capture."""
    spec = page.spec
    capture = PanoramaControls()
    capture.yaw, capture.pitch = spec.heading, spec.pitch
    rotation = Matrix(capture.matrix()) @ Matrix.Rotation(-spec.roll, 3, 'Z')
    local = rotation.transposed() @ Matrix(navigation.matrix())
    axes = tuple(local.col[0]), tuple(local.col[1]), tuple(-local.col[2])
    a = frame.available
    height = max(1., a.height*frame.scale)
    width = max(1., a.width*frame.scale)
    sy = math.tan(navigation.fov/2)
    page.rays = [tuple(x*scale for x in axis)
                 for axis, scale in zip(axes, (sy*width/height, sy, 1.))]
    page.update({} if preview else detail(spec, axes, width, height, navigation.fov))


class TiledViewer(SceneInteraction, Surface):
    immersive = True
    requires_object_mode = True
    close_label = 'Exit panorama'

    def __init__(self, provider, source):
        self.provider, self.source = provider, source
        self.navigation = PanoramaControls()
        self.controls = self.stream = self.projector = self.drag = None
        self.target = self.blend = None
        self.status = ''
        self.locked = self.failed = self.loading = False
        self.placement = None

    @property
    def ready(self):
        return self.stream.current is not None

    @property
    def animating(self):
        return self.navigation.animating or self.blend is not None

    @property
    def preparing(self):
        return bool(self.stream and self.stream.pending)

    def attach(self, session):
        super().attach(session)
        self.mode = bpy.context.mode
        if not hasattr(imbuf.types.ImBuf, 'with_buffer'):
            raise RuntimeError('This Blender version lacks in-memory tile pixel access')
        origin = getattr(self.source, 'scene_origin', None)
        if origin is not None:
            space = session.space
            if space.lock_object or space.region_3d.lock_rotation or space.local_view:
                raise RuntimeError('Unlock the viewport and leave Local View before opening a panorama')
            self.placement = PanoramaPlacement(bpy.context, origin)
            self.locked = space.lock_camera
        session.hide_view_controls(manage_camera_lock=self.placement is not None)
        session.painter.prepare_browse_controls()
        self.projector = Projector()
        self.controls = BrowseControls(self.move, session.request_close,
            lambda: opacity(session.scene),
            (lambda value: set_opacity(session.scene, value)) if self.placement else None,
            self.credit, self.retry, self.cancel, get_lock=lambda: self.locked, set_lock=self.lock)
        settings = session.scene.blosm
        workers = settings.downloadWorkers if settings.concurrentDownloads else 1
        self.stream = Stream(self.source, DownloadTransport(max_requests=workers,
                             max_bytes=4 << 20, max_buffer_bytes=16 << 20), upload)
        self.move(None)

    def credit(self):
        current = self.stream.current
        if current and current.spec.report_url:
            bpy.ops.wm.url_open(url=current.spec.report_url)

    def pointer_leave(self):
        if self.controls.router.hover:
            self.controls.router.hover = None
            self.session.invalidate()

    def update_mode(self):
        if not self.placement:
            return
        if self.locked != self.session.space.lock_camera:
            self.lock(self.session.space.lock_camera)
        if self.mode != bpy.context.mode:
            self.mode = bpy.context.mode
            self.cancel_gesture()
            if self.loading and self.ready:
                self.cancel()
            else:
                self.refresh()

    def update_look(self):
        self.refresh()

    def lock(self, value):
        self.locked = value
        if self.placement:
            self.session.space.lock_camera = value
        self.cancel_gesture()
        if value and self.loading and self.stream.current:
            self.cancel()
        self.refresh()

    def retry(self):
        if self.failed:
            self.move(self.target)

    def cancel(self):
        self.stream.cancel()
        self.loading = self.failed = False
        self.blend = self.target = None
        self.status = ''
        self.refresh()

    def move(self, key):
        if (self.locked and self.stream.current) or self.blend is not None or (self.loading and key == self.target):
            return
        self.cancel_gesture()
        self.loading, self.failed = True, False
        self.target = key
        self.status = 'Loading panorama…'
        try:
            self.stream.start(key)
        except Exception as exc:
            self.fail(exc)
        self.refresh()
        self.session.next_poll = 0.
        self.session.request_animation()

    def fail(self, exc):
        self.stream.cancel()
        self.failed, self.loading = True, False
        self.blend = None
        self.status = 'Could not load panorama'
        if isinstance(exc, HTTPError):
            # Only the source knows how to interpret its service's error codes.
            # Keep Retry available even for malformed bodies or faulty providers.
            explain = getattr(self.source, 'http_error', None)
            if explain:
                try:
                    label = explain(exc.code, exc.read(65536))
                    if isinstance(label, str) and label and label.isprintable():
                        self.status = label
                except Exception:
                    pass
            self.status += ' (HTTP %d)' % exc.code
        # The provider may include credentials in exception text. Never echo it.

    def tick(self, budget_seconds):
        if self.session.projection and not self.session.projection.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return .2
        self.update_mode()
        if self.failed:
            return .2
        try:
            changed = self.stream.step(budget_seconds)
            page = self.stream.incoming
            if page and page.ready and self.blend is None:
                if self.placement:
                    self.placement.locate(page)
                if self.stream.current:
                    self.blend = 0.
                    self.status = ''
                    self.cancel_gesture()
                    self.session.request_animation()
                else:
                    self.navigation.yaw = page.spec.heading
                    self.finish_move()
                self.refresh()
                if self.placement:
                    self.placement.establish_origin()
            elif changed:
                if self.stream.current and not self.loading:
                    self.status = 'Some details unavailable' if self.stream.current.failed else ''
                self.refresh(reproject=False)
        except Exception as exc:
            self.fail(exc)
            self.refresh()
        return .01 if self.preparing else .05

    def finish_move(self):
        self.stream.accept()
        # A projected panorama can stay open during native mesh selection.
        # Standalone providers keep their independent Object Mode surface.
        self.requires_object_mode = self.placement is None
        self.blend = self.target = None
        self.loading = False
        self.status = ''

    def animate(self, seconds):
        if self.blend is not None:
            self.blend += seconds/.36
            if self.blend >= 1.:
                self.finish_move()
                self.refresh()
            else:
                self.apply_view()
                self.session.invalidate()
        elif self.navigation.advance(seconds):
            self.refresh()

    def turn_around(self):
        if not self.locked and self.blend is None:
            self.navigation.turn_around()
            self.session.request_animation()

    def layout(self, frame):
        a = frame.available
        self.navigation.resize(a.width, a.height)
        self.refresh()

    @property
    def weight(self):
        t = self.blend or 0.
        return t*t*(3.-2.*t)

    def apply_view(self):
        """Match Blender's frustum to the usable rectangle, including sidebar offsets."""
        if not self.placement or not self.stream.current:
            return
        frame = self.session.frame
        a = frame.available
        if min(a.width, a.height) < 1:
            return
        page = self.stream.current
        position, angle = page.position, page.convergence
        if self.blend is not None:
            target = self.stream.incoming
            position = position.lerp(target.position, self.weight)
            angle += self.weight * math.remainder(target.convergence-angle, math.tau)
        nav = self.navigation
        rotation = Matrix.Rotation(angle, 3, 'Z') @ Matrix(nav.matrix())
        fov = 2*math.atan(math.tan(nav.fov/2)*frame.region.height/a.height)
        self.session.project_camera(position, rotation.to_quaternion(), fov,
                                    a.x+a.width/2, a.y+a.height/2)

    def refresh(self, *, reproject=True):
        frame = self.session.frame
        if not frame:
            return
        page = self.stream.current
        nav = self.navigation
        if page and reproject:
            self.apply_view()
            project(page, nav, frame)
            if self.blend is not None:
                project(self.stream.incoming, nav, frame, preview=True)
            self.session.next_poll = 0.
        ready = page is not None
        if ready and self.placement:
            update_mask(page)
        enabled = ready and self.mode == 'OBJECT' and not self.locked and self.blend is None
        moves, bearings = page.spec.directions(nav.yaw) if enabled else ({}, {})
        self.controls.set_moves(moves, '', bearings=bearings,
                                turn_in_place=self.turn_around if enabled else None)
        report = ready and page.spec.report_url
        a = frame.available
        compact = self.placement and a.width < 468
        link = 'Report a problem' if compact else 'Report a problem with this image'
        self.controls.layout(a, ready=ready, enabled=enabled,
            credit=link if report else '',
            credit_width=168 if compact else 252, caption='', status=self.status,
            pending=self.loading or self.failed, failed=self.failed)
        if not report:
            self.controls.credit.visible = False
            self.controls.source_box = Rect(0,0,0,0)
        if page:
            credits = [page.spec.copyright]
            if self.blend is not None and self.stream.incoming.spec.copyright not in credits:
                credits.append(self.stream.incoming.spec.copyright)
            self.attribution = '   '.join(filter(None, (getattr(self.provider, 'brand', self.provider.name), *credits)))
            blf.size(0, 12*frame.scale)
            width = 24+blf.dimensions(0, self.attribution)[0]/frame.scale
            y = a.y+12
            x = a.x+12
            if self.controls.slider.visible:
                x = a.x+a.width-width-12
                y += self.controls.toolbar.height+5
            if report and (self.controls.slider.visible or a.width < width+36+self.controls.source_box.width):
                y = self.controls.source_box.y+self.controls.source_box.height+4
            self.credit_box = Rect(x, y, width, 28)
            self.can_draw = (a.width >= width+24 and a.height >= y-a.y+103
                             and (not report or (self.controls.credit.visible and a.width >= (192 if compact else 276))))
            self.controls.obstacles.append(self.credit_box)
            self.controls.image = None
            self.controls.fit_ground(a)
        self.session.invalidate()

    def handle(self, event):
        # Let Blender toggle its sidebar. Session.update_layout will resize
        # the panorama as the available viewport changes.
        if event.type == 'N' and not (event.ctrl or event.shift or event.alt):
            return PASS_THROUGH
        self.update_mode()
        if self.placement and self.ready and self.can_draw:
            if not self.session.projection or not self.session.projection.owns_view():
                self.session.request_close('VIEW_CHANGED')
                return PASS_THROUGH
            if event.type == 'TAB':
                if self.loading:
                    self.cancel()
                return PASS_THROUGH
            return self.handle_scene_input(event, moving=self.blend is not None,
                                           credit=self.credit_box)
        # Opaque standalone viewers cannot pick through to the scene.
        if self.drag and event.type in ('MOUSEMOVE', 'LEFTMOUSE'):
            delta = self.drag.move(event.x, event.y)
            if delta and self.navigation.drag(*delta):
                self.refresh()
            if event.type == 'LEFTMOUSE' and event.value == 'RELEASE':
                self.drag = None
            return HANDLED
        if self.controls.handle(event) == HANDLED:
            return HANDLED
        if self.stream.current and not self.locked and self.blend is None:
            if event.type == 'LEFTMOUSE' and event.value == 'PRESS':
                self.navigation.stop_motion()
                self.drag = ClickDrag(event, 2.)
            elif event.type in {'WHEELUPMOUSE','WHEELDOWNMOUSE','NUMPAD_PLUS','NUMPAD_MINUS'} and event.value == 'PRESS':
                self.navigation.wheel(1 if event.type in {'WHEELUPMOUSE','NUMPAD_PLUS'} else -1)
                self.session.request_animation()
        if event.type in {'MOUSEMOVE','MIDDLEMOUSE','LEFTMOUSE','RIGHTMOUSE','WHEELUPMOUSE',
                          'WHEELDOWNMOUSE','NUMPAD_PLUS','NUMPAD_MINUS','TRACKPADPAN','TRACKPADZOOM'}:
            return HANDLED
        if event.value == 'PRESS':
            self.session.request_close()
        return PASS_THROUGH

    def draw(self, frame, painter):
        if self.session.projection and not self.session.projection.owns_view():
            return
        a, page = frame.available, self.stream.current
        if not self.placement or not page or not self.can_draw:
            painter.backdrop((.04,.04,.04,1.))
        if page:
            if self.can_draw:
                alpha = opacity(self.session.scene) if self.placement else 1.
                # Source-over twice must leave the scene weight at 1-alpha.
                incoming = self.weight*alpha
                if alpha > incoming:
                    self.projector.draw(frame, page, (alpha-incoming)/(1.-incoming))
                if incoming:
                    self.projector.draw(frame, self.stream.incoming, incoming)
                box = self.credit_box
                painter.panel(box)
                painter.text(self.attribution, box.x+10, box.y+9, size=12, color=painter.theme.panel.text)
            else:
                painter.label(a, 'Enlarge the viewport to show the panorama')
        self.controls.draw(painter)

    def detach(self, reason):
        self.cancel_gesture()
        if self.stream:
            self.stream.close()
        if self.controls:
            self.controls.root.dispose()
        self.placement = None
        self.source = self.stream = self.projector = None
