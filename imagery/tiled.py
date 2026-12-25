"""Tiled panorama surface with optional scene projection and transparency."""
import math
from urllib.error import HTTPError

import bpy
import imbuf
from mathutils import Matrix

from ..downloads.preview import PreviewTransport as DownloadTransport
from ..downloads.admission import Busy
from ..viewport.browse import Attribution
from ..viewport.navigation import PanoramaControls
from ..viewport.transition import Transition
from . import opacity, set_opacity
from .base import ImageryViewer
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


class TiledViewer(ImageryViewer):
    has_opacity = True
    immersive = True
    requires_object_mode = True
    close_label = 'Exit panorama'

    def __init__(self, provider, source):
        self.provider, self.source = provider, source
        self.navigation = PanoramaControls()
        self.controls = self.stream = self.projector = self.drag = None
        self.target = self.motion = None
        self.status = ''
        self.failed = self.loading = False
        self.placement = None

    @property
    def ready(self):
        return self.stream.current is not None

    @property
    def opacity(self):
        return opacity(self.session.scene) if self.scene_access else 1.

    def set_opacity(self, value):
        set_opacity(self.session.scene, value)

    def owns_view(self):
        projection = self.session.projection
        return not self.scene_access or (projection and projection.owns_view())

    @property
    def preparing(self):
        return bool(self.stream and self.stream.pending)

    def attach(self, session):
        if not hasattr(imbuf.types.ImBuf, 'with_buffer'):
            raise RuntimeError('This Blender version lacks in-memory tile pixel access')
        origin = getattr(self.source, 'scene_origin', None)
        if origin is not None:
            self.check_panorama_space(session.space)
            self.placement = PanoramaPlacement(bpy.context, origin)
        self.scene_access = self.placement is not None
        self.requires_object_mode = not self.scene_access
        super().attach(session)
        self.projector = Projector()
        settings = session.scene.blosm
        workers = settings.downloadWorkers if settings.concurrentDownloads else 1
        self.stream = Stream(self.source, DownloadTransport(max_requests=workers,
                             max_bytes=4 << 20, max_buffer_bytes=16 << 20), upload)
        self.move(None)

    def open_credit(self):
        current = self.stream.current
        if current and current.spec.report_url:
            bpy.ops.wm.url_open(url=current.spec.report_url)

    def update_look(self):
        self.refresh()

    def retry_load(self):
        if self.failed:
            self.move(self.target)

    def cancel_load(self):
        self.stream.cancel()
        self.loading = self.failed = False
        self.motion = self.target = None
        self.status = ''
        self.refresh()

    def move(self, key):
        if (self.ready and not self.enabled) or self.motion is not None or (self.loading and key == self.target):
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
        reset = getattr(self.stream.transport,'reset',None)
        if reset:
            reset()
            self.stream.pending.clear()
        self.failed, self.loading = True, False
        self.motion = None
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
            if page and page.ready and self.motion is None:
                if self.placement:
                    self.placement.locate(page)
                if self.stream.current:
                    self.motion = Transition(self.stream.current, page, .36)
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
        except Busy:
            if self.stream.transport.interrupted:
                self.fail(Busy())
                self.refresh()
            return .2
        except Exception as exc:
            self.fail(exc)
            self.refresh()
        return .01 if self.preparing else .05

    def finish_move(self):
        self.stream.accept()
        self.motion = self.target = None
        self.loading = False
        self.status = ''

    def advance_move(self):
        if self.motion.advance():
            self.finish_move()
            self.refresh()
        elif self.update_navigation_fade():
            self.refresh(reproject=False)
            self.apply_view()
        else:
            self.apply_view()
            self.session.invalidate()

    def layout(self, frame):
        a = frame.available
        self.navigation.resize(a.width, a.height)
        self.refresh()

    @property
    def weight(self):
        return self.motion.weight if self.motion else 0.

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
        if self.motion is not None:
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
            if self.motion is not None:
                project(self.stream.incoming, nav, frame, preview=True)
            self.session.next_poll = 0.
        ready = page is not None
        if ready and self.placement:
            update_mask(page)
        ui = self.controls
        ui.set_shortcuts({} if self.motion else None)
        if self.motion:
            self.update_navigation_fade()
        endpoint = self.motion.target if ui.incoming else page
        moves, bearings = endpoint.spec.directions(nav.yaw) if self.enabled else ({}, {})
        ui.set_moves(moves, '', bearings=bearings,
                     turn_in_place=self.turn_around if self.enabled else None)
        info = self.attribution(page) if ready else Attribution()
        self.layout_controls(frame, info, pending=self.loading or self.failed)
        self.session.invalidate()

    def attribution(self, page):
        spec = page.spec
        credits = [spec.copyright]
        if self.motion and self.motion.target.spec.copyright not in credits:
            credits.append(self.motion.target.spec.copyright)
        brand = getattr(self.provider, 'brand', self.provider.name)
        text = '   '.join(filter(None, (brand, *credits)))
        action, compact = getattr(self.provider, 'report_labels', ('Report a problem', 'Report'))
        return Attribution(action if spec.report_url else '', spec.date or '',
                           compact if spec.report_url else '', text, required=True, as_link=bool(spec.report_url))

    def draw(self, frame, painter):
        if self.session.projection and not self.session.projection.owns_view():
            return
        a, page = frame.available, self.stream.current
        if not self.placement or not page or not self.can_draw:
            painter.backdrop((.04,.04,.04,1.))
        if page:
            if self.can_draw:
                alpha = self.opacity
                # Source-over twice must leave the scene weight at 1-alpha.
                incoming = self.weight*alpha
                if alpha > incoming:
                    self.projector.draw(frame, page, (alpha-incoming)/(1.-incoming))
                if incoming:
                    self.projector.draw(frame, self.stream.incoming, incoming)
                if self.motion:
                    self.motion.first_draw()
            else:
                painter.label(a, 'Enlarge the viewport to show the panorama')
        self.controls.draw(painter)

    def detach(self, reason):
        super().detach(reason)
        self.motion = None
        if self.stream:
            self.stream.close()
        self.placement = None
        self.source = self.stream = self.projector = None
