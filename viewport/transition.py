"""One elapsed-time transition and one optional follow-up, driven by Session."""
import math
import time
import uuid


class Transition:
    """Keep the live endpoints separate from the most recent navigation intent.

    Create this after both endpoints are usable. The host can wake less often
    than requested, so sample a monotonic clock rather than accumulating the
    host's bounded input deltas. A layout refresh can reuse the current weight.
    """
    def __init__(self, source, target, duration, *, clock=time.monotonic):
        self.source, self.target = source, target
        self.duration = max(0., duration)
        self.clock = clock
        self.started = self.sampled = clock()
        self.presented = False
        self.elapsed = 0.
        self.continuing = False  # Direct handoff from a previous move.
        self.weight = 0. if self.duration else 1.
        self.follow_up = None

    def request(self, key):
        """Replace the pending intent without acquiring a third endpoint."""
        self.follow_up = None if key == self.target.key else key

    def advance(self):
        if self.duration:
            self.sampled = self.clock()
            self.elapsed = max(0., min(self.duration, self.sampled-self.started))
            t = self.elapsed/self.duration
            self.weight = t*t*(3.-2.*t)
        return self.weight == 1.

    def first_draw(self):
        """Exclude time spent preparing the first visible frame, once only."""
        if not self.presented:
            self.started += max(0., self.clock()-self.sampled)
            self.presented = True


def perspective(space, position, rotation, vertical_fov):
    """Move the virtual eye and match vertical FOV using Blender's projection."""
    from mathutils import Vector
    rv = space.region_3d
    rv.view_perspective = 'PERSP'
    rv.view_rotation = rotation
    rv.view_distance = 10.
    rv.view_location = position + rotation @ Vector((0,0,-10.))
    rv.update()
    # Blender's viewport sensor fits the larger dimension. Recalibrate on
    # every resize, independently of any source camera sensor settings.
    actual = rv.window_matrix[1][1]
    if actual > 0:
        wanted = 1./math.tan(vertical_fov/2)
        space.lens = max(1., min(250., space.lens*wanted/actual))
    rv.update()


class CameraProjection:
    """An off-axis frustum for one viewport. Never link the proxy to a scene.

    PERSP always puts the principal point at the center of the whole WINDOW.
    Rotating the view to simulate a shift changes perspective. Use Blender's
    own camera offset so the scene and the image agree across the frame.
    """
    # A user edit in a different editor can record an undo step while moving.
    # Blender includes even zero-user IDs in those snapshots. Identify just our
    # own pair on undo/redo without scanning all the objects in a large city.
    _name = '.Blosm viewport ' + uuid.uuid4().hex

    def __init__(self, space):
        rv = space.region_3d
        self.space = space
        self.original = (space.use_local_camera, space.camera, rv.view_perspective,
                         rv.view_camera_zoom, tuple(rv.view_camera_offset))
        self.obj = self.data = self.params = None

    def apply(self, position, rotation, vertical_fov, region, cx, cy):
        import bpy
        from mathutils import Matrix
        from .framing import center_camera
        space = self.space
        rv = space.region_3d
        self.params = position, rotation, vertical_fov, region, cx, cy
        if self.obj is None:
            data = self.data = bpy.data.cameras.new(self._name)
            self.obj = bpy.data.objects.new(self._name, data)
            data.show_passepartout = False
            data.sensor_fit = 'HORIZONTAL'
            data.sensor_width = 100.
            data.clip_start, data.clip_end = space.clip_start, space.clip_end
            space.use_local_camera = True
            space.camera = self.obj
            rv.view_perspective = 'CAMERA'
            # Keep the proxy's native border outside the viewport. The
            # overlay draws the actual interpolated image frame and matte.
            rv.view_camera_zoom = 150.
        self.obj.matrix_world = Matrix.LocRotScale(position, rotation, None)
        center_camera(rv, region, cx, cy)
        rv.update()
        # Match the angular projection regardless of render dimensions,
        # pixel aspect, region shape and the native camera zoom factor.
        actual = rv.window_matrix[1][1]
        wanted = 1./math.tan(vertical_fov/2)
        if actual > 0 and not math.isclose(actual, wanted, rel_tol=1.e-6):
            self.data.lens *= wanted/actual
            rv.update()

    def owns_view(self):
        return (self.obj is not None and self.space.use_local_camera
                and self.space.camera == self.obj and self.space.region_3d.view_perspective == 'CAMERA')

    @staticmethod
    def _discard(obj, data):
        import bpy
        for ids, item in ((bpy.data.objects,obj),(bpy.data.cameras,data)):
            try:
                if item is not None and not item.users:
                    ids.remove(item)
            except ReferenceError:
                pass

    @classmethod
    def recover(cls):
        import bpy
        obj = bpy.data.objects.get(cls._name)
        if obj is not None and not obj.users and obj.type == 'CAMERA' and obj.data.name == cls._name:
            cls._discard(obj, obj.data)

    def release(self, keep_view=False):
        space = self.space
        local, camera, mode, zoom, offset = self.original
        try:
            if self.obj is not None and space.use_local_camera and space.camera == self.obj:
                rv = space.region_3d
                try:
                    space.camera = camera
                except ReferenceError:
                    # The source camera was deleted during the move.
                    local, mode = False, 'PERSP'
                space.use_local_camera = local
                rv.view_camera_zoom, rv.view_camera_offset = zoom, offset
                if rv.view_perspective == 'CAMERA':
                    if keep_view:
                        perspective(space, *self.params[:3])
                    else:
                        rv.view_perspective = mode
                        rv.update()
        except ReferenceError:
            pass  # The viewport was destroyed.
        finally:
            self._discard(self.obj,self.data)
            self.obj = self.data = None
