"""One elapsed-time transition and one optional follow-up, driven by Session."""
import math
import time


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
        self.started = clock()
        self.weight = 0. if self.duration else 1.
        self.follow_up = None

    def request(self, key):
        """Replace the pending intent without acquiring a third endpoint."""
        self.follow_up = None if key == self.target.key else key

    def advance(self):
        if self.duration:
            t = max(0., min(1., (self.clock()-self.started)/self.duration))
            self.weight = t*t*(3.-2.*t)
        return self.weight == 1.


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
