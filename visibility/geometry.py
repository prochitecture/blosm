"""World-space visibility of vertical surfaces. No Blender or provider imports.

The caller supplies an opaque-segment test and a projection. A building here
is a set of triangles, independent of how a scene groups or selects them.
"""
from dataclasses import dataclass
from math import radians, sin

import numpy as np


def triangle_samples(order):
    """Centroids of order² equal-area subtriangles, away from shared edges."""
    weights = []
    for i in range(order):
        for j in range(order-i):
            for offset in ((1/3, 2/3) if i+j+1 < order else (1/3,)):
                u, v = (i+offset)/order, (j+offset)/order
                weights.append((1.-u-v, u, v))
    return np.array(weights)


SAMPLES = triangle_samples(6)
WALL_TILT = sin(radians(15))


@dataclass
class Frame:
    """Bounds at unit forward depth, or fixed offsets for orthographic views."""
    left: float
    right: float
    bottom: float
    top: float
    parallel: bool = False

    def envelope(self):
        return self

    def contains(self, local):
        x,y,z = local.T
        scale = 1. if self.parallel else -z
        return ((x >= self.left*scale) & (x <= self.right*scale) &
                (y >= self.bottom*scale) & (y <= self.top*scale))


@dataclass
class Camera:
    eye: np.ndarray
    axes: np.ndarray  # Columns are world-space camera right, up and back.
    near: float
    far: float
    frame: object

    @property
    def parallel(self):
        return bool(getattr(self.frame, 'parallel', False))

    def rays(self, points):
        """Return the clipped sample mask, segment starts and ends."""
        offset = points-self.eye
        local = offset @ self.axes
        depth = -local[:, 2]
        keep = (depth >= self.near) & (depth <= self.far)
        keep[keep] = self.frame.contains(local[keep])
        ends = points[keep]
        if self.parallel:
            starts = ends + (depth[keep, None]-self.near)*self.axes[:, 2]
        else:
            starts = self.eye + offset[keep]*(self.near/depth[keep, None])
        return keep, starts, ends

    def sightline_bounds(self, box):
        """Enclose the segments to a target, including off-axis parallel rays."""
        if not self.parallel:
            return np.minimum(self.eye, box[0]), np.maximum(self.eye, box[1])
        back = self.axes[:, 2]
        projection = np.eye(3)-np.outer(back, back)
        low, high = box
        center = self.eye + projection @ ((low+high)*.5-self.eye)
        radius = abs(projection) @ ((high-low)*.5)
        return np.minimum(low, center-radius), np.maximum(high, center+radius)


class Frustum:
    """Conservative camera-to-buildings rejection before any mesh reads.

    A box may cross the frame with no corner inside it. Reject only if all
    corners are outside the *same* plane. Each support distance below is the
    largest signed corner distance along one inward-facing plane normal.
    """
    def __init__(self, camera):
        self.eye = camera.eye
        right, up, back = camera.axes.T
        normals = [-back, back]
        offsets = [-camera.near, camera.far]
        frame = camera.frame.envelope()
        if frame is not None:
            limits = np.array([-frame.left, frame.right, -frame.bottom, frame.top])
            sides = np.array([right, -right, up, -up])
            if frame.parallel:
                offsets.extend(limits)
            else:
                sides -= limits[:, None]*back
                offsets.extend([0.]*4)
            normals.extend(sides)
        self.normals = np.array(normals).T
        self.absolute = abs(self.normals)
        self.offsets = np.array(offsets)

    def intersects(self, boxes):
        low, high = boxes[:, 0], boxes[:, 1]
        centers = (low+high)*.5-self.eye
        radii = (high-low)*.5
        support = centers @ self.normals + radii @ self.absolute
        return (support+self.offsets >= -1.e-5).all(axis=1)


def wall_triangles(triangles, mirrored=False):
    """Exclude degenerate triangles, roofs and ground. Respect object mirroring."""
    a,b,c = triangles.transpose(1,0,2)
    normal = np.cross(b-a, c-a)
    area2 = np.linalg.norm(normal, axis=1)
    wall = (area2 > 1.e-9) & (abs(normal[:,2]) <= WALL_TILT*area2)
    return triangles[wall], normal[wall]*(-1 if mirrored else 1), area2[wall]*.5


def matches(camera, walls, minimum, clear):
    """Yield checkpoints, then return whether enough facing wall area is visible.

    The denominator includes the portions outside the photo. Weight samples
    by triangle area. Stop when the binary result can no longer change.
    """
    triangles, normals, areas = walls
    towards = camera.axes[:,2] if camera.parallel else camera.eye-triangles[:,0]
    facing = np.flatnonzero((normals*towards).sum(axis=1) > 0.)
    if not len(facing):
        return False
    total = float(areas[facing].sum())
    needed = total*minimum
    epsilon = 1.e-10*total
    visible = 0.
    remaining = total
    for first in range(0, len(facing), 8):
        indices = facing[first:first+8]
        samples = (SAMPLES @ triangles[indices]).reshape(-1,3)
        keep, starts, ends = camera.rays(samples)
        weights = np.repeat(areas[indices]/len(SAMPLES), len(SAMPLES))[keep]
        remaining -= float(areas[indices].sum())
        possible = visible + remaining + float(weights.sum())
        if possible + epsilon < needed:
            return False
        for start, end, weight in zip(starts, ends, weights):
            if clear(start, end):
                visible += weight
                if visible+epsilon >= needed:
                    return True
            else:
                possible -= weight
                if possible+epsilon < needed:
                    return False
        yield None
    return False
