"""Read evaluated cameras and meshes. No operators, selection or scene writes."""
from math import inf

import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree
from mathutils.geometry import closest_point_on_tri

from .geometry import Camera, Frame, wall_triangles


def camera_view(obj, graph, scene, provider):
    evaluated = obj.evaluated_get(graph)
    matrix = evaluated.matrix_world
    eye = np.array(matrix.translation)
    axes = np.array(matrix.to_quaternion().to_matrix())
    if provider is not None and provider.photo_id(obj):
        # Photo coverage uses the actual capture. A renderer's clipping
        # distances and the current scene's render aspect are irrelevant.
        return Camera(eye, axes, .0001, inf, provider.frame(obj))
    data = evaluated.data
    if data.type in ('PERSP', 'ORTHO'):
        points = np.array(data.view_frame(scene=scene))
        parallel = data.type == 'ORTHO'
        xy = points[:,:2] if parallel else points[:,:2]/(-points[:,2:3])
        left,bottom = xy.min(axis=0)
        right,top = xy.max(axis=0)
        frame = Frame(left, right, bottom, top, parallel)
    else:
        raise ValueError('Panorama visibility is not supported. Select a perspective or orthographic camera')
    return Camera(eye, axes, data.clip_start, data.clip_end, frame)


def bounds(obj, graph):
    evaluated = obj.evaluated_get(graph)
    matrix = evaluated.matrix_world
    corners = np.array([matrix @ Vector(p) for p in evaluated.bound_box])
    return corners.min(axis=0), corners.max(axis=0)


def outside(eye, box, distance):
    if not distance:
        return False
    lo,hi = box
    d = np.maximum(0., np.maximum(lo-eye, eye-hi))
    return d @ d > distance*distance


def in_range(eye, triangles, distance):
    """Distance to the closest point of any wall, in scene metres."""
    if not distance:
        return True
    delta = triangles[:,0]-eye
    if np.any(np.einsum('ij,ij->i', delta, delta) <= distance*distance):
        return True
    center = Vector(eye)
    for i,(a,b,c) in enumerate(triangles):
        p = closest_point_on_tri(center, Vector(a), Vector(b), Vector(c))
        if (p-center).length <= distance:
            return True
        if i%256 == 255:
            yield None
    return False


def snapshot(obj, graph):
    """Copy evaluated data before yielding. Never retain an evaluated mesh."""
    evaluated = obj.evaluated_get(graph)
    mesh = evaluated.data
    xyz = np.empty((len(mesh.vertices), 3), dtype=np.float32)
    mesh.vertices.foreach_get('co', xyz.ravel())
    indices = np.empty((len(mesh.loop_triangles), 3), dtype=np.int32)
    mesh.loop_triangles.foreach_get('vertices', indices.ravel())
    matrix = np.array(evaluated.matrix_world)
    xyz = xyz @ matrix[:3,:3].T + matrix[:3,3]
    return xyz, indices, np.linalg.det(matrix[:3,:3]) < 0.


class Occlusion:
    """Spatial index of opaque triangles shared by all rays of one query.

    The query envelope excludes remote objects and clips large meshes such
    as terrain by triangle bounds. Build multiple bounded BVHs so the native
    tree build cannot grow into one city-sized timer callback.
    """
    chunk = 16384

    def __init__(self):
        self.trees = []
        self.pending = []
        self.size = 0

    def add(self, triangles):
        while len(triangles):
            take = min(len(triangles), self.chunk-self.size)
            self.pending.append(triangles[:take])
            triangles = triangles[take:]
            self.size += take
            if self.size == self.chunk:
                self.flush()
                yield None

    def flush(self):
        if self.size:
            points = np.concatenate(self.pending).reshape(-1,3)
            indices = iter(range(len(points)))
            faces = list(zip(indices,indices,indices))
            self.trees.append(BVHTree.FromPolygons(points.tolist(), faces, all_triangles=True))
            self.pending.clear()
            self.size = 0

    def clear(self, start, end):
        eye = Vector(start)
        direction = Vector(end)-eye
        distance = direction.length
        # Test the open segment. Ignore floating-point contact at the
        # sample itself, but allow nearer parts of that same mesh to block it.
        limit = distance - max(.001, distance*2.e-6)
        if limit <= 0.:
            return False
        direction /= distance
        return all(tree.ray_cast(eye, direction, limit)[0] is None for tree in self.trees)

    def obstacle(self, obj, graph, envelope, box):
        low, high = box
        lo, hi = envelope
        if (low > hi).any() or (high < lo).any():
            return
        xyz, indices, _ = snapshot(obj, graph)
        for i in range(0, len(indices), self.chunk):
            tri = xyz[indices[i:i+self.chunk]]
            inside = ((tri.min(axis=1) <= hi) & (tri.max(axis=1) >= lo)).all(axis=1)
            yield from self.add(tri[inside])
            yield None

    def building(self, obj, graph):
        xyz, indices, mirrored = snapshot(obj, graph)
        parts = []
        for i in range(0, len(indices), self.chunk):
            tri = xyz[indices[i:i+self.chunk]]
            yield from self.add(tri)
            walls = wall_triangles(tri, mirrored)
            if len(walls[0]):
                parts.append(walls)
            if len(indices) > self.chunk:
                yield None
        if parts:
            return tuple(np.concatenate(arrays) for arrays in zip(*parts))
        return None
