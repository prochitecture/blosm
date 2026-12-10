"""Numerical tests for the visibility query. No Blender installation required."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from visibility.geometry import Camera, Frame, Frustum, SAMPLES, matches, wall_triangles


def result(iterator):
    while True:
        try:
            next(iterator)
        except StopIteration as e:
            return e.value


def camera(frame=Frame(-1., 1., -1., 1.)):
    # Blender camera looking north, with local up along world Z.
    return Camera(np.zeros(3), np.array([[1.,0.,0.], [0.,0.,-1.], [0.,1.,0.]]),
                  .5, 50., frame)


class VisibilityTests(unittest.TestCase):
    def test_equal_area_sampling(self):
        self.assertEqual(len(SAMPLES), 36)
        self.assertTrue((SAMPLES > 0.).all())
        np.testing.assert_allclose(SAMPLES.sum(axis=1), 1.)
        np.testing.assert_allclose(SAMPLES.mean(axis=0), 1./3.)

    def test_walls_only(self):
        triangles = np.array([[[0,5,0], [1,5,0], [0,5,2]],
                              [[0,5,0], [1,5,0], [0,7,0]],
                              [[0,5,0], [0,5,0], [0,5,0]]], dtype=float)
        tri, normal, areas = wall_triangles(triangles)
        np.testing.assert_array_equal(tri, triangles[:1])
        np.testing.assert_array_equal(areas, [1.])
        np.testing.assert_array_equal(normal, [[0.,-2.,0.]])
        np.testing.assert_array_equal(wall_triangles(triangles, True)[1], -normal)

    def test_weighting_threshold_zero_and_backface(self):
        walls = wall_triangles(np.array([[[1,5,0], [2,5,0], [1,5,2]],
                                         [[-4,5,0], [-1,5,0], [-4,5,2]]], dtype=float))
        view = camera()
        right = lambda a, b: b[0] > 0.
        self.assertTrue(result(matches(view, walls, .25, right)))
        self.assertFalse(result(matches(view, walls, .251, right)))
        self.assertFalse(result(matches(view, walls, 0., lambda a, b: False)))
        self.assertTrue(result(matches(view, walls, 1., lambda a, b: True)))
        back = wall_triangles(walls[0][:, ::-1])
        self.assertFalse(result(matches(view, back, 0., lambda a, b: True)))

    def test_clipping_and_orthographic_rays(self):
        points = np.array([[1.,4.,1.], [3.,4.,1.], [0.,-4.,0.], [0.,51.,0.], [0.,.2,0.]])
        mask, start, end = camera().rays(points)
        np.testing.assert_array_equal(mask, [True,True,False,False,False])
        np.testing.assert_allclose(start, end/8.)
        mask, start, end = camera(Frame(-2.,2.,-2.,2.,True)).rays(points)
        np.testing.assert_array_equal(mask, [True,False,False,False,False])
        np.testing.assert_allclose(start, [[1.,.5,1.]])

    def test_frustum_rejection_and_frame_crossing(self):
        boxes = np.array([[[-50.,3.,-50.], [50.,4.,50.]],
                          [[4.,3.,-1.], [5.,4.,1.]],
                          [[5.,3.,-1.], [6.,4.,1.]],
                          [[-1.,-4.,-1.], [1.,-.1,1.]],
                          [[-1.,51.,-1.], [1.,52.,1.]]])
        np.testing.assert_array_equal(Frustum(camera()).intersects(boxes), [1,1,0,0,0])
        shifted = camera(Frame(4.,6.,-2.,2.,True))
        np.testing.assert_array_equal(Frustum(shifted).intersects(boxes), [1,1,1,0,0])

    def test_arbitrary_orientations_keep_all_accepted_points(self):
        rng = np.random.default_rng(827)
        for parallel in (False, True):
            for _ in range(12):
                axes = np.linalg.qr(rng.normal(size=(3,3)))[0]
                view = Camera(rng.uniform(-100.,100.,3), axes, .1, 90.,
                              Frame(-.7, 1.1, -.4, .5, parallel))
                points = rng.normal(size=(512,3))*[1.,1.,12.]
                points = points @ axes.T+view.eye
                mask, starts, ends = view.rays(points)
                boxes = np.stack((points-.001, points+.001), axis=1)
                self.assertTrue(Frustum(view).intersects(boxes)[mask].all())
                lo, hi = view.sightline_bounds((points.min(0),points.max(0)))
                for p in (starts, ends):
                    self.assertTrue(((p >= lo-1.e-8) & (p <= hi+1.e-8)).all())


if __name__ == '__main__':
    unittest.main()
