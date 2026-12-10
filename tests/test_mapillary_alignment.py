"""Pure analytic fixtures for Mapillary radial optics and horizontal alignment."""
import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mapillary.alignment import Mark, bearing, fit, predicted_x, residuals
from mapillary.perspective import Perspective, remap_rows


class ProjectionTests(unittest.TestCase):
    def test_reference_and_round_trip(self):
        for w, h in ((2048,1536), (1024,768), (768,1024)):
            for k1, k2 in ((0.,0.), (-.20213032,.03402094), (.11,-.02), (-.12,0.), (0.,.022)):
                lens = Perspective(w, h, .49763515, k1, k2)
                for x, y in ((0.,0.), (.24,-.08), (-.6,.58), (.7,.5), (.98,-.3)):
                    rs = x**2+y**2
                    scale = .49763515*max(w,h)*(1+k1*rs+k2*rs**2)
                    expected = ((w-1)/2+scale*x, (h-1)/2+scale*y)
                    np.testing.assert_allclose(lens.project(x*3, y*3, 3), expected, atol=1.e-8)
                    np.testing.assert_allclose(lens.ray(*expected), (x,y,1.), atol=1.e-9)
                    self.assertLess(math.dist(lens.project(*lens.ray(*expected)), expected), .1)

    def test_domain_and_half_pixel(self):
        lens = Perspective(2048,1536,.5,-1.,0.)
        self.assertEqual(lens.project(0.,0.), (1023.5,767.5))
        self.assertAlmostEqual(lens.peak, math.sqrt(1./3.))
        self.assertIsNone(lens.ray(1823., 766.))
        for p in ((0,0,-1), (0,0,0), (math.nan,1,1), (.8,0,1)):
            self.assertIsNone(lens.project(*p))
        for invalid in ((0.,0.,0.), (.5,math.nan,0.), (.5,0.,math.inf)):
            with self.assertRaises(ValueError):
                Perspective(400,300,*invalid)

    def test_strips_match_scalar_both_origins(self):
        for w,h in ((128,96),(96,128)):
            y,x = np.mgrid[:h,:w]
            image = np.stack((x,y,x+y,np.ones_like(x)), axis=-1).astype(np.float32)
            for k1,k2 in ((0.,0.),(.2,.05),(-.2,.03),(-.8,0.)):
                lens = Perspective(w,h,.5,k1,k2)
                blocks = [remap_rows(lens,image,i,min(i+7,h))[0] for i in range(0,h,7)]
                full,valid = remap_rows(lens,image[::-1],0,h)
                np.testing.assert_allclose(np.vstack(blocks),full[::-1],atol=.0001)
                self.assertEqual(valid, np.count_nonzero(full[:,:,3]))
                for u,v in ((0,0),(w//2,h//2),(w-3,h-4),(30,43)):
                    center = lens.center
                    point = lens.project((u-center[0])/lens.pixels,(v-center[1])/lens.pixels)
                    pixel = full[h-1-v,u]
                    if point and 0<=point[0]<=w-1 and 0<=point[1]<=h-1:
                        np.testing.assert_allclose(pixel[:2], point, atol=.0001)
                    else:
                        self.assertEqual(pixel[3], 0.)


def camera_fixture():
    # Looks north with both pitch and roll. Coordinates are camera-to-world.
    pitch, roll = .09, -.055
    c, s = math.cos(pitch), math.sin(pitch)
    a, b = math.cos(roll), math.sin(roll)
    matrix = np.eye(4)
    matrix[:3,:3] = np.array(((1,0,0),(0,-s,-c),(0,c,-s))) @ np.array(((a,-b,0),(b,a,0),(0,0,1)))
    matrix[:3,3] = (14., -21., 3.)
    return matrix, Perspective(2048,1536,.53,-.14,.02)


def known_projection(matrix, lens, xy, z, delta):
    # Independent reference. Change the actual pose and invert its 4x4 transform.
    dx,dy,yaw = delta
    c,s = math.cos(yaw), math.sin(yaw)
    moved = matrix.copy()
    moved[:3,:3] = np.array(((c,-s,0),(s,c,0),(0,0,1))) @ matrix[:3,:3]
    moved[:2,3] += (dx,dy)
    x,y,z,_ = np.linalg.inv(moved) @ (*xy,z,1)
    u,v = x/-z,y/z
    r2 = u*u + v*v
    scale = lens.focal*2048*(1+lens.k1*r2+lens.k2*r2*r2)
    return 1023.5+scale*u, 767.5+scale*v


def observations(matrix,lens,delta):
    xy = [(-8,15),(-4,20),(0,70),(5,65),(20,5),(25,9),(61,50),(69,60),(64,160),(70,165)]
    return [Mark(str(i//2), str(i), p, [known_projection(matrix,lens,p,h,delta) for h in (5,10)])
            for i,p in enumerate(xy)]


class FitTests(unittest.TestCase):
    def test_invariant_to_unknown_heights(self):
        matrix,lens = camera_fixture()
        marks = observations(matrix,lens,(0.,0.,0.))
        for mark in marks:
            angles = [bearing(matrix,lens,p) for p in mark.clicks]
            self.assertAlmostEqual(*angles, places=10)
        matrix[2,3] = -750.
        self.assertLess(max(abs(p['gap']) for p in residuals(matrix,lens,marks,(0.,0.,0.))), .001)
        self.assertIsNone(predicted_x(matrix,lens,(14,-21),540))
        self.assertIsNone(predicted_x(matrix,lens,(14,-101),540))

    def test_recover_yaw_and_xy(self):
        matrix,lens = camera_fixture()
        for translate,expected in ((False,(0.,0.,.018)), (True,(1.2,-.6,-.012))):
            marks = observations(matrix,lens,expected)
            trial = fit(matrix,lens,marks,translate)
            self.assertIsNone(trial['reason'])
            np.testing.assert_allclose(trial['delta'][:2],expected[:2],atol=.04)
            self.assertAlmostEqual(trial['delta'][2],expected[2],delta=.0003)
            err = residuals(matrix,lens,marks,expected)
            self.assertLess(max(abs(p['gap']) for p in err), .01)

    def test_bad_match_and_moved_footprint(self):
        matrix,lens = camera_fixture()
        marks = observations(matrix,lens,(0.,0.,.023))
        for i in (0,1):
            m = marks[i]
            marks[i] = Mark(m.building,m.corner,(m.xy[0]+9,m.xy[1]),m.clicks)
        answer = fit(matrix,lens,marks)
        self.assertAlmostEqual(answer['delta'][2],.023,delta=.002)
        self.assertGreater(abs(residuals(matrix,lens,marks,answer['delta'])[0]['gap']), 100.)

    def test_insufficient_or_degenerate(self):
        matrix,lens = camera_fixture()
        marks = observations(matrix,lens,(0.,0.,.02))
        self.assertIsNone(fit(matrix,lens,marks[:2])['delta'])
        self.assertIsNone(fit(matrix,lens,marks+[marks[0]],True)['delta'])
        self.assertIsNone(fit(matrix,lens,marks[:5],True)['delta'])
        for bad in (Mark('other','bad',(math.nan, 0.),[(100.,100.)]),
                    Mark('other','bad',(50.,90.),[(math.inf,100.)])):
            self.assertIsNone(fit(matrix,lens,marks+[bad])['delta'])
        aligned = [Mark(str(i),str(i),(14.,200.+i),[(1023.5,767.5)]) for i in range(8)]
        self.assertIsNone(fit(matrix,lens,aligned,True)['delta'])
        self.assertIsNone(fit(matrix,lens,observations(matrix,lens,(0.,0.,.21)))['delta'])


if __name__ == '__main__':
    unittest.main()
