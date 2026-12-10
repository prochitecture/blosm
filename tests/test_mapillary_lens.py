"""Pure analytic fixtures for Mapillary radial optics."""
import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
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


if __name__ == '__main__':
    unittest.main()
