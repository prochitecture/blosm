"""Pure provider, multiresolution and scheduling regressions. Run without Blender."""
import math
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from imagery import registry
from imagery.pyramid import Panorama, detail, visible
from imagery.stream import Stream
from viewport.navigation import PanoramaControls


def example():
    return Panorama('first', tuple((416 << z, 208 << z) for z in range(6)), 512, 512)


def axes(yaw=0., pitch=0.):
    nav = PanoramaControls()
    nav.yaw, nav.pitch = yaw, pitch
    right, up, back = zip(*nav.matrix())
    # Transform world XYZ into the level north-facing capture axes.
    return ((right[0],right[2],-right[1]), (up[0],up[2],-up[1]), (-back[0],-back[2],back[1]))


class ProviderTests(unittest.TestCase):
    def test_registration_order_and_removal(self):
        a = SimpleNamespace(id='one', name='One')
        b = SimpleNamespace(id='two', name='Two')
        for provider in (a, b):
            registry.register_provider(provider)
            self.addCleanup(registry.unregister_provider, provider.id)
        settings = {}
        self.assertIs(registry.active_provider(settings), a)
        number = registry.enum_items(settings, None)[1][3]
        registry.enum_set(settings, number)
        self.assertIs(registry.active_provider(settings), b)
        self.assertEqual(registry.enum_get(settings), number)
        with self.assertRaises(ValueError):
            registry.register_provider(b)
        registry.unregister_provider('two')
        self.assertIs(registry.active_provider(settings), a)
        registry.register_provider(b)
        self.assertIs(registry.active_provider(settings), b)


class PyramidTests(unittest.TestCase):
    def test_geographic_location(self):
        for location in ((91, 0), (0, -181), (0, math.nan), (False, 1), ('1', 2), (1,)):
            with self.assertRaises(ValueError):
                Panorama('a', ((512,256),), 512,512, location=location)
        self.assertEqual(Panorama('a', ((512,256),), 512,512, location=(0.,0.)).location, (0.,0.))

    def test_links_and_sector_wrap(self):
        p = Panorama('a', ((512,256),), 512,512,
                     links=(('a',0.),('b',math.pi),('c',math.pi-.32),('d',-math.pi/2)))
        moves, angles = p.directions(-math.pi+.08)
        self.assertEqual(moves, {'forward':'b', 'right':'d'})
        self.assertAlmostEqual(angles['forward'], -.08)

    def test_scale_and_memory(self):
        p = example()
        self.assertFalse(detail(p, axes(), 100, 50, 1.))
        small = detail(p, axes(), 1024, 600, math.pi/2)
        large = detail(p, axes(), 1024, 600, math.pi/6)
        self.assertGreater(min(large)[0], min(small)[0])
        self.assertLessEqual(len(detail(p, axes(2.,1.5), 8192,4096,1.)), 94)

    def test_corrupt_metadata(self):
        for size in ((1000,30),(0,0),(-2,-1),(2**25, 2**24)):
            with self.assertRaises(ValueError):
                Panorama('broken', (size,), 512, 512)
        with self.assertRaises(ValueError):
            Panorama('oversize', ((512,256),), 8192, 8192)

    def test_coverage_including_seam_poles_and_partial_edges(self):
        p = example()
        for yaw, pitch in ((0.,0.), (3.13,.37), (-3.12,-.77), (.4,1.55), (-.8,-1.55)):
            direction = axes(yaw,pitch)
            for aspect in (.48,1.,2.2):
                for z in range(1,6):
                    cells = visible(p, z, direction, aspect, 1.2)
                    w,h = p.levels[z]
                    for i in range(-9,10):
                        for j in range(-6,7):
                            u,v = i/9,j/6
                            t = math.tan(.6)
                            x,y,b = (r*u*t*aspect + a*v*t + f for r,a,f in zip(*direction))
                            pixel_x = w*((.5+math.atan2(x,-b)/math.tau)%1.)
                            pixel_y = h*(.5-math.atan2(y,math.hypot(x,b))/math.pi)
                            key = z,int(pixel_x//512),int(pixel_y//512)
                            l,d,r,a = cells[key]
                            self.assertTrue(l-1.e-6<=u<=r+1.e-6 and d-1.e-6<=v<=a+1.e-6)


class Mock:
    max_requests = 2

    def __init__(self):
        self.counter = 0
        self.jobs = {}
        self.closed = False

    def describe(self, target):
        yield 'describe'
        return Panorama(target, ((512,256),(1024,512)), 512,512)

    def tile(self, page, *args):
        return page.key, args

    def submit(self, request):
        assert len(self.jobs)<2
        self.counter += 1
        self.jobs[self.counter] = request
        return self.counter

    def poll(self):
        i, response = self.jobs.popitem()
        return i, response, None

    def close(self):
        self.closed = True


class StreamTests(unittest.TestCase):
    def setUp(self):
        self.transport = Mock()
        self.stream = Stream(self.transport, self.transport, lambda p,k,b:b)
        self.stream.start('original')
        self.stream.step(1.)
        self.stream.accept()
        self.page = self.stream.current
        self.page.update({(1,0,0):(), (1,1,0):()})

    def test_out_of_order(self):
        self.stream.step(1.)
        self.assertEqual(list(self.page.textures), [(0,0,0),(1,1,0),(1,0,0)])
        self.assertEqual(self.transport.counter, 4)
        self.page.update({})
        self.assertEqual(len(self.page.textures), 1)
        self.stream.close()
        self.assertTrue(self.transport.closed)
        self.assertIsNone(self.stream.current)

    def test_stale_responses_cannot_replace_tiles(self):
        self.stream._submit()
        self.stream.start('next')
        self.stream.step(1.)
        self.assertEqual(self.stream.incoming.spec.key, 'next')
        self.assertEqual(len(self.page.textures), 1)
        self.assertEqual(self.stream.incoming.textures[(0,0,0)][0], 'next')
        self.stream.cancel()
        self.assertIs(self.stream.current, self.page)

    def test_failed_details_do_not_retry_endlessly(self):
        def fail(*args):
            raise ValueError('invalid')
        self.stream.upload = fail
        self.stream.step(1.)
        self.stream.step(1.)
        self.assertTrue(self.page.ready)
        self.assertEqual(len(self.page.failed), 2)
        self.assertEqual(self.transport.counter, 4)


if __name__ == '__main__':
    unittest.main()
