from types import SimpleNamespace
import unittest
from map_fixture import Transport,Session
from fixture.downloads import Request,Response
from fixture.downloads.preview import Queue
from fixture.map_overlay import GeoPoint
from fixture.map_overlay.point import Point
from fixture.imagery.sidebar import ResolvedSource


class Selection(unittest.TestCase):
    def setUp(self):
        self.queue = Queue(factory=Transport)
        self.session = Session()
        self.session.valid = lambda: not self.session.closed
        self.session.request_close = lambda _:setattr(self.session,'closed',True)
        self.results = []
        self.p = Point(self.receive,self.resolve)
        self.p.attach(self.session,self.queue)

    def receive(self, context, result):
        self.assertTrue(self.session.closed)
        self.results.append(result)

    def resolve(self, location):
        body = yield Request('https://example.invalid/lookup')
        if body == b'none':
            return None
        return GeoPoint(location.lat+.01,location.lon)

    def complete(self, body):
        self.queue.step()
        self.queue.transport.results.append((0,Response(200,{},body),None))
        self.queue.step()

    def test_miss_retry(self):
        self.p.select(GeoPoint(40,0))
        self.complete(b'none')
        self.assertTrue(self.p.retryable)
        self.assertFalse(self.session.closed)
        self.p.select(self.p.current)
        self.complete(b'found')
        self.assertTrue(self.p.handoff(None))
        self.assertFalse(self.p.handoff(None))
        self.assertEqual(self.results,[GeoPoint(40.01,0)])

    def test_supersede_cancel(self):
        self.p.select(GeoPoint(40,0))
        stale = next(iter(self.queue.todo.values())).done
        self.p.select(GeoPoint(41,0))
        stale(Response(200,{},b'old'),None)
        self.assertIsNone(self.p.result)
        self.complete(b'found')
        self.p.cancel()
        self.assertFalse(self.p.handoff(None))
        self.assertFalse(self.results)

    def test_reuse(self):
        first = SimpleNamespace(location=(41.01,0))
        source = ResolvedSource(None,first)
        with self.assertRaises(StopIteration) as done:
            next(source.describe(None))
        self.assertIs(done.exception.value,first)


if __name__ == '__main__':
    unittest.main()
