import unittest
from types import SimpleNamespace
from unittest.mock import patch
from unittest.mock import Mock as Callback
from map_fixture import Transport,Session
from fixture.downloads import Request,Response
from fixture.downloads.preview import Queue
from fixture.map_overlay.sources import Standard
from fixture.geocoding import (coordinates,registry,register_provider,unregister_provider,
                               Search,GeoBounds,GeoPoint,Place,Nominatim,_cache)

BODY = b'[{"display_name":"Berlin","lat":"52.52","lon":"13.41","boundingbox":["52","53","13","14"]}]'


class Mock:
    id,name,autocomplete = 'fixture','Local',True
    def unavailable(self,prefs,source): return '' if prefs.key else 'Missing API key'
    def request(self,prefs,text,suggest): return Request('https://example.invalid/'+text)
    def parse(self,body): return [Place('Place',GeoPoint(52,13))]


class Tests(unittest.TestCase):
    def setUp(self):
        self.queue = Queue(factory=Transport)
        self.session = Session()
        self.prefs = SimpleNamespace(key=False)
        self.result = None
        self.centers = []
        self.s = Search(self.session,self.queue,self.prefs,self.publish,self.centers.append)
        self.source = Standard()
        self.s.configure(self.source)
        registry.default.next_allowed = 0
        _cache.clear()

    def publish(self, results, info):
        self.result,self.info = results,info

    def test_explicit(self):
        self.s.edit('東京')
        for _ in range(10): self.s.tick()
        self.assertFalse(self.queue)
        self.s.submit()
        self.queue.step()
        t = self.queue.transport
        req = t.requests[0]
        self.assertIn('%E6%9D%B1',req.url)
        self.assertIn('format=jsonv2',req.url)
        self.assertFalse(req.retry)
        t.results.append((0,Response(200,{},BODY),None))
        self.queue.step()
        self.assertEqual(self.result[0].bounds,GeoBounds(13,52,14,53))
        self.s.submit()
        self.assertFalse(self.queue)
        self.s.edit('Rome')
        self.s.submit()
        self.queue.step()
        self.assertFalse(self.queue.active)
        self.assertFalse(registry.default.admit(registry.default.next_allowed-.5))

    def test_coordinates(self):
        self.s.edit(' -45.6, +10 ')
        self.s.submit()
        self.assertEqual(self.centers[0].point,GeoPoint(-45.6,10))
        self.s.edit('120,13')
        self.s.submit()
        self.assertIn('latitude',self.info)
        self.assertFalse(self.queue)
        self.assertIsNone(coordinates('Oxford, UK'))
        self.assertEqual(Nominatim().parse(b'[]'),[])
        with self.assertRaises(ValueError):
            Nominatim().parse(b'[{"lat":"nan"}]')

    def test_remembered_provider_survives_temporary_fallback(self):
        provider = Mock()
        register_provider(provider)
        self.addCleanup(unregister_provider,provider.id)
        choice = SimpleNamespace(value=provider.id,save=Callback())
        search = Search(self.session,self.queue,self.prefs,self.publish,self.centers.append,choice=choice)
        search.configure(self.source)
        self.assertIs(search.provider,registry.default)
        choice.save.assert_not_called()
        self.prefs.key = True
        search.configure(self.source)
        self.assertIs(search.provider,provider)
        search.configure(self.source,registry.default.id)
        choice.save.assert_called_once_with(registry.default.id)
        self.assertFalse(hasattr(self.prefs,'mapGeocoder'))

    def test_switch(self):
        p = Mock()
        register_provider(p)
        self.addCleanup(unregister_provider,p.id)
        self.s.configure(self.source,p.id)
        self.assertIsNot(self.s.provider,p)
        self.assertFalse(self.s.multiple_providers)
        self.s.edit('Rome')
        self.s.submit()
        self.queue.step()
        t = self.queue.transport
        self.prefs.key = True
        self.s.configure(self.source,p.id)
        self.assertTrue(self.s.multiple_providers)
        self.assertTrue(t.closed)
        self.assertEqual(self.s.text,'Rome')
        self.assertFalse(self.queue)
        self.s.edit('Ro')
        self.assertIsNone(self.s.pending)
        self.s.edit('Rome')
        self.s.tick()
        self.assertFalse(self.queue)
        with patch('fixture.geocoding.monotonic',return_value=self.s.pending+.01):
            self.s.tick()
        self.queue.step()
        self.session.closed = True
        self.queue.transport.results.append((0,Response(200,{},BODY),None))
        self.queue.step()
        self.assertFalse(self.result)
        unregister_provider(p.id)
        self.s.configure(self.source)
        self.assertIs(self.s.provider,registry.default)


if __name__ == '__main__':
    unittest.main()
