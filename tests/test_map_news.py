import json
from datetime import date
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import tomllib

from map_fixture import ROOT, Transport
from fixture.downloads import Response
from fixture.downloads.preview import Queue
from fixture.viewport_content.model import (parse, eligible, thumbnail, version,
                                             LIMIT, link)
from fixture.viewport_content.feed import Feed, URL, DAY, writable
from fixture.viewport.cards import lines
from fixture.viewport.ui import Rect
from fixture.viewport_content.width import placement,width_choice

sample = (ROOT/'docs/map_overlay/feed.example.json').read_bytes()
version_number = version(tomllib.loads((ROOT/'blender_manifest.toml').read_text())['version'])


class NewsWidth(unittest.TestCase):
    def test_width_limits(self):
        area = Rect(25,10,1000,400)
        self.assertEqual(placement(area,12),('column',280))
        self.assertEqual(placement(area,12,100),('column',228))
        self.assertEqual(placement(area,12,250),('column',250))
        self.assertEqual(placement(area,12,500),('column',280))
        self.assertEqual(placement(area,18,500),('column',360))
        self.assertIsInstance(placement(area,18.0,500)[1],int)
        self.assertEqual(placement(area,18),('column',300))

    def test_width_follows_space_without_forcing_a_popup(self):
        for width in (668,675.5,719,735,810):
            area = Rect(0,0,width,340)
            self.assertEqual(placement(area,12,280),('column',min(280,int(width)-440)))
        for area in (Rect(0,0,667,400),Rect(0,0,900,339)):
            self.assertEqual(placement(area,12,250),placement(area,12))
            self.assertEqual(placement(area,12)[0],'compact')

    def test_width_storage_and_reset(self):
        with tempfile.TemporaryDirectory() as path:
            data = Path(path)/'data'
            def config(create=True):
                return Path(path)/'config'
            self.assertEqual(width_choice(data,config).value,'auto')
            width_choice(None,config).save('256')
            self.assertEqual(width_choice(data,config).value,'256')
            width_choice(data,config).save('auto')
            self.assertEqual(width_choice(data,config).value,'auto')
            self.assertEqual(width_choice(None,config).value,'256')
            (data/'news-width.txt').write_text('invalid')
            self.assertEqual(width_choice(data,config).value,'256')


class News(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(sample)
        self.r = self.data['latest_blosm_release']
        self.prefs = SimpleNamespace()

    def feed(self):
        return parse(json.dumps(self.data).encode())

    def listed(self, local='2.9.0', dismiss=()):
        return eligible(self.feed(), local, (5,2,0), self.prefs, dismiss,date(2026,1,1))

    def test_sample(self):
        release,cards = parse(sample)
        self.assertEqual(len(cards),3)
        self.assertEqual(len(self.data['asset_releases']),0)
        patch = self.listed()[0]
        self.assertEqual((patch.id,patch.severity,patch.image),('release:2.9.1','Patch',''))
        self.assertEqual(len(self.listed('2.9.1')),3)
        self.assertEqual(len(self.listed(version_number)),3+int(version_number < (2,9,1)))
        for value in [release['image']]+[c.image for c in cards]:
            body,info = thumbnail(value)
            self.assertLessEqual(info[0]*info[1],1000000)
            self.assertTrue(body.startswith(b'\xff\xd8'))
        self.assertEqual(lines('One two three',len,8,2),['One two','three'])
        self.assertEqual(len(lines('long'*100,len,40,2)),2)

    def test_full_description(self):
        body = 'Test release only. Preview the patch notification and its buttons.'
        wrapped = lines(body,len,16)
        self.assertGreater(len(wrapped),3)
        self.assertEqual(' '.join(wrapped),body)
        self.assertEqual(lines('x'*500,len,25),['x'*25]*20)
        self.assertTrue(lines(body,len,16,2)[-1].endswith('…'))

    def test_updates(self):
        for v,level in (('3.0.0','Major'),('2.10.0','Minor'),('2.9.1','Patch')):
            self.r['version'] = v
            notice = self.listed()[0]
            self.assertEqual(notice.severity,level)
            self.assertEqual(len(notice.links),2)
            self.assertFalse(self.listed(dismiss={notice.id})[0].severity)
            self.prefs.newsReleases = False
            self.assertEqual(self.listed(),self.listed(v))
            self.prefs.newsReleases = True
            self.assertEqual(self.listed()[0],notice)
        self.r['min_blender_version'] = '6.0.0'
        self.assertEqual(len(self.listed()[0].links),1)
        self.assertFalse(self.listed('2.9.0-dev')[0].severity)
        self.assertFalse(self.listed('2.10.0')[0].severity)
        self.data['asset_releases'] = [{'version':'9.0.0'}]
        self.prefs.newsPromotions = False
        self.assertEqual(len(self.listed()),3)
        self.prefs.newsStories = False
        self.assertEqual(len(self.listed()),1)

    def test_untrusted(self):
        self.r['version'] = '3.0.0'
        self.data['items'][0]['url'] = 'https://github.com@other.example/'
        self.data['items'][1]['expires'] = '2026-01-01'
        self.data['items'][2]['published'] = '2026-01-02'
        self.assertEqual(len(self.listed()),1)
        for url in ('file:///x','https://github.com.bad/','https://a@github.com','https://github.com\\x',
                    'javascript:run()','https://www.youtube.com/\n','https://github.com/x?token=secret'):
            with self.assertRaises(ValueError):
                link(url)
        for image in ('data:image/png;base64,xxxx','data:image/jpeg;base64,'+'a'*360000,False,'http://x'):
            with self.assertRaises(ValueError):
                thumbnail(image)
        for value in (b'{}',b'',b' '* (LIMIT+1)):
            with self.assertRaises(ValueError):
                parse(value)

    def test_cache(self):
        with tempfile.TemporaryDirectory() as path:
            q = Queue(factory=Transport)
            data = Feed(Path(path))
            self.assertFalse(data.refresh(q,None,False))
            self.assertTrue(data.refresh(q,None,True))
            self.assertFalse(data.refresh(q,None,True))
            q.step()
            req = q.transport.requests[0]
            self.assertEqual(req.url,URL)
            self.assertEqual(req.headers.keys(),{'User-Agent','Cache-Control','Accept'})
            q.transport.results.append((0,Response(200,{'ETag':'v1','Cache-Control':'max-age=31536000'},sample),None))
            q.step()
            data.dismiss(['one'])
            data = Feed(Path(path))
            self.assertEqual(data.dismissed,['one'])
            self.assertFalse(data.refresh(q,None,True))
            data.refresh(q,None,True,now=data.checked+DAY+1)
            q.step()
            self.assertEqual(q.transport.requests[0].headers['If-None-Match'],'v1')
            q.transport.results.append((0,Response(304,{},b''),None))
            q.step()
            self.assertEqual(data.body,sample)
            self.prefs.newsReleases = self.prefs.newsStories = self.prefs.newsPromotions = False
            self.assertFalse(data.refresh(q,self.prefs,True,now=data.checked+DAY+2))
            self.assertTrue(data.refresh(q,self.prefs,True,manual=True))
            q.step()
            q.transport.results.append((0,Response(200,{},b'bad'),None))
            q.step()
            self.assertTrue(data.retry)
            self.assertEqual(Feed(Path(path)).body,sample)

    def test_news_storage(self):
        with tempfile.TemporaryDirectory() as path:
            config = Path(path)/'config'
            preferred = Path(path)/'map'
            self.assertFalse(writable(None))
            self.assertTrue(writable(preferred))
            with patch('tempfile.TemporaryFile',side_effect=PermissionError):
                self.assertFalse(writable(preferred))
            (preferred/'news-state.json').mkdir()
            self.assertFalse(writable(preferred))
            (preferred/'news-state.json').rmdir()

            old = Feed(config)
            old.dismiss(['hidden'])
            old.save_feed(1234,{'ETag':'old'},sample)
            Feed(preferred,legacy=config)
            new = Feed(preferred)
            self.assertEqual(new.dismissed,['hidden'])
            self.assertEqual((new.checked,new.headers,new.body),(1234,{'If-None-Match':'old'},sample))
            new.dismiss(['another'])
            new.save_feed(4321,{'ETag':'new'},sample)
            reopened = Feed(preferred,legacy=config)
            self.assertEqual(reopened.dismissed,['hidden','another'])
            self.assertEqual(reopened.checked,4321)
            self.assertEqual(Feed(config).dismissed,['hidden'])
            self.assertEqual(Feed(config).checked,1234)

    def test_legacy_read_history_removed_without_losing_dismissals(self):
        with tempfile.TemporaryDirectory() as path:
            path = Path(path)
            state = path/'news-state.json'
            state.write_text(json.dumps(dict(read=['seen'],dismissed=['hidden','release:2.9.1'])))
            data = Feed(path)
            self.assertEqual(data.dismissed,['hidden','release:2.9.1'])
            self.assertEqual(json.loads(state.read_text()),dict(dismissed=data.dismissed))
            data.dismiss(['hidden','next','next'])
            self.assertEqual(Feed(path).dismissed,['hidden','release:2.9.1','next'])

    def test_dismissal_survives_feed_changes(self):
        with tempfile.TemporaryDirectory() as path:
            data = Feed(Path(path))
            self.r['version'] = '2.9.1'
            dismissed = [card.id for card in self.listed()]
            data.dismiss(dismissed)
            more = ['story-'+str(i) for i in range(300)]
            data.dismiss(more)
            restored = Feed(Path(path))
            self.assertEqual(restored.dismissed,dismissed+more)
            self.data['items'][0]['title'] = 'Edited title'
            self.assertFalse(self.listed(dismiss=restored.dismissed))
            self.r['version'] = '2.9.2'
            self.data['items'][0]['id'] = 'new-story'
            self.assertEqual([card.id for card in self.listed(dismiss=restored.dismissed)],
                             ['release:2.9.2','new-story'])

    def test_missing_body_and_cancel(self):
        with tempfile.TemporaryDirectory() as path:
            data = Feed(Path(path))
            q = Queue(factory=Transport)
            data.refresh(q,None,True)
            q.step()
            q.transport.results.append((0,Response(200,{'ETag':'v1'},sample),None))
            q.step()
            (Path(path)/'news-v1.cache').unlink()
            data.refresh(q,None,True,manual=True)
            q.step()
            self.assertNotIn('If-None-Match',q.transport.requests[0].headers)
            late = next(iter(q.active.values())).done
            data.cancel(q)
            late(Response(200,{},b'bad'),None)
            self.assertIsNone(data.owner)
            self.assertFalse(data.failures)
            self.assertFalse(q)

    def test_priority_and_content_limits(self):
        self.data['items'][1]['priority'] = 9999
        self.data['items'].append(self.data['items'][0])
        self.data['items'][2]['image'] = 'data:image/jpeg;base64,invalid'
        visible = self.listed()
        self.assertEqual(len(visible),4)
        self.assertEqual([c.kind for c in visible[:2]],['update','video'])
        self.data['items'][1]['description'] = '<script>alert(1)</script>'
        self.assertEqual(len(self.listed()),3)


if __name__ == '__main__':
    unittest.main()
