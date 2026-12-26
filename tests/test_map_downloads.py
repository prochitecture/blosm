"""Offline local HTTP fixture for conditional replies and exclusive helper ownership."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import sys
import time
import threading
import unittest
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from downloads import Request
from downloads.admission import blocking, Busy
from downloads.preview import Queue
from downloads.transport import DownloadTransport, reap


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *_):
        pass

    def do_GET(self):
        self.server.paths.append(self.path)
        code = {'/redirect':302,'/busy':429}.get(self.path,304 if self.headers.get('If-None-Match') else 200)
        self.send_response(code)
        if code == 302:
            self.send_header('Location','/secret')
        self.send_header('ETag','"tile1"')
        self.send_header('Cache-Control','max-age=300')
        if code==304:
            self.send_header('Cache-Control','no-store')
            self.send_header('Vary','Origin')
            self.send_header('Vary','Cookie')
        self.send_header('Set-Cookie','should not pass')
        self.end_headers()
        if code == 200:
            self.wfile.write(b'data')


class Admission(unittest.TestCase):
    @patch.dict(sys.modules, bpy=SimpleNamespace(app=SimpleNamespace(online_access=True)))
    def test_preempt(self):
        with blocking(), patch('subprocess.Popen') as popen:
            with self.assertRaises(Busy):
                DownloadTransport(preempt=lambda:None)
            popen.assert_not_called()
        preview = DownloadTransport(preempt=lambda:preview.close())
        with blocking():
            self.assertIsNone(preview.process)
            with self.assertRaises(Busy):
                DownloadTransport()
        with patch('subprocess.Popen', side_effect=OSError):
            with self.assertRaises(OSError):
                DownloadTransport()
        transport = DownloadTransport()
        transport.close()

    def server(self):
        httpd = ThreadingHTTPServer(('127.0.0.1',0),Handler)
        httpd.paths = []
        threading.Thread(target=httpd.serve_forever,daemon=True).start()
        self.addCleanup(httpd.server_close)
        self.addCleanup(httpd.shutdown)
        self.paths = httpd.paths
        return 'http://127.0.0.1:%s'%httpd.server_port

    @patch.dict(sys.modules, bpy=SimpleNamespace(app=SimpleNamespace(online_access=True)))
    def test_preview_reuse(self):
        url = self.server()
        queue = Queue(keep_alive=30)
        self.addCleanup(queue.close)
        seen = []

        def enqueue(i):
            queue.offer(('tile',i),Request(url+'/tile'),lambda r,e:seen.append(r))
            queue.step()

        def finish():
            end = time.monotonic()+15
            while queue and time.monotonic()<end:
                time.sleep(.005)
                queue.step()
            self.assertFalse(queue)
            self.assertEqual(seen[-1].body,b'data')

        enqueue(0)
        first = queue.transport
        with self.assertRaises(RuntimeError):
            first.park()
        finish()
        self.assertIs(queue.parked,first)
        with blocking():
            enqueue(1)
            self.assertTrue(queue.waiting)
            self.assertFalse(first.pending)
            self.assertEqual(queue.submissions,1)
        queue.step()
        self.assertIs(queue.transport,first)
        finish()
        self.assertEqual(len(seen),2)
        queue.expires = time.monotonic()-1
        queue.step()
        self.assertIsNone(first.process)
        enqueue(2)
        second = queue.transport
        finish()
        sys.modules['bpy'].app.online_access = False
        queue.step()
        self.assertIsNone(second.process)

    def test_conditional(self):
        url = self.server()
        t = DownloadTransport(max_bytes=4096)
        self.addCleanup(t.close)
        for path, headers in (('/tile',{}),('/tile',{'If-None-Match':'"tile1"'}),('/redirect',{}),('/busy',{})):
            t.submit(Request(url+path, headers, metadata=True, retry=False))
        results = {}
        deadline = time.monotonic()+15
        while len(results)<4 and time.monotonic()<deadline:
            result = t.poll()
            if result:
                results[result[0]] = result[1:]
            time.sleep(.005)
        full = results[0][0]
        self.assertEqual((full.body,full.headers['ETag']),(b'data','"tile1"'))
        self.assertNotIn('Set-Cookie', full.headers)
        self.assertEqual((results[1][0].status, results[1][0].body), (304,b''))
        self.assertEqual(results[2][1].code,302)
        self.assertEqual(results[3][1].attempts,1)
        self.assertEqual(results[1][0].headers['Cache-Control'],'max-age=300, no-store')
        self.assertEqual(results[1][0].headers['Vary'],'Origin, Cookie')
        self.assertNotIn('/secret', self.paths)


if __name__ == '__main__':
    unittest.main()
