"""Disposable, single-poller queue for visible work. No threads inside Blender."""
from dataclasses import dataclass, replace
from time import monotonic

from .admission import Busy
from .access import OnlineAccessError
from .transport import DownloadTransport, reap


class PreviewTransport:
    """Transport facade for a single tiled viewer. Idle panoramas own no lease."""
    def __init__(self, max_requests, max_bytes, max_buffer_bytes):
        self.max_requests = min(max_requests,max_buffer_bytes//max_bytes)
        self.options = max_requests, max_bytes, max_buffer_bytes
        self.inner = None
        self.interrupted = False

    def submit(self, request):
        if self.interrupted:
            raise Busy('Preview was interrupted')
        if not self.inner:
            self.inner = DownloadTransport(*self.options, preempt=self.preempt)
        return self.inner.submit(request)

    def poll(self):
        if self.interrupted:
            raise Busy('Preview was interrupted')
        try:
            reply = self.inner.poll()
        except Exception:
            self.preempt()
            raise
        if not self.inner.pending:
            self.close()
        return reply

    def preempt(self):
        self.interrupted = True
        self.close()

    def reset(self):
        self.interrupted = False
        self.close()

    def close(self):
        if self.inner:
            self.inner.close()
            self.inner = None


def message(error):
    code = getattr(error, 'code', None)
    if isinstance(error, OnlineAccessError):
        return 'Offline in Blender'
    if code in (401,403):
        return 'Access denied. Check credentials'
    if code == 429:
        return 'Rate limited. Try later'
    if code in (404, 422):
        return 'Location unavailable'
    if code == 'timeout' or isinstance(error, TimeoutError):
        return 'Request timed out'
    return 'Service unavailable'


@dataclass
class Work:
    key: tuple
    request: object
    done: object
    priority: int
    start: object


class Queue:
    """Identity prefix groups obsolete work. A discarded reply still occupies its slot."""
    def __init__(self, workers=4, factory=DownloadTransport):
        self.workers = max(1, min(4, workers))
        self.factory = factory
        self.todo, self.active = {}, {}
        self.transport = None
        self.waiting = self.closed = False
        self.submissions = self.peak = 0

    def __bool__(self):
        return bool(self.todo or self.active)

    def offer(self, key, request, done, priority=1, start=None):
        if self.closed or key in self.todo or any(w.key == key and w.done for w in self.active.values()):
            return False
        if sum(w.priority == priority for w in self.todo.values()) >= (48 if priority == 1 else 4):
            return False
        self.todo[key] = Work(key, replace(request, metadata=True, verify_tls=True, destination=''),
                              done, priority, start)
        return True

    def retain(self, group, keep=()):
        for key in list(self.todo):
            if key[0] == group and key not in keep:
                del self.todo[key]
        for w in self.active.values():
            if w.key[0] == group and w.key not in keep:
                w.done = None
        if self.active and not any(w.done for w in self.active.values()):
            self.release()

    def release(self):
        if self.transport:
            self.transport.close()
        self.transport = None
        self.active.clear()

    def preempt(self):
        interrupted = list(self.active.values())
        self.release()
        for w in interrupted:
            if w.done:
                # A submitted explicit lookup must never be resubmitted implicitly.
                if w.priority == 0:
                    w.done(None, Busy())
                else:
                    self.todo[w.key] = w
        self.waiting = True

    def close(self):
        self.closed = True
        self.todo.clear()
        self.release()

    def step(self, busy=False):
        reap()
        self.waiting = busy and bool(self)
        if busy:
            if self.transport:
                self.preempt()
            return
        try:
            if self.active:
                reply = self.transport.poll()
                if reply:
                    identity, response, error = reply
                    w = self.active.pop(identity)
                    if w.done:
                        w.done(response, error)
            while self.todo and len(self.active) < self.workers:
                eligible = sorted(self.todo.values(), key=lambda w:w.priority)
                w = next((w for w in eligible if not w.start or w.start(monotonic())), None)
                if not w:
                    break
                if not self.transport:
                    self.transport = self.factory(max_requests=self.workers, max_bytes=2<<20,
                                                  max_buffer_bytes=8<<20, preempt=self.preempt)
                identity = self.transport.submit(w.request)
                self.active[identity] = self.todo.pop(w.key)
                self.submissions += 1
                self.peak = max(self.peak,len(self.active))
        except Busy:
            self.waiting = True
        except Exception as error:
            failed = list(self.active.values())+list(self.todo.values())
            self.todo.clear()
            self.release()
            for w in failed:
                if w.done:
                    w.done(None,error)
        if not self.active:
            self.release()
