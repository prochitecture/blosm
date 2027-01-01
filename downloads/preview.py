"""Disposable, single-poller queue for visible work. No threads inside Blender."""
from dataclasses import dataclass, replace
from time import monotonic

from .admission import Busy
from .access import OnlineAccessError, require_online_access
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
    def __init__(self, workers=4, factory=DownloadTransport, *, keep_alive=0., response_limit=2<<20):
        self.response_limit = response_limit
        self.workers = max(1, min(4, workers))
        self.factory = factory
        self.todo, self.active = {}, {}
        self.transport = None
        self.keep_alive = keep_alive
        self.parked = None
        self.expires = 0.
        self.drain_until = 0.
        self.waiting = self.closed = False
        self.submissions = self.peak = 0

    def __bool__(self):
        return bool(self.todo or self.active)

    def offer(self, key, request, done, priority=1, start=None):
        if self.closed or key in self.todo or any(w.key == key and w.done for w in self.active.values()):
            return False
        if sum(w.priority == priority for w in self.todo.values()) >= (48 if priority == 1 else 4):
            return False
        # A registered vector layer can require a larger transport envelope.
        # Ordinary requests keep the original preview cap unless explicitly sized.
        request = replace(request, metadata=True, verify_tls=True, destination='',
                          max_bytes=request.max_bytes or (2<<20))
        self.todo[key] = Work(key, request, done, priority, start)
        return True

    def retain(self, group, keep=(), *, grace=0.):
        for key in list(self.todo):
            if key[0] == group and key not in keep:
                del self.todo[key]
        for w in self.active.values():
            if w.key[0] == group and w.key not in keep:
                w.done = None
        if self.active and not any(w.done for w in self.active.values()):
            # A second gesture can obsolete the whole batch just before the
            # replies arrive. Let those replies free their slots briefly so
            # we can reuse the process. Never extend the wait on each move.
            if (grace and keep and self.keep_alive and self.transport.authenticated
                    and all(w.key[0]==group for w in self.active.values())):
                if not self.drain_until:
                    self.drain_until = monotonic()+grace
            else:
                self.release()

    def release(self):
        self.drain_until = 0.
        if self.parked:
            self.parked.close()
            self.parked = None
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

    def step(self, busy=False, *, until=0.):
        reap()
        if self.parked:
            try:
                require_online_access()
                if busy or monotonic()>=self.expires or self.parked.process.poll() is not None:
                    self.release()
            except OnlineAccessError:
                self.release()
        self.waiting = busy and bool(self)
        if busy:
            if self.transport:
                self.preempt()
            return
        try:
            # Collect a burst of already available tile replies within the
            # caller's time budget. Texture uploads stay on separate turns.
            while self.active:
                reply = self.transport.poll()
                if not reply:
                    break
                identity, response, error = reply
                w = self.active.pop(identity)
                if w.done:
                    w.done(response, error)
                if w.key[0]!='tile' or monotonic()>=until:
                    break
            if self.drain_until and self.active and monotonic()>=self.drain_until:
                self.release()
            while self.todo and len(self.active) < self.workers:
                eligible = sorted(self.todo.values(), key=lambda w:w.priority)
                w = next((w for w in eligible if not w.start or w.start(monotonic())), None)
                if not w:
                    break
                if not self.transport and not self.parked:
                    self.transport = self.factory(max_requests=self.workers, max_bytes=self.response_limit,
                                                  max_buffer_bytes=self.workers*self.response_limit, preempt=self.preempt)
                # submit reacquires admission and can raise Busy. Keep the
                # original idle deadline until a request actually starts.
                identity = (self.transport or self.parked).submit(w.request)
                if self.parked:
                    self.transport,self.parked = self.parked,None
                self.active[identity] = self.todo.pop(w.key)
                self.drain_until = 0.
                self.submissions += 1
                self.peak = max(self.peak,len(self.active))
            if not self.active and self.transport and self.keep_alive:
                self.drain_until = 0.
                self.transport.park()
                self.parked,self.transport = self.transport,None
                self.expires = monotonic()+self.keep_alive
        except Busy:
            self.waiting = True
        except Exception as error:
            failed = list(self.active.values())+list(self.todo.values())
            self.todo.clear()
            self.release()
            for w in failed:
                if w.done:
                    w.done(None,error)
        if not self.active and self.transport:
            self.release()
