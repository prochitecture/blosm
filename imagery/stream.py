"""Bounded session-only panorama acquisition. All calls run outside drawing."""
from time import monotonic

from .pyramid import Panorama


class Page:
    """Only keep the fallback and the detail textures needed in this view."""
    def __init__(self, spec):
        self.spec = spec
        self.textures = {}
        self.base = dict.fromkeys(spec.base(), (-1., -1., 1., 1.))
        self.rects = self.base.copy()
        self.rays = None
        self.position = self.convergence = None
        self.detail_keys = frozenset()
        self.mask = None
        self.failed = set()

    @property
    def ready(self):
        return all(key in self.textures for key in self.base)

    def update(self, details):
        self.rects = self.base | details
        self.failed.intersection_update(self.rects)
        for key in tuple(self.textures):
            if key not in self.rects:
                del self.textures[key]


class Stream:
    """One bounded transport, one pending preview and one displayed panorama.

    A provider generator yields metadata requests and returns a Panorama.
    The transport is also used for concurrent tile retrieval. No tile URL or
    response may escape into viewer status, scene data, or diagnostics.
    """
    def __init__(self, source, transport, upload):
        self.source = source
        self.transport = transport
        self.upload = upload
        self.pending = {}
        self.description = self.incoming = self.current = None
        self.generation = 0

    def cancel(self):
        self.generation += 1
        if self.description is not None:
            self.description.close()
        self.description = self.incoming = None
        # Drop stale responses as they arrive. They still count against
        # transport capacity and cannot accumulate an unbounded queue.
        self.request = None

    def close(self):
        try:
            self.cancel()
        finally:
            self.transport.close()
            self.current = self.source = None
            self.pending.clear()

    def start(self, key):
        self.cancel()
        self.description = self.source.describe(key)
        self._advance(None)

    def _advance(self, data):
        try:
            self.request = self.description.send(data)
        except StopIteration as result:
            if not isinstance(result.value, Panorama):
                raise ValueError('Missing panorama description')
            self.incoming = Page(result.value)
            self.description = self.request = None

    def accept(self):
        if not self.incoming or not self.incoming.ready:
            raise RuntimeError('Preview incomplete')
        self.current, self.incoming = self.incoming, None

    def _submit(self):
        page = self.incoming or self.current
        if self.description is not None:
            if self.request is not None and len(self.pending) < self.transport.max_requests:
                self.pending[self.transport.submit(self.request)] = self.generation, None
                self.request = None
        elif page is not None:
            busy = set(self.pending.values())
            for key in page.rects:
                if len(self.pending) >= self.transport.max_requests:
                    break
                if key in page.textures or key in page.failed or (self.generation, key) in busy:
                    continue
                request = self.source.tile(page.spec, *key)
                self.pending[self.transport.submit(request)] = self.generation, key

    def step(self, budget):
        until = monotonic() + budget
        changed = False
        self._submit()
        while self.pending:
            response = self.transport.poll()
            if response is None:
                break
            identity, data, error = response
            generation, tile = self.pending.pop(identity)
            if generation == self.generation:
                if tile is None:
                    if error:
                        raise error
                    self._advance(data)
                else:
                    page = self.incoming or self.current
                    if tile in page.rects:
                        try:
                            if error:
                                raise error
                            page.textures[tile] = self.upload(page.spec, tile, data)
                        except Exception:
                            if tile in page.base:
                                raise
                            # One missing detail tile should not blank the view
                            # or cause repeated requests on every idle tick.
                            page.failed.add(tile)
                changed = True
            self._submit()
            if monotonic() >= until:
                break
        return changed
