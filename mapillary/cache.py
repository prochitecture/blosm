"""Shared computed coverage requests and short-lived private byte cache."""
from collections import OrderedDict
from hashlib import sha256
from time import time
from urllib.parse import urlencode

from ..downloads import Request
from ..map_overlay.cache import fresh_until
from .tiles import MAX_TILE_BYTES

TILE_URL = 'https://tiles.mapillary.com/maps/vtp/mly1_computed_public/2/{z}/{x}/{y}'


def tile_request(url, token, scope):
    url += ('&' if '?' in url else '?') + urlencode({'access_token': token})
    return Request(url, headers={'Accept-Encoding':'gzip'}, decode_gzip=True,
                   auth_scope=scope, max_bytes=MAX_TILE_BYTES)


class CoverageCache:
    """One credential scope at a time. Never use a token-bearing URL as a key."""
    def __init__(self, budget=128<<20):
        self.budget = budget
        self.entries = OrderedDict()
        self.clear()

    def clear(self):
        self.entries.clear()
        self.size = 0
        self.scope = None

    def authorize(self, token):
        scope = sha256(token.encode()).hexdigest() if token else None
        if scope != self.scope:
            self.clear()
            self.scope = scope
        return scope

    def discard(self, tile):
        item = self.entries.pop(tile,None)
        if item:
            self.size -= len(item[1])

    def get(self, scope, tile):
        if scope != self.scope or tile not in self.entries:
            return None
        expiry,body = self.entries[tile]
        if expiry <= time():
            self.discard(tile)
            return None
        self.entries.move_to_end(tile)
        return body

    def put(self, scope, tile, response):
        if not scope or scope != self.scope:
            return
        self.discard(tile)
        now = time()
        expiry = fresh_until(response.headers,now,invariant=('accept-encoding',))
        body = response.body
        if (response.status != 200 or not expiry or expiry<=now or
                len(body)>min(MAX_TILE_BYTES,self.budget)):
            return
        while self.size+len(body)>self.budget or len(self.entries)>=256:
            self.discard(next(iter(self.entries)))
        self.entries[tile] = min(expiry,now+1800),body
        self.size += len(body)


coverage_cache = CoverageCache()
