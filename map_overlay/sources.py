"""Map providers are independent of imagery import and geocoding."""
import re
from urllib.parse import urlsplit
from ..downloads import Request

AGENT = 'Blosm/MapOverlay (+https://prochitecture.com/)'
TILES = 'https://tile.openstreetmap.org/{z}/{x}/{y}.png'
CREDIT = ('© OpenStreetMap contributors','https://www.openstreetmap.org/copyright')


def https(url):
    try:
        split = urlsplit(url)
        return (split.scheme == 'https' and bool(split.hostname) and split.username is None
                and not split.fragment and '\\' not in url and not any(c.isspace() for c in url))
    except ValueError:
        return False


def unavailable(provider,*args):
    try:
        return provider.unavailable(*args) or ''
    except Exception:
        return 'Check provider settings'


class Registry:
    def __init__(self, default=None):
        self.default = default
        self.entries = {default.id:default} if default else {}

    def register(self, provider):
        if isinstance(self.default, Standard) and (provider.scheme != 'xyz' or provider.size not in (256,512,1024)
                or not 0 <= provider.minimum <= provider.maximum <= 24):
            raise ValueError('Unsupported raster scheme or zoom range')
        if (not re.fullmatch('[a-z][a-z0-9_]{0,62}',provider.id)
                or not provider.name.strip() or provider.id in self.entries):
            raise ValueError('Invalid or duplicate provider')
        self.entries[provider.id] = provider

    def unregister(self, key):
        if not self.default or key != self.default.id:
            self.entries.pop(key,None)

    def all(self):
        return tuple(self.entries.values())


class Standard:
    osm_search = True
    id, name, style = 'osm', 'OpenStreetMap Standard', 'standard'
    size, minimum, maximum = 256, 0, 19
    scheme, attribution, layers, cache = 'xyz', CREDIT, (), True

    def unavailable(self, prefs):
        url = getattr(prefs,'osmRasterTilesUrlTemplate',TILES)
        if not https(url) or not all(k in url for k in ('{z}','{x}','{y}')):
            return 'Invalid OpenStreetMap tile URL template'
        return ''

    def request(self, prefs, layer, z, x, y):
        url = getattr(prefs,'osmRasterTilesUrlTemplate',TILES)
        for key,value in zip(('{z}','{x}','{y}'), (z,x,y)):
            url = url.replace(key,str(value))
        return Request(url, {'User-Agent':AGENT}, timeout=15., max_bytes=512<<10)


maps, layers = Registry(Standard()), Registry()
register_source, unregister_source, sources = maps.register, maps.unregister, maps.all
register_layer, unregister_layer = layers.register, layers.unregister
