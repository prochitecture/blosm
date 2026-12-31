"""Explicit Nominatim searches and optional compatible service adapters."""
from collections import OrderedDict
from dataclasses import dataclass
import json
import re
from time import monotonic
from urllib.parse import urlencode

from ..downloads import Request
from ..downloads.preview import message
from ..map_overlay.geo import GeoPoint, GeoBounds
from ..map_overlay.sources import AGENT, CREDIT, Registry, https, unavailable

ENDPOINT = 'https://nominatim.openstreetmap.org/search'
_NUMBER = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)'
_PAIR = re.compile(rf'\s*({_NUMBER})\s*,\s*({_NUMBER})\s*')
_cache = OrderedDict()


@dataclass(frozen=True)
class Place:
    label: str
    point: GeoPoint
    bounds: GeoBounds | None = None
    token: str = ''


def coordinates(text):
    pair = _PAIR.fullmatch(text)
    if pair:
        point = GeoPoint(*map(float,pair.groups()))
        if not point.valid():
            raise ValueError('Enter latitude ±85.0511°, longitude ±180°')
        return Place(text.strip(), point)


def _number(value):
    if isinstance(value,bool) or not isinstance(value,(int,float,str)):
        raise ValueError()
    return float(value)


class Nominatim:
    id, name = 'nominatim','Nominatim'
    autocomplete, attribution = False,CREDIT
    next_allowed = 0.

    def unavailable(self, prefs, source):
        if not getattr(source,'osm_search',False):
            return 'Incompatible with this map'
        endpoint = getattr(prefs,'nominatimSearchUrl',ENDPOINT)
        if not https(endpoint) or '?' in endpoint:
            return 'Invalid Nominatim search URL'
        return ''

    def admit(self, now):
        if now < self.next_allowed:
            return False
        self.next_allowed = now+1.05
        return True

    def request(self, prefs, text, suggest):
        if suggest:
            raise ValueError('Nominatim requires explicit submission')
        url = getattr(prefs,'nominatimSearchUrl',ENDPOINT)+'?'+urlencode(dict(q=text,format='jsonv2',limit=5))
        return Request(url,{'User-Agent':AGENT},timeout=12.,max_bytes=256<<10,retry=False)

    def parse(self, body):
        data = json.loads(body)
        if not isinstance(data,list):
            raise ValueError()
        matches = []
        for record in data[:5]:
            try:
                label = record['display_name']
                p = GeoPoint(_number(record['lat']),_number(record['lon']))
                if not p.valid() or not isinstance(label,str) or not label.strip() or not label.isprintable():
                    continue
                bounds = None
                if 'boundingbox' in record:
                    south,north,west,east = map(_number,record['boundingbox'])
                    b = GeoBounds(west,south,east,north)
                    if not b.error() and west<=p.lon<=east and south<=p.lat<=north:
                        bounds = b
                matches.append(Place(label[:240],p,bounds))
            except (TypeError,KeyError,ValueError,OverflowError):
                continue
        if data and not matches:
            raise ValueError()
        return matches


registry = Registry(Nominatim())
register_provider, unregister_provider, providers = registry.register, registry.unregister, registry.all


class Search:
    """Changing text or provider invalidates outstanding results without retransmission."""
    def __init__(self, session, queue, prefs, publish, center, *, choice=None):
        self.choice = choice
        self.session, self.queue, self.prefs = session,queue,prefs
        self.publish, self.center = publish,center
        self.text, self.generation, self.pending = '',0,None
        self.provider = self.identity = None
        self.multiple_providers = False

    def configure(self, source, requested=None):
        state = (source, getattr(self.prefs,'nominatimSearchUrl',ENDPOINT),
                 tuple((p,unavailable(p,self.prefs,source)) for p in providers()))
        if state==self.identity and not requested:
            return
        self.identity = state
        preferred = requested or (self.choice.value if self.choice else 'nominatim')
        usable = [p for p,reason in state[2] if not reason]
        self.multiple_providers = len(usable)>1
        self.provider = next((p for p in usable if p.id==preferred),usable[0] if usable else None)
        if requested and self.provider and self.provider.id==requested and self.choice:
            self.choice.save(requested)
        self.clear()

    def clear(self):
        self.generation += 1
        self.pending = None
        self.queue.retain('query')
        self.publish([],'')

    def edit(self, text):
        self.text = text
        self.clear()
        if self.provider and self.provider.autocomplete and len(text.strip())>=3 and not _PAIR.fullmatch(text):
            self.pending = monotonic()+.4

    def tick(self):
        if self.pending and monotonic()>=self.pending:
            self.submit(suggest=True)

    def select(self, place):
        if place.token:
            self.submit(resolve=place)
        else:
            self.clear()
            self.center(place)

    def submit(self, suggest=False, resolve=None):
        text = self.text.strip()
        self.clear()
        if not text:
            return
        try:
            place = coordinates(text)
        except ValueError as exc:
            self.publish([],str(exc))
            return
        if place:
            self.center(place)
            return
        p = self.provider
        if not p:
            self.publish([],'Check search provider settings')
            return
        cache_key = (self.identity[1],text)
        if p is registry.default and cache_key in _cache:
            stamp, places = _cache[cache_key]
            if monotonic()-stamp < 86400:
                self.publish(places,'' if places else 'No results')
                return
        try:
            req = p.resolve(self.prefs,resolve) if resolve else p.request(self.prefs,text,suggest)
        except Exception:
            self.publish([],'Check search settings')
            return
        key = ('query',self.generation)
        ticket = self.session.ticket(key)
        self.publish([],'Searching…')

        def done(response,error):
            if key[1]!=self.generation or not self.session.accepts(ticket):
                return
            if p is registry.default:
                p.next_allowed = monotonic()+1.05
                delay = getattr(error,'headers',{}).get('Retry-After','') if error else ''
                if delay.isdecimal():
                    p.next_allowed = max(p.next_allowed,monotonic()+min(int(delay[:8]),86400))
            if error:
                self.publish([],message(error)+' · Enter to retry')
                return
            try:
                places = list(p.parse(response.body))[:8]
                if not all(isinstance(item,Place) and (item.token or item.point.valid()) and
                           (not item.bounds or not item.bounds.error()) for item in places):
                    raise ValueError()
            except Exception:
                self.publish([],'Invalid search response · Enter to retry')
                return
            if p is registry.default:
                _cache[cache_key] = monotonic(),places
                if len(_cache)>128:
                    _cache.popitem(last=False)
            if resolve and places and not places[0].token:
                self.center(places[0])
            else:
                self.publish(places,'' if places else 'No results')

        self.queue.offer(key,req,done,0,getattr(p,'admit',None))
