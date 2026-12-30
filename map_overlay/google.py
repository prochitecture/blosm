"""Session-scoped Google 2D maps for the area picker. No persistent imagery."""
import json
import re
from collections import OrderedDict
from email.utils import parsedate_to_datetime
from time import time
from urllib.parse import urlencode

from ..downloads import Request
from ..downloads.preview import message
from ..viewport.ui import Rect
from .cache import validators
from .geo import inverse

BASE = 'https://tile.googleapis.com'
STYLES = ('Roadmap','Satellite','Hybrid')
MAX_CREDIT_ROWS = 4  # During a fade both zoom levels can have two lines of credits.


def api_key(prefs):
    return getattr(prefs,'googleMapsApiKey','').strip()


def bounds(z,x0,y0,x1,y1):
    n = 1<<z
    nw,se = inverse(x0/n,y0/n),inverse((x1+1)/n,(y1+1)/n)
    return dict(north=nw.lat,south=se.lat,west=max(-179.99999999,nw.lon),
                east=min(179.99999999,se.lon))


def tile_limit(regions,z,x,y):
    """The most detailed overlapping rectangle wins for this tile."""
    b = bounds(z,x,y,x,y)
    return next((level for level,w,s,e,n in regions
                 if w<b['east'] and e>b['west'] and s<b['north'] and n>b['south']),-1)


def _credit_parts(text):
    """Compare the English viewport notices without rewriting their display text."""
    parts = set()
    for section in re.split(r' (?=Map data ©)',text):
        match = re.fullmatch(r'(Imagery|Map data) © ?([0-9]{4}) ([^©]+)',section)
        if not match:
            # Unknown formats are comparable only as identical notices.
            return frozenset((text,))
        kind,year,names = match.groups()
        # A comma before a company suffix belongs to the provider's name.
        providers = re.split(r', (?!(?:Inc|Corp|Co|Ltd|LLC|LLP|PLC)\b)',names,flags=re.I)
        parts.update((kind,year,name) for name in providers)
    return frozenset(parts)


def combined_credit(outgoing,current):
    """Show each original notice unless another one covers all of its credits."""
    notices = dict.fromkeys(c for c in outgoing if c and c!=current)
    if not notices:
        return current
    if current:
        notices[current] = None
    # A rapid zoom can leave more than one earlier level on screen.
    groups = {_credit_parts(text):text for text in notices}
    return ' · '.join(text for parts,text in groups.items()
                      if not any(parts<other for other in groups))


def credit_lines(text,width,measure,limit=2):
    """Wrap complete credits, respecting the painter's length limit."""
    def fits(line):
        return len(line)<=512 and measure(line)<=width
    if not text:
        return ()
    if fits(text):
        return (text,)
    # Find the last word boundary that fits. Prefer a balanced split when
    # possible, but keep the second line intact even with uneven word widths.
    spaces = [i for i,c in enumerate(text) if c==' ']
    lo,hi = 0,len(spaces)
    while lo<hi:
        mid = (lo+hi)//2
        if fits(text[:spaces[mid]]):
            lo = mid+1
        else:
            hi = mid
    if lo:
        cut = spaces[lo-1]
        if fits(text[cut+1:]):
            middle = min(spaces[:lo],key=lambda i:abs(2*i-len(text)))
            if fits(text[middle+1:]):
                cut = middle
            return text[:cut],text[cut+1:]
        if limit>2:
            rest = credit_lines(text[cut+1:],width,measure,limit-1)
            if rest:
                return (text[:cut],)+rest
    return None


def credit_panes(text,link,left,details,row,measure):
    """Pin both bottom-right corners independently of the current zoom's credits."""
    right = link.x+link.width
    start = details.x+details.width+8 if details else left
    gap,padding = 6,16
    y = link.y
    # Choose the arrangement from the space alone. The old and new credits
    # can briefly appear together, then shrink to a single notice or none.
    # Keep a minimum text column even when the dimensions pane is hidden.
    if link.x-gap-start >= max(3*link.width,(right-left)/2):
        right = link.x-gap
    else:
        start = left
        y += max(link.height,details.height if details else 0)+gap
    lines = credit_lines(text,right-start-padding,measure,MAX_CREDIT_ROWS)
    if not lines:
        # Empty Satellite credit is valid. None means it cannot be shown in full.
        return link,None,lines
    width = max(map(measure,lines))+padding
    height = max(link.height,len(lines)*row)
    return link,Rect(right-width,y,width,height),lines


def cache_deadline(headers, received):
    """Private, session-only reuse. No default Google response lifetime."""
    control = headers.get('Cache-Control','').lower()
    vary = {field.strip().lower() for field in headers.get('Vary','').split(',')}
    # These three headers are always absent from the tile requests.
    if 'no-store' in control or vary - {'','origin','x-origin','referer'}:
        return None
    deadline = 0
    if 'no-cache' not in control:
        try:
            date = parsedate_to_datetime(headers['Date']).timestamp() if 'Date' in headers else received
            age = max(0,received-date,int(headers.get('Age','0')))
            ages = [s.strip() for s in control.split(',') if s.strip().startswith('max-age')]
            if ages:
                match = re.fullmatch(r'max-age\s*=\s*(\d+|"\d+")',ages[0])
                if match and len(ages)==1:
                    deadline = received+int(match[1].strip('"'))-age
            elif 'Expires' in headers:
                deadline = received+parsedate_to_datetime(headers['Expires']).timestamp()-date-age
        except (ValueError,TypeError,OverflowError,OSError):
            pass
    if deadline>received or validators(headers):
        return deadline
    return None


class Google:
    scheme, size, minimum, maximum = 'xyz',256,0,22
    layers, cache, osm_search = (),False,False
    max_viewports, max_regions = 16,4096
    attribution = ('Google Maps','https://www.google.com/help/terms_maps/')

    def __init__(self, style, key):
        self.style = style.lower()
        self.id,self.name = 'google_'+self.style,'Google '+style
        self.key = key
        self.viewports = OrderedDict()
        self.token,self.expiry = '',0
        self.pending = self.target = self.coverage = None
        self.error = self.credit = ''
        self.failed_viewport = None
        self.limited_to = None
        self.regions = []

    def unavailable(self,prefs):
        return '' if self.key and self.key==api_key(prefs) else 'Check Google Maps key'

    def stop(self,queue):
        self.pending = None
        queue.retain('google')
        self.target = None
        self.error = ''
        self.failed_viewport = None
        self.clear_viewports()

    def clear_viewports(self):
        self.coverage = None
        self.limited_to = None
        self.credit = ''
        self.regions = []
        self.viewports.clear()

    def retry(self,queue):
        target = self.target
        self.stop(queue)
        self.target = target
        self.token,self.expiry = '',0

    def needs_reset(self,online):
        return self.token and (not online or self.expiry<=time()+30)

    def plan(self,visible):
        if not visible:
            self.target = None
            self.limited_to = None
            return
        z,x,y = zip(*(key[-3:] for key in visible))
        target = (z[0],min(x),min(y),max(x),max(y))
        if target!=self.target:
            self.limited_to = None
        if self.failed_viewport and target!=self.failed_viewport:
            self.error = ''
            self.failed_viewport = None
        self.target = target

    def session_request(self):
        options = dict(mapType='roadmap' if self.style=='roadmap' else 'satellite',
                       language='en-US',region='US')
        if self.style=='hybrid':
            options.update(layerTypes=['layerRoadmap'],overlay=False)
        return Request(BASE+'/v1/createSession?'+urlencode(dict(key=self.key)),
                       {'Content-Type':'application/json'},method='POST',body=json.dumps(options),
                       timeout=15.,max_bytes=16384,retry=False)

    def get(self,path,**query):
        return Request(BASE+path+'?'+urlencode(dict(session=self.token,key=self.key,**query)),
                       timeout=15.,max_bytes=512<<10)

    def request(self,prefs,layer,z,x,y):
        return self.get(f'/v1/2dtiles/{z}/{x}/{y}')

    def accept_session(self,data):
        token,expiry = data['session'],int(data['expiry'])
        if (not isinstance(token,str) or not token or len(token)>4096 or expiry<=time()+30
                or data['tileWidth']!=256 or data['tileHeight']!=256):
            raise ValueError()
        self.token,self.expiry = token,expiry
        self.clear_viewports()

    def accept_viewport(self,data,target,headers=None):
        text = data['copyright']
        if not isinstance(text,str) or len(text)>1024:
            raise ValueError()
        # Satellite can explicitly return "" with valid zoom coverage (e.g.
        # Manhattan). Missing, whitespace-only and malformed fields still fail.
        empty_satellite = self.style=='satellite' and text==''
        # Attribution is rendered as single-line labels. Normalize Unicode
        # spaces and line breaks while keeping all provider names and symbols.
        text = ' '.join(text.replace('\u200e','').replace('\u200f','').split())
        if not text.isprintable() or (not text and not empty_satellite) or self.key in text or self.token in text:
            raise ValueError()
        rects = data.get('maxZoomRects',[])
        if not isinstance(rects,list) or len(rects)>self.max_regions or (empty_satellite and not rects):
            raise ValueError()
        regions = []
        for r in rects:
            limit = r['maxZoom']
            if isinstance(limit,str) and limit.isdecimal():
                limit = int(limit)
            if isinstance(limit,float) and limit.is_integer():
                limit = int(limit)
            if type(limit) is not int or limit<0:
                raise ValueError()
            west,south,east,north = (float(r[k]) for k in ('west','south','east','north'))
            if not (-180<=west<east<=180 and -90<=south<north<=90):
                raise ValueError()
            regions.append((limit,west,south,east,north))
        if regions:
            regions.sort(reverse=True)
            z,x0,y0,x1,y1 = target
            # A switch, fast wheel burst or pan may reach a grid before its
            # local limits are known. Keep the previous frame until replanned.
            ceiling = min(tile_limit(regions,z,x,y)
                          for x in range(x0,x1+1) for y in range(y0,y1+1))
            if ceiling<z:
                if z==self.minimum:
                    raise ValueError()
                self.limited_to = ceiling if ceiling>=0 else z-1
                return
        self.coverage,self.credit,self.regions = target,text,regions
        self.viewports.pop(target,None)
        if headers:
            now = time()
            deadline = min(cache_deadline(headers,now) or 0,self.expiry-30)
            # Only fresh metadata. A validator alone still costs a round trip.
            if deadline>now:
                self.viewports[target] = deadline,text,regions
                # Bound the total coverage data to one maximum-sized reply.
                while (len(self.viewports)>self.max_viewports or
                       sum(len(v[2]) for v in self.viewports.values())>self.max_regions):
                    self.viewports.popitem(last=False)

    def restore_viewport(self):
        # The adapter is scoped to one style, key and session. The target is
        # the exact zoom and tile bounds used to build the viewport request.
        if self.target not in self.viewports:
            return False
        deadline,text,regions = self.viewports[self.target]
        if time()>=deadline:
            del self.viewports[self.target]
            return False
        self.viewports.move_to_end(self.target)
        self.coverage,self.credit,self.regions = self.target,text,regions
        return True

    def covers(self,z,x,y):
        return not self.regions or tile_limit(self.regions,z,x,y)>=z

    def allows_zoom(self,view):
        """Check the proposed grid only where the current reply has authority."""
        if not self.coverage or not self.regions:
            return True
        level,x0,y0,x1,y1 = self.coverage
        shift = view.zoom-level
        if shift<0:
            return True
        for z,x,y in view.cells():
            if x0<=x>>shift<=x1 and y0<=y>>shift<=y1 and not self.covers(z,x,y):
                return False
        return True

    def prepare(self,queue,session,online):
        """One metadata request at a time, before admitting visible tiles."""
        if not online or not self.target or self.error or self.limited_to is not None:
            return False
        # A quick reversal can return to the still-active attribution while
        # a different grid is in flight. Its callback checks the target again.
        if self.coverage==self.target:
            return True
        if self.restore_viewport():
            session.invalidate()
            return True
        if self.pending:
            return False
        target = self.target if self.token else None
        if target:
            request = self.get('/tile/v1/viewport',zoom=target[0],**bounds(*target))
        else:
            request = self.session_request()
        key = ('google',self.id,target)
        ticket = session.ticket(key)

        def done(response,error):
            if self.pending is not done or not session.accepts(ticket):
                return
            self.pending = None
            if target and target!=self.target:
                return
            if error:
                self.error = ('Google denied this map or key' if getattr(error,'code',0) in (401,403)
                              else message(error))
            else:
                try:
                    data = json.loads(response.body)
                    if target:
                        self.accept_viewport(data,target,response.headers)
                    else:
                        self.accept_session(data)
                except (KeyError,ValueError,TypeError,OverflowError,RecursionError):
                    if target:
                        self.error = 'Invalid Google viewport data'
                        self.failed_viewport = target
                    else:
                        self.error = 'Invalid Google session data'
            session.invalidate()

        if queue.offer(key,request,done):
            self.pending = done
        return False
