"""Version 1 is data only. No URLs or labels from this module are executed."""
from dataclasses import dataclass
from datetime import date, datetime, timezone
from base64 import b64decode
import json
import re
from urllib.parse import urlsplit, parse_qsl
from ..imagery.image_data import image_info

LIMIT = 2 << 20
HOSTS = {'github.com','www.youtube.com','youtu.be','prochitecture.com','www.prochitecture.com'}
KINDS = {'tutorial','video','asset_package','showcase','announcement','promotion'}
CHANNELS = ('Releases','Stories','Promotions')


def enabled(prefs, channel):
    return getattr(prefs,'news'+channel,True)


def version(value):
    if isinstance(value,str) and re.fullmatch(r'\d{1,6}\.\d{1,6}\.\d{1,6}',value,re.ASCII):
        return tuple(map(int,value.split('.')))
    if isinstance(value,tuple) and len(value)==3 and all(type(n) is int and n>=0 for n in value):
        return value


def text(s, limit):
    if (not isinstance(s,str) or not s.strip() or len(s)>limit or not s.isprintable()
            or '<' in s or '>' in s):
        raise ValueError('Invalid plain text')
    return s.strip()


def link(url):
    url = text(url,2048)
    p = urlsplit(url)
    if (p.scheme!='https' or p.netloc.lower() not in HOSTS or '\\' in url or
            not url.isascii() or ' ' in url or re.search(r'%(?:00|0d|0a)',url,re.I)):
        raise ValueError('Unsupported destination')
    if any(re.search('token|secret|password|credential|auth|key|session',key,re.I)
           for key,_ in parse_qsl(p.query,keep_blank_values=True,max_num_fields=16)):
        raise ValueError('Credentials are not allowed in links')
    return url


def thumbnail(value):
    if not isinstance(value,str) or len(value)>350000:
        raise ValueError()
    prefix,sep,encoded = value.partition(',')
    magic = {'data:image/jpeg;base64':b'\xff\xd8','data:image/png;base64':b'\x89PNG'}.get(prefix)
    if not magic or not sep:
        raise ValueError()
    body = b64decode(encoded,validate=True)
    if len(body)>256*1024 or not body.startswith(magic):
        raise ValueError()
    info = image_info(body)
    if info[0]*info[1]>1000000 or info[2]!=1:
        raise ValueError()
    return body,info


@dataclass(frozen=True)
class Card:
    id: str
    kind: str
    title: str
    description: str
    links: tuple
    image: str = ''
    priority: int = 0
    start: date = date.min
    end: date = date.max
    severity: str = ''


def day(item, key, fallback):
    if key not in item:
        return fallback
    value = item[key]
    if not isinstance(value,str) or not re.fullmatch(r'\d{4}-\d{2}-\d{2}',value):
        raise ValueError()
    return date.fromisoformat(value)


def parse(body):
    if not 0<len(body)<=LIMIT:
        raise ValueError('Invalid feed size')
    data = json.loads(body)
    if (not isinstance(data,dict) or type(data.get('schema_version')) is not int
            or data['schema_version']!=1 or not isinstance(data.get('asset_releases'),list)
            or not isinstance(data.get('items'),list)):
        raise ValueError('Invalid feed')
    # No package evaluator exists yet. Never infer installation from assets.zip.
    release = data.get('latest_blosm_release')
    if not isinstance(release,dict) or not all(version(release.get(k)) for k in ('version','min_blender_version')):
        raise ValueError('Invalid release')
    for key in ('changelog_url','download_url'):
        link(release.get(key))
    text(release.get('title'),120)
    text(release.get('description'),500)
    items,seen = [],set()
    for item in data['items'][:40]:
        try:
            if not isinstance(item,dict) or item['type'] not in KINDS or type(item['priority']) is not int:
                continue
            key = text(item['id'],100)
            if key in seen or key.startswith('release:'):
                continue
            card = Card(key,item['type'],text(item['title'],120),text(item['description'],500),
                        ((text(item['button'],64),link(item['url'])),),item.get('image',''),
                        item['priority'],day(item,'published',date.min),day(item,'expires',date.max))
            items.append(card)
            seen.add(key)
        except (TypeError,KeyError,ValueError):
            continue
    return release, sorted(items,key=lambda c:-c.priority)


def eligible(feed, installed, blender, prefs, dismissed, today=None):
    if not feed:
        return []
    today = today or datetime.now(timezone.utc).date()
    r,items = feed
    cards = []
    current,latest = version(installed),version(r['version'])
    if current and latest>current and enabled(prefs,'Releases'):
        key = 'release:'+r['version']
        if key not in dismissed:
            severity = next(label for label,a,b in zip(('Major','Minor','Patch'),latest,current) if a!=b)
            links = (("What's new",r['changelog_url']),)
            details = r['description']
            if r['title']!='Blosm '+r['version']:
                details = r['title']+' · '+details
            if version(blender)>=version(r['min_blender_version']):
                links += (('Get update',r['download_url']),)
            else:
                details = 'Requires Blender '+r['min_blender_version']+' or newer. '+details
            heading = '.'.join(map(str,current))+' → '+r['version']
            cards.append(Card(key,'update',heading,details,links,
                              r.get('image','') if severity=='Major' else '',severity=severity))
    for c in items:
        channel = 'Promotions' if c.kind in ('promotion','asset_package') else 'Stories'
        if c.id not in dismissed and enabled(prefs,channel) and c.start<=today<c.end:
            cards.append(c)
    return cards
