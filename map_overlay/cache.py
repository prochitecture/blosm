"""Small cache for XYZ services that permit local storage. Keys contain no URL."""
from email.utils import parsedate_to_datetime
import json
import re
import sqlite3
import time


def expiry(headers, now):
    control = headers.get('Cache-Control','').lower()
    if 'no-store' in control or headers.get('Vary') == '*':
        return None
    if 'no-cache' in control:
        return 0
    match = re.search(r'\bmax-age\s*=\s*"?(\d+)', control)
    if match:
        age = headers.get('Age','')
        return now + max(0, min(int(match[1]),31536000)-(int(age) if age.isdecimal() else 0))
    try:
        return parsedate_to_datetime(headers['Expires']).timestamp()
    except (KeyError,ValueError,TypeError,OverflowError):
        return now+7*86400


def validators(headers):
    return {out:headers[key] for key,out in (('ETag','If-None-Match'),('Last-Modified','If-Modified-Since'))
            if isinstance(headers.get(key),str) and 0<len(headers[key])<=512 and
            headers[key].isascii() and headers[key].isprintable()}


def fresh_until(headers, received, *, invariant=()):
    """Explicit HTTP freshness only. Vary must be stable for this cache key."""
    control = headers.get('Cache-Control','').lower()
    vary = {field.strip().lower() for field in headers.get('Vary','').split(',')}
    if 'no-store' in control or vary - {''} - set(invariant):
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


class Cache:
    def __init__(self, path):
        self.db = None
        db = None
        try:
            path.mkdir(parents=True,exist_ok=True)
            db = sqlite3.connect(path/'tiles.sqlite3', timeout=0)
            db.execute('PRAGMA max_page_count=32768')
            db.execute('PRAGMA journal_mode=WAL')
            db.execute('PRAGMA wal_autocheckpoint=512')
            db.execute('PRAGMA synchronous=NORMAL')
            db.execute('CREATE TABLE IF NOT EXISTS tiles (key TEXT PRIMARY KEY, expires REAL, headers TEXT, body BLOB)')
            # SQLite can open an existing database read-only. Verify write
            # access without modifying any cached tiles before choosing it.
            with db:
                db.execute('DELETE FROM tiles WHERE 0')
            self.db = db
        except (sqlite3.Error,OSError):
            if db is not None:
                db.close()

    def get(self, key):
        if self.db:
            try:
                row = self.db.execute('SELECT expires, headers, body FROM tiles WHERE key=? AND length(body)<=524288',
                                      (json.dumps(key),)).fetchone()
                if row:
                    return (row[0]>time.time(),json.loads(row[1]),row[2])
            except (sqlite3.Error,ValueError):
                pass
        return False,{},None

    def put(self, key, headers, body):
        if not self.db:
            return
        expires = expiry(headers,time.time())
        try:
            with self.db:
                if expires is None:
                    self.db.execute('DELETE FROM tiles WHERE key=?',(json.dumps(key),))
                else:
                    if self.db.execute('SELECT count(*) FROM tiles').fetchone()[0] >= 1800:
                        self.evict()
                    self.db.execute('INSERT OR REPLACE INTO tiles VALUES (?,?,?,?)',
                                    (json.dumps(key),expires,json.dumps(headers),body))
        except sqlite3.Error:
            try:
                with self.db:
                    self.evict()
            except sqlite3.Error:
                pass

    def remove(self, key):
        self.put(key,{'Cache-Control':'no-store'},b'')

    def evict(self):
        self.db.execute('DELETE FROM tiles WHERE rowid IN (SELECT rowid FROM tiles ORDER BY expires LIMIT 96)')

    def close(self):
        if self.db:
            self.db.close()
            self.db = None
