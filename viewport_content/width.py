"""Docked news width in logical pixels, independent of the current UI scale."""
from math import floor

from ..map_overlay.storage import Choice

MIN_COLUMN = 228
MIN_MAP = 440


def width_choice(preferred,config):
    return Choice('news-width.txt','auto',preferred,config,pattern=b'auto|[1-9][0-9]{2,3}')


def placement(r,font,preferred=None):
    limit = max(280,floor(20*font))
    automatic = min(limit,max(MIN_COLUMN,round(.30*r.width)))
    if r.height<340 or r.width<MIN_MAP+MIN_COLUMN:
        return 'compact',automatic
    width = automatic if preferred is None else max(MIN_COLUMN,round(preferred))
    return 'column',min(width,limit,floor(r.width-MIN_MAP))
