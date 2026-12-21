"""Equirectangular image levels, oriented view frustum and tile selection.

Pixels and tile indices start at the top left. Angles are in radians clockwise
from north (pitch positive up). Each level describes real pixels, excluding
right/bottom padding in the last encoded tiles.
"""
from dataclasses import dataclass
from functools import lru_cache
import math
from math import ceil, cos, sin, pi, tau


@dataclass(frozen=True)
class Panorama:
    key: str
    levels: tuple  # (width, height) pairs in increasing resolution order
    tile_width: int
    tile_height: int
    heading: float = 0.
    pitch: float = 0.
    roll: float = 0.
    links: tuple = ()  # (destination key, geographic bearing) pairs
    copyright: str = ''
    report_url: str = ''
    date: str = ''
    location: tuple | None = None  # actual capture (latitude, longitude) in degrees

    def __post_init__(self):
        if not self.key or not 1 <= len(self.levels) <= 16:
            raise ValueError('Missing panorama or levels')
        if not all(type(v) is int and 1 <= v <= 1024 for v in (self.tile_width, self.tile_height)):
            raise ValueError('Invalid tile dimensions')
        previous = 0
        for w, h in self.levels:
            if (type(w) is not int or type(h) is not int or not previous < w or
                    h <= 0 or abs(w-2*h) > 2 or
                    ceil(w/self.tile_width)*ceil(h/self.tile_height) > 4096):
                raise ValueError('Invalid panorama pyramid')
            previous = w
        if not all(math.isfinite(v) for v in (self.heading, self.pitch, self.roll)):
            raise ValueError('Invalid panorama orientation')
        if self.location is not None:
            validate_location(self.location)
        if len(self.base()) > 8:
            raise ValueError('The coarsest level must fit in eight tiles')

    def base(self):
        w, h = self.levels[0]
        return tuple((0, x, y) for y in range(ceil(h/self.tile_height))
                     for x in range(ceil(w/self.tile_width)))

    def directions(self, yaw):
        """One link per local sector, nearest its axis. Preserve its true bearing."""
        axes = ('forward', 'right', 'back', 'left')
        moves, bearings, costs = {}, {}, {}
        for key, heading in self.links:
            if not key or key == self.key or not math.isfinite(heading):
                continue
            angle = (heading - yaw + pi) % tau - pi
            sector = math.floor(angle/(pi/2)+.5)
            name = axes[sector % 4]
            cost = abs(angle - sector*pi/2)
            if name not in moves or cost < costs[name]:
                moves[name], bearings[name], costs[name] = key, angle, cost
        return moves, bearings


def validate_location(location):
    if (not isinstance(location, tuple) or len(location) != 2 or
            not all(type(v) in (float, int) and -limit <= v <= limit
                    for v, limit in zip(location, (90, 180)))):
        raise ValueError('Invalid panorama coordinates')
    return location


def level_size(spec, z):
    return (*spec.levels[z], spec.tile_width, spec.tile_height)


@lru_cache(maxsize=12)
def _grid(width, height, tw, th):
    """Geometry only. The cache contains no provider data, IDs or imagery."""
    grid = []
    for y in range(ceil(height/th)):
        top = pi/2 - pi*y*th/height
        bottom = pi/2 - pi*min(1., (y+1)*th/height)
        for x in range(ceil(width/tw)):
            left = tau*x*tw/width - pi
            right = tau*min(1., (x+1)*tw/width) - pi
            corners = tuple((sin(lon)*cos(lat), sin(lat), -cos(lon)*cos(lat))
                            for lat in (top, bottom) for lon in (left, right))
            # The second derivative of a unit spherical ray along either
            # angle has length <= 1. Bound the error of bilinear interpolation
            # of its four corners, including bows at the seam and the poles.
            margin = ((right-left)**2 + (top-bottom)**2)/8
            grid.append((x, y, corners, margin))
    return grid


def _span(axis, corners, margin):
    a, b, c = axis
    values = [a*x+b*y+c*z for x,y,z in corners]
    return min(values)-margin, max(values)+margin


def _project(span, near, far, tangent):
    lo, hi = span
    if lo > far*tangent or hi < -far*tangent:
        return None
    return (max(-1., lo/(tangent*(near if lo < 0 else far))),
            min(1., hi/(tangent*(near if hi > 0 else far))))


def visible(spec, z, axes, aspect, fov):
    """Return center-first tile coordinates with conservative screen rectangles.

    axes = (right, up, forward) expressed in the capture's coordinate frame.
    Screen coordinates span [-1,1]. The shader clips to the exact tile edges.
    """
    if z == 0:
        return dict.fromkeys(spec.base(), (-1., -1., 1., 1.))
    right, up, forward = axes
    ty = math.tan(fov/2)
    result = []
    for x, y, corners, margin in _grid(*level_size(spec, z)):
        near, far = _span(forward, corners, margin)
        if far <= 0:
            continue
        near = max(near, 1.e-8)
        u = _project(_span(right, corners, margin), near, far, ty*aspect)
        if u is None:
            continue
        v = _project(_span(up, corners, margin), near, far, ty)
        if v is not None:
            result.append(((z, x, y), (u[0], v[0], u[1], v[1])))
    result.sort(key=lambda t: (t[1][0]+t[1][2])**2 + (t[1][1]+t[1][3])**2)
    return dict(result)


def detail(spec, axes, width, height, fov):
    """Aim for one texel per center pixel. Reduce resolution on very wide views."""
    target = pi*height/math.tan(fov/2)
    z = next((i for i, size in enumerate(spec.levels) if size[0] >= target),
             len(spec.levels)-1)
    # Reserve room for two previews during handoff. No background cache.
    budget = (96 << 20)//(4*spec.tile_width*spec.tile_height) - 2*len(spec.base())
    while z:
        tiles = visible(spec, z, axes, width/height, fov)
        if len(tiles) <= budget:
            return tiles
        z -= 1
    return {}
