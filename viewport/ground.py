"""A small perspective compass projected into the visible part of an image.

Coordinates in the virtual plane are in units of one navigation step, x right
and y forward. No terrain, camera data or other scene geometry is needed.
"""
from dataclasses import dataclass
from math import cos, pi, sin

from .ui import Rect

DIRECTIONS = ('forward', 'right', 'back', 'left')
TURNS = ('turn_left', 'turn_right', 'turn_around')
RADIUS = .46
DEPTH = .18
SQUASH = .55


def directions(bearings, turns=()):
    """Keep actual step bearings where space allows, with room for turns.

    Bearings are clockwise from straight ahead. Neighboring 90 degree sectors
    can select cameras almost on top of each other at their shared boundary.
    Spread these pairs and keep the rear-left corner clear for the U-turn.
    """
    angles = {}
    around = 'turn_around' in turns
    for i, key in enumerate(DIRECTIONS):
        axis = i*pi/2
        if 'turn_'+key in turns:
            angles['turn_'+key] = axis
            continue
        if key in bearings:
            offset = (bearings[key]-axis+pi) % (2*pi)-pi
            # The U-turn has a fixed slot just left of Back. Keep both
            # neighboring buttons outside that corner of the ground plane.
            if around and key == 'back':
                offset = min(offset, 0.)
            if around and key == 'left':
                offset = max(offset, 0.)
            angles[key] = axis + offset
    keys = list(angles)
    if len(keys) >= 2:
        # A disc spans 2 asin(.46) = 54.8 degrees. Allow a small gap, including
        # at the wrap between left and forward. At most four controls on the ring.
        for _ in range(4):
            for i, key in enumerate(keys):
                prev = keys[i-1]
                gap = angles[key]-angles[prev]+(2*pi if i == 0 else 0)
                if gap < pi/3:
                    shift = (pi/3-gap)/2
                    if around and prev in ('left','turn_left') and angles[prev]-shift < 1.5*pi:
                        angles[key] += 2*shift
                    elif around and key == 'back' and angles[key]+shift > pi:
                        angles[prev] -= 2*shift
                    else:
                        angles[prev] -= shift
                        angles[key] += shift
    result = {key:(sin(a),cos(a)) for key,a in angles.items()}
    if around:
        result['turn_around'] = (-1.,-1.)
    return result


@dataclass(frozen=True)
class GroundPad:
    x: float
    y: float
    scale: float

    @classmethod
    def fit(cls, image, available, top, obstacles, *, around=False):
        """Keep all targets in the frame and clear of the view controls."""
        left = max(image.x, available.x)+5
        right = min(image.x+image.width, available.x+available.width)-5
        bottom = max(image.y, available.y)+5
        ceiling = min(image.y+image.height, top)-5
        cx = (left+right)/2
        # The projected unit circle plus its targets extends less than 1.55
        # units sideways, 1.1 down and .65 up (including the perspective divide).
        # The extra rear-left disc projects farther sideways than the ring.
        half_width = 2. if around else 1.55
        scale = min(90., (right-left)/(2*half_width), max(40., (ceiling-bottom)*.21))
        for r in obstacles:
            if r.x < cx+half_width*scale and r.x+r.width > cx-half_width*scale:
                bottom = max(bottom, r.y+r.height+5)
        scale = min(scale, (ceiling-bottom)/1.75)
        return cls(cx, bottom+1.1*scale, scale) if scale >= 36 else None

    def bounds(self, direction):
        """Conservative bounds centred on the projected step for UI layout."""
        x, y = direction
        w = 1+DEPTH*y
        cx = self.x+self.scale*x/w
        cy = self.y+self.scale*SQUASH*y/w
        radius = self.scale*RADIUS/(w-DEPTH*RADIUS)
        rx = radius*(1+abs(DEPTH*x/w))
        ry = radius*SQUASH/w
        return Rect(cx-rx, cy-ry, 2*rx, 2*ry)

    def contains(self, direction, x, y):
        # Invert the shader's perspective divide before testing the circular
        # footprint. Empty corners remain available for picking and dragging.
        u = (x-self.x)/self.scale
        v = (y-self.y)/(self.scale*SQUASH)
        w = 1-DEPTH*v
        if w <= 0:
            return False
        return (u/w-direction[0])**2 + (v/w-direction[1])**2 <= RADIUS**2
