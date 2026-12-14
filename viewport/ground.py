"""A small perspective compass projected into the visible part of an image.

Coordinates in the virtual plane are in units of one navigation step, x right
and y forward. No terrain, camera data or other scene geometry is needed.
"""
from dataclasses import dataclass
from math import cos, pi, sin

from .ui import Rect

DIRECTIONS = ('forward', 'right', 'back', 'left')
RADIUS = .46
DEPTH = .18
SQUASH = .55


def directions(bearings):
    """Keep actual bearings except when two neighboring targets would overlap.

    Bearings are clockwise from straight ahead. Neighboring 90 degree sectors
    can select cameras almost on top of each other at their shared boundary.
    Spread only these pairs, maintaining their order around the compass.
    """
    angles = {}
    for i, key in enumerate(DIRECTIONS):
        if key in bearings:
            axis = i*pi/2
            offset = (bearings[key]-axis+pi) % (2*pi)-pi
            angles[key] = axis + offset
    keys = list(angles)
    if len(keys) >= 2:
        # A disc spans 2 asin(.46) = 54.8 degrees. Allow a small gap, including
        # at the wrap between left and forward. At most four controls.
        for _ in range(4):
            for i, key in enumerate(keys):
                prev = keys[i-1]
                gap = angles[key]-angles[prev]+(2*pi if i == 0 else 0)
                if gap < pi/3:
                    shift = (pi/3-gap)/2
                    angles[prev] -= shift
                    angles[key] += shift
    return {key:(sin(a),cos(a)) for key,a in angles.items()}


@dataclass(frozen=True)
class GroundPad:
    x: float
    y: float
    scale: float

    @classmethod
    def fit(cls, image, available, top, obstacles):
        """Keep all four steps in the frame and clear of the view controls."""
        left = max(image.x, available.x)+5
        right = min(image.x+image.width, available.x+available.width)-5
        bottom = max(image.y, available.y)+5
        ceiling = min(image.y+image.height, top)-5
        cx = (left+right)/2
        # The projected unit circle plus its targets extends less than 1.55
        # units sideways, 1.1 down and .65 up (including the perspective divide).
        scale = min(90., (right-left)/3.1, max(40., (ceiling-bottom)*.21))
        for r in obstacles:
            if r.x < cx+1.55*scale and r.x+r.width > cx-1.55*scale:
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
