"""OpenSfM perspective projection for upright, square-pixel Mapillary previews.

Image coordinates use top-left pixel centers. The existing imported Blender
camera already carries the EXIF rotation. The radial model is rotationally
symmetric, so no additional upright transform is needed here.
"""
from dataclasses import dataclass, field
import math


def horizontal_focal(data, width, height):
    """Blender focal length in units of upright image width, or None without a fit."""
    fit = data.sensor_fit
    if fit == 'HORIZONTAL':
        return data.lens / data.sensor_width
    if not width or not height:
        return None
    if fit == 'VERTICAL':
        return data.lens / data.sensor_height * height/width
    return data.lens / data.sensor_width * max(width, height)/width


@dataclass(frozen=True)
class Perspective:
    width: int
    height: int
    focal: float
    k1: float = 0.
    k2: float = 0.
    peak: float = field(init=False, repr=False)

    def __post_init__(self):
        if (self.width < 2 or self.height < 2 or self.focal <= 0 or
                not all(math.isfinite(v) for v in (self.focal, self.k1, self.k2))):
            raise ValueError("Invalid perspective calibration")
        # First positive zero of d/dr [r (1 + k1 r² + k2 r⁴)].
        # Use the reciprocal equation to handle k2=0 and avoid cancellation.
        b = 3. * self.k1
        disc = b*b - 20.*self.k2
        inverse = (math.sqrt(disc) - b) * .5 if disc >= 0 else 0.
        if b > 0 and self.k2 < 0:
            inverse = -10.*self.k2 / (math.sqrt(disc) + b)
        object.__setattr__(self, 'peak', 1./math.sqrt(inverse) if inverse > 0 else math.inf)

    @property
    def pixels(self):
        return self.focal * max(self.width, self.height)

    @property
    def center(self):
        return (self.width-1)*.5, (self.height-1)*.5

    def factor(self, r2):
        return 1. + r2 * (self.k1 + self.k2*r2)

    def project(self, x, y, z=1.):
        """Project a ray in OpenSfM axes (+X right, +Y down, +Z forward)."""
        if not z > 0 or not math.isfinite(z):
            return None
        x, y = x/z, y/z
        r2 = x*x + y*y
        if not r2 < self.peak*self.peak:
            return None
        f = self.pixels*self.factor(r2)
        cx, cy = self.center
        u, v = cx + f*x, cy + f*y
        return (u, v) if math.isfinite(u) and math.isfinite(v) else None

    def ray(self, u, v):
        """Invert only the monotonic branch. Never clamp an ambiguous pixel."""
        cx, cy = self.center
        x, y = (u-cx)/self.pixels, (v-cy)/self.pixels
        rd = math.hypot(x, y)
        if not math.isfinite(rd):
            return None
        if rd == 0 or not (self.k1 or self.k2):
            return (x, y, 1.)
        lo, hi = 0., min(self.peak, max(1., rd))
        while hi*self.factor(hi*hi) < rd and hi < self.peak:
            hi = min(2*hi, self.peak)
        if hi == self.peak and hi*self.factor(hi*hi) <= rd:
            return None
        for _ in range(50):
            r = (lo+hi)*.5
            if r*self.factor(r*r) < rd:
                lo = r
            else:
                hi = r
        scale = (lo+hi)*.5/rd
        return x*scale, y*scale, 1.

    def rectified(self, u, v):
        ray = self.ray(u, v)
        if ray is None:
            return None
        cx, cy = self.center
        return cx+self.pixels*ray[0], cy+self.pixels*ray[1]


def remap_rows(lens, source, first, last):
    """Sample an upright source into pinhole rows. Mask unmapped rays.

    Both buffers use the same origin. Radial symmetry permits Blender's
    bottom-up storage too. The caller bounds the number of rows per turn.
    """
    import numpy as np
    w, h = lens.width, lens.height
    cx, cy = lens.center
    x = np.arange(w, dtype=np.float32) - cx
    y = np.arange(first, last, dtype=np.float32)[:, None] - cy
    r2 = (x*x + y*y)/(lens.pixels*lens.pixels)
    factor = lens.factor(r2)
    u, v = cx + x*factor, cy + y*factor
    valid = ((r2 < lens.peak**2) & (u >= 0) & (v >= 0) & (u <= w-1) & (v <= h-1))
    # Keep every array index in range even when a sample is transparent.
    u[~valid] = v[~valid] = 0.
    i, j = u.astype(np.int32), v.astype(np.int32)
    i1, j1 = np.minimum(i+1, w-1), np.minimum(j+1, h-1)
    a, b = (u-i.astype(np.float32))[..., None], (v-j.astype(np.float32))[..., None]
    result = ((source[j,i]*(1-a) + source[j,i1]*a)*(1-b) +
              (source[j1,i]*(1-a) + source[j1,i1]*a)*b)
    result[~valid] = 0.
    return result, int(valid.sum())
