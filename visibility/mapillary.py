"""Photo-specific adapter for the provider-independent visibility query."""
import json
from math import pi, tan

import numpy as np

from ..mapillary.perspective import Perspective
from .geometry import Frame


def photo_id(obj):
    """Return the display name, metadata key and exact provider ID."""
    if obj.type == 'CAMERA':
        value = obj.get('mapillary_image_id')
        if isinstance(value, str) and value.isascii() and value.isdigit():
            return 'Mapillary', 'mapillary_image_id', value
    return None


class PhotoFrame:
    """Full upright source frame, independent of which preview is displayed."""
    def __init__(self, lens, fisheye):
        self.lens = lens
        self.fisheye = fisheye

    def envelope(self):
        """Bound every valid source ray, including barrel-distorted edges.

        Invert the farthest sensor corner and bound the radial scale over
        that entire disk. The minimum of the polynomial can be inside it.
        For a lens reaching the horizon, only cull by depth.
        """
        lens = self.lens
        corner = lens.ray(lens.width-.5, lens.height-.5)
        r = np.hypot(*corner[:2]) if corner else lens.peak
        if not np.isfinite(r) or (self.fisheye and r >= pi/2):
            return None
        minimum = min(1., lens.factor(r*r))
        if lens.k2 > 0. and 0. < -lens.k1/(2*lens.k2) < r*r:
            minimum = min(minimum, lens.factor(-lens.k1/(2*lens.k2)))
        if self.fisheye and r > 0.:
            minimum *= r/tan(r)
        if minimum <= 1.e-8:
            return None
        w, h = lens.width/(2*lens.pixels*minimum), lens.height/(2*lens.pixels*minimum)
        return Frame(-w, w, -h, h)

    def contains(self, local):
        # Local Blender axes are right, up, back. Capture EXIF has already
        # rotated the imported camera. A centered frame is symmetric in Y.
        x, y, z = local.T
        x, y = x/(-z), y/(-z)
        radius = np.hypot(x, y)
        if self.fisheye:
            # MapillaryJS FisheyeCamera.project uses angle, then distortion.
            angle = np.arctan(radius)
            scale = np.divide(angle, radius, out=np.ones_like(radius), where=radius>0.)
            x, y, radius = x*scale, y*scale, angle
        lens = self.lens
        f = lens.pixels*lens.factor(radius*radius)
        return ((radius < lens.peak) & (abs(x*f) <= lens.width*.5) &
                (abs(y*f) <= lens.height*.5))


def frame(obj):
    model = obj.get('mapillary_camera_model')
    if model in ('spherical', 'equirectangular'):
        raise ValueError('Panoramas are not supported')
    if model in ('perspective', 'fisheye'):
        try:
            parameters = json.loads(obj['mapillary_camera_parameters'])
            if (not isinstance(parameters, list) or len(parameters) not in (1, 3) or
                    any(type(value) not in (int, float) for value in parameters)):
                raise ValueError()
            w, h = int(obj['mapillary_upright_width']), int(obj['mapillary_upright_height'])
            lens = Perspective(w, h, *parameters)
            if lens.focal > 200 or max(abs(lens.k1), abs(lens.k2)) > 100:
                raise ValueError()
            return PhotoFrame(lens, model == 'fisheye')
        except (ValueError, KeyError, TypeError, OverflowError):
            pass
    raise ValueError('Missing or unsupported lens data')
