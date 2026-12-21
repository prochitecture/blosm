"""Adapt the active 3D View's visible cameras to local navigation choices."""
import math
from datetime import timedelta

from mathutils import Vector

from . import filters
from .filter_data import DAY_MS, EPOCH, capture_timestamp, photo_category
from ..imagery.neighbors import Capture
from .perspective import horizontal_focal
from .tiles import identifier


def capture(obj):
    matrix = obj.matrix_world
    forward = matrix.to_quaternion() @ Vector((0, 0, -1))
    model = obj.get('mapillary_camera_model')
    focal = None
    # An imported proxy lens is not calibration. Panoramas use the user's zoom.
    if (model == 'perspective' and obj.data.type == 'PERSP'
            and not str(obj.get('mapillary_projection_status', '')).startswith('proxy_')):
        focal = horizontal_focal(obj.data, obj.get('mapillary_upright_width'),
                                 obj.get('mapillary_upright_height'))
    return Capture(identifier(obj['mapillary_image_id']), matrix.translation.x,
                   matrix.translation.y, math.atan2(forward.x, forward.y),
                   photo_category(model) == 'panoramic',
                   str(obj.get('mapillary_sequence_id') or '').strip(),
                   capture_timestamp(obj.get('mapillary_captured_at')), focal)


def date_label(obj):
    stamp = capture_timestamp(obj.get('mapillary_captured_at'))
    if stamp is None:
        return ''
    return (EPOCH + timedelta(days=math.floor(stamp / DAY_MS))).isoformat()


def matches(obj, applied):
    return filters.is_imported_camera(obj) and (not applied or filters.compiled(applied).matches(
        obj.get('mapillary_captured_at'), obj.get('mapillary_camera_model')))
