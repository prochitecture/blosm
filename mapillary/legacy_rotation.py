"""Restore previously adjusted cameras without changing them on file load."""
import json
import math

import bpy
from mathutils import Quaternion

from ..progressive import blender as runtime
from . import photo

RECORD = 'mapillary_heading_alignment'
UP = (0., 0., 1.)


def _plain_camera(obj):
    if (obj is None or not obj.is_editable or obj.parent or obj.constraints or
            obj.animation_data or obj.rotation_mode != 'QUATERNION' or
            obj.get('mapillary_orientation_source') != 'computed_rotation' or
            tuple(obj.scale) != (1., 1., 1.) or tuple(obj.delta_scale) != (1., 1., 1.) or
            tuple(obj.delta_location) != (0., 0., 0.) or
            tuple(obj.delta_rotation_quaternion) != (1., 0., 0., 0.)):
        raise ValueError('Requires an unparented, unanimated Mapillary camera with its imported rotation mode')


def reset(obj):
    _plain_camera(obj)
    try:
        record = json.loads(obj[RECORD])
        if (record['version'] != 1 or record['image'] != obj['mapillary_image_id'] or
                list(obj.rotation_quaternion) != record['after'] or list(obj.location) != record['location']):
            raise ValueError()
        before = record['before']
        if (len(before) != 4 or not all(math.isfinite(n) for n in before)
                or abs(math.hypot(*before)-1.) > 1.e-4):
            raise ValueError()
        original = Quaternion(before)
        yaw = math.radians(record['yaw_degrees'])
        if not math.isfinite(yaw) or abs(yaw) >= math.radians(8):
            raise ValueError()
        if math.dist(Quaternion(UP, yaw) @ original, record['after']) > 1.e-5:
            raise ValueError()
    except (TypeError, ValueError, KeyError, IndexError, OverflowError):
        raise ValueError('Camera or alignment data changed. Reset would overwrite edits') from None
    obj.rotation_quaternion = original
    del obj[RECORD]


class BLOSM_OT_ResetMapillaryHeading(bpy.types.Operator):
    bl_idname = 'blosm.reset_mapillary_heading'
    bl_label = 'Reset alignment'
    bl_description = 'Restore the exact rotation recorded before aligning this photo'
    bl_options = {'REGISTER', 'UNDO'}

    @classmethod
    def poll(cls, context):
        obj = photo.imported_camera(context)
        return obj is not None and RECORD in obj and context.mode == 'OBJECT' and not runtime.is_busy()

    def execute(self, context):
        try:
            reset(photo.imported_camera(context))
        except ValueError as error:
            self.report({'WARNING'}, str(error))
            return {'CANCELLED'}
        return {'FINISHED'}
