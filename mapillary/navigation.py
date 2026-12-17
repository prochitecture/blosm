"""Adapt the active 3D View's visible cameras to local navigation choices."""
import math
import time
from datetime import timedelta

import bpy
from mathutils import Vector

from . import filters
from .filter_data import DAY_MS, EPOCH, capture_timestamp, photo_category
from .neighbors import Capture, Index, photo_actions, spatial_steps
from .perspective import horizontal_focal
from .tiles import identifier
from ..viewport.visibility import hidden_get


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


class Cameras:
    """Session-local provider. Only the displayed image may be temporarily hidden.

    Snapshot Blender's native visibility list; never retain an RNA collection
    iterator over a yield. Read metadata in bounded turns outside draw/input.
    """
    def __init__(self, session):
        self.session = session
        self.objects = {}
        self.index = None
        self.snapshot = None
        self.build = None
        self.next_check = 0.
        self.origin = None
        self.nearby = ()
        self.applied = None

    def _scan(self, visible, applied):
        objects = {}
        index = Index()
        for obj in visible:
            try:
                if matches(obj, applied):
                    item = capture(obj)
                    if index.add(item):
                        objects[item.key] = obj
            except ReferenceError:  # removed during a large scan
                pass
            yield
        index.finish()
        self.index, self.objects = index, objects
        self.origin = None

    @property
    def settings(self):
        return self.session.layer.blosm_mapillary_filters.applied

    def invalidate(self):
        self.next_check = 0.
        self.snapshot = self.build = None

    def advance(self, current, temporarily_hidden, budget):
        now = time.monotonic()
        applied = self.settings
        if applied != self.applied or (self.build is None and now >= self.next_check):
            visible = bpy.context.visible_objects
            if temporarily_hidden and not hidden_get(current, self.session.layer):
                visible.append(current)
            snapshot = set(visible)
            if snapshot != self.snapshot or applied != self.applied:
                self.build = self._scan(visible, applied)
                self.snapshot, self.applied = snapshot, applied
            self.next_check = now + 1.
        if self.build is not None:
            for _ in self.build:
                if time.monotonic()-now >= budget:
                    return False
            self.build = None
            self.next_check = time.monotonic() + 1.
            return True
        return False

    def destination(self, key):
        """Recheck visibility and identity both before loading and at handoff."""
        obj = self.objects.get(key)
        try:
            if (obj is not None and matches(obj, self.settings)
                    and obj.visible_get(view_layer=self.session.layer, viewport=self.session.space)
                    and self.session.layer.objects.get(obj.name) == obj
                    and capture(obj) == self.index.images[key]):
                return obj
        except (ReferenceError, RuntimeError, ValueError):
            pass
        self.invalidate()
        return None

    def choices(self, current, yaw, requested=None):
        """Spatial arrows stay relative to the displayed view during a download.

        Consecutive sequence presses can advance beyond a pending target.
        """
        if self.index is None:
            return {}, 'Finding cameras…'
        origin = capture(current)
        if origin != self.origin:
            self.origin = origin
            self.nearby = tuple(self.index.nearby(origin))
        cursor = self.index.images.get(requested, origin)
        position, count, moves = self.index.timeline(cursor)
        title = ''
        hints = {}
        if count > 1:
            title = f'{position or "–"} / {count}'
            hints = {
                'counter': (f'Photo {position} of {count} in the current sequence' if position
                            else f'Current photo filtered out. {count} photos in the sequence'),
                'previous': 'Previous photo in sequence (Alt + Left)',
                'next': 'Next photo in sequence (Alt + Right)',
            }
        heading = origin.heading if yaw is None else yaw
        if yaw is None:
            steps, turns = photo_actions(self.nearby, heading, origin.focal)
            moves.update(turns)
        else:
            # Panoramas rotate locally and keep their lateral steps.
            steps = spatial_steps(self.nearby, heading)
        moves.update(steps)
        if not count and not moves:
            title = 'No nearby cameras'
        details = {}
        for key in set(moves.values()):
            target = self.index.images[key]
            distance = math.hypot(target.x-origin.x, target.y-origin.y)
            details[key] = ('Panorama' if target.panoramic else 'Photo') + '  ·  %.1f m' % distance
        bearings = {}
        for action, key in steps.items():
            target = self.index.images[key]
            bearings[action] = math.atan2(target.x-origin.x, target.y-origin.y) - heading
        return moves, title, details, bearings, hints
