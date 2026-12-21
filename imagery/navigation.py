"""Build a cooperative per-view index from the provider's eligible camera snapshots."""
import math
import time

import bpy

from ..viewport.visibility import hidden_get
from .neighbors import Index, photo_actions, spatial_steps


class Cameras:
    """Session-local provider. Only the displayed image may be temporarily hidden.

    Snapshot Blender's native visibility list; never retain an RNA collection
    iterator over a yield. Read metadata in bounded turns outside draw/input.
    """
    def __init__(self, session, provider):
        self.provider = provider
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
                if self.provider.matches(obj, applied):
                    item = self.provider.capture(obj)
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
        return self.provider.filters(self.session.layer)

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
            if (obj is not None and self.provider.matches(obj, self.settings)
                    and obj.visible_get(view_layer=self.session.layer, viewport=self.session.space)
                    and self.session.layer.objects.get(obj.name) == obj
                    and self.provider.capture(obj) == self.index.images[key]):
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
        origin = self.provider.capture(current)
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
