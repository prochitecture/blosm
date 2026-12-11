"""Local Mapillary navigation in projected metres; no RNA, network or image data."""
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal
from math import atan2, cos, floor, hypot, pi

# A step is horizontal, relative to the viewer, not to the world axes or the
# direction in which a vehicle happened to record a panorama.
RADIUS = 30.
DIRECTIONS = ('forward', 'right', 'back', 'left')


@dataclass(frozen=True)
class Capture:
    key: str
    x: float
    y: float
    heading: float
    panoramic: bool
    sequence: str
    timestamp: Decimal | None  # UTC milliseconds from capture_timestamp

    @property
    def order(self):
        # Millisecond ties occur in imported data. Never coerce an ID to float.
        return (self.timestamp, len(self.key), self.key)


class Index:
    """One entry per image, one sorted timeline per sequence, one spatial grid."""
    def __init__(self):
        self.images = {}
        self.sequences = defaultdict(list)
        self.cells = defaultdict(list)

    def add(self, capture):
        if capture.key in self.images:
            return False
        self.images[capture.key] = capture
        if capture.sequence and capture.timestamp is not None:
            self.sequences[capture.sequence].append(capture.order)
        self.cells[floor(capture.x/RADIUS), floor(capture.y/RADIUS)].append(capture)
        return True

    def finish(self):
        for sequence in self.sequences.values():
            sequence.sort()

    def timeline(self, origin):
        """Return position, length and available steps, with no wraparound.

        The displayed camera can have been filtered out while viewing it.
        It remains a reference point, never an extra eligible destination.
        """
        moves = {}
        if not origin.sequence or origin.timestamp is None:
            return None, 0, moves
        sequence = self.sequences.get(origin.sequence, ())
        i = bisect_left(sequence, origin.order)
        present = i < len(sequence) and sequence[i] == origin.order
        if i:
            moves['previous'] = sequence[i-1][-1]
        if i+present < len(sequence):
            moves['next'] = sequence[i+present][-1]
        return i+1 if present else None, len(sequence), moves

    def nearby(self, origin):
        cx, cy = floor(origin.x/RADIUS), floor(origin.y/RADIUS)
        for i in range(cx-1, cx+2):
            for j in range(cy-1, cy+2):
                for other in self.cells.get((i, j), ()):
                    if other.key == origin.key:
                        continue
                    dx, dy = other.x-origin.x, other.y-origin.y
                    distance = hypot(dx, dy)
                    if .5 <= distance <= RADIUS:
                        same = bool(origin.sequence and origin.sequence == other.sequence)
                        yield other, distance, atan2(dx, dy), same


def spatial_steps(nearby, yaw):
    """Choose one neighbor per 90-degree sector in the current view.

    Prefer a step on axis and a similar look direction over a slightly closer
    off-axis camera. Panoramas can match any heading. A small sequence bonus
    keeps a street traversal coherent without preventing changes of sequence.
    """
    best = {}
    for other, distance, bearing, same in nearby:
        turn = round((bearing-yaw)/(pi/2))
        direction = DIRECTIONS[turn % 4]
        alignment = cos(bearing-yaw-turn*pi/2)
        facing = 1. if other.panoramic else cos(other.heading-yaw)
        score = distance + 24*(1-alignment) + 5*(1-facing) - (1 if same else 0)
        candidate = (score, distance, other.key)
        if direction not in best or candidate < best[direction]:
            best[direction] = candidate
    return {direction: item[2] for direction, item in best.items()}
