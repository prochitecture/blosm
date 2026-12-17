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
TURN_RADIUS = 15.
TURN_TOLERANCE = 2*pi/9  # 40 degrees either side of the desired heading
QUARTER_TURNS = (None, 'turn_right', 'turn_around', 'turn_left')
ALIGNMENT_WEIGHT = 24.
YEAR_MS = 31_557_600_000  # 365.25 days
AGE_PENALTY_PER_YEAR = .5
MAX_AGE_PENALTY = 2.
MAX_FOV_PENALTY = 2.


@dataclass(frozen=True)
class Capture:
    key: str
    x: float
    y: float
    heading: float
    panoramic: bool
    sequence: str
    timestamp: Decimal | None  # UTC milliseconds from capture_timestamp
    focal: float | None = None  # lens / effective horizontal sensor width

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
                    # Several lenses can share one position. They can provide
                    # turns even when there is no meaningful travel bearing.
                    if distance <= RADIUS:
                        same = bool(origin.sequence and origin.sequence == other.sequence)
                        yield other, distance, atan2(dx, dy), same


def _choose_step(candidates):
    """Prefer recent captures among spatially comparable steps in one sector."""
    best = min(candidates)
    if len(candidates) == 1:
        return best[2]
    # A worse step cannot win even with the full age advantage. Exclude it
    # from the date reference too, so it cannot make all nearby photos tie.
    limit = best[0] + MAX_AGE_PENALTY
    pool = [item for item in candidates if item[0] <= limit]
    newest = max((stamp for _, _, _, stamp in pool if stamp is not None), default=None)
    if newest is None:
        return best[2]

    def rank(item):
        score, distance, key, stamp = item
        age = float(newest - stamp) / YEAR_MS if stamp is not None else float('inf')
        penalty = min(MAX_AGE_PENALTY, age * AGE_PENALTY_PER_YEAR)
        return score + penalty, age, distance, key

    return min(pool, key=rank)[2]


def _fov_penalty(focal, other):
    """Compare image scales symmetrically. Keep every geometric candidate eligible."""
    if not focal or not other.focal or other.panoramic:
        return 0.
    ratio = max(focal, other.focal) / min(focal, other.focal)
    return min(MAX_FOV_PENALTY, 4.*max(0., ratio-1.10))


def spatial_steps(nearby, yaw, focal=None):
    """Choose one neighbor per 90-degree sector in the current view.

    Prefer a step on axis and a similar look direction over a slightly closer
    off-axis camera. Panoramas can match any heading. A small sequence bonus
    keeps a street traversal coherent without preventing changes of sequence.
    """
    sectors = defaultdict(list)
    for other, distance, bearing, same in nearby:
        if distance < .5:
            continue
        turn = round((bearing-yaw)/(pi/2))
        direction = DIRECTIONS[turn % 4]
        alignment = cos(bearing-yaw-turn*pi/2)
        facing = 1. if other.panoramic else cos(other.heading-yaw)
        score = distance + ALIGNMENT_WEIGHT*(1-alignment) + 5*(1-facing) - (1 if same else 0)
        score += _fov_penalty(focal, other)
        sectors[direction].append((score, distance, other.key, other.timestamp))
    return {direction: _choose_step(items) for direction, items in sectors.items()}


def spatial_turns(nearby, yaw, focal=None):
    """Rank flat photos by distance and change of heading, independent of bearing."""
    candidates = defaultdict(list)
    for other, distance, _, _ in nearby:
        if other.panoramic or distance > TURN_RADIUS:
            continue
        delta = other.heading-yaw
        quarter = round(delta/(pi/2))
        action = QUARTER_TURNS[quarter % 4]
        error = abs(delta-quarter*pi/2)
        if action is None or error > TURN_TOLERANCE + 1e-6:
            continue
        # Use the step alignment weight and the same bounded recency preference.
        score = distance + ALIGNMENT_WEIGHT*(1-cos(error))
        score += _fov_penalty(focal, other)
        candidates[action].append((score, distance, other.key, other.timestamp))
    return {action: _choose_step(items) for action, items in candidates.items()}


def photo_actions(nearby, yaw, focal=None):
    """Prefer a turn on each side, without offering two arrows to one photo."""
    nearby = tuple(nearby)
    turns = spatial_turns(nearby, yaw, focal)
    reserved = set(turns.values())
    steps = spatial_steps((item for item in nearby if item[0].key not in reserved), yaw, focal)
    for side in ('left', 'right'):
        if 'turn_'+side in turns:
            steps.pop(side, None)
    return steps, turns
