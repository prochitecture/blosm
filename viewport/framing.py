"""Relative framing for a native camera view with overlapping editor regions."""
import math


def _factor(zoom):
    # Blender's view_camera_zoom is nonlinear. The border dimensions scale
    # by this factor, and its center moves by -offset * factor in WINDOW units.
    return (math.sqrt(2.) + zoom/50.)**2 / 2.


def center_camera(view, region, x, y):
    """Place the optical center at a logical pixel in the WINDOW region."""
    factor = _factor(view.view_camera_zoom)
    view.view_camera_offset = ((.5 - x/region.width)/factor, (.5 - y/region.height)/factor)


class CameraFraming:
    """Keep zoom relative to fit and the border center relative to usable space."""

    def __init__(self):
        self.zoom = 1.
        self.center = (.5, .5)
        self.applied = None

    def remember(self, view):
        """Include manual edits before leaving native camera view."""
        zoom, offset = view.view_camera_zoom, tuple(view.view_camera_offset)
        factor = _factor(zoom)
        if self.applied is not None and (zoom, offset) != self.applied:
            # Only re-sample user edits. Repeated resizes must not accumulate
            # Blender's float rounding or make a temporary zoom limit permanent.
            old, usable = self.frame.region, self.frame.available
            if zoom != self.applied[0]:
                self.zoom = factor / self.fit
            self.center = (((.5 - offset[0]*factor)*old.width - usable.x) / usable.width,
                           ((.5 - offset[1]*factor)*old.height - usable.y) / usable.height)
            self.applied = zoom, offset

    def preview(self, frame, size):
        """Return frame center and width for a photo before activating it."""
        area = frame.available
        width, height = size
        fit = min(max(1., area.width-2), max(1., area.height-2)*width/height)
        return (area.x + self.center[0]*area.width,
                area.y + self.center[1]*area.height, fit*self.zoom)

    def apply(self, view, frame, border):
        """Reframe on layout or image changes, leaving native interaction alone."""
        region, area = frame.region, frame.available
        if min(area.width, area.height) <= 2 or min(border.width, border.height) <= 0:
            return False
        self.remember(view)
        factor = _factor(view.view_camera_zoom)

        # Leave one logical pixel for the camera outline on each side.
        self.fit = factor * min((area.width-2)/border.width, (area.height-2)/border.height)
        view.view_camera_zoom = 50 * (math.sqrt(2*self.fit*self.zoom) - math.sqrt(2.))
        # Use the actual zoom after Blender has applied its viewport limits.
        x = area.x + self.center[0]*area.width
        y = area.y + self.center[1]*area.height
        center_camera(view, region, x, y)
        self.applied = view.view_camera_zoom, tuple(view.view_camera_offset)
        self.frame = frame
        return True
