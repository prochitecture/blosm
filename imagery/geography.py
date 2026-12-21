"""Local east, north and up for imagery providers. No Blender dependencies."""
import math

CAMERA_HEIGHT = 2.  # Visualization estimate above terrain or scene plane.


def projected_basis(projection, lon, lat):
    # Direction of local geodetic east in Blosm's map projection. Correct grid
    # convergence without scaling the camera axes with the projection's Jacobian.
    west = projection.fromGeographic(lat, lon-1e-5)
    east = projection.fromGeographic(lat, lon+1e-5)
    x, y = east[0]-west[0], east[1]-west[1]
    length = math.hypot(x, y)
    if not math.isfinite(length) or length < 1e-10:
        raise ValueError('Cannot determine camera orientation in this geographic projection')
    x, y = x/length, y/length
    return ((x, -y, 0.), (y, x, 0.), (0., 0., 1.))
