"""Radial roof geometry, matching Prochitecture's native radial_roof contract.

This module is Blender-independent. Preset meridians follow the source GN
generators; integration tests compare both implementations, including winding,
the single apex and the half roof's single planar closing face.
"""
import math

from .errors import PadlError
from .geometry import MeshData

EPS = .0001
ONION_ANCHORS = ((1., 0.), (1.265, .0999), (1.265, .2462), (1.1273, .3608),
                 (.6219, .4785), (.2131, .5984), (.1003, .7243), (0., 1.))


def onion_profile():
    widths = [b[1]-a[1] for a, b in zip(ONION_ANCHORS, ONION_ANCHORS[1:])]
    slopes = [(b[0]-a[0])/w for a, b, w in zip(ONION_ANCHORS, ONION_ANCHORS[1:], widths)]
    tangents = [slopes[0]]
    for i in range(1, len(slopes)):
        before, after = slopes[i-1:i+1]
        w1, w2 = 2*widths[i]+widths[i-1], widths[i]+2*widths[i-1]
        tangents.append((w1+w2)/(w1/before+w2/after) if before*after > 0 else 0.)
    tangents.append(slopes[-1])
    slope = 4*(1.2971-ONION_ANCHORS[1][0])/widths[1]
    tangents[1:3] = slope, -slope
    points = []
    for i, (a, b) in enumerate(zip(ONION_ANCHORS, ONION_ANCHORS[1:])):
        right = a[0] + widths[i]*tangents[i]/3
        left = b[0] - widths[i]*tangents[i+1]/3
        for step in range(6):
            t = step/6
            u = 1-t
            points.append((u**3*a[0]+3*u*u*t*right+3*u*t*t*left+t**3*b[0],
                           a[1]+t*widths[i]))
    return (*points, ONION_ANCHORS[-1])


ONION = onion_profile()


class RadialRoofAdapter:
    """One adapter for centroid fans and fans about a boundary edge midpoint."""

    def center(self, ring, half, requested=-1):
        # Accumulate relative to the first corner, as in the GN group.
        ox, oy = ring[0][:2]
        local = [(p[0]-ox, p[1]-oy) for p in ring]
        edges = list(zip(local, local[1:]+local[:1]))
        crosses = [a[0]*b[1]-b[0]*a[1] for a, b in edges]
        area2 = sum(crosses)
        winding = 1 if area2 > 0 else -1
        chosen = None
        if half:
            lengths = [math.dist(a,b) for a,b in edges]
            chosen = lengths.index(max(lengths)) if requested == -1 else requested
            if not 0 <= chosen < len(ring):
                raise PadlError('Half roof closing edge is outside the footprint', code='unsupported_geometry')
            a,b = edges[chosen]
            cx,cy = (a[0]+b[0])/2, (a[1]+b[1])/2
            dx,dy = b[0]-a[0], b[1]-a[1]
            if min(winding*(dx*(p[1]-a[1])-dy*(p[0]-a[0]))/lengths[chosen] for p in local) < -EPS:
                raise PadlError('Footprint crosses the half roof closing edge', code='unsupported_geometry')
        else:
            cx = sum((a[0]+b[0])*c for (a,b),c in zip(edges,crosses))/(3*area2)
            cy = sum((a[1]+b[1])*c for (a,b),c in zip(edges,crosses))/(3*area2)
        clearance = min(winding*((b[0]-a[0])*(cy-a[1])-(b[1]-a[1])*(cx-a[0]))/math.dist(a,b)
                        for i,(a,b) in enumerate(edges) if i != chosen)
        if clearance <= EPS:
            raise PadlError('Radial roof center cannot see the entire footprint with positive clearance',
                            code='unsupported_geometry')
        return (cx+ox, cy+oy), chosen, winding

    def profile(self, kind, ring, center, height):
        if kind in ('pyramidal', 'half-pyramid'):
            return ((1.,0.), (0.,1.))
        if kind in ('onion','half-onion'):
            return ONION
        radius = max(math.dist(p[:2],center) for p in ring)
        bands = max(6, math.ceil(math.pi/2*math.sqrt(max(radius,height)/(8*.025))))
        return tuple((math.cos(i*math.pi/(2*bands)),math.sin(i*math.pi/(2*bands)))
                     for i in range(bands)) + ((0.,1.),)

    def generate(self, footprint, volume, datum=0):
        footprint.validate()
        if footprint.holes:
            raise PadlError('Radial roofs require a footprint without holes', code='unsupported_geometry')
        if not EPS < volume.roof_height <= 100000:
            raise PadlError('Radial roof rise must exceed 0.0001 m and not exceed 100000 m', code='invalid_height')
        if (not all(math.isfinite(v) and abs(v)<=100000 for v in (
                volume.roof_min_elevation, volume.min_elevation, volume.max_elevation))
                or volume.min_elevation >= volume.max_elevation):
            raise PadlError('Radial roof enclosure elevations are outside the solver bounds', code='invalid_height')
        ring = footprint.outer
        half = volume.roof_type.startswith('half-')
        center, closing, winding = self.center(ring, half, volume.roof_options.get('closing_edge_index', -1))
        profile = self.profile(volume.roof_type, ring, center, volume.roof_height)
        eave, bottom = datum+volume.roof_min_elevation, datum+volume.min_elevation
        levels = [[(p[0] if radius == 1 else center[0]+radius*(p[0]-center[0]),
                    p[1] if radius == 1 else center[1]+radius*(p[1]-center[1]),
                    eave+height*volume.roof_height) for p in ring] for radius,height in profile]
        mesh = MeshData()

        def polygon(points, component):
            mesh.polygon(points if winding > 0 else list(reversed(points)), component, footprint.footprint_id)

        for band in range(len(profile)-1):
            for i in range(len(ring)):
                if half and i == closing:
                    continue
                j = (i+1) % len(ring)
                points = [levels[band][i],levels[band][j],levels[band+1][j]]
                if band < len(profile)-2:
                    points.append(levels[band+1][i])
                polygon(points,2)
        if half:
            j = (closing+1) % len(ring)
            # Follow the closing sector outward: lower start, lower end, up
            # the end meridian, one apex, down the start meridian.
            polygon([levels[0][closing], *[level[j] for level in levels],
                     *[level[closing] for level in reversed(levels[1:-1])]],2)
        if bottom < eave:
            for i,a in enumerate(ring):
                b = ring[(i+1)%len(ring)]
                polygon([(a[0],a[1],bottom),(b[0],b[1],bottom),
                         (b[0],b[1],eave),(a[0],a[1],eave)],1)
        return mesh
