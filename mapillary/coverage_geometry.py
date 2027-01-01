"""Cooperative display-only MVT traversal. Never use sampled geometry for import."""
from array import array
from math import isfinite, isqrt

from .tiles import ImageTile, _spans, fields, packed, varint, ZOOM


# The z14 parent has both tracks and individual images. Use the display
# zoom to decide when the latter are useful, independently of the tile URL.
CAMERA_ZOOM = 18


def segments(data):
    """MVT LineString: cursor deltas persist across disjoint MoveTo paths."""
    values = iter(packed(data))
    x = y = 0
    try:
        for move in values:
            if move != 9:
                raise ValueError('Expected MoveTo')
            a,b = next(values),next(values)
            x += (a >> 1) ^ -(a & 1)
            y += (b >> 1) ^ -(b & 1)
            line = next(values)
            if line & 7 != 2 or line < 10:
                raise ValueError('Expected LineTo')
            for _ in range(line >> 3):
                a,b = next(values),next(values)
                u,v = x+((a >> 1) ^ -(a & 1)),y+((b >> 1) ^ -(b & 1))
                yield x,y,u,v
                x,y = u,v
    except StopIteration:
        raise ValueError('Truncated MVT path') from None


def bearing(layer,tags):
    angle = -1
    for block in tags:
        it = iter(packed(block))
        for key in it:
            value = next(it,None)
            if key >= len(layer.keys) or value is None or value >= len(layer.values):
                raise ValueError('Invalid MVT tag')
            name = layer.keys[key]
            if name == 'is_pano' and layer.values[value]:
                return -2
            if name == 'compass_angle':
                a = layer.values[value]
                if isinstance(a,(int,float)) and isfinite(a):
                    angle = a % 360
    return angle


class CoverageTile(ImageTile):
    def geometry(self, level, budget):
        """Emit normalized vec4 records in small batches, line segments before points.

        The fourth component for a marker is unused. Third is compass degrees,
        -1 for no heading, -2 for a panorama. Pick real samples, never centroids.
        """
        lines = set()
        cells = set()
        # A zoom tier spans two consecutive levels above z14. Keep buffers
        # while panning and animate using the actual display projection.
        grid = min(isqrt(budget),64 << max(0,level-ZOOM))
        # Skip the entire image layer before indexing its dictionary. The raw
        # cached tile stays intact for camera import or a subsequent zoom-in.
        self.layer_names = ('sequence','overview')
        if level>=CAMERA_ZOOM:
            self.layer_names += ('image',)
        for layer in self._indexed_layers(attributes=('image',)):
            if layer is None:
                yield None
                continue
            line = layer.name=='sequence'
            side = layer.extent
            data = array('f')
            for i,(tag,wire,start,end) in enumerate(_spans(layer.data[:layer.feature_end])):
                if i%64==0:
                    yield None
                if tag!=2 or wire!=2:
                    continue
                if end-start > 1<<20:
                    raise ValueError('Oversized MVT feature')
                tags = []
                kind = shape = None
                for j,(k,w,v) in enumerate(fields(layer.data[start:end])):
                    if j>256:
                        raise ValueError('Excess MVT feature fields')
                    if k==2 and w==2 and layer.name=='image':
                        if len(v)>65536:
                            raise ValueError('Oversized MVT tags')
                        tags.append(v)
                    elif k==3 and w==0:
                        kind = v
                    elif k==4 and w==2:
                        shape = v
                if shape is None or kind!=(2 if line else 1):
                    continue
                if line:
                    scale = (128 << min(2,max(0,level-ZOOM)))/side
                    for j,(x,y,u,v) in enumerate(segments(shape)):
                        if j and j%128==0:
                            yield None
                        if max(x,u)<0 or min(x,u)>side or max(y,v)<0 or min(y,v)>side:
                            continue
                        # Collapse repeated passes along the same street. Short
                        # segments still draw a round cap, preserving dense tracks.
                        a,b = (int(x*scale),int(y*scale)),(int(u*scale),int(v*scale))
                        pair = (a,b) if a<=b else (b,a)
                        if pair in lines:
                            continue
                        lines.add(pair)
                        data.extend((x/side,y/side,u/side,v/side))
                        if len(data)>=2048*4:
                            yield line,data
                            data = array('f')
                        if len(lines)>=budget:
                            break
                    if len(lines)>=budget:
                        break
                else:
                    cmd,pos = varint(shape,0)
                    if cmd!=9:
                        raise ValueError('Expected image point')
                    a,pos = varint(shape,pos)
                    b,pos = varint(shape,pos)
                    x,y = (a>>1)^-(a&1),(b>>1)^-(b&1)
                    if pos!=len(shape):
                        raise ValueError('Expected single point')
                    if not (0<=x<side and 0<=y<side):
                        continue
                    cell = (x*grid//side,y*grid//side)
                    if cell in cells:
                        continue
                    cells.add(cell)
                    data.extend((x/side,y/side,bearing(layer,tags),0))
                    if len(data)>=2048*4:
                        yield line,data
                        data = array('f')
            if data:
                yield line,data
