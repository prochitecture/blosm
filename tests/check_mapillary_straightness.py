"""Independent Berlin plumb-line test on traced edges of three street lamps.

Use the three original 2048 x 1536 previews named by image ID.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mapillary.perspective import Perspective

# (first row, last row, left at first/last, right at first/last), original JPEG.
SHAFTS = {'3936857016421517': (220, 595, 708, 688, 724, 712),
          '1635504339977658': (275, 541, 753, 735, 771, 758),
          '4097830626906446': (270, 539, 729, 717, 747, 739)}


def error(points):
    # Orthogonal RMS to the best fitting straight line, independent of tilt.
    xy = np.asarray(points, dtype=float)
    _, _, vt = np.linalg.svd(xy-xy.mean(axis=0), full_matrices=False)
    return float(np.sqrt(np.mean(((xy-xy.mean(axis=0)) @ vt[-1])**2)))


def measure(folder):
    # These three previews share the same recorded perspective calibration.
    lens = Perspective(2048, 1536, .49763514819637, -.20213032069833, .034020937235181)
    results = {}
    for identity, (start, end, l0, l1, r0, r1) in SHAFTS.items():
        with Image.open(folder/(identity+'.jpg')) as image:
            if image.size != (lens.width, lens.height):
                raise ValueError('Unexpected preview size')
            light = np.asarray(image.convert('L'), dtype=float)
        shafts = []
        for left, right, sign in ((l0, l1, 1), (r0, r1, -1)):
            points = []
            for v in range(start, end, 2):
                x = round(left + (v-start)*(right-left)/(end-start))
                strip = light[v-2:v+3, x-11:x+12].mean(0)
                gradient = sign*(strip[:-3] - strip[3:])
                i = gradient.argmax()
                if not 0 < i < len(gradient)-1 or gradient[i] < 25:
                    continue
                a, b, c = gradient[i-1:i+2]
                u = x-11 + i+1.5 + .5*(a-c)/(a-2*b+c)
                points.append((u, v))
            if len(points) < .35*(end-start):
                raise ValueError('Insufficient edge contrast')
            shafts.append(dict(samples=len(points), native_px=error(points),
                               corrected_px=error([lens.rectified(*p) for p in points])))
        results[identity] = shafts
    print(json.dumps(results, indent=2))
    (folder/'straightness.json').write_text(json.dumps(results, indent=2), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--artifacts', type=Path, required=True)
    measure(parser.parse_args().artifacts)
