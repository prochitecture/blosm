"""Evaluate a conservative, unguided edge proposal against held-out photo marks.

Only inputs for proposing are visible model verticals, camera and photo.
Use landmarks strictly for validation. Report both rejected cases and wrong
matches. No external computer-vision package or learned model is required.
"""
import argparse
from pathlib import Path
import json
import sys

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mapillary.alignment import bearing, predicted_x
from mapillary.perspective import Perspective


def suggest(image, xy, vertices, camera, lens):
    """Search for a unique persistent contrast edge along the projected wall."""
    rows = []
    for p in vertices:
        x,y,z = (p-camera[:3,3]) @ camera[:3,:3]
        projected = lens.project(x, -y, -z)
        if not projected:
            return None
        rows.append(projected[1])
    top, bottom = sorted(rows)
    lo = max(4, top-.18*(bottom-top))
    hi = min(lens.height-4, bottom-.13*(bottom-top))
    if hi-lo < 60:
        return None
    y = np.linspace(lo, hi, 21).astype(int)
    predicted = [predicted_x(camera, lens, xy, v) for v in y]
    if None in predicted:
        return None
    x = np.rint(predicted).astype(int)
    radius = max(8, round(.019*max(image.shape)))
    if x.min() < radius+5 or x.max() >= lens.width-radius-5:
        return None
    shifts = np.arange(-radius, radius+1)
    cols = x[:,None]+shifts
    left = sum(image[y[:,None],cols-i] for i in range(1,4))/3
    right = sum(image[y[:,None],cols+i] for i in range(1,4))/3
    difference = right-left
    # Discard isolated responses, opposite-sign segments and competing peaks.
    response = np.maximum(np.minimum(abs(difference)/60., 1.), 0.)*np.sign(difference)
    score = np.abs(response.mean(axis=0))
    peak = np.argmax(score)
    if score[peak]<.42 or max(score[abs(shifts-shifts[peak])>=7])>.72*score[peak]:
        return None
    # Check independently on upper, middle and lower thirds.
    for section in np.split(response, 3):
        if abs(np.argmax(abs(section.mean(axis=0)))-peak)>4:
            return None
    middle = len(y)//2
    return (int(x[middle]+shifts[peak]), int(y[middle]))


def run(folder):
    g = json.loads((folder/'geometry.json').read_text(encoding='utf-8'))
    observations = json.loads((folder/'observations.json').read_text(encoding='utf-8'))
    edges = dict(g['edges'])
    vertices = np.array(g['vertices'])
    report = {'correct':0, 'wrong':0, 'abstained':0, 'frames':{}}
    for identity, c in g['cameras'].items():
        lens = Perspective(*c['size'], *c['params'])
        camera = np.array(c['matrix'])
        gray = np.asarray(Image.open(folder/c['image']).convert('L'), dtype=np.float32)
        found = {}
        # Candidate generation never sees any reference pixels.
        for i in c['visible']:
            edge = vertices[[i,edges[i]]]
            prediction = suggest(gray, edge[0,:2], edge, camera, lens)
            if prediction is not None:
                found[i] = prediction
        errors = []
        for m in observations[identity]['marks']:
            candidate = found.get(m['vertex'])
            if candidate is None:
                report['abstained'] += 1
                continue
            phi = bearing(camera, lens, candidate)
            ray = camera[:2,3] + np.array((np.cos(phi), np.sin(phi)))
            gaps = [abs(predicted_x(camera, lens, ray, v)-u) for u,v in m['clicks']]
            error = float(np.median(gaps)*2048/max(c['size']))
            report['correct' if error<=5 else 'wrong'] += 1
            errors.append(dict(corner=m['corner'], candidate=candidate, error=error))
        report['frames'][identity] = dict(candidates=len(found), checked=errors)
    (folder/'suggestions.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(report)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--artifacts', type=Path, required=True)
    run(parser.parse_args().artifacts)
