"""Score frozen Berlin controls. Run with Python + NumPy and --artifacts DIR.

No network, Blender or registration. The optional --plots switch uses Pillow
only to generate the annotated diagnostics. Source pixels are always unchanged.
"""
import argparse
import json
import math
from collections import defaultdict
from dataclasses import replace
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from mapillary.perspective import Perspective
from mapillary.alignment import Mark, fit, residuals

ZERO = (0., 0., 0.)


def weighted_stats(records):
    """Aggregate clicks per corner, then give each physical building equal mass."""
    separate = defaultdict(list)
    for row in records:
        separate[row['building'], row.get('frame'), row['corner']].append(row)
    groups = defaultdict(list)
    for (building, _, _), points in separate.items():
        if any(p['gap'] is None for p in points):
            continue
        groups[building].append([float(np.median([abs(p[k]) for p in points]))
                                 for k in ('gap', 'degrees')])
    if not groups:
        return None
    vals = np.array([v for sub in groups.values() for v in sub])
    weights = np.array([1./len(sub) for sub in groups.values() for _ in sub])

    def quantile(i, level):
        order = np.argsort(vals[:, i])
        w = weights[order]
        return float(np.interp(level, (w.cumsum()-.5*w)/w.sum(), vals[order, i]))

    return dict(corners=len(vals), buildings=len(groups), median=quantile(0, .5),
                p90=quantile(0, .9), median_degrees=quantile(1, .5),
                building_medians={k: float(np.median(np.array(v)[:, 0])) for k,v in groups.items()},
                building_p90={k: float(np.percentile(np.array(v)[:, 0], 90)) for k,v in groups.items()})


def repeatability(matrix, lens, marks, translate, estimate, noise):
    """Perturb each corner horizontally by up to the measured repeat error.

    All rows on the same corner move together. Use the same perturbations
    for both models. This is a sensitivity check, not additional field data.
    """
    rng = np.random.default_rng(1138)
    offsets = []
    trials = 32
    for _ in range(trials):
        shifts = rng.uniform(-noise, noise, len(marks)) * max(lens.width, lens.height)/2048
        trial = [replace(m, clicks=[(x+s, y) for x,y in m.clicks]) for m,s in zip(marks,shifts)]
        result = fit(matrix, lens, trial, translate)
        if result['delta'] is not None:
            offsets.append(np.subtract(result['delta'], estimate['delta']))
    test = dict(trials=trials, solved=len(offsets))
    if offsets:
        delta = np.array(offsets)
        test['p90_m'] = float(np.percentile(np.linalg.norm(delta[:, :2], axis=1), 90))
        test['p90_deg'] = float(np.degrees(np.percentile(abs(delta[:, 2]), 90)))
    if (len(offsets) < trials*.9 or test['p90_m'] > 2. or test['p90_deg'] > 1.):
        estimate['reason'] = 'unstable under re-marking'
    estimate['remarking'] = test


def evaluate(matrix, lens, marks, variant, noise):
    translate = variant == 'D'
    cross = variant in ('C', 'D')
    results = []
    folds = {}
    for building in sorted(set(m.building for m in marks)):
        held = [m for m in marks if m.building == building]
        solution = (fit(matrix, lens, [m for m in marks if m.building != building], translate)
                    if cross else dict(delta=ZERO))
        folds[building] = solution
        if solution['delta'] is not None:
            results.extend(residuals(matrix, lens, held, solution['delta']))
    estimate = fit(matrix, lens, marks, translate) if cross else dict(delta=ZERO)
    if cross and estimate['delta'] is not None and noise is not None:
        repeatability(matrix, lens, marks, translate, estimate, noise)
    stats = weighted_stats(results)
    complete = bool(stats and stats['corners'] == len(marks) and estimate['delta'] is not None)
    if complete and cross:
        deltas = np.array([f['delta'] for f in folds.values()]) - estimate['delta']
        estimate['omit_spread_m'] = float(np.linalg.norm(deltas[:, :2], axis=1).max())
        estimate['omit_spread_deg'] = float(np.degrees(abs(deltas[:, 2])).max())
        if estimate['omit_spread_m'] > 2 or estimate['omit_spread_deg'] > 1.:
            estimate['reason'] = 'unstable under leave-one-building-out'
    if stats:
        stats['median_2048'] = stats['median'] * 2048 / max(lens.width, lens.height)
        stats['p90_2048'] = stats['p90'] * 2048 / max(lens.width, lens.height)
    return dict(fit=estimate, folds=folds, complete=complete, stats=stats, rows=results)


def compare(report, noise):
    if not report['A']['complete'] or not report['B']['complete'] or noise is None:
        return None
    a, b = report['A']['stats'], report['B']['stats']
    if a['median_2048'] - b['median_2048'] <= noise or b['p90_2048'] > a['p90_2048'] + noise:
        return 'A'
    selected = 'B'
    for name in ('C', 'D'):
        trial, previous = report[name], report[selected]
        if not trial['complete'] or trial['fit'].get('reason') or not previous['complete']:
            continue
        now, old = trial['stats'], previous['stats']
        if (now['buildings'] >= 4 and now['corners'] >= 6 and
                now['median_2048'] <= old['median_2048'] * .8 and
                old['median_2048']-now['median_2048'] > noise and
                now['p90_2048'] <= old['p90_2048'] + noise):
            selected = name
    return selected


def plot(folder, image_id, record, report):
    from PIL import Image, ImageDraw, ImageFont
    image = Image.open(folder / record['image']).convert('RGB')
    thumb = Image.new('RGB', (image.width, image.height+156), '#121922')
    try:
        font = ImageFont.truetype('arial.ttf', 23)
    except OSError:
        font = ImageFont.load_default()
    for index, key in enumerate('ABCD'):
        trial = report[key]
        w, h = image.width//2, image.height//2
        x, y = (index%2)*w, (index//2)*(h+54)
        chart = image.copy()
        d = ImageDraw.Draw(chart)
        for row in trial['rows']:
            u, v = row['pixel']
            expected = row['expected']
            if expected is None:
                continue
            d.line((u, v, expected, v), '#fffdf1', width=3)
            d.line((expected, v-16, expected, v+16), '#ff7032', width=6)
            d.ellipse((u-6, v-6, u+6, v+6), fill='#16e4db', outline='#003747', width=2)
        thumb.paste(chart.resize((w,h)), (x, y+54))
        title = dict(A='Native', B='Radial', C='Held-out yaw', D='Held-out XY + yaw')[key]
        stat = trial['stats']
        detail = (f"median {stat['median']:.1f} px    p90 {stat['p90']:.1f} px"
                  if trial['complete'] else 'insufficient evidence')
        ImageDraw.Draw(thumb).text((x+20, y+12), f'{key}    {title}     {detail}', font=font)
    credit = (f"Mapillary / {record['creator']}   ·   www.mapillary.com/app/?pKey={image_id}"
              "   ·   Annotated, CC BY-SA 4.0   ·   Geometry © OpenStreetMap contributors")
    ImageDraw.Draw(thumb).text((20, image.height+117), credit, font=font)
    thumb.save(folder / (image_id + '-comparison.jpg'), quality=95)


def pooled(frames, dataset, variants):
    """Compare only complete frames common to all requested variants."""
    common = [k for k,f in frames.items() if all(f[v]['complete'] for v in variants)]
    result = dict(images=common)
    for v in variants:
        rows = []
        for k in common:
            scale = 2048/max(dataset['cameras'][k]['size'])
            rows.extend(dict(r, frame=k, gap=r['gap']*scale) for r in frames[k][v]['rows'])
        result[v] = weighted_stats(rows)
    return result


def run(folder, plots=False):
    dataset = json.loads((folder / 'geometry.json').read_text(encoding='utf-8'))
    observations = json.loads((folder / 'observations.json').read_text(encoding='utf-8'))
    repeats = [abs(p[0]-x) * 2048/max(frame['size']) for frame in observations.values()
               for mark in frame['marks'] for p,x in zip(mark['clicks'], mark['repeat_x'])]
    noise = max(1., float(np.percentile(repeats, 90))) if repeats else None
    frames = {}
    print('Repeat clicks', len(repeats), 'p90 floor', noise)
    for identity, frame in observations.items():
        c = dataset['cameras'][identity]
        assert frame['size'] == c['size'] and c['camera_model'] == 'perspective'
        matrix = np.array(c['matrix'])
        lens = Perspective(*c['size'], *c['params'])
        native = Perspective(*c['size'], lens.focal)
        marks = [Mark(m['building'], m['corner'], tuple(m['xy']), m['clicks'], m['confidence'])
                 for m in frame['marks']]
        for mark in frame['marks']:
            assert np.allclose(dataset['vertices'][mark['vertex']][:2], mark['xy'], atol=1e-5, rtol=0)
        report = {k: evaluate(matrix, native if k == 'A' else lens, marks, k, noise) for k in 'ABCD'}
        rectified = [lens.rectified(*p) for m in marks for p in m.clicks]
        report['inside_rectified_frame'] = sum(1 for p in rectified if p and
                                               0 <= p[0] < lens.width and 0 <= p[1] < lens.height)
        report['samples'] = len(rectified)
        visible = {tuple(p) for m in marks for p in m.clicks
                   if (q := lens.rectified(*p)) and 0 <= q[0] < lens.width and 0 <= q[1] < lens.height}
        for v in 'ABCD':
            report[v]['common_fov'] = weighted_stats(
                r for r in report[v]['rows'] if tuple(r['pixel']) in visible)
        report['candidate'] = compare(report, noise)
        frames[identity] = report
        def summary(key):
            trial = report[key]
            stat = trial['stats']
            return (f"{key} {stat['median']:.1f}/{stat['p90']:.1f}" if trial['complete'] else key+' --')
        print(identity, len(marks), ' '.join(map(summary, 'ABCD')), report['candidate'],
              [t['fit'].get('reason') for t in (report['C'], report['D'])])
        if plots:
            plot(folder, identity, c, report)
    output = dict(noise_2048=noise, repeats=len(repeats), frames=frames,
                  pooled_2048={v: pooled(frames, dataset, v) for v in ('AB','ABC','ABCD')})
    (folder / 'results.json').write_text(json.dumps(output, indent=2, allow_nan=False),
                                         encoding='utf-8')
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--artifacts', type=Path, required=True)
    parser.add_argument('--plots', action='store_true')
    args = parser.parse_args()
    run(args.artifacts, args.plots)
