"""Compare exact selections with and without broad-phase frame rejection."""
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch

import addon_utils
import bpy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT.parent), str(ROOT/'tests')]
from visibility_fixtures import active, box, camera, grid, setup_scene

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
parser.add_argument('--count', type=int, default=5000)
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
out = args.artifacts
out.mkdir(parents=True, exist_ok=True)
ctx = bpy.context
ctx.preferences.filepaths.temporary_directory = str(out)
ctx.preferences.filepaths.file_preview_type = 'NONE'
assert addon_utils.enable(ROOT.name, default_set=True)
ui = importlib.import_module(ROOT.name+'.visibility.blender')
analysis = importlib.import_module(ROOT.name+'.visibility.analysis')
report = dict(blender=bpy.app.version_string, runs=[])


def benchmark(label, obj):
    active(obj)
    started = time.perf_counter()
    task = analysis.Analysis(ctx, ui._provider)
    ticks = []
    while not task.job.done:
        start = time.perf_counter()
        task.job.step()
        ticks.append(1000*(time.perf_counter()-start))
    if task.job.error:
        raise task.job.error
    publish = time.perf_counter()
    task.commit()
    publication_ms = 1000*(time.perf_counter()-publish)
    elapsed = time.perf_counter()-started
    assert set(ctx.selected_objects) == {obj, *task.matches} and task.matches
    record = dict(label=label, count=len(task.targets), skipped_by_frame=task.culled,
                  selected=len(task.matches), seconds=elapsed, publication_ms=publication_ms, turns=len(ticks),
                  max_ms=max(ticks), p95_ms=float(np.percentile(ticks, 95)))
    print(record, flush=True)
    report['runs'].append(record)
    return set(task.matches)


scene, mesh = setup_scene()
source, city = grid(scene, mesh, args.count)
scene.blosm_visibility.distance = 0.
first = benchmark('photo', source)
with patch.object(analysis.Frustum, 'intersects', lambda _, boxes: np.ones(len(boxes), dtype=bool)):
    full = benchmark('photo without frame rejection', source)
assert first == full == benchmark('photo repeat', source)
assert report['runs'][0]['skipped_by_frame'] > args.count*.5

# Test thousands of cameras independently of building count. Keep half beyond
# the range threshold, one quarter looking away and the rest pointed at the wall.
scene.collection.children.unlink(city)
scene.collection.objects.unlink(source)
wall = box(scene.collection, mesh, 'Building', (0., 10., 2.))
views = bpy.data.collections.new('Synthetic cameras')
data = source.data
for i in range(args.count):
    obj = camera(views, 'View', (0., -300. if i%2 else 0., 2.), data)
    if i%4 == 2:
        obj.rotation_euler.z = np.pi
scene.collection.children.link(views)
scene.blosm_visibility.distance = 200.
assert len(benchmark('building', wall)) == (args.count+3)//4
report['status'] = 'passed'
(out/'benchmark.json').write_text(json.dumps(report, indent=2), encoding='utf8')
addon_utils.disable(ROOT.name, default_set=True)
