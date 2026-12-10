"""Extract a read-only, world-space benchmark from the Berlin test scene.

Run from an isolated, factory-startup Blender. Download only the requested
missing previews with --live. Never save the scene or include request URLs.
"""
import argparse
import importlib
import json
from pathlib import Path
import sys

import bpy
from mathutils.bvhtree import BVHTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent))
sys.dont_write_bytecode = True
DEFAULT_IDS = ('3936857016421517', '1635504339977658', '375721248887685',
               '774538359869467', '765397781007016', '4097830626906446',
               '904873734519697', '416180654308800', '2745678618953913',
               '905721010277942', '1075252143800886')


def snapshot(obj, graph):
    evaluated = obj.evaluated_get(graph)
    mesh = evaluated.to_mesh()
    try:
        vertices = [evaluated.matrix_world @ v.co for v in mesh.vertices]
        faces = [tuple(f.vertices) for f in mesh.polygons]
        edges = []
        for edge in mesh.edges:
            a, b = sorted(edge.vertices, key=lambda i: vertices[i].z)
            d = vertices[b] - vertices[a]
            if d.z > 3 and d.xy.length < .01:
                edges.append((a, b))
        return vertices, faces, edges
    finally:
        evaluated.to_mesh_clear()


def extract(args, photo):
    folder = args.artifacts
    folder.mkdir(parents=True, exist_ok=True)
    bpy.context.preferences.filepaths.temporary_directory = str(folder)
    bpy.context.preferences.filepaths.file_preview_type = 'NONE'
    bpy.ops.wm.open_mainfile(filepath=str(args.scene), load_ui=False)
    scene = bpy.context.scene
    verts, faces, edges = snapshot(scene.objects[args.mesh], bpy.context.evaluated_depsgraph_get())
    tree = BVHTree.FromPolygons(verts, faces)
    dataset = dict(origin=[scene['lat'], scene['lon']], vertices=list(map(list, verts)),
                   faces=faces, edges=edges, cameras={})
    token = None
    for identity in args.ids:
        camera = next(o for o in scene.objects if o.type == 'CAMERA'
                      and o.get('mapillary_image_id') == identity)
        image = photo.cached_image(identity)
        path = folder / (identity + '.jpg')
        if image is None and args.live and not path.exists():
            if token is None:
                token = (args.token_file.read_text(encoding='utf-8-sig').strip()
                         if args.token_file else photo.get_token())
            task = photo.PhotoImport(bpy.context, camera, token,
                                     activate=False, report_result=False)
            if not task.run_blocking():
                print(identity, 'Preview unavailable:', task.result_error, flush=True)
                continue
            image = task.image
        if image is not None and image.packed_file:
            data = image.packed_file.data
            if not data.startswith(b'\xff\xd8'):
                path = path.with_suffix('.png')
            path.write_bytes(data)
        if not path.is_file():
            print(identity, 'No preview available', flush=True)
            continue
        if image is None:
            image = bpy.data.images.load(str(path), check_existing=False)
        center = camera.matrix_world.translation
        visible = []
        for a, b in edges:
            for t in (.35, .7, .95):
                delta = verts[a].lerp(verts[b], t) - center
                distance = delta.length
                hit = tree.ray_cast(center, delta.normalized(), distance + .05)
                if hit[0] is not None and abs(hit[3] - distance) < .05:
                    visible.append(a)
                    break
        record = {k: camera.get('mapillary_' + k) for k in
                  ('captured_at', 'sequence_id', 'exif_orientation', 'camera_model',
                   'upright_width', 'upright_height', 'orientation_source')}
        record.update(matrix=list(map(list, camera.matrix_world)), size=list(image.size),
                      params=json.loads(camera['mapillary_camera_parameters']),
                      image=path.name, visible=visible,
                      creator=image.get('mapillary_creator') or
                      (json.loads(camera['mapillary_metadata']).get('creator') or {}).get('username', ''))
        dataset['cameras'][identity] = record
        print(identity, record['size'], len(visible), 'candidate corners', flush=True)
        (folder / 'geometry.json').write_text(json.dumps(dataset), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--scene', type=Path, required=True)
    parser.add_argument('--artifacts', type=Path, required=True)
    parser.add_argument('--mesh', default='berlin_karl_marx_allee.osm_buildings')
    parser.add_argument('--live', action='store_true')
    parser.add_argument('--token-file', type=Path)
    parser.add_argument('--ids', nargs='+', default=DEFAULT_IDS)
    args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
    addon = importlib.import_module(ROOT.name)
    addon.register()
    try:
        extract(args, importlib.import_module(ROOT.name + '.mapillary.photo'))
    finally:
        addon.unregister()
