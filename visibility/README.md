# Building visibility

Use **3D Viewport → Sidebar → Blosm → Visibility analysis** in Object Mode.
The active object determines the direction.

| Active object | Action | Result |
| --- | --- | --- |
| Camera | **Select visible buildings** | Buildings with enough wall area visible in the full camera frame |
| Building mesh | **Select matching cameras** | Cameras that can see enough of that building |

The source stays active and selected. A successful query replaces the other
visible selections. The reported count excludes the source. The render camera,
view orientation, cursor, materials, camera calibration and transforms stay
unchanged. No photo download, image recognition or rendering is involved.

## Set up the scene

1. Import buildings as individual objects. In Blosm **3D simple**, use
   **Progressive import** or turn off **Import as a single object** for a
   blocking import. A joined city mesh cannot be
   selected building by building. The tool does not split it.
2. To search from a camera, leave **Buildings** empty for OSM objects tagged
   `building` or `building:part`. For custom models, choose a collection.
   Its mesh objects and those in its children become candidates. Keep
   terrain and unrelated objects out of this candidate collection.
3. To search from a building, make that individual mesh active. Selectable
   cameras in the current view are candidates. Existing Mapillary date and
   photo-type filters still apply. A hidden camera is never unhidden.
4. Adjust the two filters and run the command. For a reverse search, first
   click the building you want so that it replaces the camera as active.

**Max distance (m)** defaults to 200. It is the shortest 3D distance from
the camera to any point on a wall, in Blosm's metre-based scene coordinates.
Zero disables this filter. The object origin can be far from the nearest wall.

**Min visibility** defaults to 20%. The denominator is the physical area of
all camera-facing walls of the building. Only wall samples inside the image
and unobstructed count toward the numerator. For instance, a building with
half its facing walls in frame and half of that portion blocked has about
25% visibility. Zero still requires at least one visible sample. A threshold
of 100% requires every sampled point on the facing walls to be visible.

The analysis runs in short steps using Blosm's [progressive controller](../progressive/README.md).
**Cancel analysis** leaves the previous selection and collections intact.
The tool pauses outside the originating scene, view layer or Object Mode.
Changing the source, scene geometry, visibility or selection during a run
can invalidate the query. Run it again after editing. A completed selection
and its collection update can be undone together.

## Temporary collections

Enable **Create temporary collection** to link the active object and its
matches into a collection at the scene root. An empty result contains only
the source. For example, `Mapillary 3936857016421517 — Visible Buildings`
contains the camera and the visible buildings. A reverse result uses the
building name followed by **Matching Cameras**.

- The tool links existing objects. It leaves the originals in their collections.
- With the option enabled, a later query for the same source refreshes its
  result, replacing stale links. Other results can coexist. A matching name
  alone never identifies a collection. An exact string photo ID or a Blender
  object reference allows renaming the source and the collection.
- The collections are ordinary Blender collections. They survive saving and
  reopening a file. Use **Remove result collection** with the source active,
  or activate the result collection in the Outliner when the source is gone.
  Removing it keeps the objects. An object whose last original membership was
  removed manually is linked back to the scene root.
- Keep managed results at the scene root. Avoid storing unrelated objects
  in them. The tool refuses to overwrite or remove shared collections or
  collections with child collections. Unchecking the option leaves existing
  results untouched.

## What the estimate represents

`geometry.py` operates on world-space triangles, camera rays and an occlusion
callback. `scene.py` reads evaluated Blender meshes and cameras. `analysis.py`
coordinates the query. `results.py` manages links. `blender.py` owns the UI.
The optional photo provider in `mapillary.py` supplies identity and projection.
A new provider can implement `photo_id(object)` and `frame(object)` independently
of selection or ray casting.

- Blender perspective and orthographic cameras use the evaluated camera
  transform, render aspect, lens, shift, and near and far clip planes.
- Imported Mapillary perspective and fisheye photos use their **original
  upright capture** dimensions and calibration, even when a corrected preview
  is being displayed. The pose comes from the evaluated camera. The import
  already handled EXIF rotation. The focal length is normalized by the longer
  image side. A perspective lens uses radius `r` of the unit-depth ray.
  A fisheye lens uses `atan(r)` before radial distortion, following
  [MapillaryJS FisheyeCamera](https://github.com/mapillary/mapillary-js/blob/main/src/geometry/camera/FisheyeCamera.ts).
  Only the unambiguous, forward-facing part of the lens is tested.
- Panoramas are reserved for a separate extension. Unsupported cameras and
  photos with missing or invalid calibration are skipped in reverse searches.
  The skipped count is for cameras that reached the lens check after the
  initial range test.
- The forward search tests evaluated object bounds against a conservative
  camera frustum in batches of 64 before reading mesh triangles. Rejection
  requires the **whole** box to lie outside a common plane. Very wide or
  distorted lenses use a wider envelope or depth-only rejection. Exact lens
  tests still run on samples. Distance does not disqualify an obstacle that
  can hide a farther portion of a qualifying building.
- A wall is a nondegenerate triangle within 15 degrees of vertical. Its
  outward normal must face the camera. Each triangle contributes 36
  equal-area subtriangle centroids weighted by the original area. The
  query stops testing a pair once it has passed or cannot pass the threshold.
  The result is approximate near silhouettes, thin openings and thresholds.
- Ray tests include visible mesh geometry such as terrain, nonselectable
  meshes and the building itself. Hidden objects do not block rays. Roofs
  can obstruct a view but do not contribute wall area. Materials are treated
  as opaque. Unmodeled trees, vehicles, temporary structures, missing walls,
  inaccurate heights and pose errors can all change the real photograph.
  Use consistently outward-facing normals and realize instances as meshes.
  The tool does not rank photos or adjust camera alignment.

## Packaging and tests

The entire runtime feature, including its Mapillary adapter and UI, lives
in `visibility/`. Omit that directory to ship Blosm without the tool. The
add-on entry point checks for the package before registration. There is no
edition or entitlement check. Ordinary Mapillary import, filters, lens
correction and the panorama viewer are independent of this package.

For scripts, set `bpy.context.scene.blosm_visibility` properties `distance`,
`minimum` (0–100), `buildings` and `create_collection`, then call
`bpy.ops.blosm.analyze_visibility()` for blocking execution. The panel uses
`INVOKE_DEFAULT` for cooperative execution. Both use the same query.
Use `bpy.ops.blosm.remove_visibility_result()` to remove a managed result.

Run the Blender checks only in an isolated factory profile with autoexec
disabled. Pass an output directory after `-- --artifacts <directory>`.
The test scripts create or open disposable scenes.

| Check | Coverage |
| --- | --- |
| [Numerical tests](../tests/test_visibility.py) | Sampling, clipping, bounds and area thresholds without Blender |
| [Synthetic scene](../tests/check_visibility.py) | Occlusion, optics, selection, filters, collection safety and reopen |
| [Interactive test](../tests/check_visibility_ui.py) | Live cancellation, invalidation, undo and redo with `--enable-event-simulate` |
| [Optional packaging](../tests/check_visibility_optional.py) | Enable and disable a source distribution with the entire feature omitted |
| [Berlin check](../tests/check_visibility_berlin.py) | Add `--scene <saved Berlin scene> --osm <Karl-Marx-Allee extract>` for the offline reference test |
| [Benchmark](../tests/benchmark_visibility.py) | Compare with frame rejection disabled, then test the reverse search. Defaults to 5,000 objects per direction |

On a synthetic 5,000-building grid in background Blender 5.3, frame rejection
skipped 4,164 mesh reads. Both searches selected the same seven buildings.
Two optimized runs took 1.36 and 1.72 seconds. The comparison took 3.76
seconds. A separate 5,000-camera query selected 1,250 in 1.11 seconds.
These are example processing times, excluding UI scheduling, view redraws
and interactive undo. They are not size limits. Scene density, triangle
count and the number of possible sightlines matter. The index is rebuilt
per query. It stores candidate walls and relevant occluding triangles in
memory, with at most 16,384 triangles per spatial tree. Copying one dense
evaluated mesh, building a tree, linking a large result or updating Blender's
view layer can take longer than a normal cooperative step.
