# Mapillary navigation in the 3D View

For controls and shortcuts see [Browse imported cameras](README.md#browse-imported-cameras).
Stage 1 changes the view only when the replacement photo is ready. It has no
dependency on the optional building analysis package.

## How a step is chosen

* [navigation.py](navigation.py) snapshots the owner viewport's visible
  objects. It adds back the current panorama if hidden only by its temporary
  lease. The applied date/type predicate also has to match, even for an
  excluded photo manually unhidden since Apply. Selection is irrelevant.
  The index contains one record per exact image ID, not one per collection
  link or copy of a camera. Renaming a camera does not change its identity.
* Metadata extraction runs on the viewport timer in roughly 4 ms slices.
  A filter change triggers a rebuild. A native visibility snapshot about
  once per second catches manual hides, deletion, collection changes and
  new cameras without scanning the scene on each draw or drag. The previous
  index stays usable during a rebuild. Targets are checked again by object,
  identity, pose, current filter and viewport visibility before use. If a
  camera has moved, a stale step is rejected and the index rebuilt.
* [neighbors.py](neighbors.py) sorts each sequence by UTC capture time in
  milliseconds, with decimal image IDs breaking ties deterministically.
  Missing timestamps or sequence IDs allow spatial steps only. The order
  approximates capture order from imported metadata; gaps may be substantial.
* A grid of 30 m cells limits searches to the current cell and its eight
  neighbors. Horizontal steps from 0.5 through 30 m are eligible. Use the
  camera's projected forward direction or the current panoramic yaw to divide
  nearby bearings into four 90° sectors. The spatial score is distance in
  metres plus `24 × (1 − cos(off-axis angle))` plus
  `5 × (1 − cos(change in viewing direction))`, subtracting 1 for the same
  known sequence. A panorama can face any direction.
* In each sector, compare candidates within 2 points of the best spatial
  score. Add 0.5 points per year (365.25 days) older than the newest photo
  in that group, capped at 2 points. Undated photos receive the full penalty
  if a dated alternative exists; otherwise use the original spatial ranking.
  Lowest total wins, with ties resolved by newer date, shorter distance and
  image ID. Neither today's date nor the displayed photo's date enters the
  calculation. Reuse the local candidate list while looking around.
  These are Blosm heuristics, not a reconstruction of Mapillary's website
  graph. They assume Blosm's metre coordinates and do not infer street
  connectivity, avoid walls or distinguish stacked road levels.

## Turning

For flat photos, `spatial_turns` uses each candidate's viewing heading.
Clockwise heading differences of −90°, +90° and 180° correspond to left,
right and around. A candidate must be a non-panoramic capture within 15 m
horizontally and within 40° of the requested heading. The thresholds follow
[MapillaryJS turn settings](https://github.com/mapillary/mapillary-js/blob/main/src/graph/edge/EdgeCalculatorSettings.ts).
The shared grid includes distinct cameras at the same position. The 0.5 m
minimum applies only to steps. Both searches use the same visible, filtered
index and revalidate the destination before loading and displaying it.

The turn score is distance in metres plus `24 × (1 − cos(heading error))`.
The same bounded age penalty as for steps applies to comparable turn candidates.
The offset of the camera to one side of the street does not determine its turn
direction. `photo_actions` reserves each winning destination for its curved arrow
and chooses straight steps from the remaining cameras. Each side independently
falls back to a sideways step when that turn is unavailable. Sequence choices
are independent of both searches.

For panoramas, keep all four movement sectors. The U-turn uses
[PanoramaControls](../viewport/navigation.py) to ease the yaw through 180°
over 0.55 s on the existing animation timer. The eye, pitch, field of view and
capture pose stay fixed. The animation updates movement arrows as the bearing
changes. Turning in place cancels any pending replacement. A new camera step,
drag, wheel gesture, mode change or view lock interrupts the animation.

## Display and lifecycle

[PhotoBrowser](viewer.py) owns the navigation index, controls, displayed
camera and a single pending request. It feeds an ordered label and opaque
destinations to [BrowseControls](../viewport/browse.py). A later provider can
use panorama links without Blender objects; optional building matches can
supply a different ordered list. No provider lookup happens inside drawing.
See [the framework proposal](../docs/VIEWPORT_FRAMEWORK_PROPOSAL.md#94-shared-navigation-for-mapillary-and-google-street-view)
for the separate Google Street View scope.

For each spatial step, send the bearing from the displayed camera to the
chosen destination relative to the current view. [GroundPad](../viewport/ground.py)
places the four cardinal targets one unit from a common centre on a virtual
horizontal plane. The U-turn occupies a separate rear-left position.
Two targets near a sector boundary may be spread apart to keep both clickable.
This only adjusts the display. The choices, distances, sequence and shortcuts
are unchanged. The plane is a viewport overlay with no terrain sampling, scene
objects or depth occlusion. Its tilt stays fixed even when looking up or down.
For flat photos the camera frame is projected through Blender's current window
matrix so the controls follow native offsets and zoom between layout updates.

The initial flat-photo action opens the controls after the native background
is published. A panoramic entry opens the session first and loads in place.
On subsequent steps, try the packed image cache first. Missing images use a
finite acquisition-only [PhotoImport](photo.py) and the existing shared
controller. Repeating the same request reuses it. Sequence presses advance
from the pending destination; spatial arrows remain relative to the displayed
view. A newer target advances the session generation and cancels only the
owned job. Loading errors keep the old view available. A closed viewer never
starts a queued download or applies a late result.

[MapillaryViewer](panorama.py) reuses the native camera background (including
a valid lens correction) or the panoramic shader. Each successful flat step
sets the scene camera, render dimensions and active camera and records an
undo boundary when global undo is enabled. Image publication retains its own
controller checkpoint. Entering a panorama leaves the render camera alone;
only the new source camera is temporarily hidden. A new panorama preserves
the look direction independently of its capture orientation. Exiting retains
the displayed viewpoint. Edit modes keep native tool bindings and pause
camera changes. Undo, file load and add-on shutdown close the session.

## Checks

* [Standalone tests](../tests/test_camera_navigation.py): capture order and
  ties, missing data, grid boundaries, direction, mixed camera ranking, input
  and changing destinations during a mouse press. The projection checks cover
  oblique bearings, collisions, clipping and clicks at the edge of a disc.
  The turn cases cover co-located cameras, heading wraparound, recency,
  lateral fallback and a panorama with no neighbors. [Panorama tests](../tests/test_panorama_navigation.py)
  cover the animated half-turn, interruptions and frame rate independence.
* [Native UI test](../tests/check_camera_navigation.py): use an isolated
  Blender process with `--factory-startup --disable-autoexec --offline-mode
  --enable-event-simulate` and pass `--artifacts <directory>` after `--`.
  It uses packed photos and delayed in-memory HTTP fixtures. It also checks
  the GPU pixels for all three curved arrows and tests filtering and locking.
  Add `--count 10000` for the scale case. Alternatively use `--scene` for the
  Berlin visibility fixture and `--previews` for the local optics benchmark
  JPG directory. For a cached panorama, pair `--scene` from the live camera
  test with `--panorama` pointing to the live photo fixture containing
  image 1079237249490765. The test does not save to the input file.
* The 10,008-entry Blender 5.3 run reached a usable index in 3.60 s from
  opening the cached photo. The 82 measured follow-up turns used 344 ms
  total, with an 11 ms maximum. The initial visible-object snapshot, sorting,
  Blender dependency-graph updates and undo snapshots are not hard time
  bounded. These timings depend on scene size and machine load. Packed
  photographs still grow the saved file as more distinct photos are viewed.
