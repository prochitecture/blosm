# Mapillary navigation in the 3D View

For controls and shortcuts see [Browse imported cameras](README.md#browse-imported-cameras).
Navigation changes the view only when the replacement photo is ready. It has no
dependency on the optional building analysis package.

## How a step is chosen

* [The shared camera index](../imagery/navigation.py) snapshots the owner viewport's visible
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
* [neighbors.py](../imagery/neighbors.py) sorts each sequence by UTC capture time in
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
* For two perspective photos, prefer a similar horizontal field of view.
  Compare the focal lengths in units of upright image width, accounting
  for sensor fit. Let `r` be the larger value divided by the smaller.
  Add `min(2, 4 × max(0, r − 1.10))` to the spatial score before comparing
  dates. The first 10% is free and the maximum cost equals two metres.
  A large change can still win, including when it is the only option.
  Skip this adjustment for panoramas, proxy lenses and unknown calibration.
  No photos are opened to rank candidates. Sequence order is unchanged.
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
Apply the same field-of-view and age penalties as for steps.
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

[PhotoBrowser](../imagery/viewer.py) owns the navigation index, controls, displayed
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

[CameraViewer](../imagery/panorama.py) reuses the native camera background (including
a valid lens correction) or the panoramic shader. Each successful flat step
sets the scene camera, render dimensions and active camera and records an
undo boundary when global undo is enabled. Image publication retains its own
controller checkpoint. Entering a panorama in Object Mode activates its
temporarily hidden camera on the viewer's view layer and leaves the scene
render camera unchanged. Assign the active object only on entry or handoff
so picking, mode changes and download completion respect later user choices.
Use `view_layer.objects.active` to identify a hidden active object. In a
Blender 5.3 3D View, `context.object` also returns it while
`context.active_object` can return `None`. A new panorama preserves
the look direction independently of its capture orientation. Exiting retains
the displayed viewpoint. Edit modes keep native tool bindings and pause
camera changes. Undo, file load and add-on shutdown close the session.

## Animated steps

The initial panel actions and the panorama's local U-turn retain their own
behavior. All in-view camera steps use the same path for a cached or a newly
packed photo. Only an explicit navigation action can fetch an image. While
it loads, the source stays live. A newer request replaces a pending download.

Once both images are usable, [CameraMove](../imagery/transition.py) uses the shared
[Transition](../viewport/transition.py) and the existing viewer timer. Travel
takes 0.42–0.82 seconds depending on distance and angular change. The eye
interpolates between the actual world positions. Quaternion slerp follows the
short arc, including for pitched or rolled photos. Zoom interpolates the
vertical field of view calculated from the viewport frame, image dimensions,
sensor fit and lens. A panorama keeps the current world bearing independently
of its capture rotation. A direction and horizontal distance label helps in
views without nearby mesh geometry.

* Compare the two projections' focal lengths in viewport pixels when the
  move starts. This includes the fitted image size, manual framing and
  any panorama zoom. Below a ratio of 1.25, interpolate the field of view
  during travel. At or above 1.25, travel at the tighter framing and use
  a separate eased zoom lasting `min(0.32, 0.14 + 0.16 × log₂(ratio))` seconds.
  Zoom in on the source before moving to a narrower view. When moving to
  a wider view, finish the pose change and blend first, then zoom out on
  the destination. This keeps the wider photo cropped during travel.
  Phase times stay fixed on resize. The overall clock drives the UI fades
  and handoff, even when the photo blend has already finished.
* For steps involving ordinary photos the viewer uses a temporary camera
  local to the 3D View. The photo shader and the camera share the same
  interpolated optical center and vertical FOV. This preserves the projection
  across the whole image even with an overlapping sidebar, header or manual
  pan. Rotating a centered perspective view to aim at the displaced center
  changes the perspective of buildings near the edges. Panorama-only steps
  keep their centered perspective view. Resize refits both endpoints at the
  existing animation weight.
* The temporary camera stays outside all scene collections. The session
  removes it before activating the destination, on cancellation, on exit
  and while saving. The first draw excludes initial setup time from the
  animation clock. On mid-step exit Blender keeps the eye, orientation
  and vertical FOV in a free perspective view.
* The shader interpolates one frame and samples both captures in it. The
  spherical sampler shares the stationary viewer's EXIF, seam and pole logic.
  A flat photo uses the displayed original or its valid lens correction.
  Keep the native background color treatment for flat images and the panorama
  shader's display conversion for spherical images. Blend coverage-weighted
  colors before applying the shared user opacity once.
* No scene depth is read. For a modest apparent translation, project the
  photos on a nominal plane or sphere at the greater of 30 m and five times
  the step length. Limit the flat image rotation effect to 16° over the step
  to avoid turning the photo edge-on. The actual eye and scene rotation still
  travel the entire path. This approximation cannot reconstruct foreground
  parallax, disocclusion or a fisheye lens. Flat cameras with edited lens shift
  or a non-perspective projection use a direct switch.
* A move borrows at most two Blender textures. Imported previews are capped at
  8,388,608 pixels each, so two uncompressed RGBA8 base levels can occupy
  64 MiB in total. Blender may retain decoded pixels, mipmaps, GPU resources,
  packed bytes and undo data separately. Oversized cached images bypass blending.
  No image is decoded, downloaded or copied per frame.

When a camera move starts, the sequence buttons and counter, ground arrows
and turns fade out together over 100 ms. The destination's controls fade in
over the last 100 ms. These controls have no pointer targets or tooltips
until arrival. The travel cue, lock, opacity, credit and exit stay available.
Arrow keys and Alt+Arrow still work. Sequence shortcuts advance from the
latest request and only one follow-up is retained. Consecutive cached moves
skip the intermediate fade-in and fade-out. Controls remain available while
waiting for a download. Loading, retry and travel messages leave the ground
arrows at their usual size and position. In very short views, only arrows
that would overlap a message are temporarily hidden and removed from hit
testing. In-place panorama rotation and zoom are unaffected.

On arrival, keep an intermediate flat photo on the overlay if a newer
request is pending. Only a
settled flat destination calls `switch_photo` and creates a camera-view undo
step. If the follow-up fails or is cancelled, settle the intermediate photo.
Recheck visibility, pose, ticket and image before committing. A failed native
handoff restores the previous background, render settings, selection and view.
Locking cancels motion. Esc closes immediately at the virtual eye. There are
no per-frame edits to imported camera objects or scene render dimensions.

## Checks

* [Camera handoff replay](../tests/check_camera_handoff.py) clicks Previous
  from Berlin photo `3936857016421517` with the saved sidebar layout.
  The test records the actual 3D matrices on redraw, checks the path
  against the two native poses and compares both ends of a second
  precisely timed step with the native views. It projects a 5×5 grid at
  30 m and requires less than one pixel of error across the photo.
  Use the isolated UI runner below with `--scene` pointing to the saved
  Karl-Marx-Allee file, and `--previews` pointing to the local JPGs.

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
  It uses packed photos and delayed in-memory HTTP fixtures. It samples
  actual GPU blend colors and opacity, checks intermediate eye positions,
  fixed magnification during a two-way lens change, ranking across sensor
  sizes, resizing, rapid retargeting, cancellation, deletion, failed handoff rollback
  and exit in mid-motion. It also checks
  the GPU pixels for all three curved arrows and tests filtering and locking.
  Add `--count 10000` for the scale case, which also alternates two 4096×2048
  panoramas and checks release of old texture references. Use `--scene` for the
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
