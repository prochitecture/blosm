# Aligning an ordinary Mapillary photo with buildings

Start with the lens. Select an imported perspective camera in Object Mode and
choose **View Mapillary photo**. Use **Photo opacity** to see the mesh. Compare
**Original** and **Lens corrected** on the same vertical corners, especially
near the sides of the image. Both views use the same Blender camera, lens,
background slot and scene opacity. The first correction takes a moment and can
be cancelled. Original is the default for new views. A camera already showing a
compatible corrected image keeps it when reopened.

**Lens corrected** resamples the packed preview. A fixed camera frame can crop
the outside of the original or leave transparent margins. A coverage percentage
describes valid pixels in the output frame. Even a fully filled frame can omit
parts of the source. Return to **Original** to see the full photo. The operation
does not move the camera, edit the source photo or modify any building.

## Adjust heading manually

Use this only when several independent buildings suggest a similar horizontal
offset. A discrepancy confined to one building is a poor basis for moving the
whole view. Keep the roofs out of the comparison.

1. Click **Align heading…**. Choose one building mesh containing several
   disconnected buildings, such as a joined Blosm building import. The guide
   shows the **full original photo** and projects the evaluated mesh through
   the calibrated lens, including when the normal background is corrected.
2. Hover near a **blue ring**. The closest mesh corner turns **gold** and
   thin cyan outlines trace its adjoining walls. Check that the walls belong
   to the building you want. Click the gold edge to lock it. The other guides
   disappear so you can click the photographed corner at any clear height.
   Orange numbered squares mark your photo clicks. Green edges are matched.
   Prefer wall intersections to balconies, shadows, windows and roof edges.

   Rings mark a spaced selection of prominent edges. Hover also works along
   visible verticals without rings. Use **Show all** to find another edge and
   **Focus** to return to the quieter view. Zoom with the wheel for closely
   spaced corners. Drag with the middle button to pan.
3. Repeat across both sides of the view and at different distances. Pick the
   same edge again to replace its mark. **Back** or Backspace drops the last
   pick. Use at least two distinct buildings. Aim for six or more corners on
   four or more buildings. Smaller sets are labelled exploratory.
4. Toggle **Preview** and **Before**. Check unmarked buildings too. The displayed
   median gap in source pixels describes your marks only. XY displacement is
   always zero. Positive yaw turns counterclockwise about world +Z.
5. **Apply** commits a single undoable rotation to this camera. It requires a
   preview, a lower median gap and a stable fit. **Cancel** or Esc discards the
   preview. **Reset alignment** restores the exact rotation recorded before
   applying. Reset first to try another fit. Later manual transform edits block
   reset to protect them.

Only the heading changes. Camera position, height above terrain, tilt, roll,
intrinsics, locks, imported metadata and mesh coordinates remain intact. The
separate `mapillary_heading_alignment` record stores the baseline matrix,
location, before/after quaternions, image ID and yaw. Changing the camera or
mesh invalidates a live preview. The viewport host handles undo and file changes.

## Scope and cost

- Both tools require an upright, unmodified, packed perspective preview with
  known orientation, matching aspect and usable calibration. Mirrored or
  assumed EXIF, manual lens/shift edits and mismatched aspect are unsupported.
  Zero radial coefficients need no resampling. Fisheye and panorama viewing
  are unchanged. A matching aspect alone cannot detect a same-aspect crop or
  an already corrected source. Compare the views before choosing.
- Guided heading requires a computed rotation, an editable quaternion camera
  without parenting, animation, constraints or nonstandard transforms, and
  a mesh with visible vertical edges. It approximates building identity by
  connected mesh component. Separate parts of one building can count as
  several components. Choose physically independent landmarks. Only the chosen
  mesh participates in occlusion tests. Visibility is sampled at 24 positions
  along each edge. Hidden runs split the guide into separate segments. Very
  narrow occlusions and short visible slivers can be missed. Trees, vehicles
  and other objects outside that mesh can still hide a corner in the photo.
  Preparation builds a visibility tree
  synchronously, so very large meshes can briefly pause Blender.
- The viewer never fits XY, propagates adjustments to neighboring cameras, or
  snaps automatically to a detected photo edge. Real photographs showed too
  little evidence for these operations. A closer overlay establishes agreement
  with the map. Absolute positional accuracy requires independent control.
- The normal import does no additional photo work. The first corrected view
  uses NumPy in strips and the shared progressive controller. Blender reads
  the source pixels and loads and packs the final PNG on the main thread.
  One 2048 × 1536 Berlin run in Blender 5.3 took 1.33 s of background processing
  over 98 steps, with a 15 ms 95th percentile and a 118 ms longest step.
  The sampled working set rose by about 47 MB. These are measurements on one
  machine. Timer scheduling and undo can increase interactive time and memory.
- Blender saves the original and any referenced derivative. The test copy grew
  from 17.99 to 22.32 MB. Derivatives have no fake user. Switching back may
  leave an unused image available for fast reuse until purge or reload. The
  original remains packed. The key includes a source digest, image ID, color
  space, EXIF, dimensions, coefficients and mapping version. Files saved before
  this feature use the metadata already present on the camera.

## Geometry

[Perspective](perspective.py) follows the [OpenSfM coordinate conventions](https://opensfm.org/docs/geometry.html)
and [MapillaryJS perspective model](https://github.com/mapillary/mapillary-js/blob/main/src/geometry/camera/PerspectiveCamera.ts).
For a forward camera ray use X right, Y down, Z forward. Convert Blender's
local axes once. Pixel centers start at the top left.

```text
x = X/Z, y = Y/Z, r² = x² + y²
F = focal × max(width, height)
d = 1 + k1 r² + k2 r⁴
u = (width  − 1)/2 + F x d
v = (height − 1)/2 + F y d
```

[Rectification](rectification.py) maps every output pinhole ray **forward**
into the source and samples bilinearly. The existing loader handles JPEG
orientation once. The imported pose already includes capture orientation. The
inverse for picking uses bisection on the increasing radial branch, ending at
the first positive stationary radius. Invalid samples are transparent.

[Alignment](alignment.py) converts marked rays to scene XY bearings. The bearing
to a vertical wall intersection is independent of wall and camera height.
The signed pixel error is predicted X minus observed X at the marked row.
Intersecting the projected vertical with that row gives a polynomial of degree
at most five. Only a unique forward intersection on the valid branch counts.
The guide samples the finite edges to draw them and uses the infinite vertical
to score each match.

The fit uses iteratively reweighted least squares, a 0.35° Huber threshold,
confidence weights and equal base mass per building. The zero-centered prior
is 4° and, in the offline translation experiment, 6 m. Fits at bounds (8°,
12 m per axis), with scaled condition number above 50, or without convergence
are rejected. [The guide](heading.py) blocks unstable changes when omitting
one building shifts yaw by over 1°. With only two groups it checks each group's
median bearing residual against 1°.

## Berlin evaluation

The 10 December 2026 benchmark used 11 upright perspective previews. One
obstructed view had no reliable controls. The remaining 10 contained 57
corner observations on 12 building groups. The 37 repeat readings gave a
provisional 90th percentile horizontal difference of 2 px. They are same-image
visual estimates, with no independent surveyed ground truth.

On all 57 observations the building-weighted horizontal median at a 2048 px
long side went from **20.5 to 15.0 px** with radial optics. The 90th percentile
went from **197.3 to 88.3 px**. All six independent lamp edges in three frames
from the same sequence became straighter. Some other photos regressed, so
the original view remains the default.

For the saved camera `3936857016421517`, the median went from **55.2 to 37.8
px**. The remaining median was about 86 px on the left tower and 5 px on
the right. These buildings disagree on heading. Use the lens correction alone.

Only `4097830626906446` met the exploratory heading criterion on held-out
buildings in the full source image. Its median went from 14.9 to 10.7 px.
Four of its 16 marks lie outside the rectified frame. On the common subset the
change was 13.9 to 12.2 px, below the 2 px noise estimate. Guided adjustment
therefore requires visual review. No XY estimate had complete validation.
Automatic matching proposed just two of 57 annotated corners and one was
wrong. A shared sequence correction lacked enough overlap and independent
validation frames. No default change is justified by this single area.

## Reproducing the checks

From the repository root use a Python with NumPy. Pillow is needed for the
plots, lamp and automatic-matching probes. Blender supplies its own NumPy.
Keep generated data outside the checkout. The local benchmark folder is
`C:\dev\workspace\artifacts\mapillary_import\alignment`.

```powershell
$folder = 'C:\dev\workspace\artifacts\mapillary_import\alignment'
$scene = 'C:\tmp\bldg2_berlin_karl_marx_allee.blend'
$blender = 'C:\Program Files\Blender Foundation\Blender 5.3\blender.exe'
python -B -m unittest discover -s tests -p 'test_mapillary*.py'
& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python tests/export_mapillary_alignment.py -- --scene $scene --artifacts $folder
python -B tests/benchmark_mapillary_alignment.py --artifacts $folder --plots
python -B tests/check_mapillary_straightness.py --artifacts $folder
python -B tests/benchmark_mapillary_suggestions.py --artifacts $folder
& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python tests/check_mapillary_alignment.py -- --scene $scene --artifacts "$folder\blender"
& $blender --factory-startup --disable-autoexec --offline-mode --enable-event-simulate --python-exit-code 1 "$folder\blender\baseline.blend" --python tests/check_mapillary_alignment_ui.py -- --artifacts $folder
```

The export reuses packed or previously exported images. Add `--live` after
the export script's `--` to fetch missing previews using the normal photo
loader and a configured development token. The optional `--token-file` accepts
a file path. Credentials and signed URLs never belong in the fixture.

The frozen manual input `observations.json` sits next to `geometry.json`.
Each image ID maps to size, capture date, exclusions and marks. Each mark has
a mesh vertex index, footprint XY, building and corner IDs, source pixel
pairs, confidence and optional repeated horizontal readings. These depend on
the specific scene and photos. Re-mark changed geometry or images. Results
include signed errors by row, coverage, omissions, fit rejection reasons,
rotation in radians and XY in metres. The UI script uses a disposable window,
reads the local previews and writes its verdict to `ui/ui.json`.
