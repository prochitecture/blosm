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

## Restoring cameras from older files

Previously adjusted cameras keep their saved rotation. Select the camera and
open its Mapillary photo. **Reset alignment** appears only for cameras with
a saved correction. It restores the original rotation and supports Undo.
Blosm refuses to overwrite subsequent manual transform edits.

## Scope and cost

- Lens correction requires an upright, unmodified, packed perspective preview with
  known orientation, matching aspect and usable calibration. Mirrored or
  assumed EXIF, manual lens/shift edits and mismatched aspect are unsupported.
  Zero radial coefficients need no resampling. Fisheye and panorama viewing
  are unchanged. A matching aspect alone cannot detect a same-aspect crop or
  an already corrected source. Compare the views before choosing.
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

The [offline benchmark](../tests/mapillary_fit.py) converts marked rays to scene XY bearings. The bearing
to a vertical wall intersection is independent of wall and camera height.
The signed pixel error is predicted X minus observed X at the marked row.
Intersecting the projected vertical with that row gives a polynomial of degree
at most five. Only a unique forward intersection on the valid branch counts.

The fit uses iteratively reweighted least squares, a 0.35° Huber threshold,
confidence weights and equal base mass per building. The zero-centered prior
is 4° and, in the offline translation experiment, 6 m. Fits at bounds (8°,
12 m per axis), with scaled condition number above 50, or without convergence
are rejected. These fits run only in the benchmark.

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
change was 13.9 to 12.2 px, below the 2 px noise estimate. Across 48 corners with complete held-out
results, adding yaw increased the median from 15.2 to 17.4 px. Blosm no
longer offers heading adjustment. No XY estimate had complete validation.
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
