# Lens correction for perspective photos

Start with the lens. Select an imported perspective camera in Object Mode and
choose **View Mapillary photo**. Use **Photo opacity** to see the mesh. Compare
**Original** and **Lens corrected** on the same vertical corners, especially
near the sides of the image. Both views use the same Blender camera, lens,
background slot and scene opacity. The first correction takes a moment and can
be cancelled. Original is the default for new views. A camera already showing a
compatible corrected image keeps it when reopened.

The switch follows the photo displayed in that 3D View. In Object Mode you can
select a building, another camera, or nothing and keep comparing the same
photo. Changing the selection during correction is safe. Switching the view
to a different photo stops the pending correction. **View Mapillary photo**
still opens the selected camera.

**Lens corrected** resamples the packed preview. A fixed camera frame can crop
the outside of the original or leave transparent margins. A coverage percentage
describes valid pixels in the output frame. Even a fully filled frame can omit
parts of the source. Return to **Original** to see the full photo. The operation
does not move the camera, edit the source photo or modify any building.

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

## Optical checks

Run the unit tests with NumPy. The optional straightness check uses Pillow and
three local Berlin JPEG previews named by the image IDs in the test. Both
sides of each lamp shaft became straighter after correction in this sample.
The Blender background test uses a copy of the Berlin scene. The UI test
also reads the local preview 4097830626906446.jpg.

```powershell
$folder = 'C:\dev\workspace\artifacts\mapillary_import\alignment'
$scene = 'C:\tmp\bldg2_berlin_karl_marx_allee.blend'
$blender = 'C:\Program Files\Blender Foundation\Blender 5.3\blender.exe'
python -B -m unittest discover -s tests -p 'test_mapillary*.py'
python -B tests/check_mapillary_straightness.py --artifacts $folder
& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python tests/check_mapillary_lens.py -- --scene $scene --artifacts "$folder\blender"
& $blender --factory-startup --disable-autoexec --offline-mode --enable-event-simulate --python-exit-code 1 "$folder\blender\baseline.blend" --python tests/check_mapillary_lens_ui.py -- --artifacts $folder
```
