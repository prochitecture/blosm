# Map overlay and news validation

The reference was `mapillary` at `f30f28dc685f3ec6852e47f979a932c3313039fb`.
The [proposal](../docs/MAP_OVERLAY_AND_NEWS_PROPOSAL.md) lists the acceptance
criteria. The [guide](README.md) covers controls, privacy and provider APIs.
Run names below refer to local evidence under
`C:/dev/workspace/artifacts/map_news_01a2acde/`.

## Mapillary coverage on OSM

This addition started at `0e248dc7`. Its evidence is under
`C:/dev/workspace/artifacts/mapillary_import/map_coverage/`.

- The local `--coverage` scenario passed eight checks on Blender 5.3.0
  (`coverage1`) and 4.5.9 LTS (`coverage45b`) on Windows with OpenGL.
  It exercises the layers menu, loading indicator, rendered tracks, both
  credits, toggling without extra raster requests, removal on switching
  to Google, and retained tile bytes. Vulkan was not tested.
- The grouped layers menu and camera symbols passed 13 checks on both
  5.3.0 (`symbols53`) and 4.5.9 LTS (`symbols45`). The test clicks the
  section headings, verifies simultaneous radio and checkbox states and
  compares framebuffer samples for position dots, east and north sectors,
  and a panorama ring. `symbols_layout` passed all 361 layout checks.
  `symbols_live` shows live Berlin vectors over a synthetic raster at
  zooms 19 and 18, including the menu with Mapillary coverage enabled.
- The zoom cutoff passed 15 Blender 5.3 checks (`zoom_cutoff53b`).
  The Berlin run (`zoom_cutoff_berlin`) showed tracks at zooms 17 and 18
  and individual cameras only at 18. Both views retained the full z14
  tile for import. Unit tests also verify that zooms 14–17 skip indexing
  the image layer and that repeated zoom changes reuse the cached bytes.
- The minimum zoom check (`city_minimum53`) passed 28 Blender 5.3 checks
  with local fixtures. Toggling coverage at zoom 11 sent no requests.
  Sequence lines resumed automatically at zoom 12. Unit tests verify that
  zooms 0–11 skip requests and cache lookups, discard pending work and
  ignore late replies.
- Zoom 18 uses plain dots for all camera types. The local coverage test passed
  21 checks on Blender 5.3 (`green_dots53`) and 4.5 (`green_dots45`), including
  pixel comparisons for dots at 18 and sectors and rings at 19. The live
  Berlin check (`green_dots_berlin`) confirmed that zooming from 19 to 18
  and back reused the same marker geometry over the local raster fixture.
- `layouts2` passed 361 layout, input and provider checks at 1450 × 900 on
  Blender 5.3. `editions` loaded Base and Pro using augmented test inventories.
  Production build inventories must include the new modules and logo.
  `import2` passed 52 Blender checks, including a 1,000-camera scale case
  and matching 96-camera results with and without a cached tile. The warm
  path issued only the three Graph requests.
- The live checks used Mapillary's computed tiles with a local synthetic
  raster backdrop. The Berlin cell 14/8803/5373 held 165,898 image points
  and 12,018,499 bytes after decompression. Two Blender 5.3 runs at zoom 19
  during development (`live3`, `live4`) showed initial lines at 3.8 and
  7.8 seconds and markers at 7.3 and 14.1 seconds. Finishing the sampled
  layer took about 14 and 28 seconds. The 95th percentile of map preparation
  callbacks was 5.2 and 7.9 ms respectively. These times depend on network
  and host load. Several dense cells can take much longer. The callback
  timings exclude drawing and are not frame times.

## Live area selection

The [Blender interaction tests](../tests/check_map.py) passed 42 checks each
on 5.3.0 and 4.5.9 LTS (`area_final53` and `area_final45`). They cover edits
to all four fields, automatic fitting, dragging and resizing, confirmation,
restoring the opening values, Undo, and changing scenes. Import captured the
latest bounds after closing the area picker. Point selection stayed independent.

In a separate Blender 5.3 run (`area_import_final`), simulated input changed
the western edge of the Andorra selection from 1.514° to 1.516° in the
sidebar and clicked Import. The local PBF import produced 537 building faces
with its origin at the center of the edited bounds.

The 5.3 offline layout run (`area_layouts53`) checked the footer and gestures
at four interface scales. After Fit, all eight handles were clear of the
controls, including the offline Retry button.

## Remembered area map

Blender 5.3 passed 28 checks in the local coverage run (`remember53`).
The test enabled coverage, switched to Google Roadmap and back, checked
the restored tracks, cancelled and reopened the picker. It also checked
that explicitly disabling the layer survives map switches and reopening.
The overlay file contained only the requested ID or the off marker.

The local save and restore scenarios also exercise remembering a suspended
overlay across two Blender processes. They start the second process on
Google Hybrid, verify that coverage stays suspended there and check that
it returns on OpenStreetMap. Temporary token loss and point selection
leave the saved preference intact.

Run [check_map.py](../tests/check_map.py) with `--local --choice save` and
then `--local --choice restore` in two factory-startup processes using the
same isolated Blender profile and different artifact directories. The two
Blender 5.3 runs (`map_choice_save_final53` and `map_choice_restore_final53`)
passed 21 checks with local fixtures. They verified that Cancel restored
the original coordinates, Hybrid reopened in both processes, and failed
requests, missing providers and a missing key left the saved choice intact.
They also covered explicit OpenStreetMap selection, point mode, a caller's
source override and session-only recovery when the configuration was read-only.

The same 21 checks passed with a shared Blosm data directory in
`storage_save53` and `storage_restore53`. [Storage tests](../tests/test_map_storage.py)
cover migration, switching directories, invalid files, and fallback when a
directory, file or atomic replacement is unavailable.

## Docked news width

The same `--local --choice save` and `--local --choice restore` runs exercise
the divider in two Blender processes. The save test drags the scrollbar
across the divider, checks both width limits and cancels a drag with Esc.
It then saves a 251-pixel column and verifies the map center, zoom and
selection. At 681 logical pixels of available width, the column temporarily
shrinks to 241 to leave 440 for the map. The restore test checks the saved
width and sends two clicks through Blender's modal operator to restore
automatic sizing.

The Blender 5.3 layout run (`width_layouts53`) passed 361 checks at five
interface scales, including the compact popup without a divider. The
offline run (`width_gestures53`) passed 108 area and point picker checks.

## Google 2D area maps

The [protocol tests](../tests/test_map_google.py) inspect session creation
for all three styles, encoded URLs, token renewal, viewport metadata,
missing attribution, zoom limits, cancellation, offline access and denial.
The standalone suite passed 215 tests (`google_full.log`).

The [Blender test](../tests/check_map.py) uses `--local --layouts` with
synthetic tiles and local session and copyright responses. It opens the
menu by pointer, selects each style, checks credit placement and zoom
transitions, inspects SQLite for unwanted entries, and removes the key to
verify that OSM and place search return with the same selection.
Blender 5.3.0 and 4.5.9 passed 64 checks each (`google_final53` and
`google_verified45`). The 5.3 offline run passed 22 checks
(`google_verified_area`).
The captures `map_menu.png` and `roadmap_fixture.png` show the interface
with test imagery. These checks do not contact Google, verify a real key,
or establish project eligibility.

### Delayed Google zoom

At `f82f7d5f`, the zoom-in and zoom-out regression tests both lost all
coverage when animation finished before the new tiles arrived. They now
check the outgoing image during the wait and during partial fades, plus
its release after the replacements reach full opacity.

The Blender scenario holds back tile preparation until the animation
ends for Roadmap, Satellite and Hybrid. It checks nine points inside the
previously covered area, then resumes loading and verifies cleanup.
Blender 5.3.0 and 4.5.9 each passed 71 checks (`blink53`, `blink45`).
See `google_waiting.png` in each run for the delayed Roadmap frame.

### Session GPU cache

The [Google tests](../tests/test_map_google.py) use fake responses to check
freshness, validators, replacement images, 304 replies, changed coverage,
failed revalidation and session cleanup. They pan across 192 distinct cells,
revisit the first cell and load a 193rd. The second texture is evicted before
upload, keeping live RGBA8 textures within 48 MiB. A separate regression
replaces the key with a tile waiting for upload at identical coordinates.
The standalone suite passed 227 tests (`gpu_full.log`).

The initial [Blender scenario](../tests/check_map.py) injected cache headers
on local tiles. After a reverse zoom in each style and a return pan on
Roadmap, it checked that the original GPU references were live and that the
only new request was for viewport attribution. It also checked cleanup
after removing the key, opening without tile reuse and exclusion from SQLite.
Blender 5.3.0 and 4.5.9 each passed 81 checks (`gpu_final53` and
`gpu_final45`). The 5.3 offline run passed 22 checks (`gpu_area53`).
These runs used no real API key or Google traffic.

### Session viewport metadata

The [protocol tests](../tests/test_map_google.py) reproduce two delays at
`1de310fa`. A fast pan back waited for an unrelated viewport request.
Returning after a completed pan required another request even if the
original metadata and GPU texture were both fresh.

The picker now handles the first case using the current attribution.
For the second, the table shows **viewport requests on return** for an
identical grid with an eligible GPU texture. Tests also check the restored
copyright and coverage, different bounds, late replies, both cache limits
and cleanup on retry, session renewal, offline mode, style or key change
and close. The [transport test](../tests/test_map_downloads.py) checks
that a repeated HTTP header cannot hide a later caching restriction.

| Synthetic viewport response | GPU only | GPU and viewport |
| --- | ---: | ---: |
| Fresh, private, explicit lifetime | 1 | 0 |
| Expired, absent lifetime, `no-store`, `no-cache` or unsupported `Vary` | 1 | 1 |

The standalone suite passed 232 tests (`viewport_meta_full.log`).
The [Blender test](../tests/check_map.py) supplies separate synthetic
cache headers for imagery and viewport data. The initial runs checked
reverse zoom on all three styles, return pan on Roadmap and the former
GPU-only and uncached choices. These are local results. Actual response headers and project
permission determine whether viewport reuse is available.
Blender 5.3.0 and 4.5.9 passed 86 checks each (`viewport_final53` and
`viewport_final45`). The 5.3 offline run passed 22 checks
(`viewport_offline53`).

### Direct Google map selection

The [Blender test](../tests/check_map.py) now checks that a single click
on each Google style closes the menu and selects the requested map.
Session GPU and viewport caching apply automatically, including after a
key change. With fresh synthetic responses, reverse zooms on all three
styles and a return pan on Roadmap made no additional requests.

Blender 5.3.0 and 4.5.9 passed 86 checks each (`direct_google53` and
`direct_google45`). The standalone suite passed 232 tests
(`direct_google_full.log`).

## Results by stage

The original theme and panorama checks passed before changes
(`baseline_theme`, `baseline_panorama`). The initial implementation passed
197 tests (`complete.log`).

| Stage | Checks and observations |
| --- | --- |
| 1. Controls | The mock surface exercised committed Unicode text, injected clipboard input, selection, editing shortcuts, keyboard traversal, drag capture and nested Esc. The original theme, photo and panorama tests passed. See `stage1_keys`, `controls_45`, `stage1_photos`, `stage1_panorama` and `final_theme`. |
| 2. Map and downloads | [Map tests](../tests/test_map.py) cover projection limits, exact tile boundaries, offsets, pointer zoom, cache reuse, source replacement, delayed replies and queue priority. [Transport tests](../tests/test_map_downloads.py) exercise admission before helper startup, preemption, failure cleanup, response headers, 304, redirects and 429. Existing progressive transport and download resilience suites passed. |
| 3. Area | `stage3` and `review_area` exercise all five extent callers, file filtering, invalid bounds, edits made outside the map, sidebar reflow, private changes, Apply and scene switching. One Blender undo restored all four fields. The camera, cursor, selection, collection and scene origin were unchanged. Drag, resize, redraw and domain errors also have standalone coverage. |
| 4. Search | `stage4`, `stage4_controls` and [search tests](../tests/test_map_search.py) cover local coordinates, Unicode, bounding box order, explicit submission, repeat queries, throttling, provider replacement, missing credentials and cancellation. The mock provider alone uses delayed suggestions. A loopback result centered the map and preserved the draft. |
| 5. News | `stage5c`, the layout runs and [news tests](../tests/test_map_news.py) cover the sample feed, disabled channels, offline behavior, dates, dismissal, version severity, compatibility, malformed content, missing cache, conditional refresh and failure recovery. Scrolling stayed in the news panel. Only a deliberate click activated the test link handler. |
| 6. Point selection | `stage6`, `area45`, `review_area` and [point tests](../tests/test_map_point.py) cover pan versus click, miss, retry, superseded replies, cancellation and reuse of resolved metadata. A fake consumer saw the old surface closed before opening a new one, received one point and left the extent unchanged. |
| 7. Release | Blender registration passed 44 checks in `activation_final`. Progressive import passed 16 background and 14 UI checks in `progressive` and `progressive_ui`. The imagery regression passed 94 checks in `final_imagery`, using fixtures for external provider calls. Both candidate edition inventories passed activation in `review_inventory`. |

A separate read of the [live feed](https://prochitecture.com/blosm/news/v1/feed.json)
through the download helper returned HTTP 200, 191,956 bytes and release 2.9.0.
The server sent a one-year cache lifetime. Revalidation with the ETag returned
304 with zero body bytes. The daily revalidation directive applies to the feed
only. Automated map and search checks used synthetic tiles and recorded or
synthetic responses. No load or automated navigation reached the public OSM
or Nominatim services.

## Fixed measurement footer

The follow-up suite passed 198 standalone tests (`footer_verified.log`).
Blender 4.5.9 and 5.2.5 passed 34 checks each (`footer45_final` and
`footer52_final`). Across all four layouts, pointer gestures on the readout
left the bounds and zoom untouched. Dragging into the footer stopped the
drawn edge above it. Esc restored the previous bounds. The popup stayed
clear of the footer. The hidden test window occasionally returned a blank
desktop capture. These checks read the drawn viewport directly and reject
blank captures.

See `drag.png` for a drag at the lower edge. Large changes in UI scale
preserve the center and zoom, which can put part of the selection beyond
the canvas. See `fit.png` for the same high-DPI view after **Fit** brings
the handles back into the available space.

## Smooth zoom and tile loading

The follow-up started from `mapillary` at `12b14032`. The standalone suite
passed 207 tests (`motion_full.log`). The [motion tests](../tests/test_map_motion.py)
exercise pointer anchoring through reversals, moving the anchor during a pan,
adjacent tile edges, delayed and partial replies, reusing parent and child
tiles, eviction during a fade and switching sources. A no-store response
cannot supply a fallback after leaving the visible grid.

The Blender layout scenario uses the actual viewport timer. It withholds
new tile preparation until after a wheel zoom, samples the center and edges
for coverage, then resumes delivery. It checks partial opacity, requests
during an uninterrupted pan, a cached reverse zoom, an unchanged draft,
idle cleanup and a burst of 30 alternating zoom steps without extra requests.
The offline area and point scenario passed 22 checks in `motion_area`,
including one-step undo.

| Blender (OpenGL) | Run | Passed | Intermediate zoom frames | Max animation update (ms) | Max preparation tick (ms) |
| --- | --- | ---: | ---: | ---: | ---: |
| 4.5.9 LTS | `motion_check45` | 42 | 9 | 0.37 | 22.55 |
| 5.2.5 LTS | `motion_check52` | 42 | 10 | 0.82 | 54.63 |

Both runs measured less than 0.001 logical pixel of anchor drift and two
new tile requests during the drag. The animation timing covers projection
and draw list updates only. Preparation can still stall a frame, particularly
while the helper is active. The separate `waiting.png` and `loaded.png`
captures show the same projection before and after the synthetic tiles arrive.
The capture reads the viewport's packed display bytes directly to avoid
incorrect colors and striping seen with float image conversion in Blender 4.5.

## Map tile colors

The [map test](../tests/check_map.py) with `--layouts --local` compares five
colors in a synthetic PNG with unobscured pixels in the wide viewport after
the tiles finish fading in. The `tile_rgb` field in `map.json` records each
source and viewport pair. The test allows one byte value of rounding per channel.

Before the fix, Blender 5.2 displayed RGB (168, 206, 227) as (212, 232, 242)
in `color_before52`. With the shader correction, all five colors matched
exactly on Blender 4.5.9 and 5.2.5 using OpenGL. Both `color_fixed45` and
`color_fixed52` passed all 43 map checks.

## Navigation latency

Run [check_map.py](../tests/check_map.py) with `--local --latency` in a fresh
artifact directory. After the initial view settles, the test pans three times
by 256 logical pixels and zooms in twice. It then reopens the map and repeats
the route from disk. The loopback server supplies a synthetic PNG. The test
records the first draw with positive opacity for a new tile (`first_ms`) and
the first draw with every new tile fully opaque (`full_ms`). Both start at
input dispatch. These timings exclude the initial map load and monitor scanout.

The baseline at `28fdf18b` started a new helper after each settled gesture.
During the three pans, completing its local handshake took 1.53–1.74 s on
Blender 5.2.5. The updated map reuses the process between gestures, starts
loading during zoom and can upload the first reply in the same update.
The [download tests](../tests/test_map_downloads.py) exercise admission
between batches, idle expiry and switching offline. The [motion tests](../tests/test_map_motion.py)
cover stale replies on retargeting and center-first uploads.

Median times in milliseconds for previously uncached tiles on Windows
with Intel UHD Graphics and OpenGL, using `nav_base45`, `nav_final45`,
`nav_base52` and `nav_final52`.

| Blender | Gesture | First before | First after | Full before | Full after |
| --- | --- | ---: | ---: | ---: | ---: |
| 4.5.9 | Pan | 1,042 | 487 | 1,271 | 704 |
| 4.5.9 | Zoom | 1,457 | 340 | 2,624 | 859 |
| 5.2.5 | Pan | 1,873 | 78 | 2,095 | 288 |
| 5.2.5 | Zoom | 2,416 | 196 | 3,058 | 601 |

Each route used 29 tile requests and the disk replay used zero. These small
samples isolate local delays. Real requests add network and server latency.
In the final 4.5 run, pan uploads finished in 59–68 ms, but the first draw
took 334–606 ms. Draw timing varied between runs even with cached data.
The standalone suite passed 210 tests (`nav_full.log`). Both
`nav_final_layout45` and `nav_final_layout52` passed 43 checks, including
zoom reversal, dragging, color fidelity and cleanup on file reload.

## Layout and performance

Tests ran in a 1450 × 900 Blender window on Windows with Intel UHD Graphics
and OpenGL. The layout test changes Blender's UI scale to exercise a column,
a horizontal story, a compact badge and a high-DPI view. See `wide.png`,
`tall.png`, `compact.png` and `hidpi.png` in each layout run. The timing table
below predates the fixed measurement footer.

The times below measure wall time inside the map preparation callback and
the direct zoom handler. Memory is the Windows peak working set of the
**whole Blender process**. It includes the factory scene and UI. These runs
are functional checks on one machine, with variable system load.

| Blender | Run | Checks passed | Tick p95 (ms) | Max tick (ms) | Max zoom (ms) | Peak MiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 4.5.9 LTS | `review45` | 21 | 19.02 | 94.55 | 0.472 | 564.9 |
| 5.0.1 | `review50` | 21 | 18.26 | 30.78 | 0.203 | 578.7 |
| 5.1.2 | `review51` | 21 | 16.96 | 32.56 | 0.258 | 588.1 |
| 5.2.5 LTS | `review52` | 21 | 9.51 | 78.06 | 1.587 | 591.4 |
| 5.2.5 LTS | `timing52` | 21 | 6.07 | 23.81 | 0.172 | 594.4 |
| 5.3.0 | `review53` | 21 | 6.04 | 19.14 | 0.215 | 597.6 |

Each run submitted 14 requests during the first open and explicit search,
then seven during the second open and layout changes. The maximum in flight
was four. The second map retained 19 textures. Thirty alternating zoom steps
created no intermediate requests. Save and reopen left no new images or
objects. Loading closed the session and released the helper.

The framework's 4 ms preparation target is **not consistently met**.
The map limits preparation to one raster per tick. Main-thread image decoding,
upload, cache I/O and helper management can still exceed the target. Older
Blender versions use a temporary image for pixel access. The standalone
suite ran concurrently with parts of `review52` and `review45`. The
`timing52` repeat ran separately. In that run the maximum with a queued tile
ready at entry was 15.40 ms. The timer measures the whole callback, so these
phases cannot isolate individual operations.

The separate offline area and point test on 5.2.5 recorded a 1.11 ms maximum
for ordinary local ticks. The callback that closed the map and opened another
surface took 161.12 ms in `review_area` and 217.96 ms in `area45` on 4.5.9.
These include synchronous setup by the receiving caller.

## Repeating the checks

From the isolated checkout run the standalone suite with Python 3.11 or newer.

```powershell
python -B -m unittest discover -s tests -p "test_*.py"
```

For Blender, use a fresh factory process, a separate user profile and the
workspace artifact root. Set all five Blender user paths for that process
only. The workspace instructions describe isolation. Start from the isolated
checkout named `blosm` and give each run a fresh output folder. Include
`--factory-startup --disable-autoexec --python-exit-code 1` in every run.

| Script | Blender options | Script arguments following `--` |
| --- | --- | --- |
| [Controls](../tests/check_map_controls.py) | `--offline-mode --enable-event-simulate` | `--artifacts DIR` |
| [Area and point](../tests/check_map.py) | `--offline-mode --enable-event-simulate` | `--artifacts DIR` |
| [Layouts and cache](../tests/check_map.py) | `--online-mode --enable-event-simulate -p 40 60 1450 900` | `--artifacts DIR --layouts --local` |
| [Editions](../tests/check_map_editions.py) | `--offline-mode --background` | `--artifacts DIR --profiles PATH_TO_BLOSM_BUILD_PROFILES` |

The layout test uses Python's loopback HTTP fixture and directs all three
adapters to it. Verify the JSON report's `status` as well as the process exit.
The test saves and reopens its own copy. A first Blender 4.5 check attempted to
quit in the old window override on reload. The corrected test exits the override
before loading and schedules shutdown with a fresh context. Blender 4.5 can
discard the unused Viewer Node on load, so the test checks for any *new* images
after reload and checks the exact image count before saving.

## Distribution and coverage limits

- Direct public Nominatim search is the requested interim setting. The
  [service policy](https://operations.osmfoundation.org/policies/nominatim/)
  applies one request per second to the application as a whole. A process-local
  limiter cannot coordinate multiple installations. The endpoint is editable.
  No proxy or other server component is included in Blosm.
- The separate build repository's common inventory omits modules from the
  Mapillary reference as well as the map additions. `review_inventory/editions.json`
  lists the 71 additions and `review_inventory/common.toml` is the tested candidate.
  Base and Pro both resolved 2.9.0 from the manifest, reported the expected edition
  and registered the map operator. The external builder is unchanged. Its path
  list needs updating before creating a release archive.
- Google-specific map, coverage and search integrations remain disabled pending
  permission for the intended pairing. No live Google request was needed.
- The driver fell back to OpenGL for a Vulkan launch. Vulkan and other GPU
  backends remain unverified. Unicode tests used committed input events and a
  test clipboard. Native OS input method composition remains unverified.
