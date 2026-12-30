# Native viewport API, version 1

The shared session, drawing, controls and transitions are implemented. The first
production consumer is the [Mapillary viewer](../mapillary/panorama.py).
The [native map](../map_overlay/README.md) shares this host, including focus and dismissal.
See the [framework proposal](../docs/VIEWPORT_FRAMEWORK_PROPOSAL.md) for that plan.

## Entry points and ownership

```python
from blosm import viewport
from blosm.viewport.example import Example

session = viewport.open(context, Example())
session.invalidate()  # schedule a redraw of the owner only
session.request_close()  # idempotent
```

In an installed extension, use relative package imports rather than assuming
`blosm` is its top-level package. `viewport.current()` returns the active session
or `None`. There is one interactive session across the addon; opening another
replaces the previous one. The registry is the only place enforcing that limit.

Surfaces can call `session.hide_view_controls()` during attachment to hide
navigation gizmos, text, statistics and the left toolbar in the owning view.
The session records the original settings once, restores them for file saves
and reapplies them on exit, including failed startup and Undo.

Call from the target 3D View, including its sidebar. The host resolves that
area's WINDOW region and never chooses another editor. Background Blender,
quad view and non-3D contexts are rejected. No network or scene transaction is
required by a surface.

Subclass `viewport.session.Surface`. Its default hooks are no-ops:

| Hook | Contract |
| --- | --- |
| `attach(session)` | Main-thread setup, capabilities validation and bounded preparation; call `super().attach(session)` |
| `layout(frame)` | Allocate logical rectangles; called when available size or UI scale changes |
| `handle(event)` | Return `ui.HANDLED` or `ui.PASS_THROUGH`; never block on IO |
| `tick(budget_seconds)` | Bounded preparation; return next polling interval, normally 50–250 ms; default 200 ms |
| `animate(elapsed_seconds)` | Optional per-frame main-thread update while `animating` is true; elapsed wall time is capped at 100 ms |
| `draw(frame, painter)` | Draw prepared resources; no decoding, network, IDs or undo writes |
| `cancel_gesture()` | Release canvas/widget capture on resizing or focus loss |
| `pointer_leave()` | Clear hover hints when the pointer moves into another editor, sidebar or header without capture |
| `escape()` | Return `ui.HANDLED` to dismiss nested UI first. Otherwise Esc closes the session. Set `escape_inside_only=True` to leave Esc in the sidebar with Blender |
| `detach(reason)` | Release owned resources; called once, including failed partial attachment |

Set `requires_object_mode=True` for an adapter that depends on Object Mode.
Such a session rejects entry in another mode and closes when its owner's actual
context mode changes, including mode changes made by menus and Python operators.
Expose `capturing` when a canvas/widget drag owns input outside its rectangle.
Temporary view state and feature-specific target validation belong to the
adapter. Public `session.context()` provides a fresh validated owner override;
do not retain a `bpy.context` object between callbacks.

The host binds window, screen, area, space, region, scene and view layer. It closes
on owner replacement, editor/scene/layer change, undo/redo, file loading and addon
disable. Esc closes the session; it does not stop an unrelated import. An adapter
exception is reported once and closes its surface. Provider exceptions must be
sanitized before they are raised into this layer.

Closed modal instances finish on the next input event; graphics, assets, loading
subscriptions and the registry are cleaned immediately. The lightweight global
lifecycle timer stops at its next tick. No perpetual redraw is performed at idle.

While a finite batch of CPU work is available, expose `preparing=True` and
return a delay as short as 10 ms from `tick`. The time budget per call is
unchanged. Clear the flag when the batch completes. Network waits and idle
views should use the normal cadence. Mapillary uses this for indexing visible
cameras; no separate thread or animation loop is needed.

For transient animation, expose `animating=True` while frames are needed and
call `session.request_animation()` once when beginning it (for example from a
wheel event). The existing session timer aims for 60 Hz until the flag becomes
false. Ordinary `tick()` polling retains its own cadence and bounded-work budget.
Do scene/viewport updates in `animate()`, never in the draw callback. Teardown
stops frame callbacks; explicit close keeps the adapter's currently displayed
state. See `PanoramaControls` and its easing in [navigation.py](navigation.py).

## Layout, controls and composition

`Frame.region` is the full WINDOW rectangle. `Frame.available` excludes overlapping
sidebars, tool shelves and headers. All UI coordinates are logical pixels with a
bottom-left origin; `frame.scale` converts them to physical pixels. The host
normalizes mouse coordinates and increments `frame.revision` on layout changes.

`ui.Container` owns ordered children, clips drawing/hit testing and disposes its
children. Later children draw above and receive hits before earlier children.
`ui.Router` supplies pointer capture, hover, keyboard focus and Tab navigation.
Buttons support Enter/Space. Set `primary=True` on a button to use the
theme's selected tool color for the main action. Sliders support arrows. A resize cancels an active
gesture at its last value. Use a surface's own geometry for domain interactions;
the router does not know about maps or cameras.

`Button`, `Slider`, `Rect`, `InputEvent` and `shell_layout` are Blender-independent
and tested with ordinary Python. Layout is deliberately small: assign rectangles
in `layout()`, show/hide optional children at meaningful widths, and use nested
containers where useful. The optional [single-line editor and choices](fields.py)
use the router's focus and capture. Supply clipboard access, font measurement,
change, submit and navigation callbacks. `InputEvent.text` carries committed
Blender Unicode input, and `oskey` covers platform edit shortcuts. Both new
fields are trailing and optional. [Scroll and lines](cards.py) provide
clipped lists with drag thresholds and measured text wrapping. Omit
`limit` to wrap all text or supply a line count to truncate with an ellipsis.

### Themed controls

The shared [painter](draw.py) and [theme adapter](theme.py) style all surfaces.
They draw custom GPU controls inside the viewport. Blender still owns the
sidebar and other native UI. No theme installation or preference changes
are required. The painter reads the active theme and widget font size on
each draw, so changing a preset or editing its colors updates an open viewer.
Keep geometry and input in logical pixels. The painter scales text, icons,
corner radii and strokes and snaps adjacent control edges to device pixels.

Use `Button` and `Slider` for interactive widgets. Add them to a `Container`,
assign their rectangles during layout and route events through its `Router`.
The router distinguishes normal, hover, pressed and disabled states. Keyboard
focus uses the hover style. A disabled button cannot receive a click or focus.
Sliders use a normalized value from 0 to 1 with a centered percentage.
See [example.py](example.py) for the full input, drawing and teardown cycle.

For custom surfaces and composite controls, use these methods inside `draw`:

* `painter.panel(rect, corners=(1,1,1,1))` draws a slightly translucent backing
  for controls and captions. Use `corners=(0,0,1,1)` to square the lower corners
  of a panel along the bottom edge. `painter.tooltip(rect, text)` uses Blender's
  tooltip colors.
* `painter.label(rect, text, small=False, center=True, icon=None)` centers
  vertically and truncates long text. A leading icon gives way to the label
  when the pair will not fit. Supported icons are `EXTERNAL`, `CLOSE`, `LEFT`,
  `RIGHT`, `UP`, `DOWN`, `CHECK`, `SEARCH`, `NEWS`, `LAYERS` and `MOVE`. An empty label centers the icon alone.
* `painter.button(rect, label, state, icon=..., corners=...)` and
  `painter.slider(rect, label, value, state)` paint a widget. A custom widget
  can use `router.state(self)` for the state and implement its own hit shape.
  Use `circle=True` with square bounds for a circular button.
* `painter.rounded_rect(rect, color, radius, outline=None, corners=(1,1,1,1))`
  uses a logical radius and display RGBA colors. Corner flags run from bottom
  left counterclockwise. For connected buttons, pass `corners=(1,0,0,1)`
  on the left and `corners=(0,1,1,0)` on the right. The same flags are
  available on `Button` and `TextField`. Use `corners=(0,0,0,0)` for a middle
  segment. Optional `fill` and `fraction` share the shape's
  outline, clipping and antialiasing.

`painter.theme` contains plain values for this draw, including button and
numeric-slider styles by state, panel and tooltip styles. Button and slider
colors, selected colors, shading and roundness come from Blender's theme.
Hover and disabled colors are derived from the theme's foreground and
background. The panel combines menu and regular widget colors for contrast
over photographs. The custom widget shaders convert display colors to linear
RGB for the viewport framebuffer. Pass unconverted theme colors to BLF and
the built-in uniform-color shader.

### Camera browsing

[`browse.BrowseControls`](browse.py) combines an optional ordered strip with
independent directional links, an opacity slider, attribution and loading
controls. `set_moves(moves, title, details=None, bearings=None, hints=None, *, turn_in_place=None)` takes an
action-to-destination mapping, a label and optional hover details keyed by
destination. The strip adapts to the label length. Pass an empty title to
hide it. Optional `hints` maps `counter` and action names to full tooltip
text, overriding the generic movement descriptions. Use
`previous`/`next` for ordered steps and `forward`/`back`/`left`/`right` for
spatial steps. For a change of heading, supply `turn_left`, `turn_right`
or `turn_around` destinations. A curved side arrow occupies the same slot
as its straight counterpart. Left/Right activate the turn when present.
The U-turn has its own rear-left slot. For a 360° surface, pass a zero-argument
`turn_in_place` callback instead of a `turn_around` destination. This control
is available even when the movement mapping is empty.
Omit unavailable actions. The move callback receives the
opaque destination. Pass `None` for the opacity callbacks to omit the slider
on surfaces that must stay opaque. The component never looks up a Blender object, projects
a geographic coordinate or downloads an image. The consumer handles source
eligibility, attribution content and any provider-specific controls.

Call `session.painter.prepare_browse_controls()` on attachment. The round
**×** button follows the upper-right corner of the available area. Its
pointer target matches the visible disc. At either end of a sequence, the
unavailable direction is dimmed to keep the counter centered. The lower-left
strip appears only when there is an opacity slider. At narrow widths the
source button stacks above it and the secondary caption disappears. The
ground arrows retain their own road projection and highlight. Optional
`bearings` maps spatial action names to radians clockwise from straight
ahead. Missing bearings use their cardinal directions. Pass the image
rectangle in logical region pixels as `layout(..., image=rect)` or omit
it for a full viewport. Call `fit_ground(rect)` before drawing if native
framing can change independently of the region. [ground.py](ground.py)
fits the targets into the visible area and clears the toolbar. Its inverse
projection tests the same discs that the shader highlights. Override
`Widget.contains(x,y)` for a custom hit shape on both press and release.

`ui.ClickDrag(press_event, threshold)` distinguishes click jitter from deliberate
dragging, retaining the press's modifiers and considering coalesced releases.
`move(x,y)` returns a drag delta or `None`; `release(x,y)` returns whether this
was a click. All coordinates/thresholds use logical pixels. Once a gesture drags,
returning to its origin does not turn it into a click. The consumer owns capture
and cancellation. Mapillary uses the mouse drag threshold divided by frame scale.

`session.select_object(x, y, toggle=False)` offers native Object Mode picking at
logical WINDOW-region coordinates. It converts to pixels and applies the owner
context, preserving native visibility/selectability/occlusion and undo behavior.
With `toggle=False`, clicking empty space deselects; `toggle=True` supplies normal
Shift-click behavior. The caller controls the gesture, UI hit testing and feature
target, so selecting an object does not implicitly replace the surface's target.

[example.py](example.py) demonstrates a custom canvas, toolbar, opacity slider
and optional side card that collapses in a narrow viewport. Pass an existing
Blender image to display it instead of the plain canvas. It creates no scene IDs
and makes no requests. Run it from a 3D View context; it is not registered or
displayed automatically by the addon.

## Drawing and borrowed images

`visibility.TemporaryHide(obj, view_layer)` temporarily hides a source object.
Keep the returned lease and call `release()` during surface teardown, including
partial startup failure. It restores the underlying visibility, preserving a
pre-existing hide and avoiding selection changes when another object became
active. Panorama uses it only for its own camera in the owning view layer.

The service keeps recovery records with object pointers in undo snapshots. Undo,
redo and loading clear stale temporary hiding after the live session is closed.
Save handlers suspend the hide and omit its records from a normal `.blend` file,
then resume the live view; the save-failure callback and a one-shot fallback also
resume it. Disabling the addon releases leases and removes the handlers/timer.
The service does not change render visibility or the global viewport-disable flag.

Visibility clients that may affect a leased object should read the underlying
flag through `visibility.hidden_get(obj, layer)`. Before applying a dictionary of
visibility changes, pass it through `visibility.underlying_changes(layer, changes)`.
This updates the lease's baseline while keeping its actual temporary hide in
place. Camera filters use this contract for both ordinary and batched updates.
Call `lease.enforce()` during validation if a surface must keep the object hidden
despite unrelated direct flag changes. No scene scan is performed per frame.

The host creates `draw.Painter` while a graphics context is available. It provides:

* `rect(rect, color)`, `arrow(rect, direction, color)` (up, right, down, left)
  and `text(text, x, y, max_width=..., size=..., center=False)`.
* `image(image_ref, rect, fit='contain', opacity=1)`; `cover` and explicit
  `stretch` are also supported.
* Nested `clip(rect)` and `pixel_clip()` for custom shaders.
* `backdrop(color, rect=None)` paints behind overlapping Blender headers and
  sidebars. The optional rectangle limits the fill within the WINDOW region.
  Keep interactive controls inside `Frame.available`.

`assets.ImageRef(image)` borrows a Blender image/texture and records its dimensions
and alpha convention. Construct it during preparation, not during drawing.
`release()` drops references and never deletes the image, packed data or fake user.
[Raster(data, dimensions)](raster.py) owns a display-encoded RGBA8 texture.
The [image shader](draw.py) decodes its sRGB samples to linear RGB before the
viewport encodes them for display. This preserves the source colors of map
tiles and news thumbnails. The conversion leaves alpha unchanged.
Pass the validated width, height and orientation returned by the image parser.
Prepare it on the main thread and release it on eviction and teardown. Older
Blenders without ImBuf pixel access use a private temporary file and an unshared
image removed before returning. No item survives as a Blender data block.

The painter restores blend/depth/write-mask states. Geometry, fragment-shader
clipping and bounded text are used instead of altering Blender's scissor-enable
bit, whose getter is unavailable in the supported API. A custom shader must use
the current `pixel_clip()` (framebuffer pixel coordinates) to respect containers.
Text is single-line with ellipsis; future multiline/scrolling controls can extend
the UI layer. Color conversion explicitly displays scene-linear image texture
values as sRGB, respecting premultiplied alpha. It does not apply a second scene
view transform to the reference photograph.

## Loading and future services

`session.ticket(key)` returns an `AssetTicket(session_id, generation, key)`.
`session.accepts(ticket)` rejects publication after replacement/close or owner
invalidation. A feature advancing to a new content identity increments its session
generation. Layout revision is separate and does not invalidate unchanged images.

The panorama adapter borrows existing packed photos or runs a finite
`PhotoImport(activate=False, report_result=False)` through the shared import
controller. That task publishes image data without selecting a camera or changing
render settings. The surface polls for completion after the controller releases
its slot/undo checkpoint. It never starts a new task from a finish callback.
Closing cancels only the exact controller owned by the viewer. A queued panorama
does not allocate a second helper while another Blosm task is active.

The host delegates network ownership to [shared downloads](../downloads/README.md).
The map uses one disposable scheduler. Each import Job owns its own transport.

## Native camera framing

Keep one [CameraFraming](framing.py) instance while browsing ordinary photos.
When the layout or image changes, update the region projection and call
`apply(region_3d, frame, border)` with the newly projected camera rectangle
in logical pixels. Preserve the previous native zoom and offset through a
camera switch so the helper can measure any manual adjustments against the
previous layout. Update the projection again after a successful fit.

The helper scales the fitted rectangle by the user's relative zoom and places
its center at the same fractions of the available width and height. It reads
back Blender's applied values to distinguish manual edits from rounding and
temporary zoom limits. A fresh instance starts centered at 100% of fit.
Run this on layout changes outside drawing. Native pan and zoom remain under
Blender's control between changes.

## Panorama-specific behavior

The [imagery framework](../imagery/README.md) owns the spherical shader and
fixed-eye perspective view. Mapillary supplies capture metadata and image
interpretation. Upright
heading/pitch controls clamp pitch to ±89° and reconstruct a roll-free view.
Grabbing uses current FOV and viewport size; wheel/Numpad zoom eases within the
normal 30–90° vertical range and 120° horizontal cap. Resize recalibrates the
native projection and enforces the effective bounds. View leveling is kept
separate from the capture pose used for texture alignment. See
[research and behavior](../mapillary/PanoramaControls.md).
Mapillary photo opacity is a shared, saved scene percentage (initially 30%),
used by flat backgrounds and panoramic overlays. The host has no provider-specific
opacity property; generic surfaces may keep their own values.

Esc or the upper-right **×** retains the final eye position, rotation and FOV in normal
perspective navigation. Click selects Blender objects; Shift-click extends/toggles
selection; drag looks around once the mouse threshold is crossed. Selection keeps
the current photo/capture pose active and remains after exit. Tab/mode-pie bindings
go to Blender. The panorama remains open across mode changes; it leaves left-mouse
input and transforms to native tools outside Object Mode and uses middle-drag for
look. The generic host's optional `requires_object_mode` guard remains available
to other surfaces. The UI router still offers Tab focus navigation to other consumers.
Camera poses, scene camera, render dimensions and cursor are unchanged. Failed
startup can restore the pre-entry view. Lifecycle
teardown never writes a snapshot into the incoming scene or undo state.

The imported camera already includes the basic EXIF rotation. The adapter first
converts its local ray back to raw SfM axes, projects it spherically, and then
rotates UVs into the upright downloaded image. Rotating a 3D bearing is not the
same operation as rotating a 2D equirectangular image. See
[panorama_math.py](../imagery/panorama_math.py), Mapillary's
[SphericalCamera](https://github.com/mapillary/mapillary-js/blob/main/src/geometry/camera/SphericalCamera.ts)
and [Transform](https://github.com/mapillary/mapillary-js/blob/main/src/geo/Transform.ts).
The shader explicitly blends wrapped longitude samples and clamps the poles.

Supported: spherical/equirectangular metadata with a full 2:1 source (or an
upright portrait equivalent), EXIF 1/3/6/8, and heading-only EXIF-1 poses marked
approximate by the importer. Mirrored EXIF, oriented images without computed
rotation, mismatched image dimensions, local view, locked views and quad view
are rejected clearly. Higher-resolution images and fisheye correction are
subsequent work.

## Timed transitions

Create a [Transition](transition.py) once both endpoints are usable. Set the
surface's `animating` flag and call `session.request_animation()` once. In
`animate`, call `transition.advance()` and interpolate with `weight`. The
weight is smoothstep of elapsed monotonic time over the duration in seconds.
Call `transition.first_draw()` after drawing the initial frame to exclude
the delay between preparing that frame and first displaying it. Subsequent
calls leave the clock alone.
`advance()` returns true at completion, including for zero duration. Reuse
the current weight on layout changes. The surface owns the endpoint resources,
validates its ticket before publication and drops the transition on teardown.

For navigation, give the target a `key`. Calling `transition.request(key)`
replaces a single deferred key in `follow_up`. Requesting the moving target
again clears it. Resolve the deferred key after handoff. No new timer or
asset request is created by the transition. The `perspective` helper places
a viewport eye using a world position, camera-to-world quaternion and vertical
field of view in radians. See the [Mapillary adapter](../mapillary/Navigation.md)
for one example of a two-texture draw and native camera handoff.

When the image center is offset, call
`session.project_camera(position, rotation, fov, cx, cy)` on the main thread.
Pass the same world pose and vertical FOV, plus the optical center in logical
WINDOW pixels. The session owns one unlinked camera, local to this 3D View,
and suspends it for file saves. Call `session.release_camera()` before
committing a native view or cancelling the move. Session closure also releases
it. A user exit keeps the instantaneous pose and FOV in free perspective.
The projection does not add a camera to the scene or set a render camera.
Undo and redo can restore unlinked data from a snapshot taken during a move.
The history handlers discard only the unused temporary camera pair identified
by the current add-on session.

## Validation and handoff

Addon registration must not access scene data: Blender's normal activation runs
inside `RestrictBlend`. Saved temporary-visibility recovery runs on a one-shot
timer after registration; load/undo/redo handlers recover later snapshots.
Unregister cancels pending recovery before removing its RNA properties. Validate
startup with `check_addon_activation.py`, which uses `addon_utils.enable` and
`disable`; calling the addon's `register()` directly misses this restriction.

[`check_viewport_theme.py`](../tests/check_viewport_theme.py) exercises the
provider-independent example with native input, theme changes and UI scaling.
It compares screenshot pixels against Blender's built-in shader and records
the active graphics backend in `theme.json`. Check this field when testing
Vulkan because Blender can fall back to OpenGL during startup. The test
changes the isolated process's preferences without saving them.

Other tests live under [tests](../tests): `check_addon_activation.py`, `test_viewport.py`,
`test_camera_navigation.py`, `check_camera_navigation.py`,
`check_panorama_ui.py`,
`check_panorama_selection.py`, `check_panorama_controls.py`,
`check_panorama_visibility.py`, `test_panorama_navigation.py`, `check_panorama_loading.py` and
`check_panorama_real.py`. Use the isolated Blender
profile/environment required by workspace `AGENTS.md`; UI tests need
`--enable-event-simulate`. Only an opt-in real HTTP test uses `--online-mode` and
`--token-file`. All outputs go to the supplied `--artifacts` directory.

Use the committed Mapillary implementation as the dependency for the area-selector
chat, preserving that chat's own checkout/reference/profile. Start with the
provider-free example and public APIs above. Do not copy internal modal or GPU
ownership code into another feature. Request additional public hooks when a
concrete consumer needs them.
