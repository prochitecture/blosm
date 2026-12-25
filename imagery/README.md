# panoramas and photos · imagery API v1

Select **panoramas and photos** in the Blosm sidebar. A single registered source
appears as **Provider: Mapillary**. With multiple sources, choose one from the
Provider dropdown. Selection belongs to the scene and is saved as a string ID.
The old `scene.blosm.dataType == 'mapillary'` identifier, numeric enum slot,
camera properties, opacity setting and operators remain compatible with existing
files. A missing provider falls back to the built-in provider. Enabling the
missing provider restores the saved choice.

Blosm owns the [viewport session](../viewport/README.md), navigation controls,
camera handoff and tiled renderer. Providers supply image identities, eligibility,
capture metadata, image retrieval and attribution. They never install a second
modal operator, timer loop or GPU draw handler to drive the shared surface.
The optional visibility module remains a separate consumer.

## Shared viewer

Both the [camera browser](viewer.py) and the [tile viewer](tiled.py) inherit
[ImageryViewer](base.py). This class owns the overlay, native camera lock,
mode changes, gestures, animation ticks and teardown. Use the public entry
points below to open either kind. An extension does not need to subclass
the viewer or register a modal operator.

* The renderer supplies view ownership, projection and endpoint validation.
  [Transition](../viewport/transition.py) supplies elapsed time and easing.
  The navigation buttons fade out, remain inert while moving, then show
  the destination's choices. Camera sequences can queue one further step.
  Tile links wait for the current move to finish.
* Scene-backed views read the native lock on input and idle ticks. Standalone
  views use a local lock. A loading or undersized viewport blocks picking
  through its backdrop. Modifier keys and the sidebar shortcut leave the
  viewer open. Tab passes through to Blender. A scene-backed panorama keeps
  its projection while editing.
* [BrowseControls](../viewport/browse.py) lays out the source action, caption
  and attribution together. It reserves the same rectangles for drawing,
  pointer handling and ground arrows. Tiled providers can supply
  `brand` and `report_labels = (full_text, compact_text)`. The capture
  `date` is an optional caption shown as supplied when space permits.
  Both copyrights remain visible during a handoff. If required information
  cannot fit, the viewer asks for a larger viewport.
* [Shared background updates](backgrounds.py) discover existing camera
  backgrounds on the first opacity change per scene. New backgrounds are
  registered on display. The cache resets on file load, undo and redo.
  Providers sharing the slider opt in with `owns_background(image)` and
  the `imagery.opacity` and `imagery.set_opacity` callbacks. Unrelated
  image slots retain their own opacity. The saved property remains
  `mapillaryPhotoOpacity` for compatibility.

## Registering an extension

Import the enabled Blosm package's `imagery` module. A legacy installation uses
`blosm.imagery`. An extension can have a repository prefix such as
`bl_ext.user_default.blosm.imagery`. Resolve the enabled package at runtime
and defer registration if the host has not loaded yet. Do not copy Blosm or
import its internal viewer modules.

```python
from blosm import imagery

class Provider:
    id = 'local_archive'
    name = 'Local archive'

    def draw_action(self, layout, context):
        layout.operator('my_addon.open_archive')

provider = Provider()

def register():
    if imagery.API_VERSION != 1:
        raise RuntimeError("Unsupported imagery API")
    # Register the extension's operator before exposing it.
    imagery.register_provider(provider)

def unregister():
    imagery.unregister_provider(provider.id)
    # Now unregister the extension's operator and preferences.
```

Call these on Blender's main thread. Use a unique lowercase identifier
(letters, digits and underscores, starting with a letter). Enum names are kept
alive by the registry. Duplicate registration fails. Use `providers()`,
`active_provider(context.scene.blosm)` and `is_selected(context, provider.id)`
to inspect state. Switching away closes the provider's viewer. Unregistering
releases any open session and pending transfer before removing the extension.

Optional provider hooks:

* `draw_action(layout, context)` adds controls below the provider choice.
* `draw_settings(layout, context)` draws the Settings panel contents.
* `draw_viewer(layout, context)` enables an additional viewer panel.
* `uses_extent` and `progressive` enable the common bounds and progressive
  controls. `import_data(operator, context)` enables Import cameras and must
  return a Blender operator result. On-demand providers can omit all three.
* `deselect(scene)` drops any queued provider-specific action on switching.

The extension owns its private credentials. Keep secrets out of Blender scene
data, generated URLs shown to the user, and exceptions. Avoid work during draw.

## Sidebar helpers

Call `imagery.draw_placement_settings(layout, context)` for the terrain
selector and estimated height. For an on-demand geographic point use
`imagery.draw_point_settings(layout, context, location)` instead.
The extension supplies a property group with `latitude` and `longitude`
in degrees and chooses its own defaults. The provider implements
`create_source(context, latitude, longitude)` and owns credentials,
service-specific settings, billing notices and search policy.

In the extension's operator, return `imagery.can_open_point(context, provider)`
from poll and `imagery.open_point(self, context, provider, location)` from
execute. The helper validates the coordinates, starts the tiled viewer and
reports user-facing ValueError and RuntimeError messages. Keep raw HTTP errors
and secrets out of the source factory.

An extension with an approved map workflow can expose a separate action calling
`imagery.open_point_map(context, provider, source=source_id, layer=layer_id, center=point)`.
Implement `allows_map(context, source_id, layer_id)` on the provider. It must
affirm compatibility with that map and layer for the user's project. The default
is unavailable. Register the source and optional layer with the [map API](../map_overlay/README.md).
The host runs the source's `describe(None)` on a deliberate click. A miss or
failed lookup retains the map. Success reuses the same source, its active
session and the returned Panorama in the tiled viewer after the map closes.
No preview tiles are requested during the lookup. Direct entry remains available
independently. No Google pairing is enabled by this implementation.

## Camera-backed providers

Subclass `imagery.CameraProvider`. See [Mapillary](../mapillary/provider.py) and
the independent [Local fixture](../tests/check_imagery.py). Create or reuse
Blender camera objects. `imagery.create_camera(name, position, rotation,
camera_type='PERSP', lens=50., sensor_height=24.)` returns a locked, unlinked
camera. Position is in scene coordinates, rotation is a camera-to-world 3×3
matrix and the horizontal sensor is 36 mm. Attach metadata and link it to a
collection. The caller owns cleanup if linking fails.

* `key(obj)` returns a stable, lossless string. `image_key(image)` returns that
  key for a provider image and None for unrelated images. Only images owned by
  this provider may be reused as native background slots.
* `matches(obj, filters)` must reject unrelated objects. A None filter tests
  identity alone. Optional `filters(layer)` returns a comparable filter snapshot.
* `capture(obj)` returns `imagery.Capture(key, x, y, heading, panoramic, sequence,
  timestamp, focal)`. Use projected metres, radians clockwise from north, UTC
  milliseconds or None, and focal length divided by effective horizontal sensor
  width or None. Empty sequence strings omit ordered navigation.
* `is_panorama(obj)` selects the projection. `orientation(obj)` defaults to 1.
  The spherical shader supports upright images and EXIF 3, 6, 8 with appropriate
  camera poses. `current_image(obj, image)` can select an existing corrected image.
* `cached_image(key)` supplies a Blender image or None. For uncached steps
  `start_load(context, obj)` can return a Blosm progressive task and its running
  controller. The viewer reads task.job, task.image and task.result_error.
  Providers using local images can omit this hook.
* `credit`, `caption(obj, image)` and `open_credit(key)` define source information.
  Implement `opacity(scene)` and `set_opacity(scene, fraction)` to expose the
  slider. Its absence keeps a fully opaque image.

Call `imagery.open_camera(context, provider, camera)` in a 3D View. The first
ordinary image must be available. If an undoable operator already assigned the
background, pass `displayed=True` to avoid applying it twice. Panorama entry
can wait for the image. Only the displayed panorama camera is temporarily hidden.
A session keeps one pending replacement and validates eligibility on handoff.

### On-demand ordinary photos

Blender providers can use the [photos module](photos.py) for unpacked or
packed full images. The [Mapillary adapter](../mapillary/photo.py) supplies
the provider requests, metadata validation and cache identity.

1. An undoable provider operator calls
   `imagery.photos.request_photo(self, context, provider, camera, repeat)`.
   Pass the Blender operator callable as `repeat` so deferred activation
   gets the same undo behavior. A cache hit displays immediately. A busy
   importer holds only the latest request and rechecks the owner, active
   object and key before replay. Switching or disabling providers cancels
   their requests.
2. Implement `start_photo(context, obj)` for explicit opens and
   `start_load(context, obj)` for navigation. A subclass of
   `imagery.photos.PhotoTask` implements `fetch()` as a generator that yields
   shared requests and returns a newly owned image. A failed publication
   removes that image. Keep previously cached images outside this path.
3. For an explicit open, construct the task with `browse=True` in the UI.
   For navigation pass `activate=False, report_result=False`. Return
   `task.start(context)` in both cases. The task runs blocking for explicit
   background opens and uses the progressive controller in the UI.
4. `imagery.photos.load_image(content, name, metadata=...)` bounds the
   decoder, applies the downloaded file's EXIF orientation once and packs
   the result by default. For temporary images pass `pack=False, keep=False`
   and release them when finished. Tiled sources use memory-only textures
   and never enter this loader.

## Multiresolution panoramas

Call `imagery.open_tiled(context, provider, source)` with a fresh source for
each view. This surface requires Blender's in-memory ImBuf pixel access,
tested on Blender 5.2 and 5.3. Sources are opaque and independent of the scene
by default. The viewer keeps tiles in memory without persistent image data.
Press **N** to toggle Blender's sidebar while viewing a tiled panorama. The
viewer fits the available space and keeps the current panorama open.

### Georeferenced viewing

Set `source.scene_origin = (latitude, longitude)` in degrees to opt into scene
projection. Provide the actual capture coordinates in the same order in every
`Panorama(location=(latitude, longitude), ...)`. The source's origin should
come from the user's search point. Blosm prefers the scene's existing
`lat` and `lon`. In an unreferenced scene it sets both from the supplied
origin when the first preview succeeds. A failed search leaves them unset.

The [terrain sampler](placement.py), [local axes](geography.py) and projection
factory are shared with Mapillary. The eye is 2 m above the selected terrain
or Z=0 when there is no hit. A temporary unlinked viewport camera keeps the
optical center inside the usable rectangle even with an overlapping sidebar.
The render camera is unchanged. The session removes its camera before saving
and on exit. Following a link blends both positions and images.

The overlay reads the same scene opacity as camera-backed Mapillary imagery
(30% initially). A small texture tracks resident detail tiles to keep the
preview from contributing a second layer of opacity. The blended image and
the Blender view share the same vertical field of view. Lock camera freezes
navigation while leaving the slider available.

Georeferenced tiled panoramas and camera-backed views share the same
[scene interaction handler](interaction.py). In Object Mode click to select,
Shift-click to toggle, click empty space to deselect and drag to look around.
Picking uses Blender's selection rules and mouse drag threshold. Selecting
another camera leaves the displayed panorama in place. Lock camera keeps
native selection available. In Edit Mode left clicks go to Blender and
middle-drag looks around when unlocked. Overlay controls and transitions
block picking. Standalone opaque sources keep scene selection disabled.

### Source interface

```python
class Source:
    def describe(self, target):
        data = yield imagery.request(self.metadata_url(target), timeout=30.)
        record = self.parse(data)
        return imagery.Panorama(
            record.key, ((512, 256), (1024, 512), (2048, 1024)), 512, 512,
            heading=record.heading, links=record.links,
            copyright=record.copyright, report_url=record.report_url)

    def tile(self, panorama, z, x, y):
        return imagery.request(self.tile_url(panorama.key, z, x, y), timeout=30.)
```

Implement the URL and metadata functions in the extension. The initial target
is None. Later targets come from the current panorama's links. The generator
can yield multiple HTTP requests in order, for example to create a session.
Responses are bytes. Return a validated Panorama. The provider must validate
external links before passing them to the host. A nonempty report URL enables
the report button. The optional provider attribute `brand` overrides the name
in the credit strip.

A source can implement `http_error(status, body)` for failed lookups and
preview requests. The body contains up to 64 KiB of redacted bytes. Return
a short fixed UI label selected from known error codes or None to use the
default. Never include server text, request URLs, keys or session IDs. The
viewer appends the HTTP status. Retry remains an explicit user action.

Each level gives the actual 2:1 equirectangular image width and height in
pixels. The origin is top left. The provider maps the zero-based level and
column/row to its own API. JPEG and PNG tiles may crop or pad the final column
and row on the right and bottom. Heading describes the center ray clockwise
from north, pitch is positive up and roll is clockwise about the viewing axis.
All are in radians. Links are (key, geographic bearing) pairs. The viewer
chooses the closest link to each local cardinal axis, preserving its bearing.

The [stream](stream.py) loads a complete low-resolution fallback first, then
requests only detail tiles intersecting conservative bounds for the current
view. The [pyramid](pyramid.py) chooses resolution from vertical FOV and
physical viewport height. Detail follows pan, zoom and resize. In-flight stale
results consume their original slots until completion and cannot replace a new
panorama. The [projector](tile_draw.py) uploads transient RGBA8 textures and
clips rays at exact tile edges. A move blends to the destination preview and
keeps the previous heading. No adjacent panorama is prefetched.

Current bounds are 16 levels, 4096 tiles per level, eight fallback tiles,
1024 pixels per tile edge, 4 MiB per HTTP response and 16 MiB of concurrent
payloads. The hidden worker settings apply. A 96 MiB detail/preview texture
budget lowers resolution for large views. Decoder scratch memory, GPU driver
overhead and framebuffers are additional. Individual decode/upload calls run on
the main thread and cannot be preempted. Missing detail retains the preview.

## Verification

Run `python -B tests/test_imagery.py` for offline geometry, registry and stream
checks. In an isolated offline Blender UI, run `tests/check_imagery.py` with
event simulation and `-- --artifacts <folder>`. It exercises a test tile source
and a camera-backed provider. The optional `--extension <folder>` exercises
the private Street View extension against synthetic responses and disposable
preferences. Never run this fixture against a personal profile.
