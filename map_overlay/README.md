# Native map selection

The Blosm sidebar's **select** button opens a map in that 3D View.
Manual fields and extent from the active object remain available. The paste
operator (`blosm.paste_extent`) remains registered without a sidebar button.
A supported import must be selected. The native map
uses the shared [viewport](../viewport/README.md) from the `mapillary` reference
at `f30f28dc685f3ec6852e47f979a932c3313039fb`. The [design](../docs/MAP_OVERLAY_AND_NEWS_PROPOSAL.md)
describes the workflows. [Validation](VALIDATION.md) records the release checks.

## Selecting an area

- The search bar shows a selector when more than one service is available.
  With one service, hover over the field to see its name. With no available
  service, the field accepts coordinates only.
  Enter a place name and submit with Enter or the magnifier. Use the arrow keys
  and Enter or click a result. Entering decimal **latitude, longitude** centers
  the map locally. The rectangle stays where you left it.
- Wheel zooms around the pointer. The vertical zoom control at the top right
  zooms about the map center. Click **+** above the divider or **−** below it.
  Drag the map with the left button inside or outside the selection. The open
  hand closes during panning on supported Blender versions. Middle-drag pans
  even over selection handles. **Shift-drag** draws a new rectangle.
- Drag the blue four-way arrow in the center to move the selection. On tiny
  selections it sits just outside the rectangle to leave room for resizing.
  Drag anywhere along an edge to resize. Left and right edges show a
  horizontal resize arrow. Top and bottom edges show a vertical one.
  At a corner, the four-way arrow indicates that dragging resizes both dimensions.
- The pane at the bottom left shows the selection's approximate width
  and height. A compact, clickable attribution pane sits at the bottom right.
  Both panes sit flush with the bottom edge, with rounded upper corners.
  The Blosm sidebar shows the coordinates.
  Gestures starting on the readout leave the map and selection unchanged.
  Once you start drawing, moving or resizing the rectangle, you can drag
  across the panes to the edge of the map.
  The pane hides if there is too little room beside the attribution.
- The two buttons below the search box work in opposite directions.
  **Zoom to selection** centers and zooms the map while keeping the selection.
  **Select visible area** replaces the selection with a rectangle just inside
  the current view. On very narrow maps the labels shorten to **Show selection**
  and **Select view**. An invalid starting extent opens a fallback view at
  40° N, 0° E, zoom 2. Draw a valid rectangle before applying.
- Drawing, moving or resizing the rectangle updates the four Blosm coordinates
  as you drag. Editing the fields or using **from active**
  updates the rectangle. The map refits if the new area falls outside the view.
- **OK** keeps the current coordinates and closes the map. **Cancel** restores
  all four coordinates from when you opened the map, including any you edited
  in the sidebar. The two actions share a segmented control at the top right
  above the zoom control. In narrow views, **✓** keeps the selection and
  **×** cancels. Hover over either segment for its description.
  Esc first dismisses a gesture,
  popup or focused editor. With none active, Esc over the map cancels the selection.
- **Import** accepts the current coordinates, closes the map and starts the
  selected import. Invalid bounds keep the map open so you can correct them.
  Closing the news panel leaves the map open.
- Over the canvas, **N** toggles Blender's sidebar when the search field has
  no text focus. Opening the sidebar recalculates the available rectangle.

Locations are WGS84 decimal degrees, limited to Web Mercator
(±85.05112878° latitude and ±180° longitude). Zero area and dateline crossings
are invalid. Both the original draft and its Blender binary32 representation
must be valid. A provider with `uses_extent` may return an additional error
string from `validate_extent(bounds)`. Measurements use a sphere of mean
radius 6,371,008.8 m. Width follows the middle parallel and height follows
the meridian.

## Remembering the area map

The area picker starts with OpenStreetMap Standard. Once all visible tiles
of a map chosen from the layers menu load successfully, Blosm remembers
that map for future area selections, including after a Blender restart.
**Cancel** restores the original coordinates and keeps the map choice.
If the saved source is missing or fails to load, the picker temporarily
uses OpenStreetMap and tries the saved source again on the next opening.
Select OpenStreetMap from the menu to make it the preferred map.

Blosm saves the source ID in `area-source.txt` and the overlay choice in
`area-overlay.txt`. The latter contains just the overlay ID or `-` for off.
Both choices are independent of the scene. Point picking has its own
starting map and ignores the area overlay setting.

## Mapillary coverage on OpenStreetMap

Set a **Mapillary client access token** in Blosm preferences. In the area picker,
open the stacked layers menu below the zoom buttons. Under **Base map**,
select **OpenStreetMap Standard**. The round buttons select one map at a time.
Under **Overlays**, check **Mapillary coverage** to draw it on the selected
map. Clear the checkbox to hide the coverage.
The menu can appear with a Mapillary token alone. Coverage starts off by
default. Blosm remembers each checkbox change across area selections and
Blender restarts, including when you cancel an area selection.

Switching to a Google map hides the checkbox and suspends coverage. Returning
to OpenStreetMap restores your previous setting. The same applies if the
Mapillary token is temporarily unavailable. Turning coverage off explicitly
keeps it off until you enable it again.

- At zooms 0–11, **Mapillary · Zoom in** indicates that the layer is enabled
  and waiting. Blosm skips Mapillary tile requests at these zooms. Green
  sequence lines appear automatically from zoom 12. Zoom 18 adds small
  green dots for both ordinary cameras and panoramas.
- At zoom 19, a translucent ring around a dot identifies a panorama.
  An ordinary camera has a translucent sector facing its compass heading.
  Its fixed 72° width indicates direction only. Cameras without a heading
  retain a plain circle.
- **Mapillary…** beside the OSM credit means coverage is still loading.
  Both credits are links. In a very small view, make room for the credits
  to see the layer. If a request fails, check the message and use **Retry**.
- Markers are sampled to reduce overlap. A blank patch during loading or a
  missing marker does not establish that no photos are available. The layer
  previews unfiltered coverage. Clicking and dragging still selects the area.
  Only the [camera import](../mapillary/README.md#coverage-preview-and-reuse)
  fetches camera metadata and creates Blender objects.

## Google 2D maps

Enter a **Google Maps API key**
in Blosm preferences with access to Google's [Map Tiles API](https://developers.google.com/maps/documentation/tile/2d-tiles-overview).
The area picker then shows a stacked layers icon below the zoom control.
Hover to see the current map. Click to open the
menu, where a filled radio button identifies the selected map. Choose **Google
Roadmap**, **Google Satellite** or **Google Hybrid**. Each style opens
immediately with session-only GPU and viewport caching. Reopening the picker
with a remembered Google style starts a fresh Google Maps session.

Use Google maps for area selection only if your agreement permits this
use and caching. HTTP freshness alone cannot establish permission.
Check the [tile policies](https://developers.google.com/maps/documentation/tile/policies)
and your agreement, including restrictions on other maps and downstream
uses. Requests can incur charges. Projects subject to Google's
[EEA adjustments](https://developers.google.com/maps/comms/eea/map-tiles)
cannot request satellite imagery, including the imagery used for Hybrid.

The [Google adapter](google.py) requests a [session](https://developers.google.com/maps/documentation/tile/session_tokens)
for the selected style with English labels and US region settings. Hybrid
combines satellite imagery and road labels. Google receives the visible
grid bounds, zoom and requested tile coordinates. The **Google Maps** link
to the terms stays in the bottom-right corner. Copyright appears to its left
or, on narrow maps, above it. During a zoom, if one original notice covers
all visible providers for the same credit types and years, it appears once.
Otherwise both notices remain visible until the old tiles finish fading.
If Satellite returns an empty
copyright with valid imagery coverage, only the Google Maps link remains
after the transition. Enlarge the view if the full credits cannot fit in
four lines. Google imagery is transient.
It is excluded from the SQLite cache and saved scenes.

Wheel zoom and **+** stop at the most detailed level Google reports for
the proposed view. If a pan or a layer change reveals a lower limit, the
map zooms out to the available level without changing the selection.

The picker checks viewport attribution and imagery coverage before
restoring GPU textures. The map never fetches tiles ahead of the visible
grid. Displayed, fading and idle textures share
one limit of **192 tiles or 48 MiB**. The map releases the least recently
used idle tiles first. Switching maps, changing the key, going offline,
renewing the Google session, retrying or closing the picker clears the cache.

The picker keeps at most **16 recent grids**
and **4,096 coverage rectangles in total** in memory. A match requires the
same zoom and tile bounds within the same style, key and Google session.
The viewport response must have its own unexpired lifetime. Missing or
expired lifetimes, `no-cache`, `no-store` and unsupported `Vary` headers
require a new request on return. A matching grid with fresh textures and
metadata can be displayed without any request. A quick reversal back to
the still-active viewport can also proceed while another reply is pending.

The map uses the tile response's explicit freshness lifetime, accounting for
its age. Expired tiles and `no-cache` responses need validation before reuse.
An HTTP 304 reply reuses the texture. A replacement image gets a new texture.
Tiles without a usable lifetime or validator, `no-store` responses and
unsupported `Vary` headers are excluded. There is no offline Google map.

Use **latitude, longitude** for local navigation on Google maps. The built-in
Nominatim place search is available on OpenStreetMap. Switching back preserves
the selection. If a Google map fails to start, the picker restores the
previous map and **Retry** tries the requested style again. Click **×** beside
**Retry** to dismiss the message and keep working on the current map. A malformed
viewport reply after startup can be retried by moving to another tile grid.
If access is denied, check API enablement, billing and key restrictions.
The map choice affects the area picker only. It does not change the import source.

## Zoom and tile loading

The wheel, + and − ease into the next level over about 210 ms. A second
wheel step starts from the frame on screen, even on a reversal. The selection
and mouse coordinates follow that same projection. **Zoom to selection** and
search can also animate moves to nearby locations. Distant destinations open directly.

The map uses the shared viewport animation timer. It waits about 80 ms for
rapid wheel steps to settle, then starts loading the visible destination
grid while the zoom finishes. Each wheel step resets that delay. During a
drag it checks newly visible cells and admits new network batches at most
once per 100 ms. Releasing the button removes that throttle.
Compatible tiles already in GPU memory can
cover missing detail at other levels while new tiles fade in over about
180 ms. For Google maps, each outgoing tile stays on screen until its
visible area has fully faded to the new zoom or leaves the view. This
also covers slow replies after the zoom animation ends.
No extra requests are made for these temporary backgrounds. Areas
with no usable coverage show the neutral background until data arrives.

The design draws on [Leaflet's grid layer](https://github.com/Leaflet/Leaflet/blob/v1.9.4/src/layer/tile/GridLayer.js)
and [pointer zoom](https://github.com/Leaflet/Leaflet/blob/v1.9.4/src/map/Map.js).
Blosm handles the projection and blending in its native viewport.

## Network and privacy

**Development endpoint.** This checkout uses the public
[Nominatim search service](https://nominatim.org/release-docs/latest/api/Search/)
on explicit submission, as requested. The [usage policy](https://operations.osmfoundation.org/policies/nominatim/)
limits **all users of the application together to at most one request per second**.
No autocomplete, speculative searches, systematic queries or automatic retries
are permitted on this path. One Blender process spaces submissions and caches
up to 128 identical results in memory for 24 hours. This cannot enforce a
combined application limit. Before wider distribution select an appropriately
hosted Nominatim instance or an aggregate rate-limited service. No server is
included. Place names go to the search provider. Avoid personal and
confidential searches.

[OSM Standard](https://operations.osmfoundation.org/policies/tiles/) supplies
visible XYZ raster tiles only. The map displays clickable
[© OpenStreetMap contributors](https://www.openstreetmap.org/copyright)
and sends an identifying User-Agent. Panning discloses visible cells to the tile
provider. Do not run automatic navigation against community infrastructure.
Import imagery continues to use its separately configured sources.

For custom servers, set the following Python properties on `BlosmPreferences`.
Both are hidden from the Preferences UI.

- `osmRasterTilesUrlTemplate` takes an HTTPS template containing `{z}`, `{x}` and `{y}`.
- `nominatimSearchUrl` takes an HTTPS search URL without a query string.

The shared [download service](../downloads/README.md) admits one network owner.
A competing import can preempt previews. Visible work is reconciled by
source, style, endpoint variant, layer, zoom and cell. Explicit lookups have
priority over tiles and optional news. A cancelled active lookup needs a new
user action. The default queue has four slots. Ordinary previews retain a
2 MiB default limit per response. A registered vector overlay can raise the
transport ceiling for explicitly larger requests, up to 32 MiB for Mapillary.
Automatic raster requests allow 512 KiB per Standard tile. Retain at
most 192 tiles and 48 MiB of RGBA8 map textures. Each tick uploads at most one
tile or one news image. Decoder scratch space and driver allocations are extra.

The map keeps its download process asleep for up to 30 seconds between
batches. It releases network ownership immediately when the batch finishes
and reacquires it before the next request. Closing the map also closes the
process. The first uncached view after opening or a long pause still pays
the process startup cost. No offscreen tiles are requested to keep it ready.

When the map opens, Blosm uses `<dataDir>/map/tiles.sqlite3` in the data
directory selected in Blosm preferences. Blender versions using the same
directory share the tile cache. If the directory is unset or unavailable,
or the database cannot be opened for writing, Blosm falls back to
`blosm/map/tiles.sqlite3` under Blender's configuration directory.
Existing databases stay in place when you change the data directory.

The last area map (`area-source.txt`), overlay (`area-overlay.txt`), search
provider (`geocoder.txt`) and news column width (`news-width.txt`) use the
same directory order.
Each file falls back independently if its preferred location is unavailable.
On opening the map, Blosm imports missing choices from the configuration
directory and leaves the originals in place.
Without a saved search provider, the picker defaults to Nominatim when available.
If neither directory can be written, new choices last for the current session.
Blender versions sharing a data directory share these choices.

The news feed (`news-v1.cache`) and dismissals (`news-state.json`)
also prefer `<dataDir>/map/` and fall back together to `blosm/map/` under
Blender's configuration directory if the preferred location is unavailable.
When either file is missing in the data directory, Blosm imports its valid
configuration copy and leaves the original in place. Blender versions using
the same data directory share news and dismissals. A change to the directory
takes effect the next time the map opens or a new update check starts.

The private SQLite tile cache limits the database to 32,768 pages (normally
128 MiB), with up to 1,800 entries plus journaling overhead. Expired tiles use
validators. The fallback lifetime is seven days. Blender's online-access
switch governs all downloads.
An offline OpenStreetMap view can use previously cached tiles.

## News and updates

On the first area selection in each Blender session, eligible stories and
releases open **What's new** when there is room for a docked column.
Compact views start with the **News** button so the map keeps its full
width. Click it to open the list. Leaving that popup open restores it on
the next area selection in the same session. A previously docked column
never opens a popup automatically. Collapsing the list keeps it closed
on subsequent openings. Point picking does not change this setting.

News fills the left edge of the map viewport from top to bottom,
alongside the map. Use the left arrow at the top left of
**What's new** to collapse it. The **News** button to the left of the search field
reopens it. The background continues behind Blender's header, with the
collapse arrow just below the header. Both the initial view and
**Zoom to selection** use the map space to the right of the list.

Drag the right edge of the docked column to resize it. Release to save
the width across sessions, or press **Esc** during the drag to undo it.
Double-click the edge to restore automatic sizing (30% of the available
width, subject to the same limits). The minimum is 228 logical pixels.
The maximum is the larger of 280 logical pixels and 20 times the UI font
size, with at least 440 logical pixels reserved for the map. A narrower
viewport temporarily limits the width without changing the saved value.
In compact views the popup sizes itself and stops above the dimensions
and attribution.

Each card places its category tag at the top left of the thumbnail or
beside the title when there's no image. Descriptions wrap in full. Scroll
to reach the action buttons below longer descriptions. The × at the top
right dismisses that story by ID or that release
by version. Collapsing the panel leaves the stories available. When no
eligible items remain, both the panel and **News** button disappear.
If the first download finishes before you interact with the map, the same
layout rules apply. Once you start working, a late update leaves
the map in place. The **News** button shows an orange dot only when
an undismissed Blosm release is available.
Viewing a story or following its link does not change its visibility.
Scroll the column, drag its scrollbar or drag the contents.
Only a deliberate link click opens the browser.

The [public feed](https://prochitecture.com/blosm/news/v1/feed.json) supplies
plain text and embedded images. Blosm validates schema 1 and the mandatory
release before replacing the local copy. Checks are normally due every 24
hours on opening, using validators and a feed-only revalidation header.
The request sends no location, versions, edition, credentials or tracking data.
In Blosm preferences, **Map news and update notices** follows **Access tokens
and keys**. **New releases** controls major, minor and patch notices together.
Stories and promotions have separate controls. Disable all three categories
to stop automatic checks.
Release comparison uses the local manifest and Blender version, including in Base. Dismissals are
version-specific. Incompatible releases show the required Blender version.
An asset showcase is editorial content. Package releases are ignored until an
independent package system supplies identity and compatibility. There is no
automatic installation or legacy asset check.

The [parser](../viewport_content/model.py) limits the expanded JSON to 2 MiB,
the editorial list to 40 entries, titles to 120 characters and descriptions
to 500. Links require HTTPS on approved hosts. Only visible JPEG or PNG images
are decoded after signature, byte (256 KiB) and pixel (1,000,000) checks.
Eight textures can be retained. Invalid images fall back to text. The sample
in the documentation is test input only.

## Add-on API

Use the enabled Blosm package's relative modules on Blender's main thread.

```python
from . import map_overlay

session = map_overlay.open_area(context)

def receive(context, point):
    print(point.lat, point.lon)

# From a separate caller, with an optional initial GeoPoint
session = map_overlay.open_point(context, receive,
                                 center=map_overlay.GeoPoint(52.52, 13.41))
```

Pass an explicit registered `source` to `open_area` to override the remembered
map for that opening. Only a user selection changes the preference.

A point click never changes the area fields. A drag pans. An optional
`resolve(point)` generator yields shared `downloads.Request` objects and
receives bytes. Return a result for `receive(context, result)`, or None for a
miss. A miss or error keeps the map open with Retry. A new click supersedes
earlier results. The owner closes before calling the receiver.

Register an independent source via `map_overlay.register_source(source)`.
Inspect `sources()` and remove it with `unregister_source(source.id)`. The
[Standard adapter](sources.py) shows the required attributes. Use a unique
lowercase ID, display name, stable credential-free style, XYZ scheme, tile
size 256, 512 or 1024, minimum and maximum zoom (0 through 24),
`attribution=(caption, url)`, `cache` flag and supported layer IDs.
`unavailable(preferences)` returns a reason or an empty string.
`request(preferences, layer_id, z, x, y)` supplies the fully composed cell.
Enable `osm_search` only if compatible. Register layers separately with
`register_layer(layer)` and `unregister_layer(id)`. A layer has an ID and name.
The empty layer ID requests the base style. Unsupported layers are disabled.
Providers own credentials, terms and any additional attribution requirements.

For an independently drawn vector layer, register an adapter such as
[Mapillary coverage](../mapillary/coverage.py) with the same registry. In
addition to an ID and name it provides `credit` (caption and URL),
`response_limit`, `available(source, prefs)` (opaque credential scope or
falsy) and `create_overlay(session, queue, prefs)`. The picker allows one
such layer at a time. The instance owns its logo, visible cells and buffers.
`plan(view, panning)` reconciles work. An optional `minimum` zoom tells
the picker when to show a zoom hint. Plan an empty grid below that level
to retire pending work. `prepare(until)` returns whether more
local work remains, and `draw(painter, display_view)` composites under the
selection. Expose `loading`, `error` and `retry()`. Release resources in
`close()` on dismissal, source or credential changes and session shutdown.

Use `geocoding.register_provider(adapter)`, `providers()` and
`unregister_provider(id)`. Implement `id`, `name`, `attribution`, `autocomplete`,
`unavailable(preferences, source)`, `request(preferences, text, suggest)` and
`parse(body)`. Return a short list of `Place(label, point, bounds=None, token='')`.
A result with a token requires `resolve(preferences, place)` returning a request
whose parsed result contains the final location. An optional `admit(now)`
implements a service limit at submission. Opt in to delayed suggestions only
where allowed. The minimum is three characters and 400 ms of inactivity.
Switching services retains text and requires a new action.

[Imagery integration](../imagery/README.md) supports a permission-gated
metadata handoff. The area picker's Google maps are separate from point mode.
Places autocomplete and the Street View map action remain disabled.
Review the [Google terms](https://cloud.google.com/maps-platform/terms),
[tile policies](https://developers.google.com/maps/documentation/tile/policies)
and [EEA guidance](https://developers.google.com/maps/comms/eea/map-tiles)
before enabling any pairing. A configured key alone cannot determine eligibility.
