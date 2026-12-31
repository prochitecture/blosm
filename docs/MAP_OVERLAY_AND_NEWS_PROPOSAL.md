# Blosm map overlay and news

The [implementation guide](../map_overlay/README.md) covers the native map,
search, news, point selection, verification and outstanding deployment decisions.
The original design and mockups below describe the intended behavior.

## 1. Start here

Build a fully opaque, interactive map in the invoking Blender 3D View. In the first complete workflow a Base user with no API keys can find a place, adjust a rectangle over OSM Standard, confirm it and use the existing Blosm import controls. A second workflow returns a clicked location to a caller. News is optional and must never prevent either operation.

**Decisions already made**

- Default map is **OpenStreetMap Standard raster**. Default place search is **Nominatim**, on explicit submission. Match the [current extent page](https://prochitecture.com/blender-osm/extent/). No Google key, Pro license, account or news request is required for these defaults.
- Separate map sources, optional map layers, search providers, interaction modes and editorial content. Additional providers can come from independent extensions. The caller chooses area or point mode when opening the map.
- Render native themed controls in the shared viewport framework. The public JSON feed supplies text, embedded images and links. Blosm makes layout and update decisions locally.
- Only future asset packages participate in update detection. Allow packages compatible with Base. Keep the existing Pro asset showcase as ordinary news.
- The [public feed](https://prochitecture.com/blosm/news/v1/feed.json) is live. Use the [matching example](map_overlay/feed.example.json) for offline development and reproducible tests.

Start from the commit containing this document on `mapillary` or a descendant with the same shared APIs. The code review baseline was `6118cc5a`. Read the applicable workspace instructions, use the new chat's own checkout, branch and isolated Blender profile, and check its designated reference before editing. Preserve unrelated work. If starting elsewhere, verify that the viewport and imagery implementations are present. Do not copy the panorama modal operator into the map.

Read [the viewport API](../viewport/README.md), [the framework proposal](VIEWPORT_FRAMEWORK_PROPOSAL.md) (especially sections 6–8 and 10–11), [downloads](../downloads/README.md), [progressive import](../progressive/README.md) and [imagery](../imagery/README.md). This document refines the earlier map and news proposal. In particular, thumbnail bytes now travel **inside** the JSON.

## 2. What the user sees

The map fills the viewport behind its controls. An opaque neutral background covers the scene even while loading, offline, between zoom levels and in failed tiles. Keep Blender's own surrounding editors and panels usable. Reuse the host's supported controls for hiding and restoring viewport decorations. Never enter camera view, change the render camera, create a plane, move the cursor or change selection to show a map.

### Wide view

Show a dismissible **What's new** column on the left when the remaining map is comfortable to use. Put search at the top left of the **map**, a scale and attribution at the bottom, and **Select area** at bottom right. Reserve a distinct exit control for the map itself.

![Wide map with release and tutorial cards on the left](map_overlay/wide.png)

### Tall or narrower view

If a column would crowd the map but height is available, show one horizontal card above the map. Give a pending update first choice of this slot. Allow access to the other stories through the news control.

![Tall map with a single horizontal asset announcement](map_overlay/tall.png)

### Compact view

Return the space to the map. Show a small news icon with an unread indicator when there is room. Open the list temporarily on demand. Leave the icon out if it competes with the selection, search, attribution or close controls.

![Compact map with the news icon at upper right](map_overlay/compact.png)

These are illustrative AI-generated layouts. The Google label, fictional announcements, street geometry and omitted attribution are illustrative only. Ship **Nominatim** as the default search label, use actual map data and always include the required provider attribution.

### Layout contract

- Draw the backdrop across `Frame.region`. Lay out interactive UI in `Frame.available` in logical pixels, accounting for Blender UI scale. On resize, DPI change, sidebar or toolbar toggle, recompute drawing, clipping, hit targets, visible tiles and projection together. Opening the sidebar must not close the overlay.
- Compute a map rectangle after reserving the news column or strip. Proposed starting values are a 280 px column, a 100 px strip and a desirable remaining canvas of at least 640 × 420 logical pixels. Measure actual text and controls, allow for large fonts, use compact mode below these thresholds and tune in Blender. On tiny views collapse secondary controls, keep attribution accessible and allow cancel.
- Keep geographic center, zoom, draft coordinates, focused field, selected result and first visible story stable across reflow. Preserve image aspect ratio. Avoid moving the map under the pointer when news arrives. Defer expansion until idle or display a badge until the next open. Hide dismissed/empty slots and remove invisible hit targets.
- News **×** collapses news only. A separate map close control cancels the draft. A card link fires only on a deliberate click. Scrolling news, operating search or dragging a scrollbar must never select or zoom the map.

## 3. Interaction and scene changes

### Area selection

Integrate in [`BLOSM_PT_Extent` and `BLOSM_OT_SelectExtent`](../gui/__init__.py). Preserve current visibility conditions for OSM including file filters, terrain, overlays, 3D Tiles and imagery providers declaring `uses_extent`. Keep paste, extent from active object and manual fields available. Retain the web selector as a fallback during rollout. The existing web operator passes version and edition in its URL. Do not reuse those parameters for the native feed.

1. Copy the four scene properties to a private `GeoBounds(west, south, east, north)` in WGS84 decimal degrees and fit valid bounds with padding. For invalid or missing bounds use a finite fallback view, e.g. latitude 40°, longitude 0°, zoom 2 as in the web selector. Explain the issue and disable confirmation until the user supplies a valid selection. Never silently rewrite the original.
2. Suggested bindings include wheel zoom about the pointer, middle drag to pan anywhere on the canvas, left drag a handle to resize, inside to move, outside to draw a new rectangle. Provide explicit pan/draw controls for trackpads and a way to restore or fit the draft. Distinguish click and drag with `ui.ClickDrag`. Show approximate width, height, area and coordinates. Use geographic distances and a documented geodesic or spherical area approximation, never raw projected pixel area.
3. Validate finite values, west < east, south < north, bounds within the map domain and any tighter limits of the selected importer. Reject zero area and antimeridian crossings with an explanation in v1. Keep rendering limits separate from committed geography. Do not clamp an invalid selection into a different region.
4. **Select area** revalidates the owning scene, import target and draft, then writes `scene.blosm.minLon`, `minLat`, `maxLon` and `maxLat` in a single undoable operator. Detect intervening manual extent changes before overwriting them. Do not start an import or change the scene origin. Verify one undo restores all four original values.
5. Esc or close discards the draft. Losing the owner, loading a file, undo/redo or disabling the extension tears down the surface without publishing. Do not roll back unrelated edits.

### Point selection

Provide a reusable `GeoPoint(lat, lon)` result with named fields. Left click chooses one location, drag pans, and the area rectangle, dimensions and Apply button are absent. Selection never writes the four extent properties. A provider can resolve a point asynchronously. Retain the map and show a small retryable message on a miss or error. Ignore superseded replies. A successful handoff closes the map before opening another viewport session.

For Google Street View, the **Select panorama on map** action belongs in the separate `google_street_view` extension. Use this workflow only where the applicable terms permit it. Request the blue coverage layer by default on a compatible Google map. Resolve the click through the existing [Street View metadata lookup](https://developers.google.com/maps/documentation/tile/streetview) with the existing 50 m radius. Open the panorama at the returned position, which can differ from the click. No grid scan, persistent camera creation or panorama prefetch.

[`imagery/sidebar.py`](../imagery/sidebar.py) and the external provider's `draw_action`, `create_source` and `open_point` path are the integration seam. Inspect session replacement before calling it. Split lookup from opening if necessary so a failed lookup leaves the map available and successful metadata is reused. Keep direct coordinate entry working. Validate point mode with a fake consumer independently of Google.

## 4. Map projection, tiles and providers

The following module names are suggestions. Follow repository conventions when locating the implementation.

| Location | Responsibility |
| --- | --- |
| `viewport/` | Reusable focus, text editing, lists, cards, scrolling, hit testing, image lifetime and themed drawing |
| `map_overlay/` | Surface, projection, tile visibility, modes, draft, result delivery and map-specific controls |
| `geocoding/` | Search adapters, normalized place results, service capabilities and provider registry |
| `viewport_content/` | Feed validation, cache, local eligibility, dismissals and card composition |
| `downloads/` | Reusable network admission and optional HTTP response metadata |
| Provider extensions | Authentication, endpoint specifics, restrictions and handoff to their own features |

Review [`overlay/`](../overlay/__init__.py) for reusable tile math. Its existing terrain/imagery import has different storage and scene ownership. Avoid coupling the new canvas to a persistent import. Reuse the registration pattern in [`imagery/registry.py`](../imagery/registry.py), with independent stable IDs, visible labels, register/unregister, capability checks and graceful fallback when an extension disappears. No provider-specific conditions in the viewport host.

- A map source supplies tile scheme, size, zoom range, supported layers, attribution, request construction, cache rules and configuration state. Keep layer composition distinct from source selection. A layer unavailable on a new source is disabled with an explanation.
- For OSM Standard use 256 px XYZ tiles, zoom 0–19. At integer z let `n = 2**z`, `x = n * (lon + 180) / 360`, `y = n * (1 - asinh(tan(radians(lat))) / pi) / 2`. Inverse longitude is `360*x/n - 180` and latitude is `degrees(atan(sinh(pi*(1 - 2*y/n))))`. Web Mercator ends at approximately ±85.05112878°. Handle exact outer edges without requesting index n. Tile Y increases downward, Blender UI Y increases upward. Invert once, relative to the map rectangle.
- Keep center and zoom independent of rectangle size. Convert pointer to world position before zoom, then adjust center so that position remains under the pointer. Compute a contiguous shared grid to avoid seams. Use only visible cells, deduplicate pending work, center first. During movement reuse permitted resident textures. Never queue whole intervening views.
- A configured key permits a request attempt. Track authorization, quota, missing key, unsupported region and transient failure independently per service. Allow retry after settings changes. A failure in search must leave the map functional.

## 5. Search and deployment rules

The [extent page script](https://prochitecture.com/blender-osm/extent/extent.js) uses OSM Standard and fits the map to a selected result. Its [geocoder](https://prochitecture.com/assets/leaflet/Control.Geocoder.js) includes Nominatim. Reproduce the workflow with native UI. Do not embed a web page.

### Search field

- Place the current provider name and a dropdown arrow inside the left end of the field. Hide the arrow if there is only one provider. Indicate missing credentials with a disabled entry and tooltip. Remember the last valid choice locally, subject to the map's compatibility rules. Expose search settings.
- Support mouse focus, caret movement, selection, Unicode typing, paste, delete, clear, keyboard navigation through results, Enter and the search icon. Test international input, including IME, in Blender. Focus consumes editing shortcuts. Esc dismisses the active popup, editing focus or gesture first, then cancels the map. Outside the owning region respect Blender's own controls.
- Extend [`InputEvent`](../viewport/ui.py) compatibly to carry text from Blender. [`Session.event`](../viewport/session.py) currently closes on Esc before dispatch. Add an opt-in first chance to consume Esc with unchanged behavior for existing surfaces. Keep generic input handling in the shared framework.
- Parse explicit decimal `latitude, longitude` locally before sending any request. Show range errors for invalid coordinate pairs. Never silently swap axes. A selected result centers the map or fits its bounds. Preserve the draft and provide an explicit way to use the current view or draw a fresh rectangle. A search result alone never commits an area or starts a panorama request.
- Switching providers keeps text, clears suggestions and invalidates pending requests. Wait for a new user action before sending the query elsewhere. Never silently resend failed queries to another service.
- Each geocoder should expose a stable ID, display name, configuration and map compatibility, attribution, autocomplete capability, query builder, optional suggestion resolver and parser returning `Place(label, point, bounds?)`. Allow delayed suggestions only on explicitly supported services, initially after three characters and 400 ms idle. Coalesce typing, drop obsolete replies, and separate empty results from errors.

### Default providers and limits

**Public Nominatim has an application-wide ceiling.** Read the [Nominatim usage policy](https://operations.osmfoundation.org/policies/nominatim/) before enabling it. Public use is for moderate traffic from explicit user searches, at most **one request per second across all users of the application**. No autocomplete, background searches, speculative requests, systematic lookups or per-installation interpretation of this limit.

- Use the [Search API](https://nominatim.org/release-docs/latest/api/Search/) with `https://nominatim.openstreetmap.org/search`, encoded `q`, explicit `format=jsonv2` and a small limit. Parse [output](https://nominatim.org/release-docs/latest/api/Output/) defensively. `boundingbox` is south, north, west, east. Convert string coordinates to validated numbers and reorder once. Send a stable identifying User-Agent with contact URL, show attribution, avoid confidential queries and cache identical requests appropriately.
- **A local limiter alone cannot enforce the combined cap.** For distribution, provide a centrally rate-limited, caching endpoint for moderate traffic or use a hosted/self-managed Nominatim instance sized for demand. Include retries in the aggregate budget. Keep Nominatim as the default adapter in each case. Allow switching endpoints without installing a new Blosm build. An editable HTTPS endpoint plus a centrally replaceable service address is sufficient. Keep this configuration separate from news. Never let a feed redirect search traffic or credentials.
- Follow the [OSM raster tile policy](https://operations.osmfoundation.org/policies/tiles/). Default URL `https://tile.openstreetmap.org/{z}/{x}/{y}.png`. Use an identifying native User-Agent, e.g. `Blosm/MapOverlay (+https://prochitecture.com/)`, no fabricated Referer. Keep [© OpenStreetMap contributors](https://www.openstreetmap.org/copyright) clearly visible and clickable on the map and credit search data in results. Make the tile endpoint replaceable.
- Honor cache headers and revalidate expired tiles. If the client cannot read those headers yet, cache for at least seven days as specified by the policy. No cache-bypass defaults, bulk downloads, prefetch, offline map packs or automated pan tests on the public server. Display this map for interactive selection only. An import uses its own authorized source. Plan alternative OSM tile hosting if usage grows. Public servers provide no availability guarantee.

### Optional Google adapters

Keep these independent of the keyless path. Google 2D tiles use [Map Tiles API sessions](https://developers.google.com/maps/documentation/tile/session_tokens), including `roadmap` and the optional `layerStreetview` coverage overlay. Satellite and hybrid depend on availability. Enter-based [Geocoding](https://developers.google.com/maps/documentation/geocoding/get-api-key) and [Places autocomplete](https://developers.google.com/maps/documentation/places/web-service/place-autocomplete) require separate API enablement and key permissions. Do not infer access from a working 3D Tiles key. Preserve the extension's key override and fallback behavior.

Review [Google terms](https://cloud.google.com/maps-platform/terms), [tile policies](https://developers.google.com/maps/documentation/tile/policies) and [EEA guidance](https://developers.google.com/maps/comms/eea/map-tiles) for each workflow before enabling it. A full-screen opaque map alone does not establish permission to drive third-party imports. For affected EEA projects, restrictions on Street View Tiles with a map include linking, even across views, subject to the stated source exception. Keep unconfirmed combinations unavailable. Determine applicability from the agreement/project, not the clicked country. Protect attribution from cards, respect each source's storage rules and do not assume map/search combinations are interchangeable.

## 6. News and updates

Fetch the public feed from [`https://prochitecture.com/blosm/news/v1/feed.json`](https://prochitecture.com/blosm/news/v1/feed.json). The handoff check returned HTTP 200, `application/json`, 191,956 decoded bytes matching the [example file](map_overlay/feed.example.json) apart from possible line endings. Four JPEG thumbnails decoded from Base64. A conditional GET using the returned ETag and `Cache-Control: max-age=0` returned HTTP 304 with no body. Do not hard-code that ETag, size or sample version.

**The feed server currently advertises a one-year lifetime** via `Cache-Control: max-age=31536000`. Consider changing this JSON resource to `max-age=86400` or a shorter lifetime, keeping validators. Until then, explicitly revalidate the feed on the due check with `Cache-Control: max-age=0` and `If-None-Match` or `If-Modified-Since`. This request policy is specific to the news endpoint. Never copy it to OSM tile requests.

### Version 1 contract

| Field | Meaning |
| --- | --- |
| `schema_version` | Integer 1, independent of the installed Blosm version |
| `latest_blosm_release` | Mandatory single latest stable release, never expires |
| `asset_releases` | Array, currently empty, reserved for future packages |
| `items` | Ordinary cards in editorial order for equal priority |

- Use the linked JSON as the canonical sample. Earlier `releases` and `latest_release` examples are obsolete. Do not ship the earlier fictional test releases as real updates. Keep the example as a documentation/test input, never a permanent runtime fallback.
- Release fields are `version`, `min_blender_version`, `title`, `description`, `changelog_url`, `download_url` and optional `image`. Compare numeric major/minor/patch tuples locally against the installed build and Blender version. Verify the runtime version source against [the manifest](../blender_manifest.toml) in Base and Pro builds. Do not compare strings or floats. If the local build is newer or equal, show no update. Do not infer a downgrade from an unrecognized development suffix.
- Determine severity by the first differing component. From 2.9.0, 3.0.0 is major (prominent illustrated card), 2.10.0 minor (compact feature summary), 2.9.1 patch (small notice). Show installed and available versions, **What's new** and **Get update** links. If a newer Blender is required, explain the minimum and avoid offering an incompatible installation. Links open in the browser only on explicit action. Never install or execute updates.
- Show a pending release first, independent of promotions. Offer dismissal for that version only. Reappear for a different newer version. Use one preference for all release notices and separate preferences for tutorials/showcases and promotions. Badge compact news for unread items or a pending update, with an accessible text hint. A header badge elsewhere in Blender is optional future work.
- **Asset updates** are exclusively for future independently released packages. Do not query legacy `assets.zip`, compare its `version.txt` or require Pro globally. Leave `asset_releases` empty until the new package system defines identity, edition compatibility, installation detection and comparison. Delegate these decisions to that system. Ignore unknown records. Only compatible installed packages with newer versions get update notices. A promotional `asset_package` card never implies an update.
- Each ordinary card uses unique stable `id`, `type`, `title`, `description`, optional `image`, `url`, `button` and integer `priority` (higher first). Support tutorial, video, asset_package, showcase, announcement and promotion. Optional `published` and `expires` can use UTC calendar dates, inclusive start and exclusive end. Use stable IDs for local read/dismiss state. Proposed future context filters such as edition or import type run locally. Keep unknown fields harmless.
- `image` is an embedded `data:image/jpeg;base64,…` string in the current sample. No thumbnail HTTP requests. Check allowed media type, decoded signature, byte limits and actual dimensions before texture allocation. Render malformed images as text-only cards. Decode only visible images, with a bounded cache and lazy disposal. News art never enters saved files.
- Treat input as untrusted. Proposed starting limits are a 2 MiB decoded JSON response, 40 cards, 256 KiB compressed per image, one megapixel per decoded thumbnail, 120 characters per title and 500 per description. Validate before allocating, including decompression limits. Accept only plain text, built-in actions and validated HTTPS destinations on approved hosts. No HTML, arbitrary operators, executable layout, credentials in links or automatic browser launches. Bad individual items should not hide a valid update.

### Refresh and privacy

Open from last validated local data. When enabled and online, refresh on overlay opening if overdue, normally once per 24 hours. Coalesce duplicate opens. Offer **Check for updates** in preferences. Never block startup or the map. On 304 retain the body and advance the check time. If the cache is missing, fetch a full response. Use atomic replacement only after validating the schema and required release. Retain the last good copy on errors, back off on failures, and suppress expired content even offline. Keep cache and dismissal state in user storage outside the checkout and scene.

Honor [Blender online access](https://developer.blender.org/docs/handbook/addons/guidelines/) and expose controls for disabling news and update requests. Document network access in the extension manifest. No news request when all channels are off, except an explicit permitted manual check. Never send Blender or Blosm versions, edition, Prochitecture key, installed assets, locations, search strings, scene data, tracking IDs or provider tokens to the feed. A map tile or search request necessarily discloses information to its own provider. Keep endpoints and credentials isolated. No analytics, account personalization or automatic YouTube requests.

## 7. Runtime constraints and failure handling

1. Compose a single `viewport.session.Surface` with map, controls and cards. `layout` calculates rectangles, `handle` routes events, `tick` does bounded preparation, `draw` paints prepared resources only, and `detach` releases owned work. Reuse `ui.Container`, `Router`, `Painter` and the theme adapter. No HTTP, disk access, base64 parsing, image decoding, scene edits or expensive geometry inside drawing. Make all Blender/GPU calls on the main thread.
2. Follow the [shared admission design, section 8.3](VIEWPORT_FRAMEWORK_PROPOSAL.md#83-future-map-and-content-loading). Before starting independent network services, implement and test the exclusive network lease across competing Blosm import, photo, legacy overlay and viewport paths. Reserve **before** constructing a helper. An explicit import can preempt disposable viewport downloads. Retain the draft, cached map and search text while waiting. A one-time busy check cannot prevent concurrent starts.
3. Within the viewport lease, coordinate a bounded queue using [`DownloadTransport`](../downloads/transport.py). Prioritize explicit searches/point lookups and visible tiles over news. Release the lease when idle, closed, failed or preempted. Never hold it for the lifetime of an idle map. One owner polls each helper. Never share a raw transport between independent `Job` instances. Reuse verified TLS, deadlines, cooldowns, sanitized diagnostics and online-access checks. Ensure provider limits also apply to automatic retries.
4. Existing `poll()` returns identity, bytes and error. Add a backwards-compatible opt-in response metadata path through [worker](../downloads/worker.py) and transport for status, ETag, Last-Modified, Cache-Control, Expires and other necessary cache fields. Handle 304 explicitly, with bounded headers, safe redirect handling and no credential forwarding. Keep current import callers and tests intact. Reuse the production helper instead of starting HTTP threads in Blender.
5. Cap queued requests, reserved bytes, retained response bodies, decodes per tick, decoded pixels, texture bytes and disk use. Start with the shared four-request default or lower per service. Use small payload limits appropriate to tiles and news. Keep thumbnail work below tile priority. No background redraw at idle. Measure worst stalls on rapid wheel/resize and move work out of callbacks if necessary.
6. Use session tickets plus independent view, query, point and feed identities. Layout changes alone must not reject an unchanged valid result. Drop obsolete queued requests and ignore stale replies. The current helper cancels as a unit. Never cancel an unrelated import. Cache tile identity by source, style, layer, zoom and XYZ, excluding keys. Retain visible entries and evict unused ones within the provider's cache policy. Do not pack temporary tiles or cards into a scene or delete borrowed user images.
7. Give map/search errors local retry affordances. Distinguish no matches, offline, timeout, denied access, throttling and unsupported location. A malformed feed or a missing thumbnail must never tear down the map. A late reply after close cannot reopen a surface or alter Blender state.

## 8. Delivery and validation

Implement in independently testable increments. Use the provider-free [example](../viewport/example.py) and [viewport tests](../tests/test_viewport.py) as starting points. Document public APIs and provider registration as they land.

| Stage | Acceptance check |
| --- | --- |
| 1. Shared controls and mock map | In an empty scene type, paste, select and navigate results with keyboard/mouse. Verify focus, nested Esc, capture, clipping, theme, scale and resizing. Regress ordinary photos, panoramas and the existing close shortcut. |
| 2. Map and network foundation | Pure round trips at center, poles of the display domain, exact tile boundaries, high zoom and nonzero canvas offsets. Test pan, pointer-anchored zoom, opaque placeholders, cache reuse, source change, out-of-order replies, budgets, admission and cancellation against local fixtures. |
| 3. Area mode | Test every supported extent caller, invalid and reversed inputs, dateline rejection, redraw/move/resize, approximate dimensions, Apply/undo, cancel, changes to sidebar fields, scene switch and file load. Preserve selection, active collection, camera, cursor and origin. |
| 4. Search | Test coordinate parsing, real-format fixture bounds, Unicode and repeated queries, no requests on public Nominatim keystrokes, explicit search, throttling, provider switching, stale replies, unavailable keys and session cancellation. Test autocomplete with a supporting mock. |
| 5. News | Test the checked-in sample, all three layouts, blank/expired feed, offline startup, 200/304, long cache lifetime, failure recovery, oversized images, malicious links, independent preferences, version comparisons, dismissal and empty asset updates. Verify no scene growth, unsolicited link opening or feed telemetry. |
| 6. Point mode and optional integrations | Test click versus drag, miss, retry, replacement, cancellation, unchanged extent and exactly one successful viewer handoff. Test with a mock before any authorized Google integration. |
| 7. Release checks | Run relevant regression suites on supported Blender versions and available GPU backends. Inspect screenshots at wide, tall, compact and high DPI sizes. Record peak memory, worst tick, responsiveness, network counts, helper cleanup and behavior across repeated open/close, save and undo. |

Use synthetic tiles, recorded test responses and a local HTTP server for automated traffic, stalls and error injection. Do not run load tests on community infrastructure. Reserve real-provider checks for limited interactive use consistent with the relevant policies. Store test artifacts under the workspace artifacts root, separate from committed documentation.

**The first milestone is a usable OSM/Nominatim area selector with the real shared viewport, a local test service and the sample feed.** Then verify approved live endpoints. The default path must work without the optional Google extension, future packaging system or Prochitecture account.
