"""Blender-only settings and publication boundary."""
from pathlib import Path
import bpy
from .. import viewport
from ..imagery import active_provider
from ..viewport_content.feed import atomic
from .area import Draft
from .cache import Cache
from .sources import maps

_area_source = None
AREA_SOURCE_FILE = 'area-source.txt'


def preferences():
    entry = bpy.context.preferences.addons.get(__package__.rsplit('.',1)[0])
    return entry.preferences if entry else None


def storage(*,create=True):
    path = bpy.utils.user_resource('CONFIG',path='blosm/map',create=create)
    if not path:
        return Path(bpy.app.tempdir)/'blosm-map' if create else None
    return Path(path)


def area_source():
    """Keep the per-user choice separate from scene data and shared tile caches."""
    global _area_source
    if _area_source is None:
        _area_source = maps.default.id
        try:
            root = storage(create=False)
            if root:
                with (root/AREA_SOURCE_FILE).open('rb') as f:
                    value = f.read(64)
                # Registered source IDs are at most 63 ASCII characters.
                if 0<len(value)<64:
                    _area_source = value.decode('ascii')
        except (OSError,ValueError,RuntimeError):
            pass
    return _area_source


def remember_area_source(key):
    global _area_source
    if key==_area_source:
        return
    _area_source = key
    try:
        atomic(storage()/AREA_SOURCE_FILE,key.encode('ascii'))
    except (OSError,ValueError,RuntimeError):
        pass  # Still remember the selection for this Blender session.


def data_storage(prefs):
    """Return a map directory only under an existing Blosm data root."""
    directory = getattr(prefs,'dataDir','').strip()
    if directory:
        try:
            root = Path(bpy.path.abspath(directory))
            if root.is_absolute() and root.is_dir():
                return root/'map'
        except (OSError,ValueError,RuntimeError):
            pass


def tile_cache(prefs):
    path = data_storage(prefs)
    if path:
        cache = Cache(path)
        if cache.db is not None:
            return cache
    return Cache(storage())


def target(settings):
    kind = settings.dataType
    if kind == 'mapillary':
        provider = active_provider(settings)
        if getattr(provider,'uses_extent',False):
            return kind,provider
    elif kind == 'osm':
        if settings.osmSource != 'file' or settings.coordinatesAsFilter:
            return kind,settings.osmSource
    elif kind == 'overlay':
        if not bpy.data.objects.get(settings.terrainObject):
            return kind,settings.overlayType
    elif kind in ('terrain','3d-tiles'):
        return kind,settings.threedTilesSource if kind=='3d-tiles' else None
    return None


def area_session(scene):
    session = viewport.current()
    if (session and not session.closed and session.scene == scene
            and isinstance(getattr(session.surface,'draft',None),Draft)):
        return session


def extent_changed(settings, context):
    """RNA updates also cover Paste, From active and scripted edits."""
    session = area_session(settings.id_data)
    if session:
        session.surface.panel_edit(settings)


def accept_area(session):
    """Finish the live selection before an import captures its settings."""
    if not session.valid():
        return 'The map view has changed. Reopen the map.'
    error = session.surface.validation()
    if not error:
        session.request_close('APPLIED')
    return error


class BLOSM_OT_ApplyMapExtent(bpy.types.Operator):
    bl_idname = 'blosm.apply_map_extent'
    bl_label = 'Confirm map selection'
    bl_description = 'Keep the current coordinates and close the map'
    bl_options = {'UNDO','INTERNAL'}

    def execute(self, context):
        session = area_session(context.scene)
        if not session:
            return {'CANCELLED'}
        error = accept_area(session)
        if error:
            self.report({'WARNING'}, error)
            return {'CANCELLED'}
        return {'FINISHED'}
