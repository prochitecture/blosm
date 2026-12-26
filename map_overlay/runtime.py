"""Blender-only settings and publication boundary."""
from pathlib import Path
import bpy
from .. import viewport
from ..imagery import active_provider
from .area import Draft
from .cache import Cache


def preferences():
    entry = bpy.context.preferences.addons.get(__package__.rsplit('.',1)[0])
    return entry.preferences if entry else None


def storage():
    path = bpy.utils.user_resource('CONFIG',path='blosm/map',create=True)
    if not path:
        return Path(bpy.app.tempdir)/'blosm-map'
    return Path(path)


def tile_cache(prefs):
    """Prefer the existing Blosm data directory, independently of news storage."""
    directory = getattr(prefs,'dataDir','').strip()
    if directory:
        try:
            root = Path(bpy.path.abspath(directory))
            if root.is_absolute() and root.is_dir():
                cache = Cache(root/'map')
                if cache.db is not None:
                    return cache
        except (OSError,ValueError,RuntimeError):
            pass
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
