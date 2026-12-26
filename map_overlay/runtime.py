"""Blender-only settings and publication boundary."""
from dataclasses import astuple
from pathlib import Path
import bpy
from .. import viewport
from ..imagery import active_provider
from .area import stored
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


class BLOSM_OT_ApplyMapExtent(bpy.types.Operator):
    bl_idname = 'blosm.apply_map_extent'
    bl_label = 'Select Blosm area'
    bl_options = {'UNDO','INTERNAL'}

    def execute(self, context):
        session = viewport.current()
        if (not session or session.closed or not session.valid() or session.scene != context.scene
                or not getattr(session.surface,'applying',False)):
            return {'CANCELLED'}
        surface = session.surface
        settings = session.scene.blosm
        if surface.validation():
            return {'CANCELLED'}
        settings.minLon,settings.minLat,settings.maxLon,settings.maxLat = astuple(stored(surface.draft.bounds))
        session.request_close('APPLIED')
        return {'FINISHED'}
