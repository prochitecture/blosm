"""Optional provider controls. Coordinate storage belongs to the provider."""
from .geography import CAMERA_HEIGHT
from .registry import selected


def draw_placement_settings(layout, context):
    layout.box().prop_search(context.scene.blosm, 'terrainObject', context.scene, 'objects')
    layout.label(text='Camera height above terrain or Z=0')
    layout.label(text=f'{CAMERA_HEIGHT:g} m (estimated)')


def draw_point_settings(layout, context, location):
    layout.prop(location, 'latitude')
    layout.prop(location, 'longitude')
    draw_placement_settings(layout, context)


def can_open_point(context, provider):
    return (hasattr(context.scene, 'blosm') and selected(context, provider.id)
            and context.mode == 'OBJECT' and context.area is not None
            and context.area.type == 'VIEW_3D')


def open_point(operator, context, provider, location):
    """Use the provider's source factory and report its user-facing errors."""
    from . import open_tiled
    from .pyramid import validate_location
    if not can_open_point(context, provider):
        return {'CANCELLED'}
    try:
        lat, lon = validate_location((location.latitude, location.longitude))
        source = provider.create_source(context, lat, lon)
        open_tiled(context, provider, source)
    except (RuntimeError, ValueError) as exc:
        operator.report({'ERROR'}, str(exc))
        return {'CANCELLED'}
    return {'FINISHED'}


class ResolvedSource:
    """Reuse the exact metadata and session returned for the selected point."""
    def __init__(self, source, first):
        self.source,self.first = source,first

    def __getattr__(self, key):
        return getattr(self.source,key)

    def describe(self, target):
        if target is None and self.first is not None:
            first,self.first = self.first,None
            return first
        return (yield from self.source.describe(target))


def open_point_map(context, provider, *, source, layer='', center=None):
    """Opt-in only. The extension approves the source and owns its map action."""
    import bpy
    from . import open_tiled
    from .pyramid import Panorama
    from .. import map_overlay
    from ..map_overlay.sources import maps
    if (not can_open_point(context,provider) or source not in maps.entries or
            not getattr(provider,'allows_map',lambda *_:False)(context,source,layer)):
        raise ValueError('This imagery provider does not support the requested map')

    def lookup(point):
        if not provider.allows_map(bpy.context,source,layer):
            return None
        original = provider.create_source(bpy.context,point.lat,point.lon)
        first = yield from original.describe(None)
        if not isinstance(first,Panorama):
            return None
        return ResolvedSource(original,first)

    def show(context, result):
        if can_open_point(context,provider) and provider.allows_map(context,source,layer):
            open_tiled(context,provider,result)

    return map_overlay.open_point(context,show,resolve=lookup,source=source,
                                  layer=layer,provider=provider,center=center)
