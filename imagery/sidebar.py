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
