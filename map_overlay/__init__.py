"""Native map entry points and independent provider registries."""
from .geo import GeoBounds, GeoPoint
from .sources import register_source, unregister_source, sources, register_layer, unregister_layer


def open_area(context, **options):
    from .. import viewport
    from .surface import Map
    return viewport.open(context, Map(**options))


def open_point(context, deliver, *, resolve=None, source='osm', layer='', provider=None, center=None):
    """Deliver (context, GeoPoint) after close, or the result of a resolver generator."""
    from .. import viewport
    from .point import Point
    from .surface import Map
    surface = Map(source=source,layer=layer,point=Point(deliver,resolve),provider=provider,center=center)
    return viewport.open(context,surface)
