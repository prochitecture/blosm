"""Ordered provider registration and per-scene selection, safe across add-on reloads."""
import re
from zlib import crc32


_registered = {}
_items = []  # Blender borrows the strings from dynamic enums. Keep strong references.


def providers():
    return tuple(_registered.values())


def active_provider(settings):
    key = settings.get('imageryProviderId')
    return _registered.get(key) or _registered.get('mapillary') or next(iter(_registered.values()), None)


def selected(context, key):
    """The historic import identifier remains part of Blender's saved enum."""
    settings = context.scene.blosm
    provider = active_provider(settings)
    return settings.dataType == 'mapillary' and provider is not None and provider.id == key


def enum_items(settings, context):
    return _items


def enum_get(settings):
    provider = active_provider(settings)
    return _number(provider.id) if provider else 0


def enum_set(settings, value):
    for key, _, _, number in _items:
        if number == value:
            previous = active_provider(settings)
            settings['imageryProviderId'] = key
            if previous and key != previous.id and '.' in __package__:
                from .. import viewport
                current = viewport.current()
                if (current and current.scene == settings.id_data and
                        getattr(current.surface, 'provider', None) is previous):
                    current.close('PROVIDER_CHANGED')
                from .photos import cancel_provider
                cancel_provider(previous, settings.id_data)
                if hasattr(previous, 'deselect'):
                    previous.deselect(settings.id_data)
            return


def _number(key):
    # Stable even if extensions are enabled in a different order next launch.
    return crc32(key.encode('ascii')) & 0x7fffffff


def register_provider(provider):
    if not re.fullmatch('[a-z][a-z0-9_]{0,62}', provider.id) or not provider.name.strip():
        raise ValueError('Expected a stable lowercase provider ID and display name')
    if provider.id in _registered or any(row[-1] == _number(provider.id) for row in _items):
        raise ValueError('Imagery provider ID already in use')
    _registered[provider.id] = provider
    _items.append((provider.id, provider.name, provider.name, _number(provider.id)))


def unregister_provider(key):
    provider = _registered.pop(key, None)
    if provider is None:
        return
    _items[:] = [row for row in _items if row[0] != key]
    if '.' in __package__:
        from .. import viewport
        current = viewport.current()
        if current and getattr(current.surface, 'provider', None) is provider:
            current.close('PROVIDER_DISABLED')
        from .photos import cancel_provider
        cancel_provider(provider)
