"""Scene-local index of cameras with provider-owned backgrounds.

Build lazily for saved files. Subsequent slider events visit only cameras
with backgrounds. Keep object references, never individual RNA slots, so
replacing the image, copying camera data or removing a slot is safe.
"""
from bpy.app.handlers import persistent

from . import opacity, providers
from .. import viewport
from ..progressive import blender as runtime

_index = {}


@persistent
def reset(*_args):
    _index.clear()


def track(scene, obj):
    cameras = _index.get(scene.as_pointer())
    if cameras is not None:
        cameras[obj.as_pointer()] = obj


def _discover(scene):
    return {obj.as_pointer(): obj for obj in scene.objects
            if obj.type == 'CAMERA' and obj.data.background_images}


def sync_opacity(scene):
    alpha = opacity(scene)
    key = scene.as_pointer()
    if key not in _index:
        _index[key] = _discover(scene)
    cameras = _index[key]
    owners = [p.owns_background for p in providers() if hasattr(p, 'owns_background')]
    for identity, obj in tuple(cameras.items()):
        try:
            if scene.objects.get(obj.name) == obj and obj.type == 'CAMERA' and obj.data.background_images:
                for slot in obj.data.background_images:
                    if slot.image and any(owns(slot.image) for owns in owners):
                        slot.alpha = alpha
                continue
        except ReferenceError:
            pass
        del cameras[identity]
    session = viewport.current()
    if session is not None and session.scene == scene:
        session.invalidate()
    runtime.redraw()
