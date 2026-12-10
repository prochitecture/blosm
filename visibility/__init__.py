"""Building visibility. The geometry module is usable outside Blender."""


def register():
    from . import blender, mapillary
    blender.register(mapillary)


def unregister():
    from . import blender
    blender.unregister()
