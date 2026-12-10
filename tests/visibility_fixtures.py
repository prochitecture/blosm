"""Local test scene builders. Call only from a factory-startup test process."""
import math

import bpy


def setup_scene():
    scene = bpy.context.scene
    scene.render.resolution_x = scene.render.resolution_y = 1000
    scene.render.pixel_aspect_x = scene.render.pixel_aspect_y = 1.
    mesh = scene.objects['Cube'].data
    for obj in list(scene.objects):
        bpy.data.objects.remove(obj, do_unlink=True)
    return scene, mesh


def box(col, mesh, name, location, scale=(2.,1.,2.), tagged=True):
    obj = bpy.data.objects.new(name, mesh)
    obj.location = location
    obj.scale = scale
    if tagged:
        obj['building'] = 'yes'
    col.objects.link(obj)
    return obj


def camera(col, name, location=(0.,0.,2.), data=None):
    if data is None:
        data = bpy.data.cameras.new(name)
        data.lens = 36.
        data.sensor_width = 36.
    obj = bpy.data.objects.new(name, data)
    obj.location = location
    obj.rotation_euler = (math.pi/2, 0., 0.)
    col.objects.link(obj)
    return obj


def active(obj):
    layer = bpy.context.view_layer
    layer.update()
    for selected in bpy.context.selected_objects:
        selected.select_set(False)
    obj.select_set(True)
    layer.objects.active = obj


def grid(scene, mesh, count):
    group = bpy.data.collections.new('Synthetic city')
    side = math.ceil(math.sqrt(count))
    for i in range(count):
        x, y = i%side, i//side
        north = (y-side//2)*3.6
        north += 6. if north >= 0. else -6.
        box(group, mesh, 'Block', ((x-side//2)*3.6, north, 2.), (1.,1.,2.))
    scene.collection.children.link(group)
    view = camera(scene.collection, 'Source')
    view['mapillary_image_id'] = '9007199254740993123'
    view['mapillary_camera_model'] = 'perspective'
    view['mapillary_camera_parameters'] = '[0.85, -0.035, 0.005]'
    view['mapillary_upright_width'], view['mapillary_upright_height'] = 2048, 1536
    active(view)
    return view, group
