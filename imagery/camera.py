"""Native photo backgrounds and atomic Blender camera handoff."""


import bpy
from .backgrounds import track


def private_camera_data(obj):
    # Camera background slots are shared by all objects using this datablock.
    if obj.data.users-int(obj.data.use_fake_user) > 1:
        obj.data = obj.data.copy()


def switch_photo(provider, context, obj, image, area):
    """Commit a viewer step, rolling back owned changes on a failed handoff.

    Only the settled target reaches this function. The caller owns the temporary
    perspective view, visibility lease and undo boundary. No global undo or
    selection operator is appropriate here.
    """
    scene, layer, space = context.scene, context.view_layer, area.spaces.active
    render, rv = scene.render, space.region_3d
    previous, active = scene.camera, layer.objects.active
    selected = obj.select_get(view_layer=layer)
    dimensions = render.resolution_x, render.resolution_y, render.pixel_aspect_x, render.pixel_aspect_y
    view = rv.view_perspective, rv.view_camera_zoom, tuple(rv.view_camera_offset)
    local, camera, overlays = space.use_local_camera, space.camera, space.overlay.show_overlays
    data = obj.data
    shown, background = data.show_background_images, provider.background(obj)
    if background:
        saved = {k:getattr(background,k) for k in (
            'image','alpha','show_background_image','display_depth','frame_method',
            'rotation','scale','use_flip_x','use_flip_y')}
        saved['offset'] = tuple(background.offset)
    count = len(data.background_images)
    try:
        provider.show_photo(context,obj,image,area)
        rv.update()
    except Exception:
        if obj.data != data:
            copy = obj.data
            obj.data = data
            if not copy.users:
                bpy.data.cameras.remove(copy)
        else:
            if background:
                for k, value in saved.items():
                    setattr(background,k,value)
            elif len(data.background_images) > count:
                data.background_images.remove(data.background_images[-1])
            data.show_background_images = shown
        scene.camera = previous
        render.resolution_x, render.resolution_y, render.pixel_aspect_x, render.pixel_aspect_y = dimensions
        layer.objects.active = active
        obj.select_set(selected,view_layer=layer)
        space.use_local_camera, space.overlay.show_overlays = local, overlays
        if local:
            space.camera = camera
        rv.view_perspective, rv.view_camera_zoom, rv.view_camera_offset = view
        rv.update()
        raise


def show_photo(provider, context, obj, image, area=None):
    """Set the requested render camera and fill its frame without stretching."""
    area = area or context.area
    if obj.name not in context.scene.objects or obj.type != 'CAMERA':
        raise RuntimeError('The camera was deleted or unlinked')
    if area is None or area.type != 'VIEW_3D':
        raise RuntimeError('Open a 3D View to view the photo')
    width, height = image.size
    if not width or not height:
        raise RuntimeError('The photo has no image data')
    image = provider.current_image(obj, image)
    private_camera_data(obj)
    camera = obj.data
    background = provider.background(obj)
    if background is None:
        background = camera.background_images.new()
    background.alpha = provider.opacity(context.scene)
    background.image = image
    background.show_background_image = True
    background.display_depth = 'FRONT'
    background.frame_method = 'FIT'
    background.offset = (0.,0.)
    background.rotation = 0.
    background.scale = 1.
    background.use_flip_x = background.use_flip_y = False
    camera.show_background_images = True
    scene = context.scene
    scene.camera = obj
    scale = max(1,(4+min(width,height)-1)//min(width,height))
    scene.render.resolution_x, scene.render.resolution_y = width*scale, height*scale
    scene.render.pixel_aspect_x = scene.render.pixel_aspect_y = 1.
    context.view_layer.objects.active = obj
    obj.select_set(True)
    space = area.spaces.active
    space.use_local_camera = False
    space.overlay.show_overlays = True
    for region in space.region_quadviews or (space.region_3d,):
        region.view_perspective = 'CAMERA'
        region.view_camera_offset = (0.,0.)
        region.view_camera_zoom = 0.
    track(scene, obj)
    area.tag_redraw()
