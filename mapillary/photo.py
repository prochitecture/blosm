"""On-demand, packed Mapillary photos through the shared import controller."""
import hashlib
from pathlib import Path
import tempfile
import time
from urllib.parse import urlencode

import bpy
from bpy.app.handlers import persistent

from ..downloads import Request
from ..downloads.diagnostics import redact_text
from ..downloads.transport import DownloadTransport
from ..progressive import blender as runtime
from ..progressive.core import Job
from .credentials import get_token
from .tiles import identifier
from .photo_data import photo_url, image_info

MAX_BYTES = 32 * 1024 * 1024
pending = None


def opacity(scene):
    """Shared photo/panorama opacity as a shader/background fraction."""
    return scene.blosm.mapillaryPhotoOpacity / 100.


def set_opacity(scene, value):
    scene.blosm.mapillaryPhotoOpacity = max(0., min(100., float(value) * 100.))


def sync_opacity(scene):
    """Refresh existing Mapillary backgrounds; unopened photos read on display.

    One scene setting persists with the project, independent of which camera or
    image type is being viewed. User-created backgrounds retain their own alpha.
    """
    alpha = opacity(scene)
    for obj in scene.objects:
        if obj.type == 'CAMERA':
            for background in obj.data.background_images:
                if background.image and background.image.get('mapillary_photo_source') == 'Mapillary':
                    background.alpha = alpha
    from .. import viewport
    session = viewport.current()
    if session is not None and session.scene == scene:
        session.invalidate()
    runtime.redraw()


def imported_camera(context):
    obj = context.view_layer.objects.active
    try:
        if (obj is not None and obj.type == 'CAMERA' and obj.name in context.scene.objects
                and 'mapillary_metadata' in obj and 'mapillary_orientation_source' in obj):
            identifier(obj.get('mapillary_image_id'))
            return obj
    except (ValueError, ReferenceError):
        pass
    return None


def cached_image(image_id):
    image_id = identifier(image_id)
    for image in bpy.data.images:
        if (image.get('mapillary_photo_source') == 'Mapillary'
                and not image.get('mapillary_rectification')
                and image.get('mapillary_image_id') == image_id
                and (image.has_data or image.packed_file is not None)
                and min(image.size) > 0):
            return image
    return None


def view_area(context):
    if context.area is not None and context.area.type == 'VIEW_3D':
        return context.area
    if context.window is not None:
        return next((area for area in context.window.screen.areas if area.type == 'VIEW_3D'),None)
    return None


def photo_background(obj):
    return next((bg for bg in obj.data.background_images
                 if bg.image and bg.image.get('mapillary_photo_source') == 'Mapillary'), None)


def private_camera_data(obj):
    # Camera background slots are shared by all objects using this datablock.
    if obj.data.users-int(obj.data.use_fake_user) > 1:
        obj.data = obj.data.copy()


def switch_photo(context, obj, image, area):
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
    shown, background = data.show_background_images, photo_background(obj)
    if background:
        saved = {k:getattr(background,k) for k in (
            'image','alpha','show_background_image','display_depth','frame_method',
            'rotation','scale','use_flip_x','use_flip_y')}
        saved['offset'] = tuple(background.offset)
    count = len(data.background_images)
    try:
        show_photo(context,obj,image,area)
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


def show_photo(context, obj, image, area=None):
    """Set the requested render camera and fill its frame without stretching."""
    area = area or view_area(context)
    if obj.name not in context.scene.objects or obj.type != 'CAMERA':
        raise RuntimeError('The Mapillary camera was deleted or unlinked')
    if area is None or area.type != 'VIEW_3D':
        raise RuntimeError('Open a 3D View to view the Mapillary photo')
    width, height = image.size
    if not width or not height:
        raise RuntimeError('The Mapillary photo has no image data')
    from .rectification import current_image
    image = current_image(obj, image)
    private_camera_data(obj)
    camera = obj.data
    background = photo_background(obj)
    if background is None:
        background = camera.background_images.new()
    background.alpha = opacity(context.scene)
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
    area.tag_redraw()


def load_photo(content, image_id, creator):
    width, height, orientation = image_info(content)
    image = None
    try:
        # Blender loads files, not byte buffers. Keep the transient file in its
        # configured temporary directory, pack it, then remove the directory.
        with tempfile.TemporaryDirectory(prefix='blosm-mapillary-',dir=bpy.app.tempdir) as folder:
            path = Path(folder)/'photo'
            path.write_bytes(content)
            image = bpy.data.images.load(str(path),check_existing=False)
            if tuple(image.size) != (width,height):
                raise ValueError('Mapillary photo dimensions do not match its header')
            if orientation != 1:
                # Blender JPEG decoding ignores EXIF. Normalize the downloaded
                # JPEG's own orientation once, never the original API EXIF tag.
                import numpy as np
                pixels = np.empty(width*height*4,dtype=np.float32)
                image.pixels.foreach_get(pixels)
                top = pixels.reshape(height,width,4)[::-1]
                transforms = {2:lambda a:a[:,::-1],3:lambda a:a[::-1,::-1],
                              4:lambda a:a[::-1],5:lambda a:a.transpose(1,0,2),
                              6:lambda a:np.rot90(a,-1),
                              7:lambda a:a.transpose(1,0,2)[::-1,::-1],
                              8:lambda a:np.rot90(a,1)}
                upright = transforms[orientation](top)
                corrected = bpy.data.images.new('Mapillary photo '+image_id,
                                                width=upright.shape[1],height=upright.shape[0])
                try:
                    corrected.colorspace_settings.name = image.colorspace_settings.name
                    corrected.alpha_mode = image.alpha_mode
                    corrected.pixels.foreach_set(np.ascontiguousarray(upright[::-1]).ravel())
                    corrected.pack()
                except Exception:
                    bpy.data.images.remove(corrected)
                    raise
                bpy.data.images.remove(image)
                image = corrected
            else:
                image.pack()
        image.name = 'Mapillary photo '+image_id
        image.filepath_raw = ''
        image.use_fake_user = True
        image['mapillary_photo_source'] = 'Mapillary'
        image['mapillary_image_id'] = image_id
        image['mapillary_creator'] = creator
        image['mapillary_license'] = 'CC-BY-SA'
        return image
    except Exception:
        if image is not None and image.name in bpy.data.images:
            bpy.data.images.remove(image)
        raise


class PhotoImport:
    def __init__(self,context,obj,token,*,transport=None,activate=True,report_result=True,browse=False):
        if not token or any(c.isspace() for c in token):
            raise ValueError('Set a valid Mapillary client access token in Blosm preferences')
        self.scene, self.view_layer = context.scene, context.view_layer
        self.obj, self.area, self.window = obj, view_area(context), context.window
        self.image_id = identifier(obj.get('mapillary_image_id'))
        self.headers = {'Authorization':'OAuth '+token}
        self.auth_scope = hashlib.sha256(token.encode()).hexdigest()
        self.revision = 0
        self.phase = 'Downloading photo metadata…'
        self.image = None
        self.result_error = None
        self.activate,self.report_result = activate,report_result
        self.browse = browse
        self.displayed = False
        self.transport = transport if transport is not None else DownloadTransport(
            max_requests=1,max_bytes=MAX_BYTES,max_buffer_bytes=MAX_BYTES)
        self.job = Job(self.steps(),self.transport,validate=self.validate)

    def validate(self):
        try:
            if (self.obj.type == 'CAMERA' and self.scene.objects.get(self.obj.name) == self.obj
                    and identifier(self.obj.get('mapillary_image_id')) == self.image_id):
                return
        except (ReferenceError,ValueError):
            pass
        raise RuntimeError('The Mapillary camera was deleted, unlinked or changed')

    def steps(self):
        query = urlencode({'image_ids':self.image_id,'fields':'id,thumb_2048_url,creator'})
        content = yield Request('https://graph.mapillary.com/images?'+query,
                                headers=self.headers,auth_scope=self.auth_scope,decode_gzip=True)
        url, creator = photo_url(content,self.image_id)
        content = None
        self.phase = 'Downloading photo…'
        # Signed CDN URLs carry their own authorization. Never forward OAuth.
        content = yield Request(url,decode_gzip=True)
        self.validate()
        image = load_photo(content,self.image_id,redact_text(creator,headers=self.headers))
        try:
            if self.window is None or self.window not in list(bpy.context.window_manager.windows):
                raise RuntimeError('The photo view window was closed')
            with bpy.context.temp_override(window=self.window,scene=self.scene,view_layer=self.view_layer):
                # A download must not steal the view back after the user has
                # selected a different camera (possibly queuing its photo).
                if self.activate and self.view_layer.objects.active == self.obj:
                    show_photo(bpy.context,self.obj,image,self.area)
                    self.displayed = True
        except Exception:
            bpy.data.images.remove(image)
            raise
        self.image = image
        self.revision += 1

    @property
    def status(self):
        return 'Mapillary: '+self.phase

    def cancel(self):
        self.job.cancel()

    def finish(self,silent=False):
        self.result_error = redact_text(self.job.error,headers=self.headers) if self.job.error else None
        self.headers.clear()
        if not silent and self.browse and self.displayed and not self.job.error and not self.job.cancelled:
            from .. import viewport
            from .panorama import browse_photo
            # Start after publication and its undo checkpoint. Never replace
            # another viewer that opened while this initial photo was loading.
            if (viewport.current() is None and self.scene.camera == self.obj
                    and self.view_layer.objects.active == self.obj and self.area in list(self.window.screen.areas)):
                try:
                    browse_photo(bpy.context,self.obj,self.area)
                except RuntimeError as error:
                    runtime.notify('WARNING', 'Mapillary navigation unavailable: '+str(error))
        if not silent and self.report_result:
            if self.job.error:
                runtime.notify_result('ERROR','Mapillary photo failed: '+self.result_error)
            elif self.job.cancelled:
                runtime.notify_result('INFO','Mapillary photo download cancelled')
            elif not self.browse:
                runtime.notify_result('INFO','Mapillary photo loaded')

    def run_blocking(self):
        while not self.job.done:
            self.job.step()
            if self.job.waiting:
                time.sleep(.001)
        self.finish()
        return self.job.error is None


def start_download(context,obj):
    from ..app.blender import app
    prefs = context.preferences.addons.get(app.addonName)
    token = get_token(prefs.preferences.mapillaryAccessToken if prefs else '')
    task = None
    try:
        task = PhotoImport(context,obj,token,browse=not bpy.app.background)
        if bpy.app.background:
            return task.run_blocking()
        runtime.start(task,context)
        return True
    except Exception as error:
        if task is not None:
            task.cancel()
        raise RuntimeError(redact_text(error,headers={'Authorization':'OAuth '+token} if token else {})) from None


@persistent
def clear_pending(*_args):
    global pending
    pending = None
    if bpy.app.timers.is_registered(_pending_tick):
        bpy.app.timers.unregister(_pending_tick)


def _pending_tick():
    item = pending
    if item is None:
        return None
    window,scene,layer,area,obj = item
    try:
        if (window not in list(bpy.context.window_manager.windows) or area not in list(window.screen.areas)
                or area.type != 'VIEW_3D'
                or scene.objects.get(obj.name) != obj or layer.objects.active != obj):
            clear_pending()
            runtime.redraw()
            return None
        if runtime.is_busy() or window.scene != scene or window.view_layer != layer or bpy.context.mode != 'OBJECT':
            return .1
        clear_pending()
        # A background file can contain saved areas with no initialized UI
        # region types. Let Blender execute headless operators without a HUD.
        owner = {} if bpy.app.background else {'area':area}
        with bpy.context.temp_override(window=window,scene=scene,view_layer=layer,**owner):
            # Cached activation is a scene change too: preserve the operator's
            # ordinary undo step instead of mutating the camera from this timer.
            bpy.ops.blosm.view_mapillary_photo('EXEC_DEFAULT',True)
    except Exception as error:
        clear_pending()
        runtime.notify_result('ERROR','Mapillary photo failed: '+str(error))
    runtime.redraw()
    return None


class BLOSM_OT_ViewMapillaryPhoto(bpy.types.Operator):
    bl_idname = 'blosm.view_mapillary_photo'
    bl_label = 'View Mapillary photo'
    bl_description = 'View this Mapillary camera with its photo; download once and reuse the packed image'
    bl_options = {'REGISTER','UNDO'}

    @classmethod
    def poll(cls,context):
        from .panorama import is_panorama
        camera = imported_camera(context)
        return context.mode == 'OBJECT' and camera is not None and not is_panorama(camera)

    def execute(self,context):
        global pending
        from .. import viewport
        session=viewport.current()
        if session is not None: session.request_close('REPLACED')
        obj = imported_camera(context)
        try:
            image = cached_image(obj['mapillary_image_id'])
            if image is not None:
                clear_pending()
                show_photo(context,obj,image)
                from .panorama import browse_photo
                browse_photo(context,obj,view_area(context))
                return {'FINISHED'}
            if runtime.is_busy():
                clear_pending()
                pending = (context.window,context.scene,context.view_layer,view_area(context),obj)
                bpy.app.timers.register(_pending_tick,first_interval=.1)
                self.report({'INFO'},'Photo queued until the current Blosm import finishes or is cancelled')
                runtime.redraw()
                return {'FINISHED'}
            return {'FINISHED'} if start_download(context,obj) else {'CANCELLED'}
        except Exception as error:
            self.report({'ERROR'},str(error))
            return {'CANCELLED'}


class BLOSM_OT_CancelMapillaryPhoto(bpy.types.Operator):
    bl_idname = 'blosm.cancel_mapillary_photo'
    bl_label = 'Cancel queued photo'

    def execute(self,context):
        clear_pending()
        runtime.redraw()
        return {'FINISHED'}


def register():
    from .rectification import BLOSM_OT_MapillaryLens
    bpy.utils.register_class(BLOSM_OT_MapillaryLens)
    bpy.utils.register_class(BLOSM_OT_ViewMapillaryPhoto)
    bpy.utils.register_class(BLOSM_OT_CancelMapillaryPhoto)
    for handlers in (bpy.app.handlers.load_pre,bpy.app.handlers.undo_pre,bpy.app.handlers.redo_pre):
        handlers.append(clear_pending)


def unregister():
    from .rectification import BLOSM_OT_MapillaryLens
    clear_pending()
    for handlers in (bpy.app.handlers.load_pre,bpy.app.handlers.undo_pre,bpy.app.handlers.redo_pre):
        if clear_pending in handlers:
            handlers.remove(clear_pending)
    bpy.utils.unregister_class(BLOSM_OT_CancelMapillaryPhoto)
    bpy.utils.unregister_class(BLOSM_OT_ViewMapillaryPhoto)
    bpy.utils.unregister_class(BLOSM_OT_MapillaryLens)
