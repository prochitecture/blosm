"""On-demand, packed Mapillary photos through the shared import controller."""
import hashlib
from urllib.parse import urlencode

import bpy

from ..imagery import photos, opacity, set_opacity
from ..imagery.camera import private_camera_data
from ..downloads import Request
from ..downloads.diagnostics import redact_text
from ..progressive import blender as runtime
from .credentials import get_token
from .tiles import identifier
from .photo_data import photo_url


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


def owns_background(image):
    return image.get('mapillary_photo_source') == 'Mapillary'


def photo_background(obj):
    return next((bg for bg in obj.data.background_images
                 if bg.image and owns_background(bg.image)), None)


def show_photo(context, obj, image, area=None):
    from ..imagery.camera import show_photo as show
    from .provider import provider
    show(provider, context, obj, image, area or photos.view_area(context))


def load_photo(content, image_id, creator):
    return photos.load_image(content, 'Mapillary photo '+image_id, metadata={
        'mapillary_photo_source': 'Mapillary', 'mapillary_image_id': image_id,
        'mapillary_creator': creator, 'mapillary_license': 'CC-BY-SA'})


class PhotoImport(photos.PhotoTask):
    def __init__(self, context, obj, token, *, transport=None, activate=True,
                 report_result=True, browse=False):
        from .provider import provider
        if not token or any(c.isspace() for c in token):
            raise ValueError('Set a valid Mapillary client access token in Blosm preferences')
        self.auth_scope = hashlib.sha256(token.encode()).hexdigest()
        super().__init__(provider, context, obj, transport, activate=activate,
                         report_result=report_result, browse=browse,
                         headers={'Authorization': 'OAuth '+token})

    def fetch(self):
        query = urlencode({'image_ids':self.image_id,'fields':'id,thumb_2048_url,creator'})
        content = yield Request('https://graph.mapillary.com/images?'+query,
                                headers=self.headers,auth_scope=self.auth_scope,decode_gzip=True)
        url, creator = photo_url(content,self.image_id)
        content = None
        self.phase = 'Downloading photo…'
        # Signed CDN URLs carry their own authorization. Never forward OAuth.
        content = yield Request(url,decode_gzip=True)
        self.validate()
        return load_photo(content, self.image_id, redact_text(creator, headers=self.headers))


def start_download(context, obj, *, activate=True):
    from ..app.blender import app
    prefs = context.preferences.addons.get(app.addonName)
    token = get_token(prefs.preferences.mapillaryAccessToken if prefs else '')
    try:
        task = PhotoImport(context, obj, token, activate=activate, report_result=activate,
                           browse=activate and not bpy.app.background)
        return task.start(context)
    except Exception as error:
        raise RuntimeError(redact_text(error,headers={'Authorization':'OAuth '+token} if token else {})) from None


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
        from .provider import provider
        return photos.request_photo(self, context, provider, imported_camera(context),
                                    bpy.ops.blosm.view_mapillary_photo)


class BLOSM_OT_CancelMapillaryPhoto(bpy.types.Operator):
    bl_idname = 'blosm.cancel_mapillary_photo'
    bl_label = 'Cancel queued photo'

    def execute(self,context):
        photos.clear_pending()
        runtime.redraw()
        return {'FINISHED'}


def register():
    from .rectification import BLOSM_OT_MapillaryLens
    bpy.utils.register_class(BLOSM_OT_MapillaryLens)
    bpy.utils.register_class(BLOSM_OT_ViewMapillaryPhoto)
    bpy.utils.register_class(BLOSM_OT_CancelMapillaryPhoto)


def unregister():
    from .rectification import BLOSM_OT_MapillaryLens
    bpy.utils.unregister_class(BLOSM_OT_CancelMapillaryPhoto)
    bpy.utils.unregister_class(BLOSM_OT_ViewMapillaryPhoto)
    bpy.utils.unregister_class(BLOSM_OT_MapillaryLens)
