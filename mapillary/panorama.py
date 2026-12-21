"""Mapillary entry points into the shared camera viewer."""
import bpy
from .. import imagery
from ..imagery import photos
from ..imagery.panorama import CameraViewer
from . import photo
from .provider import provider

is_panorama = provider.is_panorama


def Panorama(obj):
    """Existing direct entry point for an immersive view."""
    photos.clear_pending()
    return CameraViewer(provider, obj, immersive=True)


class BLOSM_OT_ViewMapillaryPanorama(bpy.types.Operator):
    bl_idname='blosm.view_mapillary_panorama'
    bl_label='View Mapillary panorama'
    bl_description='Look around a 360-degree photo; Esc exits while keeping your view'
    @classmethod
    def poll(cls,context):
        return context.mode=='OBJECT' and is_panorama(photo.imported_camera(context))
    def execute(self,context):
        try:
            imagery.open_camera(context, provider, photo.imported_camera(context))
            return {'FINISHED'}
        except Exception as exc:
            self.report({'ERROR'},str(exc))
            return {'CANCELLED'}


def register(): bpy.utils.register_class(BLOSM_OT_ViewMapillaryPanorama)
def unregister(): bpy.utils.unregister_class(BLOSM_OT_ViewMapillaryPanorama)
