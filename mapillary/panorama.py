"""Mapillary entry points into the shared camera viewer."""
import bpy
from .. import viewport, imagery
from ..imagery.panorama import CameraViewer
from . import photo
from .provider import provider

is_panorama = provider.is_panorama


def Panorama(obj):
    """Existing direct entry point for an immersive view."""
    photo.clear_pending()
    return CameraViewer(provider, obj, immersive=True)


def browse_photo(context, obj, area):
    """Attach controls to an ordinary photo opened by the explicit panel action."""
    if bpy.app.background or area is None or area.spaces.active.region_quadviews:
        return
    with context.temp_override(area=area, region=next(r for r in area.regions if r.type=='WINDOW')):
        photo.clear_pending()
        imagery.open_camera(bpy.context, provider, obj, displayed=True)


class BLOSM_OT_ViewMapillaryPanorama(bpy.types.Operator):
    bl_idname='blosm.view_mapillary_panorama'
    bl_label='View Mapillary panorama'
    bl_description='Look around a 360-degree photo; Esc exits while keeping your view'
    @classmethod
    def poll(cls,context):
        return context.mode=='OBJECT' and is_panorama(photo.imported_camera(context))
    def execute(self,context):
        try:
            viewport.open(context,Panorama(photo.imported_camera(context)))
            return {'FINISHED'}
        except Exception as exc:
            self.report({'ERROR'},str(exc))
            return {'CANCELLED'}


def register(): bpy.utils.register_class(BLOSM_OT_ViewMapillaryPanorama)
def unregister(): bpy.utils.unregister_class(BLOSM_OT_ViewMapillaryPanorama)
