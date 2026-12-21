"""Mapillary-specific image identities, pose interpretation, acquisition and UI."""
import bpy
from ..imagery import CameraProvider, draw_placement_settings
from ..imagery import photos
from . import photo, navigation
from .tiles import identifier


class Mapillary(CameraProvider):
    id = 'mapillary'
    name = 'Mapillary'
    credit = 'Mapillary · CC-BY-SA'
    uses_extent = progressive = True
    capture = staticmethod(navigation.capture)
    matches = staticmethod(navigation.matches)
    owns_background = staticmethod(photo.owns_background)
    background = staticmethod(photo.photo_background)
    opacity = staticmethod(photo.opacity)
    set_opacity = staticmethod(photo.set_opacity)

    def key(self, obj):
        return identifier(obj.get('mapillary_image_id'))

    def image_key(self, image):
        return image.get('mapillary_image_id')

    def filters(self, layer):
        return layer.blosm_mapillary_filters.applied

    def is_panorama(self, obj):
        try:
            return (obj is not None and obj.type == 'CAMERA'
                    and isinstance(obj.get('mapillary_camera_model'), str)
                    and obj['mapillary_camera_model'] in {'spherical', 'equirectangular'})
        except ReferenceError:
            return False

    def orientation(self, obj):
        orientation = int(obj.get('mapillary_exif_orientation', 1))
        if orientation not in (1, 3, 6, 8):
            raise RuntimeError('Mirrored EXIF panoramas are not supported')
        if orientation != 1 and obj.get('mapillary_orientation_source') != 'computed_rotation':
            raise RuntimeError('This oriented panorama has no complete rotation metadata')
        return orientation

    def show_photo(self, context, obj, image, area):
        photo.show_photo(context, obj, image, area)

    def current_image(self, obj, image):
        from .rectification import current_image
        return current_image(obj, image)

    def cached_image(self, key):
        return photo.cached_image(key)

    def start_load(self, context, obj):
        return photo.start_download(context, obj, activate=False)

    def start_photo(self, context, obj):
        return photo.start_download(context, obj)

    def open_credit(self, key):
        bpy.ops.wm.url_open(url='https://www.mapillary.com/app/?pKey='+key)

    def caption(self, obj, image):
        return '  ·  '.join(part for part in (navigation.date_label(obj), image.get('mapillary_creator','')) if part)

    def import_data(self, operator, context):
        return operator.importMapillary(context)

    def draw_settings(self, layout, context):
        draw_placement_settings(layout, context)

    def draw_viewer(self, layout, context):
        from . import rectification
        if photos.pending and photos.pending.provider is self and photos.pending.scene == context.scene:
            layout.label(text='Mapillary photo queued until the current import finishes')
            layout.operator('blosm.cancel_mapillary_photo')
        camera = photo.imported_camera(context)
        if camera is not None:
            if self.is_panorama(camera):
                layout.operator('blosm.view_mapillary_panorama', icon='WORLD')
            else:
                layout.operator('blosm.view_mapillary_photo', icon='CAMERA_DATA')
        displayed, image = rectification.displayed_photo(context.scene, context.area)
        if displayed is not None:
            if camera is not None and camera != displayed:
                layout.label(text='Current photo')
            rectification.draw(layout, displayed, image)
        elif camera is None:
            layout.label(text='Select a Mapillary camera', icon='CAMERA_DATA')



provider = Mapillary()
