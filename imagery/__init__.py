"""Public interface for independent image providers. See README.md."""
from .neighbors import Capture
from .sidebar import draw_placement_settings, draw_point_settings, can_open_point, open_point, open_point_map
from .pyramid import Panorama
from .registry import (active_provider, providers, register_provider, unregister_provider)
from .registry import selected as is_selected

API_VERSION = 1


def opacity(scene):
    """Shared photo/panorama opacity as a shader/background fraction."""
    return scene.blosm.mapillaryPhotoOpacity / 100.


def set_opacity(scene, value):
    scene.blosm.mapillaryPhotoOpacity = max(0., min(100., float(value) * 100.))


def request(url, **options):
    """Create a shared HTTP request without importing the transport in a provider."""
    from ..downloads import Request
    return Request(url, **options)


class CameraProvider:
    """Defaults for providers backed by Blender cameras and complete images."""
    uses_extent = False
    progressive = False

    def filters(self, layer):
        return None

    def orientation(self, obj):
        return 1

    def current_image(self, obj, image):
        return image

    def background(self, obj):
        return next((slot for slot in obj.data.background_images
                     if slot.image and self.image_key(slot.image) is not None), None)

    def show_photo(self, context, obj, image, area):
        from .camera import show_photo
        show_photo(self, context, obj, image, area)

    def start_load(self, context, obj):
        raise RuntimeError("The requested image is unavailable")

    def opacity(self, scene):
        return 1.

    def caption(self, obj, image):
        return ''

    def open_credit(self, key):
        pass


def create_camera(name, position, rotation, *, camera_type='PERSP', lens=50., sensor_height=24.):
    """Return a locked, unlinked camera. Supply a Blender camera-to-world 3x3 matrix."""
    import bpy
    from mathutils import Matrix
    camera = bpy.data.cameras.new(name)
    obj = None
    try:
        camera.type = camera_type
        camera.lens = lens
        camera.sensor_fit = 'HORIZONTAL'
        camera.sensor_width = 36.
        camera.sensor_height = sensor_height
        camera.display_size = 0.75
        if camera_type == 'PANO' and hasattr(camera, 'panorama_type'):
            camera.panorama_type = 'EQUIRECTANGULAR'
        obj = bpy.data.objects.new(name, camera)
        obj.location = position
        obj.rotation_mode = 'QUATERNION'
        obj.rotation_quaternion = Matrix(rotation).to_quaternion()
        obj.lock_location = obj.lock_rotation = obj.lock_scale = (True, True, True)
        obj.lock_rotations_4d = obj.lock_rotation_w = True
        return obj
    except Exception:
        if obj is not None:
            bpy.data.objects.remove(obj, do_unlink=True)
        bpy.data.cameras.remove(camera)
        raise


def open_camera(context, provider, obj, *, displayed=False):
    """Show an available photo, or enter a panorama and load its image on demand."""
    from .. import viewport
    from .panorama import CameraViewer
    from .camera import switch_photo
    from .photos import clear_pending

    if provider not in providers() or not provider.matches(obj, None):
        raise ValueError("This camera does not belong to an available provider")
    clear_pending()
    immersive = provider.is_panorama(obj)
    if not immersive and not displayed:
        image = provider.cached_image(provider.key(obj))
        if image is None or provider.image_key(image) != provider.key(obj):
            raise ValueError("Load the photo before opening the camera")
        switch_photo(provider, context, obj, image, context.area)
    return viewport.open(context, CameraViewer(provider, obj, immersive=immersive))


def open_tiled(context, provider, source):
    """Start an on-demand tiled panorama with the shared viewport."""
    from .. import viewport
    from .tiled import TiledViewer
    if provider not in providers():
        raise ValueError("Imagery provider unavailable")
    from .photos import clear_pending
    clear_pending()
    return viewport.open(context, TiledViewer(provider, source))
