"""Transient sRGB textures. No persistent ID or packing, even on legacy Blender."""
from pathlib import Path
import tempfile
import bpy
import gpu
import imbuf
import numpy as np


def pixels(data, width, height):
    if hasattr(imbuf.types.ImBuf,'with_buffer') and hasattr(imbuf,'load_from_buffer'):
        image = imbuf.load_from_buffer(data)
        try:
            if image.buffer_type != 'BYTE' or tuple(image.size) != (width,height):
                raise ValueError('Expected an 8-bit image')
            with image.with_buffer() as view:
                rgba = np.asarray(view,dtype=np.float32)
                if rgba.shape != (height,width,4):
                    raise ValueError('Invalid image shape')
                return rgba*(1./255)
        finally:
            image.free()
    # Blender 4.5–5.1 lack byte access. Own a unique temporary image for
    # the duration of this synchronous call only. Never reuse a user's image.
    with tempfile.TemporaryDirectory(dir=bpy.app.tempdir) as folder:
        path = Path(folder)/('preview.png' if data.startswith(b'\x89PNG') else 'preview.jpg')
        path.write_bytes(data)
        image = bpy.data.images.load(str(path),check_existing=False)
        try:
            if tuple(image.size) != (width,height):
                raise ValueError('Incorrect raster dimensions')
            image.colorspace_settings.name = 'Non-Color'
            rgba = np.empty(width*height*4,dtype=np.float32)
            image.pixels.foreach_get(rgba)
            return rgba
        finally:
            bpy.data.images.remove(image)


class Raster:
    premultiplied = False
    display_rgb = True

    def __init__(self, data, dimensions):
        w,h,orientation = dimensions
        if orientation != 1 or w*h > 1024*1024:
            raise ValueError('Unsupported raster dimensions')
        self.size = (w,h)
        rgba = pixels(data,w,h)
        buffer = gpu.types.Buffer('FLOAT',rgba.size,rgba)
        self.texture = gpu.types.GPUTexture(self.size, format='RGBA8',data=buffer)

    def release(self):
        self.texture = None
