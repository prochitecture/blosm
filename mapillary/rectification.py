"""Optional lens correction for a displayed Mapillary perspective photo."""
import hashlib
import json
import math
from pathlib import Path
import struct
import tempfile
import zlib

import bpy

from ..progressive import blender as runtime
from ..progressive.core import Job, LazyTransport
from .. import viewport
from . import photo
from .filters import is_imported_camera
from .perspective import Perspective, remap_rows
from .photo_data import MAX_PIXELS, MAX_SIDE


def displayed_photo(scene, area):
    """Resolve the perspective background in the invoking view, independent of selection."""
    obj = scene.camera
    if area is not None:
        if area.type != 'VIEW_3D':
            return None, None
        space = area.spaces.active
        if space.region_3d.view_perspective != 'CAMERA':
            return None, None
        session = viewport.current()
        if session is not None and session.area == area and getattr(session.surface, 'immersive', False):
            return None, None
        if space.use_local_camera:
            obj = space.camera
    elif not bpy.app.background:
        return None, None
    if (not is_imported_camera(obj) or obj.name not in scene.objects
            or obj.get('mapillary_camera_model') != 'perspective' or not obj.data.show_background_images):
        return None, None
    bg = photo.photo_background(obj)
    if (bg is None or not bg.show_background_image
            or bg.image.get('mapillary_image_id') != obj['mapillary_image_id']):
        return None, None
    return obj, bg.image


def calibration(obj, source):
    """Use existing metadata only, including for cameras saved before this feature."""
    if obj.get('mapillary_camera_model') != 'perspective' or obj.data.type != 'PERSP':
        raise ValueError('Requires a perspective photo')
    if (obj.get('mapillary_exif_orientation') not in (1, 3, 6, 8) or
            obj.get('mapillary_exif_assumed') or obj.get('mapillary_exif_mirrored')):
        raise ValueError('Unknown or mirrored image orientation')
    try:
        f, k1, k2 = json.loads(obj['mapillary_camera_parameters'])
        w, h = obj['mapillary_upright_width'], obj['mapillary_upright_height']
        if not all(type(x) in (int, float) and math.isfinite(x) for x in (f, k1, k2, w, h)):
            raise ValueError()
        if min(w, h, f) <= 0 or f > 200 or max(abs(k1), abs(k2)) > 100:
            raise ValueError()
    except (KeyError, TypeError, ValueError, OverflowError):
        raise ValueError('Missing or invalid lens calibration') from None
    width, height = source.size
    if min(width, height) < 2 or max(width, height) > MAX_SIDE or width*height > MAX_PIXELS:
        raise ValueError('Unsupported photo size')
    if abs(width*h-height*w) > max(w,h):
        raise ValueError('Preview aspect differs from capture')
    data = obj.data
    if (data.sensor_fit != 'HORIZONTAL' or data.shift_x or data.shift_y or
            not math.isclose(data.lens/data.sensor_width, f*max(w,h)/w, rel_tol=1e-5)):
        raise ValueError('Camera lens or shift has changed')
    return Perspective(width, height, f, k1, k2)


def key(obj, source, lens):
    if source.is_dirty or not source.packed_file or source.is_float:
        raise ValueError('Requires the unmodified packed photo')
    # Image names and RNA pointers are not stable across rename/save/reload.
    digest = hashlib.sha256(source.packed_file.data).hexdigest()
    return json.dumps([1, source['mapillary_image_id'], digest,
                       source.colorspace_settings.name, obj['mapillary_exif_orientation'],
                       lens.width, lens.height, lens.focal, lens.k1, lens.k2])


def reusable(image, cache_key, lens):
    return (image.get('mapillary_rectification') == cache_key and
            image.packed_file is not None and not image.is_dirty and
            tuple(image.size) == (lens.width, lens.height))


def current_image(obj, source):
    """Re-enter a corrected camera only when its original and lens still match."""
    bg = photo.photo_background(obj)
    if bg and bg.image and bg.image.get('mapillary_rectification'):
        try:
            lens = calibration(obj, source)
            if reusable(bg.image, key(obj, source, lens), lens):
                return bg.image
        except ValueError:
            pass
    return source


def _chunk(kind, payload):
    return (struct.pack('>I', len(payload)) + kind + payload +
            struct.pack('>I', zlib.crc32(payload, zlib.crc32(kind)) & 0xffffffff))


def _write_preview(path, lens, source):
    """Encode PNG strips cooperatively. Avoid a second full float image and
    a synchronous multi-megapixel Blender PNG encode on the final timer tick.
    """
    import numpy as np
    w, h = lens.width, lens.height
    pixels = np.empty(w*h*4, dtype=np.float32)
    source.pixels.foreach_get(pixels)
    rows = pixels.reshape(h, w, 4)[::-1]
    compressor = zlib.compressobj(1)
    valid = 0
    step = max(1, 32768//w)
    with path.open('wb') as stream:
        stream.write(b'\x89PNG\r\n\x1a\n')
        stream.write(_chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 6, 0, 0, 0)))
        for start in range(0, h, step):
            end = min(h, start+step)
            strip, count = remap_rows(lens, rows, start, end)
            valid += count
            # PNG Sub filter. Byte image pixels are in their native color space.
            samples = np.rint(np.clip(strip, 0., 1.)*255).astype(np.uint8)
            encoded = np.empty((end-start, 1+w*4), dtype=np.uint8)
            encoded[:, 0] = 1
            encoded[:, 1:5] = samples[:, 0]
            encoded[:, 5:] = (samples[:, 1:]-samples[:, :-1]).reshape(end-start, -1)
            block = compressor.compress(encoded.tobytes())
            if block:
                stream.write(_chunk(b'IDAT', block))
            yield end
        stream.write(_chunk(b'IDAT', compressor.flush()))
        stream.write(_chunk(b'IEND', b''))
    return valid/(w*h)


def replace(obj, scene, image):
    """Switch only the image slot. Camera view zoom, offsets and pose stay put."""
    photo.private_camera_data(obj)
    bg = photo.photo_background(obj)
    bg.image = image
    bg.alpha = photo.opacity(scene)
    runtime.redraw()


class Rectify:
    processing_interval = .005

    def __init__(self, context, obj, source, lens, cache_key):
        self.scene, self.view_layer = context.scene, context.view_layer
        # Timer callbacks may run with a different area under the pointer.
        self.window, self.area = context.window, context.area
        self.obj, self.data, self.source = obj, obj.data, source
        self.lens, self.cache_key = lens, cache_key
        self.displayed = photo.photo_background(obj).image
        self.revision = self.row = 0
        self.job = Job(self.steps(), LazyTransport(None), validate=self.validate)

    @property
    def status(self):
        return 'Mapillary: Correcting lens… %d%%' % (100*self.row/self.lens.height)

    def validate(self):
        # Job can finish draining on a separate turn after the final commit.
        if self.revision:
            return
        if self.area is not None and self.area not in self.window.screen.areas[:]:
            raise RuntimeError('The 3D View closed during correction')
        obj, image = displayed_photo(self.scene, self.area)
        if (obj != self.obj or image != self.displayed or obj.data != self.data or
                obj.get('mapillary_image_id') != self.source.get('mapillary_image_id') or
                self.source.is_dirty or calibration(obj, self.source) != self.lens):
            raise RuntimeError('Mapillary camera or photo changed during correction')

    def steps(self):
        with tempfile.TemporaryDirectory(prefix='blosm-lens-', dir=bpy.app.tempdir) as folder:
            path = Path(folder)/'corrected.png'
            strips = _write_preview(path, self.lens, self.source)
            try:
                while True:
                    try:
                        self.row = next(strips)
                    except StopIteration as end:
                        coverage = end.value
                        break
                    yield None
            finally:
                strips.close()
            self.validate()
            if key(self.obj, self.source, self.lens) != self.cache_key:
                raise RuntimeError('The packed photo changed during correction')
            if not coverage:
                raise ValueError('No valid pixels for this lens')
            image = bpy.data.images.load(str(path), check_existing=False)
            try:
                image.colorspace_settings.name = self.source.colorspace_settings.name
                image.pack()
                image.filepath_raw = ''
                image.name = 'Mapillary corrected ' + self.source['mapillary_image_id']
                for field in ('mapillary_photo_source', 'mapillary_image_id',
                              'mapillary_creator', 'mapillary_license'):
                    if field in self.source:
                        image[field] = self.source[field]
                image['mapillary_rectification'] = self.cache_key
                image['mapillary_frame_coverage'] = coverage
                replace(self.obj, self.scene, image)
                self.revision += 1
            except Exception:
                bpy.data.images.remove(image)
                raise

    def cancel(self):
        self.job.cancel()

    def finish(self, silent=False):
        if silent:
            return
        if self.job.error:
            runtime.notify_result('ERROR', 'Mapillary lens correction failed: '+str(self.job.error))
        elif self.job.cancelled:
            runtime.notify_result('INFO', 'Mapillary lens correction cancelled')


class BLOSM_OT_MapillaryLens(bpy.types.Operator):
    bl_idname = 'blosm.mapillary_lens'
    bl_label = 'Mapillary photo projection'
    bl_description = 'Compare the original and a lens-corrected background without moving the camera'
    bl_options = {'REGISTER', 'UNDO'}
    corrected: bpy.props.BoolProperty(default=True, options={'SKIP_SAVE'})

    @classmethod
    def poll(cls, context):
        if context.mode != 'OBJECT' or runtime.is_busy():
            return False
        obj, _ = displayed_photo(context.scene, context.area)
        return obj is not None

    def execute(self, context):
        obj, _ = displayed_photo(context.scene, context.area)
        if obj is None:
            return {'CANCELLED'}
        try:
            source = photo.cached_image(obj['mapillary_image_id'])
            if not source:
                raise ValueError('Open the original Mapillary photo first')
            if not self.corrected:
                replace(obj, context.scene, source)
                return {'FINISHED'}
            lens = calibration(obj, source)
            if not (lens.k1 or lens.k2):
                return {'CANCELLED'}
            cache_key = key(obj, source, lens)
            cached = next((i for i in bpy.data.images if reusable(i, cache_key, lens)), None)
            if cached:
                replace(obj, context.scene, cached)
            else:
                task = Rectify(context, obj, source, lens, cache_key)
                if bpy.app.background:
                    while not task.job.done:
                        task.job.step()
                    if task.job.error:
                        raise task.job.error
                else:
                    runtime.start(task, context)
            return {'FINISHED'}
        except (RuntimeError, ValueError, ReferenceError, OSError) as exc:
            self.report({'ERROR'}, str(exc))
            return {'CANCELLED'}


def draw(layout, obj, image):
    corrected = bool(image.get('mapillary_rectification'))
    has_distortion = corrected
    if not corrected:
        try:
            lens = calibration(obj, image)
            has_distortion = bool(lens.k1 or lens.k2)
        except ValueError as exc:
            layout.label(text=str(exc), icon='INFO')
            return
    if has_distortion:
        row = layout.row(align=True)
        for title, enabled in (('Original', False), ('Lens corrected', True)):
            row.operator('blosm.mapillary_lens', text=title, depress=enabled==corrected).corrected = enabled
    else:
        layout.label(text='No radial distortion', icon='INFO')
    if corrected:
        coverage = image.get('mapillary_frame_coverage', 1.)
        if coverage < .9999:
            layout.label(text='%.1f%% of frame covered' % (coverage*100), icon='INFO')
        else:
            layout.label(text='Outer photo edges cropped', icon='INFO')
