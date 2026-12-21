"""Whole-image decoding, publication and deferred camera activation on Blender's main thread."""
from dataclasses import dataclass
from pathlib import Path
import tempfile
import time

import bpy
from bpy.app.handlers import persistent

from .. import viewport
from ..downloads.diagnostics import redact_text
from ..downloads.transport import DownloadTransport
from ..progressive import blender as runtime
from ..progressive.core import Job
from . import backgrounds, open_camera, providers
from .image_data import MAX_PHOTO_BYTES, image_info


def view_area(context):
    if context.area is not None and context.area.type == 'VIEW_3D':
        return context.area
    if context.window is not None:
        return next((area for area in context.window.screen.areas if area.type == 'VIEW_3D'),None)
    return None


def load_image(content, name, *, metadata=None, pack=True, keep=True):
    """Validate before decoding. Normalize the downloaded file's EXIF once."""
    width, height, orientation = image_info(content)
    image = None
    try:
        # Blender decodes from a path. Keep the temporary file only until
        # the data is loaded and optionally packed.
        with tempfile.TemporaryDirectory(prefix='blosm-photo-',dir=bpy.app.tempdir) as folder:
            path = Path(folder)/'photo'
            path.write_bytes(content)
            image = bpy.data.images.load(str(path),check_existing=False)
            if tuple(image.size) != (width,height):
                raise ValueError('Photo dimensions do not match its header')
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
                corrected = bpy.data.images.new(name,
                                                width=upright.shape[1],height=upright.shape[0])
                try:
                    corrected.colorspace_settings.name = image.colorspace_settings.name
                    corrected.alpha_mode = image.alpha_mode
                    corrected.pixels.foreach_set(np.ascontiguousarray(upright[::-1]).ravel())
                except Exception:
                    bpy.data.images.remove(corrected)
                    raise
                bpy.data.images.remove(image)
                image = corrected
            if pack:
                image.pack()
        image.name = name
        image.filepath_raw = ''
        image.use_fake_user = keep
        for key, value in (metadata or {}).items():
            image[key] = value
        return image
    except Exception:
        if image is not None and image.name in bpy.data.images:
            bpy.data.images.remove(image)
        raise


class PhotoTask:
    """Acquire one newly owned image. Subclasses implement fetch() as a generator."""
    def __init__(self, provider, context, obj, transport=None, *, activate=True,
                 report_result=True, browse=False, headers=None):
        self.provider = provider
        self.headers = headers if headers is not None else {}
        self.scene, self.view_layer = context.scene, context.view_layer
        self.obj, self.area, self.window = obj, view_area(context), context.window
        self.image_id = provider.key(obj)
        self.revision = 0
        self.phase = 'Downloading photo metadata…'
        self.image = None
        self.result_error = None
        self.activate, self.report_result = activate, report_result
        self.browse = browse
        self.displayed = False
        self.transport = transport if transport is not None else DownloadTransport(
            max_requests=1, max_bytes=MAX_PHOTO_BYTES, max_buffer_bytes=MAX_PHOTO_BYTES)
        self.job = Job(self.steps(), self.transport, validate=self.validate)

    def start(self, context):
        """Return a task/controller pair for navigation, success for explicit opens."""
        try:
            if self.activate and bpy.app.background:
                return self.run_blocking()
            controller = runtime.start(self, context)
            return True if self.activate else (self, controller)
        except Exception:
            self.cancel()
            raise

    def fetch(self):
        raise NotImplementedError

    def validate(self):
        try:
            if (self.obj.type == 'CAMERA' and self.scene.objects.get(self.obj.name) == self.obj
                    and self.provider.key(self.obj) == self.image_id):
                return
        except (ReferenceError,ValueError):
            pass
        raise RuntimeError(f'The {self.provider.name} camera was deleted, unlinked or changed')

    def steps(self):
        image = yield from self.fetch()
        try:
            self.validate()
            if self.provider.image_key(image) != self.image_id:
                raise RuntimeError('The photo does not match the requested camera')
            self.publish(image)
        except Exception:
            bpy.data.images.remove(image)
            raise
        self.image = image
        self.revision += 1

    def publish(self, image):
        if self.window is None or self.window not in list(bpy.context.window_manager.windows):
            raise RuntimeError('The photo view window was closed')
        # A late download may populate the cache but must never steal the view.
        if (not self.activate or self.view_layer.objects.active != self.obj
                or viewport.current() is not None or self.provider not in providers()
                or self.window.scene != self.scene or self.window.view_layer != self.view_layer):
            return
        if self.area not in list(self.window.screen.areas) or self.area.type != 'VIEW_3D':
            raise RuntimeError('The photo viewport was closed')
        with bpy.context.temp_override(window=self.window, scene=self.scene, view_layer=self.view_layer):
            self.provider.show_photo(bpy.context, self.obj, image, self.area)
            self.displayed = True

    @property
    def status(self):
        return self.provider.name + ': ' + self.phase

    def cancel(self):
        self.job.cancel()

    def finish(self,silent=False):
        self.result_error = redact_text(self.job.error,headers=self.headers) if self.job.error else None
        self.headers.clear()
        if not silent and self.browse and self.displayed and not self.job.error and not self.job.cancelled:
            # Start after publication and its undo checkpoint. Never replace
            # another viewer that opened while this initial photo was loading.
            if (viewport.current() is None and self.scene.camera == self.obj
                    and self.view_layer.objects.active == self.obj and self.area in list(self.window.screen.areas)):
                try:
                    browse_photo(bpy.context, self.provider, self.obj, self.area)
                except RuntimeError as error:
                    runtime.notify('WARNING', self.provider.name + ' navigation unavailable: '+str(error))
        if not silent and self.report_result:
            if self.job.error:
                runtime.notify_result('ERROR',self.provider.name + ' photo failed: '+self.result_error)
            elif self.job.cancelled:
                runtime.notify_result('INFO',self.provider.name + ' photo download cancelled')
            elif not self.browse:
                runtime.notify_result('INFO',self.provider.name + ' photo loaded')

    def run_blocking(self):
        while not self.job.done:
            self.job.step()
            if self.job.waiting:
                time.sleep(.001)
        self.finish()
        return self.job.error is None


@dataclass(frozen=True)
class QueuedPhoto:
    provider: object
    window: object
    scene: object
    layer: object
    area: object
    obj: object
    key: str
    operator: object


pending = None


def cancel_provider(provider, scene=None):
    if pending and pending.provider is provider and (scene is None or pending.scene == scene):
        clear_pending()
    task = getattr(runtime.active, 'adapter', None)
    if (isinstance(task, PhotoTask) and task.provider is provider
            and (scene is None or task.scene == scene)):
        runtime.active.close(silent=True)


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
    window, scene, layer, area, obj = item.window, item.scene, item.layer, item.area, item.obj
    try:
        if (window not in list(bpy.context.window_manager.windows) or area not in list(window.screen.areas)
                or area.type != 'VIEW_3D'
                or scene.objects.get(obj.name) != obj or layer.objects.active != obj
                or item.provider not in providers() or item.provider.key(obj) != item.key):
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
            item.operator('EXEC_DEFAULT',True)
    except Exception as error:
        clear_pending()
        runtime.notify_result('ERROR',item.provider.name + ' photo failed: '+str(error))
    runtime.redraw()
    return None


def browse_photo(context, provider, obj, area):
    if bpy.app.background or area is None or area.spaces.active.region_quadviews:
        return
    with context.temp_override(area=area, region=next(r for r in area.regions if r.type == 'WINDOW')):
        open_camera(bpy.context, provider, obj, displayed=True)


def request_photo(operator, context, provider, obj, repeat):
    """Called by an undoable provider operator. Replay that operator when idle."""
    global pending
    session = viewport.current()
    if session is not None:
        session.request_close('REPLACED')
    clear_pending()
    try:
        key = provider.key(obj)
        image = provider.cached_image(key)
        area = view_area(context)
        if image is not None:
            if provider.image_key(image) != key:
                raise ValueError('The cached photo does not match the requested camera')
            provider.show_photo(context, obj, image, area)
            browse_photo(context, provider, obj, area)
        elif runtime.is_busy():
            pending = QueuedPhoto(provider, context.window, context.scene, context.view_layer,
                                  area, obj, key, repeat)
            bpy.app.timers.register(_pending_tick, first_interval=.1)
            operator.report({'INFO'}, 'Photo queued until the current Blosm import finishes or is cancelled')
            runtime.redraw()
        elif not provider.start_photo(context, obj):
            return {'CANCELLED'}
        return {'FINISHED'}
    except Exception as error:
        operator.report({'ERROR'}, str(error))
        return {'CANCELLED'}


def register():
    for handlers in (bpy.app.handlers.load_pre, bpy.app.handlers.undo_pre, bpy.app.handlers.redo_pre):
        handlers.extend((clear_pending, backgrounds.reset))


def unregister():
    clear_pending()
    backgrounds.reset()
    for handlers in (bpy.app.handlers.load_pre, bpy.app.handlers.undo_pre, bpy.app.handlers.redo_pre):
        for callback in (clear_pending, backgrounds.reset):
            if callback in handlers:
                handlers.remove(callback)
