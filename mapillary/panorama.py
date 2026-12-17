"""Mapillary's native camera view and immersive panorama display adapter."""
import bpy
import gpu
from mathutils import Matrix, Vector
from gpu_extras.batch import batch_for_shader
from .. import viewport
from ..viewport.ui import ClickDrag, HANDLED, PASS_THROUGH, Rect
from ..viewport.assets import ImageRef
from ..viewport.framing import CameraFraming
from ..viewport.navigation import PanoramaControls
from ..viewport.transition import perspective
from ..viewport.visibility import TemporaryHide
from ..viewport.draw import DISPLAY_RGB_GLSL
from . import photo
from .viewer import PhotoBrowser
from .transition import CameraMove, CaptureView, PhotoBlend, PANORAMA_GLSL
from .panorama_math import valid_image_size
from .photo_data import MAX_PIXELS, MAX_SIDE


def is_panorama(obj):
    try:
        return (obj is not None and obj.type=='CAMERA'
                and isinstance(obj.get('mapillary_camera_model'),str)
                and obj['mapillary_camera_model'] in {'spherical','equirectangular'})
    except ReferenceError:
        return False


def shader_create():
    info=gpu.types.GPUShaderCreateInfo()
    info.vertex_in(0,'VEC2','pos')
    info.push_constant('MAT4','ray_matrix')
    info.push_constant('FLOAT','opacity')
    info.push_constant('INT','orientation')
    info.push_constant('INT','premultiplied')
    info.push_constant('VEC4','clip_rect')
    info.sampler(0,'FLOAT_2D','photo_texture')
    interface=gpu.types.GPUStageInterfaceInfo('blosm_panorama_interface')
    interface.smooth('VEC2','screen_uv')
    info.vertex_out(interface)
    info.fragment_out(0,'VEC4','fragColor')
    info.vertex_source('void main(){screen_uv=pos;gl_Position=vec4(pos,0.0,1.0);}')
    info.fragment_source(DISPLAY_RGB_GLSL+PANORAMA_GLSL+'''
    void main(){
        if(any(lessThan(gl_FragCoord.xy,clip_rect.xy)) || any(greaterThanEqual(gl_FragCoord.xy,clip_rect.zw))) discard;
        vec3 local=(ray_matrix*vec4(screen_uv,-1.0,1.0)).xyz;
        vec4 c=spherical_photo(photo_texture,local,orientation);
        if(premultiplied==1 && c.a>0.00001) c.rgb/=c.a;
        fragColor=vec4(display_rgb(c.rgb),c.a*opacity);
    }''')
    return gpu.shader.create_from_info(info)


class MapillaryViewer(PhotoBrowser):
    def __init__(self, obj, *, immersive):
        super().__init__(obj, immersive=immersive)
        self.image_ref = self.shader = self.batch = self.visibility = None
        self.drag = self.navigation = self.snapshot = self.last_shape = self.expected_view = None
        self.photo_layout = self.framing = None
        self.blend = self.preview = self.return_view = None
        self.render_camera = None

    @property
    def capturing(self):
        return self.drag is not None or self.controls.router.capture is not None

    @property
    def image(self):
        if self.preview:
            return self.preview.target.ref.image
        if self.immersive:
            return self.image_ref.image
        return photo.photo_background(self.obj).image

    @property
    def yaw(self):
        return self.navigation.yaw if self.immersive else None

    @property
    def fov(self):
        return self.navigation.fov

    @property
    def animating(self):
        return self.motion is not None or (self.ready and self.immersive and self.navigation.animating)

    def turn_around(self):
        if self.motion or not (self.ready and self.immersive and self.mode=='OBJECT') or self.locked:
            return
        if self.target is not None:
            self.cancel_load()
        self.navigation.turn_around()
        self.session.request_animation()

    def animate(self, seconds):
        if self.motion:
            self.advance_move()
            return
        if self.locked or self.mode != bpy.context.mode:
            self.navigation.stop_motion()
            return
        if not self.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return
        yaw = self.yaw
        if self.navigation.advance(seconds):
            if self.yaw != yaw:
                self.update_look()
            else:
                self.apply_view()

    def prepare_initial_view(self):
        self.snapshot = self.view_state()
        if self.immersive:
            self.prepare_panorama(self.obj)
        else:
            self.session.space.region_3d.update()

    def panorama_settings(self, obj):
        space = self.session.space
        if space.lock_object or space.region_3d.lock_rotation or space.local_view:
            raise RuntimeError('Unlock the viewport and leave Local View before opening a panorama')
        orientation = int(obj.get('mapillary_exif_orientation', 1))
        if orientation not in (1,3,6,8):
            raise RuntimeError('Mirrored EXIF panoramas are not supported')
        if orientation != 1 and obj.get('mapillary_orientation_source') != 'computed_rotation':
            raise RuntimeError('This oriented panorama has no complete rotation metadata')
        pose = obj.matrix_world.copy()
        if pose.to_3x3().determinant() <= 0:
            raise RuntimeError('A mirrored or singular camera transform cannot define a panorama')
        rotation = pose.to_quaternion().normalized()
        # Separate the capture transform used by the shader from the direction
        # of travel. At a new panorama keep looking at the same world bearing.
        look = rotation
        if self.ready:
            look = self.look if self.immersive else self.obj.matrix_world.to_quaternion()
        navigation = PanoramaControls(look @ Vector((0,0,-1)), look @ Vector((1,0,0)))
        if self.ready and self.immersive:
            navigation.fov = navigation.target_fov = self.fov
        # Pointer deltas use logical pixels. A handoff in an unchanged HiDPI
        # viewport will not get a resize event to correct physical dimensions.
        region = self.session.frame.region if self.session.frame else self.session.region
        navigation.resize(region.width, region.height)
        if self.shader is None:
            shader = shader_create()
            self.batch = batch_for_shader(shader,'TRI_FAN',{'pos':((-1,-1),(1,-1),(1,1),(-1,1))})
            self.shader = shader
        return pose, rotation, orientation, navigation

    def prepare_panorama(self, obj, image=None):
        # Reuse the validated target texture and its exact final look. Direct
        # entry prepares the pose first and may still need to load the image.
        if self.motion:
            target = self.motion.target
            pose, rotation = target.pose, target.rotation
            orientation, navigation, ref = target.orientation, target.navigation, target.ref
        else:
            pose, rotation, orientation, navigation = self.panorama_settings(obj)
            ref = self.panorama_ref(image, orientation) if image is not None else None
        layer = self.session.layer
        lease = TemporaryHide(obj, layer)
        self.release_panorama()
        self.image_ref, self.visibility = ref, lease
        self.pose, self.rotation, self.orientation = pose, rotation, orientation
        self.position = pose.translation.copy()
        self.navigation = navigation
        self.look = Matrix(navigation.matrix()).to_quaternion()
        self.immersive = True
        # A later handoff to a flat photo starts with a fresh camera offset.
        self.photo_layout = self.framing = None
        # A hidden object can be active without being selected. Change it only
        # on entry, so later picking and editing remain under the user's control.
        if self.mode == 'OBJECT':
            if self.ready and layer.objects.active == self.obj:
                self.obj.select_set(False, view_layer=layer)
            layer.objects.active = obj

    @staticmethod
    def panorama_ref(image, orientation):
        width, height = image.size
        if max(width,height) > MAX_SIDE or width*height > MAX_PIXELS:
            raise RuntimeError('Panorama exceeds the supported image size')
        if not valid_image_size(width,height,orientation):
            raise RuntimeError('Unsupported panorama dimensions/orientation')
        return ImageRef(image)

    def release_panorama(self):
        if self.visibility is not None:
            self.visibility.release()
            self.visibility = None
        if self.image_ref is not None:
            self.image_ref.release()
            self.image_ref = None
        self.navigation = self.expected_view = None

    def begin_move(self, image):
        """Prepare both images before giving up the displayed view."""
        from .rectification import current_image
        space = self.session.space
        if not self.owns_view():
            raise RuntimeError('The displayed view has changed')
        if (space.lock_object or space.region_3d.lock_rotation or space.local_view
                or not self.session.frame):
            return False
        for endpoint in (self.image, image):
            w, h = endpoint.size
            if max(w,h) > MAX_SIDE or w*h > MAX_PIXELS:
                return False
        for obj in (self.obj, self.target):
            if not is_panorama(obj) and (obj.data.type != 'PERSP'
                    or obj.data.shift_x or obj.data.shift_y):
                return False
        self.cancel_gesture()
        if self.blend is None:
            self.blend = PhotoBlend()
        if self.preview:
            source = self.preview.target
        elif self.immersive:
            source = CaptureView(self.obj, self.image_ref, orientation=self.orientation,
                                 navigation=self.navigation)
        else:
            self.framing.remember(space.region_3d)
            source = CaptureView(self.obj, ImageRef(self.image), self.framing)
        if is_panorama(self.target):
            _, _, orientation, navigation = self.panorama_settings(self.target)
            target = CaptureView(self.target, self.panorama_ref(image, orientation),
                                 orientation=orientation, navigation=navigation)
        else:
            visible = current_image(self.target, image)
            target = CaptureView(self.target, ImageRef(visible), self.framing or CameraFraming())
        if not self.preview:
            self.return_view = self.view_state()
            self.render_camera = self.session.scene.camera
        self.motion = CameraMove(source, target, self.session.frame)
        self.status = self.motion.cue()
        self.apply_motion()
        self.session.request_animation()
        return True

    def apply_motion(self):
        (self.motion or self.preview).apply(self.session)
        self.expected_view = self.view_state()
        self.session.invalidate()

    def abort_move(self):
        # Explicit exit retains the instantaneous virtual view. Undo/load and
        # owner loss must never write the saved state into a new context.
        self.motion = None
        if self.session.closed:
            return
        if self.preview:
            self.apply_motion()
            return
        self.session.release_camera()
        space = self.session.space
        rv = space.region_3d
        rv.view_perspective, rv.view_rotation, rv.view_location, rv.view_distance, space.lens = self.return_view
        rv.update()
        self.expected_view = self.view_state()
        self.return_view = self.render_camera = None

    def advance_move(self):
        motion = self.motion
        if not self.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return
        self.update_mode()
        if self.motion is None:
            return
        self.validate()
        a, b = motion.source, motion.target
        if (not self.session.accepts(self.image_ticket) or a.pose != self.obj.matrix_world
                or bool(b.orientation) != is_panorama(self.target)
                or self.cameras.destination(b.key) != self.target or b.pose != self.target.matrix_world):
            self.cancel_load()
            self.status = 'Camera changed or unavailable. Updating navigation…'
            self.refresh()
            return
        try:
            if not b.ref.image.has_data or b.ref.image.get('mapillary_image_id') != b.key:
                raise RuntimeError('The requested photo is no longer available')
            if not motion.advance():
                if self.update_navigation_fade():
                    self.refresh()  # Layout also reapplies the current projection.
                else:
                    self.apply_motion()
                return
            follow = motion.follow_up
            # A skipped flat endpoint can be held by the overlay. It needs no
            # render settings, selection changes or intermediate undo record.
            self.publish(b.ref.image, preview=bool(follow and not b.orientation))
            if follow:
                # Drop the old source before acquiring the next pair of textures.
                del motion, a, b
                self.move(follow)
                if self.motion:
                    self.motion.continuing = True
        except (ValueError, RuntimeError, ReferenceError) as exc:
            if self.motion:
                self.abort_move()
            self.settle_preview()
            self.failed = True
            self.status = str(exc) or 'Could not open photo'
        self.refresh()

    def settle_preview(self):
        if self.preview:
            self.present(self.obj, self.image)

    def present(self, obj, image, *, preview=False):
        self.cancel_gesture()
        if not preview:
            self.session.release_camera()
        if not self.ready:
            # First panorama, whose transform and visibility we already own.
            self.image_ref = self.panorama_ref(image, self.orientation)
            self.apply_view()
        elif is_panorama(obj):
            self.prepare_panorama(obj, image)
            self.apply_view()
        elif preview:
            self.release_panorama()
            self.immersive = False
            self.framing = self.motion.target.framing
            # Keep only this endpoint while acquiring the next requested one.
            self.preview = CameraMove(self.motion.target, self.motion.target, self.session.frame)
            self.preview.weight = 1.
            self.preview.apply(self.session)
            self.expected_view = self.view_state()
            return
        else:
            with self.session.context() as context:
                previous = context.scene.camera
                rv = self.session.space.region_3d
                framing = (rv.view_camera_zoom, tuple(rv.view_camera_offset))
                was_active = (previous is not None and previous != obj
                              and previous == context.view_layer.objects.active
                              and photo.photo_background(previous) is not None)
                photo.switch_photo(context, obj, image, self.session.area)
                if self.return_view:
                    # Preserve the free-view settings underneath CAMERA mode.
                    # A later native exit must not inherit a transient lens.
                    _, rv.view_rotation, rv.view_location, rv.view_distance, self.session.space.lens = self.return_view
                if not self.immersive:
                    rv.view_camera_zoom, rv.view_camera_offset = framing
                # The next input can arrive before Blender redraws the frame.
                rv.update()
                self.release_panorama()
                self.immersive = False
                if was_active:
                    previous.select_set(False, view_layer=self.session.layer)
                if context.preferences.edit.use_global_undo and bpy.ops.ed.undo_push.poll():
                    bpy.ops.ed.undo_push(message='View Mapillary photo')
        self.preview = self.return_view = self.render_camera = None

    def validate(self):
        try:
            if self.session.layer.objects.get(self.obj.name) != self.obj:
                raise RuntimeError('The Mapillary camera was removed')
            if str(self.obj.get('mapillary_image_id')) != self.identity:
                raise RuntimeError('The Mapillary camera changed; reopen its viewer')
            if self.immersive:
                if not is_panorama(self.obj) or self.obj.matrix_world != self.pose:
                    raise RuntimeError('The panorama camera changed; reopen its viewer')
                self.visibility.enforce()
            if self.ready and (not self.immersive and not self.preview and photo.photo_background(self.obj) is None
                    or not self.image.has_data or self.image.get('mapillary_image_id') != self.identity):
                raise RuntimeError('The Mapillary image was removed or changed')
        except ReferenceError:
            raise RuntimeError('The Mapillary camera or image was removed') from None

    def cancel_gesture(self):
        self.drag = None
        if self.navigation is not None:
            self.navigation.stop_motion()
        if self.controls:
            self.controls.router.reset_capture()

    def apply_view(self):
        perspective(self.session.space, self.position, self.look, self.fov)
        self.expected_view=self.view_state()
        self.session.invalidate()

    def view_state(self):
        space=self.session.space
        rv=space.region_3d
        return (rv.view_perspective,rv.view_rotation.copy(),rv.view_location.copy(),rv.view_distance,space.lens)

    def owns_view(self):
        if self.motion or self.preview:
            return (self.view_state() == self.expected_view
                    and (not self.session.projection or self.session.projection.owns_view())
                    and self.session.scene.camera == self.render_camera)
        if not self.immersive:
            space = self.session.space
            return (space.region_3d.view_perspective == 'CAMERA'
                    and self.session.scene.camera == self.obj
                    and (not space.use_local_camera or space.camera == self.obj))
        return self.expected_view is None or self.view_state() == self.expected_view

    def resize_view(self, frame):
        if self.motion or self.preview:
            if self.owns_view():
                self.apply_motion()
            return
        if not self.immersive:
            if self.ready and self.owns_view():
                self.frame_photo(frame)
            return
        shape = (frame.region.width, frame.region.height)
        if self.ready and shape != self.last_shape:
            if not self.owns_view():
                self.session.request_close('VIEW_CHANGED')
                return
            self.last_shape = shape
            self.navigation.resize(*shape)
            self.apply_view()

    def frame_photo(self, frame):
        """Share relative framing across flat photos, including aspect changes."""
        key = (frame.revision, self.identity)
        if self.photo_layout == key:
            return
        if self.framing is None:
            self.framing = CameraFraming()
        rv = self.session.space.region_3d
        rv.update()
        if self.framing.apply(rv, frame, self.photo_rect(frame)):
            self.photo_layout = key
            rv.update()

    def update_look(self):
        self.look = Matrix(self.navigation.matrix()).to_quaternion()
        self.apply_view()
        self.refresh()

    def drag_look(self, x, y):
        if self.ready and not self.locked and self.navigation.drag(x, y):
            self.update_look()

    def handle(self,event):
        self.update_mode()
        if self.ready and not self.owns_view():
            self.session.request_close('VIEW_CHANGED')
            return PASS_THROUGH
        # Native Tab/mode-pie bindings take precedence over overlay focus.
        # Mode changes keep the photo/view and switch gesture ownership.
        if event.type=='TAB':
            if self.motion or self.preview:
                self.cancel_load()
            return PASS_THROUGH
        if self.motion or self.preview:
            # Keep the overlay responsive. Do not select or transform objects
            # through a moving projection or let native gestures move the eye.
            if self.controls.handle(event)==HANDLED or event.type in {
                    'LEFTMOUSE','MIDDLEMOUSE','WHEELUPMOUSE','WHEELDOWNMOUSE',
                    'TRACKPADPAN','TRACKPADZOOM','NDOF_MOTION','G','R','S'}:
                return HANDLED
            return PASS_THROUGH
        if self.locked:
            # Keep the projection fixed. Native selection, box selection and
            # mesh transforms still receive their usual mouse and key events.
            if self.mode=='EDIT_MESH' and event.ctrl and event.type in {'NUMPAD_PLUS','NUMPAD_MINUS'}:
                return PASS_THROUGH  # Select More/Less
            if event.type in {'MIDDLEMOUSE','TRACKPADPAN','TRACKPADZOOM','MOUSEROTATE',
                    'MOUSESMARTZOOM','NDOF_MOTION','WHEELUPMOUSE','WHEELDOWNMOUSE',
                    'WHEELINMOUSE','WHEELOUTMOUSE','NUMPAD_PLUS','NUMPAD_MINUS',
                    'NUMPAD_0','NUMPAD_1','NUMPAD_2','NUMPAD_3','NUMPAD_4','NUMPAD_5',
                    'NUMPAD_6','NUMPAD_7','NUMPAD_8','NUMPAD_9','NUMPAD_PERIOD',
                    'NUMPAD_SLASH','HOME','ACCENT_GRAVE','UP_ARROW','DOWN_ARROW','LEFT_ARROW','RIGHT_ARROW'}:
                return HANDLED
            if event.shift and (event.type=='B' or (event.type=='F' and self.mode=='OBJECT')):
                return HANDLED
            return self.controls.handle(event)
        # A canvas drag owns its release even when crossing a toolbar button.
        if not self.immersive:
            # Blender retains its native framing, zoom, selection and editing.
            return self.controls.handle(event)
        if self.drag is not None and event.type==self.drag.press.type and event.value=='RELEASE':
            gesture=self.drag
            self.drag=None
            # Use the final position too if Blender coalesced the last move.
            delta=gesture.move(event.x,event.y)
            if delta is not None:self.drag_look(*delta)
            if (gesture.press.type=='LEFTMOUSE' and gesture.release(event.x,event.y)
                    and self.session.frame.available.contains(event.x,event.y)
                    and not self.controls.covers(event.x,event.y)):
                press=gesture.press
                self.session.select_object(press.x,press.y,toggle=press.shift)
            return HANDLED
        if self.drag is not None and event.type=='MOUSEMOVE':
            delta=self.drag.move(event.x,event.y)
            if delta is not None:self.drag_look(*delta)
            return HANDLED
        if self.controls.handle(event)==HANDLED: return HANDLED
        look_button='LEFTMOUSE' if self.mode=='OBJECT' else 'MIDDLEMOUSE'
        if event.type==look_button:
            if self.controls.covers(event.x,event.y):return HANDLED
            if event.value=='PRESS':
                # Picking starts against the currently displayed projection.
                self.navigation.stop_motion()
                # Match Blender's mouse drag threshold in physical pixels,
                # while the shared input/UI API uses logical coordinates.
                threshold=bpy.context.preferences.inputs.drag_threshold_mouse/self.session.frame.scale
                self.drag=ClickDrag(event,threshold)
            return HANDLED
        # Mesh selection, sculpt/paint strokes, and transforms belong to native
        # tools in non-Object modes. Middle-drag remains fixed-eye panorama look.
        if self.mode!='OBJECT' and event.type=='LEFTMOUSE':
            if event.value=='PRESS':self.navigation.stop_motion()
            return PASS_THROUGH
        if event.type in {'WHEELUPMOUSE','WHEELDOWNMOUSE','NUMPAD_PLUS','NUMPAD_MINUS'}:
            if self.mode!='OBJECT' and (event.ctrl or event.shift or event.alt): return PASS_THROUGH
            if self.ready and event.value=='PRESS':
                was_animating=self.animating
                self.navigation.wheel(1 if event.type in {'WHEELUPMOUSE','NUMPAD_PLUS'} else -1)
                if self.animating and not was_animating:self.session.request_animation()
            return HANDLED
        # Navigation that would move the eye is owned by this surface. Object
        # Mode transforms exit first; editing/brush shortcuts stay native.
        if event.type in {'MIDDLEMOUSE','TRACKPADPAN','TRACKPADZOOM','NDOF_MOTION'}: return HANDLED
        if event.value=='PRESS' and event.type in {'NUMPAD_0','NUMPAD_1','NUMPAD_2',
                'NUMPAD_3','NUMPAD_4','NUMPAD_5','NUMPAD_6','NUMPAD_7','NUMPAD_8',
                'NUMPAD_PERIOD','HOME','ACCENT_GRAVE'}:
            self.session.request_close()
        if self.mode=='OBJECT' and event.value=='PRESS' and event.type in {'G','R','S'}:
            self.session.request_close()
        if self.mode=='OBJECT' and event.type=='F' and event.value=='PRESS' and event.shift:self.session.request_close()
        return PASS_THROUGH

    def photo_rect(self, frame):
        if self.motion or self.preview:
            # Anchor fading arrows to the endpoint where they can be used.
            move = self.motion or self.preview
            endpoint = move.target if self.controls.incoming else move.source
            if endpoint.navigation:
                return frame.available
            x, y, width = endpoint.framing.preview(frame, endpoint.ref.size)
            height = width*endpoint.ref.size[1]/endpoint.ref.size[0]
            return Rect(x-width/2, y-height/2, width, height)
        # Blender updates this matrix when the user pans/zooms the native
        # camera view, even when the WINDOW region has not been resized.
        projection = self.session.space.region_3d.window_matrix
        corners = self.obj.data.view_frame(scene=self.session.scene)
        projected = [projection @ corner.to_4d() for corner in corners]
        if any(p.w <= 0 for p in projected):
            return Rect(0,0,0,0)
        x = [(p.x/p.w+1)*frame.region.width/2 for p in projected]
        y = [(p.y/p.w+1)*frame.region.height/2 for p in projected]
        return Rect(min(x), min(y), max(x)-min(x), max(y)-min(y))

    def draw(self,frame,painter):
        # A native gizmo/operator can bypass our input handler. Never draw the
        # photograph using that unowned projection; the next event/tick exits.
        if not self.owns_view(): return
        if self.motion or self.preview:
            self.blend.draw(painter, self.motion or self.preview, self.opacity)
            if self.motion:
                self.motion.first_draw()
        elif self.image_ref is not None:
            rv=self.session.space.region_3d
            # Rotation-only capture inverse prevents scale from distorting rays.
            world_to_capture=self.rotation.inverted().to_matrix().to_4x4()
            view_to_world=rv.view_matrix.inverted().to_3x3().to_4x4()
            matrix=world_to_capture @ view_to_world @ rv.window_matrix.inverted()
            self.shader.bind()
            self.shader.uniform_float('ray_matrix',matrix)
            self.shader.uniform_float('opacity',self.opacity)
            self.shader.uniform_int('orientation',self.orientation)
            self.shader.uniform_int('premultiplied',int(self.image_ref.premultiplied))
            self.shader.uniform_float('clip_rect',painter.pixel_clip())
            self.shader.uniform_sampler('photo_texture',self.image_ref.texture)
            self.batch.draw(self.shader)
        if not self.immersive and not self.motion:
            self.controls.fit_ground(self.photo_rect(frame))
        self.controls.draw(painter)

    def detach(self, reason):
        self.release_panorama()
        self.cancel_gesture()
        self.shader = self.batch = self.blend = self.preview = self.return_view = self.render_camera = None
        super().detach(reason)
        if reason == 'START_FAILED' and self.snapshot and self.session.valid():
            rv = self.session.space.region_3d
            rv.view_perspective, rv.view_rotation, rv.view_location, rv.view_distance, self.session.space.lens = self.snapshot


def Panorama(obj):
    """Existing direct entry point for an immersive view."""
    return MapillaryViewer(obj, immersive=True)


def browse_photo(context, obj, area):
    """Attach controls to an ordinary photo opened by the explicit panel action."""
    if bpy.app.background or area is None or area.spaces.active.region_quadviews:
        return
    with context.temp_override(area=area, region=next(r for r in area.regions if r.type=='WINDOW')):
        viewport.open(bpy.context, MapillaryViewer(obj, immersive=False))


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
