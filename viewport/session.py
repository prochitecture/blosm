"""One owned viewport session, independent of scene-import transactions."""
from contextlib import contextmanager
import itertools
import time
import bpy
from bpy.app.handlers import persistent
from .ui import Frame, Rect, InputEvent, HANDLED, PASS_THROUGH
from .draw import Painter
from .assets import AssetTicket
from .transition import CameraProjection

active = None
_launch = None
_ids = itertools.count(1)


class Surface:
    """Override only the hooks needed by the consumer. No provider dispatch."""
    requires_object_mode = False
    close_label = 'Close view'
    animating = False
    preparing = False
    def attach(self,session): self.session = session
    def layout(self,frame): pass
    def handle(self,event): return PASS_THROUGH
    def tick(self,budget_seconds): return .2
    def animate(self,seconds): pass
    def draw(self,frame,painter): pass
    def detach(self,reason): pass
    def cancel_gesture(self): pass
    def pointer_leave(self): pass
    def escape(self): return PASS_THROUGH
    escape_inside_only = False


class Session:
    def __init__(self,context,surface):
        if bpy.app.background or context.window is None or context.area is None or context.area.type!='VIEW_3D':
            raise RuntimeError('Open this viewer from a 3D Viewport')
        if surface.requires_object_mode and context.mode!='OBJECT':
            raise RuntimeError('Return to Object Mode before opening this viewer')
        self.window,self.screen,self.area = context.window,context.window.screen,context.area
        self.space = self.area.spaces.active
        if self.space.region_quadviews:
            raise RuntimeError('Leave Quad View before opening this viewer')
        self.region = next(r for r in self.area.regions if r.type=='WINDOW')
        self.scene,self.layer = context.scene,context.view_layer
        self.surface,self.id = surface,next(_ids)
        self.generation,self.layout_revision = 0,0
        self.frame,self._layout_key,self.painter,self.handler = None,None,None,None
        self.closed,self.attached,self.error = False,False,None
        self._view_controls = None
        self.projection = None
        self._initial_camera_lock = self._resume_camera_lock = None
        self.next_poll,self.animation_time,self.in_tick = 0.,time.monotonic(),False

    @contextmanager
    def context(self):
        with bpy.context.temp_override(window=self.window,area=self.area,region=self.region):
            yield bpy.context

    def valid(self):
        try:
            owner_valid = (self.window in list(bpy.context.window_manager.windows)
                and self.window.screen==self.screen and self.area in list(self.screen.areas)
                and self.area.type=='VIEW_3D' and self.area.spaces.active==self.space
                and not self.space.region_quadviews and self.region in list(self.area.regions)
                and self.window.scene==self.scene and self.window.view_layer==self.layer)
            if not owner_valid:
                return False
            if self.surface.requires_object_mode:
                # Validate the owner's real context mode, including changes
                # made by menus/operators rather than the surface's shortcuts.
                with self.context() as context:
                    return context.mode=='OBJECT'
            return True
        except (ReferenceError,RuntimeError):
            return False

    def hide_view_controls(self, *, manage_camera_lock=False):
        """Snapshot once per viewer, including across flat/panorama handoffs."""
        if self._view_controls is None:
            space = self.space
            self._view_controls = (space.show_gizmo_navigate, space.overlay.show_text,
                                   space.overlay.show_stats, space.show_region_toolbar)
            if manage_camera_lock:
                self._initial_camera_lock = space.lock_camera
        self._apply_view_controls(False)

    def _apply_view_controls(self, restore):
        if self._view_controls is None:
            return
        try:
            # The owner may now be an inactive workspace or editor. Never
            # substitute the current context's area or active space here.
            if self.area not in self.screen.areas[:] or self.space not in self.area.spaces[:]:
                return
            space = self.space
            # Restore the original camera lock on exit and while saving. A live
            # viewer resumes the user's latest setting after save or save failure.
            if self._initial_camera_lock is not None:
                if restore:
                    self._resume_camera_lock = space.lock_camera
                    space.lock_camera = self._initial_camera_lock
                elif self._resume_camera_lock is not None:
                    space.lock_camera = self._resume_camera_lock
                    self._resume_camera_lock = None
            navigate, text, stats, toolbar = self._view_controls if restore else (False,)*4
            space.show_gizmo_navigate = navigate
            space.overlay.show_text = text
            space.overlay.show_stats = stats
            # A redundant write to a hidden toolbar can start another fade.
            if self._view_controls[3] or space.show_region_toolbar:
                space.show_region_toolbar = toolbar
        except ReferenceError:
            pass  # The editor was destroyed.

    def select_object(self, x, y, *, toggle=False):
        """Native Object Mode picking at logical WINDOW-region coordinates.

        Respect Blender visibility/selectability and screen-space occlusion.
        Surfaces decide which gesture requests selection; the host only owns
        context/pixel conversion. Selection uses its normal undo entry and
        does not replace this session's feature target or move its viewpoint.
        """
        if self.closed or self.frame is None or not self.valid():
            return
        if not self.frame.available.contains(x,y):
            return
        with self.context() as context:
            if context.mode!='OBJECT':
                return
            scale = self.frame.scale
            bpy.ops.view3d.select('EXEC_DEFAULT', True,
                location=(round(x*scale),round(y*scale)), object=True,
                toggle=toggle, deselect_all=not toggle)

    def ticket(self,key): return AssetTicket(self.id,self.generation,str(key))

    def accepts(self,ticket):
        return not self.closed and self.valid() and (ticket.session_id,ticket.generation)==(self.id,self.generation)

    def invalidate(self):
        if not self.closed:
            try: self.area.tag_redraw()
            except ReferenceError: pass

    def request_animation(self):
        """Wake the existing session timer; never create a second frame loop.

        Call once when starting an animation. The surface's animating flag and
        animate(elapsed) hook drive frames; its ordinary tick retains its cadence.
        """
        if self.closed or active is not self:
            return
        self.animation_time = time.monotonic()
        if self.in_tick:
            return
        if bpy.app.timers.is_registered(_tick): bpy.app.timers.unregister(_tick)
        bpy.app.timers.register(_tick,first_interval=0.)

    def update_layout(self):
        scale = max(.5,bpy.context.preferences.system.ui_scale)
        r = self.region
        left,bottom,right,top = 0.,0.,float(r.width),float(r.height)
        # In overlap mode Blender's N-panel/tools can cover the WINDOW region.
        for panel in self.area.regions:
            if panel.type in {'HEADER','TOOL_HEADER'} and panel.height>1:
                y=panel.y-r.y
                if y<=1: bottom=max(bottom,y+panel.height)
                else: top=min(top,y)
                continue
            if panel.type not in {'UI','TOOLS'} or panel.width<=1: continue
            x = panel.x-r.x
            if x <= 1: left=max(left,x+panel.width)
            else: right=min(right,x)
        key = (r.width,r.height,left,bottom,right,top,scale,bpy.context.preferences.ui_styles[0].widget.points)
        if key==self._layout_key: return
        self._layout_key = key
        self.layout_revision += 1
        self.frame = Frame(Rect(0,0,r.width/scale,r.height/scale),
                           Rect(left/scale,bottom/scale,max(0,right-left)/scale,max(0,top-bottom)/scale),
                           scale,self.layout_revision)
        self.surface.cancel_gesture()
        self.surface.layout(self.frame)
        self.invalidate()

    def start(self):
        self.painter = Painter()
        self.attached = True  # partial attach also receives rollback
        self.surface.attach(self)
        self.update_layout()
        self.handler = bpy.types.SpaceView3D.draw_handler_add(self.draw,(),'WINDOW','POST_PIXEL')
        self.invalidate()

    def draw(self):
        if self.closed: return
        c=bpy.context
        if c.window!=self.window or c.area!=self.area or c.region!=self.region: return
        if not self.valid(): return
        try:
            # Size-dependent preparation is normally performed on events/ticks.
            # A draw after resize waits for that update; it never loads assets.
            if self.frame is not None:
                with self.painter.state(self.frame): self.surface.draw(self.frame,self.painter)
        except Exception:
            # Avoid rendering/logging the same failure every frame. Main timer
            # performs teardown outside the draw callback.
            self.error = 'The viewport graphics could not be drawn'

    def event(self,context,event):
        if self.closed: return {'FINISHED'}
        if not self.valid():
            self.close('OWNER_CHANGED')
            return {'FINISHED'}
        if event.type=='WINDOW_DEACTIVATE':
            self.surface.cancel_gesture()
            return {'PASS_THROUGH'}
        captured=getattr(self.surface,'capturing',False)
        if context.area!=self.area and not captured:
            if event.type=='MOUSEMOVE': self.surface.pointer_leave()
            return {'PASS_THROUGH'}
        self.update_layout()
        r,s=self.region,self.frame.scale
        e=InputEvent(event.type,event.value,(event.mouse_x-r.x)/s,(event.mouse_y-r.y)/s,
                     event.shift,event.ctrl,event.alt,getattr(event, 'unicode', '') or '',
                     getattr(event, 'oskey', False))
        inside = self.frame.available.contains(e.x,e.y)
        if event.type=='ESC' and event.value=='PRESS':
            if not inside and not captured and getattr(self.surface,'escape_inside_only',False):
                return {'PASS_THROUGH'}
            if getattr(self.surface,'escape',lambda:PASS_THROUGH)() == HANDLED:
                self.invalidate()
                return {'RUNNING_MODAL'}
            self.close('USER')
            return {'FINISHED'}
        # Sidebar/header events stay with Blender, except a captured drag.
        if not inside and not captured:
            if event.type=='MOUSEMOVE': self.surface.pointer_leave()
            return {'PASS_THROUGH'}
        handled = self.surface.handle(e)==HANDLED
        if handled: self.invalidate()
        return {'RUNNING_MODAL'} if handled else {'PASS_THROUGH'}

    def request_close(self,reason='USER'): self.close(reason)

    def project_camera(self, position, rotation, fov, cx, cy):
        if self.projection is None:
            self.projection = CameraProjection(self.space)
        self.projection.apply(position, rotation, fov, self.frame.region, cx, cy)

    def release_camera(self, keep_view=False):
        if self.projection is not None:
            projection, self.projection = self.projection, None
            projection.release(keep_view)

    def close(self,reason='USER'):
        global active
        if self.closed: return
        self.closed = True
        self.generation += 1
        if active is self: active=None
        try:
            if self.handler is not None:
                bpy.types.SpaceView3D.draw_handler_remove(self.handler,'WINDOW')
                self.handler=None
        finally:
            try:
                self.release_camera(keep_view=reason=='USER' and self.valid())
                if self.attached:
                    self.attached=False
                    self.surface.detach(reason)
            finally:
                self._apply_view_controls(True)
                if self.painter: self.painter.release()
                self.painter=None
                try: self.area.tag_redraw()
                except ReferenceError: pass


def open(context,surface):
    """Open in the invoking area. Returns the session; raises on failed startup."""
    global active,_launch
    candidate=Session(context,surface)
    if active is not None: active.close('REPLACED')
    active=candidate
    try:
        with candidate.context():
            candidate.start()
            _launch=candidate
            bpy.ops.blosm.viewport_session('INVOKE_DEFAULT')
        if not bpy.app.timers.is_registered(_tick): bpy.app.timers.register(_tick,first_interval=.05)
        return candidate
    except Exception:
        candidate.close('START_FAILED')
        raise
    finally:
        _launch=None


def _tick():
    current=active
    if current is None: return None
    current.in_tick=True
    try:
        if not current.valid(): current.close('OWNER_CHANGED')
        elif current.error:
            current.close('ERROR')
            report_error(current.error)
        else:
            with current.context():
                current.update_layout()
                now=time.monotonic()
                if current.surface.animating:
                    current.surface.animate(max(0.,min(.1,now-current.animation_time)))
                current.animation_time=now
                if not current.closed and now>=current.next_poll:
                    delay=current.surface.tick(.004)
                    # A finite, cooperative CPU task can request another short
                    # turn. Idle surfaces and network waits keep the usual cap.
                    minimum = .01 if current.surface.preparing else .05
                    current.next_poll=time.monotonic()+max(minimum,min(.25,float(delay or .2)))
            if not current.closed:
                if current.surface.animating: return 1/60
                return max(.001,min(.25,current.next_poll-time.monotonic()))
    except Exception as exc:
        # Surface contract: provider exceptions must be sanitized before raising.
        current.error=str(exc) or 'The viewport session stopped'
        current.close('ERROR')
        report_error(current.error)
    finally:
        current.in_tick=False
    return .05 if active is not None else None


class BLOSM_OT_ViewportSession(bpy.types.Operator):
    bl_idname='blosm.viewport_session'
    bl_label='Blosm viewport'
    bl_options={'INTERNAL'}
    def invoke(self,context,event):
        if _launch is None: return {'CANCELLED'}
        self.session=_launch
        context.window_manager.modal_handler_add(self)
        return {'RUNNING_MODAL'}
    def modal(self,context,event):
        try: return self.session.event(context,event)
        except Exception:
            self.session.close('ERROR')
            self.report({'ERROR'},'The viewport interaction stopped')
            return {'CANCELLED'}


class BLOSM_OT_CloseViewport(bpy.types.Operator):
    bl_idname='blosm.close_viewport'
    bl_label='Close Blosm view'
    def execute(self,context):
        if active is not None: active.close('USER')
        return {'FINISHED'}


class BLOSM_OT_ViewportReport(bpy.types.Operator):
    bl_idname='blosm.viewport_report'
    bl_label='Blosm viewport'
    bl_options={'INTERNAL'}
    message:bpy.props.StringProperty()
    def execute(self,context):
        self.report({'WARNING'},self.message)
        return {'FINISHED'}


def report_error(message):
    try:bpy.ops.blosm.viewport_report(message=message)
    except RuntimeError:pass


@persistent
def stop(*_):
    if active is not None: active.close('LIFECYCLE')
    if bpy.app.timers.is_registered(_tick): bpy.app.timers.unregister(_tick)


@persistent
def _recover_projection(*_):
    CameraProjection.recover()


@persistent
def _before_save(*_):
    # Viewport settings are serialized with the screen in a .blend file.
    if active is not None:
        if active.projection:
            active.projection.release()
        active._apply_view_controls(True)


@persistent
def _after_save(*_):
    if active is not None:
        active._apply_view_controls(False)
        if active.projection and active.valid():
            active.projection.apply(*active.projection.params)
            active.invalidate()


def _handlers():
    handlers = bpy.app.handlers
    yield handlers.load_pre, stop
    yield handlers.undo_pre, stop
    yield handlers.redo_pre, stop
    yield handlers.undo_post, _recover_projection
    yield handlers.redo_post, _recover_projection
    yield handlers.save_pre, _before_save
    yield handlers.save_post, _after_save
    if hasattr(handlers, 'save_post_fail'):
        yield handlers.save_post_fail, _after_save


def register():
    for cls in (BLOSM_OT_ViewportSession,BLOSM_OT_CloseViewport,BLOSM_OT_ViewportReport): bpy.utils.register_class(cls)
    for handlers, callback in _handlers():
        handlers.append(callback)


def unregister():
    stop()
    for handlers, callback in _handlers():
        if callback in handlers: handlers.remove(callback)
    for cls in (BLOSM_OT_ViewportReport,BLOSM_OT_CloseViewport,BLOSM_OT_ViewportSession): bpy.utils.unregister_class(cls)
