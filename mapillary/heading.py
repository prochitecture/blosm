"""Manual, reversible heading refinement for one perspective camera at a time.

The overlay borrows the unwarped original and projects mesh verticals through
the lens. Comparing poses never moves a Blender object, even temporarily.
"""
import hashlib
import json
import math

import bpy
from mathutils import Quaternion, Vector
from mathutils.bvhtree import BVHTree
import numpy as np

from .. import viewport
from ..progressive import blender as runtime
from ..viewport.assets import ImageRef
from ..viewport.session import Surface
from ..viewport.ui import Button, Container, HANDLED, PASS_THROUGH, Rect, Router
from . import photo
from .alignment import Mark, fit, residuals
from .rectification import calibration

RECORD = 'mapillary_heading_alignment'
UP = (0., 0., 1.)


def _plain_camera(obj):
    if (obj is None or not obj.is_editable or obj.parent or obj.constraints or
            obj.animation_data or obj.rotation_mode != 'QUATERNION' or
            obj.get('mapillary_orientation_source') != 'computed_rotation' or
            tuple(obj.scale) != (1., 1., 1.) or tuple(obj.delta_scale) != (1., 1., 1.) or
            tuple(obj.delta_location) != (0., 0., 0.) or
            tuple(obj.delta_rotation_quaternion) != (1., 0., 0., 0.)):
        raise ValueError('Requires an unparented, unanimated Mapillary camera with its imported rotation mode')


def commit(obj, angle):
    """One explicit yaw in scene coordinates. XY, Z and transform locks stay intact."""
    _plain_camera(obj)
    if RECORD in obj or not math.isfinite(angle) or abs(angle) >= math.radians(8):
        raise ValueError('Reset the existing correction or choose a smaller angle')
    before = obj.rotation_quaternion.copy()
    after = Quaternion(UP, angle) @ before
    obj[RECORD] = json.dumps(dict(version=1, image=obj['mapillary_image_id'],
                                  matrix=list(map(list, obj.matrix_world)), location=list(obj.location),
                                  before=list(before), after=list(after), yaw_degrees=math.degrees(angle)))
    try:
        obj.rotation_quaternion = after
    except Exception:
        del obj[RECORD]
        raise


def reset(obj):
    _plain_camera(obj)
    try:
        record = json.loads(obj[RECORD])
        if (record['version'] != 1 or record['image'] != obj['mapillary_image_id'] or
                list(obj.rotation_quaternion) != record['after'] or list(obj.location) != record['location']):
            raise ValueError()
        before = record['before']
        if (len(before) != 4 or not all(math.isfinite(n) for n in before)
                or abs(math.hypot(*before)-1.) > 1.e-4):
            raise ValueError()
        original = Quaternion(before)
        yaw = math.radians(record['yaw_degrees'])
        if not math.isfinite(yaw) or abs(yaw) >= math.radians(8):
            raise ValueError()
        if math.dist(Quaternion(UP, yaw) @ original, record['after']) > 1.e-5:
            raise ValueError()
    except (TypeError, ValueError, KeyError, IndexError, OverflowError):
        raise ValueError('Camera or alignment data changed. Reset would overwrite edits') from None
    obj.rotation_quaternion = original
    del obj[RECORD]


def geometry(context, mesh_obj):
    """One evaluated building mesh. Disconnected components act as landmark groups."""
    obj = mesh_obj.evaluated_get(context.evaluated_depsgraph_get())
    mesh = obj.data
    xyz = np.empty((len(mesh.vertices), 3), dtype=np.float32)
    edges = np.empty((len(mesh.edges), 2), dtype=np.int32)
    mesh.vertices.foreach_get('co', xyz.ravel())
    mesh.edges.foreach_get('vertices', edges.ravel())
    matrix = np.array(obj.matrix_world)
    xyz = xyz @ matrix[:3,:3].T + matrix[:3,3]
    fingerprint = hashlib.sha256(xyz.tobytes()+edges.tobytes()).digest()
    return obj, xyz, edges, fingerprint


def _verticals(context, mesh_obj, center):
    obj, vertices, edges, fingerprint = geometry(context, mesh_obj)
    delta = vertices[edges[:, 1]] - vertices[edges[:, 0]]
    verticals = edges[(np.abs(delta[:, 2]) > 2.) & (np.linalg.norm(delta[:, :2], axis=1) < .01)]
    parent = list(range(len(vertices)))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in edges.tolist():
        parent[root(a)] = root(b)
    tree = BVHTree.FromPolygons(vertices.tolist(), [tuple(p.vertices) for p in obj.data.polygons])
    result = []
    eye = Vector(center)
    for a, b in verticals.tolist():
        low, high = sorted((vertices[a], vertices[b]), key=lambda v:v[2])
        for t in (.5, .85, .2):
            direction = Vector(low+t*(high-low))-eye
            hit = tree.ray_cast(eye, direction.normalized(), direction.length+.04)
            if hit[0] is not None and abs(hit[3]-direction.length) < .04:
                result.append((str(root(a)), tuple(low[:2]), low, high))
                break
    return result, fingerprint


def projected_lines(edges, camera, lens, yaw):
    """Sample curves in source pixels. Ignore roof heights when fitting."""
    c, s = math.cos(yaw), math.sin(yaw)
    rotation = np.array(((c,-s,0.), (s,c,0.), (0.,0.,1.))) @ camera[:3,:3]
    result = {}
    for index, (_, _, low, high) in enumerate(edges):
        a, b = (np.array((low, high))-camera[:3,3]) @ rotation
        if min(a[2], b[2]) >= -.01:
            continue
        points = []
        for t in range(13):
            x,y,z = a+(b-a)*(t/12)
            p = lens.project(x, -y, -z)
            if p and 0 <= p[0] < lens.width and 0 <= p[1] < lens.height:
                points.append(p)
            elif points:
                break
        if len(points) >= 2 and math.dist(points[0], points[-1]) >= 6:
            result[index] = np.asarray(points)
    return result


def nearest(lines, pixel, tolerance):
    best = None
    for i, points in lines.items():
        d = np.diff(points, axis=0)
        t = np.sum((pixel-points[:-1])*d, axis=1) / np.maximum(1.e-10, np.sum(d*d, axis=1))
        dist = np.linalg.norm(points[:-1] + np.clip(t, 0., 1.)[:, None]*d-pixel, axis=1).min()
        if dist < tolerance:
            best, tolerance = i, dist
    return best


class HeadingView(Surface):
    close_label = 'Cancel alignment'
    requires_object_mode = True

    def __init__(self, camera, target):
        self.camera, self.target = camera, target
        self.image_ref = self.drag = self.selected = self.solution = None
        self.marks = {}
        self.after = False
        self.zoom, self.pan = 1., np.zeros(2)
        self.message = ''
        self.stale = False
        self.preview = Button('preview', 'Preview', self.toggle)
        self.apply = Button('apply', 'Apply', self.accept)
        self.controls = Container('tools', [Button('back', 'Back', self.back), self.preview,
                                            self.apply, Button('cancel', 'Cancel', self.cancel)])
        self.router = Router(self.controls)

    def attach(self, session):
        super().attach(session)
        _plain_camera(self.camera)
        identity = self.camera['mapillary_image_id']
        self.source = photo.cached_image(identity)
        if not self.source:
            raise ValueError('Open the original Mapillary photo first')
        self.lens = calibration(self.camera, self.source)
        self.matrix = np.array(self.camera.matrix_world)
        self.mesh_data = self.target.data
        self.mesh_matrix = self.target.matrix_world.copy()
        self.edges, self.fingerprint = _verticals(bpy.context, self.target, self.matrix[:3,3])
        self.before = projected_lines(self.edges, self.matrix, self.lens, 0.)
        if not self.before:
            raise ValueError('No visible vertical corners in this mesh')
        self.image_ref = ImageRef(self.source)
        self.update_fit()
        bpy.app.handlers.depsgraph_update_post.append(self.on_change)

    def on_change(self, scene, graph):
        if scene != self.session.scene:
            return
        try:
            for update in graph.updates:
                if (update.id.original in (self.target, self.mesh_data)
                        and (update.is_updated_geometry or update.is_updated_transform)):
                    self.stale = True
                    break
        except ReferenceError:
            self.stale = True

    def valid(self):
        try:
            return (not self.stale and self.session.scene.camera == self.camera and
                    self.session.layer.objects.active == self.camera and RECORD not in self.camera and
                    self.session.scene.objects.get(self.target.name) == self.target and
                    self.target.data == self.mesh_data and self.target.matrix_world == self.mesh_matrix and
                    self.camera.get('mapillary_image_id') == self.source.get('mapillary_image_id') and
                    not self.source.is_dirty and calibration(self.camera, self.source) == self.lens and
                    np.array_equal(self.matrix, np.array(self.camera.matrix_world)))
        except (ReferenceError, RuntimeError, ValueError, AttributeError):
            return False

    def tick(self, budget_seconds):
        if not self.valid():
            self.session.request_close('TARGET_CHANGED')
        return .1

    def update_fit(self):
        self.after = False
        self.message = ''
        self.solution = None
        self.preview.label = 'Preview'
        self.preview.enabled = self.apply.enabled = False
        self.controls.children[0].enabled = bool(self.marks or self.selected is not None)
        marks = list(self.marks.values())
        groups = {m.building for m in marks}
        if len(groups) < 2:
            self.quality = 'Mark corners on at least two separate buildings'
            return
        result = fit(self.matrix, self.lens, marks)
        if result['reason']:
            self.quality = 'No stable fit. Try another building'
            return
        yaw = result['delta'][2]
        errors = []
        fitted = residuals(self.matrix, self.lens, marks, result['delta'])
        for values in (residuals(self.matrix, self.lens, marks, (0.,0.,0.)), fitted):
            if any(p['gap'] is None for p in values):
                self.quality = 'Ambiguous projection. Check the marks'
                return
            errors.append(float(np.median([abs(p['gap']) for p in values])))
        # Unknown footprint quality makes a single wall a weak reference.
        # Refit without each building and block unstable heading changes.
        unstable = False
        if len(groups) == 2:
            # One remaining component cannot give an independent fit. Compare
            # both groups' median bearing offsets with the proposed correction.
            for group in groups:
                offset = np.median([p['degrees'] for p in fitted if p['building'] == group])
                if abs(offset) > 1.:
                    unstable = True
        else:
            for group in groups:
                omitted = fit(self.matrix, self.lens, [m for m in marks if m.building != group])
                if omitted['reason'] or abs(omitted['delta'][2]-yaw) > math.radians(1.):
                    unstable = True
                    break
        prefix = 'Exploratory   ·   ' if len(groups) < 4 or len(marks) < 6 else ''
        self.quality = prefix + ('Yaw %+.2f°   ·   XY fixed   ·   Marked corners %.1f → %.1f px'
                                 % (math.degrees(yaw), *errors))
        self.solution = yaw
        self.proposed = projected_lines(self.edges, self.matrix, self.lens, yaw)
        self.preview.enabled = True
        # Always require the user to inspect the proposed view before applying.
        self.improved = errors[1] < errors[0] and not unstable
        if not self.improved:
            self.message = ('Unstable across buildings. Check the marks.' if unstable else
                            'No improvement on marked corners. Check the matches.')

    def toggle(self):
        if self.solution is not None:
            self.after = not self.after
            if self.improved:
                self.message = ''
            self.preview.label = 'Before' if self.after else 'Preview'
            self.apply.enabled = self.after and self.improved

    def accept(self):
        if self.apply.enabled and self.valid():
            with self.session.context():
                bpy.ops.blosm.apply_mapillary_heading('EXEC_DEFAULT', True)

    def cancel(self):
        self.session.request_close('USER')

    def back(self):
        if self.selected is not None:
            self.selected = None
        elif self.marks:
            self.marks.popitem()
        self.update_fit()

    def layout(self, frame):
        r = frame.available
        self.canvas = Rect(r.x, r.y+100, r.width, max(1., r.height-100))
        self.controls.rect = Rect(r.x, r.y, r.width, min(100., r.height))
        w = min(96., max(1., (r.width-20.)/4.))
        for i, button in enumerate(self.controls.children):
            button.rect = Rect(r.x+8.+w*i, r.y+6., w-4., 28.)
        self.pan[:] = 0.
        self.position()

    def position(self):
        r = self.canvas
        w, h = self.lens.width, self.lens.height
        self.ratio = max(1.e-5, min(r.width/w, r.height/h)*self.zoom)
        self.pan = np.clip(self.pan, -np.array((w,h))*self.ratio*.5, np.array((w,h))*self.ratio*.5)
        self.rect = Rect(r.x+(r.width-w*self.ratio)/2+self.pan[0],
                         r.y+(r.height-h*self.ratio)/2+self.pan[1], w*self.ratio, h*self.ratio)

    def pixel(self, x, y):
        return np.array(((x-self.rect.x)/self.ratio-.5, self.lens.height-.5-(y-self.rect.y)/self.ratio))

    def screen(self, p):
        return (self.rect.x+(p[0]+.5)*self.ratio,
                self.rect.y+(self.lens.height-.5-p[1])*self.ratio)

    def pick(self, pixel):
        if self.after:
            self.message = 'Choose Before to add or change a mark'
            return
        if self.selected is None:
            index = nearest(self.before, pixel, 10./self.ratio)
            if index is None:
                self.message = 'Click a cyan line or zoom in with the wheel'
            else:
                self.selected = index
                self.controls.children[0].enabled = True
                self.preview.enabled = False
                self.message = ''
        else:
            i = self.selected
            group, xy = self.edges[i][:2]
            if self.lens.ray(*pixel) is None:
                self.message = 'Outside the calibrated part of this photo'
                return
            self.marks.pop(xy, None)
            self.marks[xy] = Mark(group, str(i), xy, [tuple(pixel)])
            self.selected = None
            self.update_fit()

    @property
    def capturing(self):
        return self.drag is not None or self.router.capture is not None

    def cancel_gesture(self):
        self.drag = None
        self.router.reset_capture()

    def handle(self, event):
        if not self.valid():
            self.cancel()
            return PASS_THROUGH
        if self.drag is not None:
            if event.type == 'MOUSEMOVE':
                self.pan += np.array((event.x, event.y))-self.drag
                self.drag = (event.x, event.y)
                self.position()
            if event.type == 'MIDDLEMOUSE' and event.value == 'RELEASE':
                self.drag = None
            return HANDLED
        if self.router.handle(event) == HANDLED:
            return HANDLED
        if event.type == 'BACK_SPACE' and event.value == 'PRESS':
            self.back()
        elif event.type in {'WHEELUPMOUSE', 'WHEELDOWNMOUSE'}:
            anchor = self.pixel(event.x, event.y)
            self.zoom = min(8., max(1., self.zoom*(1.25 if event.type=='WHEELUPMOUSE' else .8)))
            self.position()
            self.pan += np.array((event.x, event.y))-self.screen(anchor)
            self.position()
        elif event.type == 'MIDDLEMOUSE' and event.value == 'PRESS':
            self.drag = (event.x, event.y)
        elif event.type == 'LEFTMOUSE' and event.value == 'PRESS':
            if self.canvas.contains(event.x,event.y) and self.rect.contains(event.x,event.y):
                self.pick(self.pixel(event.x,event.y))
        elif event.type not in {'LEFTMOUSE','RIGHTMOUSE','MOUSEMOVE'}:
            return PASS_THROUGH
        return HANDLED

    def draw(self, frame, painter):
        if not self.valid():
            return
        r = frame.available
        painter.rect(r, (.017,.023,.033,1.))
        with painter.clip(self.canvas):
            painter.image(self.image_ref, self.rect, fit='stretch')
            self.draw_lines(painter, frame)
            for i, mark in enumerate(self.marks.values(), 1):
                x,y = self.screen(mark.clicks[0])
                painter.rect(Rect(x-3,y-3,6,6), (1.,.36,.06,1.))
                painter.text(str(i), x+5, y+3)
            painter.text('Mapillary · '+self.source.get('mapillary_creator','')+' · CC BY-SA',
                         self.canvas.x+8, self.canvas.y+8, size=11)
        painter.rect(self.controls.rect, (.035,.045,.06,1.))
        instruction = ('Inspect the proposed heading. Apply changes this camera only.' if self.after else
                       'Click the matching photo corner' if self.selected is not None else
                       'Click a cyan mesh edge, then its photo corner. Wheel zooms, middle drag pans.')
        painter.text(self.message or instruction, r.x+10, r.y+75)
        painter.text('%d marks   ·   %s' % (len(self.marks), self.quality), r.x+10, r.y+49,
                     color=(.55,.89,.95,1.))
        self.controls.draw(painter, self.router)

    def draw_lines(self, painter, frame):
        # Screen-space clipping keeps lines off sidebars, headers and controls.
        import gpu
        from gpu_extras.batch import batch_for_shader
        lines = self.proposed if self.after else self.before
        batches = [[], [], []]
        left, bottom, right, top = painter.pixel_clip()
        scale = frame.scale
        ox, oy, _, _ = gpu.state.viewport_get()
        for i, points in lines.items():
            group = 2 if i == self.selected else 1 if self.edges[i][1] in self.marks else 0
            prev = None
            for point in points:
                x, y = self.screen(point)
                x, y = x*scale, y*scale
                if not (left <= x+ox <= right and bottom <= y+oy <= top):
                    prev = None
                    continue
                if prev is not None:
                    batches[group].extend((prev, (x,y)))
                prev = (x,y)
        for points, color in zip(batches, ((.05,.95,1.,.8), (.4,1.,.32,1.), (1.,.65,.05,1.))):
            if points:
                painter.shader.bind()
                painter.shader.uniform_float('color', color)
                batch_for_shader(painter.shader, 'LINES', {'pos':points}).draw(painter.shader)

    def detach(self, reason):
        if self.on_change in bpy.app.handlers.depsgraph_update_post:
            bpy.app.handlers.depsgraph_update_post.remove(self.on_change)
        if self.image_ref is not None:
            self.image_ref.release()
        self.controls.dispose()


class BLOSM_OT_AlignMapillaryHeading(bpy.types.Operator):
    bl_idname = 'blosm.align_mapillary_heading'
    bl_label = 'Align heading'
    bl_description = 'Match building corners in the full calibrated preview. Camera position stays fixed'
    mesh_name: bpy.props.StringProperty(name='Buildings', options={'SKIP_SAVE'})

    @classmethod
    def poll(cls, context):
        obj = photo.imported_camera(context)
        return (obj is not None and obj == context.scene.camera and context.mode == 'OBJECT'
                and obj.get('mapillary_camera_model') == 'perspective' and
                RECORD not in obj and not runtime.is_busy())

    def invoke(self, context, event):
        meshes = [o for o in context.scene.objects if o.type == 'MESH']
        default = next((m for m in meshes if 'buildings' in m.name.lower()), None)
        if default or len(meshes) == 1:
            self.mesh_name = (default or meshes[0]).name
        return context.window_manager.invoke_props_dialog(self, width=365)

    def draw(self, context):
        self.layout.prop_search(self, 'mesh_name', context.scene, 'objects', icon='MESH_DATA')
        self.layout.label(text='Choose a mesh containing several buildings.')
        self.layout.label(text='The guide uses the full photo and lens model.')

    def execute(self, context):
        mesh = context.scene.objects.get(self.mesh_name)
        if not mesh or mesh.type != 'MESH':
            self.report({'ERROR'}, 'Choose a building mesh')
            return {'CANCELLED'}
        try:
            viewport.open(context, HeadingView(photo.imported_camera(context), mesh))
        except Exception as error:
            self.report({'ERROR'}, str(error))
            return {'CANCELLED'}
        return {'FINISHED'}


class BLOSM_OT_ApplyMapillaryHeading(bpy.types.Operator):
    bl_idname = 'blosm.apply_mapillary_heading'
    bl_label = 'Apply Mapillary heading'
    bl_options = {'INTERNAL', 'UNDO'}

    def execute(self, context):
        session = viewport.current()
        if not session or not isinstance(session.surface, HeadingView):
            return {'CANCELLED'}
        view = session.surface
        if (not view.valid() or not view.apply.enabled or runtime.is_busy() or
                geometry(context, view.target)[-1] != view.fingerprint):
            session.request_close('TARGET_CHANGED')
            self.report({'WARNING'}, 'Alignment targets changed or Blosm is busy')
            return {'CANCELLED'}
        try:
            commit(view.camera, view.solution)
        except ValueError as error:
            self.report({'WARNING'}, str(error))
            return {'CANCELLED'}
        session.request_close('APPLIED')
        return {'FINISHED'}


class BLOSM_OT_ResetMapillaryHeading(bpy.types.Operator):
    bl_idname = 'blosm.reset_mapillary_heading'
    bl_label = 'Reset alignment'
    bl_description = 'Restore the exact rotation recorded before aligning this photo'
    bl_options = {'REGISTER', 'UNDO'}

    @classmethod
    def poll(cls, context):
        obj = photo.imported_camera(context)
        return obj is not None and RECORD in obj and context.mode == 'OBJECT' and not runtime.is_busy()

    def execute(self, context):
        try:
            reset(photo.imported_camera(context))
        except ValueError as error:
            self.report({'WARNING'}, str(error))
            return {'CANCELLED'}
        return {'FINISHED'}


CLASSES = (BLOSM_OT_AlignMapillaryHeading, BLOSM_OT_ApplyMapillaryHeading,
           BLOSM_OT_ResetMapillaryHeading)


def register():
    for cls in CLASSES:
        bpy.utils.register_class(cls)


def unregister():
    session = viewport.current()
    if session and isinstance(session.surface, HeadingView):
        session.request_close('DISABLED')
    for cls in reversed(CLASSES):
        bpy.utils.unregister_class(cls)
