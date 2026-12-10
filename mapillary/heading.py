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
CIRCLE = [(math.cos(i*math.pi/8), math.sin(i*math.pi/8)) for i in range(17)]


def line_segment(vertices, a, b, radius, clip):
    """Clip the centerline to the canvas inset before expanding into triangles."""
    dx, dy = b[0]-a[0], b[1]-a[1]
    length = math.hypot(dx, dy)
    if length < 1.e-6:
        return
    start, end = 0., 1.
    for i, delta in enumerate((dx, dy)):
        lo, hi = clip[i]+radius-a[i], clip[i+2]-radius-a[i]
        if lo > hi:
            return
        if delta == 0:
            if not lo <= 0 <= hi:
                return
        else:
            t0, t1 = sorted((lo/delta, hi/delta))
            start, end = max(start,t0), min(end,t1)
    if start >= end:
        return
    nx, ny = -dy*radius/length, dx*radius/length
    x,y = a[0]+start*dx, a[1]+start*dy
    u,v = a[0]+end*dx, a[1]+end*dy
    vertices.extend(((x+nx,y+ny), (x-nx,y-ny), (u+nx,v+ny),
                     (u+nx,v+ny), (x-nx,y-ny), (u-nx,v-ny)))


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


def _clear(tree, eye, point, margin=.04):
    direction = point - eye
    length = direction.length
    return length > margin and tree.ray_cast(eye, direction/length, length-margin)[0] is None


def _visible_spans(tree, eye, start, end, steps=24):
    """Sample visibility on the segment, keeping separate runs across occluders.

    The edge itself is on the mesh. Only an earlier hit can obscure it.
    Requiring a hit exactly on a silhouette loses edges at grazing angles.
    """
    a, b = Vector(start), Vector(end)

    # Sample cell centers to avoid grazing the roof or base at the endpoints.
    first = None
    for i in range(steps+1):
        if i < steps and _clear(tree, eye, a.lerp(b, (i+.5)/steps)):
            if first is None:
                first = i
        elif first is not None:
            # Stop inside each visible run. Never join two runs across a gap.
            lo = 0. if first == 0 else (first+.5)/steps
            hi = 1. if i == steps else (i-.5)/steps
            if hi > lo:
                yield start + lo*(end-start), start + hi*(end-start)
            first = None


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
    faces = [tuple(p.vertices) for p in obj.data.polygons]
    tree = BVHTree.FromPolygons(vertices.tolist(), faces)
    result = []
    indices = {}
    eye = Vector(center)
    for a, b in verticals.tolist():
        low, high = sorted((vertices[a], vertices[b]), key=lambda v:v[2])
        for start, end in _visible_spans(tree, eye, low, high):
            indices.setdefault(tuple(sorted((a,b))), []).append(len(result))
            result.append((str(root(a)), tuple(low[:2]), start, end))

    # Give the highlighted corner its adjoining wall boundaries. These
    # outlines are visual context only and never participate in picking.
    walls = {}
    spans = {}
    for face in faces:
        sides = [tuple(sorted(pair)) for pair in zip(face, face[1:]+face[:1])]
        for edge in sides:
            if edge not in indices:
                continue
            # A face behind the corner can have a visible edge of its own.
            # Check just inside this wall before drawing its other sides.
            middle = vertices[list(face)].mean(axis=0)
            centers = ((result[k][2]+result[k][3])*.5 for k in indices[edge])
            if not any(_clear(tree, eye, Vector(.98*p + .02*middle), .01) for p in centers):
                continue
            for side in sides:
                if side == edge:
                    continue
                if side not in spans:
                    a, b = side
                    spans[side] = [(None, None, x, y) for x,y in
                                   _visible_spans(tree, eye, vertices[a], vertices[b])]
                for k in indices[edge]:
                    walls.setdefault(k, []).extend(spans[side])
    return result, walls, fingerprint


def projected_lines(edges, camera, lens, yaw, samples=12):
    """Sample curves in source pixels. Ignore roof heights when fitting."""
    c, s = math.cos(yaw), math.sin(yaw)
    rotation = np.array(((c,-s,0.), (s,c,0.), (0.,0.,1.))) @ camera[:3,:3]
    result = {}
    for index, (_, _, low, high) in enumerate(edges):
        a, b = (np.array((low, high))-camera[:3,3]) @ rotation
        if min(a[2], b[2]) >= -.01:
            continue
        points = []
        for t in range(samples+1):
            x,y,z = a+(b-a)*(t/samples)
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
        if np.any(pixel < points.min(axis=0)-tolerance) or np.any(pixel > points.max(axis=0)+tolerance):
            continue
        d = np.diff(points, axis=0)
        t = np.sum((pixel-points[:-1])*d, axis=1) / np.maximum(1.e-10, np.sum(d*d, axis=1))
        dist = np.linalg.norm(points[:-1] + np.clip(t, 0., 1.)[:, None]*d-pixel, axis=1).min()
        if dist < tolerance:
            best, tolerance = i, dist
    return best


def hints(lines, ratio, screen, canvas):
    """Prefer long projected edges and leave room between nearby handles.

    Suppression applies only to the idle hints. Hover and click still use
    the complete set of visible verticals, even at the current zoom.
    """
    chosen = {}
    for i in sorted(lines, key=lambda k: math.dist(lines[k][0], lines[k][-1]), reverse=True):
        points = lines[i]
        if chosen and math.dist(points[0], points[-1])*ratio < 22.:
            break
        middle = points[len(points)//2]
        x, y = screen(middle)
        if (canvas.contains(x,y) and
                all(math.dist((x,y), p) >= 48. for p in chosen.values())):
            chosen[i] = (x,y)
    return chosen


class HeadingView(Surface):
    close_label = 'Cancel alignment'
    requires_object_mode = True

    def __init__(self, camera, target):
        self.camera, self.target = camera, target
        self.image_ref = self.drag = self.selected = self.solution = None
        self.hover = None
        self.show_all = False
        self.outlines = {}
        self.marks = {}
        self.after = False
        self.zoom, self.pan = 1., np.zeros(2)
        self.message = ''
        self.stale = False
        self.preview = Button('preview', 'Preview', self.toggle)
        self.apply = Button('apply', 'Apply', self.accept)
        self.display = Button('display', 'Show all', self.toggle_display)
        self.controls = Container('tools', [Button('back', 'Back', self.back), self.preview,
                                            self.apply, Button('cancel', 'Cancel', self.cancel),
                                            self.display])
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
        self.edges, self.walls, self.fingerprint = _verticals(bpy.context, self.target, self.matrix[:3,3])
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
        self.hover = None
        self.outlines.clear()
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
            self.hover = None
            self.after = not self.after
            if self.improved:
                self.message = ''
            self.preview.label = 'Before' if self.after else 'Preview'
            self.apply.enabled = self.after and self.improved

    def toggle_display(self):
        self.show_all = not self.show_all
        self.display.label = 'Focus' if self.show_all else 'Show all'

    @property
    def lines(self):
        return self.proposed if self.after else self.before

    def focus(self, index):
        self.hover = index
        if index is not None and (index, self.after) not in self.outlines:
            yaw = self.solution if self.after else 0.
            self.outlines[index, self.after] = projected_lines(
                self.walls.get(index, ()), self.matrix, self.lens, yaw, samples=48)

    def candidate(self, pixel):
        # In a tight cluster the neighboring line may be closer to the
        # cursor than the center of the marker the user actually clicked.
        if not self.show_all and not self.after:
            point = self.screen(pixel)
            for i, center in self.hints.items():
                if self.edges[i][1] not in self.marks and math.dist(point, center) <= 5.:
                    return i
        return nearest(self.lines, pixel, 16./self.ratio)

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
        w = min(96., max(5., (r.width-16.)/len(self.controls.children)))
        for i, button in enumerate(self.controls.children):
            button.rect = Rect(r.x+8.+w*i, r.y+6., w-4., 28.)
        self.pan[:] = 0.
        self.position()

    def position(self):
        self.hover = None
        r = self.canvas
        w, h = self.lens.width, self.lens.height
        self.ratio = max(1.e-5, min(r.width/w, r.height/h)*self.zoom)
        self.pan = np.clip(self.pan, -np.array((w,h))*self.ratio*.5, np.array((w,h))*self.ratio*.5)
        self.rect = Rect(r.x+(r.width-w*self.ratio)/2+self.pan[0],
                         r.y+(r.height-h*self.ratio)/2+self.pan[1], w*self.ratio, h*self.ratio)
        self.hints = hints(self.before, self.ratio, self.screen, self.canvas)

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
            index = self.candidate(pixel)
            if index is None:
                self.message = 'Move near a blue dot or zoom in to reveal more corners'
            else:
                self.focus(index)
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
        self.hover = None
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
        if event.type == 'MOUSEMOVE' and self.selected is None:
            inside = self.canvas.contains(event.x, event.y) and self.rect.contains(event.x, event.y)
            self.focus(self.candidate(self.pixel(event.x, event.y)) if inside else None)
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
                       'Click the matching corner in the photo. Back cancels this pick.' if self.selected is not None else
                       'Click the gold edge, then its matching photo corner.' if self.hover is not None else
                       'Hover over a line to see its walls. Click to select.' if self.show_all else
                       'Hover near a blue dot to see the corner. Wheel zooms, middle drag pans.')
        painter.text(self.message or instruction, r.x+10, r.y+75)
        painter.text('%d marks   ·   %s' % (len(self.marks), self.quality), r.x+10, r.y+49,
                     color=(.55,.89,.95,1.))
        self.controls.draw(painter, self.router)

    def draw_lines(self, painter, frame):
        import gpu
        from gpu_extras.batch import batch_for_shader

        # Explicit triangle widths keep both the dark halo and the bright
        # foreground readable on light and dark photos at any display scale.
        scale = frame.scale
        left, bottom, right, top = painter.pixel_clip()
        ox, oy, _, _ = gpu.state.viewport_get()
        clip = ((left-ox)/scale, (bottom-oy)/scale, (right-ox)/scale, (top-oy)/scale)
        ink = (.015,.045,.07,.86)
        blue = (.12,.80,1.,1.)
        gold = (1.,.71,.06,1.)
        green = (.45,1.,.42,1.)
        focus = self.selected if self.selected is not None else self.hover

        def paint(vertices, color):
            if vertices:
                painter.shader.bind()
                painter.shader.uniform_float('color', color)
                positions = [(x*scale,y*scale) for x,y in vertices]
                batch_for_shader(painter.shader, 'TRIS', {'pos':positions}).draw(painter.shader)

        def stroke(curves, radius, color):
            vertices = []
            for curve in curves:
                points = [self.screen(p) for p in curve]
                for a,b in zip(points, points[1:]):
                    line_segment(vertices, a, b, radius, clip)
            paint(vertices, color)

        if self.selected is None:
            if self.show_all:
                stroke(self.lines.values(), .65, (.05,.95,1.,.8))
            elif not self.after:
                centers = [pt for i,pt in self.hints.items()
                           if i != focus and self.edges[i][1] not in self.marks]
                for radius,color in ((5.,ink),(3.5,blue),(1.5,ink)):
                    vertices = []
                    for x,y in centers:
                        if (clip[0]+5 <= x <= clip[2]-5 and clip[1]+5 <= y <= clip[3]-5):
                            circle = [(x+radius*c,y+radius*s) for c,s in CIRCLE]
                            for a,b in zip(circle, circle[1:]):
                                vertices.extend(((x,y),a,b))
                    paint(vertices, color)
            matched = [line for i,line in self.lines.items()
                       if self.edges[i][1] in self.marks and i != focus]
            stroke(matched, 1.7, ink)
            stroke(matched, .85, green)
        if focus is not None:
            # Once a corner is locked leave the rest of the photo clear
            # for placing the second click, including the adjoining walls.
            if self.selected is None:
                walls = self.outlines[focus, self.after].values()
                stroke(walls, 1.7, ink)
                stroke(walls, .8, blue)
            edge = [self.lines[focus]]
            stroke(edge, 2.55, ink)
            stroke(edge, 1.45, gold)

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
