"""Cooperative, local-only visibility query for the current Blender view layer."""
import bpy
import numpy as np

from ..progressive import blender as runtime
from ..progressive.core import Job, LazyTransport
from . import results
from .geometry import Frustum, matches
from .scene import Occlusion, bounds, camera_view, in_range, outside


def tagged_building(obj):
    for key in ('building', 'building:part'):
        value = obj.get(key)
        if value and str(value).lower() not in ('no', 'false', '0'):
            return True
    return False


class Analysis:
    processing_interval = .005
    cancel_label = 'Cancel analysis'

    def __init__(self, context, provider=None):
        self.scene = context.scene
        self.view_layer = context.view_layer
        self.source = context.active_object
        self.forward = self.source.type == 'CAMERA'
        self.provider = provider
        self.photo_id = provider.photo_id(self.source) if provider else None
        self.settings = options = self.scene.blosm_visibility
        self.minimum = options.minimum/100.
        self.distance = options.distance
        self.create_collection = options.create_collection
        self.collection = options.buildings if self.forward else None
        self.area = context.area if context.area and context.area.type == 'VIEW_3D' else None
        self.window = context.window
        self.original_frame = self.scene.frame_current
        self.status = 'Preparing visibility analysis…'
        self.stale = False
        self.revision = self.skipped = self.culled = 0
        self.matches = []
        self.job = Job(self.steps(), LazyTransport(None), validate=self.validate)
        # Snapshot context-dependent sets while the initiating 3D View (and
        # its Local View, if any) is still available. Queries do not unhide.
        selectable = set(context.selectable_objects)
        visible = context.visible_objects
        self.scope = set(visible)
        self.original_selection = set(context.selected_objects) & self.scope
        self.meshes = [o for o in visible if o.type == 'MESH']
        if self.source not in selectable or self.source not in visible:
            raise ValueError('Select a visible, selectable source object')
        if self.forward:
            if self.collection is not None:
                if results.managed(self.collection):
                    raise ValueError('Choose an original building collection')
                members = set(self.collection.all_objects)
                self.targets = [o for o in self.meshes if o in selectable and o in members]
            else:
                self.targets = [o for o in self.meshes if o in selectable and tagged_building(o)]
            if not self.targets:
                raise ValueError('No selectable buildings. Import separate buildings or choose a Buildings collection')
        else:
            self.targets = [o for o in visible if o.type == 'CAMERA' and o in selectable]
            if not self.targets:
                raise ValueError('No visible, selectable cameras in this view')

    def watch(self):
        bpy.app.handlers.depsgraph_update_post.append(self.changed)

    def unwatch(self):
        if self.changed in bpy.app.handlers.depsgraph_update_post:
            bpy.app.handlers.depsgraph_update_post.remove(self.changed)

    def changed(self, scene, graph):
        if scene != self.scene or self.stale:
            return
        for item in graph.updates:
            if isinstance(item.id, (bpy.types.Mesh, bpy.types.Camera, bpy.types.Collection)) or (
                    isinstance(item.id, bpy.types.Object) and
                    (item.is_updated_geometry or item.is_updated_transform)):
                self.stale = True
                break

    def validate(self):
        if self.revision:
            return
        if (self.stale or self.original_frame != self.scene.frame_current or
                self.view_layer.objects.active != self.source):
            raise RuntimeError('The source or scene changed. Run visibility analysis again')

    def steps(self):
        self.validate()
        graph = bpy.context.evaluated_depsgraph_get()
        index = Occlusion()
        pairs = []
        indexed = set()
        boxes = {}
        if self.forward:
            view = camera_view(self.source, graph, self.scene, self.provider)
            low = high = view.eye
            # Cull obstacles as well as targets. Every point between the
            # near plane and an in-frame sample lies in this convex volume.
            frustum = Frustum(view)
            for i in range(0, len(self.meshes), 64):
                self.status = 'Checking photo frame · %d / %d' % (i, len(self.meshes))
                chunk = self.meshes[i:i+64]
                batch = np.array([bounds(o, graph) for o in chunk])
                for obj, box, keep in zip(chunk, batch, frustum.intersects(batch)):
                    if keep:
                        boxes[obj] = box
                yield None
        else:
            walls = yield from index.building(self.source, graph)
            if walls is None:
                raise ValueError('The active mesh has no vertical walls')
            indexed.add(self.source)
            building_box = low, high = bounds(self.source, graph)
        for i, target in enumerate(self.targets):
            if i%16 == 0:
                self.status = 'Checking range · %d / %d' % (i, len(self.targets))
                yield None
            if self.forward:
                box = boxes.get(target)
                if box is None:
                    self.culled += 1
                    continue
                if outside(view.eye, box, self.distance):
                    continue
                walls = yield from index.building(target, graph)
                indexed.add(target)
                if walls is None:
                    continue
            else:
                eye = np.array(target.evaluated_get(graph).matrix_world.translation)
                if outside(eye, building_box, self.distance):
                    continue
                try:
                    view = camera_view(target, graph, self.scene, self.provider)
                except ValueError:
                    self.skipped += 1
                    continue
            if not (yield from in_range(view.eye, walls[0], self.distance)):
                continue
            pairs.append((target, view, walls))
            # A distant obstacle can still hide the far end of a long
            # building whose near wall passed the range test.
            a, b = view.sightline_bounds(box if self.forward else building_box)
            low, high = np.minimum(low, a), np.maximum(high, b)
        if pairs:
            obstacles = boxes if self.forward else self.meshes
            for i, obj in enumerate(obstacles):
                if i%16 == 0:
                    self.status = 'Indexing obstacles · %d / %d' % (i, len(obstacles))
                    yield None
                if obj not in indexed:
                    box = boxes[obj] if self.forward else bounds(obj, graph)
                    yield from index.obstacle(obj, graph, (low, high), box)
            index.flush()
            for i,(obj,view,walls) in enumerate(pairs):
                self.status = 'Testing visibility · %d / %d' % (i+1, len(pairs))
                if (yield from matches(view, walls, self.minimum, index.clear)):
                    self.matches.append(obj)
                yield None

    def commit(self):
        # One undoable publication. No scene edit or selection change during
        # computation, on cancellation, or after a stale target is detected.
        self.validate()
        layer = self.view_layer
        desired = {self.source, *self.matches}
        # Query the originating view again in bulk. Per-object layer lookups
        # scale poorly and can miss a new blocker or a change to Local View.
        if self.area and (self.area not in self.window.screen.areas[:] or self.area.type != 'VIEW_3D'):
            raise RuntimeError('The original 3D View was closed')
        with bpy.context.temp_override(window=self.window, area=self.area, view_layer=layer):
            visible = set(bpy.context.visible_objects)
            selectable = set(bpy.context.selectable_objects)
            selected = set(bpy.context.selected_objects) & visible
        if visible != self.scope or not desired <= selectable:
            raise RuntimeError('Visibility changed. Run the analysis again')
        if selected != self.original_selection:
            raise RuntimeError('Selection changed. Run the analysis again')
        self.unwatch()
        if self.create_collection:
            results.update(self.scene, self.source, self.matches, self.photo_id)
            layer.update()
        for obj in selected-desired:
            obj.select_set(False, view_layer=layer)
        for obj in desired-selected:
            obj.select_set(True, view_layer=layer)
        layer.objects.active = self.source
        self.revision = 1
        kind = 'building' if self.forward else 'camera'
        plural = '' if len(self.matches) == 1 else 's'
        self.message = f'{len(self.matches):,} {kind}{plural} selected'
        if self.skipped:
            self.message += f' · {self.skipped} skipped'
        self.settings.last_result = self.message

    def cancel(self):
        self.job.cancel()
        self.unwatch()

    def finish(self, silent=False):
        self.unwatch()
        if silent:
            return
        # The scheduler can yield between the generator's last instruction
        # and marking the job complete. Publish only after cancellation is
        # no longer possible. Controller.close records the final undo step.
        if not self.job.error and not self.job.cancelled:
            try:
                self.commit()
            except (ValueError, RuntimeError, ReferenceError) as exc:
                self.job.error = exc
        if self.job.error:
            runtime.notify('ERROR', 'Visibility analysis stopped: '+str(self.job.error))
        elif self.job.cancelled:
            runtime.notify('INFO', 'Visibility analysis cancelled')
        else:
            runtime.notify('INFO', self.message)
