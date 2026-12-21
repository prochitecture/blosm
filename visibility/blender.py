"""Selection tools for camera/building visibility in the Blosm sidebar."""
import bpy
from bpy.props import BoolProperty, FloatProperty, PointerProperty, StringProperty

from ..progressive import blender as runtime
from . import results
from .analysis import Analysis

_provider = None


def current_result(context):
    source = context.active_object
    identity = _provider.photo_id(source) if source and _provider else None
    return results.removable(context, identity)


class BLOSM_PG_Visibility(bpy.types.PropertyGroup):
    distance: FloatProperty(
        name='Max distance (m)', default=200., min=0., soft_max=1000., precision=1,
        description='Distance to the nearest wall in Blosm metres. Zero removes the distance limit')
    minimum: FloatProperty(
        name='Min visibility', subtype='PERCENTAGE', default=20., min=0., max=100., precision=1,
        description='Minimum percentage of camera-facing wall area in frame and unobstructed. '
                    'Zero still requires a visible sample')
    buildings: PointerProperty(
        name='Buildings', type=bpy.types.Collection,
        description='Use meshes in this collection and its children. Leave empty for OSM building tags')
    create_collection: BoolProperty(
        name='Create temporary collection', default=False,
        description='Link the source and matches to a reusable result collection. '
                    'It persists until removed, including when saving the scene')
    last_result: StringProperty(options={'SKIP_SAVE'})


class BLOSM_OT_AnalyzeVisibility(bpy.types.Operator):
    bl_idname = 'blosm.analyze_visibility'
    bl_label = 'Analyze visibility'
    bl_description = 'Select matches and keep the active camera or building selected'
    bl_options = {'UNDO'}

    @classmethod
    def poll(cls, context):
        obj = context.active_object
        return (context.mode == 'OBJECT' and obj is not None and
                obj.type in ('CAMERA', 'MESH') and not runtime.is_busy())

    def invoke(self, context, event):
        if bpy.app.background:
            return self.execute(context)
        try:
            task = Analysis(context, _provider)
            runtime.start(task, context)
            task.watch()
        except (ValueError, RuntimeError, ReferenceError) as exc:
            self.report({'WARNING'}, str(exc))
            return {'CANCELLED'}
        return {'FINISHED'}

    def execute(self, context):
        # Scripting and headless Blender get the same query, completed inline.
        try:
            task = Analysis(context, _provider)
            while not task.job.done:
                task.job.step()
            if task.job.error:
                raise task.job.error
            task.commit()
        except (ValueError, RuntimeError, ReferenceError) as exc:
            self.report({'WARNING'}, str(exc))
            return {'CANCELLED'}
        self.report({'INFO'}, task.message)
        return {'FINISHED'}


class BLOSM_OT_RemoveVisibilityResult(bpy.types.Operator):
    bl_idname = 'blosm.remove_visibility_result'
    bl_label = 'Remove result collection'
    bl_description = 'Remove the temporary collection and preserve its objects'
    bl_options = {'UNDO'}

    @classmethod
    def poll(cls, context):
        return context.mode == 'OBJECT' and not runtime.is_busy() and current_result(context) is not None

    def execute(self, context):
        try:
            results.remove(context.scene, current_result(context))
        except (ValueError, RuntimeError) as exc:
            self.report({'WARNING'}, str(exc))
            return {'CANCELLED'}
        context.scene.blosm_visibility.last_result = ''
        return {'FINISHED'}


class BLOSM_PT_Visibility(bpy.types.Panel):
    bl_label = 'Visibility analysis'
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_context = 'objectmode'
    bl_category = 'Blosm'
    bl_options = {'DEFAULT_CLOSED'}

    @classmethod
    def poll(cls, context):
        from ..imagery.registry import selected
        return selected(context, 'mapillary')

    def draw(self, context):
        layout = self.layout
        options = context.scene.blosm_visibility
        obj = context.active_object
        task = getattr(runtime.active, 'adapter', None)
        if isinstance(task, Analysis):
            layout.label(text=runtime.active.status)
            layout.operator('blosm.cancel_progressive', text=task.cancel_label, icon='CANCEL')
            return
        if obj and obj.type in ('CAMERA', 'MESH'):
            forward = obj.type == 'CAMERA'
            layout.label(text='Camera → Buildings' if forward else 'Building → Cameras',
                         icon='CAMERA_DATA' if forward else 'MESH_DATA')
            reason = None
            if forward:
                try:
                    if _provider and _provider.photo_id(obj):
                        _provider.frame(obj)
                    elif obj.data.type not in ('PERSP', 'ORTHO'):
                        reason = 'Unsupported camera type'
                except ValueError as exc:
                    reason = str(exc)
            if reason:
                layout.label(text=reason, icon='INFO')
            else:
                col = layout.column(align=True)
                col.enabled = not runtime.is_busy()
                if forward:
                    col.label(text='Buildings collection (optional)')
                    col.prop(options, 'buildings', text='')
                    if not options.buildings:
                        col.label(text='Using OSM building tags', icon='INFO')
                col.prop(options, 'distance')
                col.prop(options, 'minimum', slider=True)
                col.prop(options, 'create_collection')
                col.operator_context = 'INVOKE_DEFAULT'
                col.operator('blosm.analyze_visibility', icon='RESTRICT_SELECT_OFF',
                             text='Select visible buildings' if forward else 'Select matching cameras')
                if options.last_result:
                    layout.label(text='Last run · '+options.last_result)
        else:
            layout.label(text='Select a camera or building mesh')
        result = current_result(context)
        if result:
            box = layout.box()
            identity = _provider.photo_id(obj) if obj and _provider else None
            label = result.name
            if identity and result.get(identity[1]) == identity[2]:
                label = identity[2]
            box.label(text=label, icon='OUTLINER_COLLECTION')
            box.operator('blosm.remove_visibility_result', icon='X')


_CLASSES = (BLOSM_PG_Visibility, BLOSM_OT_AnalyzeVisibility,
            BLOSM_OT_RemoveVisibilityResult, BLOSM_PT_Visibility)


def register(provider=None):
    global _provider
    _provider = provider
    for cls in _CLASSES:
        bpy.utils.register_class(cls)
    bpy.types.Scene.blosm_visibility = PointerProperty(type=BLOSM_PG_Visibility)


def unregister():
    global _provider
    del bpy.types.Scene.blosm_visibility
    for cls in reversed(_CLASSES):
        bpy.utils.unregister_class(cls)
    _provider = None
