"""Blender integration. Manual refresh shares in-progress work with an open map."""
import bpy
from .. import viewport, _manifest
from ..map_overlay.runtime import storage, preferences
from ..downloads.preview import Queue
from ..progressive.blender import is_busy
from .feed import Feed
from .model import eligible, version

_data = _manual = None


def current():
    global _data
    if _data is None:
        _data = Feed(storage())
    return _data


def cards(prefs, *, include_dismissed=False):
    data = current()
    return eligible(data.feed,_manifest['version'],bpy.app.version,prefs,
                    () if include_dismissed else data.dismissed)


def status():
    if not _data:
        return ''
    if _data.status=='Update check complete' and _data.feed:
        release = _data.feed[0]
        local = version(_manifest['version'])
        if local is None:
            return 'Latest stable Blosm version is '+release['version']
        if version(release['version'])<=local:
            return 'Blosm '+_manifest['version']+' is up to date'
        if version(release['min_blender_version'])>bpy.app.version:
            return 'Blosm '+release['version']+' requires Blender '+release['min_blender_version']
        return 'Blosm '+release['version']+' is available'
    return _data.status


def stop():
    global _manual
    if _manual is not None:
        current().cancel(_manual)
        _manual.close()
        _manual = None
    if bpy.app.timers.is_registered(poll):
        bpy.app.timers.unregister(poll)


def poll():
    global _manual
    _manual.step(is_busy())
    if _manual:
        return .1
    _manual.close()
    _manual = None
    for window in bpy.context.window_manager.windows:
        for area in window.screen.areas:
            if area.type=='PREFERENCES':
                area.tag_redraw()


class BLOSM_OT_CheckNews(bpy.types.Operator):
    bl_idname = 'blosm.check_news'
    bl_label = 'Check for updates'
    bl_description = 'Refresh Blosm news and release information without sending version or location data'

    def execute(self, context):
        global _manual
        if not bpy.app.online_access:
            self.report({'WARNING'},'Enable online access in Blender Preferences')
            return {'CANCELLED'}
        data = current()
        if data.owner is None:
            session = viewport.current()
            queue = getattr(session.surface,'queue',None) if session else None
            if queue is None:
                queue = _manual = Queue(1)
                bpy.app.timers.register(poll,first_interval=.01,persistent=True)
            data.refresh(queue,preferences(),True,manual=True)
        self.report({'INFO'},data.status)
        return {'FINISHED'}
