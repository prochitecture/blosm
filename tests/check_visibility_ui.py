"""Interactive visibility lifecycle. Run only in a fresh, isolated Blender window."""
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
import traceback

import addon_utils
import bpy

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT.parent), str(ROOT/'tests')]
from visibility_fixtures import grid, setup_scene

parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
out = parser.parse_args(sys.argv[sys.argv.index('--')+1:]).artifacts
out.mkdir(parents=True, exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(out)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'
bpy.context.preferences.edit.use_global_undo = True
assert addon_utils.enable(ROOT.name, default_set=True)
ui = importlib.import_module(ROOT.name+'.visibility.blender')
runtime = ui.runtime
window = bpy.context.window
state = dict(phase='setup', started=time.monotonic(), ticks=0)
checks = []


def check(name, condition):
    assert condition, name
    checks.append(name)


def finish(error=None):
    if runtime.active:
        runtime.active.close(silent=True)
    addon_utils.disable(ROOT.name, default_set=True)
    report = dict(status='failed' if error else 'passed', checks=checks, error=error,
                  blender=bpy.app.version_string, ticks=state['ticks'],
                  seconds=time.monotonic()-state['started'])
    (out/'ui.json').write_text(json.dumps(report, indent=2), encoding='utf8')
    print(json.dumps(report), flush=True)
    bpy.ops.wm.quit_blender()


def start():
    assert bpy.ops.blosm.analyze_visibility('INVOKE_DEFAULT', True) == {'FINISHED'}
    assert runtime.active
    state['task'] = runtime.active.adapter


def unchanged():
    return (set(bpy.context.selected_objects)=={bpy.context.scene.objects['Source']}
            and not ui.current_result(bpy.context))


def test(ctx):
    phase = state['phase']
    if phase == 'setup':
        window.event_simulate(type='ESC', value='PRESS')
        window.event_simulate(type='ESC', value='RELEASE')
        scene, mesh = setup_scene()
        grid(scene, mesh, 1600)
        scene.blosm_visibility.create_collection = True
        ctx.space_data.show_region_ui = True
        bpy.ops.ed.undo_push(message='Visibility test scene')
        state['phase'] = 'start'
    elif phase == 'start':
        start()
        check('Panel and operator available', hasattr(bpy.types, 'BLOSM_PT_Visibility')
              and not bpy.ops.blosm.analyze_visibility.poll())
        state['phase'] = 'cancel'
    elif phase == 'cancel':
        task = state['task']
        check('No partial selection or collection', runtime.active and unchanged())
        bpy.ops.blosm.cancel_progressive()
        check('Cancellation preserves selection and removes handler',
              task.job.cancelled and unchanged() and not runtime.active and
              task.changed not in bpy.app.handlers.depsgraph_update_post)
        start()
        ctx.scene.objects['Block'].location.x += .5
        ctx.view_layer.update()
        state['phase'] = 'stale'
    elif phase == 'stale' and not runtime.active:
        check('Stale geometry cannot publish', state['task'].job.error and unchanged())
        start()
        state['phase'] = 'finish'
    elif phase == 'finish':
        if runtime.active:
            state['ticks'] += 1
            assert unchanged()
            return
        task = state['task']
        if task.job.error:
            raise task.job.error
        col = ui.current_result(ctx)
        check('UI event loop progressed during search', state['ticks'] > 0)
        check('Completed selection equals collection', col and len(col.objects) > 1
              and set(ctx.selected_objects)==set(col.objects) and ctx.active_object.name=='Source')
        check('No completion handler leak', task.changed not in bpy.app.handlers.depsgraph_update_post)
        state['selected'] = {o.name for o in ctx.selected_objects}
        bpy.ops.ed.undo()
        check('Undo restores the pre-query state', unchanged())
        bpy.ops.ed.redo()
        check('Redo restores membership and selection',
              {o.name for o in ui.current_result(bpy.context).objects} == state['selected']
              and {o.name for o in bpy.context.selected_objects} == state['selected'])
        state['phase'] = 'remove'
    elif phase == 'remove':
        assert bpy.ops.blosm.remove_visibility_result('EXEC_DEFAULT', True)=={'FINISHED'}
        check('Removal keeps the selection and all objects', not ui.current_result(ctx)
              and {o.name for o in ctx.selected_objects} == state['selected'])
        bpy.ops.ed.undo()
        check('Undo removal restores collection', ui.current_result(bpy.context) is not None)
        start()
        task = state['task']
        bpy.ops.ed.undo()
        check('Undo cancels active query', not runtime.active and task.job.cancelled
              and task.changed not in bpy.app.handlers.depsgraph_update_post)
        return True


def tick():
    try:
        if time.monotonic()-state['started'] > 90:
            raise TimeoutError(state['phase'])
        area = next(a for a in window.screen.areas if a.type=='VIEW_3D')
        region = next(r for r in area.regions if r.type=='WINDOW')
        with bpy.context.temp_override(window=window, area=area, region=region):
            done = test(bpy.context)
        if done:
            finish()
            return None
        return .04
    except Exception:
        finish(traceback.format_exc())
        return None


bpy.app.timers.register(tick, first_interval=.7)
