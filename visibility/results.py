"""Manage disposable result links without copying or moving source objects."""
import bpy

KIND = 'blosm_visibility_result'
SOURCE = 'blosm_visibility_source'


def managed(collection):
    return collection is not None and collection.get(KIND) in ('CAMERA', 'MESH')


def find(scene, source, photo_id):
    if source is None:
        return None
    for col in scene.collection.children:
        if managed(col) and col[KIND] == source.type:
            if photo_id:
                _, key, value = photo_id
                if col.get(key) == value:
                    return col
            elif col.get(SOURCE) == source:
                return col
    return None


def removable(context, photo_id):
    result = find(context.scene, context.active_object, photo_id)
    if result is not None:
        return result
    # Also let the user remove an orphaned result from the Outliner.
    col = context.view_layer.active_layer_collection.collection
    if managed(col) and col.name in context.scene.collection.children:
        return col
    return None


def _check(col):
    if col.library or col.users != 1 or col.children:
        raise ValueError('The result collection is shared or contains child collections')


def _protect(scene, dropping):
    """Keep an object in the scene even if its original links were removed by hand."""
    missing = set(dropping)
    if missing:
        for col in (scene.collection, *scene.collection.children_recursive):
            if not managed(col):
                missing.difference_update(col.objects)
                if not missing:
                    break
    return missing


def update(scene, source, matches, photo_id):
    col = find(scene, source, photo_id)
    new = col is None
    if new:
        if source.type == 'CAMERA':
            label = f'{photo_id[0]} {photo_id[2]}' if photo_id else source.name
            suffix = ' — Visible Buildings'
        else:
            label, suffix = source.name, ' — Matching Cameras'
        # Keep room for the suffix and Blender's automatic numeric suffix.
        label = label.encode('utf8')[:59-len(suffix.encode('utf8'))].decode('utf8','ignore')
        col = bpy.data.collections.new(label+suffix)
    else:
        _check(col)
    previous = set(col.objects)
    desired = {source, *matches}
    additions = desired-previous
    dropping = previous-desired
    rescue = _protect(scene, dropping)
    try:
        # Link before unlinking. On the first run populate off-scene to
        # avoid rebuilding the view layer for every linked object.
        for obj in additions:
            col.objects.link(obj)
        for obj in rescue:
            scene.collection.objects.link(obj)
        for obj in dropping:
            col.objects.unlink(obj)
        col[KIND] = source.type
        col[SOURCE] = source
        if photo_id:
            _, key, value = photo_id
            col[key] = value
        if new:
            scene.collection.children.link(col)
    except Exception:
        if new:
            bpy.data.collections.remove(col)
        else:
            for obj in previous-set(col.objects):
                col.objects.link(obj)
            for obj in set(col.objects)-previous:
                col.objects.unlink(obj)
        for obj in rescue:
            if obj.name in scene.collection.objects:
                scene.collection.objects.unlink(obj)
        raise
    return col


def remove(scene, col):
    if not managed(col) or col.name not in scene.collection.children:
        raise ValueError('Select a visibility result')
    _check(col)
    for obj in _protect(scene, col.objects):
        scene.collection.objects.link(obj)
    bpy.data.collections.remove(col)
