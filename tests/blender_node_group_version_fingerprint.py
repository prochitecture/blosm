"""5.2/5.3 fingerprint compatibility, with edited dependency rejection."""
import importlib,json,sys
from pathlib import Path
import bpy,addon_utils

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root.parent))
assert addon_utils.enable(root.name,default_set=True) is not None
identity=importlib.import_module(root.name+'.app.node_group_identity')
Library=importlib.import_module(root.name+'.building.padl_integration.assets').BuildingProgramLibrary
PadlError=importlib.import_module(root.name+'.padl.errors').PadlError
library=Library()
tree=library.tree('simple_3d')
expected=json.loads((root/'assets/prochitecture_buildings.runtime.json').read_text())['programs']['simple_3d']['fingerprint']
assert identity.graph_fingerprint(tree)==expected
count=len(bpy.data.node_groups)
assert library.tree('simple_3d')==tree and len(bpy.data.node_groups)==count
pending=[tree];seen=set();found=None
while pending:
    group=pending.pop()
    if group.as_pointer() in seen:continue
    seen.add(group.as_pointer())
    for node in group.nodes:
        if node.bl_idname=='GeometryNodeRealizeInstances' and node.inputs.get('Preserve Normals'):
            found=group,node;break
        child=getattr(node,'node_tree',None)
        if child:pending.append(child)
    if found:break
if found:
    group,node=found
    socket=node.inputs['Preserve Normals']
    assert not socket.default_value and not socket.is_linked
    assert not any(row[0]=='Preserve Normals' for row in identity.socket_records(node,node.inputs,inputs=True))
    def rejected():
        try:library.tree('simple_3d')
        except PadlError as error:assert error.code=='asset_conflict'
        else:raise AssertionError('Edited asset must be rejected')
    socket.default_value=True
    rejected()
    assert socket.default_value is True
    socket.default_value=False
    assert library.tree('simple_3d')==tree
    control=group.nodes.new('FunctionNodeInputBool')
    control.boolean=False
    group.links.new(control.outputs[0],socket)
    assert any(row[0]=='Preserve Normals' for row in identity.socket_records(node,node.inputs,inputs=True))
    rejected()
    group.nodes.remove(control)
    assert library.tree('simple_3d')==tree
assert identity.graph_fingerprint(tree)==expected
print('VERSION_FINGERPRINT_OK',bpy.app.version_string,flush=True)
