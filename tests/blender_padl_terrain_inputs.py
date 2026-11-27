"""Terrain change detection through Blender 5.2's GN modifier input API."""
import importlib
from pathlib import Path
import sys
from types import SimpleNamespace


def main():
    import bpy
    import addon_utils
    root=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(root.parent))
    assert addon_utils.enable(root.name,default_set=True) is not None
    OsmImport=importlib.import_module(root.name+'.app.osm_import').OsmImport
    gn=importlib.import_module(root.name+'.util.geometry_nodes')
    mesh=bpy.data.meshes.new('Terrain snapshot test')
    mesh.from_pydata([(0,0,0),(10,0,0),(0,10,0)],[],[(0,1,2)])
    terrain=bpy.data.objects.new(mesh.name,mesh)
    bpy.context.collection.objects.link(terrain)
    source=SimpleNamespace(terrain_source=terrain)
    key=lambda:OsmImport._terrain_key(source)
    baseline=key()
    modifier=terrain.modifiers.new('Terrain parameters','NODES')
    assert key()!=baseline  # A modifier without a group is valid to snapshot.
    tree=bpy.data.node_groups.new('Terrain snapshot inputs','GeometryNodeTree')
    tree.interface.new_socket(name='Geometry',in_out='INPUT',socket_type='NodeSocketGeometry')
    tree.interface.new_socket(name='Geometry',in_out='OUTPUT',socket_type='NodeSocketGeometry')
    height=tree.interface.new_socket(name='Height',in_out='INPUT',socket_type='NodeSocketFloat')
    vector=tree.interface.new_socket(name='Direction',in_out='INPUT',socket_type='NodeSocketVector')
    obj=tree.interface.new_socket(name='Reference',in_out='INPUT',socket_type='NodeSocketObject')
    node=tree.nodes.new('NodeGroupInput')
    output=tree.nodes.new('NodeGroupOutput')
    tree.links.new(node.outputs['Geometry'],output.inputs['Geometry'])
    modifier.node_group=tree
    baseline=key()
    assert key()==baseline
    for identifier,value in ((height.identifier,3.),(vector.identifier,(1.,2.,3.)),(obj.identifier,terrain)):
        before=key()
        gn.setGnInput(modifier,identifier,value)
        assert key()!=before,(identifier,value)
        assert key()==key()
    before=key()
    gn.useAttributeForGnInput(modifier,height.identifier,'terrain_height')
    assert key()!=before
    before=key()
    gn.useAttributeForGnInput(modifier,height.identifier,'other_height')
    assert key()!=before
    before=key()
    gn.setGnInput(modifier,height.identifier,3.)
    assert key()!=before  # Same literal, different active mode.
    print('PADL_TERRAIN_INPUT_SNAPSHOT_OK',flush=True)


if __name__=='__main__':main()
