"""Check both runtime inventories in a factory background Blender process.

Pass -- --artifacts DIR --profiles DIR. Write candidates only inside artifacts.
The legacy builder inventory predates the mapillary reference. Report additions
explicitly without changing any input file or making a distributable ZIP.
"""
import argparse
import importlib
import json
from pathlib import Path
import shutil
import sys
import tomllib
from types import SimpleNamespace
from unittest.mock import Mock

import addon_utils
import bpy

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--profiles',type=Path,required=True)
parser.add_argument('--artifacts',type=Path,required=True)
args = parser.parse_args(sys.argv[sys.argv.index('--')+1:])
folder = args.artifacts
folder.mkdir(parents=True,exist_ok=True)
sys.dont_write_bytecode = True
bpy.context.preferences.filepaths.temporary_directory = str(folder)
manifest = tomllib.loads((ROOT/'blender_manifest.toml').read_text(encoding='utf-8'))


def inventory(name):
    path = args.profiles/(name+'.toml')
    return set(tomllib.loads(path.read_text(encoding='utf-8'))['build']['paths'])


common = inventory('common')
runtime = {file.relative_to(ROOT).as_posix()
           for part in ('mapillary','viewport','imagery','map_overlay','viewport_content','downloads','geocoding')
           for file in (ROOT/part).glob('*.py') if file.name!='example.py'}
runtime.add('mapillary/mapillary.png')
report = dict(blender=bpy.app.version_string,added=sorted(runtime-common))
common.update(runtime)
merged = (args.profiles/'common.toml').read_text(encoding='utf-8').split('paths = [')[0]
merged += 'paths = [\n'+''.join('  '+json.dumps(p)+',\n' for p in sorted(common))+']\n'
(folder/'common.toml').write_text(merged,encoding='utf-8')
for edition in ('base','pro'):
    parent = folder/edition
    package = 'blosm'
    target = parent/package
    if target.exists():
        raise ValueError('Use a fresh artifacts directory')
    for name in sorted(common | inventory(edition) | {'blender_manifest.toml'}):
        if not (ROOT/name).resolve().is_relative_to(ROOT):
            raise ValueError('Unexpected inventory path')
        destination = target/name
        destination.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(ROOT/name,destination)
    sys.path.insert(0,str(parent))
    addon = addon_utils.enable(package,default_set=True)
    assert addon and Path(addon.__file__).resolve().parent==target
    try:
        version = importlib.import_module(package+'.viewport_content.model').version
        app = addon.blenderApp.app
        assert app.isPro==(edition=='pro')
        assert version(manifest['version'])==app.version==version(addon.news._manifest['version'])
        prefs = bpy.context.preferences.addons[package].preferences
        assert prefs.osmRasterTilesUrlTemplate==addon.TILES and prefs.nominatimSearchUrl==addon.ENDPOINT
        categories = ['newsReleases','newsStories','newsPromotions']
        assert {k for k in prefs.bl_rna.properties.keys() if k.startswith('news')}==set(categories)
        assert all(getattr(prefs,k) for k in categories)
        layout = Mock()
        addon.BlosmPreferences.draw(SimpleNamespace(layout=layout,screenType='preferences',
                                                   enableExperimentalFeatures=False),bpy.context)
        fields = {call.args[1] for call in layout.prop.call_args_list}
        assert {'dataDir','osmServer'} <= fields
        labels = [call.kwargs['text'] for call in layout.mock_calls if call[0].endswith('.label')]
        assert labels.index('Access tokens and keys') < labels.index('3D and 2D Tiles:') < labels.index('Overlays:')
        assert labels.index('Access tokens and keys') < labels.index('Map news and update notices') < labels.index('Advanced settings:')
        assert [call.args[1] for call in layout.box.return_value.prop.call_args_list]==categories
        assert not any(call[0].endswith('operator') and call.args[0]=='blosm.check_news' for call in layout.mock_calls)
        endpoints = ('osmRasterTilesUrlTemplate','nominatimSearchUrl')
        assert fields.isdisjoint(endpoints)
        assert all(prefs.bl_rna.properties[key].is_hidden for key in endpoints)
        # Verify custom URLs without sending any requests.
        prefs.osmRasterTilesUrlTemplate = 'https://tiles.example.org/{z}/{x}/{y}.png'
        prefs.nominatimSearchUrl = 'https://places.example.org/search'
        osm = next(source for source in addon.map_overlay.sources() if source.id=='osm')
        assert osm.request(prefs,'',3,4,5).url=='https://tiles.example.org/3/4/5.png'
        assert addon.geocoding.Nominatim().request(prefs,'Berlin',False).url.startswith('https://places.example.org/search?')
        for key in endpoints:
            prefs.property_unset(key)
        assert prefs.osmRasterTilesUrlTemplate==addon.TILES and prefs.nominatimSearchUrl==addon.ENDPOINT
        assert bpy.ops.blosm.apply_map_extent.get_rna_type().identifier == 'BLOSM_OT_apply_map_extent'
        report[edition] = dict(version=app.version,pro=app.isPro)
    finally:
        addon_utils.disable(package,default_set=True)
        sys.path.remove(str(parent))
        for module in tuple(sys.modules):
            if module==package or module.startswith(package+'.'):
                del sys.modules[module]
report['status'] = 'passed'
(folder/'editions.json').write_text(json.dumps(report,indent=2))
print(report['base'],report['pro'])
