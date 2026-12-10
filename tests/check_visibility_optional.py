"""Enable a code-only Blosm distribution built without the visibility package."""
import argparse
import json
from pathlib import Path
import shutil
import sys
import tempfile

import addon_utils
import bpy

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--artifacts', type=Path, required=True)
out = parser.parse_args(sys.argv[sys.argv.index('--')+1:]).artifacts/'optional'
out.mkdir(parents=True, exist_ok=True)
bpy.context.preferences.filepaths.temporary_directory = str(out)
bpy.context.preferences.filepaths.file_preview_type = 'NONE'

# Allowlist source files. No credentials, development data or assets.
package = Path(tempfile.mkdtemp(dir=out))/'blosm'
for source in (root/'blender_manifest.toml', *root.rglob('*.py')):
    relative = source.relative_to(root)
    if relative.parts[0] in ('visibility', 'tests', '.git'):
        continue
    target = package/relative
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)

sys.path.insert(0, str(package.parent))
assert not (package/'visibility').exists()
for _ in range(2):
    addon = addon_utils.enable('blosm', default_set=True)
    assert addon and Path(addon.__file__).resolve().parent == package.resolve()
    assert hasattr(bpy.types, 'BLOSM_PT_Extent') and hasattr(bpy.types.Scene, 'blosm')
    assert hasattr(bpy.types.ViewLayer, 'blosm_mapillary_filters')
    assert not hasattr(bpy.types.Scene, 'blosm_visibility')
    assert not hasattr(bpy.types, 'BLOSM_PT_Visibility')
    assert not any(key.startswith('blosm.visibility') for key in sys.modules)
    addon_utils.disable('blosm', default_set=True)
report = dict(status='passed', blender=bpy.app.version_string, cycles=2)
(out/'result.json').write_text(json.dumps(report, indent=2), encoding='utf8')
print('Blosm without visibility activated and disabled twice')
