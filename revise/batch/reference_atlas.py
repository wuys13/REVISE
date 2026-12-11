"""Choose a reference through the atlas's signed release reader."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys


def normalize_atlas_selector(value: dict, base: Path) -> dict:
    required = {'project_root', 'delivery_group', 'sample_id'}
    if not isinstance(value, dict) or not required <= value.keys():
        raise ValueError('inputs.reference.atlas requires project_root, delivery_group and sample_id')
    if value.keys() - required - {'version', 'registry', 'label_policy'}:
        raise ValueError('inputs.reference.atlas only accepts project_root, delivery_group, sample_id, version, '
                         'registry and label_policy')
    if any(not isinstance(item, str) or not item.strip() for item in value.values()):
        raise ValueError('inputs.reference.atlas fields must be nonempty strings')
    if 'version' in value and 'registry' in value:
        raise ValueError('inputs.reference.atlas.version and registry are mutually exclusive')
    selector = dict(value, project_root=str((base / value['project_root']).resolve()))
    if 'registry' in selector:
        selector['registry'] = str((base / selector['registry']).resolve())
    return selector


class AtlasSelections:
    """Ensure a batch using a current registry does not mix reference releases."""

    def __init__(self):
        self._releases = {}

    def select(self, selector: dict) -> dict:
        project = Path(selector['project_root'])
        reader = project / 'tools/reference_access.py'
        command = [sys.executable, '-B', str(reader)]
        if 'registry' in selector:
            command.extend(('--registry', selector['registry']))
        if 'version' in selector:
            command.extend(('--version', selector['version']))
        command.extend(('select', '--sample', selector['sample_id'], '--group', selector['delivery_group']))
        result = subprocess.run(command, capture_output=True, text=True, cwd=project)
        if result.returncode:
            raise ValueError(f"Cannot select atlas reference {selector['sample_id']}: {result.stderr.strip()}")
        evidence = json.loads(result.stdout)
        if 'version' not in selector:
            registry = (project, selector.get('registry'))
            if self._releases.setdefault(registry, evidence['release']) != evidence['release']:
                raise ValueError('The current atlas release changed during the batch; retry with a stable or explicit version')
        return evidence
