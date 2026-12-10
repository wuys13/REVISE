import json
import subprocess
import sys

import pytest
import yaml

from revise.batch.catalog_dispatcher import CatalogBatchDispatcher
from revise.batch.reference_atlas import AtlasSelections, normalize_atlas_selector


def test_current_and_v2_dispatch_to_same_reader_with_distinct_versions(tmp_path, monkeypatch):
    commands = []
    release = {'version_id': 'one'}
    monkeypatch.setattr(subprocess, 'run', lambda command, **kwargs: commands.append(command) or
                        subprocess.CompletedProcess(command, 0, json.dumps({'release': release}), ''))
    selector = normalize_atlas_selector({
        'project_root': 'atlas', 'delivery_group': 'COADREAD', 'sample_id': 'reference',
    }, tmp_path)
    selections = AtlasSelections()
    selections.select(selector)
    assert commands[-1] == [sys.executable, '-B', str(tmp_path / 'atlas/tools/reference_access.py'),
                            'select', '--sample', 'reference', '--group', 'COADREAD']
    release['version_id'] = 'V2'
    selections.select(dict(selector, version='V2'))
    assert commands[-1][3:5] == ['--version', 'V2']
    with pytest.raises(ValueError, match='changed during the batch'):
        selections.select(selector)


def test_catalog_preserves_legacy_path_and_verifies_explicit_sample_for_atlas(tmp_path, monkeypatch):
    config = tmp_path / 'configs/batch_catalog.yaml'
    config.parent.mkdir()
    (tmp_path / 'samples.csv').write_text('sample_id,cancer_type,tech_class\ncell,CRC_NOS,iST\n')
    catalog = tmp_path / 'references.yaml'
    catalog.write_text(yaml.safe_dump({
        'CRC_NOS': {'tcga_code': 'COADREAD', 'reference_h5ad': 'COADREAD/reference.h5ad'},
    }))
    setup = {'manifest_path': 'samples.csv', 'catalog_path': 'references.yaml'}
    config.write_text(yaml.safe_dump(dict(setup, sc_ref_root='historical')))
    legacy = CatalogBatchDispatcher(config).plan_dispatches()[0]
    assert legacy['reference_h5ad'] == 'COADREAD/reference.h5ad'
    assert 'reference_atlas' not in legacy

    config.write_text(yaml.safe_dump(dict(setup, reference_atlas={'project_root': 'atlas'})))

    def select(self, selector):
        assert selector['delivery_group'] == 'COADREAD'
        if selector['sample_id'] != 'reference':
            raise ValueError('Requested atlas sample not delivered')
        return {'reference': {'path': '/version/COADREAD/reference.h5ad'}}

    monkeypatch.setattr(AtlasSelections, 'select', select)
    modern = CatalogBatchDispatcher(config).plan_dispatches()[0]
    assert modern['reference_h5ad'] == '/version/COADREAD/reference.h5ad'
    catalog.write_text(yaml.safe_dump({'CRC_NOS': {'reference_sample_id': 'missing',
                                                   'delivery_group': 'COADREAD'}}))
    with pytest.raises(ValueError, match='not delivered'):
        CatalogBatchDispatcher(config).plan_dispatches()
