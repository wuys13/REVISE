"""iST refinement pilot driver: the parts that decide what is run and how held-out genes are scored."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import tier1_ist_refine_pilot as pilot  # noqa: E402

DELIVERED = {'input_root': 'inputs', 'output_root': 'outputs',
             'local_refinement': {'mode': 'cluster', 'resolutions': [0.6, 0.7, 0.8]},
             'output': {'ist_ot': {'mapping': 'within_cluster', 'soft_rescue': True}}}


def test_v0_is_the_delivered_configuration():
    assert pilot.variant_document(DELIVERED, 'v0') == DELIVERED


def test_variants_change_only_their_own_settings():
    before = json.dumps(DELIVERED, sort_keys=True)
    for name in pilot.VARIANTS:
        document = pilot.variant_document(DELIVERED, name)
        assert document['local_refinement']['mode'] == 'cluster'
        assert document['output']['ist_ot']['mapping'] == 'within_cluster'
        assert {k for k in document if document[k] != DELIVERED[k]} <= {'local_refinement', 'output'}
    assert json.dumps(DELIVERED, sort_keys=True) == before                  # the source document is not modified
    gain = pilot.variant_document(DELIVERED, 'gain_support')
    assert gain['local_refinement'] == {'mode': 'cluster', 'resolutions': pilot.GRID, 'selection': 'align_gain',
                                        'min_donors': 20, 'unrefined_types': 'single_cluster'}
    assert gain['output']['ist_ot']['soft_rescue'] is False
    grid = pilot.variant_document(DELIVERED, 'grid')['output']['ist_ot']
    assert grid == {'mapping': 'within_cluster', 'soft_rescue': True, 'oversize_groups': 'split'}


@pytest.mark.parametrize('name', list(pilot.VARIANTS))
def test_variant_settings_are_accepted_by_the_application_configuration(tmp_path, name):
    from revise.application.config import compile_application_config, load_application_yaml
    from tests.application.test_request import _document, _write_config
    document = _document('sc-SVC', 'cluster')
    document.setdefault('algorithm', {})['ot_method'] = 'tacco'
    document['output'].update(ist_mapping='within_cluster', ist_ot={'soft_rescue': True})
    document = pilot.variant_document(document, name)
    source, loaded = load_application_yaml(_write_config(tmp_path, document))
    config = compile_application_config(loaded, source=source, cwd=tmp_path)
    settings = pilot.VARIANTS[name].get('local_refinement', {})
    assert config.local_refinement_selection == settings.get('selection')
    assert config.local_refinement_min_donors == settings.get('min_donors')
    assert config.local_refinement_unrefined_types == settings.get('unrefined_types')
    changes = pilot.VARIANTS[name].get('output.ist_ot', {})
    assert config.ist_ot['soft_rescue'] is changes.get('soft_rescue', True)
    assert config.ist_ot.get('oversize_groups') == changes.get('oversize_groups')


def test_held_out_genes_are_a_fixed_fifth_of_the_shared_genes():
    spatial = [f'g{i}' for i in range(100)] + ['only_spatial']
    reference = [f'g{i}' for i in range(100)] + [f'r{i}' for i in range(500)]
    held = pilot.held_out_genes(spatial, reference)
    assert len(held) == 20 and set(held) <= set(spatial) & set(reference)
    assert held == pilot.held_out_genes(reversed(spatial), reference)       # order of the inputs does not matter
    assert held != pilot.held_out_genes(spatial, reference, seed=7)


def test_holdout_metrics_reward_real_within_type_structure():
    rng = np.random.default_rng(0)
    cells, genes = 600, 30
    labels = np.repeat(np.array(['a', 'b', 'c']), 200)
    type_mean = rng.gamma(2.0, 2.0, (3, genes))[np.repeat(np.arange(3), 200)]
    state = rng.gamma(4.0, 0.25, (cells, 1)) * rng.gamma(4.0, 0.25, (cells, genes))
    truth = rng.poisson(type_mean * state * 5).astype(float)
    total = np.full(cells, 1000.0)
    faithful = pilot.holdout_metrics(type_mean * state * 5, truth, total, total, labels)
    flat = pilot.holdout_metrics(type_mean * 5, truth, total, total, labels)
    assert faithful['cells'] == cells and faithful['genes'] == genes
    assert faithful['gene_pearson_within_type'] > 0.3 > abs(flat['gene_pearson_within_type_mean'])
    assert faithful['rmse'] < flat['rmse']
    assert flat['gene_pearson'] > 0.3                                        # type means alone carry the gene level
    exact = pilot.holdout_metrics(truth, truth, total, total, labels)
    assert exact['rmse'] == 0 and exact['mae_fraction'] == 0 and exact['cell_pearson'] == pytest.approx(1)
    summary, by_gene = pilot.holdout_metrics(type_mean * state * 5, truth, total, total, labels, per_gene=True)
    assert summary == faithful and all(len(values) == genes for values in by_gene.values())
    assert np.sqrt(by_gene['mse'].mean()) == pytest.approx(summary['rmse'])
    assert np.median(by_gene['pearson_within_type']) == pytest.approx(summary['gene_pearson_within_type'])


def test_holdout_metrics_leave_out_cells_without_counts():
    truth = np.array([[1.0, 2.0, 3.0], [0.0, 0.0, 0.0], [2.0, 1.0, 5.0], [4.0, 0.0, 1.0]])
    totals = np.array([10.0, 0.0, 10.0, 10.0])
    result = pilot.holdout_metrics(truth, truth, totals, totals, np.array(['a', 'a', 'a', 'a']))
    assert result['cells'] == 3


def test_production_finds_the_delivery_and_checks_the_configuration_hash(tmp_path):
    sid = 'P__D__s1'
    root = tmp_path / 'prod'
    out = root / 'outputs' / sid / sid
    out.mkdir(parents=True)
    config = root / 'configs' / sid / 'batch.yaml'
    config.parent.mkdir(parents=True)
    config.write_text(json.dumps(DELIVERED))
    a1 = tmp_path / 'a1'
    pilot.write(a1 / 'work' / sid / 'REVISE' / 'receipt.json',
                dict(argv=['score', '--adata', str(out / 'SVC.h5ad'), '--raw', str(out / 'raw.h5ad')]))
    entry = dict(status='succeeded', output=str(out), config=str(config), config_sha256=pilot.sha256(config),
                 interpreter='/env/python')
    pilot.write(root / 'status.json', {sid: entry})
    found = pilot.production(sid, a1, (root,))
    assert found['output'] == str(out) and found['config'] == str(config) and found['interpreter'] == '/env/python'
    config.write_text(json.dumps(DELIVERED | {'output_root': 'elsewhere'}))
    with pytest.raises(SystemExit, match='recorded hash'):
        pilot.production(sid, a1, (root,))
    with pytest.raises(SystemExit, match='not under a known production root'):
        pilot.production(sid, a1, (tmp_path / 'other',))


def test_variant_scorer_command_points_at_the_variant_and_its_units(tmp_path):
    argv = ['py', 'scorer.py', 'compute', '--raw', '/old/raw.h5ad', '--revise-h5ad', '/old/SVC.h5ad', '--common-with',
            '/old/raw.h5ad', '/old/SVC.h5ad', '/other/Tangram.h5ad', '--adata', '/old/SVC.h5ad', '--units-file',
            '/old/units.csv', '--resolution-file', '/old/resolution.json']
    out = tmp_path / 'new'
    old = pilot.variant_argv(argv, '/old/SVC.h5ad', '/old/raw.h5ad', out, 'old', None)
    assert old.count(str(out / 'SVC.h5ad')) == 3 and old.count(str(out / 'raw.h5ad')) == 2
    assert '/other/Tangram.h5ad' in old and pilot.option(old, '--units-file') == '/old/units.csv'
    assert pilot.option(old, '--resolution-file') == '/old/resolution.json' and len(old) == len(argv)
    common = pilot.variant_argv(argv, '/old/SVC.h5ad', '/old/raw.h5ad', out, 'common', tmp_path / 'u.csv')
    assert pilot.option(common, '--units-file') == str(tmp_path / 'u.csv')
    own = pilot.variant_argv(argv, '/old/SVC.h5ad', '/old/raw.h5ad', out, 'own', None)
    assert '--units-file' not in own and '/old/units.csv' not in own and len(own) == len(argv) - 2
    assert pilot.option(own, '--resolution-file') == '/old/resolution.json'
    assert argv[4] == '/old/raw.h5ad'                                        # the stored command is not modified
