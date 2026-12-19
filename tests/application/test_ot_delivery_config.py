"""New assembly settings and explicit expression-source declarations."""
from dataclasses import replace

import numpy as np
import pytest
from anndata import AnnData

from revise.application.config import ApplicationConfigError, compile_application_config, load_application_yaml
from revise.application.expression import bind_expression_sources, consumer_declaration
from revise.application.publication import application_metadata, output_paths
from tests.application.test_request import _document, _write_config


def compile_doc(tmp_path, doc, **kwargs):
    source, document = load_application_yaml(_write_config(tmp_path, doc))
    return compile_application_config(document, source=source, cwd=tmp_path, **kwargs)


@pytest.mark.parametrize('mode', ['within_cluster', 'outside_cluster'])
def test_new_modes_effective_settings(tmp_path, mode):
    doc = _document('sc-SVC', 'cluster')
    doc['output']['ist_mapping'] = mode
    cfg = compile_doc(tmp_path, doc)
    assert cfg.ist_ot == {'spatial_weight': .2, 'max_cost_entries': 2_000_000, 'gene_block_size': 256}
    first = application_metadata(cfg, paths=output_paths(cfg))
    changed = replace(cfg, ist_ot={**cfg.ist_ot, 'spatial_weight': .4})
    assert first['effective_request_hash'] != application_metadata(changed, paths=output_paths(changed))['effective_request_hash']
    assert first['effective_request']['output']['ist_ot']['method'] == 'tacco'


@pytest.mark.parametrize('options', [{'spatial_weight': 1.1}, {'max_cost_entries': 0},
                                   {'gene_block_size': True}, {'unknown': 1}])
def test_invalid_ot_options(tmp_path, options):
    doc = _document('sc-SVC', 'cluster')
    doc['output'].update(ist_mapping='within_cluster', ist_ot=options)
    with pytest.raises(ApplicationConfigError):
        compile_doc(tmp_path, doc)


def test_expression_override_cannot_inherit_old_reference_declaration(tmp_path):
    doc = _document('sc-SVC', 'cluster')
    declaration = {'identity': 'measured_expression', 'scale': 'untransformed_nonnegative'}
    doc['inputs']['st']['expression'] = declaration
    doc['inputs']['reference']['expression'] = declaration
    cfg = compile_doc(tmp_path, doc)
    assert cfg.reference_expression == declaration
    replacement = tmp_path / 'new_reference.h5ad'
    AnnData(np.ones((2, 2))).write_h5ad(replacement)
    cfg = compile_doc(tmp_path, doc, reference_override=replacement)
    assert cfg.reference_expression is None
    assert cfg.st_expression == declaration


def test_source_declaration_and_unknown_behavior(tmp_path):
    cfg = compile_doc(tmp_path, _document('sc-SVC', 'cluster'))
    raw = AnnData(np.array([[.1, .2]]))
    ref = raw.copy()
    assert consumer_declaration(None, raw)['scale'] == 'unknown'
    ref.uns['revise_expression'] = {'identity': 'measured_reference', 'scale': 'untransformed_nonnegative'}
    bound = bind_expression_sources(cfg, raw, ref)
    assert bound.st_expression is None
    assert consumer_declaration(bound.reference_expression, ref) == {'matrix': 'X', 'identity': 'measured_reference'}
    ref.X[0, 0] = -1
    with pytest.raises(ValueError, match='finite and nonnegative'):
        bind_expression_sources(cfg, raw, ref)


def test_log_declaration_rejected(tmp_path):
    doc = _document('sc-SVC', 'cluster')
    doc['inputs']['st']['expression'] = {'identity': 'measured', 'scale': 'log1p'}
    with pytest.raises(ApplicationConfigError, match='log expression'):
        compile_doc(tmp_path, doc)


@pytest.mark.parametrize('failure', ['cost_limit', 'solver'])
def test_ot_failure_preserves_complete_previous_delivery(tmp_path, monkeypatch, failure):
    from revise.application.publication import publish_outputs
    from revise.utils.provenance import sha256_file
    from tests.application.test_ist_ot import _carriers
    from tests.application.test_ist_publication import config
    from tests.application.test_publication import _ctx

    cfg = config(tmp_path, 'random')
    cfg = replace(cfg, select_cell_type=None, output_dir=cfg.output_root, broad_column='parent')
    spatial, reference = _carriers()
    raw = spatial.copy()
    outputs = {'sc_svc_spatial': spatial, 'sc_svc_expr': reference}
    paths = output_paths(cfg)
    context = _ctx(tmp_path, outputs, application_config_metadata=application_metadata(cfg, paths=paths))
    publish_outputs(cfg, paths, context, raw=raw)
    context.pending_publication[0]()
    before = {role: sha256_file(path) for role, path in paths.items()}
    cfg = replace(cfg, ist_mapping='within_cluster', ist_ot={'max_cost_entries': 1} if failure == 'cost_limit' else None)
    if failure == 'solver':
        def fail(*args, **kwargs):
            raise RuntimeError('injected TACCO failure')
        monkeypatch.setattr('revise.application.ist_ot.OTKernel.couple', fail)
    context = _ctx(tmp_path, outputs, application_config_metadata=application_metadata(cfg, paths=paths))
    with pytest.raises((ValueError, RuntimeError), match='max_cost_entries|injected TACCO'):
        publish_outputs(cfg, paths, context, raw=raw)
    assert before == {role: sha256_file(path) for role, path in paths.items()}


def test_soft_rescue_requires_explicit_tacco_within_cluster(tmp_path):
    doc = _document('sc-SVC', 'cluster')
    doc['algorithm'] = {'ot_method':'tacco'}
    doc['output'].update(ist_mapping='within_cluster', ist_ot={'soft_rescue':True})
    config = compile_doc(tmp_path, doc)
    assert application_metadata(config, paths=output_paths(config))['effective_request']['output']['ist_ot']['soft_rescue'] is True
    doc['output']['ist_mapping'] = 'outside_cluster'
    with pytest.raises(ApplicationConfigError, match='soft_rescue'):
        compile_doc(tmp_path, doc)


def test_local_refinement_repair_options(tmp_path):
    doc = _document('sc-SVC', 'cluster')
    plain = compile_doc(tmp_path, doc)
    request = application_metadata(plain, paths=output_paths(plain))
    assert not {'selection', 'min_donors', 'unrefined_types'} & set(request['effective_request']['local_refinement'])
    doc['local_refinement'].update(selection='align_gain', min_donors=20, unrefined_types='single_cluster')
    config = compile_doc(tmp_path, doc)
    assert (config.local_refinement_selection, config.local_refinement_min_donors,
            config.local_refinement_unrefined_types) == ('align_gain', 20, 'single_cluster')
    changed = application_metadata(config, paths=output_paths(config))
    assert changed['effective_request']['local_refinement']['min_donors'] == 20
    assert changed['effective_request_hash'] != request['effective_request_hash']
    from revise.application.config import _compile_engine_config
    engine = [part['sc'] for part in _compile_engine_config(config) if 'sc' in part]
    assert len(engine) == 1 and {key: engine[0][key] for key in ('selection', 'min_donors', 'unrefined_types')} == {
        'selection': 'align_gain', 'min_donors': 20, 'unrefined_types': 'single_cluster'}
    assert not {'selection', 'min_donors', 'unrefined_types'} & set(
        next(part['sc'] for part in _compile_engine_config(plain) if 'sc' in part))
    for key, value in (('selection', 'best'), ('min_donors', -1), ('min_donors', True), ('min_donors', 1.5),
                       ('unrefined_types', 'drop')):
        bad = _document('sc-SVC', 'cluster')
        bad['local_refinement'][key] = value
        with pytest.raises(ApplicationConfigError, match=key):
            compile_doc(tmp_path, bad)
    spatial = _document('sp-SVC', None)
    spatial['local_refinement']['min_donors'] = 5
    with pytest.raises(ApplicationConfigError, match='min_donors'):
        compile_doc(tmp_path, spatial)


def test_oversize_groups_option(tmp_path):
    doc = _document('sc-SVC', 'cluster')
    doc['output'].update(ist_mapping='within_cluster', ist_ot={'oversize_groups': 'split'})
    config = compile_doc(tmp_path, doc)
    assert config.ist_ot['oversize_groups'] == 'split'
    doc['output']['ist_ot'] = {}
    plain = compile_doc(tmp_path, doc)
    assert 'oversize_groups' not in plain.ist_ot
    assert (application_metadata(config, paths=output_paths(config))['effective_request_hash']
            != application_metadata(plain, paths=output_paths(plain))['effective_request_hash'])
    doc['output']['ist_ot'] = {'oversize_groups': 'drop'}
    with pytest.raises(ApplicationConfigError, match='oversize_groups'):
        compile_doc(tmp_path, doc)


def test_posterior_estimator_settings(tmp_path):
    doc = _document('sc-SVC', 'cluster')
    doc['output'].update(ist_mapping='within_cluster', ist_ot={'estimator': 'posterior'})
    cfg = compile_doc(tmp_path, doc)
    assert cfg.ist_ot == {'spatial_weight': .2, 'max_cost_entries': 2_000_000, 'gene_block_size': 256,
                          'estimator': 'posterior', 'temperature': 'auto', 'strength': 'auto', 'efficiency': 'type',
                          'depth': 'harmonic'}
    meta = application_metadata(cfg, paths=output_paths(cfg))
    assert meta['effective_request']['output']['ist_ot']['method'] == 'posterior'
    doc['output']['ist_ot'] = {'estimator': 'posterior', 'temperature': 8, 'strength': None, 'efficiency': 'global'}
    cfg = compile_doc(tmp_path, doc)
    assert (cfg.ist_ot['temperature'], cfg.ist_ot['strength'], cfg.ist_ot['efficiency']) == (8.0, None, 'global')


@pytest.mark.parametrize('options', [{'estimator': 'bayes'}, {'temperature': 'auto'}, {'estimator': 'ot', 'strength': 1},
                                   {'estimator': 'posterior', 'temperature': 0},
                                   {'estimator': 'posterior', 'efficiency': 'cell'}, {'estimator': 'posterior', 'depth': 'cell'},
                                   {'estimator': 'posterior', 'soft_rescue': True}])
def test_invalid_posterior_options(tmp_path, options):
    doc = _document('sc-SVC', 'cluster')
    doc['output'].update(ist_mapping='within_cluster', ist_ot=options)
    with pytest.raises(ApplicationConfigError):
        compile_doc(tmp_path, doc)
