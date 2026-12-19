"""sST out-of-spot gap cells: flag, publication role, expression model, runner output."""
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from revise.application.config import ApplicationConfigError, _compile_engine_config
from revise.application.publication import application_metadata, output_paths
from revise.backend.ops.out_of_spot import out_of_spot_expression, read_out_of_spot_cells
from tests.application.test_ot_delivery_config import compile_doc
from tests.application.test_request import _document


def test_flag_default_off_keeps_request_and_paths(tmp_path):
    doc = _document('sc-SVC', 'sr')
    cfg = compile_doc(tmp_path, doc)
    assert cfg.sst_out_of_spot is False
    paths = output_paths(cfg)
    assert 'out_of_spot' not in paths
    meta = application_metadata(cfg, paths=paths)
    assert 'sst_out_of_spot' not in meta['effective_request']['algorithm']
    assert 'sst_out_of_spot' not in _compile_engine_config(cfg)[2].get('sc', {})

    doc['algorithm']['sst_out_of_spot'] = True
    on = compile_doc(tmp_path, doc)
    paths_on = output_paths(on)
    assert paths_on['out_of_spot'].name == f"{paths_on['svc'].stem}_out_of_spot.h5ad"
    meta_on = application_metadata(on, paths=paths_on)
    assert meta_on['effective_request']['algorithm']['sst_out_of_spot'] is True
    assert meta_on['effective_request_hash'] != meta['effective_request_hash']
    assert _compile_engine_config(on)[2]['sc']['sst_out_of_spot'] is True


@pytest.mark.parametrize('svc_type,mode,value', [('sc-SVC', 'sr', 'yes'), ('sc-SVC', 'cluster', True)])
def test_flag_rejected_outside_sr_or_non_boolean(tmp_path, svc_type, mode, value):
    doc = _document(svc_type, mode)
    doc['algorithm']['sst_out_of_spot'] = value
    with pytest.raises(ApplicationConfigError):
        compile_doc(tmp_path, doc)


def _payload(**overrides):
    payload = {'cell_id': ['g0', 'g1', 'g2'], 'x': [50.0, 0.0, 400.0], 'y': [0.0, 50.0, 400.0],
               'cell_type': ['A/x', 'B', 'A/x'], 'bandwidth': 50.0, 'max_distance': 150.0, 'source': 'test'}
    payload.update(overrides)
    return payload


def test_reader_validates_payload():
    cells = read_out_of_spot_cells(_payload(), types=['A/x', 'B'])
    assert cells.cells['cell_type'].tolist() == ['A_x', 'B', 'A_x'] and cells.bandwidth == 50.0
    with pytest.raises(ValueError, match='not reference types'):
        read_out_of_spot_cells(_payload(cell_type=['C', 'B', 'A/x']), types=['A/x', 'B'])
    with pytest.raises(ValueError, match='collide'):
        read_out_of_spot_cells(_payload(), types=['A/x', 'B'], reserved_ids=['g1'])
    with pytest.raises(ValueError, match='positive'):
        read_out_of_spot_cells(_payload(bandwidth=0), types=['A/x', 'B'])
    with pytest.raises(ValueError, match='missing'):
        read_out_of_spot_cells({'cell_id': ['a']}, types=['B'])


def test_expression_is_weighted_same_type_profile_with_reference_fallback():
    # two spots: s0 at (0,0) holds A_x and B cells, s1 at (100,0) holds A_x only
    svc_x = np.array([[1.0, 0.0], [3.0, 0.0], [0.0, 5.0], [0.0, 2.0]])
    svc_spots = ['s0', 's0', 's0', 's1']
    svc_types = ['A_x', 'A_x', 'B', 'A_x']
    cells = read_out_of_spot_cells(_payload(), types=['A/x', 'B']).cells
    fallback = pd.DataFrame([[7.0, 7.0], [9.0, 9.0]], index=['A/x', 'B'])
    out, used = out_of_spot_expression(cells, svc_x, svc_spots, svc_types, ['s0', 's1'], [[0, 0], [100, 0]], fallback,
                                       bandwidth=50.0, max_distance=150.0)
    # g0 at (50,0): equidistant to s0 (A_x mean [2,0]) and s1 (A_x [0,2]) -> [1,1]
    np.testing.assert_allclose(out[0], [1.0, 1.0])
    # g1 type B: only s0 holds B -> its profile
    np.testing.assert_allclose(out[1], [0.0, 5.0])
    # g2 far away -> reference fallback
    np.testing.assert_allclose(out[2], [7.0, 7.0])
    assert used.tolist() == [False, False, True]


def test_nearest_donor_copies_the_nearest_same_type_profile():
    svc_x = np.array([[1.0, 0.0], [3.0, 0.0], [0.0, 5.0], [0.0, 2.0]])
    svc_spots = ['s0', 's0', 's0', 's1']
    svc_types = ['A_x', 'A_x', 'B', 'A_x']
    payload = dict(_payload(), expression='nearest_donor', x=[60.0, 50.0, 900.0])
    gap = read_out_of_spot_cells(payload, types=['A/x', 'B'])
    assert gap.expression == 'nearest_donor'
    fallback = pd.DataFrame([[7.0, 7.0], [9.0, 9.0]], index=['A/x', 'B'])
    out, used = out_of_spot_expression(gap.cells, svc_x, svc_spots, svc_types, ['s0', 's1'], [[0, 0], [100, 0]],
                                       fallback, bandwidth=50.0, max_distance=150.0, mode=gap.expression)
    np.testing.assert_allclose(out[0], [0.0, 2.0])  # (60,0) is nearer s1: its A_x profile, not a blend
    np.testing.assert_allclose(out[1], [0.0, 5.0])
    np.testing.assert_allclose(out[2], [7.0, 7.0])
    assert used.tolist() == [False, False, True]
    assert read_out_of_spot_cells(_payload(), types=['A/x', 'B']).expression == 'weighted'
    with pytest.raises(ValueError, match='expression'):
        read_out_of_spot_cells(dict(_payload(), expression='diffusion'), types=['A/x', 'B'])
