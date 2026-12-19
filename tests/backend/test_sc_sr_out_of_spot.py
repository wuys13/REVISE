"""sST out-of-spot gap cells in the sc-SVC SR runner (flag on / off)."""
import numpy as np
import pytest

import revise.backend.kernels.ot  # noqa: F401 (load before the fixture stubs ops.distance)

from tests.backend.test_sc_sr_guidance import _build_runner, load_sr_runner  # noqa: F401 (fixture)


def test_runner_publishes_gap_cells_only_when_enabled(load_sr_runner):
    module = load_sr_runner('sc_svc_super_resolution_application')
    runner = _build_runner(module, benchmark=False, strength=0.0, graph_enabled=False, cells_per_spot=2)
    runner.st_adata.obsm['spatial'] = np.array([[0.0, 0.0], [100.0, 0.0]])
    runner.st_adata.uns['revise_out_of_spot_cells'] = {
        'cell_id': ['gap-0', 'gap-1'], 'x': [50.0, 60.0], 'y': [40.0, 0.0], 'cell_type': ['A', 'B'],
        'bandwidth': 50.0, 'max_distance': 150.0, 'source': 'test'}
    runner.local_refinement()
    assert 'sc_svc_out_of_spot' not in runner.svc  # flag off: in-spot output only
    baseline = np.asarray(runner.svc['sc_svc_dec'].X).copy()

    runner = _build_runner(module, benchmark=False, strength=0.0, graph_enabled=False, cells_per_spot=2)
    runner.st_adata.obsm['spatial'] = np.array([[0.0, 0.0], [100.0, 0.0]])
    runner.st_adata.uns['revise_out_of_spot_cells'] = {
        'cell_id': ['gap-0', 'gap-1'], 'x': [50.0, 60.0], 'y': [40.0, 0.0], 'cell_type': ['A', 'B'],
        'bandwidth': 50.0, 'max_distance': 150.0, 'source': 'test'}
    runner.config.sst_out_of_spot = True
    runner.local_refinement()
    np.testing.assert_array_equal(np.asarray(runner.svc['sc_svc_dec'].X), baseline)  # in-spot output unchanged
    gap = runner.svc['sc_svc_out_of_spot']
    assert gap.obs_names.tolist() == ['gap-0', 'gap-1']
    assert (~gap.obs['in_spot']).all() and gap.obs['cell_type'].tolist() == ['A', 'B']
    assert gap.uns['sst_out_of_spot']['n_cells'] == 2
    np.testing.assert_array_equal(gap.obsm['spatial'], [[50.0, 40.0], [60.0, 0.0]])
    in_spot = runner.svc['sc_svc_dec']
    spot1_a = in_spot[(in_spot.obs['spot_name'] == 'spot-1') & (in_spot.obs['cell_type'] == 'A')]
    spot2_a = in_spot[(in_spot.obs['spot_name'] == 'spot-2') & (in_spot.obs['cell_type'] == 'A')]
    w1, w2 = np.exp(-(50 ** 2 + 40 ** 2) / 5000.0), np.exp(-(50 ** 2 + 40 ** 2) / 5000.0)
    holders = [(w1, spot1_a), (w2, spot2_a)]
    holders = [(w, a) for w, a in holders if a.n_obs]
    expected = sum(w * np.asarray(a.X).mean(0) for w, a in holders) / sum(w for w, _ in holders)
    np.testing.assert_allclose(np.asarray(gap.X)[0], expected)


def test_runner_requires_payload_when_enabled(load_sr_runner):
    module = load_sr_runner('sc_svc_super_resolution_application')
    runner = _build_runner(module, benchmark=False, strength=0.0, graph_enabled=False, cells_per_spot=2)
    runner.st_adata.obsm['spatial'] = np.array([[0.0, 0.0], [100.0, 0.0]])
    runner.config.sst_out_of_spot = True
    with pytest.raises(KeyError, match='revise_out_of_spot_cells'):
        runner.local_refinement()
