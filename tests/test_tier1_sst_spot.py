"""Spot track of the sST evaluation: aggregation to Raw spots and the scorer command built from the Raw template."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_sst_spot as spot  # noqa: E402

from test_tier1_metrics import FAST, make_sst, tm  # noqa: E402


def _grid(side=6, pitch=10.0):
    gx, gy = np.meshgrid(np.arange(side), np.arange(side))
    xy = np.column_stack([gx.ravel(), gy.ravel()]) * pitch
    return pd.Index([f's{i}' for i in range(len(xy))]), xy


def test_virtual_cells_sum_to_their_spot(tmp_path):
    names, xy = _grid()
    rng = np.random.default_rng(0)
    parent = np.repeat(np.arange(len(names) - 2), 3)                 # the last two spots get no cell
    X = rng.poisson(3, (len(parent), 7)).astype(np.float32)
    cells = AnnData(X=sparse.csr_matrix(X), obs=pd.DataFrame({'spot_name': names[parent], 'cell_type': 'T0'},
                                                               index=[f'c{i}' for i in range(len(parent))]),
                    var=pd.DataFrame(index=[f'g{i}' for i in range(7)]))
    cells.write_h5ad(tmp_path / 'svc.h5ad')
    out, record = spot.aggregate(tmp_path / 'svc.h5ad', names, xy, 'REVISE')
    expected = np.zeros((len(names), 7))
    np.add.at(expected, parent, X)
    assert list(out.obs_names) == list(names[:-2])
    assert np.allclose(out.X.toarray(), expected[:-2])
    assert np.allclose(out.obsm['spatial'], xy[:-2])
    assert record['n_spots_covered'] == len(names) - 2 and record['spot_coverage'] == pytest.approx(34 / 36)
    # no label, subtype or spot column: the scorer must label spots with Raw's own Level1
    assert not set(out.obs.columns) & set(tm.LABEL_CANDIDATES + tm.SUBTYPE_CANDIDATES + ('spot_name',))


def test_logged_output_is_expm1_before_summing(tmp_path):
    names, xy = _grid(2)
    X = np.array([[1.0, 2.0], [3.0, 0.0], [0.5, 0.5], [0.0, 4.0]], dtype=np.float32)
    cells = AnnData(X=np.log1p(X), obs=pd.DataFrame({'spot_name': names[[0, 0, 1, 3]]}, index=list('abcd')))
    cells.uns['log1p'] = {'base': None}
    cells.write_h5ad(tmp_path / 'logged.h5ad')
    out, record = spot.aggregate(tmp_path / 'logged.h5ad', names, xy, 'Spotiphy')
    assert np.allclose(out.X.toarray(), [[4.0, 2.0], [0.5, 0.5], [0.0, 4.0]], atol=1e-5)
    assert record['source_scale'].startswith('log1p')


def test_spot_names_must_be_raw_spots(tmp_path):
    names, xy = _grid(2)
    cells = AnnData(X=np.ones((2, 2), dtype=np.float32), obs=pd.DataFrame({'spot_name': ['s0', 'nope']}, index=['a', 'b']))
    cells.write_h5ad(tmp_path / 'bad.h5ad')
    with pytest.raises(ValueError, match='not Raw spots'):
        spot.aggregate(tmp_path / 'bad.h5ad', names, xy, 'REVISE')


def test_pixels_inside_the_spot_circle(tmp_path):
    names, xy = _grid(4, pitch=100.0)                               # radius 27.5
    radius, pitch = spot.spot_radius(xy)
    assert pitch == pytest.approx(100.0) and radius == pytest.approx(27.5)
    px = np.array([[0, 0], [27, 0], [0, -27.4], [28, 0], [50, 50], [100, 20], [300, 327]], dtype=float)
    assert list(spot.assign_by_position(px, xy, radius)) == [0, 0, 0, -1, -1, 1, 15]

    # chunked dense read: force several blocks
    rng = np.random.default_rng(1)
    gx, gy = np.meshgrid(np.arange(-20, 330, 5.0), np.arange(-20, 330, 5.0))
    pix = np.column_stack([gx.ravel(), gy.ravel()])
    X = rng.random((len(pix), 5)).astype(np.float32)
    image = AnnData(X=X, obs=pd.DataFrame(index=[f'p{i}' for i in range(len(pix))]))
    image.obsm['spatial'] = pix
    image.write_h5ad(tmp_path / 'tesla.h5ad')
    old = spot.CHUNK_VALUES
    spot.CHUNK_VALUES = 256 * 5
    try:
        out, record = spot.aggregate(tmp_path / 'tesla.h5ad', names, xy, 'TESLA')
    finally:
        spot.CHUNK_VALUES = old
    inside = spot.assign_by_position(pix, xy, radius)
    expected = np.zeros((len(names), 5))
    np.add.at(expected, inside[inside >= 0], X[inside >= 0])
    assert list(out.obs_names) == list(names)
    assert np.allclose(out.X.toarray(), expected, rtol=1e-5)
    assert record['n_units_in_spots'] == int((inside >= 0).sum())

    # the same pixels gzip-chunked (as TESLA / iStar are written) and as CSR, read in parallel bands
    image.write_h5ad(tmp_path / 'tesla_gzip.h5ad', compression='gzip')
    assert spot.dense_layout(tmp_path / 'tesla_gzip.h5ad')['chunked']
    assert not spot.dense_layout(tmp_path / 'tesla.h5ad')['chunked']
    sparse_image = image.copy()
    sparse_image.X = sparse.csr_matrix(X)
    sparse_image.write_h5ad(tmp_path / 'tesla_csr.h5ad')
    assert spot.dense_layout(tmp_path / 'tesla_csr.h5ad') is None
    spot.CHUNK_VALUES = 256 * 5
    try:
        for name, workers in (('tesla_gzip.h5ad', 2), ('tesla.h5ad', 3), ('tesla_csr.h5ad', 1)):
            again, rec = spot.aggregate(tmp_path / name, names, xy, 'TESLA', workers=workers)
            assert np.allclose(again.X.toarray(), expected, rtol=1e-5), name
    finally:
        spot.CHUNK_VALUES = old


TEMPLATE = ['py', 'cell/tier1_metrics.py', 'compute', '--full-slice', '--sample-id', 'S', '--method', 'Raw',
            '--raw', 'raw.h5ad', '--revise-h5ad', 'SVC.h5ad', '--detail', 'cell/Raw', '--out', 'cell/Raw/computing.csv',
            '--common-with', 'raw.h5ad', 'SVC.h5ad', 'tesla.h5ad', '--resolution-file', 'cell/REVISE/resolution.json',
            '--reference', 'ref.h5ad', '--cellphonedb', 'cpdb.zip', '--defer-c4', '--reuse-silhouette-distances',
            '--exact-threads', '4']


def test_spot_command_from_the_raw_template():
    case = Path('spot/work/S/detail/REVISE')
    argv = spot.spot_argv(TEMPLATE, python='lpy', scorer='spot/tier1_metrics.py', method='REVISE',
                          adata='spot/REVISE.h5ad', common=['raw.h5ad', 'spot/REVISE.h5ad'], case=case,
                          resolution_file='spot/REVISE/resolution.json')
    assert argv[:3] == ['lpy', 'spot/tier1_metrics.py', 'compute']
    get = lambda a, f: a[a.index(f) + 1]  # noqa: E731
    assert get(argv, '--method') == 'REVISE' and get(argv, '--detail') == str(case)
    assert get(argv, '--out') == str(case / 'computing.csv')
    assert argv[argv.index('--common-with') + 1:argv.index('--resolution-file')] == ['raw.h5ad', 'spot/REVISE.h5ad']
    assert get(argv, '--resolution-file') == 'spot/REVISE/resolution.json'
    assert get(argv, '--adata') == 'spot/REVISE.h5ad' and get(argv, '--scale') == 'counts'
    assert get(argv, '--revise-h5ad') == 'SVC.h5ad' and '--defer-c4' in argv      # REVISE subtype counts kept

    c4 = spot.spot_argv(TEMPLATE, python='lpy', scorer='s.py', method='Raw', adata=None, common=['raw.h5ad'],
                        case=case, resolution_file='r.json', c4_threads=8)
    assert '--defer-c4' not in c4 and '--exact-threads' not in c4 and '--reuse-silhouette-distances' not in c4
    assert c4[-3:] == ['--c4-only', '--c4-threads', '8'] and '--adata' not in c4
    assert get(c4, '--out') == str(case / 'c4' / 'computing.csv')
    with pytest.raises(ValueError, match='Raw command'):
        spot.spot_argv(TEMPLATE + ['--adata', 'x'], python='p', scorer='s', method='Raw', adata=None, common=[],
                       case=case, resolution_file='r')


def test_revise_summed_to_spots_scores_like_raw(tmp_path):
    """A reconstruction whose spot sums equal Raw gets Raw's labels, Raw's units and Raw's scores; without a Level2
    of its own it is sub-clustered to the REVISE subtype counts, like every other method."""
    data = make_sst(tmp_path)
    raw = data['raw']
    halves = raw.X.toarray() / 2
    cells = AnnData(X=np.vstack([halves, halves]).astype(np.float32),
                    obs=pd.DataFrame({'spot_name': list(raw.obs_names) * 2, 'cell_type': 'T0'},
                                     index=[f'vc{i}' for i in range(2 * raw.n_obs)]),
                    var=raw.var.copy())
    cells.write_h5ad(tmp_path / 'svc_half.h5ad')
    summed, _ = spot.aggregate(tmp_path / 'svc_half.h5ad', raw.obs_names, raw.obsm['spatial'], 'REVISE')
    assert np.allclose(summed.X.toarray(), raw.X.toarray())

    reference = pd.DataFrame({'l1': np.repeat(['T0', 'T1', 'T2'], 4), 'l2': ['a', 'b'] * 6},
                             index=[f'r{i}' for i in range(12)])
    common = dict(sample_id='V1', modality='sST', platform='Visium', subtype_reference=reference, **FAST)
    as_raw = tm.compute_slice_metrics(raw, None, method='Raw', **common).set_index('metric')
    as_revise = tm.compute_slice_metrics(raw, summed, method='REVISE', scale='counts', **common).set_index('metric')
    for metric in ('A1_ARI', 'A1_NMI', 'A2_ASW', 'B1_MISC', 'B3_CHAOS'):
        assert as_revise.loc[metric, 'status'] == as_raw.loc[metric, 'status'] == 'ok'
        assert as_revise.loc[metric, 'value'] == pytest.approx(as_raw.loc[metric, 'value'])
        assert as_revise.loc[metric, 'n_units'] == raw.n_obs
    assert as_revise.loc['C2_nhood_enrichment', 'note'] != 'no Level2 column in the reconstruction'
    assert as_revise.loc['A2_ASW_Level2', 'value'] == pytest.approx(as_raw.loc['A2_ASW_Level2', 'value'])


def test_summary_ranks_levels_and_checks_raw(tmp_path):
    rows = []
    values = {  # metric: {method: (cell, spot)}
        'A2_ASW': {'Raw': (0.2, 0.2), 'REVISE': (0.9, 0.25), 'TESLA': (None, 0.1)},
        'B2_MIDC': {'Raw': (5.0, 5.0), 'REVISE': (1.0, 4.0), 'TESLA': (None, 3.0)},     # lower is better
        'A1_ARI': {'Raw': (0.3, 0.4), 'REVISE': (0.95, 0.35), 'TESLA': (None, 0.2)},     # clustering: may differ
        'C3_hallmark_programs': {'Raw': (0.5, 0.6), 'REVISE': (0.4, 0.4), 'TESLA': (None, 0.1)},  # a real mismatch
    }
    for sid in ('S1', 'S2'):
        for metric, by_method in values.items():
            for method, pair in by_method.items():
                for level, value in zip(('cell', 'spot'), pair):
                    rows.append(dict(sample_id=sid, method=method, metric=metric, level=level, source='core',
                                     status='ok' if value is not None else 'n/a', value=value, n_units=10, note=''))
    pd.DataFrame(rows).to_csv(tmp_path / 'long.csv', index=False)
    wide, table, agreement, differ = spot.summarize(tmp_path / 'long.csv', tmp_path / 'out')
    t = table.set_index(['metric', 'method'])
    assert t.loc[('A2_ASW', 'REVISE'), 'mean_rank_cell'] == 1 and t.loc[('A2_ASW', 'REVISE'), 'mean_rank_spot'] == 1
    assert t.loc[('B2_MIDC', 'REVISE'), 'mean_rank_cell'] == 1 and t.loc[('B2_MIDC', 'TESLA'), 'mean_rank_spot'] == 1
    assert pd.isna(t.loc[('A2_ASW', 'TESLA'), 'mean_rank_cell'])
    a = agreement.set_index('metric')
    assert a.loc['B2_MIDC', 'best_cell'] == 'REVISE' and a.loc['B2_MIDC', 'best_spot'] == 'TESLA'
    assert list(differ['metric'].unique()) == ['C3_hallmark_programs']      # A1 is allowed to move
    assert (tmp_path / 'out' / 'cell_vs_spot_wide.csv').is_file()
