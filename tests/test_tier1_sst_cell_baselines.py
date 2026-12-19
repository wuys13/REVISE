"""sST cell-level baselines: Sim2Real-ST sampling at the REVISE scoring positions, the native iStar / TESLA
labelling rules, the expression scale and the scorer commands."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_sst_cell_baselines as cb  # noqa: E402

from test_tier1_metrics import FAST, make_sst, tm  # noqa: E402

TRANSFORM = dict(linear=[[0.0, 3.0], [3.0, 0.0]], shift=[5.0, -2.0], crop_origin=[10, 20], resize_scale=2.5,
                 xenium_mpp=1.0)


def test_to_image_is_the_baseline_prepare_image_mapping():
    xy = np.array([[100.0, 40.0], [7.0, 9.0]])
    native = xy @ np.array(TRANSFORM['linear']) + np.array(TRANSFORM['shift'])        # delivered -> image pixels
    expected = (native - np.array(TRANSFORM['crop_origin'])) * TRANSFORM['resize_scale']
    assert np.allclose(cb.to_image(xy, TRANSFORM), expected)


def test_istar_patch_is_the_row_major_grid_row_that_contains_the_point():
    h, w = 5, 7
    rows, cols = np.indices((h, w))
    centre = np.column_stack([(cols.ravel() + .5) * 16, (rows.ravel() + .5) * 16])  # iStar spatial_image
    rng = np.random.default_rng(0)
    pick = rng.integers(0, h * w, 50)
    points = centre[pick] + rng.uniform(-7.9, 7.9, (50, 2))
    got, ij = cb.istar_rows(points, (h, w))
    assert np.array_equal(got, pick)
    assert np.array_equal(ij, np.column_stack([rows.ravel()[pick], cols.ravel()[pick]]))
    # Sim2Real-ST evaluate.sample_grid: ij = floor(xy[:, ::-1] / 16); index = i * w + j
    ij2 = np.floor(points[:, ::-1] / 16).astype(int)
    assert np.array_equal(got, ij2[:, 0] * w + ij2[:, 1])
    with pytest.raises(ValueError, match='outside the iStar grid'):
        cb.istar_rows(np.array([[w * 16 + 1.0, 3.0]]), (h, w))


def test_tesla_nearest_superpixel():
    superpixels = np.array([[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]])
    got, distance = cb.tesla_rows(np.array([[1.0, 1.0], [9.0, 2.0], [2.0, 8.0]]), superpixels)
    assert list(got) == [0, 1, 2] and distance.max() < 3


# upstream iStar (3cb0e53) marker_score.compute_score and pixannot.predict, verbatim apart from the imports
def _upstream_compute_score(cnts, mask=None, factor=None):
    if mask is not None:
        cnts[~mask] = np.nan
    cnts -= np.nanmin(cnts, (0, 1))
    cnts /= np.nanmax(cnts, (0, 1)) + 1e-12
    score = cnts.mean(-1)
    return score


def _upstream_predict(scores, sample=False):
    mask = np.isfinite(scores).all(-1)
    labels = np.full(mask.shape, -1)
    labels[mask] = scores[mask].argmax(-1)
    return labels


def test_istar_scores_match_upstream_pixannot():
    rng = np.random.default_rng(1)
    h, w, n = 6, 8, 5
    columns = rng.gamma(2, 1, (h * w, n)).astype(np.float32)
    mask = rng.random((h, w)) > 0.2
    groups = {'B': [0, 3], 'A': [1], 'C': [2, 4]}
    scores, labels = cb.istar_scores(columns, groups, mask)
    assert labels == ['A', 'B', 'C']
    expected = np.stack([_upstream_compute_score(columns[:, groups[k]].reshape(h, w, -1).copy(), mask)
                         for k in labels], -1)
    assert np.allclose(scores, expected, equal_nan=True)
    pred = cb.istar_predict(scores)
    assert np.array_equal(pred, _upstream_predict(expected))
    assert (pred[~mask] == -1).all() and (pred[mask] >= 0).all()


def test_tesla_regions_overlap_by_highest_cluster_marker_mean_and_none_is_nan():
    H, W = 4, 4
    pred_a = np.zeros((H, W), int)
    pred_a[:, 2:] = 1                                   # type A: cluster 1 (right half) is the target
    pred_b = np.zeros((H, W), int)
    pred_b[2:, :] = 5                                   # type B: cluster 5 (bottom half) is the target
    results = {'A': dict(pred=pred_a, target=[1], c_m={1: 0.6, 0: 0.1}),
               'B': dict(pred=pred_b, target=[5], c_m={5: 0.9, 0: 0.2})}
    factor = 0.5                                        # full image 8 x 8 -> 4 x 4 map
    points = np.array([[1, 6], [6, 1], [6, 6], [1, 1]], float)   # (row, col) in the full image
    labels, hits = cb.tesla_labels(points, results, factor, (H, W))
    assert list(labels) == ['A', 'B', 'B', None]       # overlap at bottom right: B (c_m 0.9 > 0.6)
    assert list(hits) == [1, 1, 2, 0]


def test_markers_are_unique_and_from_the_method_genes():
    rng = np.random.default_rng(2)
    genes = [f'g{i}' for i in range(30)]
    types = np.repeat(['T0', 'T1', 'T2'], 60)
    X = rng.poisson(1.0, (len(types), len(genes))).astype(np.float32)
    for t, start in (('T0', 0), ('T1', 5), ('T2', 10)):
        X[types == t, start:start + 4] += rng.poisson(20, ((types == t).sum(), 4))
    X[:, 20] += np.where(types == 'T0', 30, 0) + np.where(types == 'T1', 25, 0)   # shared, goes to T0 only
    ref = AnnData(X=X, obs=pd.DataFrame({'revise_broad': types}, index=[f'c{i}' for i in range(len(types))]),
                  var=pd.DataFrame(index=genes))
    rows, record = cb.marker_table(ref, 'revise_broad', genes[:25], n=5)
    table = pd.DataFrame(rows)
    assert table['gene'].is_unique and set(table['gene']) <= set(genes[:25])
    assert set(table.loc[table['label'] == 'T1', 'gene']) >= {'g5', 'g6', 'g7', 'g8'}
    assert table.loc[table['gene'] == 'g20', 'label'].tolist() == ['T0']
    assert record['types'] == ['T0', 'T1', 'T2'] and record['types_without_markers'] == []


def test_normalized_kept_genes_equal_full_gene_normalize_total():
    rng = np.random.default_rng(3)
    full = rng.gamma(1.5, 2, (6, 12)).astype(np.float32)
    keep = [1, 4, 5, 9]
    got = cb.normalized(full.sum(1, dtype=np.float64), full[:, keep])
    import scanpy as sc
    ref = AnnData(X=full.copy())
    sc.pp.normalize_total(ref, target_sum=1e4)
    assert np.allclose(got, ref.X[:, keep], rtol=1e-5)


def test_matrix_pass_reads_sampled_rows_and_marker_columns(tmp_path, monkeypatch):
    rng = np.random.default_rng(4)
    X = rng.gamma(1, 1, (50, 9)).astype(np.float32)
    AnnData(X=X).write_h5ad(tmp_path / 'm.h5ad')
    monkeypatch.setattr(cb, 'VALUES_PER_BAND', 9 * 7)            # several bands
    rows, totals, kept, markers = cb.matrix_pass(tmp_path / 'm.h5ad', [3, 40, 3, 17, 49], [0, 2, 8], [1, 5], 1)
    assert list(rows) == [3, 17, 40, 49]
    assert np.allclose(totals, X[rows].sum(1), rtol=1e-6)
    assert np.allclose(kept, X[rows][:, [0, 2, 8]]) and np.allclose(markers, X[:, [1, 5]])


TEMPLATE = ['py', 'cell/tier1_metrics.py', 'compute', '--full-slice', '--sample-id', 'S', '--method', 'REVISE',
            '--raw', 'raw.h5ad', '--revise-h5ad', 'SVC.h5ad', '--detail', 'cell/REVISE', '--out', 'cell/c.csv',
            '--common-with', 'raw.h5ad', 'SVC.h5ad', 'TESLA.h5ad', '--adata', 'SVC.h5ad', '--positions',
            'positions.csv', '--resolution-file', 'cell/REVISE/resolution.json', '--defer-c4',
            '--reuse-silhouette-distances', '--exact-threads', '4']


def test_commands_from_the_cell_level_template():
    get = lambda a, f: a[a.index(f) + 1]  # noqa: E731
    case = Path('new/S/TESLA/score')
    core = cb.core_argv(TEMPLATE, python='lpy', scorer='cell/tier1_metrics.py', method='TESLA',
                        adata='new/S/TESLA/cells.h5ad', case=case, label_col='TESLA_type', scale='normalized',
                        positions='positions.csv')
    assert get(core, '--method') == 'TESLA' and get(core, '--adata') == 'new/S/TESLA/cells.h5ad'
    assert get(core, '--label-col') == 'TESLA_type' and get(core, '--scale') == 'normalized'
    assert get(core, '--positions') == 'positions.csv' and get(core, '--detail') == str(case)
    assert core[core.index('--common-with') + 1:core.index('--adata')] == ['raw.h5ad', 'SVC.h5ad', 'TESLA.h5ad']
    assert get(core, '--resolution-file') == 'cell/REVISE/resolution.json' and '--defer-c4' in core
    c4 = cb.c4_argv(core)
    assert '--defer-c4' not in c4 and '--exact-threads' not in c4 and '--reuse-silhouette-distances' not in c4
    assert get(c4, '--out') == str(case / 'c4' / 'computing.csv') and get(c4, '--label-col') == 'TESLA_type'
    assert TEMPLATE[TEMPLATE.index('--method') + 1] == 'REVISE'          # template untouched


def test_own_label_column_with_nan_and_own_positions_make_every_metric_computable(tmp_path):
    """Spotiphy-like output (spot_name, own type column, own positions): label metrics use the column, cells
    without a label are left out, and with the sidecar the spatial metrics are computed."""
    data = make_sst(tmp_path)
    svc = data['svc'].copy()
    svc.obs['Spotiphy_type'] = svc.obs.pop('cell_type')
    svc.obs.loc[svc.obs_names[:7], 'Spotiphy_type'] = np.nan
    positions = data['positions'].set_index('cell_id')
    bare = tm.compute_slice_metrics(data['raw'], svc, sample_id='V1', modality='sST', platform='Visium',
                                    method='Spotiphy', full_slice=True, **FAST).set_index('metric')
    assert bare.loc['A1_ARI', 'note'] == 'no Level1 labels for this method'           # the 2026-12-09 state
    table = tm.compute_slice_metrics(data['raw'], svc, sample_id='V1', modality='sST', platform='Visium',
                                     method='Spotiphy', full_slice=True, label_col='Spotiphy_type',
                                     positions=positions, **FAST).set_index('metric')
    for metric in ('A1_ARI', 'A2_ASW', 'B1_MISC', 'B3_CHAOS', 'C3_hallmark_programs'):
        assert table.loc[metric, 'status'] == 'ok', (metric, table.loc[metric, 'note'])
    assert table.loc['A1_ARI', 'n_units'] == data['n_cells'] - 7


def _raw_cell_inputs(tmp_path):
    data = make_sst(tmp_path)
    folder = data['folder']
    inputs = dict(argv=['py', 'tier1_metrics.py', 'compute', '--method', 'REVISE'], raw=str(folder / 'raw.h5ad'),
                  svc=str(folder / 'SVC.h5ad'), positions=str(tmp_path / 'positions.csv'))
    return data, inputs


def test_raw_cell_is_the_parent_spot_profile_on_the_revise_cells(tmp_path):
    """Raw at cell level: REVISE's cells, spot_name and Level1; X = the Raw row of the parent spot, unchanged."""
    import anndata as ad
    data, inputs = _raw_cell_inputs(tmp_path)
    work = tmp_path / 'work'
    record = cb.build_raw_cells('V1', inputs, work)
    cells = ad.read_h5ad(work / cb.RAW_CELL / 'cells.h5ad')
    raw, svc = data['raw'], data['svc']
    assert list(cells.obs_names) == list(svc.obs_names) and list(cells.var_names) == list(raw.var_names)
    assert list(cells.obs['spot_name']) == list(svc.obs['spot_name'])
    assert list(cells.obs[cb.LABEL_COL[cb.RAW_CELL]]) == list(svc.obs['cell_type'])
    parent = raw.obs_names.get_indexer(svc.obs['spot_name'])
    assert np.array_equal(cells.X.toarray(), raw.X.toarray()[parent])
    assert np.array_equal(cells.obsm['spatial'], svc.obsm['spatial'])
    assert record['scale'] == 'counts' and record['n_cells'] == data['n_cells']
    assert record['n_spots_with_cells'] == data['n_spots'] and 2 <= record['cells_per_spot_median'] <= 4
    assert cb.build_raw_cells('V1', inputs, work)['utc'] == record['utc']            # cached on the same inputs


def test_raw_cell_scores_on_the_revise_units_and_labels(tmp_path):
    """Scored like any method on the virtual cells: the units, labels and positions are REVISE's, so the two
    rows differ by expression only."""
    import anndata as ad
    data, inputs = _raw_cell_inputs(tmp_path)
    work = tmp_path / 'work'
    record = cb.build_raw_cells('V1', inputs, work)
    cells = ad.read_h5ad(work / cb.RAW_CELL / 'cells.h5ad')
    positions = data['positions'].set_index('cell_id')
    common = dict(sample_id='V1', modality='sST', platform='Visium', full_slice=True, positions=positions,
                  other_gene_axes=[data['svc'].var_names], **FAST)
    details = {m: tmp_path / 'detail' / m for m in ('Raw-cell', 'REVISE')}
    raw_cell = tm.compute_slice_metrics(data['raw'], cells, method=cb.RAW_CELL, scale=record['scale'],
                                        label_col=cb.LABEL_COL[cb.RAW_CELL], detail=details['Raw-cell'],
                                        **common).set_index('metric')
    revise = tm.compute_slice_metrics(data['raw'], data['svc'], method='REVISE', detail=details['REVISE'],
                                      **common).set_index('metric')
    scored = ['A1_ARI', 'A2_ASW', 'A3_cLISI', 'A5_TMP', 'B1_MISC', 'B2_MIDC', 'B3_CHAOS', 'B4_PAS',
              'B5_local_entropy', 'C3_hallmark_programs']
    for metric in scored:
        assert raw_cell.loc[metric, 'status'] == 'ok', (metric, raw_cell.loc[metric, 'note'])
        assert raw_cell.loc[metric, 'n_units'] == revise.loc[metric, 'n_units'] == data['n_cells']
    units = {m: pd.read_csv(d / 'units.csv', dtype=str, keep_default_na=False).set_index('unit_id')
             for m, d in details.items()}
    for column in ('Level1', 'parent_spot', 'x', 'y', 'unit_type', 'included', 'spatial_eligible'):
        assert units['Raw-cell'][column].equals(units['REVISE'][column]), column
    assert set(units['Raw-cell']['unit_type']) == {'virtual_cell'}
    # the copies of a spot share one profile whatever their type, so the types separate less than in REVISE
    assert raw_cell.loc['A2_ASW', 'value'] < revise.loc['A2_ASW', 'value']
    assert raw_cell.loc['A5_TMP', 'value'] < revise.loc['A5_TMP', 'value']


def test_raw_cell_uses_the_revise_template_and_its_own_scale():
    get = lambda a, f: a[a.index(f) + 1]  # noqa: E731
    assert cb.RAW_CELL in cb.REVISE_CELLS and cb.RAW_CELL not in cb.METHODS
    core = cb.core_argv(TEMPLATE, python='lpy', scorer='cell/tier1_metrics.py', method=cb.RAW_CELL,
                        adata='new/S/Raw-cell/cells.h5ad', case=Path('new/S/Raw-cell/score'),
                        label_col=cb.LABEL_COL[cb.RAW_CELL], scale='counts', positions='positions.csv')
    assert get(core, '--method') == 'Raw-cell' and get(core, '--scale') == 'counts'
    assert get(core, '--label-col') == 'REVISE_Level1' and get(core, '--positions') == 'positions.csv'
    assert get(core, '--raw') == get(TEMPLATE, '--raw')


def test_gap_fill_runs_enter_only_when_ok_and_start_from_the_revise_command(tmp_path, monkeypatch):
    import json
    sid = 'Visium__zenodo.4739739__CID4290'
    runs = {m: tmp_path / ('spotiphy' if m == 'Spotiphy' else 'image') for m in cb.METHODS}
    monkeypatch.setattr(cb, 'GAPFILL_RUNS', runs)
    monkeypatch.setattr(cb, 'CELL', tmp_path / 'cell')

    def record(method, **fields):
        folder = runs[method] / 'runs' / sid / method
        folder.mkdir(parents=True, exist_ok=True)
        output = folder / 'reconstructed.h5ad'
        output.write_bytes(b'x')
        (folder / 'run_record.json').write_text(json.dumps(dict(dict(status='ok', output=str(output)), **fields)))
        return output

    assert cb.gapfill_entry(sid, 'TESLA') is None                                  # no run
    output = record('TESLA')
    assert cb.gapfill_entry(sid, 'TESLA') == dict(
        output=str(output), record=str(output.with_name('run_record.json')), gapfill=True)
    record('iStar', status='failed')
    assert cb.gapfill_entry(sid, 'iStar') is None
    record('Spotiphy', n_spots=1000, spots_without_nuclei=995)                     # nuclei in 0.5% of the spots
    assert cb.gapfill_entry(sid, 'Spotiphy') is None
    record('Spotiphy', n_spots=1000, spots_without_nuclei=100)
    assert cb.gapfill_entry(sid, 'Spotiphy')['gapfill'] is True
    # the cell-level root never scored these methods on a gap-fill slice: the command starts from REVISE's
    assert cb.template_method(sid, 'Spotiphy') == cb.template_method(sid, 'TESLA') == 'REVISE'
    (cb.detail(sid) / 'Spotiphy').mkdir(parents=True)
    (cb.detail(sid) / 'Spotiphy' / 'receipt.json').write_text('{}')
    assert cb.template_method(sid, 'Spotiphy') == 'Spotiphy'
    assert cb.template_method(sid, 'TESLA') == cb.template_method(sid, cb.RAW_CELL) == 'REVISE'
