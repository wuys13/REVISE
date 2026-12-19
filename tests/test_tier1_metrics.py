"""Tests of scripts/tier1_metrics.py on small synthetic slices (no real data, no remote machine)."""
from __future__ import annotations

from contextlib import ExitStack
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts/tier1_metrics.py'
spec = importlib.util.spec_from_file_location('tier1_metrics', SCRIPT)
tm = importlib.util.module_from_spec(spec)
sys.modules['tier1_metrics'] = tm
spec.loader.exec_module(tm)

TYPES = ['T0', 'T1', 'T2', 'T3']
N_MARKER, N_GRADIENT, N_BACKGROUND = 12, 12, 60
GENES = ([f'M{t}_{i}' for t in range(4) for i in range(N_MARKER)] + [f'GRAD_{i}' for i in range(N_GRADIENT)]
         + [f'BG_{i}' for i in range(N_BACKGROUND)])
MARKERS = {f'T{t}': [f'M{t}_{i}' for i in range(N_MARKER)] for t in range(4)}
GENE_SETS = {'PATH_GRADIENT': [f'GRAD_{i}' for i in range(N_GRADIENT)], 'PATH_T0': MARKERS['T0'],
             'PATH_BACKGROUND': [f'BG_{i}' for i in range(20)], 'PATH_TOO_SMALL': ['BG_0', 'BG_1', 'not_a_gene']}
FAST = dict(n_perms_nhood=50, n_perms_moran=99, marker_map=MARKERS, gene_sets=GENE_SETS)


def expected_expression(type_index: np.ndarray, within: np.ndarray, subtype: np.ndarray) -> np.ndarray:
    """Mean profile: type markers, a smooth within-type gradient program, and a small subtype program."""
    mu = np.ones((len(type_index), len(GENES)))
    for t in range(4):
        block = slice(t * N_MARKER, (t + 1) * N_MARKER)
        mu[:, block] = np.where(type_index[:, None] == t, 8.0, 0.4)
    mu[:, 4 * N_MARKER:4 * N_MARKER + N_GRADIENT] = 0.3 + 14.0 * within[:, None]   # tops the markers at the far side
    mu[:, 4 * N_MARKER + N_GRADIENT:4 * N_MARKER + N_GRADIENT + 5] *= np.where(subtype[:, None] == 1, 4.0, 1.0)
    return mu


def make_slice(side: int = 30, seed: int = 0) -> tuple[AnnData, np.ndarray]:
    """Four cell types in the four quadrants of a grid; returns the Raw counts and the noise-free means."""
    rng = np.random.default_rng(seed)
    gx, gy = np.meshgrid(np.arange(side), np.arange(side))
    gx, gy = gx.ravel(), gy.ravel()
    half = side // 2
    type_index = (gx >= half).astype(int) + 2 * (gy >= half).astype(int)
    within = (gx % half) / half                                   # ramp inside every quadrant
    subtype = ((gy % half) >= half // 2).astype(int)
    mu = expected_expression(type_index, within, subtype)
    raw = AnnData(X=sparse.csr_matrix(rng.poisson(mu).astype(np.float32)),
                  obs=pd.DataFrame({'revise_Level1': [TYPES[t] for t in type_index],
                                    'revise_Level2': [f'{TYPES[t]}_{"ab"[s]}' for t, s in zip(type_index, subtype)]},
                                   index=[f'cell_{i}' for i in range(side * side)]),
                  var=pd.DataFrame(index=GENES))
    raw.obsm['spatial'] = np.column_stack([gx, gy]) * 10.0 + rng.normal(0, 0.2, (side * side, 2))
    return raw, mu


def with_expression(raw: AnnData, x: np.ndarray, keep_level2: bool = False) -> AnnData:
    obs = raw.obs if keep_level2 else raw.obs[['revise_Level1']]
    out = AnnData(X=np.asarray(x, dtype=np.float32), obs=obs.copy(), var=raw.var.copy())
    out.obsm['spatial'] = raw.obsm['spatial'].copy()
    return out


def values(table: pd.DataFrame, method: str | None = None) -> pd.Series:
    part = table if method is None else table[table['method'] == method]
    return part.set_index('metric')['value']


def notes(table: pd.DataFrame, method: str | None = None) -> pd.Series:
    part = table if method is None else table[table['method'] == method]
    return part.set_index('metric')['note']


@pytest.fixture(scope='module')
def evaluator():
    found = tm.load_pathway_evaluator()
    if found is None:
        pytest.skip('pathway_evaluator.py of the user toolkit is not on this machine')
    return found


@pytest.fixture(scope='module')
def ist_slice():
    return make_slice()


@pytest.fixture(scope='module')
def ist_long(ist_slice, evaluator):
    """Raw, type-mean, a noisy copy, a kNN-smoothed copy and a denoised 'REVISE' on one iST-shaped slice."""
    raw, mu = ist_slice
    rng = np.random.default_rng(1)
    graph = tm.knn_graph(raw.obsm['spatial']) + sparse.identity(raw.n_obs, format='csr')
    smoothed = (graph @ raw.X).toarray() / np.asarray(graph.sum(axis=1))
    methods = {
        'Raw': None, 'type-mean': None,
        'noisy': with_expression(raw, rng.poisson(0.1 * mu + 3.0)),
        'kNN': with_expression(raw, np.asarray(smoothed)),
        # denoised, and like a real reconstruction it has zeros (off-type markers dropped)
        'REVISE': with_expression(raw, np.where(mu < 0.5, 0.0, mu * rng.lognormal(0, 0.05, mu.shape)), keep_level2=True),
    }
    common = dict(sample_id='S1', modality='iST', platform='Xenium', pathway_evaluator=evaluator, **FAST)
    return pd.concat([tm.compute_slice_metrics(raw, adata, method=name, **common) for name, adata in methods.items()],
                     ignore_index=True)


# ---------------------------------------------------------------- table shape, stubs, optional dependencies
def test_long_table_has_every_metric_once_per_method(ist_long):
    assert list(ist_long.columns) == tm.LONG_COLUMNS
    assert set(ist_long['status']) <= {'ok', 'n/a'}
    for _, part in ist_long.groupby('method'):
        assert sorted(part['metric']) == sorted(tm.METRICS)
    assert (ist_long.loc[ist_long['status'] == 'n/a', 'note'].str.len() > 0).all()
    assert np.isfinite(ist_long.loc[ist_long['status'] == 'ok', 'value']).all()
    assert len(tm.SCORED) == 16


def test_stubs_and_scib_report_their_reason(ist_long):
    for metric in ('C1_region_subtypes', 'C4_ligand_receptor'):
        rows = ist_long[ist_long['metric'] == metric]
        assert (rows['status'] == 'n/a').all() and (rows['note'] == 'not implemented yet').all()
    scib = ist_long[ist_long['metric'].isin(['A3_cLISI', 'A4_isolated_labels'])]
    if tm.scib_metrics_or_none() is None:
        assert (scib['status'] == 'n/a').all() and (scib['note'] == 'scib-metrics not importable').all()
    else:
        assert (scib['status'] == 'ok').all()


def test_everything_else_is_computed_for_the_reconstruction(ist_long):
    revise = ist_long[ist_long['method'] == 'REVISE'].set_index('metric')
    optional = {'C1_region_subtypes', 'C4_ligand_receptor', 'A3_cLISI', 'A4_isolated_labels'}
    assert (revise.drop(index=list(optional))['status'] == 'ok').all()
    assert 'subtypes=revise_Level2' in revise.loc['C2_nhood_enrichment', 'note']
    assert 'Leiden within Level1' in notes(ist_long, 'Raw')['C2_nhood_enrichment']
    assert 'unpaired' not in revise.loc['C6_median_delta_moran', 'note']
    assert revise.loc['A1_ARI', 'n_units'] == 900


# ---------------------------------------------------------------- (a) type-mean beats a noisy copy on the A layer
def test_type_mean_scores_higher_than_noisy_copy_on_a_layer(ist_long):
    type_mean, noisy = values(ist_long, 'type-mean'), values(ist_long, 'noisy')
    for metric in ('A1_ARI', 'A1_NMI', 'A2_ASW', 'A5_TMP', 'A5_MER'):
        assert type_mean[metric] > noisy[metric], metric
    assert type_mean['A1_ARI'] == pytest.approx(1.0)
    by_platform, by_sample = tm.aggregate_scores(ist_long)
    a_score = by_sample.set_index('method')['A_score']
    assert a_score['type-mean'] > a_score['noisy']
    layer = by_platform[(by_platform['item'] == 'A_score')].set_index('method')
    assert layer.loc['type-mean', 'mean_score'] == pytest.approx(a_score['type-mean'])
    assert layer.loc['type-mean', 'n_pairs_vs_Raw'] == 1


def test_type_mean_has_no_within_type_program(ist_long, ist_slice):
    assert values(ist_long, 'REVISE')['C3_hallmark_programs'] >= 1
    assert 'programs scored=3' in notes(ist_long, 'REVISE')['C3_hallmark_programs']      # the 2-gene set is left out
    assert 'AUCell=omicverse' in notes(ist_long, 'REVISE')['C3_hallmark_programs']
    # type means have no zeros, so OmicVerse's default cut-off covers every gene: C3 and C6 say so
    type_mean = ist_long[ist_long['method'] == 'type-mean'].set_index('metric')
    for metric in ('C3_hallmark_programs', 'C6_median_delta_moran'):
        assert type_mean.loc[metric, 'status'] == 'n/a' and 'without zeros' in type_mean.loc[metric, 'note']
    # with a fixed cut-off: a profile constant inside each type carries no within-type spatial program
    raw, _ = ist_slice
    fixed = tm.compute_slice_metrics(raw, sample_id='S1', modality='iST', platform='Xenium', method='type-mean',
                                     aucell_backend='rank', **FAST).set_index('metric')
    assert fixed.loc['C3_hallmark_programs', 'value'] == 0


# ---------------------------------------------------------------- (b) smoothing raises plain Moran's I
def test_knn_smoothing_raises_plain_moran_and_cross_type_moran(ist_long):
    raw, smoothed = values(ist_long, 'Raw'), values(ist_long, 'kNN')
    assert smoothed['B6_moran_plain'] > raw['B6_moran_plain'] + 0.1
    assert smoothed['B2_MIDC'] > raw['B2_MIDC']                       # the scored penalty for bleeding across types
    assert not tm.METRICS['B6_moran_plain'].scored                    # which is why plain Moran's I is only reported


# ---------------------------------------------------------------- (c) the over-smoothing gate
def test_over_smoothing_gate_catches_a_uniform_pathway(evaluator):
    rng = np.random.default_rng(42)
    gx, gy = np.meshgrid(np.linspace(0, 10, 20), np.linspace(0, 10, 20))
    coords = np.column_stack([gx.ravel(), gy.ravel()])
    bump = np.exp(-((coords - 5.0) ** 2).sum(axis=1) / (2 * 2.2 ** 2))
    raw = rng.uniform(0.0, 0.2, len(coords))
    uniform = 0.5 + 0.004 * bump                                      # smooth but flat: contrast far below 0.05
    restored = 2.0 * bump + rng.normal(0, 0.05, len(coords))

    assert evaluator(raw, uniform, coords)['moran_i_recon'] > 0.8     # the toolkit alone does not apply the gate
    flat = tm.gated_pathway_pattern(evaluator, raw, uniform, coords)
    assert flat['gated'] and flat['moran_i_recon'] == 0.0 and flat['moran_i_recon_ungated'] > 0.8
    assert flat['over_smoothing'] and not flat['restored']
    assert flat['delta_moran_i'] == pytest.approx(-flat['moran_i_raw'])
    good = tm.gated_pathway_pattern(evaluator, raw, restored, coords)
    assert good['restored'] and not good['over_smoothing'] and not good['gated']

    index = [f'u{i}' for i in range(len(coords))]
    raw_scores = pd.DataFrame({'FLAT': raw, 'REAL': raw, 'RAW_ONLY': raw}, index=index)
    recon_scores = pd.DataFrame({'FLAT': uniform, 'REAL': restored}, index=index)
    results, table = tm.pathway_pattern_block(evaluator, raw_scores, recon_scores, coords)
    assert list(table['pathway']) == ['FLAT', 'REAL']
    assert results['C6_frac_oversmoothing'].value == 0.5 and results['C6_frac_restored'].value == 0.5
    assert '1 gated' in results['C6_median_delta_moran'].note


# ---------------------------------------------------------------- (d) sST: spot-level Raw, per-cell reconstruction
def make_sst(tmp_path: Path, seed: int = 3) -> dict:
    rng = np.random.default_rng(seed)
    side = 15
    gx, gy = np.meshgrid(np.arange(side), np.arange(side))
    gx, gy = gx.ravel(), gy.ravel()
    spot_type = np.minimum(gx // 5, 2)
    within = (gy % side) / side
    centres = np.column_stack([gx, gy]) * 100.0
    mu = expected_expression(spot_type, within, np.zeros(len(gx), dtype=int))
    spots = [f'spot_{i}' for i in range(len(gx))]
    raw = AnnData(X=sparse.csr_matrix(rng.poisson(5 * mu).astype(np.float32)),
                  obs=pd.DataFrame({'revise_Level1': [TYPES[t] for t in spot_type]}, index=spots),
                  var=pd.DataFrame(index=GENES))
    raw.obsm['spatial'] = centres

    parent = np.repeat(np.arange(len(spots)), rng.integers(2, 5, len(spots)))
    cell_type = np.where(rng.random(len(parent)) < 0.8, spot_type[parent], rng.integers(0, 3, len(parent)))
    profile = expected_expression(cell_type, within[parent], np.zeros(len(parent), dtype=int))
    profile = np.where(profile < 0.5, 0.0, profile)                 # off-type markers dropped, as in real output
    profile = profile / profile.sum(axis=1, keepdims=True) * 1e4 * rng.lognormal(0, 0.05, profile.shape)
    cells = [f'vc_{i}' for i in range(len(parent))]
    svc = AnnData(X=profile.astype(np.float32)[:, :-10],            # normalised, not logged, ten genes fewer
                  obs=pd.DataFrame({'spot_name': [spots[p] for p in parent],
                                    'cell_type': [TYPES[t] for t in cell_type]}, index=cells),
                  var=pd.DataFrame(index=GENES[:-10]))
    svc.obsm['spatial'] = centres[parent]                          # every virtual cell on its spot centre
    angle, radius = rng.uniform(0, 2 * np.pi, len(parent)), 27.5 * np.sqrt(rng.random(len(parent)))
    positions = pd.DataFrame({'cell_id': cells, 'x': centres[parent, 0] + radius * np.cos(angle),
                              'y': centres[parent, 1] + radius * np.sin(angle)})

    folder = tmp_path / 'sample'
    folder.mkdir()
    raw.write_h5ad(folder / 'raw.h5ad')
    svc.write_h5ad(folder / 'SVC.h5ad')
    positions.to_csv(tmp_path / 'positions.csv', index=False)
    (tmp_path / 'sets.gmt').write_text(''.join(f'{name}\tna\t' + '\t'.join(genes) + '\n'
                                               for name, genes in GENE_SETS.items()))
    (tmp_path / 'markers.yaml').write_text(''.join(f'{name}: [{", ".join(genes)}]\n'
                                                   for name, genes in MARKERS.items() if name != 'T3'))
    return dict(raw=raw, svc=svc, positions=positions, folder=folder, n_spots=len(spots), n_cells=len(cells))


def test_sst_spot_raw_and_per_cell_reconstruction_with_position_sidecar(tmp_path, evaluator):
    data = make_sst(tmp_path)
    out = tmp_path / 'out/metrics_long.csv'
    shared = ['--sample-id', 'V1', '--modality', 'sST', '--platform', 'Visium', '--sample-dir', str(data['folder']),
              '--gmt', str(tmp_path / 'sets.gmt'), '--markers', str(tmp_path / 'markers.yaml'), '--out', str(out)]
    tm.main(['compute', '--method', 'Raw', '--common-with', str(data['folder'] / 'SVC.h5ad'), *shared])
    tm.main(['compute', '--method', 'REVISE', '--positions', str(tmp_path / 'positions.csv'), *shared])
    long = tm.read_long(out)
    assert set(long['status']) == {'ok', 'n/a'}
    assert list(long.columns) == tm.LONG_COLUMNS and len(long) == 2 * len(tm.METRICS)

    raw_rows, svc_rows = (long[long['method'] == m].set_index('metric') for m in ('Raw', 'REVISE'))
    assert raw_rows.loc['A1_ARI', 'n_units'] == data['n_spots'] and svc_rows.loc['A1_ARI', 'n_units'] == data['n_cells']
    spatial = ['B1_MISC', 'B2_MIDC', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy', 'C3_hallmark_programs']
    assert (raw_rows.loc[spatial, 'status'] == 'ok').all() and (svc_rows.loc[spatial, 'status'] == 'ok').all()
    assert (svc_rows.loc[['A1_ARI', 'A2_ASW', 'A5_TMP', 'A5_MER'], 'status'] == 'ok').all()
    c6 = ['C6_median_delta_moran', 'C6_frac_restored', 'C6_frac_oversmoothing']
    assert (svc_rows.loc[c6, 'status'] == 'ok').all()
    assert svc_rows.loc[c6, 'note'].str.contains(f'unpaired \\(Raw {data["n_spots"]} units').all()
    assert (raw_rows.loc[c6, 'status'] == 'n/a').all()
    # neither side has Level2 here, so subtype metrics say why they are missing
    assert svc_rows.loc['C2_nhood_enrichment', 'note'] == 'no Level2 column in the reconstruction'
    assert raw_rows.loc['C2_nhood_enrichment', 'note'] == 'no REVISE Level2 to set the subtype count'

    # without the sidecar every virtual cell sits on its spot centre: no neighbour graph, A layer still computed
    bare = tm.compute_slice_metrics(data['raw'], data['svc'], sample_id='V1', modality='sST', platform='Visium',
                                    method='REVISE', **FAST).set_index('metric')
    assert (bare.loc[spatial + c6, 'status'] == 'n/a').all()
    assert bare.loc['B1_MISC', 'note'].endswith('needs the position sidecar')
    assert bare.loc['A1_ARI', 'status'] == 'ok'
    assert bare.loc['A1_ARI', 'value'] == pytest.approx(svc_rows.loc['A1_ARI', 'value'])

    # a sidecar that misses cells is an error, not a silent drop
    with pytest.raises(ValueError, match='no position in the sidecar'):
        tm.compute_slice_metrics(data['raw'], data['svc'], sample_id='V1', modality='sST', platform='Visium',
                                 method='REVISE', positions=data['positions'].set_index('cell_id').iloc[5:], **FAST)

    tm.main(['aggregate', '--long', str(out), '--out', str(tmp_path / 'out/scores_by_platform.csv')])
    by_platform = pd.read_csv(tmp_path / 'out/scores_by_platform.csv')
    assert (tmp_path / 'out/scores_by_sample.csv').exists()
    row = by_platform[(by_platform['method'] == 'REVISE') & (by_platform['item'] == 'overall')].iloc[0]
    assert row['modality'] == 'sST' and row['n_pairs_vs_Raw'] == 1


def test_sst_scale_and_position_table_conventions(tmp_path):
    counts = AnnData(X=np.ones((3, 2), dtype=np.float32))
    assert tm.resolve_scale('auto', 'sST', 'REVISE', counts) == 'normalized'      # log1p only
    assert tm.resolve_scale('auto', 'sST', 'Raw', counts) == 'counts'
    assert tm.resolve_scale('auto', 'iST', 'REVISE', counts) == 'counts'
    assert tm.resolve_scale('lognorm', 'sST', 'REVISE', counts) == 'lognorm'
    logged = tm.lognorm(AnnData(X=np.array([[1.0, 3.0]], dtype=np.float32)), 'normalized')
    assert np.allclose(logged.X, np.log1p([[1.0, 3.0]]))
    (tmp_path / 'p.tsv').write_text('X\tY\tcell\n1\t2\ta\n3\t4\tb\n')
    table = tm.read_positions(tmp_path / 'p.tsv')
    assert list(table.index) == ['a', 'b'] and table.loc['b', 'y'] == 4.0


# ---------------------------------------------------------------- conventions
def test_shared_genes_panel_versus_hvg(ist_slice, monkeypatch):
    raw, _ = ist_slice
    raw_ln = tm.lognorm(raw.copy(), 'counts')
    method_genes, other = GENES[5:], GENES[:-7]
    panel = tm.shared_genes(raw_ln, method_genes, [other], 'iST')
    assert panel == GENES[5:-7]
    monkeypatch.setattr(tm, 'N_HVG', 40)
    hvg = tm.shared_genes(raw_ln, method_genes, [other], 'hST')
    assert 0 < len(hvg) <= 40 and set(hvg) <= set(panel)


def test_large_samples_use_contiguous_blocks(ist_slice):
    raw, _ = ist_slice
    coords = raw.obsm['spatial']
    blocks = tm.spatial_blocks(coords, coords, trigger=500, n_blocks=3, block_size=250, seed=0)
    assert len(blocks) == 3 and all(len(b) == 250 and len(np.unique(b)) == 250 for b in blocks)
    whole = np.linalg.norm(coords - coords.mean(axis=0), axis=1).mean()
    assert all(np.linalg.norm(coords[b] - coords[b].mean(axis=0), axis=1).mean() < 0.7 * whole for b in blocks)
    assert len(tm.spatial_blocks(coords, coords, trigger=900)) == 1

    table = tm.compute_slice_metrics(raw, sample_id='S1', modality='hST', platform='Visium HD', method='Raw',
                                     block_trigger=500, n_blocks=3, block_size=250, **FAST).set_index('metric')
    assert table.loc['A1_ARI', 'status'] == 'ok' and table.loc['A1_ARI', 'n_units'] == 750
    assert 'mean of 3/3 contiguous blocks out of 900 units' in table.loc['B1_MISC', 'note']


def test_units_without_label_are_left_out_and_units_from_restricts(ist_slice):
    raw, _ = ist_slice
    partial = raw.copy()
    partial.obs['revise_Level1'] = partial.obs['revise_Level1'].astype(object)
    partial.obs.loc[partial.obs_names[:100], 'revise_Level1'] = None
    common = dict(sample_id='S1', modality='iST', platform='Xenium', method='Raw', n_perms_nhood=20, n_perms_moran=19)
    table = tm.compute_slice_metrics(partial, **common).set_index('metric')
    assert table.loc['A1_ARI', 'n_units'] == 800
    assert table.loc['A5_TMP', 'note'] == 'no marker table and no reference'
    assert table.loc['C3_hallmark_programs', 'note'] == 'no gene sets given'
    table = tm.compute_slice_metrics(partial, units_from=raw.obs_names[:400], **common).set_index('metric')
    assert table.loc['A1_ARI', 'n_units'] == 300


def test_markers_from_reference_and_minimum_of_two_present(ist_slice):
    raw, _ = ist_slice
    rng = np.random.default_rng(5)
    type_index = np.repeat(np.arange(4), 60)
    reference = AnnData(X=rng.poisson(expected_expression(type_index, np.full(240, 0.5), np.zeros(240, dtype=int)))
                        .astype(np.float32),
                        obs=pd.DataFrame({'Level1': [TYPES[t] for t in type_index]},
                                         index=[f'sc_{i}' for i in range(240)]), var=pd.DataFrame(index=GENES))
    markers = tm.reference_markers(reference, 'Level1', GENES)
    assert set(markers) == set(TYPES)
    for name, genes in markers.items():
        assert len(genes) == tm.MARKER_TOP_N and set(genes) <= set(MARKERS[name])

    common = dict(sample_id='S1', modality='iST', platform='Xenium', method='Raw', n_perms_nhood=20, n_perms_moran=19)
    from_reference = tm.compute_slice_metrics(raw, reference=reference, **common).set_index('metric')
    assert from_reference.loc['A5_TMP', 'status'] == 'ok'
    assert 'markers=reference top 10 Wilcoxon; types scored=4/4' in from_reference.loc['A5_TMP', 'note']
    # T0 keeps one marker that exists in the slice: that type is n/a and the macro mean uses the other three
    thin = {**MARKERS, 'T0': ['M0_0', 'absent_gene_1', 'absent_gene_2']}
    table = tm.compute_slice_metrics(raw, marker_map=thin, **common).set_index('metric')
    assert 'types scored=3/4' in table.loc['A5_TMP', 'note']
    none = {name: [genes[0]] for name, genes in MARKERS.items()}
    table = tm.compute_slice_metrics(raw, marker_map=none, **common).set_index('metric')
    assert table.loc['A5_TMP', 'status'] == 'n/a' and 'at least 2 markers' in table.loc['A5_TMP', 'note']


def test_hallmark_only_for_human_unless_a_gene_set_file_is_given(tmp_path):
    sets, note = tm.resolve_gene_sets('mouse', None)
    assert sets is None and 'non-human' in note
    sets, note = tm.resolve_gene_sets('Human', None)
    assert len(sets) == 50 and all(name.startswith('HALLMARK_') for name in sets) and note == ''
    (tmp_path / 'mouse.gmt').write_text('SET_A\tna\tActb\tGapdh\n')
    sets, _ = tm.resolve_gene_sets('mouse', tmp_path / 'mouse.gmt')
    assert sets == {'SET_A': ['Actb', 'Gapdh']}


def test_spatial_cluster_scores():
    gx, gy = np.meshgrid(np.arange(10), np.arange(10))
    coords = np.column_stack([gx.ravel(), gy.ravel()]).astype(float)
    domains = np.where(coords[:, 0] < 5, 'a', 'b')
    stripes = np.where(gx.ravel() % 2 == 0, 'a', 'b')              # 6 of the 10 nearest units are in the other stripe
    checker = np.where((gx.ravel() + gy.ravel()) % 2 == 0, 'a', 'b')
    assert tm.pas_score(domains, coords) == 0.0 and tm.pas_score(stripes, coords) > 0.5
    assert tm.chaos_score(domains, coords) < tm.chaos_score(checker, coords)
    labels, _, found = tm.leiden_to_k(np.random.default_rng(0).normal(size=(300, 5)) + np.repeat(np.eye(5)[:3] * 8, 100, 0),
                                      3)
    assert found == 3 and len(np.unique(labels)) == 3


# ---------------------------------------------------------------- AUCell backends
def test_rank_aucell_and_omicverse_backend(ist_slice):
    raw, mu = ist_slice
    adata = tm.lognorm(raw.copy(), 'counts')
    scores, backend = tm.aucell_scores(adata, GENE_SETS, 'rank')
    assert backend == 'rank' and list(scores.columns) == ['PATH_GRADIENT', 'PATH_T0', 'PATH_BACKGROUND']
    is_t0 = (raw.obs['revise_Level1'] == 'T0').to_numpy()
    assert scores['PATH_T0'][is_t0].mean() > 0.3 > scores['PATH_T0'][~is_t0].max()
    assert scores.to_numpy().min() >= 0 and scores.to_numpy().max() <= 1
    dense = tm.lognorm(with_expression(raw, mu), 'counts')
    assert tm.aucell_scores(dense, {'PATH_T0': MARKERS['T0']}, 'rank')[1] == 'rank'

    pytest.importorskip('omicverse')
    from revise.analysis.advanced.aucell import score_gene_set_aucell
    ov_scores, backend = tm.aucell_scores(adata, GENE_SETS)                    # default: OmicVerse, as in the paper
    assert backend == 'omicverse' and list(ov_scores.columns) == list(scores.columns)
    assert ov_scores['PATH_T0'][is_t0].mean() > ov_scores['PATH_T0'][~is_t0].mean()
    # ranking once for all sets gives the numbers of the repository wrapper, set by set
    for name in ov_scores.columns:
        single, key = score_gene_set_aucell(adata, GENE_SETS[name], score_name=name)
        assert np.allclose(single.obs[key].to_numpy(), ov_scores[name].to_numpy())
    # a matrix without zeros has no OmicVerse cut-off below the gene count: reported, not hidden
    with pytest.raises(tm.AucellError, match='without zeros'):
        tm.aucell_scores(dense, {'PATH_T0': MARKERS['T0']})


# ---------------------------------------------------------------- aggregation (specification section 7)
def test_aggregate_orients_minmaxes_and_tests_against_raw():
    rows = []
    for i in range(6):
        sample = f'S{i}'
        for method, ari, mer, chaos, pas in (('Raw', 0.30 + 0.01 * i, 2.0, 0.50 - 0.01 * i, 0.40),
                                             ('REVISE', 0.60 + 0.02 * i, 8.0, 0.20 - 0.01 * i, 0.10)):
            for metric, value in (('A1_ARI', ari), ('A5_MER', mer), ('B3_CHAOS', chaos), ('B4_PAS', pas)):
                rows.append(dict(sample_id=sample, modality='iST', platform='Xenium', method=method, metric=metric,
                                 value=value, n_units=100, status='ok', note=''))
        rows.append(dict(sample_id=sample, modality='iST', platform='Xenium', method='Raw', metric='A3_cLISI',
                         value=np.nan, n_units=100, status='n/a', note='scib-metrics not importable'))
    # a rerun of one row: the later value wins
    rows.append(dict(sample_id='S0', modality='iST', platform='Xenium', method='Raw', metric='B4_PAS', value=0.30,
                     n_units=100, status='ok', note='rerun'))
    by_platform, by_sample = tm.aggregate_scores(pd.DataFrame(rows))

    sample = by_sample.set_index(['sample_id', 'method'])
    assert sample.loc[('S0', 'Raw'), 'B4_PAS'] == pytest.approx(0.70)            # 1 - x, latest row
    assert sample.loc[('S1', 'REVISE'), 'B4_PAS'] == pytest.approx(0.90)
    assert sample.loc[('S0', 'Raw'), 'B3_CHAOS'] == pytest.approx(0.0)           # highest CHAOS of the platform
    assert sample.loc[('S5', 'REVISE'), 'B3_CHAOS'] == pytest.approx(1.0)        # lowest CHAOS of the platform
    assert sample.loc[('S2', 'Raw'), 'A5_MER'] == pytest.approx(0.0) and sample.loc[('S2', 'REVISE'), 'A5_MER'] == 1.0
    assert sample.loc[('S3', 'REVISE'), 'A1_ARI'] == pytest.approx(0.66)         # bounded: as is
    assert sample.loc[('S3', 'REVISE'), 'A_score'] == pytest.approx((0.66 + 1.0) / 2)
    assert sample.loc[('S3', 'REVISE'), 'A_n_metrics'] == 2 and sample.loc[('S3', 'REVISE'), 'n_layers'] == 2
    expected_b = (sample.loc[('S3', 'REVISE'), 'B3_CHAOS'] + 0.90) / 2
    assert sample.loc[('S3', 'REVISE'), 'overall'] == pytest.approx(((0.66 + 1.0) / 2 + expected_b) / 2)
    assert np.isnan(sample.loc[('S3', 'REVISE'), 'C_score'])

    table = by_platform.set_index(['method', 'item'])
    assert table.loc[('REVISE', 'overall'), 'wilcoxon_p_vs_Raw'] == pytest.approx(0.03125)    # 6 pairs, all improved
    assert table.loc[('REVISE', 'A1_ARI'), 'n_pairs_vs_Raw'] == 6
    assert table.loc[('REVISE', 'A1_ARI'), 'mean_value'] == pytest.approx(0.65)
    assert table.loc[('REVISE', 'A1_ARI'), 'pct_change_vs_Raw'] == pytest.approx(100 * (0.65 - 0.325) / 0.325)
    assert table.loc[('REVISE', 'B3_CHAOS'), 'pct_change_vs_Raw'] > 0                         # lower CHAOS is better
    assert table.loc[('Raw', 'A3_cLISI'), 'n_samples'] == 0                                   # hollow symbol in the figure
    assert np.isnan(table.loc[('Raw', 'overall'), 'wilcoxon_p_vs_Raw'])
    assert set(by_platform['kind']) == {'metric', 'layer', 'overall', 'reported'}


def test_full_slice_neighborhood_matches_seeded_squidpy():
    squidpy = pytest.importorskip('squidpy')
    rng = np.random.default_rng(42)
    graph = tm.knn_graph(rng.normal(size=(80, 2)))
    categories = pd.Categorical(np.repeat(['a', 'b', 'c', 'd', 'e'], 16))
    adata = AnnData(obs=pd.DataFrame({'subtype': categories}, index=[str(i) for i in range(len(categories))]))
    adata.obsp['spatial_connectivities'] = graph
    expected_z, expected_contacts = squidpy.gr.nhood_enrichment(
        adata, cluster_key='subtype', n_perms=100, seed=19, n_jobs=1, copy=True, show_progress_bar=False)
    z, contacts = tm.full_slice_neighborhood_enrichment(graph, categories, n_perms=100, seed=19)
    np.testing.assert_array_equal(contacts, expected_contacts)
    np.testing.assert_allclose(z, expected_z, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(np.abs(z) > 2, np.abs(expected_z) > 2)


def test_full_slice_neighborhood_handles_many_subtypes():
    n_types = 300
    graph = sparse.eye(n_types, format='csr')
    categories = pd.Categorical(np.arange(n_types))
    z, contacts = tm.full_slice_neighborhood_enrichment(graph, categories, n_perms=5, seed=19)
    np.testing.assert_array_equal(contacts, np.eye(n_types))
    assert np.isnan(z).all()


def test_full_slice_keeps_every_observation_and_local_results(tmp_path):
    raw, mu = make_slice(side=10)
    svc = with_expression(raw, mu, keep_level2=True)
    excluded = svc.obs_names[-1]
    table = tm.compute_slice_metrics(
        raw, svc, sample_id='full', modality='iST', platform='Xenium', method='REVISE',
        full_slice=True, detail=tmp_path, block_trigger=5,
        units_from=svc.obs_names[:-1], marker_map=MARKERS, aucell_backend='rank',
        n_perms_nhood=9, n_perms_moran=9,
    ).set_index('metric')
    details = pd.read_csv(tmp_path / 'units.csv', keep_default_na=False).set_index('unit_id')
    assert list(details.index) == list(svc.obs_names)
    assert details.loc[excluded, 'exclusion_reason'] == 'outside matched unit set'
    assert not details.loc[excluded, 'included']
    assert table.loc['A2_ASW', 'n_units'] == svc.n_obs - 1
    assert float(table.loc['A2_ASW', 'value']) == pytest.approx(
        pd.to_numeric(details.loc[details['included'], 'silhouette_label']).mean())
    assert float(table.loc['B4_PAS', 'value']) == pytest.approx(
        pd.to_numeric(details.loc[details['included'], 'pas_flag']).mean())


def test_reused_silhouette_distances_match_both_levels_across_chunks():
    rng = np.random.default_rng(21)
    n = 4201  # More than 128 MiB of distances, so a final partial chunk is exercised.
    embedding = rng.standard_normal((n, 7)).astype(np.float32)
    embedding[-1] = embedding[-2]
    labels = np.arange(n) % 4
    subtypes = np.arange(n) % 20
    subtypes[-1] = 20
    with tm.config_context(working_memory=128):
        expected = [tm.silhouette_samples(embedding.astype(float), group) for group in (labels, subtypes)]
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels, subtypes), expected)
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels)[0], expected[0])
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels, labels)[1], expected[0])


def test_threaded_silhouettes_match_the_single_stream_bit_for_bit(monkeypatch, capsys):
    rng = np.random.default_rng(22)
    n = 9001  # Five row chunks at 128 MiB, the last one partial.
    embedding = rng.standard_normal((n, 50)).astype(np.float32)
    embedding[-1] = embedding[-2]
    labels = rng.integers(0, 5, n)
    subtypes = labels * 3 + rng.integers(0, 3, n)
    subtypes[-1] = 99  # singleton cluster
    with tm.config_context(working_memory=128):
        expected = [tm.silhouette_samples(embedding.astype(float), group) for group in (labels, subtypes)]
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels, subtypes, threads=3), expected)
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels, threads=3)[0], expected[0])
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels, labels, threads=3)[1], expected[0])
    # The memory layout selects the BLAS call, so each layout is compared with its own single stream.
    for layout in (np.asfortranarray(embedding), embedding[:300], np.asfortranarray(embedding[:300])):
        size = len(layout)
        with tm.config_context(working_memory=128):
            single = tm.silhouette_samples(layout.astype(float), labels[:size])
        np.testing.assert_array_equal(tm.exact_silhouettes(layout, labels[:size], threads=3)[0], single)
    # A chunk that does not repeat exactly sends the whole calculation back to the single stream.
    monkeypatch.setattr(tm, '_threaded_silhouettes', lambda *args: False)
    np.testing.assert_array_equal(tm.exact_silhouettes(embedding, labels, subtypes, threads=3), expected)
    assert 'using the single stream' in capsys.readouterr().out


def test_threaded_program_shuffles_keep_the_seeded_counts():
    rng = np.random.default_rng(23)
    n = 900
    coords = rng.random((n, 2))
    labels = rng.integers(0, 3, n).astype(str)
    scores = rng.random((n, 4))   # with 99 shuffles the smallest possible q is 0.01 x 4
    scores[:, 0] = coords[:, 0] + rng.normal(0, .05, n)   # one program with a spatial pattern
    scores[:, 1] = 1.0                                    # constant program: Moran undefined
    graph = tm.knn_graph(coords)
    expected = tm.significant_programs(scores, labels, graph, n_perms=99, seed=5)
    for threads in (2, 5):
        result = tm.significant_programs(scores, labels, graph, n_perms=99, seed=5, threads=threads)
        assert result[0] == expected[0]
        np.testing.assert_array_equal(result[1], expected[1])
        np.testing.assert_array_equal(result[2], expected[2])
    assert expected[2][0] < .05 and expected[2][1] == 1


def test_exact_threads_preserve_full_slice_csvs(tmp_path):
    raw, mu = make_slice(side=10)
    svc = with_expression(raw, mu, keep_level2=True)
    options = dict(sample_id='full', modality='iST', platform='Xenium', method='REVISE',
                   full_slice=True, units_from=svc.obs_names[:-1], marker_map=MARKERS,
                   aucell_backend='rank', n_perms_nhood=9, n_perms_moran=9, gene_sets=GENE_SETS)
    folders = {name: tmp_path / name for name in ('control', 'threaded', 'threaded_reuse')}
    expected = tm.compute_slice_metrics(raw, svc, detail=folders['control'], **options)
    assert expected.set_index('metric').loc['C3_hallmark_programs', 'status'] == 'ok'
    for name, extra in (('threaded', {}), ('threaded_reuse', {'reuse_silhouette_distances': True})):
        result = tm.compute_slice_metrics(raw, svc, detail=folders[name], exact_threads=4, **extra, **options)
        pd.testing.assert_frame_equal(expected, result)
        files = sorted(path.name for path in folders['control'].glob('*.csv'))
        assert 'pathway_statistics.csv' in files
        assert files == sorted(path.name for path in folders[name].glob('*.csv'))
        for file in files:
            assert (folders['control'] / file).read_bytes() == (folders[name] / file).read_bytes()


def test_reused_silhouette_distances_preserve_full_slice_csvs(tmp_path):
    raw, mu = make_slice(side=10)
    svc = with_expression(raw, mu, keep_level2=True)
    options = dict(sample_id='full', modality='iST', platform='Xenium', method='REVISE',
                   full_slice=True, units_from=svc.obs_names[:-1], marker_map=MARKERS,
                   aucell_backend='rank', n_perms_nhood=9, n_perms_moran=9)
    control, candidate = tmp_path / 'control', tmp_path / 'candidate'
    expected = tm.compute_slice_metrics(raw, svc, detail=control, **options)
    result = tm.compute_slice_metrics(raw, svc, detail=candidate, reuse_silhouette_distances=True, **options)
    pd.testing.assert_frame_equal(expected, result)
    assert result.set_index('metric').loc['A2_ASW_Level2', 'status'] == 'ok'
    files = sorted(path.name for path in control.glob('*.csv'))
    assert files == sorted(path.name for path in candidate.glob('*.csv'))
    for name in files:
        assert (control / name).read_bytes() == (candidate / name).read_bytes()


def test_region_enrichment_recovers_separated_subtypes():
    labels = np.repeat('T', 60)
    subtypes = np.repeat(['T|first', 'T|second'], 30)
    regions = np.repeat(['tumor', 'normal'], 30)
    result, detail = tm.c1_region_specific_subtypes(labels, subtypes, regions, seed=0, n_perms=199)
    assert result.value == 1
    assert detail.loc[detail['count'] == 30, 'q_value'].lt(.05).all()


def test_position_sidecar_preserves_zero_padded_ids(tmp_path):
    path = tmp_path / 'positions.csv'
    path.write_text('# seed=42\ncell_id,x,y\n00001,10,20\n')
    positions = tm.read_positions(path)
    assert positions.index.tolist() == ['00001']
    assert positions.loc['00001', 'x'] == 10


def test_cellphonedb_counts_only_spatially_supported_groups(tmp_path, monkeypatch):
    from revise.analysis.advanced import cell_communication

    def mock_cellphonedb(adata, **settings):
        assert settings['iterations'] == 1000
        table = pd.DataFrame({'id_cp_interaction': ['one', 'two'], 'A|A': [.01, .5],
                              'A|B': [.01, .01], 'B|B': [.04, .01]})
        return {'pvalues': table}, adata

    monkeypatch.setattr(cell_communication, 'run_cellphonedb_v5', mock_cellphonedb)
    labels = np.array(['A', 'A', 'B', 'B'])
    graph = sparse.csr_matrix(np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]))
    result, pairs, control = tm.c4_ligand_receptor(
        AnnData(np.zeros((4, 2))), labels, graph, tmp_path / 'cellphonedb.zip', tmp_path, 42, n_perms=19,
    )
    assert result.value == 3
    assert pairs.set_index('group_pair').loc['A|B', 'edges'] == 0
    assert len(control) == 19
    assert (tmp_path / 'interaction_pvalues.csv').exists()


def test_full_slice_with_backed_dataframe_coordinates(tmp_path):
    import anndata

    raw, mu = make_slice(side=10)
    svc = with_expression(raw, mu, keep_level2=True)
    svc.obsm['spatial'] = pd.DataFrame(svc.obsm['spatial'], index=svc.obs_names, columns=['x', 'y'])
    path = tmp_path / 'svc.h5ad'
    svc.write_h5ad(path)
    source = anndata.read_h5ad(path, backed='r')
    try:
        table = tm.compute_slice_metrics(
            raw, source, sample_id='backed', modality='hST', platform='test', method='REVISE',
            full_slice=True, detail=tmp_path, n_perms_nhood=9, n_perms_moran=9,
        ).set_index('metric')
        assert table.loc['B4_PAS', 'n_units'] == svc.n_obs
        units = pd.read_csv(tmp_path / 'units.csv')
        assert units['unit_id'].tolist() == svc.obs_names.tolist()
    finally:
        source.file.close()


def test_deferred_c4_reuses_full_unit_selection_without_overwriting_units(tmp_path, monkeypatch):
    raw, mu = make_slice(side=10)
    method = with_expression(raw, mu, keep_level2=True)
    selected = raw.obs_names[::2]
    kwargs = dict(sample_id='sample', modality='iST', platform='Xenium', method='REVISE',
                  full_slice=True, units_from=selected, detail=tmp_path, cellphonedb=tmp_path / 'db.zip')
    calls = []

    def score(block, labels, graph, *args, **options):
        calls.append((block.obs_names.to_list(), graph.shape, options.get('native_only')))
        return tm.ok(4, block.n_obs)

    monkeypatch.setattr(tm, 'score_c4', score)
    core = tm.compute_slice_metrics(raw, method, defer_c4=True, **kwargs)
    assert not calls
    c4 = core.loc[core['metric'] == tm.C4_METRIC].iloc[0]
    assert (c4['status'], c4['n_units']) == ('pending', len(selected))
    units = (tmp_path / 'units.csv').read_bytes()
    result = tm.compute_slice_metrics(raw, method, c4_only=True, **kwargs)
    assert calls == [(list(selected), (len(selected), len(selected)), True)]
    assert result[['metric', 'status', 'value']].iloc[0].to_list() == [tm.C4_METRIC, 'ok', 4]
    assert (tmp_path / 'units.csv').read_bytes() == units


def test_pending_c4_holds_biological_and_overall_scores():
    rows = [
        {'sample_id': 'test', 'platform': 'Xenium', 'modality': 'iST', 'method': 'REVISE',
         'n_units': 20, 'note': '', 'metric': name, 'value': value, 'status': status}
        for name, value, status in (
            ('A1_ARI', .6, 'ok'), ('B4_PAS', .2, 'ok'), ('C3_hallmark_programs', 6, 'ok'),
            (tm.C4_METRIC, np.nan, 'pending'),
        )
    ]
    _, result = tm.aggregate_scores(pd.DataFrame(rows))
    assert result[['A_score', 'B_score']].notna().all().all()
    assert result[['C_score', 'overall']].isna().all().all()


def test_shared_scoring_cache_reuses_raw_features_and_reference_markers(tmp_path, monkeypatch):
    raw, expression = make_slice(side=10)
    methods = {'Raw': None, 'REVISE': with_expression(raw, expression), 'type-mean': None}
    raw_path = tmp_path / 'raw.h5ad'
    raw.write_h5ad(raw_path)
    monkeypatch.setattr(tm, 'N_HVG', 40)
    calls = []
    rank_markers = tm.reference_markers

    def tracked_markers(reference, label, genes, **kwargs):
        calls.append(tuple(genes))
        return rank_markers(reference, label, genes, **kwargs)

    monkeypatch.setattr(tm, 'reference_markers', tracked_markers)
    for method, adata in methods.items():
        with ExitStack() as resources:
            backed = read_h5ad(raw_path, backed='r')
            resources.callback(backed.file.close)
            options = dict(sample_id='test', modality='hST', platform='test', method=method,
                           reference=backed, reference_label_col='revise_Level1', full_slice=True,
                           n_perms_nhood=5, n_perms_moran=5)
            control = tmp_path / 'control' / method
            expected = tm.compute_slice_metrics(raw, adata, detail=control, **options)
            cache = tm._SliceScoringCache(tmp_path / 'cache', raw_path, raw_path, resources)
            candidate = tmp_path / 'candidate' / method
            result = tm.compute_slice_metrics(backed, adata, detail=candidate, shared_cache=cache, **options)
        pd.testing.assert_frame_equal(result, expected)
        assert (candidate / 'units.csv').read_bytes() == (control / 'units.csv').read_bytes()

    assert len(calls) == len(methods) + 1
    assert len(set(calls)) == 1
    assert len(list((tmp_path / 'cache').glob('normalized-raw-*.h5ad'))) == 1
    assert len(list((tmp_path / 'cache').glob('raw-features-*.json'))) == 1


# ---------------------------------------------------------------- A1 protocol: one Leiden resolution per slice, chosen on REVISE
def test_revise_resolution_is_selected_once_and_reused_by_every_method(tmp_path):
    raw, mu = make_slice(side=16)
    rng = np.random.default_rng(3)
    revise = with_expression(raw, mu * rng.lognormal(0, 0.05, mu.shape), keep_level2=True)
    noisy = with_expression(raw, rng.poisson(0.2 * mu + 2.0))
    common = dict(sample_id='S1', modality='iST', platform='Xenium', marker_map=MARKERS, n_perms_nhood=9,
                  n_perms_moran=9, aucell_backend='rank')
    record_path = tmp_path / 'resolution.json'
    rev = tm.compute_slice_metrics(raw, revise, method='REVISE', cluster_resolution='select',
                                   resolution_out=record_path, **common)
    record = __import__('json').loads(record_path.read_text())
    assert record['sample_id'] == 'S1' and record['method'] == 'REVISE'
    assert record['resolution'] in tm.RESOLUTION_GRID
    r = record['resolution']
    assert f'resolution={r:g} selected on REVISE' in notes(rev)['A1_ARI']
    other = tm.compute_slice_metrics(raw, noisy, method='noisy', cluster_resolution=r, **common)
    assert f'resolution={r:g} selected on REVISE' in notes(other)['A1_ARI']
    assert values(other)['A1_ARI'] < values(rev)['A1_ARI']
    # the legacy k-matched protocol is still reported, but not scored
    for table in (rev, other):
        assert table.set_index('metric').loc['A1_ARI_kmatched', 'status'] == 'ok'
    assert not tm.METRICS['A1_ARI_kmatched'].scored and not tm.METRICS['A1_NMI_kmatched'].scored


def test_revise_resolution_grid_has_a_fine_low_end_and_is_sorted():
    grid = tm.RESOLUTION_GRID
    assert list(grid) == sorted(set(grid)) and len(grid) == 25
    assert grid[:5] == (0.01, 0.02, 0.03, 0.05, 0.07) and grid[5] == 0.1 and grid[-1] == 2.0


def test_revise_resolution_grid_prefers_the_label_matching_partition():
    rng = np.random.default_rng(0)
    labels = np.repeat(np.arange(4), 150).astype(str)
    centres = rng.normal(0, 10, (4, 8))
    emb = centres[labels.astype(int)] + rng.normal(0, 1, (600, 8))
    resolution, grid = tm.revise_reference_resolution(emb, labels, seed=0)
    best = grid.set_index('resolution').loc[resolution]
    assert best['ARI_plus_NMI'] == grid['ARI_plus_NMI'].max()
    assert best['ARI'] > 0.9


def test_resolution_can_be_selected_on_raw_from_a_short_grid(tmp_path):
    """The Raw-selected protocol: Raw scans the given resolutions, the other methods are clustered at its choice."""
    import json
    raw, mu = make_slice(side=16)
    rng = np.random.default_rng(3)
    revise = with_expression(raw, mu * rng.lognormal(0, 0.05, mu.shape), keep_level2=True)
    common = dict(sample_id='S1', modality='iST', platform='Xenium', marker_map=MARKERS, n_perms_nhood=9,
                  n_perms_moran=9, aucell_backend='rank', full_slice=True, cluster_only=True)
    grid = (0.8, 0.3, 0.5, 0.3)                                        # given unsorted and with a repeat
    record_path = tmp_path / 'resolution.json'
    selector = tm.compute_slice_metrics(raw, None, method='Raw', cluster_resolution='select', resolution_grid=grid,
                                        resolution_out=record_path, detail=tmp_path / 'raw', **common)
    record = json.loads(record_path.read_text())
    assert record['method'] == 'Raw' and record['grid'] == [0.3, 0.5, 0.8]
    assert record['selection'] == 'max ARI+NMI on Raw' and record['resolution'] in (0.3, 0.5, 0.8)
    scan = pd.read_csv(tmp_path / 'raw' / 'resolution_grid.csv')
    assert list(scan['resolution']) == [0.3, 0.5, 0.8]
    chosen = scan.set_index('resolution').loc[record['resolution']]
    assert chosen['ARI_plus_NMI'] == scan['ARI_plus_NMI'].max()
    assert record['resolution'] == scan.loc[scan['ARI_plus_NMI'] == scan['ARI_plus_NMI'].max(), 'resolution'].min()
    assert np.isclose(values(selector)['A1_ARI'], chosen['ARI']) and np.isclose(values(selector)['A1_NMI'], chosen['NMI'])
    r = record['resolution']
    assert f'resolution={r:g} selected on Raw' in notes(selector)['A1_ARI']
    reader = tm.compute_slice_metrics(raw, revise, method='REVISE', cluster_resolution=r, resolution_selector='Raw',
                                      detail=tmp_path / 'revise', **common)
    assert f'resolution={r:g} selected on Raw' in notes(reader)['A1_ARI']
    assert not (tmp_path / 'revise' / 'resolution_grid.csv').exists()
    # REVISE's own scan gives the same A1 at that resolution: one clustering per method and resolution
    own = tm.compute_slice_metrics(raw, revise, method='REVISE', cluster_resolution='select', resolution_grid=(r,),
                                   resolution_out=tmp_path / 'own.json', detail=tmp_path / 'own', **common)
    assert np.isclose(values(own)['A1_ARI'], values(reader)['A1_ARI'])


def test_resolution_ties_go_to_the_lower_resolution(monkeypatch):
    monkeypatch.setattr(tm, '_protocol_graph', lambda emb, seed=0: (None, np.zeros(len(emb), dtype=int), {}))
    monkeypatch.setattr(tm, '_protocol_leiden', lambda graph, resolution, seed=0: np.array(['a', 'a', 'b', 'b']))
    labels = np.array(['x', 'x', 'y', 'y'])
    resolution, grid = tm.revise_reference_resolution(np.zeros((4, 2)), labels, 0, tm.normalized_resolution_grid((0.8, 0.5, 0.3)))
    assert resolution == 0.3 and grid['ARI_plus_NMI'].nunique() == 1
    with pytest.raises(ValueError, match='positive finite'):
        tm.normalized_resolution_grid((0.3, 0.0))
    assert tm.normalized_resolution_grid(None) == tm.RESOLUTION_GRID


def test_cli_selector_decides_which_method_selects_the_resolution(tmp_path):
    import argparse, json
    path = tmp_path / 'r.json'
    args = argparse.Namespace(resolution_file=str(path), method='Raw-cell', sample_id='S1', cluster_only=True,
                              resolution_selector='Raw-cell', resolution_grid=[0.3, 0.5, 0.8])
    assert tm.cluster_resolution_arg(args) == 'select'                 # the selector scans, also without a file
    args.method = 'REVISE'
    with pytest.raises(SystemExit, match='score Raw-cell on this slice first'):
        tm.cluster_resolution_arg(args)
    record = {'sample_id': 'S1', 'resolution': 0.5, 'graph': tm.PROTOCOL_GRAPH, 'method': 'Raw-cell', 'grid': [0.3, 0.5, 0.8]}
    path.write_text(json.dumps(record))
    assert tm.cluster_resolution_arg(args) == 0.5
    args.resolution_grid = [0.8, 0.5, 0.3]                             # the same grid in another order
    assert tm.cluster_resolution_arg(args) == 0.5
    path.write_text(json.dumps(dict(record, method='REVISE')))
    with pytest.raises(SystemExit, match='was selected on REVISE, not on Raw-cell'):
        tm.cluster_resolution_arg(args)
    path.write_text(json.dumps(dict(record, grid=list(tm.RESOLUTION_GRID))))
    with pytest.raises(SystemExit, match='not from --resolution-grid'):
        tm.cluster_resolution_arg(args)
    # without the new options a REVISE-selected record is read as before
    old = argparse.Namespace(resolution_file=str(path), method='Raw', sample_id='S1', cluster_only=True)
    path.write_text(json.dumps(dict(record, method='REVISE', grid=list(tm.RESOLUTION_GRID))))
    assert tm.cluster_resolution_arg(old) == 0.5


def test_cli_requires_the_revise_resolution_before_other_methods(tmp_path):
    import argparse
    args = argparse.Namespace(resolution_file=str(tmp_path / 'missing.json'), method='Raw', sample_id='S1')
    with pytest.raises(SystemExit, match='score REVISE on this slice first'):
        tm.cluster_resolution_arg(args)
    (tmp_path / 'r.json').write_text('{"sample_id": "S2", "resolution": 0.5}')
    args.resolution_file = str(tmp_path / 'r.json')
    with pytest.raises(SystemExit, match='belongs to S2'):
        tm.cluster_resolution_arg(args)
    args.sample_id = 'S2'
    assert tm.cluster_resolution_arg(args) == 0.5
    args.method = 'REVISE'
    assert tm.cluster_resolution_arg(args) == 'select'
    args.resolution_file = None
    assert tm.cluster_resolution_arg(args) is None


def test_protocol_graph_collapses_identical_profiles():
    rng = np.random.default_rng(1)
    labels = np.repeat(np.arange(4), 400).astype(str)
    centres = rng.normal(0, 10, (4, 8))
    # 40 groups of 40 identical profiles: every unit's 15 neighbours are its own copies -> 40 components
    groups = centres[labels.astype(int)] + np.repeat(rng.normal(0, 1, (40, 8)), 40, axis=0)
    plain = tm._leiden_graph(groups)
    from scipy.sparse.csgraph import connected_components
    assert connected_components(plain.obsp['connectivities'], directed=False)[0] == 40
    assert len(np.unique(tm._leiden(plain, 0.01))) == 40              # a fixed resolution cannot merge them
    clusters, info = tm.leiden_at(groups, 0.01)
    assert info['distinct_embeddings'] == 40 and len(np.unique(clusters)) == 4
    resolution, grid = tm.revise_reference_resolution(groups, labels)
    assert (grid['distinct_embeddings'] == 40).all()
    assert grid.set_index('resolution').loc[resolution, 'ARI'] > 0.9
    # the k-matched sensitivity clustering keeps the plain graph
    assert connected_components(tm._leiden_graph(groups).obsp['connectivities'], directed=False)[0] == 40


def test_protocol_graph_is_the_plain_graph_without_duplicates():
    rng = np.random.default_rng(4)
    emb = rng.normal(0, 1, (300, 6)) + np.repeat(rng.normal(0, 1.5, (3, 6)), 100, axis=0)   # one component
    clusters, info = tm.leiden_at(emb, 0.5)
    assert info == {'distinct_embeddings': 300, 'graph_components': 1}
    assert (clusters == tm._leiden(tm._leiden_graph(emb), 0.5)).all()


def test_protocol_graph_joins_separate_islands():
    rng = np.random.default_rng(5)
    emb = np.concatenate([rng.normal(0, 1, (60, 4)) + shift for shift in (0, 200, 400)])
    tmp, _, info = tm._protocol_graph(emb)
    from scipy.sparse.csgraph import connected_components
    assert info['graph_components'] == 3
    assert connected_components(tmp.obsp['connectivities'], directed=False)[0] == 1


def test_protocol_graph_with_few_distinct_profiles():
    emb = np.repeat(np.eye(3), 50, axis=0)
    clusters, info = tm.leiden_at(emb, 1.0)
    assert info['distinct_embeddings'] == 3 and len(np.unique(clusters)) == 3


def test_minimum_spanning_edges_match_scipy():
    from scipy.sparse.csgraph import minimum_spanning_tree
    from scipy.spatial.distance import cdist
    points = np.random.default_rng(2).normal(size=(30, 3))
    ours = sum(np.linalg.norm(points[a] - points[b]) for a, b in tm._minimum_spanning_edges(points))
    assert len(tm._minimum_spanning_edges(points)) == 29
    assert np.isclose(ours, minimum_spanning_tree(cdist(points, points)).sum())


def test_cluster_only_reproduces_a1_and_b3_to_b5_of_the_full_score(tmp_path):
    raw, mu = make_slice(side=16)
    rng = np.random.default_rng(3)
    revise = with_expression(raw, mu * rng.lognormal(0, 0.05, mu.shape), keep_level2=True)
    noisy = with_expression(raw, rng.poisson(0.2 * mu + 2.0))
    common = dict(sample_id='S1', modality='iST', platform='Xenium', marker_map=MARKERS, n_perms_nhood=9,
                  n_perms_moran=9, aucell_backend='rank', full_slice=True)
    full = tm.compute_slice_metrics(raw, revise, method='REVISE', cluster_resolution='select',
                                    detail=tmp_path / 'full', resolution_out=tmp_path / 'r_full.json', **common)
    only = tm.compute_slice_metrics(raw, revise, method='REVISE', cluster_resolution='select', cluster_only=True,
                                    detail=tmp_path / 'only', resolution_out=tmp_path / 'r_only.json', **common)
    assert list(only['metric']) == list(tm.CLUSTER_METRICS)
    pd.testing.assert_frame_equal(only.reset_index(drop=True),
                                  full.set_index('metric').loc[list(tm.CLUSTER_METRICS)].reset_index()[only.columns])
    record = __import__('json').loads((tmp_path / 'r_only.json').read_text())
    assert record['graph'] == tm.PROTOCOL_GRAPH and record['level1_types'] >= 2 and record['clusters'] >= 1
    r = record['resolution']
    other_full = tm.compute_slice_metrics(raw, noisy, method='noisy', cluster_resolution=r, detail=tmp_path / 'of', **common)
    other_only = tm.compute_slice_metrics(raw, noisy, method='noisy', cluster_resolution=r, cluster_only=True,
                                          detail=tmp_path / 'oo', **common)
    pd.testing.assert_frame_equal(other_only.reset_index(drop=True),
                                  other_full.set_index('metric').loc[list(tm.CLUSTER_METRICS)].reset_index()[other_only.columns])
    with pytest.raises(ValueError, match='cluster-only mode needs'):
        tm.compute_slice_metrics(raw, noisy, method='noisy', cluster_resolution=r, cluster_only=True, **common)


def test_cluster_only_rejects_a_resolution_selected_on_the_plain_graph(tmp_path):
    import argparse, json
    (tmp_path / 'r.json').write_text(json.dumps({'sample_id': 'S1', 'resolution': 0.3}))
    args = argparse.Namespace(resolution_file=str(tmp_path / 'r.json'), method='Raw', sample_id='S1', cluster_only=True)
    with pytest.raises(SystemExit, match='connected protocol graph'):
        tm.cluster_resolution_arg(args)
    (tmp_path / 'r.json').write_text(json.dumps({'sample_id': 'S1', 'resolution': 0.3, 'graph': tm.PROTOCOL_GRAPH}))
    assert tm.cluster_resolution_arg(args) == 0.3
