"""Tests of scripts/tier1_metrics.py on small synthetic slices (no real data, no remote machine)."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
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
