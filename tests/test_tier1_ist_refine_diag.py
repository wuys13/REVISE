"""iST local-refinement diagnosis: the pure helpers and one synthetic slice through the real scorer."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import tier1_ist_refine_diag as diag  # noqa: E402
import tier1_metrics as tm  # noqa: E402


def test_explained_variance_separates_blocks_from_noise():
    rng = np.random.default_rng(0)
    types = np.repeat([0, 1], 400)
    sub = np.tile(np.repeat([0, 1], 200), 2)
    centres = np.array([[0, 0], [0, 6], [20, 0], [20, 6]], dtype=float)
    blocks = centres[types * 2 + sub] + rng.normal(0, 0.05, (800, 2))
    assert diag.explained(blocks, types) > 0.8
    assert diag.explained(blocks, types, sub) > 0.99
    assert diag.explained(blocks, types, diag.permuted_within(types, sub, rng)) < 0.02
    noise = rng.normal(0, 1, (800, 2))
    assert diag.explained(noise, types, sub) < 0.02


def test_nested_codes_keep_the_parent_type():
    pair, n_pairs, parent = diag.nested(np.array([0, 0, 1, 1, 1]), np.array([0, 1, 0, 0, 1]))
    assert n_pairs == 4 and parent.tolist() == [0, 0, 1, 1]
    assert pair.tolist() == [0, 1, 2, 2, 3]


def test_delta_agreement_tells_measured_structure_from_donor_blocks():
    rng = np.random.default_rng(1)
    parent = np.array([0, 0, 0, 1, 1, 1])
    n = np.full(6, 50)
    measured = rng.normal(0, 1, (6, 40))
    faithful = diag.delta_agreement((measured * 1.0) * n[:, None], measured * n[:, None], n, parent)
    assert faithful['pooled_corr'] > 0.999 and abs(faithful['energy_ratio'] - 1) < 1e-9
    unrelated = diag.delta_agreement(rng.normal(0, 3, (6, 40)) * n[:, None], measured * n[:, None], n, parent)
    assert abs(unrelated['pooled_corr']) < 0.3 and unrelated['energy_ratio'] > 4
    single = diag.delta_agreement(measured[:2] * 50, measured[:2] * 50, np.array([50, 50]), np.array([0, 1]))
    assert single['groups'] == 0 and np.isnan(single['pooled_corr'])


def test_align_score_never_falls_with_more_clusters_but_the_gain_over_permutation_does():
    rng = np.random.default_rng(2)
    truth = np.repeat([0, 1], 300)
    soft = np.where(truth[:, None] == np.arange(2)[None, :], 0.9, 0.1)
    coarse = truth.astype(str)
    fine = np.char.add(coarse, rng.integers(0, 6, 600).astype(str))        # each true group cut into six at random
    a, b = diag.refine_scores(soft, coarse, rng), diag.refine_scores(soft, fine, rng)
    assert b['align_score'] >= a['align_score'] - 1e-12                    # purity cannot tell them apart
    assert a['clusters'] == 2 and b['clusters'] == 12
    noise = diag.refine_scores(soft, rng.integers(0, 12, 600).astype(str), rng)
    assert noise['gain'] < 0.02 < a['gain']
    assert a['one_cluster_score'] == pytest.approx(0.5)


def test_same_group_edges_and_option_helpers():
    from scipy import sparse
    graph = sparse.csr_matrix(np.array([[0, 1, 1, 0], [1, 0, 0, 1], [1, 0, 0, 1], [0, 1, 1, 0]]))
    share, edges = diag.same_group_edges(graph, np.array([0, 0, 0, 1]), np.array([0, 0, 1, 1]))
    assert edges == 4 and share == pytest.approx(0.5)
    argv = ['py', 's', '--out', 'a', '--common-with', 'x', 'y', '--cluster-only']
    changed = diag.set_option(argv, '--common-with', ['z'])
    assert diag.option(changed, '--common-with') == 'z' and 'x' not in changed and '--cluster-only' in changed
    assert diag.option(diag.set_option(argv, '--out', 'b'), '--out') == 'b'


def synthetic_delivery(folder: Path, seed: int = 0) -> dict:
    """Two types on a grid. The reconstruction carries three donor blocks per type that the measurement lacks."""
    rng = np.random.default_rng(seed)
    side = 24
    n = side * side
    xy = np.stack(np.meshgrid(np.arange(side), np.arange(side)), -1).reshape(n, 2).astype(float)
    broad = np.where(xy[:, 0] < side / 2, 'A', 'B')
    panel = [f'g{i}' for i in range(30)]
    extra = [f'h{i}' for i in range(20)]
    base = {'A': rng.gamma(2, 2, 30), 'B': rng.gamma(2, 2, 30)}
    measured = rng.poisson(np.stack([base[b] for b in broad]) * 3).astype(np.float32)
    measured[:, 0] += 1
    block = rng.integers(0, 3, n)
    offsets = rng.gamma(2, 2, (2, 3, 50))
    recon = np.stack([np.r_[base[b], np.ones(20)] * 2 + 4 * offsets[int(b == 'B'), k] for b, k in zip(broad, block)])
    recon = (recon + rng.normal(0, 0.05, recon.shape).clip(0)).astype(np.float64)
    ids = [f'c{i}' for i in range(n)]
    svc_cluster = [json.dumps([b, str(k)], separators=(',', ':')) for b, k in zip(broad, block)]
    level2 = np.char.add(broad.astype(str), rng.integers(0, 2, n).astype(str))
    soft = pd.DataFrame(0.0, index=ids, columns=['A0', 'A1', 'B0', 'B1'])
    for i, name in enumerate(level2):
        soft.iloc[i, soft.columns.get_loc(name)] = 1.0
    soft['C0'] = np.nan                                              # a subtype column of a type with no cells here
    keep = np.ones(n, dtype=bool)
    keep[:6] = False                                                 # six cells the reconstruction did not deliver
    obs = pd.DataFrame({'Level1': broad, 'revise_Level1': broad, 'Level2': level2, 'revise_Level2': level2,
                        'SVC_cluster': svc_cluster, 'leiden_0.6': block.astype(str),
                        'leiden_0.8': block.astype(str), 'revise_ist_support': 'within_cluster',
                        'revise_ist_donor_count': np.where(block == 2, 2, 400)}, index=ids)
    groups = sorted(set(np.asarray(svc_cluster)[keep]))
    meta = {'ist_mapping': 'within_cluster',
            'ot_group_labels': ['str:' + g for g in groups],
            'ot_group_spatial_sizes': [int((np.asarray(svc_cluster)[keep] == g).sum()) for g in groups],
            'ot_group_candidate_sizes': [2 if g.endswith('"2"]') else 400 for g in groups]}
    svc = AnnData(recon[keep], obs=obs[keep].copy(), var=pd.DataFrame(index=panel + extra))
    svc.obsm['spatial'] = xy[keep]
    svc.obsm['Level2'] = soft[keep].copy()
    svc.uns['revise_reconstruction'] = meta
    raw_obs = pd.DataFrame({'revise_Level1': broad, 'revise_Level2': level2,
                            'revise_ist_support': np.where(keep, 'within_cluster', 'not_entered')}, index=ids)
    raw = AnnData(measured, obs=raw_obs, var=pd.DataFrame(index=panel))
    raw.obsm['spatial'] = xy
    folder.mkdir(parents=True)
    raw.write_h5ad(folder / 'raw.h5ad')
    svc.write_h5ad(folder / 'SVC.h5ad')
    return {'raw': folder / 'raw.h5ad', 'svc': folder / 'SVC.h5ad', 'n': int(keep.sum())}


def test_one_slice_through_the_scorer(tmp_path):
    data = synthetic_delivery(tmp_path / 'delivery')
    sid = 'Synthetic__slice'
    a1 = tmp_path / 'a1'
    work = a1 / 'work' / sid
    scorer = str(ROOT / 'scripts' / 'tier1_metrics.py')
    common = ['compute', '--full-slice', '--sample-id', sid, '--platform', 'Synthetic', '--modality', 'iST',
              '--raw', str(data['raw']), '--revise-h5ad', str(data['svc']), '--species', 'mouse',
              '--common-with', str(data['raw']), str(data['svc']), '--units-from', str(data['svc']),
              '--resolution-file', str(work / 'resolution.json'), '--cluster-only',
              '--resolution-selector', 'Raw', '--resolution-grid', '0.3', '0.5', '0.8']
    for method in ('Raw', 'REVISE'):
        argv = [*common, '--method', method, '--detail', str(work / method / 'detail'),
                '--out', str(work / method / 'metrics.csv')]
        if method == 'REVISE':
            argv += ['--adata', str(data['svc'])]
        tm.main(argv)
        (work / method / 'receipt.json').write_text(json.dumps(
            {'status': 'ok', 'modality': 'iST', 'method': method, 'argv': [sys.executable, scorer, *argv]}))
    stored = pd.read_csv(work / 'REVISE' / 'metrics.csv').set_index('metric')['value']

    root = tmp_path / 'root'
    diag.main(['one', '--sample-id', sid, '--root', str(root), '--a1-root', str(a1),
               '--scratch', str(tmp_path / 'scratch')])
    summary = json.loads((root / 'diag' / sid / 'summary.json').read_text())
    assert summary['status'] == 'ok' and summary['n_units'] == data['n']
    assert summary['a1_matches_stored'] and summary['a1_ari'] == pytest.approx(stored['A1_ARI'])
    assert summary['route'] == 'sc-SVC cluster' and summary['n_svc'] == 6
    # the reconstruction's clusters are its donor blocks, and the measurement knows nothing of them
    assert summary['leiden_vs_svc']['ari'] > 0.9
    assert summary['revise_within_type_variance_by_svc'] > 0.9 > 0.2 > summary['raw_within_type_variance_by_svc']
    assert abs(summary['delta_svc']['pooled_corr']) < 0.3 and summary['delta_svc']['energy_ratio'] > 5
    assert summary['type_mean_corr'] > 0.5
    assert summary['panel_normalised']['clusters'] >= 2
    assert summary['support'] == {'within_cluster': data['n'], 'not_entered': 6}
    assert summary['ot_groups']['groups_with_fewer_than_10_donors'] == 2
    assert summary['raw_cells'] == data['n'] + 6 and summary['delivered_cells'] == data['n']
    types = pd.read_csv(root / 'diag' / sid / 'types.csv')
    assert set(types['level1']) == {'A', 'B'} and (types['n_svc'] == 3).all()
    assert (types['refinement_resolution'] == 0.8).all()              # 0.6 and 0.8 are the same partition
    refine = pd.read_csv(root / 'diag' / sid / 'refine_resolution.csv')
    assert len(refine) == 4 and (refine['gain'].abs() < 0.1).all()     # donor blocks carry no subtype information
    groups = pd.read_csv(root / 'diag' / sid / 'groups.csv')
    assert len(groups) == 6 and groups['cells'].sum() == data['n']

    diag.main(['refine', '--root', str(root), '--a1-root', str(a1)])
    every = pd.read_csv(root / 'diag' / sid / 'refine_all_cells.csv')
    assert len(every) == 4 and every['selected'].sum() == 2 and (every['min_donors'] == 2).all()
    assert (every['delivered_clusters'] == 3).all() and (every['gain'].abs() < 0.1).all()

    out = tmp_path / 'collected'
    diag.main(['collect', '--root', str(root), '--a1-root', str(a1), '--out', str(out)])
    table = pd.read_csv(out / 'slices.csv')
    scoring = pd.read_csv(out / 'scoring.csv')                                   # the scorer's own rows are kept
    assert {'A1_ARI', 'B4_PAS', 'B5_local_entropy'} <= set(scoring['metric'])
    assert len(table) == 1 and table.loc[0, 'leiden_vs_svc.ari'] > 0.9
    assert (out / 'types.csv').is_file() and (out / 'leiden_by_svc.csv').is_file()
