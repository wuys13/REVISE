import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts' / 'sst_placement_bench.py'
spec = importlib.util.spec_from_file_location('sst_placement_bench', SCRIPT)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)

TYPES = ['A', 'B', 'C']


def toy_tissue(seed=0, n=3000, size=600.0):
    """Left half A-rich, right half B-rich, C scattered (rare); features separate the types."""
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0, size, (n, 2))
    p_a = np.where(xy[:, 0] < size / 2, 0.8, 0.15)
    u = rng.random(n)
    labels = np.where(u < 0.05, 'C', np.where(u < 0.05 + p_a * 0.95, 'A', 'B'))
    centres = {'A': [2.0, 0.0], 'B': [-2.0, 0.0], 'C': [0.0, 2.5]}
    features = np.vstack([centres[l] for l in labels]) + rng.normal(0, 0.8, (n, 2))
    return xy, labels.astype(object), features


def test_hex_centers_pitch_and_coverage():
    centers = bench.hex_centers((0, 1000, 0, 1000), offset=(13.0, 7.0))
    from scipy.spatial import cKDTree
    d, _ = cKDTree(centers).query(centers, k=2)
    assert np.allclose(d[:, 1], 100.0)
    xy = np.random.default_rng(1).uniform(100, 900, (20000, 2))
    inside = bench.spot_membership(xy, centers) >= 0
    expected = np.pi * 27.5 ** 2 / (100 ** 2 * np.sqrt(3) / 2)
    assert abs(inside.mean() - expected) < 0.02


def test_simulate_spots_sums_member_cells():
    rng = np.random.default_rng(2)
    xy = rng.uniform(0, 400, (500, 2))
    counts = sparse.csr_matrix(rng.poisson(1.0, (500, 7)).astype(float))
    ids = np.array([f'c{i}' for i in range(500)])
    centers = bench.hex_centers((0, 400, 0, 400))
    spots, spot_xy, names, kept, mapping = bench.simulate_spots(counts, xy, ids, centers)
    for row, name in enumerate(names):
        members = np.flatnonzero(np.isin(ids, mapping[name]))
        assert np.allclose(spots[row].toarray().ravel(), counts[members].sum(0).A1)
        assert np.all(np.linalg.norm(xy[members] - spot_xy[row], axis=1) <= 27.5)
    assert sum(len(v) for v in mapping.values()) == int((kept >= 0).sum())


def test_match_nuclei_one_to_one():
    truth = np.array([[0, 0], [10, 0], [50, 50]], float)
    pred = np.array([[1, 0], [9, 0], [8.5, 0.5], [200, 200]], float)
    m = bench.match_nuclei(pred, truth, radius=8.0)
    assert m[3] == -1
    matched = m[m >= 0]
    assert len(set(matched)) == len(matched) == 2
    assert m[0] == 0


def _spot_setup(seed=0):
    xy, labels, features = toy_tissue(seed)
    centers = bench.hex_centers((0, 600, 0, 600))
    membership = bench.spot_membership(xy, centers)
    inside = membership >= 0
    groups = np.array([f's{m}' for m in membership[inside]], dtype=object)
    quota = bench.quota_from_labels(groups, labels[inside], TYPES)
    return xy, labels, features, inside, groups, quota


@pytest.mark.parametrize('arm', ['random', 'potts', 'kmeans', 'oracle'])
def test_arms_keep_quota_exact(arm):
    xy, labels, features, inside, groups, quota = _spot_setup()
    n = inside.sum()
    if arm == 'random':
        pred = bench.random_assign(groups, quota, TYPES, seed=3)
    elif arm == 'potts':
        graph = bench.knn_graph(xy[inside])
        pred = bench.potts_icm(groups, quota, np.zeros((n, 3)), graph, TYPES, beta=1.0)
    elif arm == 'kmeans':
        pred = bench.constrained_kmeans(groups, quota, features[inside], TYPES, restarts=2)
    else:
        onehot = (labels[inside][:, None] == np.array(TYPES)[None]).astype(float)
        pred = bench.lap_assign(groups, quota, onehot, TYPES)
    got = bench.quota_from_labels(groups, pred, TYPES)
    pd.testing.assert_frame_equal(got.sort_index(), quota.sort_index())


def test_oracle_is_ceiling_and_random_matches_expectation():
    xy, labels, features, inside, groups, quota = _spot_setup(seed=5)
    truth = labels[inside]
    onehot = (truth[:, None] == np.array(TYPES)[None]).astype(float)
    oracle = bench.lap_assign(groups, quota, onehot, TYPES)
    assert (oracle == truth).all()
    accs = [(bench.random_assign(groups, quota, TYPES, seed=s) == truth).mean() for s in range(20)]
    expected = bench.expected_random_accuracy(groups, truth, truth)
    assert abs(np.mean(accs) - expected) < 0.01


def test_feature_arms_beat_random_and_shuffled_features_do_not():
    xy, labels, features, inside, groups, quota = _spot_setup(seed=7)
    truth = labels[inside]
    f = features[inside]
    random_acc = bench.expected_random_accuracy(groups, truth, truth)
    kmeans = bench.constrained_kmeans(groups, quota, f, TYPES, restarts=3)
    assert (kmeans == truth).mean() > random_acc + 0.1

    spots = np.unique(groups)
    bag = pd.Index(spots).get_indexer(groups)
    props = (quota.loc[spots].to_numpy(float) / quota.loc[spots].to_numpy(float).sum(1, keepdims=True))
    predict = bench.bag_mlp(f, bag, props, hidden=16, epochs=300, lr=2e-2)
    probs = bench.ppsa(predict(f), props[bag], props.mean(0))
    hedest = bench.lap_assign(groups, quota, np.log(np.clip(probs, 1e-12, None)), TYPES)
    assert (hedest == truth).mean() > random_acc + 0.1

    shuffled = np.random.default_rng(0).permutation(f)
    control = bench.constrained_kmeans(groups, quota, shuffled, TYPES, restarts=3)
    assert abs((control == truth).mean() - random_acc) < 0.05

    em = bench.gaussian_em(f, props[bag])
    stie = bench.lap_assign(groups, quota, em, TYPES)
    assert (stie == truth).mean() > random_acc + 0.1


def test_gap_quota_and_interpolation():
    spot_xy = np.array([[0, 0], [100, 0]], float)
    props = np.array([[1, 0, 0], [0, 1, 0]], float)
    gap_xy = np.array([[10, 40], [90, 40], [20, -40]], float)
    interp = bench.interpolate_proportions(gap_xy, spot_xy, props)
    assert interp[0, 0] > 0.5 and interp[1, 1] > 0.5
    regions = bench.gap_regions(gap_xy, spot_xy, ['a', 'b'])
    assert list(regions) == ['GAP_a', 'GAP_b', 'GAP_a']
    quota = bench.gap_quota(regions, interp, TYPES)
    assert quota.sum(1).to_dict() == {'GAP_a': 2, 'GAP_b': 1}


def test_round_quota_exact():
    assert bench.round_quota([0.2, 0.5, 0.3], 7).sum() == 7
    assert list(bench.round_quota([0, 0, 0], 2)) in ([1, 1, 0], [1, 0, 1], [0, 1, 1])


def test_markov_diffusion_keeps_spread():
    xy, labels, features = toy_tissue(1, n=400)
    graph = bench.knn_graph(xy, k=6, max_distance=60)
    x0 = np.random.default_rng(0).gamma(2.0, 1.0, (400, 5))
    out = bench.markov_diffusion(graph, x0, alpha=0.5, steps=5)
    assert out.shape == x0.shape and (out >= 0).all()
    assert np.allclose(out.std(0), x0.std(0), rtol=0.2)


def test_metrics_basic():
    s = bench.label_scores(['A', 'A', 'B', 'C'], ['A', 'B', 'B', 'C'], TYPES, rare=['C'])
    assert s['accuracy'] == 0.75 and s['rare_recall'] == 1.0
    xy, labels, _ = toy_tissue(2, n=800)
    assert bench.neighbourhood_agreement(xy, labels, xy, labels, TYPES) == pytest.approx(1.0)
    jsd, missing = bench.window_jsd(xy, labels, xy, labels, TYPES)
    assert jsd == pytest.approx(0.0, abs=1e-9) and missing == 0


def test_end_to_end_with_fake_engine(tmp_path):
    import anndata as ad

    xy, labels, features = toy_tissue(11, n=2500, size=500.0)
    rng = np.random.default_rng(0)
    profile = {'A': [5, 1, 1, 1], 'B': [1, 5, 1, 1], 'C': [1, 1, 5, 2]}
    counts = np.vstack([rng.poisson(profile[l]) for l in labels]).astype(np.float32)
    truth = ad.AnnData(X=sparse.csr_matrix(counts), obs=pd.DataFrame({'Level1': labels.astype(str)},
                                                                       index=[f'c{i}' for i in range(len(xy))]),
                       var=pd.DataFrame(index=['g0', 'g1', 'g2', 'g3']))
    truth.obsm['spatial'] = xy
    truth.write_h5ad(tmp_path / 'truth.h5ad')
    reference = truth.copy()
    reference.write_h5ad(tmp_path / 'ref.h5ad')
    bench.main(['simulate', '--truth', str(tmp_path / 'truth.h5ad'), '--label-col', 'Level1',
                '--out', str(tmp_path / 'sim'), '--offsets', '1'])
    sim = tmp_path / 'sim' / 'off0'
    grid = json.loads((sim / 'grid.json').read_text())
    assert 0.15 < grid['in_spot_fraction'] < 0.4
    seg = tmp_path / 'seg'
    seg.mkdir()
    np.save(seg / 'features_hand_truth.npy', features.astype(np.float32))
    pd.Series(truth.obs_names).to_csv(seg / 'features_truth_ids.csv', index=False, header=['id'])
    case = tmp_path / 'case'
    bench.main(['prepare', '--sim', str(sim), '--condition', 'oracle', '--reference', str(tmp_path / 'ref.h5ad'),
                '--broad-column', 'Level1', '--sample-id', 'toy', '--out', str(case)])
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str})
    spatial = ad.read_h5ad(case / 'input' / 'spatial.h5ad')
    assert sum(len(v) for v in spatial.uns['all_cells_in_spot'].values()) == int(nuclei['in_spot'].sum())
    # fake engine: labels = truth labels permuted inside each spot (exact truth quota, random placement); it spells
    # 'C' as 'C_' like the real engine writes 'Mono/Macro' as 'Mono_Macro'
    inside = nuclei[nuclei['in_spot']]
    lab = truth.obs['Level1'].reindex(inside['nucleus_id']).to_numpy()
    perm = bench.random_assign(inside['spot'].to_numpy(), bench.quota_from_labels(inside['spot'].to_numpy(), lab, TYPES),
                               TYPES, seed=1)
    (case / 'revise').mkdir()
    svc_x = np.vstack([np.asarray(profile[l], float) for l in perm]) * 10
    ad.AnnData(X=svc_x, obs=pd.DataFrame({'revise_Level1': [f'{l}_' if l == 'C' else l for l in perm.astype(str)]}, index=inside['nucleus_id'].to_numpy()),
               var=pd.DataFrame(index=['g0', 'g1', 'g2', 'g3'])).write_h5ad(case / 'revise' / 'SVC.h5ad')
    bench.main(['arms', '--case', str(case), '--sim', str(sim), '--seg', str(seg), '--condition', 'oracle',
                '--reference', str(tmp_path / 'ref.h5ad'), '--broad-column', 'Level1', '--feature-sets', 'hand',
                '--random-seeds', '2', '--restarts', '2', '--epochs', '150', '--truth-oracle', '--controls',
                '--betas', '1'])
    # --only computes just the named arms, identically to the full run
    import shutil
    sub = tmp_path / 'case_only'
    shutil.copytree(case, sub, ignore=shutil.ignore_patterns('arms'))
    bench.main(['arms', '--case', str(sub), '--sim', str(sim), '--seg', str(seg), '--condition', 'oracle',
                '--reference', str(tmp_path / 'ref.h5ad'), '--broad-column', 'Level1', '--feature-sets', 'hand',
                '--random-seeds', '2', '--restarts', '2', '--epochs', '150', '--betas', '1', '--only', 'combo_hand'])
    assert sorted(p.stem for p in (sub / 'arms').glob('*.csv')) == ['combo_hand']
    full_combo = pd.read_csv(case / 'arms' / 'combo_hand.csv', keep_default_na=False)
    only_combo = pd.read_csv(sub / 'arms' / 'combo_hand.csv', keep_default_na=False)
    assert (full_combo['label'] == only_combo['label']).all()
    bench.main(['score', '--case', str(case), '--case-name', 'toy', '--sim', str(sim), '--condition', 'oracle'])
    scores = pd.read_csv(case / 'scores.csv').set_index('arm')
    assert scores.loc['oracle', 'in_acc'] == pytest.approx(1.0)
    assert scores.loc["revise", "gap_n"] == 0
    assert scores.loc["revise_disc", "in_n"] > 0
    assert scores.loc['random_s0', 'cell_recall'] == pytest.approx(1.0)
    assert scores.loc['hedest_hand', 'in_acc'] > scores.loc['random_s0', 'in_acc'] + 0.05
    assert scores.loc['hedest_hand', 'gap_acc'] > scores.loc['random_s0', 'gap_acc'] + 0.05
    assert abs(scores.loc['mhast_hand_shuf', 'in_acc'] - scores.loc['random_s0', 'in_acc']) < 0.08
    assert scores.loc['potts_b1', 'gap_acc'] >= scores.loc['random_s0', 'gap_acc']

    bench.main(['expression', '--case', str(case), '--case-name', 'toy', '--sim', str(sim),
                '--truth', str(tmp_path / 'truth.h5ad'), '--condition', 'oracle', '--reference', str(tmp_path / 'ref.h5ad'),
                '--broad-column', 'Level1', '--arms', 'oracle', 'random_s0'])
    expr = pd.read_csv(case / 'expression_scores.csv').set_index(['arm', 'part'])
    assert expr.loc[('oracle', 'in'), 'PCC'] > expr.loc[('random_s0', 'in'), 'PCC']
    assert expr.loc[('oracle', 'gap'), 'PCC'] > expr.loc[('random_s0', 'gap'), 'PCC']
    assert ('raw_nearest', 'gap') in expr.index

    # training-free gap arms on top of an in-spot arm: in-spot labels kept, quota arms exact on the gap regions
    bench.main(['gap-arms', '--case', str(case), '--sim', str(sim), '--seg', str(seg), '--condition', 'oracle',
                '--in-arm', 'mhast_hand', '--feature-sets', 'hand', '--betas', '1', '--sample-seeds', '1'])
    base = pd.read_csv(case / 'arms' / 'mhast_hand.csv', keep_default_na=False)
    for name in ('gap_sample_s0', 'gap_prior_quota', 'gap_centroid_hand', 'gap_centroid_quota_hand',
                 'gap_centroid_potts_b1_hand', 'gap_knn_hand', 'gap_knn_quota_hand'):
        arm = pd.read_csv(case / 'arms' / f'{name}.csv', keep_default_na=False)
        inside_rows = arm['in_spot'].astype(str).str.lower() == 'true'
        assert (arm.loc[inside_rows, 'label'] == base.loc[inside_rows, 'label']).all(), name
        assert (arm.loc[~inside_rows, 'label'] != '').all(), name
    bench.main(['score', '--case', str(case), '--case-name', 'toy', '--sim', str(sim), '--condition', 'oracle'])
    scores = pd.read_csv(case / 'scores.csv').set_index('arm')
    for name in ('gap_centroid_quota_hand', 'gap_knn_quota_hand'):
        assert scores.loc[name, 'gap_acc'] > scores.loc['gap_prior_quota', 'gap_acc'] + 0.05, name
        assert scores.loc[name, 'gap_composition_l1'] < 0.25
    assert scores.loc['gap_centroid_hand', 'gap_macro_f1'] > scores.loc['gap_sample_s0', 'gap_macro_f1']
    assert {'gap_balanced_acc', 'gap_frac::A', 'gap_truth_frac::C'} <= set(scores.columns)

    # gap expression modes and the truth-label A1 (Raw-nearest selects the resolution)
    bench.main(['expression', '--case', str(case), '--case-name', 'toy', '--sim', str(sim),
                '--truth', str(tmp_path / 'truth.h5ad'), '--condition', 'oracle', '--reference', str(tmp_path / 'ref.h5ad'),
                '--broad-column', 'Level1', '--arms', 'oracle', '--gap-expression', 'weighted', 'nearest_donor',
                'diffusion'])
    expr = pd.read_csv(case / 'expression_scores.csv').set_index(['arm', 'part'])
    assert {('oracle@nearest_donor', 'gap'), ('oracle@diffusion', 'gap'), ('random_s0', 'gap')} <= set(expr.index)
    bench.main(['cluster-truth', '--case', str(case), '--case-name', 'toy', '--sim', str(sim),
                '--truth', str(tmp_path / 'truth.h5ad'), '--condition', 'oracle', '--reference', str(tmp_path / 'ref.h5ad'),
                '--broad-column', 'Level1', '--arms', 'oracle', 'random_s0'])
    ct = pd.read_csv(case / 'cluster_truth.csv').set_index('arm')
    assert ct.loc['oracle', 'in_ARI'] == pytest.approx(1.0)  # gap labels follow the interpolated quota, not truth
    assert ct.loc['oracle', 'ARI'] > ct.loc['random_s0', 'ARI']
    assert {'raw_nearest', 'truth'} <= set(ct.index)
    assert json.loads((case / 'cluster_truth_resolution.json').read_text())['selected'] in (0.3, 0.5, 0.8)

    # masked-spot confirm: hidden spots' nuclei become gap nuclei; a route that keeps the true per-spot labels
    # reproduces each hidden spot's own composition
    masked = tmp_path / 'masked'
    bench.main(['mask-spots', '--case', str(case), '--sim', str(sim), '--out', str(masked), '--fraction', '0.3',
                '--arms', 'mhast_hand', '--keep-arms', 'oracle'])
    record = json.loads((masked / 'mask.json').read_text())
    mnuc = pd.read_csv(masked / 'case' / 'nuclei_all.csv', dtype={'nucleus_id': str}, keep_default_na=False)
    assert record['n_hidden_nuclei'] == int((mnuc['hidden_spot'] != '').sum()) > 0
    assert not mnuc.loc[mnuc['hidden_spot'] != '', 'in_spot'].astype(bool).any()
    bench.main(['gap-arms', '--case', str(masked / 'case'), '--sim', str(masked / 'sim'), '--seg', str(seg),
                '--condition', 'oracle', '--in-arm', 'mhast_hand', '--feature-sets', 'hand', '--betas', '1',
                '--sample-seeds', '1'])
    bench.main(['mask-score', '--masked', str(masked), '--case-name', 'toy', '--reference', str(tmp_path / 'ref.h5ad'),
                '--broad-column', 'Level1', '--arms', 'oracle', 'gap_sample_s0', 'gap_centroid_quota_hand',
                '--gap-expression', 'weighted', 'nearest_donor'])
    ms = pd.read_csv(masked / 'mask_scores.csv')
    ms['mode'] = ms['mode'].fillna('')
    ms = ms.set_index(['arm', 'mode'])
    assert ms.loc[('oracle', 'weighted'), 'JSD'] < 0.05
    assert ms.loc[('oracle', 'weighted'), 'JSD'] < ms.loc[('gap_sample_s0', 'weighted'), 'JSD']
    assert ms.loc[('oracle', 'weighted'), 'PCC'] > ms.loc[('gap_sample_s0', 'weighted'), 'PCC'] - 0.02
    assert ('raw_nearest', '') in ms.index

    # official bag-level tool round trip: export the harness inputs, feed back truth one-hot probabilities
    bag = tmp_path / 'bag'
    bench.main(['export-bag', '--case', str(case), '--sim', str(sim), '--seg', str(seg), '--condition', 'oracle',
                '--feature-set', 'hand', '--out', str(bag)])
    ids = pd.read_csv(bag / 'ids.csv')['id'].astype(str)
    assert len(ids) == len(np.load(bag / 'features.npy'))
    spot_dict = json.loads((bag / 'spot_dict.json').read_text())
    assert sum(len(v) for v in spot_dict.values()) == int(nuclei['in_spot'].sum())
    assert set(spot_dict) <= set(pd.read_csv(bag / 'proportions.csv', index_col=0).index.astype(str))
    seg_json = json.loads((bag / 'seg.json').read_text())
    assert len(seg_json['nuc']) == len(ids)
    lab_all = truth.obs['Level1'].reindex(ids).to_numpy()
    onehot = pd.DataFrame((lab_all[:, None] == np.asarray(TYPES)[None]).astype(float), index=ids, columns=TYPES)
    onehot.to_csv(tmp_path / 'probs.csv')
    bench.main(['arm-from-probs', '--case', str(case), '--sim', str(sim), '--probs', str(tmp_path / 'probs.csv'),
                '--name', 'tool'])
    bench.main(['score', '--case', str(case), '--case-name', 'toy', '--sim', str(sim), '--condition', 'oracle'])
    scores = pd.read_csv(case / 'scores.csv').set_index('arm')
    assert scores.loc['tool', 'in_acc'] == pytest.approx(scores.loc['oracle', 'in_acc'])
    assert scores.loc['tool_argmax', 'gap_acc'] == pytest.approx(1.0)
    assert 'tool' in json.loads((case / 'arms' / 'arms.json').read_text())['arms']
    # in-spot-only official tool imported as a ready arm: gap nuclei untyped
    all_nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str})
    typed = truth.obs['Level1'].astype(str).reindex(all_nuclei['nucleus_id']).fillna('').to_numpy()
    pd.DataFrame({'nucleus_id': all_nuclei['nucleus_id'], 'label': np.where(all_nuclei['in_spot'], typed, ''),
                  'in_spot': all_nuclei['in_spot']}).to_csv(tmp_path / 'ready.csv', index=False)
    bench.main(['import-arm', '--case', str(case), '--arm-csv', str(tmp_path / 'ready.csv'), '--name', 'inspot_tool'])
    bench.main(['score', '--case', str(case), '--case-name', 'toy', '--sim', str(sim), '--condition', 'oracle'])
    scores = pd.read_csv(case / 'scores.csv').set_index('arm')
    assert scores.loc['inspot_tool', 'in_acc'] == pytest.approx(1.0)
    assert scores.loc['inspot_tool', 'gap_n'] == 0

    # a spot the engine filtered: its nuclei become gap nuclei in the arms and in the engine-check input
    drop = tmp_path / 'case_drop'
    shutil.copytree(case, drop, ignore=shutil.ignore_patterns('arms'))
    first_spot = inside['spot'].iloc[0]
    lost = set(inside.loc[inside['spot'] == first_spot, 'nucleus_id'])
    svc = ad.read_h5ad(drop / 'revise' / 'SVC.h5ad')
    svc[~svc.obs_names.isin(list(lost))].copy().write_h5ad(drop / 'revise' / 'SVC.h5ad')
    bench.main(['arms', '--case', str(drop), '--sim', str(sim), '--seg', str(seg), '--condition', 'oracle',
                '--reference', str(tmp_path / 'ref.h5ad'), '--broad-column', 'Level1', '--feature-sets', 'hand',
                '--random-seeds', '1', '--restarts', '1', '--epochs', '50', '--betas', '1', '--only', 'combo_hand'])
    arm = pd.read_csv(drop / 'arms' / 'combo_hand.csv', dtype={'nucleus_id': str}, keep_default_na=False)
    arm['in_spot'] = arm['in_spot'].astype(str).str.lower() == 'true'
    assert not arm.loc[arm['nucleus_id'].isin(lost), 'in_spot'].any()
    assert arm['in_spot'].sum() == len(inside) - len(lost)
    bench.main(['engine-check', '--case', str(drop), '--reference', str(tmp_path / 'ref.h5ad'), '--broad-column', 'Level1',
                '--in-arm', 'combo_hand', '--gap-arm', 'combo_hand', '--out', str(drop / 'route')])
    payload = ad.read_h5ad(drop / 'route' / 'input' / 'spatial.h5ad').uns['revise_out_of_spot_cells']
    assert lost <= set(map(str, payload['cell_id']))
    assert json.loads((drop / 'route' / 'engine_check.json').read_text())['n_engine_filtered'] == len(lost)


def test_training_free_gap_helpers():
    xy, labels, features = toy_tissue(3, n=2000)
    inside = np.arange(len(labels)) < 1000
    loglik = bench.centroid_loglik(features[~inside], features[inside], labels[inside], TYPES)
    pred = np.asarray(TYPES, dtype=object)[loglik.argmax(1)]
    assert (pred == labels[~inside]).mean() > 0.85
    vote = bench.knn_vote_logratio(features[~inside], features[inside], labels[inside], TYPES, k=15)
    assert (np.asarray(TYPES, dtype=object)[vote.argmax(1)] == labels[~inside]).mean() > 0.85
    props = np.tile([0.7, 0.2, 0.1], (20000, 1))
    drawn = bench.sample_labels(props, TYPES, seed=0)
    assert abs((drawn == 'A').mean() - 0.7) < 0.02 and abs((drawn == 'C').mean() - 0.1) < 0.02


def test_nearest_donor_copies_the_nearest_spot_profile():
    spot_xy = np.array([[0.0, 0.0], [100.0, 0.0]])
    names = np.array(['s0', 's1'])
    lookup = {('s0', 'A'): 0, ('s1', 'A'): 1, ('s1', 'B'): 2}
    profiles = np.array([[1.0, 0.0], [0.0, 1.0], [5.0, 5.0]])
    fallback = np.array([[9.0, 9.0], [8.0, 8.0]])
    xy = np.array([[30.0, 0.0], [30.0, 0.0], [70.0, 0.0]])
    kw = dict(in_spot=np.array([False] * 3), spots_of=np.array([''] * 3), spot_xy=spot_xy, spot_names=names,
              lookup=lookup, profiles=profiles, fallback=fallback, types=['A', 'B'])
    near, _ = bench.predict_expression(xy, np.array(['A', 'B', 'A']), mode='nearest_donor', **kw)
    assert np.allclose(near, [[1, 0], [5, 5], [0, 1]])
    weighted, _ = bench.predict_expression(xy, np.array(['A', 'B', 'A']), **kw)
    assert 0 < weighted[0, 1] < weighted[0, 0]


def test_decision_table_normalised_gain():
    rows = []
    for arm, acc, f1, gap in (('random_s0', 0.7, 0.4, 0.3), ('random_s1', 0.7, 0.4, 0.3), ('oracle', 0.9, 0.8, 0.6),
                              ('hedest_hand', 0.8, 0.6, 0.4), ('hedest_hand_shuf', 0.7, 0.4, 0.3)):
        rows.append(dict(case='c', condition='oracle', arm=arm, in_acc=acc, in_macro_f1=f1, gap_acc=gap,
                         gap_macro_f1=gap, in_rare_recall=0.2, gap_rare_recall=0.1, cell_recall=1, nhood_r=0.9,
                         local_entropy_gap=0.1, window_jsd=0.2, composition_l1=0.3))
    table, summary = bench.decision_table(pd.DataFrame(rows))
    row = table.set_index('arm').loc['hedest_hand']
    assert row['in_acc_gain_norm'] == pytest.approx(0.5)
    assert row['gap_macro_f1_delta'] == pytest.approx(0.1)
    assert row['shuffled_in_f1_delta'] == pytest.approx(0.0)
    assert summary.iloc[0]['arm'] == 'oracle'


def test_import_external_scores_like_an_arm(tmp_path):
    sim = tmp_path / 'sim'
    sim.mkdir()
    truth = pd.DataFrame({'cell_id': ['a', 'b', 'c'], 'x': [0.0, 50.0, 200.0], 'y': [0.0, 0.0, 0.0],
                          'label': ['A', 'B', 'A'], 'spot': ['S1', '', ''], 'in_spot': [True, False, False]})
    truth.to_csv(sim / 'truth_cells.csv', index=False)
    typed = pd.DataFrame({'nucleus_id': ['n1', 'n2', 'n3'], 'x': [1.0, 51.0, 500.0], 'y': [0.0, 1.0, 0.0],
                          'in_spot': [True, False, False], 'spot': ['S1', '', ''], 'label': ['A', 'A', '']})
    typed.to_csv(tmp_path / 'typed.csv', index=False)
    case = tmp_path / 'case'
    bench.main(['import-external', '--typed', str(tmp_path / 'typed.csv'), '--sim', str(sim), '--name', 'tool',
                '--out', str(case)])
    bench.main(['score', '--case', str(case), '--case-name', 'x', '--sim', str(sim), '--condition', 'external'])
    row = pd.read_csv(case / 'scores.csv').iloc[0]
    assert row['in_acc'] == 1.0 and row['gap_acc'] == 0.0 and row['n_labelled'] == 2



def test_engine_label_spelling_is_canonicalised():
    labels = bench.canonical_labels(['Mono_Macro', 'T', '', 'Vascular_EC', 'New type'],
                                    ['Mono/Macro', 'T', 'Vascular EC'])
    assert list(labels) == ['Mono/Macro', 'T', '', 'Vascular EC', 'New type']


def test_robust_conditions_shift_keeps_truth_match_and_degrade_keeps_grid(tmp_path):
    assert bench.seg_variant('seg') == (None, 0.0)
    assert bench.seg_variant('seg_d4.6') == (4.6, 0.0)
    assert bench.seg_variant('seg_shift10') == (None, 10.0)
    assert bench.seg_dir_for(tmp_path, 'S', 'seg_d2') == tmp_path / 'seg' / 'S_d2'
    assert bench.seg_dir_for(tmp_path, 'S', 'seg_shift5') == tmp_path / 'seg' / 'S'
    sim, seg = tmp_path / 'sim', tmp_path / 'seg'
    sim.mkdir(); seg.mkdir()
    rng = np.random.default_rng(0)
    xy = rng.uniform(0, 500, (200, 2))
    pd.DataFrame({'cell_id': [f'c{i}' for i in range(200)], 'x': xy[:, 0], 'y': xy[:, 1]}).to_csv(sim / 'truth_cells.csv', index=False)
    (sim / 'grid.json').write_text(json.dumps({'bounds': [0, 500, 0, 500]}))
    pd.DataFrame({'nucleus_id': [f'n{i}' for i in range(200)], 'x': xy[:, 0] + 1, 'y': xy[:, 1]}).to_csv(seg / 'nuclei.csv', index=False)
    base = bench.condition_nuclei('seg', sim, seg)
    moved = bench.condition_nuclei('seg_shift10', sim, seg)
    assert (base['truth_index'].to_numpy() == moved['truth_index'].to_numpy()).all()
    step = np.hypot(moved['x'] - base['x'], moved['y'] - base['y'])
    assert np.allclose(step, 10.0)
    image = (rng.uniform(0, 255, (64, 80, 3))).astype(np.uint8)
    low = bench.degrade_image(image, 0.5, 4.6)
    assert low.shape == image.shape and low.std() < image.std()
    assert bench.degrade_image(image, 0.5, 0.25) is image
