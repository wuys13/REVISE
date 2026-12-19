import numpy as np
import pytest
from scipy import sparse

from revise.application import ist_soft as S


def population(rng, states, cells, genes=60, depth=200, signal=True):
    """Counts of cells drawn from a few states; with signal=False every state has the same profile."""
    base = rng.gamma(2.0, 1.0, size=genes)
    profiles = np.stack([base * (rng.gamma(4.0, 0.25, size=genes) if signal else 1.0) for _ in range(states)])
    profiles /= profiles.sum(axis=1, keepdims=True)
    state = rng.integers(states, size=cells)
    return np.stack([rng.multinomial(depth, profiles[s]) for s in state]).astype(np.float32), state, profiles


def test_rows_are_independent_of_blocking():
    rng = np.random.default_rng(0)
    query, _, _ = population(rng, 3, 40)
    donors, _, _ = population(rng, 3, 25)
    full = sparse.csr_matrix(rng.poisson(1.0, size=(25, 7)).astype(np.float32))
    whole, stats = S.soft_map(query, donors, [full], temperature=2.0)
    blocked, _ = S.soft_map(query, donors, [full], temperature=2.0, block_entries=25 * 3)
    # float32 coefficients times an evidence scale of 4 x 200 counts: agreement to about 1e-4
    np.testing.assert_allclose(whole[0], blocked[0], rtol=5e-4, atol=1e-5)
    assert stats["effective_donors"].shape == (40,) and np.all(stats["effective_donors"] >= 1 - 1e-4)
    assert stats["donor_usage"].sum() == pytest.approx(40, rel=1e-4)


def test_temperature_limits_are_nearest_donor_and_prior_mean():
    rng = np.random.default_rng(1)
    query, _, _ = population(rng, 3, 12)
    donors, _, _ = population(rng, 3, 9)
    identity = np.eye(9, dtype=np.float32)
    sharp, stats = S.soft_map(query, donors, [identity], temperature=1e-6)
    root = lambda x: np.sqrt(x / x.sum(axis=1, keepdims=True))
    nearest = (root(query) @ root(donors).T).argmax(axis=1)
    assert np.array_equal(sharp[0].argmax(axis=1), nearest)
    np.testing.assert_allclose(stats["effective_donors"], 1.0, atol=1e-3)
    flat, stats = S.soft_map(query, donors, [identity], temperature=np.inf)
    np.testing.assert_allclose(flat[0], 1 / 9, rtol=1e-5)
    np.testing.assert_allclose(stats["effective_donors"], 9.0, rtol=1e-4)
    table = np.log(np.array([[0.5] + [0.5 / 8] * 8, [1 / 9] * 9], dtype=np.float32))
    prior, _ = S.soft_map(query, donors, [identity], temperature=np.inf, prior_table=table,
                          prior_rows=np.array([0] * 6 + [1] * 6))
    np.testing.assert_allclose(prior[0][:6, 0], 0.5, rtol=1e-5)
    np.testing.assert_allclose(prior[0][6:], 1 / 9, rtol=1e-5)


def test_cell_without_panel_counts_gets_the_prior():
    rng = np.random.default_rng(2)
    query, _, _ = population(rng, 2, 5)
    query[0] = 0
    donors, _, _ = population(rng, 2, 4)
    out, _ = S.soft_map(query, donors, [np.eye(4, dtype=np.float32)], temperature=1.0)
    np.testing.assert_allclose(out[0][0], 0.25, rtol=1e-6)


def test_depth_modes():
    rng = np.random.default_rng(3)
    query, _, _ = population(rng, 3, 10, depth=50)
    deep = query * 10
    donors, _, _ = population(rng, 3, 30)
    kwargs = dict(projections=[np.eye(30, dtype=np.float32)], temperature=4.0)
    shallow_stats = S.soft_map(query, donors, depth="query", **kwargs)[1]
    deep_stats = S.soft_map(deep, donors, depth="query", **kwargs)[1]
    assert np.all(deep_stats["effective_donors"] < shallow_stats["effective_donors"])
    same = S.soft_map(deep, donors, depth="none", **kwargs)[1]
    np.testing.assert_allclose(same["effective_donors"], S.soft_map(query, donors, depth="none", **kwargs)[1]["effective_donors"],
                               rtol=1e-4)
    with pytest.raises(ValueError):
        S.soft_map(query, donors, depth="other", **kwargs)


def test_type_neighbours_and_smoothing():
    coordinates = np.array([[0, 0], [1, 0], [2, 0], [50, 0]], dtype=float)
    graph = S.type_neighbours(coordinates, 2, radius=5)
    assert graph[3].nnz == 0 and graph[0].nnz == 2
    np.testing.assert_allclose(np.asarray(graph.sum(axis=1)).ravel(), [1, 1, 1, 0])
    counts = np.array([[4.0], [0.0], [2.0], [9.0]], dtype=np.float32)
    out = S.smooth(counts, graph, 0.5)
    np.testing.assert_allclose(out.ravel(), [0.5 * 4 + 0.5 * 1, 0.5 * 0 + 0.5 * 3, 0.5 * 2 + 0.5 * 2, 9.0])
    assert np.array_equal(S.smooth(counts, graph, 0.0), counts)


def test_gene_factors_match_type_means():
    query = np.array([[2.0, 2.0, 0.0], [2.0, 2.0, 0.0]], dtype=np.float32)
    donors = np.array([[1.0, 3.0, 4.0]], dtype=np.float32)
    factors = S.gene_factors(query, donors)
    np.testing.assert_allclose(factors[:2], [0.5 / 0.125, 0.5 / 0.375], rtol=1e-6)
    assert factors[2] == 1.0


def test_calibration_keeps_structure_that_the_panel_verifies():
    rng = np.random.default_rng(4)
    query, state, profiles = population(rng, 4, 600, genes=80, depth=300)
    donors = np.stack([rng.multinomial(2000, profiles[s]) for s in rng.integers(4, size=400)]).astype(np.float32)
    result = S.calibrate_temperature(query, query, donors, seed=0)
    assert result["calibrated"]
    chosen = result["curve"][result["index"]]
    assert chosen["effective_donors"] < 0.6 * 400 and chosen["correlation"] > 0.1
    slopes = [c["slope"] for c in result["curve"]]
    assert slopes[0] < 1.0 <= chosen["slope"]


def test_calibration_flattens_structure_that_the_panel_cannot_verify():
    rng = np.random.default_rng(5)
    query, _, profiles = population(rng, 4, 600, genes=80, depth=300, signal=False)
    # The reference has four states, the tissue only their common mean: nothing to verify.
    _, _, varied = population(rng, 4, 4, genes=80)
    donors = np.stack([rng.multinomial(2000, varied[s]) for s in rng.integers(4, size=400)]).astype(np.float32)
    result = S.calibrate_temperature(query, query, donors, seed=0)
    chosen = result["curve"][result["index"]]
    assert chosen["effective_donors"] > 0.8 * 400
    assert abs(chosen["correlation"]) < 0.1


def test_expected_counts_keep_depth_and_gene_totals():
    own = np.array([[4.0, 0.0, 6.0], [1.0, 3.0, 0.0]])
    mapped = np.array([[1.0, 1.0, 2.0], [2.0, 2.0, 0.0]])
    expected = S.expected_counts(own, mapped)
    np.testing.assert_allclose(expected.sum(axis=0), own.sum(axis=0))
    unscaled = own.sum(axis=1, keepdims=True) * mapped / mapped.sum(axis=1, keepdims=True)
    np.testing.assert_allclose(expected, unscaled * (own.sum(axis=0) / unscaled.sum(axis=0)))
    np.testing.assert_allclose(S.depth_shares(own, mapped), unscaled)
    factor = np.array([2.0, 1.0, 0.5])
    np.testing.assert_allclose(S.expected_counts(own, mapped, factor), unscaled * factor)
    np.testing.assert_allclose(S.efficiency(np.array([4.0, 0.0, 3.0]), np.array([2.0, 5.0, 0.0])), [2.0, 0.0, 1.0])


def test_shrinkage_limits_and_weights():
    own = np.array([[4.0, 0.0, 6.0], [1.0, 3.0, 0.0]])
    expected = np.array([[2.0, 1.0, 0.0], [2.0, 1.0, 3.0]])
    np.testing.assert_allclose(S.shrinkage(own, expected, np.inf), 1.0)
    np.testing.assert_allclose(S.shrinkage(own, expected, 0.0), [[2.0, 0.0, 1.0], [0.5, 3.0, 0.0]])
    mixed = S.shrinkage(own, expected, np.array([2.0, np.inf, 1.0]))
    np.testing.assert_allclose(mixed, [[6.0 / 4.0, 1.0, 7.0], [3.0 / 4.0, 1.0, 1.0 / 4.0]])
    # posterior mean = weight * own + (1 - weight) * expected with weight e / (e + k)
    np.testing.assert_allclose(expected[:, 0] * mixed[:, 0], 0.5 * own[:, 0] + 0.5 * expected[:, 0])


def test_thin_splits_integer_counts_only():
    rng = np.random.default_rng(0)
    counts = rng.poisson(5.0, size=(30, 8)).astype(np.float32)
    first, second = S.thin(counts, rng)
    np.testing.assert_array_equal(first + second, counts)
    assert 0.4 < first.sum() / counts.sum() < 0.6
    assert S.thin(counts + 0.5, rng) is None


def test_strength_follows_what_the_held_out_molecules_support():
    rng = np.random.default_rng(1)
    cells, genes = 4000, 6
    mean = np.tile(rng.uniform(2.0, 6.0, size=genes), (cells, 1))
    # genes 0-2: every cell has exactly the expected rate; genes 3-5: the rate varies between cells (shape 2)
    rate = mean.copy()
    rate[:, 3:] *= rng.gamma(2.0, 0.5, size=(cells, 3))
    counts = rng.poisson(rate).astype(np.float32)
    first, second = S.thin(counts, rng)
    result = S.calibrate_strength(first, second, mean / 2.0)
    assert result["per_gene"] and result["cells"] == cells
    assert (result["strength"][:3] >= 64).all()
    assert (result["strength"][3:] >= 1).all() and (result["strength"][3:] <= 4).all()
    few = S.calibrate_strength(first[:400], second[:400], mean[:400] / 2.0)
    assert not few["per_gene"] and len(set(few["strength"])) == 1
    pooled = S.calibrate_strength(first, second, mean / 2.0, mode="pooled")
    assert not pooled["per_gene"] and len(set(pooled["strength"])) == 1
    assert result["held_out_gene"] > result["held_out_pooled"]


def test_strength_pools_when_genes_do_not_differ():
    rng = np.random.default_rng(2)
    cells, genes = 3000, 8
    mean = np.tile(rng.uniform(2.0, 6.0, size=genes), (cells, 1))
    counts = rng.poisson(mean * rng.gamma(4.0, 0.25, size=(cells, genes))).astype(np.float32)
    first, second = S.thin(counts, rng)
    auto = S.calibrate_strength(first, second, mean / 2.0)
    forced = S.calibrate_strength(first, second, mean / 2.0, mode="gene")
    assert forced["per_gene"]
    assert auto["per_gene"] == (auto["held_out_gene"] > auto["held_out_pooled"])
    with pytest.raises(ValueError):
        S.calibrate_strength(first, second, mean / 2.0, mode="type")
