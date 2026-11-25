import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import ga_fit_pilot as fp  # noqa: E402

FULL = ROOT / 'results/ga_pairing/20261026_reference_v2'


def simulate(seed=0, spots=300, genes=400, k=4, reads=800):
    rng = np.random.default_rng(seed)
    profiles = rng.dirichlet(np.full(genes, 0.3), size=k)
    weights = rng.dirichlet(np.full(k, 0.5), size=spots)
    counts = np.vstack([rng.multinomial(reads, w @ profiles) for w in weights])
    return counts, weights, profiles


def test_deviance_matches_definition():
    counts, weights, profiles = simulate()
    pseudobulk = profiles.mean(axis=0)
    out = fp.fit_scores(sparse.csr_matrix(counts), weights, profiles, pseudobulk)
    x, p = counts[0], fp.smooth(weights[0] @ profiles)
    nz = x > 0
    manual = 2 * np.sum(x[nz] * np.log(x[nz] / (x.sum() * p[nz])))
    assert out.deviance[0] == pytest.approx(manual, rel=1e-9)
    assert out.n_reads.eq(800).all()


def test_true_reference_explains_better_than_wrong_one():
    counts, weights, profiles = simulate()
    pseudobulk = profiles.mean(axis=0)
    right = fp.fit_scores(counts, weights, profiles, pseudobulk)
    wrong_profiles = profiles[:, np.random.default_rng(1).permutation(profiles.shape[1])]
    wrong = fp.fit_scores(counts, weights, wrong_profiles, wrong_profiles.mean(axis=0))
    assert right.fit_gain.median() > 0.3
    assert right.fit_gain.median() > wrong.fit_gain.median() + 0.2


def test_type_profiles_normalize_and_reject_missing_types():
    x = sparse.csr_matrix(np.array([[1, 0, 3], [2, 2, 0], [0, 5, 5]], dtype=float))
    profiles, pseudobulk = fp.type_profiles(x, ['a', 'b', 'a'], ['a', 'b'])
    assert np.allclose(profiles.sum(axis=1), 1)
    assert np.allclose(profiles[0], [1, 5, 8] / np.float64(14))
    assert np.allclose(pseudobulk, [3, 7, 8] / np.float64(18))
    with pytest.raises(ValueError):
        fp.type_profiles(x, ['a', 'b', 'a'], ['a', 'c'])


@pytest.mark.skipif(not (FULL / 'A/st_meta.csv').exists(), reason='local GA results not present')
def test_pilot_selection_is_fixed():
    sts, pairs = fp.pilot_pairs(FULL)
    assert len(sts) == 13
    assert len(pairs) == 392


@pytest.mark.skipif(not (FULL / 'A/st_meta.csv').exists(), reason='local GA results not present')
def test_heldout_selection_is_disjoint_from_pilot():
    pilot, _ = fp.pilot_pairs(FULL)
    heldout, pairs = fp.pilot_pairs(FULL, 'heldout')
    assert len(heldout) == 11 and not set(heldout) & set(pilot)
    assert len(pairs) == 451
