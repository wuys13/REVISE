"""istar_impute_fast: the middle state, scaled afterwards, equals upstream's scale-each-state-then-numpy-median."""
import numpy as np


def upstream(ys, lo, hi):
    out = []
    for y in ys:
        y = y.copy()
        y *= hi - lo
        y += lo
        out.append(y)
    return np.median(out, 0)


def fast(ys, lo, hi):
    y = np.sort(np.stack(ys), axis=0)[len(ys) // 2].copy()        # torch.median(dim=0) for an odd count
    y *= hi - lo
    y += lo
    return y


def test_median_then_scale_is_bit_identical():
    rng = np.random.default_rng(0)
    for trial in range(200):
        n_genes = 100
        lo = (rng.random(n_genes) * rng.choice([1e-6, 1e-3, 1, 50])).astype(np.float32)
        hi = lo + (rng.random(n_genes) * rng.choice([1e-6, 1e-3, 1, 1e3])).astype(np.float32)
        hi[:3] = lo[:3]                                           # constant genes: max == min
        ys = [rng.normal(0.2, rng.choice([1e-7, 1e-3, 0.5]), (50, 40, n_genes)).astype(np.float32) for _ in range(5)]
        ys[1][::7] = ys[0][::7]                                   # ties between states
        a, b = upstream(ys, lo, hi), fast(ys, lo, hi)
        assert a.dtype == b.dtype == np.float32
        assert np.array_equal(a, b), trial
