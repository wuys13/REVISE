"""Diagnostics of the Sim2Real-ST sST baselines: pure helpers against brute-force ports of the upstream arithmetic."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import sim2real_sst_diagnostics as dg  # noqa: E402


def integral_image(image):
    out = np.zeros((image.shape[0] + 1, image.shape[1] + 1, image.shape[2]))
    out[1:, 1:] = image.astype(float).cumsum(0).cumsum(1)
    return out


def upstream_extract_color(x_pixel, y_pixel, image, beta, RGB):
    """TESLA 1.2.4 extract_color, loop for loop."""
    beta_half = round(beta / 2)
    g = []
    for i in range(len(x_pixel)):
        max_x, max_y = image.shape[0], image.shape[1]
        nbs = image[max(0, x_pixel[i] - beta_half):min(max_x, x_pixel[i] + beta_half + 1),
                    max(0, y_pixel[i] - beta_half):min(max_y, y_pixel[i] + beta_half + 1)]
        g.append(np.mean(np.mean(nbs, axis=0), axis=0) if RGB else np.mean(nbs))
    if not RGB:
        return np.array(g)
    c0, c1, c2 = (np.array([v[j] for v in g]) for j in range(3))
    return (c0 * np.var(c0) + c1 * np.var(c1) + c2 * np.var(c2)) / (np.var(c0) + np.var(c1) + np.var(c2))


def upstream_fill(sudo, known, log_counts, num_nbs, k=2):
    """TESLA 1.2.4 imputation: full distance matrix, quantile threshold, weighted neighbours."""
    dis = np.array([[math.sqrt(((a - b) ** 2).sum()) for b in known] for a in sudo])
    threshold = np.quantile(dis, num_nbs / len(known))
    out = np.zeros((len(sudo), log_counts.shape[1]))
    for i in range(len(sudo)):
        order = np.argsort(dis[i], kind='stable')[:num_nbs]
        order = order[dis[i][order] <= threshold]
        if len(order):
            d = (dis[i][order] + 0.1) / np.min(dis[i][order] + 0.1)
            weights = (1 / d ** k) / (1 / d ** k).sum()
            out[i] = weights @ log_counts[order]
    return np.maximum(np.expm1(out), 0), threshold


def test_normalize_total_and_pearson():
    x = np.array([[1., 3.], [0., 0.], [2., 2.]])
    assert np.allclose(dg.normalize_total(x), [[2500, 7500], [0, 0], [5000, 5000]])
    rng = np.random.default_rng(0)
    a, b = rng.normal(size=(200, 5)), rng.normal(size=(200, 5))
    expected = [np.corrcoef(a[:, j], b[:, j])[0, 1] for j in range(5)]
    assert np.allclose(dg.pearson_by_gene(a, b), expected)
    assert np.isnan(dg.pearson_by_gene(a, np.zeros_like(a))).all() and dg.mean_pcc(a, a) == pytest.approx(1)


def test_disk_offsets_are_the_upstream_istar_disk():
    # round(spot width / (2 * 0.5 um)) / 16 for the 13.7, 27.4 and 54.7 um pseudo-spots
    assert [len(dg.disk_offsets(r / 16)) for r in (14, 27, 55)] == [1, 9, 37]
    for radius in (0.875, 1.6875, 3.4375):          # upstream get_disk_mask
        c = math.ceil(radius)
        grid = np.stack(np.meshgrid(np.arange(-c, c + 1), np.arange(-c, c + 1), indexing='ij'), -1)
        assert int(((grid ** 2).sum(-1) <= radius ** 2).sum()) == len(dg.disk_offsets(radius))


def test_box_sum_and_grid_lookup_conventions():
    rng = np.random.default_rng(1)
    grid = rng.random((7, 9, 3)).astype(np.float32)
    offsets = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]
    summed = dg.box_sum(grid, offsets)
    assert summed[3, 4] == pytest.approx(grid[2:5, 3:6].sum((0, 1)))
    assert np.allclose(dg.box_sum(grid, [(0, 0)]), grid)
    xy = np.array([[40.0, 20.0], [47.9, 24.1], [48.1, 8.0]])        # x = column, y = row
    assert np.allclose(dg.grid_at(grid, xy), grid[[1, 1, 0], [2, 2, 3]])
    assert np.allclose(dg.grid_at(grid, xy, mode='round'), grid[[1, 2, 0], [2, 3, 3]])
    assert np.allclose(dg.grid_at(grid, xy, transpose=True), grid[[2, 2, 3], [1, 1, 0]])
    assert np.allclose(dg.grid_at(grid, xy, flip=(True, False)), grid[[5, 5, 6], [2, 2, 3]])
    assert np.allclose(dg.grid_at(grid, xy, shift=(1, -1)), grid[[2, 2, 1], [1, 1, 2]])


def test_shift_scan_finds_a_displaced_grid():
    rng = np.random.default_rng(2)
    truth_grid = rng.random((30, 30, 6))
    cells = rng.uniform(80, 400, size=(3000, 2))
    truth = dg.grid_at(truth_grid, cells)
    displaced = np.roll(truth_grid, shift=(2, -1), axis=(0, 1))     # the prediction sits two rows down, one column left
    scan = {(dy, dx): dg.mean_pcc(dg.grid_at(displaced, cells, shift=(dy, dx)), truth)
            for dy in range(-3, 4) for dx in range(-3, 4)}
    peak = dg.scan_peak(scan)
    assert (peak['peak_dy'], peak['peak_dx']) == (2, -1) and peak['peak'] == pytest.approx(1) and peak['zero'] < 0.2


def test_bins_and_neighbour_means_match_brute_force():
    rng = np.random.default_rng(3)
    xy = rng.uniform(0, 100, size=(300, 2))
    m = rng.random((300, 4))
    index = dg.bin_index(xy, 25.0)
    cell = np.floor((xy - xy.min(0)) / 25.0).astype(int)
    summed = dg.bin_sum(m, index)
    assert summed.sum() == pytest.approx(m.sum()) and len(summed) == len({tuple(c) for c in cell})
    same = (cell == cell[0]).all(1)
    assert np.allclose(summed[index[0]], m[same].sum(0))
    dist = np.linalg.norm(xy[:, None] - xy[None], axis=2)
    with_self, count = dg.neighbour_mean(xy, m, 12.0)
    assert np.allclose(with_self, np.array([m[dist[i] <= 12].mean(0) for i in range(300)]))
    assert np.array_equal(count, (dist <= 12).sum(1))
    others, _ = dg.neighbour_mean(xy, m, 12.0, include_self=False)
    near = (dist <= 12) & ~np.eye(300, dtype=bool)
    expected = np.array([m[near[i]].mean(0) if near[i].any() else np.zeros(4) for i in range(300)])
    assert np.allclose(others, expected)


def test_tesla_colour_coordinates_are_the_upstream_ones():
    rng = np.random.default_rng(4)
    image = rng.integers(0, 256, size=(90, 130, 3)).astype(np.uint8)
    rows, cols = rng.integers(0, 90, 40), rng.integers(0, 130, 40)
    for beta in (10, 20, 7):
        mean = dg.box_mean(integral_image(image), rows, cols, beta)
        assert np.allclose(mean.mean(1), upstream_extract_color(rows, cols, image, beta, RGB=False))
    res, s = 10, 0.3
    sudo, known, extent = dg.tesla_coordinates(integral_image(image), image.shape, rows, cols, res, s)
    x = np.repeat(np.arange(res, 90, res), len(np.arange(res, 130, res)))
    y = np.tile(np.arange(res, 130, res), len(np.arange(res, 90, res)))
    assert np.array_equal(sudo[:, 0], x) and np.array_equal(sudo[:, 1], y)
    colour = upstream_extract_color(x, y, image, res, RGB=True)
    z_scale = max(np.std(x), np.std(y)) * s
    assert extent == pytest.approx(max(np.std(x), np.std(y)))
    assert np.allclose(sudo[:, 2], (colour - colour.mean()) / colour.std() * z_scale)
    grey = upstream_extract_color(rows, cols, image, res, RGB=False)
    assert np.allclose(known[:, 2], (grey - grey.mean()) / grey.std() * z_scale)
    assert np.allclose(dg.tesla_coordinates(integral_image(image), image.shape, rows, cols, res, 0)[0][:, 2], 0)


@pytest.mark.parametrize('num_nbs', [10, 2, 1])
def test_tesla_fill_matches_the_upstream_loop_with_its_distance_threshold(num_nbs):
    rng = np.random.default_rng(5)
    sudo = np.column_stack([rng.uniform(0, 300, (400, 2)), rng.normal(0, 80, 400)])
    known = np.column_stack([rng.uniform(40, 260, (60, 2)), rng.normal(0, 80, 60)])
    log_counts = np.log1p(rng.poisson(3, size=(60, 8)).astype(float))
    expected, threshold = upstream_fill(sudo, known, log_counts, num_nbs)
    found = dg.pair_quantile(sudo, known, num_nbs / len(known), tol=1e-9)
    assert found == pytest.approx(threshold, abs=1e-6)
    got, _ = dg.tesla_impute(sudo, known, log_counts, num_nbs, threshold=found)
    assert np.allclose(got, expected)
    got, _ = dg.tesla_impute(sudo, known, log_counts, num_nbs, threshold=threshold)
    assert np.allclose(got, expected)
    assert (expected.sum(1) == 0).any()                 # the threshold leaves isolated superpixels empty
    free, _ = dg.tesla_impute(sudo, known, log_counts, num_nbs)
    assert (free.sum(1) > 0).all()


def test_trend_rows_separate_a_method_that_keeps_its_spot_from_one_that_smooths():
    rng = np.random.default_rng(6)
    truth = rng.gamma(2.0, 1.0, size=(4000, 12))
    smooth = np.tile(truth.mean(0), (4000, 1)) + rng.normal(0, 0.01, size=truth.shape)      # ignores the spots

    def spot_mean(cells_per_spot):
        groups = np.arange(4000) // cells_per_spot
        sums = np.zeros((groups.max() + 1, 12))
        np.add.at(sums, groups, truth)
        return (sums / np.bincount(groups)[:, None])[groups]

    predictions = dict(Raw={50: spot_mean(2), 200: spot_mean(16)}, Smooth={50: smooth, 200: smooth + 0.0})
    by_size, agreement = dg.trend_rows(truth, predictions)
    table = {(r['method'], r['spot_size']): r for r in by_size}
    assert table[('Raw', 50)]['with_truth'] > table[('Raw', 200)]['with_truth'] + 0.3      # smaller spots: easier
    assert table[('Raw', 50)]['with_own_spot'] == pytest.approx(1)
    assert abs(table[('Smooth', 50)]['with_truth'] - table[('Smooth', 200)]['with_truth']) < 1e-9
    assert abs(table[('Smooth', 50)]['with_own_spot']) < 0.1
    pair = {r['method']: r['agreement'] for r in agreement}
    assert pair['Smooth'] == pytest.approx(1) and pair['Raw'] < 0.6
