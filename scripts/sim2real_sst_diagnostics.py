#!/usr/bin/env python3
"""Why iStar and TESLA score low on the Sim2Real-ST spot route: read-only diagnostics of the finished runs.

Everything is computed from the staged inputs and the reconstructed.h5ad of scripts/sim2real_sst_baselines.py and
written to a new directory; no reconstruction is changed. PCC here is the per-gene Pearson correlation across truth
cells after normalize_total(1e4) on both sides, i.e. the PCC of compute_metric (its per-gene min-max does not change a
correlation); the `current` column must equal PCC_all_genes of the main table.

  diagnose     per case, for iStar and TESLA:
               mapping        the score with x/y transposed or flipped and a scan of shifted lookups (a correct
                              mapping peaks at zero shift and collapses when transposed);
               self-fit       does the method give back its own input? iStar: prediction summed over the disk of
                              patches upstream trains on, against the spot counts. TESLA: prediction at the spot centre
                              against that spot;
               lookup         iStar sampled at floor (scored), round (upstream get_locs convention) and 3x3 patches;
               resolution     PCC of the prediction with the truth averaged within r um, and PCC after summing
                              prediction and truth over square bins;
               ceiling        the truth averaged within r um against the single-cell truth: what a perfect predictor
                              of that resolution would score.
  tesla-sweep  upstream TESLA 1.2.4 imputation re-implemented with KD-trees (same colour coordinate, neighbour
               weights and distance threshold), checked against the real output at the archived parameters, then
               evaluated over the histology weight s, num_nbs and the superpixel step. Needs cv2 (tesla_venv).
  variant      mapping and self-fit of one reconstruction (pilot outputs); for the positive control also the
               per-gene score of the CTRL_ genes.
  trend        why the score barely moves with the spot size: for every method and spot size, the PCC of the
               cell-level prediction with (a) the truth, (b) the counts of the cell's own spot (Raw at cell level) and
               (c) what the truth has beyond its spot; and the agreement between the predictions a method makes from
               two different spot sizes.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sim2real_sst_baselines as sb  # noqa: E402

RADII_UM = (10, 20, 40, 80, 160)
BINS_UM = (13.7, 27.4, 54.7, 109.5, 219.0)


# ---------------------------------------------------------------- pure helpers (tested)
def dense(x):
    import numpy as np
    return np.asarray(x.toarray() if hasattr(x, 'toarray') else x, dtype=np.float64)


def normalize_total(x, target=1e4):
    """scanpy normalize_total on a dense matrix: rows scaled to `target`, all-zero rows left as they are."""
    import numpy as np
    total = x.sum(1, keepdims=True)
    return x / np.where(total == 0, 1, total) * target


def pearson_by_gene(a, b):
    import numpy as np
    a = a - a.mean(0)
    b = b - b.mean(0)
    with np.errstate(invalid='ignore', divide='ignore'):
        return (a * b).sum(0) / np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0))


def mean_pcc(a, b):
    import numpy as np
    return float(np.nanmean(pearson_by_gene(a, b)))


def box_sum(grid, offsets):
    """Sum of a (h, w, genes) grid over the given (row, col) offsets, edges replicated."""
    import numpy as np
    m = max(max(abs(a), abs(b)) for a, b in offsets)
    padded = np.pad(grid, ((m, m), (m, m), (0, 0)), mode='edge') if m else grid
    h, w = grid.shape[:2]
    out = np.zeros_like(grid)
    for a, b in offsets:
        out += padded[m + a:m + a + h, m + b:m + b + w]
    return out


def disk_offsets(radius):
    """Patch offsets of upstream iStar get_disk_mask(radius): a^2 + b^2 <= radius^2 on the ceil(radius) square."""
    import math
    r = math.ceil(radius)
    return [(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1) if a * a + b * b <= radius * radius]


def grid_at(grid, xy_px, mode='floor', shift=(0, 0), transpose=False, flip=(False, False)):
    """Rows of a (h, w, genes) patch grid at pixel positions (x = column, y = row); patch = 16 px."""
    import numpy as np
    h, w = grid.shape[:2]
    q = (xy_px if transpose else xy_px[:, ::-1]) / 16
    ij = (np.round(q) if mode == 'round' else np.floor(q)).astype(int) + np.asarray(shift)
    if flip[0]:
        ij[:, 0] = h - 1 - ij[:, 0]
    if flip[1]:
        ij[:, 1] = w - 1 - ij[:, 1]
    return grid[np.clip(ij[:, 0], 0, h - 1), np.clip(ij[:, 1], 0, w - 1)].astype(np.float64)


def scan_peak(table):
    """Largest entry of a {(dy, dx): value} scan: its offset, its value and the value at zero shift."""
    best = max(table, key=table.get)
    return dict(peak_dy=best[0], peak_dx=best[1], peak=table[best], zero=table[(0, 0)])


def bin_index(xy, size):
    import numpy as np
    k = np.floor((xy - xy.min(0)) / size).astype(np.int64)
    return np.unique(k[:, 0] * 1_000_000 + k[:, 1], return_inverse=True)[1]


def bin_sum(matrix, index):
    import numpy as np
    out = np.zeros((int(index.max()) + 1, matrix.shape[1]))
    np.add.at(out, index, matrix)
    return out


def neighbour_mean(xy, matrix, radius, include_self=True):
    """Mean of the rows of `matrix` over all cells within `radius` of each cell."""
    import numpy as np
    from scipy.spatial import cKDTree
    tree = cKDTree(xy)
    pairs = tree.sparse_distance_matrix(tree, radius, output_type='coo_matrix').tocsr()
    pairs.data[:] = 1.0
    pairs.setdiag(1.0 if include_self else 0.0)
    count = np.asarray(pairs.sum(1))
    return np.asarray(pairs @ matrix) / np.where(count == 0, 1, count), count.ravel()


def box_mean(integral, rows, cols, beta):
    """TESLA extract_color neighbourhood mean per channel: image[x-b:x+b+1, y-b:y+b+1] with b = round(beta / 2),
    clipped to the image; `integral` is cv2.integral of the image (h + 1, w + 1, channels)."""
    import numpy as np
    b = round(beta / 2)
    h, w = integral.shape[0] - 1, integral.shape[1] - 1
    x0, x1 = np.maximum(0, rows - b), np.minimum(h, rows + b + 1)
    y0, y1 = np.maximum(0, cols - b), np.minimum(w, cols + b + 1)
    total = integral[x1, y1] - integral[x0, y1] - integral[x1, y0] + integral[x0, y0]
    return total / ((x1 - x0) * (y1 - y0))[:, None]


def tesla_coordinates(integral, shape, spot_rows, spot_cols, res, s):
    """The (x, y, z) points of upstream tesla.imputation with the whole image as contour: superpixels every `res`
    pixels with the variance-weighted channel colour (RGB=True), spots with the plain mean (RGB=False), each
    z-scored on its own population and scaled by max(std(x), std(y)) * s."""
    import numpy as np
    xs, ys = np.arange(res, shape[0], res), np.arange(res, shape[1], res)
    sx, sy = np.repeat(xs, len(ys)), np.tile(ys, len(xs))
    channel = box_mean(integral, sx, sy, res)
    var = channel.var(0)
    colour = (channel * var).sum(1) / var.sum()
    z_scale = max(sx.std(), sy.std()) * s
    z = (colour - colour.mean()) / colour.std() * z_scale
    grey = box_mean(integral, spot_rows, spot_cols, res).mean(1)
    zk = (grey - grey.mean()) / grey.std() * z_scale
    return (np.column_stack([sx, sy, z]).astype(float), np.column_stack([spot_rows, spot_cols, zk]).astype(float),
            float(max(sx.std(), sy.std())))


def pair_quantile(a, b, q, tol=1e-6):
    """np.quantile(q) of all |a_i - b_j| distances without building the matrix: the two order statistics around
    (n - 1) * q come from bisection on KD-tree pair counts and are interpolated linearly, as numpy does."""
    import math
    import numpy as np
    from scipy.spatial import cKDTree
    ta, tb = cKDTree(a), cKDTree(b)
    top = float(np.linalg.norm(np.ptp(np.vstack([a, b]), axis=0)))

    def order_statistic(rank):                      # smallest r with at least rank + 1 pairs within r
        lo, hi = 0.0, min(1.0, top)
        while hi < top and ta.count_neighbors(tb, hi) < rank + 1:      # grow from small radii: few pairs to count
            lo, hi = hi, min(2 * hi, top)
        while hi - lo > tol:
            mid = (lo + hi) / 2
            if ta.count_neighbors(tb, mid) >= rank + 1:
                hi = mid
            else:
                lo = mid
        return hi

    position = (len(a) * len(b) - 1) * q
    below = math.floor(position)
    low = order_statistic(below)
    if position == below:
        return low
    return low + (position - below) * (order_statistic(below + 1) - low)


def tesla_impute(sudo, known, log_counts, num_nbs=10, k=2, threshold=None):
    """tesla.imputation's fill: the num_nbs nearest spots within `threshold`, weights 1 / ((d + 0.1) / (dmin + 0.1))^k,
    weighted mean of the log1p spot counts; a superpixel without a neighbour in range stays zero. Returns expm1."""
    import numpy as np
    from scipy.spatial import cKDTree
    n = min(num_nbs, len(known))
    dist, idx = cKDTree(known).query(sudo, k=n)
    dist, idx = dist.reshape(len(sudo), -1), idx.reshape(len(sudo), -1)
    keep = np.ones_like(dist, bool) if threshold is None else dist <= threshold
    ratio = (dist + 0.1) / (dist[:, :1] + 0.1)
    weight = np.where(keep, 1 / ratio ** k, 0.0)
    total = weight.sum(1, keepdims=True)
    weight = np.divide(weight, total, out=np.zeros_like(weight), where=total > 0)
    out = np.einsum('nk,nkg->ng', weight, log_counts[idx])
    xy_dist = np.linalg.norm(known[idx][:, :, :2] - sudo[:, None, :2], axis=2)
    return np.maximum(np.expm1(out), 0), float(np.median(xy_dist[keep])) if keep.any() else float('nan')


# ---------------------------------------------------------------- loading
def cell_pixels(truth_xy_um, reconstruction):
    return sb.to_image(truth_xy_um, reconstruction.uns['baseline_reconstruction']['image_transform'])


def load_case(root, part, spot, staged='staged'):
    import anndata as ad
    import numpy as np
    root = Path(root)
    truth = ad.read_h5ad(root / staged / part / 'selected_xenium_um.h5ad')
    spots = ad.read_h5ad(root / staged / part / f'spot_{spot}' / 'xenium_spot_um.h5ad')
    genes = list(truth.var_names)
    counts = dense(truth.X)
    return dict(truth=truth, spots=spots, genes=genes, T=counts, Tn=normalize_total(counts),
                xy=np.asarray(truth.obsm['spatial'], float), S=dense(spots[:, genes].X))


def istar_report(case, recon, spot_width_um):
    """Mapping, lookup and self-fit rows of one iStar reconstruction."""
    import numpy as np
    info = recon.uns['baseline_reconstruction']
    meta = info['image_transform']
    h, w = (int(v) for v in info['grid_shape'])
    grid = np.asarray(recon[:, case['genes']].X, dtype=np.float32).reshape(h, w, -1)
    cells = cell_pixels(case['xy'], recon)
    spot_px = sb.to_image(case['spots'].obsm['spatial'], meta)
    Tn = case['Tn']
    score = lambda pred: mean_pcc(normalize_total(pred), Tn)                       # noqa: E731
    scan = {(dy, dx): score(grid_at(grid, cells, shift=(dy, dx))) for dy in range(-3, 4) for dx in range(-3, 4)}
    three = box_sum(grid, [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)])
    patch_um = 16 * float(meta['target_mpp'])
    radius = round(spot_width_um / (2 * float(meta['target_mpp']))) / 16         # upstream: round(radius px) / 16
    offsets = disk_offsets(radius)
    disk = box_sum(grid, offsets)
    row = dict(current=scan[(0, 0)], transposed=score(grid_at(grid, cells, transpose=True)),
               flipped_rows=score(grid_at(grid, cells, flip=(True, False))),
               flipped_cols=score(grid_at(grid, cells, flip=(False, True))),
               scan_step_um=patch_um, **{f'scan_{k}': v for k, v in scan_peak(scan).items()},
               scan_one_step_mean=float(np.mean([scan[k] for k in ((0, 1), (0, -1), (1, 0), (-1, 0))])),
               lookup_round=score(grid_at(grid, cells, mode='round')), lookup_3x3_floor=score(grid_at(three, cells)),
               lookup_3x3_round=score(grid_at(three, cells, mode='round')),
               patch_um=patch_um, disk_patches=len(offsets),
               selffit_raw=mean_pcc(grid_at(disk, spot_px, mode='round'), case['S']),
               selffit_norm=mean_pcc(normalize_total(grid_at(disk, spot_px, mode='round')), normalize_total(case['S'])),
               selffit_raw_floor=mean_pcc(grid_at(disk, spot_px), case['S']),
               min=float(grid.min()), nan=int(np.isnan(grid).sum()), negative_fraction=float((grid < 0).mean()))
    return row, grid_at(grid, cells)


def tesla_report(case, recon):
    import numpy as np
    from scipy.spatial import cKDTree
    meta = recon.uns['baseline_reconstruction']['image_transform']
    pred = dense(recon[:, case['genes']].X)
    cells = cell_pixels(case['xy'], recon)
    spot_px = sb.to_image(case['spots'].obsm['spatial'], meta)
    points = np.asarray(recon.obsm['spatial_image'], float)
    tree = cKDTree(points)
    step = float(np.median(np.diff(np.unique(points[:, 0]))))
    Tn = case['Tn']
    score = lambda at: mean_pcc(normalize_total(pred[tree.query(at)[1]]), Tn)      # noqa: E731
    scan = {(dy, dx): score(cells + np.array([dx, dy]) * step) for dy in range(-3, 4) for dx in range(-3, 4)}
    index = tree.query(cells)[1]
    centre = pred[tree.query(spot_px)[1]]
    total = pred.sum(1)
    row = dict(current=scan[(0, 0)], transposed=mean_pcc(normalize_total(pred[cKDTree(points[:, ::-1]).query(cells)[1]]), Tn),
               scan_step_um=step * float(meta['target_mpp']), **{f'scan_{k}': v for k, v in scan_peak(scan).items()},
               scan_one_step_mean=float(np.mean([scan[k] for k in ((0, 1), (0, -1), (1, 0), (-1, 0))])),
               selffit_raw=mean_pcc(centre, case['S']), selffit_log=mean_pcc(np.log1p(centre), np.log1p(case['S'])),
               selffit_norm=mean_pcc(normalize_total(centre), normalize_total(case['S'])),
               zero_superpixels=float((total == 0).mean()), cells_on_zero_superpixel=float((total[index] == 0).mean()),
               min=float(pred.min()), nan=int(np.isnan(pred).sum()))
    return row, pred[index]


def resolution_rows(case, sampled, smooth):
    """PCC of each cell-sampled prediction with the truth averaged within r um, and after summing over square bins."""
    rows = []
    for radius, mean in smooth.items():
        rows.append(dict(kind='truth_within_um', scale_um=radius,
                         **{name: mean_pcc(normalize_total(pred), mean) for name, pred in sampled.items()}))
    for size in BINS_UM:
        index = bin_index(case['xy'], size)
        truth = bin_sum(case['T'], index)
        rows.append(dict(kind='bin_sum_normalised', scale_um=size, n_bins=int(index.max()) + 1,
                         **{name: mean_pcc(normalize_total(bin_sum(pred, index)), normalize_total(truth))
                            for name, pred in sampled.items()}))
        rows.append(dict(kind='bin_sum_raw', scale_um=size, n_bins=int(index.max()) + 1,
                         **{name: mean_pcc(bin_sum(pred, index), truth) for name, pred in sampled.items()}))
    return rows


# ---------------------------------------------------------------- commands
def diagnose(args):
    import anndata as ad
    import pandas as pd
    root, out = Path(args.root), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    provenance = json.loads((root / 'provenance.json').read_text())
    mapping, resolution, ceiling = [], [], []
    for part in args.parts:
        smooth = None
        for spot in args.spots:
            case = load_case(root, part, spot)
            if smooth is None:                      # the truth of a part does not depend on the spot size
                smooth = {}
                for radius in RADII_UM:
                    smooth[radius], count = neighbour_mean(case['xy'], case['Tn'], radius)
                    others, _ = neighbour_mean(case['xy'], case['Tn'], radius, include_self=False)
                    ceiling.append(dict(part=part, radius_um=radius, median_cells=float(pd.Series(count).median()),
                                        with_the_cell=mean_pcc(smooth[radius], case['Tn']),
                                        neighbours_only=mean_pcc(others, case['Tn'])))
            width = provenance['parts'][part]['spots'][str(spot)]['spot_width_microns']
            base = dict(part=part, spot_size=spot, spot_width_um=width, n_spots=int(case['spots'].n_obs))
            sampled = {}
            recon = ad.read_h5ad(sb.run_dir(root, part, spot, 'iStar') / 'reconstructed.h5ad')
            row, sampled['iStar'] = istar_report(case, recon, width)
            mapping.append(dict(base, method='iStar', **row))
            recon = ad.read_h5ad(sb.run_dir(root, part, spot, 'TESLA') / 'reconstructed.h5ad')
            row, sampled['TESLA'] = tesla_report(case, recon)
            mapping.append(dict(base, method='TESLA', **row))
            del recon
            raw = sb.raw_cell_prediction(case['spots'], case['truth'])
            if list(raw.obs_names) == list(case['truth'].obs_names):
                sampled['Raw'] = dense(raw[:, case['genes']].X)
            resolution += [dict(base, **r, cell_level=False) for r in resolution_rows(case, sampled, smooth)]
            resolution.append(dict(base, kind='cells', scale_um=0.0, cell_level=True,
                                   **{name: mean_pcc(normalize_total(pred), case['Tn']) for name, pred in sampled.items()}))
            print(part, spot, json.dumps({m['method']: round(m['current'], 4) for m in mapping[-2:]}), flush=True)
            pd.DataFrame(mapping).to_csv(out / 'mapping_selffit_lookup.csv', index=False)
            pd.DataFrame(resolution).to_csv(out / 'resolution.csv', index=False)
            pd.DataFrame(ceiling).to_csv(out / 'ceiling.csv', index=False)
    print('DIAGNOSE OK', out, flush=True)


def tesla_sweep(args):
    import anndata as ad
    import cv2
    import numpy as np
    import pandas as pd
    from scipy.spatial import cKDTree
    root, out = Path(args.root), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for part in args.parts:
        image = cv2.imread(str(root / 'staged' / part / 'he-raw.jpg'))
        integral = cv2.integral(image.astype(np.float64))
        meta = json.loads((root / 'staged' / part / 'image_transform.json').read_text())
        for spot in args.spots:
            case = load_case(root, part, spot)
            cells = sb.to_image(case['xy'], meta)
            spot_px = sb.to_image(case['spots'].obsm['spatial'], meta)
            srow, scol = np.round(spot_px[:, 1]).astype(int), np.round(spot_px[:, 0]).astype(int)   # archived wrapper
            log_counts = np.log1p(case['S'].astype(np.float32)).astype(np.float64)
            actual = ad.read_h5ad(sb.run_dir(root, part, spot, 'TESLA') / 'reconstructed.h5ad')
            actual_x = dense(actual[:, case['genes']].X)
            for res in args.res:
                for s in args.s:
                    sudo, known, _ = tesla_coordinates(integral, image.shape, srow, scol, res, s)
                    index = cKDTree(sudo[:, [1, 0]]).query(cells)[1]          # evaluate.sample_grid: nearest (y, x)
                    used, inverse = np.unique(index, return_inverse=True)
                    for nbs in args.neighbors:
                        threshold = pair_quantile(sudo, known, nbs / len(known))
                        pred, xy_px = tesla_impute(sudo[used], known, log_counts, nbs, threshold=threshold)
                        row = dict(part=part, spot_size=spot, res_px=res, superpixel_um=res * float(meta['target_mpp']), s=s,
                                   num_nbs=nbs, PCC=mean_pcc(normalize_total(pred[inverse]), case['Tn']),
                                   neighbour_xy_median_um=xy_px * float(meta['target_mpp']),
                                   empty_at_cells=float((pred[inverse].sum(1) == 0).mean()))
                        if res == 20 and s == 1 and nbs == 10:               # the archived parameters: must match the run
                            same = np.asarray(actual.obs[['x', 'y']].to_numpy(int) == sudo[:, :2].astype(int)).all()
                            row.update(grid_identical=bool(same), actual_PCC=mean_pcc(normalize_total(actual_x[index]), case['Tn']),
                                       agreement_per_gene=mean_pcc(pred, actual_x[used]),
                                       max_abs_difference=float(np.abs(pred - actual_x[used]).max()))
                        rows.append(row)
                        print(json.dumps(row), flush=True)
                        pd.DataFrame(rows).to_csv(out / 'tesla_parameter_sweep.csv', index=False)
    print('TESLA SWEEP OK', out, flush=True)


def variant(args):
    import anndata as ad
    root = Path(args.root)
    case = load_case(root, args.part, args.spot, args.staged)
    recon = ad.read_h5ad(args.reconstruction)
    width = json.loads((root / 'provenance.json').read_text())['parts'][args.part]['spots'][str(args.spot)]['spot_width_microns']
    if recon.uns['baseline_reconstruction']['method'] == 'iStar':
        row, sampled = istar_report(case, recon, width)
    else:
        row, sampled = tesla_report(case, recon)
    row.update(reconstruction=str(args.reconstruction), part=args.part, spot_size=args.spot)
    for radius in (20, 40, 80):
        row[f'vs_truth_within_{radius}um'] = mean_pcc(normalize_total(sampled), neighbour_mean(case['xy'], case['Tn'], radius)[0])
    control = [g for g in case['genes'] if g.startswith('CTRL_')]
    if control:                                    # positive control: genes whose share of a cell follows the H&E
        where = [case['genes'].index(g) for g in control]
        real = [j for j in range(len(case['genes'])) if j not in where]
        raw = dense(sb.raw_cell_prediction(case['spots'], case['truth'])[:, case['genes']].X)
        scored = pearson_by_gene(normalize_total(sampled), case['Tn'])
        raw_scored = pearson_by_gene(normalize_total(raw), case['Tn'])
        unnormalised = pearson_by_gene(sampled, case['T'])
        row['real_genes_PCC'] = float(scored[real].mean())
        row['real_genes_PCC_Raw'] = float(raw_scored[real].mean())
        for g, j in zip(control, where):
            row[g] = float(scored[j])
            row[g + '_unnormalised'] = float(unnormalised[j])
            row[g + '_Raw'] = float(raw_scored[j])
    print('VARIANT', json.dumps(row), flush=True)
    if args.out:
        Path(args.out).write_text(json.dumps(row, indent=2))


def trend_rows(truth_norm, predictions):
    """predictions: {method: {spot size: cells x genes, total-normalised}} with a 'Raw' entry (the counts of the cell's
    own spot). Returns the per method x spot size rows and the per method x pair-of-sizes agreement rows."""
    by_size, agreement = [], []
    for method, sizes in predictions.items():
        for spot, pred in sizes.items():
            own = predictions['Raw'][spot]
            by_size.append(dict(method=method, spot_size=spot, with_truth=mean_pcc(pred, truth_norm),
                                with_own_spot=mean_pcc(pred, own),
                                with_truth_beyond_own_spot=mean_pcc(pred, truth_norm - own)))
        ordered = sorted(sizes)
        for i, a in enumerate(ordered):
            for b in ordered[i + 1:]:
                agreement.append(dict(method=method, spot_a=a, spot_b=b, agreement=mean_pcc(sizes[a], sizes[b])))
    return by_size, agreement


def trend(args):
    import anndata as ad
    import pandas as pd
    root, out = Path(args.root), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sizes, pairs = [], []
    for part in args.parts:
        predictions = {m: {} for m in ('Raw', 'iStar', 'TESLA')}
        truth_norm = None
        for spot in args.spots:
            case = load_case(root, part, spot)
            truth_norm = case['Tn']
            raw = sb.raw_cell_prediction(case['spots'], case['truth'])
            if list(raw.obs_names) != list(case['truth'].obs_names):
                raise ValueError('a truth cell has no spot')
            predictions['Raw'][spot] = normalize_total(dense(raw[:, case['genes']].X))
            for method in ('iStar', 'TESLA'):
                sampled = ad.read_h5ad(sb.run_dir(root, part, spot, method) / 'metrics' / 'grid_sampled_prediction.h5ad')
                if list(sampled.obs_names) != list(case['truth'].obs_names):
                    raise ValueError('sampled prediction is not in truth order')
                predictions[method][spot] = normalize_total(dense(sampled[:, case['genes']].X))
        by_size, agreement = trend_rows(truth_norm, predictions)
        sizes += [dict(part=part, **r) for r in by_size]
        pairs += [dict(part=part, **r) for r in agreement]
        print(part, json.dumps([{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()} for r in by_size]), flush=True)
        pd.DataFrame(sizes).to_csv(out / 'trend_by_spot_size.csv', index=False)
        pd.DataFrame(pairs).to_csv(out / 'trend_agreement_between_spot_sizes.csv', index=False)
    print('TREND OK', out, flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ('diagnose', 'tesla-sweep', 'trend'):
        p = sub.add_parser(name)
        p.add_argument('--root', default=str(sb.ROOT))
        p.add_argument('--out', required=True)
        p.add_argument('--parts', nargs='+', default=list(sb.PARTS))
        p.add_argument('--spots', nargs='+', type=int, default=list(sb.SPOTS))
        if name == 'tesla-sweep':
            p.add_argument('--s', nargs='+', type=float, default=[1, 0.3, 0.1, 0.03, 0.01, 0])
            p.add_argument('--neighbors', nargs='+', type=int, default=[10, 4, 2, 1])
            p.add_argument('--res', nargs='+', type=int, default=[20, 10], help='superpixel step in 0.5 um pixels')
    p = sub.add_parser('variant')
    p.add_argument('--root', default=str(sb.ROOT))
    p.add_argument('--part', required=True)
    p.add_argument('--spot', type=int, required=True)
    p.add_argument('--reconstruction', required=True)
    p.add_argument('--staged', default='staged', help="'staged_control' for the positive control")
    p.add_argument('--out')
    args = parser.parse_args(argv)
    return {'diagnose': diagnose, 'tesla-sweep': tesla_sweep, 'variant': variant, 'trend': trend}[args.command](args)


if __name__ == '__main__':
    raise SystemExit(main())
