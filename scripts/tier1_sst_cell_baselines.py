#!/usr/bin/env python3
"""sST cell-level scores for the image baselines (TESLA, iStar) and Spotiphy (user decisions 2026-12-13).

At cell level the image baselines had no units and no labels and were n/a on every label metric; Spotiphy delivers
single nuclei with its own Spotiphy_type but was scored without it (no --label-col) and, because its output carries
obs['spot_name'], as if its nuclei sat on the spot centre (every spatial metric n/a). This track fixes both without
touching the cell-level root (tier1_protocol_rescore_20261209):

  * TESLA / iStar are sampled at the REVISE virtual cells, at the coordinates the cell-level scoring of REVISE uses
    (positions.csv: one point per cell inside its 55 um spot), as Sim2Real-ST evaluate.sample_grid does: TESLA the
    nearest superpixel, iStar the 16 px patch that contains the point. Units, cell ids, spot_name and positions are
    REVISE's; the scorer gets the same --positions file.
  * Each method labels its own cells with its own native annotation, from one marker table per slice (the slice
    reference, revise_broad, top 10 Wilcoxon genes per type, each gene kept for the type where it scores highest):
      iStar: upstream pixannot.py (per-gene min-max over the tissue mask, mean per type, argmax; outside mask = NaN);
      TESLA: upstream TESLA.annotation() once per type (image + marker gene band, default parameters, seeds 100);
             a point takes the type whose target region contains it, the highest cluster marker mean c_m when several
             do, NaN when none does (the scorer leaves NaN-labelled cells out; coverage is reported).
  * Spotiphy: --label-col Spotiphy_type and a position sidecar of its own nucleus centres.
  * Raw-cell (user request 2026-12-14: every sST metric at single-cell level, Raw included): the REVISE virtual cells
    again (same cell ids, spot_name, positions.csv and REVISE's own Level1 per cell), each carrying the Raw profile of
    its parent spot unchanged. The virtual cells of one spot are therefore identical copies; what differs from REVISE
    is only the expression. Scored with the Raw scale of the slice into its own root (RAW_ROOT).
  * Gap fill (2026-12-14): 12 slices (8 E-MTAB-13530, 4 zenodo.4739739) got their images after the cell-level root
    was scored. Their TESLA / iStar / Spotiphy runs (GAPFILL_RUNS) are scored with `run --root GAPFILL_ROOT`; the
    command starts from the slice's cell-level REVISE command (same gene axis: --common-with is Raw and REVISE).

Expression: method values (count-like) are normalize_total-ed over every gene of the method, then kept on the genes
every --common-with matrix of the slice has (the scorer's gene axis is a subset of these), and scored with
--scale normalized; this equals scoring the full-gene count matrix with --scale counts.

  markers : marker table of one slice.
  run     : QZ driver: markers -> per method cells.h5ad -> core score, C4 (--c4-only) and the A1/B3-B5 cluster overlay
            on the connected protocol graph (REVISE's overlay resolution), all from the cell-level argv of the slice.
  tesla-annotate : runs inside the TESLA interpreter (called by run).
  compare / summarize : long table and ranks next to the cell-level Raw / type-mean / REVISE and the spot track.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tier1_protocol_rescore as rescore  # noqa: E402  (standard library only)

R = rescore.R
CELL = R / 'tier1_protocol_rescore_20261209'
SPOT = R / 'tier1_sst_spot_20261210'
ROOT = R / 'tier1_sst_cell_baselines_20261213'
TESLA_PYTHON = Path('/root/revise_envs/tesla_venv/bin/python')
IMAGE_METHODS = ('TESLA', 'iStar')
METHODS = IMAGE_METHODS + ('Spotiphy',)
RAW_CELL = 'Raw-cell'
RAW_ROOT = R / 'tier1_sst_cell_raw_20261214'
# 2026-12-14 gap fill: 12 sST slices (8 E-MTAB-13530, 4 zenodo.4739739) whose images arrived after the cell-level root
# was scored. Their TESLA / iStar / Spotiphy runs live in their own roots and are scored into GAPFILL_ROOT.
GAPFILL_ROOT = R / 'tier1_sst_cell_baselines_gapfill_20261214'
GAPFILL_RUNS = {'TESLA': R / 'tier1_sst_image_gapfill_20261214', 'iStar': R / 'tier1_sst_image_gapfill_20261214',
                'Spotiphy': R / 'tier1_sst_spotiphy_gapfill_20261214'}
REVISE_CELLS = IMAGE_METHODS + (RAW_CELL,)     # methods placed on the REVISE virtual cells, scored from REVISE's argv
LABEL_COL = dict({m: f'{m}_type' for m in METHODS}, **{RAW_CELL: 'REVISE_Level1'})
MARKERS_PER_TYPE = 10
MARKER_MIN_LOGFC = 0.5
MARKER_MAX_PADJ = 0.05
REFERENCE_CELLS_PER_TYPE = 2000
TESLA_SEED = 100
TESLA_TARGET_PIXELS = 1000                      # TESLA tutorial: resize_factor = 1000 / min(image height, width)
ISTAR_PATCH = 16
VALUES_PER_BAND = 150_000_000


def now():
    return rescore.now()


# ---------------------------------------------------------------- geometry
def to_image(xy, transform):
    """Delivered coordinates -> pixels of the method image (he-raw.jpg), as the baseline's prepare_image and
    Sim2Real-ST evaluate.sample_grid map them: (xy / mpp @ linear + shift - crop_origin) * resize_scale."""
    import numpy as np
    t = transform
    return ((np.asarray(xy, float)[:, :2] / float(t['xenium_mpp'])) @ np.asarray(t['linear'], float)
            + np.asarray(t['shift'], float) - np.asarray(t['crop_origin'], float)) * float(t['resize_scale'])


def istar_rows(image_xy, grid_shape, patch=ISTAR_PATCH):
    """Row of the iStar matrix holding the patch that contains each image point (x = column, y = row); the
    matrix is the row-major (grid_row, grid_col) grid. Raises when a point is off the grid."""
    import numpy as np
    h, w = (int(v) for v in grid_shape)
    ij = np.floor(np.asarray(image_xy, float)[:, ::-1] / patch).astype(int)
    off = (ij[:, 0] < 0) | (ij[:, 0] >= h) | (ij[:, 1] < 0) | (ij[:, 1] >= w)
    if off.any():
        raise ValueError(f'{int(off.sum())} points fall outside the iStar grid {h}x{w}')
    return ij[:, 0] * w + ij[:, 1], ij


def tesla_rows(image_xy, superpixel_xy):
    """Nearest TESLA superpixel (spatial_image = column, row) of each image point, and the distance in pixels."""
    import numpy as np
    from scipy.spatial import cKDTree
    distance, index = cKDTree(np.asarray(superpixel_xy, float)).query(np.asarray(image_xy, float))
    return index.astype(int), distance


# ---------------------------------------------------------------- markers
def marker_table(reference, label_col, genes, *, n=MARKERS_PER_TYPE, min_logfc=MARKER_MIN_LOGFC,
                 max_padj=MARKER_MAX_PADJ, cells_per_type=REFERENCE_CELLS_PER_TYPE, seed=0):
    """(table rows [{'gene', 'label'}], record). Reference cells with a label (at most cells_per_type per type,
    seeded), genes the method has; normalize_total + log1p; Wilcoxon one-vs-rest. A gene goes to the type with
    its highest score among the types where it passes logFC and adjusted p; each type keeps its top n."""
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import tier1_metrics as tm
    labels = tm._clean_labels(reference.obs[label_col])
    keep = labels.notna().to_numpy()
    rng = np.random.default_rng(seed)
    rows = []
    for label in sorted(set(labels[keep])):
        idx = np.flatnonzero(labels.to_numpy() == label)
        rows.append(np.sort(rng.choice(idx, cells_per_type, replace=False)) if len(idx) > cells_per_type else idx)
    rows = np.sort(np.concatenate(rows))
    genes = [g for g in reference.var_names.astype(str) if g in set(map(str, genes))]
    ref = reference[rows, genes]
    ref = ref.to_memory() if getattr(ref, 'isbacked', False) else ref.copy()
    ref.obs = pd.DataFrame({'_label': labels.iloc[rows].astype(str).to_numpy()}, index=ref.obs_names)
    ref.var_names_make_unique()
    sc.pp.normalize_total(ref, target_sum=1e4)
    sc.pp.log1p(ref)
    groups = [g for g, c in ref.obs['_label'].value_counts().items() if c >= 2]
    ref = ref[ref.obs['_label'].isin(groups)].copy()
    sc.tl.rank_genes_groups(ref, '_label', method='wilcoxon', use_raw=False, n_genes=ref.n_vars)
    result = ref.uns['rank_genes_groups']
    candidates = []
    for group in result['names'].dtype.names:
        frame = pd.DataFrame({k: result[k][group] for k in ('names', 'scores', 'logfoldchanges', 'pvals_adj')})
        frame = frame[(frame['logfoldchanges'] > min_logfc) & (frame['pvals_adj'] < max_padj)]
        candidates.append(frame.assign(label=group))
    table = pd.concat(candidates, ignore_index=True) if candidates else pd.DataFrame(
        columns=['names', 'scores', 'logfoldchanges', 'pvals_adj', 'label'])
    table = table.sort_values(['names', 'scores', 'label'], ascending=[True, False, True]).drop_duplicates('names')
    table = (table.sort_values(['label', 'scores', 'names'], ascending=[True, False, True])
             .groupby('label', sort=True).head(n))
    out = [dict(gene=str(g), label=str(lab)) for g, lab in zip(table['names'], table['label'])]
    counts = table['label'].value_counts().to_dict()
    record = dict(label_col=label_col, n_reference_cells=int(len(rows)), n_genes=len(genes), types=sorted(groups),
                  markers_per_type={str(k): int(v) for k, v in sorted(counts.items())},
                  types_without_markers=sorted(set(groups) - set(counts)), n=n, min_logfc=min_logfc,
                  max_padj=max_padj, cells_per_type=cells_per_type, seed=seed)
    return out, record


def write_markers(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tsv.next')
    with temp.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['gene', 'label'], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def read_markers(path):
    with open(path, newline='') as handle:
        return [dict(gene=r['gene'], label=r['label']) for r in csv.DictReader(handle, delimiter='\t')]


def marker_groups(rows, genes):
    """{label: [column index in genes]} for the marker genes the method has (iStar get_scores order: sorted labels)."""
    where = {g: i for i, g in enumerate(map(str, genes))}
    groups = {}
    for row in rows:
        if row['gene'] in where:
            groups.setdefault(row['label'], []).append(where[row['gene']])
    return {k: sorted(set(v)) for k, v in sorted(groups.items())}


# ---------------------------------------------------------------- iStar pixannot
def istar_scores(columns, groups, mask):
    """Upstream pixannot.get_scores / marker_score.compute_score on the patch grid. columns: (h*w, n) marker values,
    groups: {label: [column]}; returns (scores (h, w, n_labels), labels). Per gene: NaN outside the mask, minus the
    nanmin, over (nanmax + 1e-12); the type score is the mean over its genes."""
    import numpy as np
    h, w = mask.shape
    labels = sorted(groups)
    scores = []
    for label in labels:
        cnts = np.asarray(columns[:, groups[label]], dtype=np.float32).reshape(h, w, -1).copy()
        cnts[~mask] = np.nan
        cnts -= np.nanmin(cnts, (0, 1))
        cnts /= np.nanmax(cnts, (0, 1)) + 1e-12
        scores.append(cnts.mean(-1))
    return np.stack(scores, -1), labels


def istar_predict(scores):
    """pixannot.predict(sample=False): argmax over the labels where every score is finite, else -1."""
    import numpy as np
    mask = np.isfinite(scores).all(-1)
    out = np.full(mask.shape, -1)
    out[mask] = scores[mask].argmax(-1)
    return out


# ---------------------------------------------------------------- TESLA annotation, combined
def tesla_labels(points_rc, results, factor, shape):
    """Type per point from the per-type TESLA.annotation results. points_rc: (n, 2) full-image (row, column);
    results: {label: dict(pred=(H, W) cluster map, target=[clusters], c_m={cluster: mean})}; factor: resize factor;
    shape: (H, W) of the resized map. A point takes the type whose target region contains it, the highest c_m of its
    cluster when several do; None when none does. Returns (labels, n_candidate_types per point)."""
    import numpy as np
    H, W = shape
    rc = np.floor(np.asarray(points_rc, float) * factor).astype(int)
    rc[:, 0] = np.clip(rc[:, 0], 0, H - 1)
    rc[:, 1] = np.clip(rc[:, 1], 0, W - 1)
    best = np.full(len(rc), -np.inf)
    label = np.full(len(rc), None, dtype=object)
    hits = np.zeros(len(rc), dtype=int)
    for name in sorted(results):
        res = results[name]
        cluster = np.asarray(res['pred']).reshape(H, W)[rc[:, 0], rc[:, 1]]
        inside = np.isin(cluster, list(res['target']))
        value = np.array([res['c_m'].get(int(c), -np.inf) for c in cluster], dtype=float)
        hits += inside
        better = inside & (value > best)
        best[better] = value[better]
        label[better] = name
    return label, hits


def tesla_annotate(args):
    """Inside the TESLA interpreter: TESLA.annotation() for every marker type of one slice, one npz per type."""
    import cv2
    import numpy as np
    import pandas as pd
    import anndata as ad
    import torch
    from TESLA.annotation import annotation
    torch.set_num_threads(args.threads)
    cv2.setNumThreads(args.threads)
    data = np.load(args.inputs, allow_pickle=False)
    genes = data['genes'].astype(str)
    img = cv2.imread(str(args.image))
    if img is None:
        raise SystemExit(f'cannot read {args.image}')
    h, w = img.shape[:2]
    factor = TESLA_TARGET_PIXELS / min(h, w)
    binary = np.full((h, w), 255, dtype=np.uint8)        # imputation used the whole image as the contour
    obs = pd.DataFrame({'x': data['x'], 'y': data['y']}, index=[f's{i}' for i in range(len(data['x']))])
    markers = read_markers(args.markers)
    groups = {}
    for row in markers:
        groups.setdefault(row['label'], []).append(row['gene'])
    args.out.mkdir(parents=True, exist_ok=True)
    for label in sorted(groups):
        target = args.out / f'{label_file(label)}.npz'
        if target.is_file():
            continue
        present = [g for g in groups[label] if g in set(genes)]
        record = dict(label=label, genes=present, resize_factor=factor, image_shape=[h, w], res=args.res)
        if not present:
            np.savez(target, status='no marker gene in the method', record=json.dumps(record))
            continue
        cols = [int(np.flatnonzero(genes == g)[0]) for g in present]
        sudo = ad.AnnData(X=np.asarray(data['X'][:, cols], dtype=np.float32), obs=obs.copy(),
                          var=pd.DataFrame(index=present))
        start = time.monotonic()
        try:
            pred, target_clusters, c_m = annotation(
                img=img, sudo_adata=sudo, genes=present, resize_factor=factor, binary=binary, res=args.res,
                rseed=TESLA_SEED, tseed=TESLA_SEED, nseed=TESLA_SEED)
        except (AssertionError, ValueError, ZeroDivisionError, FloatingPointError) as exc:
            record['error'] = f'{type(exc).__name__}: {exc}'
            np.savez(target, status='annotation failed', record=json.dumps(record))
            print('TESLA ANNOTATION FAILED', label, record['error'], flush=True)
            continue
        record['seconds'] = round(time.monotonic() - start, 1)
        shape = (int(h * factor), int(w * factor))
        np.savez(target, status='ok', pred=np.asarray(pred).reshape(shape),
                 target=np.asarray(target_clusters, dtype=np.int64),
                 cm_keys=np.array([int(k) for k, _ in c_m], dtype=np.int64),
                 cm_values=np.array([float(v) for _, v in c_m], dtype=np.float64), record=json.dumps(record))
        print('TESLA ANNOTATED', label, record['seconds'], 's', len(target_clusters), 'target clusters', flush=True)


def label_file(label):
    import re
    return re.sub('[^0-9A-Za-z]+', '-', label).strip('-').lower() or 'type'


def load_tesla_results(folder, labels):
    import numpy as np
    results, records = {}, {}
    for label in labels:
        data = np.load(folder / f'{label_file(label)}.npz', allow_pickle=False)
        records[label] = dict(json.loads(str(data['record'])), status=str(data['status']))
        if str(data['status']) == 'ok':
            results[label] = dict(pred=data['pred'], target=data['target'].tolist(),
                                  c_m=dict(zip(data['cm_keys'].tolist(), data['cm_values'].tolist())))
    return results, records


# ---------------------------------------------------------------- matrix pass
def band_pass(path, lo, hi, rows, keep, marker_cols):
    """Rows [lo, hi) of a dense X: (sampled rows, their totals over every gene, their kept columns, marker columns
    of every row in the band)."""
    import h5py
    import numpy as np
    with h5py.File(path, 'r') as handle:
        block = np.asarray(handle['X'][lo:hi], dtype=np.float32)
    local = rows - lo
    picked = block[local]
    return (rows, picked.sum(1, dtype=np.float64), picked[:, keep], block[:, marker_cols])


def matrix_pass(path, rows, keep, marker_cols, workers):
    """One read of a dense X: totals and kept columns of the sampled rows (unique, sorted), and the marker columns
    of every row."""
    import concurrent.futures as cf
    import multiprocessing
    import h5py
    import numpy as np
    with h5py.File(path, 'r') as handle:
        X = handle['X']
        if not isinstance(X, h5py.Dataset):
            raise ValueError(f'{path}: X is not a dense array')
        n_obs, n_vars = X.shape
        step = max(1, VALUES_PER_BAND // max(n_vars, 1))
        if X.chunks:
            step = max(X.chunks[0], step // X.chunks[0] * X.chunks[0])
    rows = np.unique(np.asarray(rows, int))
    totals = np.zeros(len(rows))
    kept = np.zeros((len(rows), len(keep)), dtype=np.float32)
    markers = np.zeros((n_obs, len(marker_cols)), dtype=np.float32)
    bands = [(lo, min(n_obs, lo + step)) for lo in range(0, n_obs, step)]
    where = {r: i for i, r in enumerate(rows)}

    def take(result, lo, hi):
        got, t, k, m = result
        idx = np.array([where[r] for r in got], dtype=int)
        totals[idx], kept[idx] = t, k
        markers[lo:hi] = m

    jobs = [(lo, hi, rows[(rows >= lo) & (rows < hi)]) for lo, hi in bands]
    if workers <= 1:
        for lo, hi, sub in jobs:
            take(band_pass(path, lo, hi, sub, keep, marker_cols), lo, hi)
    else:
        with cf.ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context('spawn')) as pool:
            futures = {pool.submit(band_pass, path, lo, hi, sub, keep, marker_cols): (lo, hi) for lo, hi, sub in jobs}
            for future in cf.as_completed(futures):
                take(future.result(), *futures[future])
    return rows, totals, kept, markers


def normalized(totals, kept):
    """normalize_total(target 1e4) over every gene, on the kept columns."""
    import numpy as np
    scale = np.divide(1e4, totals, out=np.zeros_like(totals), where=totals > 0)
    return (kept * scale[:, None]).astype(np.float32)


# ---------------------------------------------------------------- per slice inputs
def detail(sid):
    return CELL / 'work' / sid / 'detail' / sid


def receipt_argv(sid, method):
    return rescore.read(detail(sid) / method / 'receipt.json')['argv']


def option(argv, flag, many=False):
    if flag not in argv:
        return None
    i = argv.index(flag) + 1
    if not many:
        return argv[i]
    j = i
    while j < len(argv) and not argv[j].startswith('--'):
        j += 1
    return argv[i:j]


def slice_inputs(sid):
    """What the cell-level REVISE score of the slice used, and the usable method outputs."""
    argv = receipt_argv(sid, 'REVISE')
    recipes = rescore.read(CELL / 'baseline_recipes.json').get(sid, {})
    methods = {}
    for method in METHODS:
        entry = recipes.get(method) or {}
        out, record = entry.get('output'), entry.get('record')
        if not out or not Path(out).is_file() or not record or not Path(record).is_file():
            continue
        if rescore.read(record).get('status') != 'ok' or not (detail(sid) / method / 'receipt.json').is_file():
            continue
        methods[method] = dict(output=out, record=record)
    for method in METHODS:
        if method not in methods:
            entry = gapfill_entry(sid, method)
            if entry:
                methods[method] = entry
    return dict(argv=argv, svc=option(argv, '--adata'), positions=option(argv, '--positions'),
                raw=option(argv, '--raw'), reference=option(argv, '--reference'),
                reference_label_col=option(argv, '--reference-label-col'),
                common=option(argv, '--common-with', many=True), methods=methods)


def gapfill_entry(sid, method):
    """A 2026-12-14 gap-fill run of the slice (ok record, output present), under the rules of the cell-level registry:
    Spotiphy needs nuclei in at least 1% of the spots."""
    record = GAPFILL_RUNS[method] / 'runs' / sid / method / 'run_record.json'
    if not record.is_file():
        return None
    rec = rescore.read(record)
    out = rec.get('output')
    if rec.get('status') != 'ok' or not out or not Path(out).is_file():
        return None
    if method == 'Spotiphy':
        spots = rec.get('n_spots') or 0
        if not spots or (spots - (rec.get('spots_without_nuclei') or 0)) / spots < rescore.SPOTIPHY_MIN_NUCLEATED_SPOT_FRACTION:
            return None
    return dict(output=out, record=str(record), gapfill=True)


def template_method(sid, method):
    """Whose cell-level command the score starts from: REVISE's for the methods on REVISE's cells and for a method the
    cell-level root never scored (gap-fill slices; a method's own command there differs from REVISE's only in the
    options core_argv sets), else the method's own."""
    if method in REVISE_CELLS or not (detail(sid) / method / 'receipt.json').is_file():
        return 'REVISE'
    return method


def common_genes(paths):
    import anndata as ad
    keep = None
    for path in paths:
        a = ad.read_h5ad(path, backed='r')
        try:
            names = set(map(str, a.var_names))
        finally:
            a.file.close()
        keep = names if keep is None else keep & names
    return keep or set()


def revise_cells(svc, positions):
    """REVISE obs_names, spot_name, spot centres and the scoring positions (same order)."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    a = ad.read_h5ad(svc, backed='r')
    try:
        names = pd.Index(a.obs_names.astype(str))
        spot = a.obs['spot_name'].astype(str).to_numpy()
        centre = np.asarray(a.obsm['spatial'], float)[:, :2]
    finally:
        a.file.close()
    table = pd.read_csv(positions, dtype={'cell_id': str}).set_index('cell_id').reindex(names)
    if table[['x', 'y']].isna().any().any():
        raise ValueError(f'{int(table.isna().any(axis=1).sum())} REVISE cells have no scoring position')
    return names, spot, centre, table[['x', 'y']].to_numpy(float)


def method_meta(path):
    """Image transform, gene names and per-row image coordinates of a TESLA / iStar output."""
    import anndata as ad
    import numpy as np
    a = ad.read_h5ad(path, backed='r')
    try:
        info = dict(a.uns['baseline_reconstruction'])
        transform = info['image_transform']
        transform = {k: (np.asarray(v).tolist() if hasattr(v, 'tolist') else v) for k, v in dict(transform).items()}
        meta = dict(genes=a.var_names.astype(str).tolist(), n_obs=a.n_obs, transform=transform,
                    expression_scale=str(info.get('expression_scale')),
                    config=json.loads(str(info['config_json'])) if 'config_json' in info else None,
                    spatial_image=np.asarray(a.obsm['spatial_image'], float))
        if 'grid_shape' in info:
            meta['grid_shape'] = [int(v) for v in np.asarray(info['grid_shape'])]
            meta['patch'] = int(info.get('patch_size_pixels', ISTAR_PATCH))
        if 'x' in a.obs and 'y' in a.obs:
            meta['x'] = a.obs['x'].to_numpy(float)
            meta['y'] = a.obs['y'].to_numpy(float)
        return meta
    finally:
        a.file.close()


def write_cells(path, names, spot, centre, X, genes, method, labels, record):
    import anndata as ad
    import numpy as np
    import pandas as pd
    obs = pd.DataFrame({'spot_name': pd.Categorical(spot),
                        LABEL_COL[method]: pd.Categorical(pd.Series(labels, dtype=object))}, index=names)
    out = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes)),
                     obsm={'spatial': np.asarray(centre, float)})
    out.uns['cell_sampling'] = json.dumps(record, default=str)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + '.next')
    out.write_h5ad(temp)
    temp.replace(path)


def type_summary(labels):
    import pandas as pd
    s = pd.Series(labels, dtype=object)
    return dict(n_cells=int(len(s)), n_labelled=int(s.notna().sum()),
                labelled_fraction=float(s.notna().mean()) if len(s) else None,
                cells_per_type={str(k): int(v) for k, v in s.value_counts().sort_index().items()})


def build_cells(sid, method, inputs, markers_path, work, args):
    """Sample one image baseline at the REVISE scoring positions and label the cells; write cells.h5ad."""
    import numpy as np
    from PIL import Image
    folder = work / method
    target = folder / 'cells.h5ad'
    source = inputs['methods'][method]
    state = dict(source=source['output'], source_state=[os.path.getsize(source['output']),
                                                         os.stat(source['output']).st_mtime_ns],
                 markers_sha256=rescore.sha256(markers_path), positions=inputs['positions'],
                 positions_sha256=rescore.sha256(inputs['positions']), svc=inputs['svc'],
                 code_sha256=rescore.sha256(Path(__file__)))
    if target.is_file() and (folder / 'cells.json').is_file() and \
            {k: rescore.read(folder / 'cells.json').get(k) for k in state} == state:
        return rescore.read(folder / 'cells.json')
    start = time.monotonic()
    names, spot, centre, points = revise_cells(inputs['svc'], inputs['positions'])
    meta = method_meta(source['output'])
    image_xy = to_image(points, meta['transform'])
    if method == 'iStar':
        rows, ij = istar_rows(image_xy, meta['grid_shape'], meta['patch'])
        sampling = dict(rule='containing 16 px patch (Sim2Real-ST sample_grid, iStar)', patch=meta['patch'],
                        grid_shape=meta['grid_shape'])
    else:
        rows, distance = tesla_rows(image_xy, meta['spatial_image'])
        sampling = dict(rule='nearest superpixel (Sim2Real-ST sample_grid, TESLA)',
                        distance_px_median=float(np.median(distance)), distance_px_max=float(distance.max()))
    genes = meta['genes']
    keep_set = common_genes(inputs['common'])
    keep = [i for i, g in enumerate(genes) if g in keep_set]
    groups = marker_groups(read_markers(markers_path), genes)
    marker_cols = sorted({c for cols in groups.values() for c in cols})
    unique, totals, kept, columns = matrix_pass(source['output'], rows, keep, marker_cols, args.read_workers)
    position = np.searchsorted(unique, rows)
    X = normalized(totals, kept)[position]
    local = {c: i for i, c in enumerate(marker_cols)}
    local_groups = {k: [local[c] for c in v] for k, v in groups.items()}
    if method == 'iStar':
        native = Path(source['output']).parent / 'native'
        mask = np.asarray(Image.open(native / 'mask-small.png'))
        mask = (mask > 0).any(2) if mask.ndim == 3 else mask > 0
        if list(mask.shape) != meta['grid_shape']:
            raise ValueError(f'mask {mask.shape} differs from the iStar grid {meta["grid_shape"]}')
        scores, names_sorted = istar_scores(columns, local_groups, mask)
        predicted = istar_predict(scores)[ij[:, 0], ij[:, 1]]
        labels = np.array([names_sorted[p] if p >= 0 else None for p in predicted], dtype=object)
        annotation = dict(rule='iStar pixannot: per-gene min-max inside mask-small, mean per type, argmax; '
                               'outside the mask NaN', mask_fraction=float(mask.mean()))
    else:
        inputs_npz = folder / 'annotation_inputs.npz'
        state_npz = folder / 'annotation_inputs.json'
        want = dict(source_state=state['source_state'], markers_sha256=state['markers_sha256'])
        if not (inputs_npz.is_file() and state_npz.is_file() and rescore.read(state_npz) == want):
            folder.mkdir(parents=True, exist_ok=True)
            np.savez(folder / 'annotation_inputs.next.npz', X=np.log1p(np.maximum(columns, 0)),
                     x=meta['x'], y=meta['y'], genes=np.array([genes[c] for c in marker_cols]))
            (folder / 'annotation_inputs.next.npz').replace(inputs_npz)
            rescore.write(state_npz, want)
        res = tesla_res(meta['config'], meta['transform'])
        out = folder / 'annotation'
        argv = [str(args.tesla_python), '-u', str(Path(__file__).resolve()), 'tesla-annotate', '--inputs',
                str(inputs_npz), '--image', str(Path(source['output']).parent / 'he-raw.jpg'), '--markers',
                str(markers_path), '--out', str(out), '--res', str(res), '--threads', str(args.tesla_threads)]
        env = dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0',
                   OMP_NUM_THREADS=str(args.tesla_threads), MKL_NUM_THREADS=str(args.tesla_threads),
                   OPENBLAS_NUM_THREADS=str(args.tesla_threads))
        with (folder / 'annotation.log').open('a') as log:
            code = subprocess.run(argv, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        if code:
            raise RuntimeError(f'TESLA annotation exit {code} (see {folder / "annotation.log"})')
        results, records = load_tesla_results(out, sorted(groups))
        any_ok = next(iter(results.values()), None)
        if any_ok is None:
            raise RuntimeError('TESLA annotation failed for every type')
        factor = next(r['resize_factor'] for r in records.values() if r['status'] == 'ok')
        labels, hits = tesla_labels(image_xy[:, ::-1], results, factor, any_ok['pred'].shape)
        annotation = dict(rule='TESLA.annotation per type (defaults, seeds 100, whole-image binary); the type whose '
                               'target region holds the point, highest cluster c_m on overlap, NaN when none',
                          res=res, types=records, points_in_several_regions=int((hits > 1).sum()),
                          points_in_no_region=int((hits == 0).sum()))
    record = dict(state, sid=sid, method=method, n_cells=len(names), n_genes_kept=len(keep),
                  n_source_rows_sampled=int(len(unique)), sampling=sampling, annotation=annotation,
                  expression='normalize_total(1e4) over all %d genes of the method, kept genes only; score with '
                             '--scale normalized' % len(genes),
                  source_expression_scale=meta['expression_scale'], types=type_summary(labels),
                  markers_used={k: [genes[c] for c in v] for k, v in groups.items()},
                  elapsed_seconds=round(time.monotonic() - start, 1), utc=now())
    write_cells(target, names, spot, centre, X, [genes[i] for i in keep], method, labels, record)
    record['output_sha256'] = rescore.sha256(target)
    rescore.write(folder / 'cells.json', record)
    return record


def revise_labels(svc, label_col=None):
    """(REVISE's Level1 per virtual cell, its column), read the way the scorer reads a method's own labels."""
    import anndata as ad
    import tier1_metrics as tm
    a = ad.read_h5ad(svc, backed='r')
    try:
        own = label_col if label_col and label_col in a.obs else tm._first_filled(a.obs, tm.LABEL_CANDIDATES)
        if own is None:
            raise ValueError(f'{svc}: no Level1 column among {tm.LABEL_CANDIDATES}')
        return tm._clean_labels(a.obs[own]).to_numpy(), own
    finally:
        a.file.close()


def build_raw_cells(sid, inputs, work):
    """Raw at cell level: every REVISE virtual cell takes the Raw row of its parent spot; write cells.h5ad."""
    import anndata as ad
    import numpy as np
    from scipy import sparse
    import tier1_metrics as tm
    import tier1_sst_spot as spot_track
    folder = work / RAW_CELL
    target = folder / 'cells.h5ad'
    state = dict(raw=inputs['raw'], raw_state=[os.path.getsize(inputs['raw']), os.stat(inputs['raw']).st_mtime_ns],
                 svc=inputs['svc'], svc_state=[os.path.getsize(inputs['svc']), os.stat(inputs['svc']).st_mtime_ns],
                 positions=inputs['positions'], positions_sha256=rescore.sha256(inputs['positions']),
                 code_sha256=rescore.sha256(Path(__file__)))
    if target.is_file() and (folder / 'cells.json').is_file() and \
            {k: rescore.read(folder / 'cells.json').get(k) for k in state} == state:
        return rescore.read(folder / 'cells.json')
    start = time.monotonic()
    names, spot, centre, _ = revise_cells(inputs['svc'], inputs['positions'])
    labels, label_col = revise_labels(inputs['svc'], option(inputs['argv'], '--label-col'))
    raw = ad.read_h5ad(inputs['raw'])
    raw.var_names_make_unique()                         # as the scorer does before it reads the Raw gene axis
    scale = tm.resolve_scale(option(inputs['argv'], '--raw-scale') or 'auto', 'sST', 'Raw', raw)
    rows = spot_track.assign_by_name(spot, raw.obs_names.astype(str))
    X = raw.X.tocsr()[rows] if sparse.issparse(raw.X) else np.asarray(raw.X)[rows]
    per_spot = np.bincount(rows, minlength=raw.n_obs)
    record = dict(state, sid=sid, method=RAW_CELL, n_cells=len(names), n_genes=raw.n_vars, n_raw_spots=raw.n_obs,
                  n_spots_with_cells=int((per_spot > 0).sum()),
                  cells_per_spot_median=float(np.median(per_spot[per_spot > 0])),
                  cells_per_spot_max=int(per_spot.max()),
                  expression='Raw X row of the parent spot (obs spot_name), unchanged, every Raw gene; the virtual '
                             'cells of one spot are identical copies',
                  scale=scale, units='REVISE virtual cells (cell ids, spot_name, scoring positions)',
                  labels=f"REVISE's own Level1 of the same cell (SVC obs[{label_col!r}])",
                  types=type_summary(labels), elapsed_seconds=round(time.monotonic() - start, 1), utc=now())
    write_cells(target, names, spot, centre, X, raw.var_names.astype(str), RAW_CELL, labels, record)
    record['output_sha256'] = rescore.sha256(target)
    rescore.write(folder / 'cells.json', record)
    return record


def tesla_res(config, transform):
    """The TESLA imputation superpixel size of the run (reconstruct.py): max(2, round(grid_microns / target_mpp))."""
    return max(2, int(round(float(config['method']['grid_microns']) / float(transform['target_mpp']))))


def spotiphy_positions(path, target):
    """Position sidecar of Spotiphy's own nucleus centres (obsm['spatial'], delivered coordinates)."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    a = ad.read_h5ad(path, backed='r')
    try:
        xy = np.asarray(a.obsm['spatial'], float)[:, :2]
        table = pd.DataFrame({'cell_id': a.obs_names.astype(str), 'x': xy[:, 0], 'y': xy[:, 1]})
    finally:
        a.file.close()
    target.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(target.with_name(target.name + '.next'), index=False)
    target.with_name(target.name + '.next').replace(target)
    return dict(n=len(table), sha256=rescore.sha256(target))


# ---------------------------------------------------------------- scoring
def _set(argv, flag, values):
    argv = list(argv)
    values = [values] if isinstance(values, (str, Path)) else list(values)
    if flag in argv:
        i = argv.index(flag) + 1
        j = i
        while j < len(argv) and not argv[j].startswith('--'):
            j += 1
        return argv[:i] + [str(v) for v in values] + argv[j:]
    return argv + [flag] + [str(v) for v in values]


def core_argv(template, *, python, scorer, method, adata, case, label_col, scale, positions):
    """The cell-level command of the slice (REVISE's for TESLA / iStar, Spotiphy's own), pointed at the new output."""
    argv = list(template)
    argv[0], argv[1] = str(python), str(scorer)
    argv = _set(argv, '--method', method)
    argv = _set(argv, '--adata', adata)
    argv = _set(argv, '--detail', case)
    argv = _set(argv, '--out', Path(case) / 'computing.csv')
    argv = _set(argv, '--label-col', label_col)
    argv = _set(argv, '--positions', positions)
    if scale:
        argv = _set(argv, '--scale', scale)
    return argv


def c4_argv(core):
    argv, skip = [], False
    for arg in core:
        if skip:
            skip = False
            continue
        if arg == '--exact-threads':
            skip = True
            continue
        if arg not in ('--defer-c4', '--reuse-silhouette-distances'):
            argv.append(arg)
    case = Path(option(core, '--detail'))
    argv = _set(argv, '--detail', case / 'c4')
    argv = _set(argv, '--out', case / 'c4' / 'computing.csv')
    return argv


def revise_overlay_resolution(sid):
    revise = detail(sid) / 'REVISE'
    signature = rescore.read(revise / 'receipt.json')['signature']
    overlay = revise / 'cluster' / signature
    if rescore.read(overlay / 'receipt.json').get('status') != 'ok':
        raise ValueError(f'REVISE cluster overlay of {sid} is not ok')
    return overlay / 'resolution.json'


def score_method(sid, method, adata, positions, scale, work, python, env, c4_threads):
    import tier1_sst_spot as spot
    case = work / method / 'score'
    template = receipt_argv(sid, template_method(sid, method))
    scorer = CELL / 'scripts' / 'tier1_metrics.py'
    cluster_scorer = CELL / rescore.CLUSTER_SCORER_DIR / 'tier1_metrics.py'
    core = core_argv(template, python=python, scorer=scorer, method=method, adata=adata, case=case,
                     label_col=LABEL_COL[method], scale=scale, positions=positions)
    steps = (('core', core, case),
             ('c4', c4_argv(core) + ['--c4-only', '--c4-threads', str(c4_threads)], case / 'c4'),
             ('cluster', rescore.cluster_argv(core, cluster_scorer, case / 'cluster',
                                              revise_overlay_resolution(sid)), case / 'cluster'))
    statuses = {}
    for name, argv, folder in steps:
        argv[0] = str(python)
        done = folder / 'receipt.json'
        if done.is_file() and rescore.read(done).get('status') == 'ok' and rescore.read(done).get('argv') == argv:
            statuses[name] = 'ok'
            continue
        statuses[name] = spot.run_scorer(argv, folder, env)
        print(time.strftime('%H:%M:%S'), 'SCORED', sid, method, name, statuses[name], flush=True)
    return statuses


# ---------------------------------------------------------------- driver
def sst_slices():
    return sorted(sid for sid, modality in rescore.slices().items() if modality == 'sST')


def check_scorers():
    setup = rescore.read(CELL / 'setup.json')
    if setup['scripts']['tier1_metrics.py'] != rescore.sha256(CELL / 'scripts' / 'tier1_metrics.py'):
        raise SystemExit('cell-level scorer differs from setup.json')
    if setup.get('cluster_scorer', {}).get('sha256') != rescore.sha256(
            CELL / rescore.CLUSTER_SCORER_DIR / 'tier1_metrics.py'):
        raise SystemExit('cluster scorer differs from setup.json')


def ensure_markers(sid, inputs, work):
    import fcntl
    import anndata as ad
    path = work / 'markers.tsv'
    with open(work / '.markers.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        state = dict(reference=inputs['reference'], label_col=inputs['reference_label_col'],
                     code_sha256=rescore.sha256(Path(__file__)))
        if path.is_file() and (work / 'markers.json').is_file() and \
                {k: rescore.read(work / 'markers.json').get(k) for k in state} == state:
            return path
        genes = method_meta(next(v['output'] for k, v in inputs['methods'].items() if k in IMAGE_METHODS))['genes']
        reference = ad.read_h5ad(inputs['reference'], backed='r')
        try:
            rows, record = marker_table(reference, inputs['reference_label_col'], genes)
        finally:
            reference.file.close()
        write_markers(path, rows)
        rescore.write(work / 'markers.json', dict(state, **record, sha256=rescore.sha256(path), utc=now()))
        print(time.strftime('%H:%M:%S'), 'MARKERS', sid, record['markers_per_type'], flush=True)
        return path


def run_case(sid, method, args, python, env):
    work = args.root / 'work' / sid
    work.mkdir(parents=True, exist_ok=True)
    inputs = slice_inputs(sid)
    if method == RAW_CELL:
        rescore.wait_for_memory(f'CELLS {sid} {method}', args.min_free_gb)
        record = build_raw_cells(sid, inputs, work)
        print(time.strftime('%H:%M:%S'), 'CELLS', sid, method, record['n_cells'], record['scale'], flush=True)
        adata, positions, scale = work / method / 'cells.h5ad', inputs['positions'], record['scale']
    elif method in IMAGE_METHODS:
        markers = ensure_markers(sid, inputs, work)
        rescore.wait_for_memory(f'CELLS {sid} {method}', args.min_free_gb)
        record = build_cells(sid, method, inputs, markers, work, args)
        print(time.strftime('%H:%M:%S'), 'CELLS', sid, method, record['types']['labelled_fraction'], flush=True)
        adata, positions, scale = work / method / 'cells.h5ad', inputs['positions'], 'normalized'
    else:
        adata = inputs['methods'][method]['output']
        positions = work / method / 'positions.csv'
        info = spotiphy_positions(adata, positions)
        rescore.write(work / method / 'positions.json', dict(info, source=adata, utc=now()))
        scale = None                                    # as in the cell-level score of Spotiphy
    rescore.wait_for_memory(f'SCORE {sid} {method}', args.min_free_gb)
    statuses = score_method(sid, method, adata, positions, scale, work, python, env, args.c4_threads)
    ok = all(s == 'ok' for s in statuses.values())
    rescore.write(work / method / ('done.json' if ok else 'failed.json'), dict(statuses=statuses, utc=now()))
    if ok and (work / method / 'failed.json').is_file():
        (work / method / 'failed.json').replace(work / method / f'failed.{int(time.time())}.json')


def run(args):
    import fcntl
    import tier1_sst_spot as spot
    check_scorers()
    python, env = spot.local_env()
    env.update(OPENBLAS_NUM_THREADS=str(args.threads), OMP_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads), NUMBA_NUM_THREADS=str(args.threads))
    wanted = args.sample_id or sst_slices()
    cases = []
    for sid in wanted:
        if not (detail(sid) / 'REVISE' / 'receipt.json').is_file():
            continue
        available = slice_inputs(sid)['methods']
        cases += [(sid, m) for m in args.methods if m in available or m == RAW_CELL]
    lock = threading.Lock()
    taken = set()

    def worker():
        while True:
            held = None
            with lock:
                for sid, method in cases:
                    folder = args.root / 'work' / sid / method
                    if (sid, method) in taken or (folder / 'done.json').is_file():
                        continue
                    folder.mkdir(parents=True, exist_ok=True)
                    handle = open(folder / '.lock', 'a')
                    try:
                        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        handle.close()
                        continue
                    taken.add((sid, method))
                    held = (sid, method, handle)
                    break
                if held is None:
                    return
            sid, method, handle = held
            try:
                run_case(sid, method, args, python, env)
            except Exception as exc:  # keep the other cases going
                print(time.strftime('%H:%M:%S'), 'CASE ERROR', sid, method, repr(exc)[:400], flush=True)
                rescore.write(args.root / 'work' / sid / method / 'failed.json', dict(error=repr(exc), utc=now()))
            finally:
                handle.close()

    threads = [threading.Thread(target=worker) for _ in range(args.workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    done = sum((args.root / 'work' / sid / m / 'done.json').is_file() for sid, m in cases)
    print(f'CELL BASELINES {done}/{len(cases)} done', flush=True)


# ---------------------------------------------------------------- comparison
def new_rows(root, sid, method):
    import tier1_sst_spot as spot
    case = root / 'work' / sid / method / 'score'
    core = spot._rows(case / 'metrics.csv', 'cell', 'core')
    overlays = {}
    for name in ('cluster', 'c4'):
        for row in spot._rows(case / name / 'metrics.csv', 'cell', name):
            overlays[row['metric']] = row
    return [overlays.get(row['metric'], row) for row in core]


def compare(args):
    import tier1_sst_spot as spot
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    rows, coverage = [], []
    for sid in sst_slices():
        if not (detail(sid) / 'REVISE' / 'receipt.json').is_file():
            continue
        rows += [dict(r, track='cell-level 2026-12-09') for r in spot.cell_rows(sid)
                 if r['method'] in ('Raw', 'type-mean', 'REVISE')]
        for method in METHODS + (RAW_CELL,):
            folder = args.root / 'work' / sid / method
            if not (folder / 'done.json').is_file():
                continue
            track = ('cell-level Raw 2026-12-14' if method == RAW_CELL else
                     'cell baselines gap fill 2026-12-14' if args.root == GAPFILL_ROOT else 'cell baselines 2026-12-13')
            rows += [dict(r, track=track) for r in new_rows(args.root, sid, method)]
            if method != RAW_CELL and (folder / 'cells.json').is_file():
                rec = rescore.read(folder / 'cells.json')
                coverage.append(dict(sample_id=sid, method=method, n_cells=rec['types']['n_cells'],
                                     labelled_fraction=rec['types']['labelled_fraction'],
                                     cells_per_type=json.dumps(rec['types']['cells_per_type']),
                                     n_genes_kept=rec['n_genes_kept'], sampling=rec['sampling']['rule'],
                                     points_in_no_region=rec['annotation'].get('points_in_no_region'),
                                     points_in_several_regions=rec['annotation'].get('points_in_several_regions')))
    for name, table in (('long.csv', rows), ('label_coverage.csv', coverage)):
        if table:
            with open(out / name, 'w', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=list(table[0]))
                writer.writeheader()
                writer.writerows(table)
    print(len({r['sample_id'] for r in rows}), 'slices,', len(rows), 'rows ->', out, flush=True)


def summarize(long_path, spot_table, out):
    """Local: per method and metric the median and the mean within-slice rank (1 = best) at cell level, next to the
    spot-level mean rank of tier1-sst-spot-vs-cell-20261210/method_by_metric.csv."""
    import pandas as pd
    import tier1_metrics as tm
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    long = pd.read_csv(long_path)
    long = long[long['metric'].isin(tm.METRICS)]
    long['value'] = pd.to_numeric(long['value'], errors='coerce').where(long['status'] == 'ok')
    ok = long.dropna(subset=['value']).copy()
    sign = ok['metric'].map(lambda m: 1 if tm.METRICS[m].higher_is_better else -1)
    ok['rank'] = ok.assign(score=ok['value'] * sign).groupby(['sample_id', 'metric'])['score'].rank(
        ascending=False, method='average')
    table = (ok.groupby(['metric', 'method'])
             .agg(median_cell=('value', 'median'), mean_rank_cell=('rank', 'mean'), n_slices_cell=('value', 'size'))
             .reset_index())
    status = (long.groupby(['metric', 'method'])['status'].agg(lambda s: ';'.join(f'{k}:{v}' for k, v in
                                                                                 s.value_counts().items()))
              .rename('statuses').reset_index())
    table = table.merge(status, on=['metric', 'method'], how='outer')
    if spot_table and Path(spot_table).is_file():
        spot = pd.read_csv(spot_table)[['metric', 'method', 'median_spot', 'mean_rank_spot', 'n_slices_spot']]
        table = table.merge(spot, on=['metric', 'method'], how='left')
    table['scored'] = table['metric'].map(lambda m: tm.METRICS[m].scored)
    table.sort_values(['metric', 'mean_rank_cell']).to_csv(out / 'method_by_metric.csv', index=False)
    print(table.groupby('method')['mean_rank_cell'].mean().sort_values())
    return table


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    m = sub.add_parser('markers', help='marker table of one slice')
    m.add_argument('--sample-id', required=True)
    m.add_argument('--out', type=Path, required=True)
    r = sub.add_parser('run', help='QZ driver')
    r.add_argument('--root', type=Path, default=ROOT)
    r.add_argument('--sample-id', action='append')
    r.add_argument('--methods', nargs='+', default=list(METHODS), choices=METHODS + (RAW_CELL,))
    r.add_argument('--workers', type=int, default=2)
    r.add_argument('--threads', type=int, default=8)
    r.add_argument('--c4-threads', type=int, default=8)
    r.add_argument('--read-workers', type=int, default=12)
    r.add_argument('--tesla-threads', type=int, default=16)
    r.add_argument('--tesla-python', type=Path, default=TESLA_PYTHON)
    r.add_argument('--min-free-gb', type=float, default=200)
    t = sub.add_parser('tesla-annotate', help='(TESLA interpreter) TESLA.annotation per marker type')
    t.add_argument('--inputs', type=Path, required=True)
    t.add_argument('--image', type=Path, required=True)
    t.add_argument('--markers', type=Path, required=True)
    t.add_argument('--out', type=Path, required=True)
    t.add_argument('--res', type=int, required=True)
    t.add_argument('--threads', type=int, default=16)
    c = sub.add_parser('compare', help='long table')
    c.add_argument('--root', type=Path, default=ROOT)
    c.add_argument('--out', type=Path, required=True)
    s = sub.add_parser('summarize', help='local: ranks from long.csv')
    s.add_argument('--long', type=Path, required=True)
    s.add_argument('--spot-table', type=Path)
    s.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == 'tesla-annotate':
        return tesla_annotate(args)
    if args.command == 'summarize':
        return summarize(args.long, args.spot_table, args.out)
    if args.command == 'markers':
        import anndata as ad
        inputs = slice_inputs(args.sample_id)
        genes = method_meta(next(v['output'] for k, v in inputs['methods'].items() if k in IMAGE_METHODS))['genes']
        reference = ad.read_h5ad(inputs['reference'], backed='r')
        rows, record = marker_table(reference, inputs['reference_label_col'], genes)
        write_markers(args.out, rows)
        print(json.dumps(record, indent=1))
    elif args.command == 'run':
        run(args)
    else:
        compare(args)


if __name__ == '__main__':
    main()
