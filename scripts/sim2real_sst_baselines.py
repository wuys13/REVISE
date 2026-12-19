#!/usr/bin/env python3
"""sST baselines (Raw, TESLA, iStar, Spotiphy) on the Sim2Real-ST spot route: P2CRC part1-3 x spot 50/100/150/200.

Scored against the Xenium single-cell truth with the benchmark's per-gene PCC / SSIM / MSE
(revise.analysis.metrics.compute_metric, adata_process=False, normalize=True).

  stage      P2CRC obsm['spatial'] is not Xenium microns (0.27373 um per unit); the truth carries the native microns in
             x_old / y_old and the two frames are an exact affine. Write micron copies of the truth and of every spot
             file, the H&E crop request of each part (the archived prepare_image arithmetic), the TESLA / iStar
             configs, and provenance.json. Nothing under raw_data/ is modified.
  wrapper    run one archived baseline_integration reconstruct.py (TESLA or iStar) unchanged, with prepare_image
             replaced by a function that takes the staged he-raw.jpg of the part (cut from the 10x P2CRC H&E by
             sim2real_he_crop.py with the same crop box, Lanczos resize to 0.5 um/px and JPEG quality 92; the
             notebooks have no libvips and cannot download the slide).
  run        TESLA (CPU), iStar (GPU), Spotiphy (GPU; archived Sim2Real protocol, see baselines_qz/spotiphy_sim2real.py).
             One attempt per case; a failed case is reported, never retried silently.
  score      TESLA / iStar: archived evaluate.py (nearest superpixel / containing 16 px patch at the truth cells).
             Raw: every truth cell takes the counts of the spot that contains it (uns['all_cells_in_spot']).
             Spotiphy: archived pairing, every decomposed cell against the first truth cell of its spot.
  check      scorer self-test (truth against truth) and the P1CRC part1 spot_100 regression of evaluate.py.
  summarize  long.csv, per-case means (all genes and the notebook's 50 HVGs), method x spot size, and a
             results/spot_sr_baseline tree in the layout reproduce/benchmark/spot.ipynb reads.
  published  (local) set the new tables beside the published ones of Zenodo 21921802 spot_sr_baseline.zip
             (TESLA, iStar, Spotify, REVISE), on each table's genes and on the genes they share.

Interface pilot (why iStar / TESLA score low, see the README section): outputs under pilot_interface_v1/, the main
runs/ tree is never touched.
  istar-variant  the archived iStar run_application steps on the unchanged upstream scripts, with three inputs opened:
                 the pixel size handed to upstream rescale.py (finer pixels shrink the 16 px patch, the 4-patch
                 feature smoothing and the spot disk together), a shift of the spot centres that undoes upstream
                 get_locs' round(loc / 16), and the feature smoothing switch.
  pilot          run the PILOT table (iStar variants on GPU, TESLA with another s / num_nbs on CPU) for one part.
  pilot-score    archived evaluate.py on every pilot output.
  fixed          the full 12-case rerun with the interface adjustments of the diagnosis (FIXED table): iStar with the
                 spot centres shifted so the trained patch contains the centre, TESLA with a small / zero histology
                 weight. Own tree fixed_v1/runs/<part>/spot_<s>/<variant>/; the main runs/ stay as they are.
  fixed-score    archived evaluate.py on every fixed run, then the same tables as summarize in fixed_v1/export/.
  main-v2        the main table from 2026-12-15: Raw and Spotiphy from runs/, iStar = fixed_v1 iStar_aligned,
                 TESLA = fixed_v1 TESLA_s0.03_n10 (MAIN_V2), into export_v2/; export/ is left as it is.
  revise-score   the REVISE rerun of 2026-12-15 (benchmark CLI output in revise_v2/output/): re-scores every case with
                 the archived evaluator on the shared cell ids, compares with the CLI's own metrics_normalized.csv and
                 writes the five-method tables to revise_v2/export/.
  control-stage  positive control inputs: the staged truth and spots plus three genes whose share of a cell's counts is
                 a function of the H&E; the PILOT *_ctrl_* variants run the main protocol on them.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import queue
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
DATA = R / 'raw_data/Sim2Real-ST/spot_size/P2CRC'
BI = R / 'baseline_integration_20261009_run1'
ROOT = R / 'sim2real_sst_baselines_20261214'
ENVS = Path('/root/revise_envs')
PYTHON = dict(TESLA=ENVS / 'tesla_venv/bin/python', iStar=ENVS / 'istar_venv/bin/python',
              Spotiphy=ENVS / 'spotiphy013/bin/python', scorer=ENVS / 'rescore_20261209/venv/bin/python')
ARCHIVE = dict(TESLA=BI / 'baselines/tesla/reconstruct.py', iStar=BI / 'baselines/istar/reconstruct.py',
               evaluate=BI / 'baselines/evaluate.py', metrics=BI / 'revise/analysis/metrics.py',
               spotiphy=R / 'spotiphy_fad1_eval_v4/source/run_spotiphy.py')
ARCHIVE_SHA256 = dict(
    TESLA='98b90ddb5df39bf6b56221979e6ab4d6dd01a2830615cb08e70d7e20422f3073',
    iStar='22c93668c395b55c243313347d2982ba1ced8dffde64e8851966051003ba4b82',
    evaluate='6460309bb9915fd0d5e43afbe7bbc87652b2fb89277d142b060253d452a3668f',
    metrics='dbc9bd0cbaf0c7c6b604484066e147d4d7ee3d8ffe313f670a25ffdf3fc39c02',
    spotiphy='b111272771a579398ff40d42e24c79dd2f2a1a30777ea46e44d9dd90d5c21102')
PARTS = ('part1', 'part2', 'part3')
SPOTS = (50, 100, 150, 200)
METHODS = ('Raw', 'TESLA', 'iStar', 'Spotiphy')
NOTEBOOK_ID = dict(Raw=0, TESLA=1, Spotiphy=2, iStar=3, REVISE=4)      # spot.ipynb: 1 TESLA, 3 iStar, 2 Spotify, 4 REVISE
XENIUM_MPP, TARGET_MPP, MARGIN_UM = 0.2125, 0.5, 250
METRIC_KW = dict(adata_process=False, sample_ratio=None, gene_list=None, normalize=True)
P1_REGRESSION = BI / 'results/remaining_full_cases_20261010_run1'
PILOT_DIR = 'pilot_interface_v1'
# iStar: pixel = um/px handed to upstream rescale.py; offset = shift of the spot centres in those pixels (-8 makes the
# centre patch of upstream get_locs, round(loc / 16), the patch that contains the spot centre); image = staged 0.5 um/px
# crop or the crop at the slide's own 0.274 um/px. iStar_ref repeats the main run (must reproduce it).
# TESLA: s = histology weight of tesla.imputation (archived wrapper: 1), neighbors = num_nbs (archived config: 10).
PILOT = {
    'iStar_ref_spot100': dict(method='iStar', spot=100, pixel=0.5, offset=0.0, smooth=True, image='staged'),
    'iStar_I1_spot50': dict(method='iStar', spot=50, pixel=0.5, offset=-8.0, smooth=True, image='staged'),
    'iStar_I2_spot50': dict(method='iStar', spot=50, pixel=0.25, offset=-8.0, smooth=True, image='staged_native'),
    'iStar_I3_spot50': dict(method='iStar', spot=50, pixel=0.125, offset=-8.0, smooth=True, image='staged_native'),
    'iStar_I4_spot50': dict(method='iStar', spot=50, pixel=0.5, offset=-8.0, smooth=False, image='staged'),
    'iStar_I5_spot100': dict(method='iStar', spot=100, pixel=0.25, offset=-8.0, smooth=True, image='staged_native'),
    'TESLA_s0.03_n10_spot50': dict(method='TESLA', spot=50, s=0.03, neighbors=10),
    'TESLA_s0.03_n10_spot100': dict(method='TESLA', spot=100, s=0.03, neighbors=10),
    'TESLA_s0_n2_spot50': dict(method='TESLA', spot=50, s=0.0, neighbors=2),
    'TESLA_s0_n2_spot100': dict(method='TESLA', spot=100, s=0.0, neighbors=2),
    # positive control: the main protocol, unchanged, on staged_control/ (the real panel plus genes whose share of a
    # cell's counts is a function of the H&E the methods read, see control-stage)
    **{f'{m}_ctrl_spot{n}': dict(spec, spot=n, staged='staged_control') for n in (50, 100, 200) for m, spec in (
        ('iStar', dict(method='iStar', pixel=0.5, offset=0.0, smooth=True, image='staged')),
        ('TESLA', dict(method='TESLA', s=1.0, neighbors=10)))},
}
# Full rerun after the diagnosis. iStar_aligned = pilot I1 (the only change that is a correction: upstream trains a spot
# on the patch at round(loc / 16), which is the patch containing the spot centre only a quarter of the time). TESLA has
# no interface error; the two entries lower the histology weight s the archived wrapper fixes at the upstream default 1.
FIXED_DIR = 'fixed_v1'
FIXED = {
    'iStar_aligned': dict(method='iStar', pixel=0.5, offset=-8.0, smooth=True, image='staged'),
    'TESLA_s0.03_n10': dict(method='TESLA', s=0.03, neighbors=10),
    'TESLA_s0_n2': dict(method='TESLA', s=0.0, neighbors=2),
}
# Main table from 2026-12-15 (user decision): iStar = iStar_aligned, TESLA = TESLA_s0.03_n10, both from fixed_v1/;
# Raw and Spotiphy as before. Written to export_v2/; export/ keeps the default-protocol table.
MAIN_V2 = {'iStar': (FIXED_DIR, 'iStar_aligned'), 'TESLA': (FIXED_DIR, 'TESLA_s0.03_n10')}
MAIN_V2_DIR = 'export_v2'
# REVISE rerun (2026-12-15): the benchmark CLI of the a3449ba engine on the same 12 cases, route spot_size, sample
# P2CRC/cut_partN under revise_v2/input/ (links to the raw tree with PM_on_cell.csv at the data root), written to
# revise_v2/output/; re-scored here with the archived evaluator like every other row, tables in revise_v2/export/.
# revise_v1/ is the first attempt, which stopped at the input check (sample named cut_partN, no patient match).
REVISE_DIR = 'revise_v2'
# The route writes two sc-SVCs; the graph-aggregated one is the primary output (the CLI's metrics_normalized.csv is its
# table), the other is recorded from the CLI's metrics/ directory only.
REVISE_OUTPUTS = ('sc_SVC_graphagg.h5ad', 'sc_svc_dec_graphagg.h5ad', 'sc_SVC.h5ad', 'sc_svc_dec.h5ad')
CONTROL_GENES = ('CTRL_patch8um', 'CTRL_window40um', 'CTRL_teslawindow')
CONTROL_SHARE = 0.05


def sha256(path, block=1 << 22):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while chunk := f.read(block):
            h.update(chunk)
    return h.hexdigest()


def cases(parts=None, spots=None):
    return [(p, s) for p in (parts or PARTS) for s in (spots or SPOTS)]


def case_name(part, spot):
    return f'P2CRC_{part}_spot_{spot}'


def run_dir(root, part, spot, method):
    return Path(root) / 'runs' / part / f'spot_{spot}' / method


# ---------------------------------------------------------------- geometry (pure, tested)
def fit_affine(src, dst):
    """Least-squares affine src -> dst. Returns the 3x2 coefficient matrix and the largest absolute residual."""
    import numpy as np
    src, dst = np.asarray(src, float), np.asarray(dst, float)
    design = np.column_stack([src, np.ones(len(src))])
    fit, _, rank, _ = np.linalg.lstsq(design, dst, rcond=None)
    if rank != 3:
        raise ValueError('degenerate coordinates: the affine is not determined')
    return fit, float(np.abs(design @ fit - dst).max())


def apply_affine(xy, fit):
    import numpy as np
    xy = np.asarray(xy, float)
    return np.column_stack([xy, np.ones(len(xy))]) @ np.asarray(fit, float)


def landmark_similarity(fixed, aligned):
    """Xenium pixel -> H&E pixel similarity, the arithmetic of the archived prepare_image."""
    import numpy as np
    fixed, aligned = np.asarray(fixed, float), np.asarray(aligned, float)
    x0, y0 = fixed.mean(0), aligned.mean(0)
    u, singular, vt = np.linalg.svd((fixed - x0).T @ (aligned - y0))
    linear = singular.sum() / np.square(fixed - x0).sum() * (u @ vt)
    return linear, y0 - x0 @ linear


def crop_request(region_um, linear, shift, mpp=XENIUM_MPP, margin_um=MARGIN_UM, target_mpp=TARGET_MPP):
    """Crop box of the archived prepare_image before it is clamped to the image size (the image is not on QZ)."""
    import numpy as np
    xy = np.asarray(region_um, float) / mpp @ np.asarray(linear) + np.asarray(shift)
    he_mpp = mpp / np.linalg.norm(np.asarray(linear)[0])
    margin = margin_um / he_mpp
    return dict(linear=np.asarray(linear).tolist(), shift=np.asarray(shift).tolist(), xenium_mpp=mpp,
                target_mpp=target_mpp, margin_microns=margin_um, he_mpp=float(he_mpp),
                origin_unclamped=np.floor(xy.min(0) - margin).astype(int).tolist(),
                end_unclamped=np.ceil(xy.max(0) + margin).astype(int).tolist(),
                resize_scale=float(he_mpp / target_mpp))


def to_image(xy_um, meta):
    """Micron coordinates -> pixels of the 0.5 um/px crop (archived prepare_image / evaluate.sample_grid mapping)."""
    import numpy as np
    return ((np.asarray(xy_um, float) / meta['xenium_mpp'] @ np.asarray(meta['linear']) + np.asarray(meta['shift'])
             - np.asarray(meta['crop_origin'])) * meta['resize_scale'])


def from_image(xy_px, meta):
    """Inverse of to_image (the archived reconstruct.from_image)."""
    import numpy as np
    return ((np.asarray(xy_px, float) / meta['resize_scale'] + np.asarray(meta['crop_origin']) - np.asarray(meta['shift']))
            @ np.linalg.inv(np.asarray(meta['linear']))) * meta['xenium_mpp']


def istar_variant_inputs(spot_xy_raw, raw_mpp, pixel_size, loc_offset_px, spot_width_microns):
    """What upstream rescale.py is given for one variant. spot_xy_raw are spot centres in he-raw.jpg pixels (raw_mpp
    um/px); upstream multiplies locations and radius by scale = raw_mpp / pixel_size and rounds. loc_offset_px is in
    the rescaled pixels."""
    import numpy as np
    scale = float(raw_mpp) / float(pixel_size)
    return dict(scale=scale, locs_raw=np.asarray(spot_xy_raw, float) + loc_offset_px / scale,
                radius_raw=float(spot_width_microns) / (2 * float(raw_mpp)))


def istar_grid_index(locs_raw, scale, factor=16):
    """(row, col) of the embedding grid upstream trains each spot on: rescale.py rounds locs_raw * scale, get_locs
    swaps to (y, x), divides by the 16 px patch and rounds again (numpy, half to even)."""
    import numpy as np
    locs = np.round(np.asarray(locs_raw, float) * scale).astype(int)
    return np.round(locs[:, ::-1] / factor).astype(int)


def control_fractions(grey, cell_px):
    """Three values in [0, 1] per cell that are functions of the image alone (grey = mean of the channels, cell_px =
    x column / y row): darkness of the 16 px patch that contains the centroid (the unit iStar predicts on), of the
    5 x 5 patches around it (40 um), and of the 21 x 21 px window TESLA takes its colour from. Darkness is stretched
    between its 1st and 99th percentile over the cells."""
    import numpy as np
    grey = np.asarray(grey, np.float64)
    h, w = grey.shape
    integral = np.zeros((h + 1, w + 1))
    integral[1:, 1:] = grey.cumsum(0).cumsum(1)

    def mean(r0, r1, c0, c1):
        r0, r1, c0, c1 = np.clip(r0, 0, h), np.clip(r1, 0, h), np.clip(c0, 0, w), np.clip(c1, 0, w)
        return (integral[r1, c1] - integral[r0, c1] - integral[r1, c0] + integral[r0, c0]) / ((r1 - r0) * (c1 - c0))

    row, col = np.floor(cell_px[:, 1] / 16).astype(int) * 16, np.floor(cell_px[:, 0] / 16).astype(int) * 16
    y, x = np.round(cell_px[:, 1]).astype(int), np.round(cell_px[:, 0]).astype(int)
    dark = 1 - np.column_stack([mean(row, row + 16, col, col + 16), mean(row - 32, row + 48, col - 32, col + 48),
                                mean(y - 10, y + 11, x - 10, x + 11)]) / 255
    low, high = np.percentile(dark, [1, 99], axis=0)
    return np.clip((dark - low) / (high - low), 0, 1)


# ---------------------------------------------------------------- spot <-> cell correspondence (pure, tested)
def cell_spot_index(spot_names, all_cells_in_spot, cell_ids):
    """Row of the parent spot for every truth cell (-1 when no spot lists it). A cell listed by two spots is an error."""
    import numpy as np
    import pandas as pd
    cell_ids = pd.Index(cell_ids)
    parent = np.full(len(cell_ids), -1, dtype=np.int64)
    for row, name in enumerate(spot_names):
        members = [str(c) for c in np.atleast_1d(all_cells_in_spot[name])]
        where = cell_ids.get_indexer(members)
        if (where < 0).any():
            raise ValueError(f'spot {name} lists cells that are not in the truth')
        if (parent[where] >= 0).any():
            raise ValueError(f'a cell of spot {name} is listed by another spot too')
        parent[where] = row
    return parent


def raw_cell_prediction(spot, truth):
    """Raw at cell level: every truth cell gets the raw counts of the spot that contains it."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy import sparse
    parent = cell_spot_index(spot.obs_names, spot.uns['all_cells_in_spot'], truth.obs_names)
    keep = parent >= 0
    X = sparse.csr_matrix(spot.X)[parent[keep]]
    out = ad.AnnData(X=X, obs=pd.DataFrame({'spot_name': np.asarray(spot.obs_names)[parent[keep]]},
                                           index=truth.obs_names[keep].copy()),
                     var=pd.DataFrame(index=spot.var_names.copy()),
                     obsm={'spatial': np.asarray(truth.obsm['spatial'])[keep].copy()})
    out.uns['baseline_reconstruction'] = dict(
        method='Raw', output_unit='truth_cell_with_parent_spot_counts', expression_scale='raw_spot_counts',
        n_input_cells=int(truth.n_obs), n_cells_without_spot=int((~keep).sum()))
    return out


def spotiphy_pairs(decomposed_spot_names, all_cells_in_spot):
    """Archived run_spotiphy.py get_sc_id: every decomposed cell is paired with the first truth cell of its spot."""
    import numpy as np
    return np.array([str(np.atleast_1d(all_cells_in_spot[name])[0]) for name in decomposed_spot_names])


def aggregation_gap(spot, truth):
    """Largest absolute difference between a spot row and the sum of its truth cells (0 when the mapping is right)."""
    import numpy as np
    from scipy import sparse
    parent = cell_spot_index(spot.obs_names, spot.uns['all_cells_in_spot'], truth.obs_names)
    keep = np.flatnonzero(parent >= 0)
    genes = spot.var_names.intersection(truth.var_names)
    member = sparse.csr_matrix((np.ones(len(keep)), (parent[keep], keep)), shape=(spot.n_obs, truth.n_obs))
    summed = member @ sparse.csr_matrix(truth[:, genes].X)
    gap = abs(summed - sparse.csr_matrix(spot[:, genes].X))
    return float(gap.max()) if gap.nnz else 0.0, int((parent < 0).sum()), len(genes)


# ---------------------------------------------------------------- stage
def stage(args):
    import anndata as ad
    import numpy as np
    import pandas as pd
    import yaml
    root = Path(args.root)
    data = Path(args.data)
    (root / 'staged').mkdir(parents=True, exist_ok=True)
    (root / 'configs').mkdir(exist_ok=True)
    landmarks = pd.read_csv(args.alignment)
    linear, shift = landmark_similarity(landmarks[['fixedX', 'fixedY']], landmarks[['alignmentX', 'alignmentY']])
    record = dict(created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), data=str(data), root=str(root),
                  alignment=dict(path=str(args.alignment), sha256=sha256(args.alignment), linear=linear.tolist(),
                                 shift=shift.tolist(), he_mpp=float(XENIUM_MPP / np.linalg.norm(linear[0])),
                                 residual_px=float(np.abs(landmarks[['fixedX', 'fixedY']].to_numpy() @ linear + shift
                                                          - landmarks[['alignmentX', 'alignmentY']].to_numpy()).max())),
                  archives={k: dict(path=str(v), sha256=sha256(v)) for k, v in ARCHIVE.items()},
                  script=dict(path=str(Path(__file__).resolve()), sha256=sha256(__file__)), parts={})
    for key, value in record['archives'].items():
        if value['sha256'] != ARCHIVE_SHA256[key]:
            raise ValueError(f'archived {key} changed: {value["sha256"]}')
    for part in args.parts:
        src = data / f'cut_{part}'
        out = root / 'staged' / part
        out.mkdir(exist_ok=True)
        truth = ad.read_h5ad(src / 'selected_xenium.h5ad')
        original = np.asarray(truth.obsm['spatial'], float)
        microns = truth.obs[['x_old', 'y_old']].to_numpy(float)
        fit, residual = fit_affine(original, microns)
        if residual > 0.01:
            raise ValueError(f'{part}: spatial -> x_old/y_old is not an affine (residual {residual} um)')
        if 'cell_id' in truth.obs and not (truth.obs['cell_id'].astype(str).to_numpy() == truth.obs_names.to_numpy()).all():
            raise ValueError(f'{part}: obs cell_id differs from the observation index')
        unit_um = float(np.sqrt(abs(np.linalg.det(fit[:2]))))
        truth.obsm['spatial_original'] = original
        truth.obsm['spatial'] = microns
        truth.write_h5ad(out / 'selected_xenium_um.h5ad', compression='gzip')
        request = crop_request(microns, linear, shift)
        (out / 'crop_request.json').write_text(json.dumps(request, indent=2))
        # P2CRC's original frame has the H&E pixel size (0.2737 um). If it is the H&E pixel frame itself, the landmark
        # mapping of the micron coordinates must land on the original coordinates: an image-free registration check.
        landmark_gap = np.abs(microns / XENIUM_MPP @ linear + shift - original)
        info = dict(truth=dict(path=str(src / 'selected_xenium.h5ad'), sha256=sha256(src / 'selected_xenium.h5ad'),
                               shape=list(truth.shape)),
                    landmark_vs_original_frame_px=dict(max=float(landmark_gap.max()), median=float(np.median(landmark_gap))),
                    reference=dict(path=str(src / 'real_sc_ref_all.h5ad'), sha256=sha256(src / 'real_sc_ref_all.h5ad')),
                    affine_to_microns=fit.tolist(), affine_residual_um=residual, um_per_unit=unit_um,
                    crop_request=request, spots={})
        for spot_size in args.spots:
            spot_path = src / f'spot_{spot_size}' / 'xenium_spot.h5ad'
            spot = ad.read_h5ad(spot_path)
            gap, orphan, n_genes = aggregation_gap(spot, truth)
            centre = np.asarray(spot.obsm['spatial'], float)
            spot.obsm['spatial_original'] = centre
            spot.obsm['spatial'] = apply_affine(centre, fit)
            spot_out = out / f'spot_{spot_size}'
            spot_out.mkdir(exist_ok=True)
            spot.write_h5ad(spot_out / 'xenium_spot_um.h5ad', compression='gzip')
            width_um = spot_size * unit_um
            info['spots'][str(spot_size)] = dict(
                path=str(spot_path), sha256=sha256(spot_path), shape=list(spot.shape), spot_width_microns=width_um,
                aggregation_max_abs_gap=gap, truth_cells_without_spot=orphan, genes_compared=n_genes,
                cells_per_spot_median=float(np.median([len(np.atleast_1d(v)) for v in spot.uns['all_cells_in_spot'].values()])))
            shared = dict(schema_version=1, paths=dict(root_dir=str(root)),
                          inputs=dict(st=dict(path=str(spot_out / 'xenium_spot_um.h5ad'), format='h5ad'),
                                      region=dict(path=str(out / 'selected_xenium_um.h5ad'), format='h5ad'),
                                      image=dict(path='10x Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_he_image.ome.tif '
                                                      '(staged crop, see staged/<part>/image_source.json)',
                                                 alignment=str(args.alignment), xenium_mpp=XENIUM_MPP,
                                                 target_mpp=TARGET_MPP, margin_microns=MARGIN_UM)),
                          preprocessing={}, execution=dict(seed=42))
            for method, block in (('TESLA', dict(grid_microns=10, neighbors=10)),
                                  ('iStar', dict(spot_width_microns=width_um, epochs=400, n_states=5))):
                config = dict(shared, output=dict(dir=str(run_dir(root, part, spot_size, method)), name='reconstructed'),
                              method=block)
                (root / 'configs' / f'{part}_spot_{spot_size}_{method}.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
            print(part, spot_size, json.dumps(info['spots'][str(spot_size)]), flush=True)
        record['parts'][part] = info
        print(part, 'affine residual um', residual, 'um per unit', unit_um, 'crop', request['origin_unclamped'],
              request['end_unclamped'], flush=True)
    (root / 'provenance.json').write_text(json.dumps(record, indent=2))
    print('STAGE OK', root, flush=True)


# ---------------------------------------------------------------- archived TESLA / iStar with the staged crop
def wrapper(args):
    import numpy as np
    archive = Path(args.archive)
    digest = sha256(archive)
    if digest not in (ARCHIVE_SHA256['TESLA'], ARCHIVE_SHA256['iStar']):
        raise ValueError(f'archived reconstruct.py changed: {digest}')
    staged = Path(args.staged_image)
    meta = json.loads((staged / 'image_transform.json').read_text())
    spec = importlib.util.spec_from_file_location('archived_sim2real_baseline', archive)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    def prepare_image(spatial, config, output):
        image_path = Path(output) / 'he-raw.jpg'
        shutil.copyfile(staged / 'he-raw.jpg', image_path)
        spot_xy = to_image(spatial.obsm['spatial'], meta)
        size = np.asarray(meta['image_size'], float)
        if (spot_xy < 0).any() or (spot_xy >= size).any():
            raise ValueError('spot centres fall outside the staged H&E crop')
        (Path(output) / 'image_transform.json').write_text(json.dumps(meta, indent=2))
        return image_path, spot_xy, dict(meta)

    module.prepare_image = prepare_image
    print('archive', archive, digest, 'staged image', staged, sha256(staged / 'he-raw.jpg'), flush=True)
    config_path = args.config
    if args.output_dir or args.neighbors is not None or args.tesla_s is not None or args.st:
        # pilot only: the archived reconstruct.py stays as it is; the config gets another output directory / num_nbs and
        # tesla.imputation another s (the archived call hard-codes s=1, the upstream tutorial default)
        import yaml
        if digest != ARCHIVE_SHA256['TESLA'] or not args.output_dir:
            raise ValueError('parameter overrides are for the TESLA pilot and need their own --output-dir')
        config = yaml.safe_load(Path(args.config).read_text())
        config['output']['dir'] = str(args.output_dir)
        if args.st:
            config['inputs']['st']['path'] = str(args.st)
        if args.neighbors is not None:
            config['method']['neighbors'] = int(args.neighbors)
        if args.tesla_s is not None:
            import TESLA
            original = TESLA.imputation

            def imputation(*a, **kw):
                kw['s'] = float(args.tesla_s)
                print('tesla.imputation overrides', {k: kw[k] for k in ('s', 'k', 'num_nbs', 'res')}, flush=True)
                return original(*a, **kw)

            TESLA.imputation = imputation
            config['method']['s'] = float(args.tesla_s)
        Path(args.output_dir).mkdir(parents=True, exist_ok=True)
        config_path = Path(args.output_dir) / 'config.yaml'
        config_path.write_text(yaml.safe_dump(config, sort_keys=False))
    module.run_application(str(config_path))


# ---------------------------------------------------------------- positive control
def control_stage(args):
    """staged_control/: the staged truth and spot files with CONTROL_GENES appended. A control gene's count in a cell is
    CONTROL_SHARE x the cell's real total x a function of the H&E at the cell (control_fractions), so after the
    benchmark's per-cell normalisation the truth of a control gene follows the image; a spot is the sum of its cells,
    as for the real genes. A method whose interface is right and that can use histology must recover these genes."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy import sparse
    root = Path(args.root)
    for part in args.parts:
        src, out = root / 'staged' / part, root / 'staged_control' / part
        out.mkdir(parents=True, exist_ok=False)
        meta = json.loads((src / 'image_transform.json').read_text())
        try:
            import cv2
            grey = cv2.imread(str(src / 'he-raw.jpg')).astype(np.float64).mean(2)
        except ImportError:
            from PIL import Image
            Image.MAX_IMAGE_PIXELS = None
            grey = np.asarray(Image.open(src / 'he-raw.jpg').convert('RGB'), np.float64).mean(2)
        truth = ad.read_h5ad(src / 'selected_xenium_um.h5ad')
        fractions = control_fractions(grey, to_image(truth.obsm['spatial'], meta))
        real = sparse.csr_matrix(truth.X).astype(np.float32)
        total = np.asarray(real.sum(1)).ravel()
        control = np.round(total[:, None] * CONTROL_SHARE * fractions, 4).astype(np.float32)
        names = pd.Index(list(truth.var_names) + list(CONTROL_GENES))

        def extended(adata, extra):
            new = ad.AnnData(X=sparse.hstack([sparse.csr_matrix(adata.X).astype(np.float32), sparse.csr_matrix(extra)]).tocsr(),
                             obs=adata.obs.copy(), var=pd.DataFrame(index=names.copy()),
                             obsm={k: np.asarray(v).copy() for k, v in adata.obsm.items()})
            new.uns = adata.uns
            return new

        new_truth = extended(truth, control)
        new_truth.write_h5ad(out / 'selected_xenium_um.h5ad', compression='gzip')
        record = dict(part=part, share=CONTROL_SHARE, genes=list(CONTROL_GENES), he_raw_sha256=sha256(src / 'he-raw.jpg'),
                      fraction_mean=fractions.mean(0).tolist(), fraction_std=fractions.std(0).tolist(),
                      fraction_correlation=np.corrcoef(fractions.T).tolist(),
                      fraction_vs_cell_total=[float(np.corrcoef(f, total)[0, 1]) for f in fractions.T], spots={})
        for spot_size in args.spots:
            spot = ad.read_h5ad(src / f'spot_{spot_size}' / 'xenium_spot_um.h5ad')
            parent = cell_spot_index(spot.obs_names, spot.uns['all_cells_in_spot'], truth.obs_names)
            if (parent < 0).any():
                raise ValueError('a truth cell has no spot')
            summed = np.zeros((spot.n_obs, len(CONTROL_GENES)), np.float32)
            np.add.at(summed, parent, control)
            new_spot = extended(spot, summed)
            (out / f'spot_{spot_size}').mkdir()
            new_spot.write_h5ad(out / f'spot_{spot_size}' / 'xenium_spot_um.h5ad', compression='gzip')
            gap, orphan, n_genes = aggregation_gap(new_spot, new_truth)
            record['spots'][str(spot_size)] = dict(shape=list(new_spot.shape), aggregation_max_abs_gap=gap,
                                                   truth_cells_without_spot=orphan, genes_compared=n_genes)
            print(part, spot_size, json.dumps(record['spots'][str(spot_size)]), flush=True)
        (out / 'control.json').write_text(json.dumps(record, indent=2))
        print(part, json.dumps({k: record[k] for k in ('fraction_mean', 'fraction_std', 'fraction_correlation',
                                                       'fraction_vs_cell_total')}), flush=True)
    print('CONTROL STAGE OK', flush=True)


# ---------------------------------------------------------------- iStar interface variants (pilot)
def istar_variant(args):
    import pickle
    import anndata as ad
    import numpy as np
    import pandas as pd
    for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS',
                     'VECLIB_MAXIMUM_THREADS', 'NUMBA_NUM_THREADS'):
        os.environ[variable] = '1'                       # as the archived reconstruct.py
    os.environ['MPLBACKEND'] = 'Agg'
    digest = sha256(ARCHIVE['iStar'])
    if digest != ARCHIVE_SHA256['iStar']:
        raise ValueError(f'archived iStar reconstruct.py changed: {digest}')
    upstream = (ARCHIVE['iStar'].parent / 'upstream').resolve()
    staged = Path(args.staged_image)
    meta = json.loads((staged / 'image_transform.json').read_text())
    output = Path(args.out)
    work = output / 'native'
    work.mkdir(parents=True, exist_ok=True)
    spatial = ad.read_h5ad(args.st)
    raw_xy = to_image(spatial.obsm['spatial'], meta)
    if (raw_xy < 0).any() or (raw_xy >= np.asarray(meta['image_size'], float)).any():
        raise ValueError('spot centres fall outside the staged H&E crop')
    raw_mpp = float(meta['target_mpp'])
    plan = istar_variant_inputs(raw_xy, raw_mpp, args.pixel_size, args.loc_offset_px, args.spot_width_microns)
    shutil.copyfile(staged / 'he-raw.jpg', work / 'he-raw.jpg')
    counts = spatial.X.toarray() if hasattr(spatial.X, 'toarray') else np.asarray(spatial.X)
    pd.DataFrame(counts, index=spatial.obs_names, columns=spatial.var_names).to_csv(work / 'cnts.tsv', sep='\t')
    pd.DataFrame(plan['locs_raw'], index=spatial.obs_names, columns=['x', 'y']).to_csv(work / 'locs-raw.tsv', sep='\t')
    (work / 'gene-names.txt').write_text('\n'.join(spatial.var_names) + '\n')
    (work / 'pixel-size-raw.txt').write_text(f'{raw_mpp}\n')
    (work / 'pixel-size.txt').write_text(f'{args.pixel_size}\n')
    (work / 'radius-raw.txt').write_text(f'{plan["radius_raw"]}\n')
    variant = dict(pixel_size=args.pixel_size, raw_mpp=raw_mpp, scale=plan['scale'], loc_offset_px=args.loc_offset_px,
                   smoothen=not args.no_smoothen, spot_width_microns=args.spot_width_microns, epochs=args.epochs,
                   n_states=args.n_states, staged_image=str(staged), he_raw_sha256=sha256(staged / 'he-raw.jpg'),
                   st=str(args.st), archive_sha256=digest)
    (output / 'variant.json').write_text(json.dumps(variant, indent=2))
    print('variant', json.dumps(variant), flush=True)
    prefix = str(work) + '/'
    seeded = ('import sys,runpy,pytorch_lightning as pl;pl.seed_everything(42,workers=True);'
              "script=sys.argv[1];sys.argv=sys.argv[1:];runpy.run_path(script,run_name='__main__')")
    # upstream extract_features.py has no command-line value for 'no smoothing': call its main with the default
    # arguments and smoothen_method None (the script's own switch)
    unsmoothed = ("import sys,argparse,extract_features as m;"
                  "m.get_args=lambda: argparse.Namespace(prefix=sys.argv[1],device='cuda',reduction_method=None,"
                  "n_components=None,smoothen_method=None,random_weights=False,use_cache=False,no_shift=False,plot=False);"
                  "m.main()")

    def run(*command):
        print('+', ' '.join(command)[:300], flush=True)
        subprocess.run([sys.executable, '-u', *command], cwd=upstream, check=True)

    run(str(upstream / 'rescale.py'), prefix, '--image', '--locs', '--radius')
    run(str(upstream / 'preprocess.py'), prefix, '--image')
    if args.no_smoothen:
        run('-c', unsmoothed, prefix)
    else:
        run(str(upstream / 'extract_features.py'), prefix, '--device=cuda')
    run(str(upstream / 'get_mask.py'), str(work / 'embeddings-hist.pickle'), str(work / 'mask-small.png'))
    run('-c', seeded, str(upstream / 'impute.py'), prefix, f'--epochs={args.epochs}', f'--n-states={args.n_states}',
        '--device=cuda', '--n-jobs=1')
    genes = spatial.var_names.tolist()
    matrix = None
    for j, gene in enumerate(genes):
        with (work / 'cnts-super' / f'{gene}.pickle').open('rb') as handle:
            grid = np.asarray(pickle.load(handle))
        if matrix is None:
            h, w = grid.shape
            matrix = np.empty((h * w, len(genes)), dtype=np.float32)
        assert grid.shape == (h, w)
        matrix[:, j] = grid.ravel()
    rows, cols = np.indices((h, w))
    image_xy = np.column_stack([(cols.ravel() + .5) * 16, (rows.ravel() + .5) * 16])
    transform = dict(meta, resize_scale=float(meta['resize_scale']) * plan['scale'], target_mpp=float(args.pixel_size),
                     image_size=[int(w) * 16, int(h) * 16])       # padded to 256 by upstream preprocess.py
    trained = istar_grid_index(plan['locs_raw'], plan['scale'])
    contains = np.floor(raw_xy[:, ::-1] * plan['scale'] / 16).astype(int)
    variant.update(grid_shape=[int(h), int(w)], radius_px=int((work / 'radius.txt').read_text()),
                   centre_patch_contains_spot_centre=float((trained == contains).all(1).mean()))
    (output / 'variant.json').write_text(json.dumps(variant, indent=2))
    result = ad.AnnData(X=matrix, obs=pd.DataFrame(dict(grid_row=rows.ravel(), grid_col=cols.ravel()),
                                                   index=[f'patch_{i}_{j}' for i, j in zip(rows.ravel(), cols.ravel())]),
                        var=spatial.var.copy(), obsm={'spatial_image': image_xy, 'spatial': from_image(image_xy, transform)})
    result.uns['baseline_reconstruction'] = dict(
        method='iStar', upstream_revision='3cb0e5352a86df337f41c5841d0808da0003457b',
        expression_scale='native_patch_count_like', output_unit='image_patch', grid_shape=np.array([h, w]),
        patch_size_pixels=16, feature_extraction_seed=0, training_seed=42, image_transform=transform,
        config_json=json.dumps(variant))
    result.write_h5ad(output / 'reconstructed.h5ad', compression='gzip')
    print(f'Saved {output / "reconstructed.h5ad"}: {result.shape}', json.dumps(variant), flush=True)
    if args.prune_native:               # the h5ad holds the predictions; the embeddings can be rebuilt
        shutil.rmtree(work / 'cnts-super')
        for name in ('embeddings-hist.pickle', 'embeddings-gene.pickle', 'he-scaled.jpg'):
            (work / name).unlink(missing_ok=True)


def pilot_dir(root, part, name):
    return Path(root) / PILOT_DIR / part / name


def variant_command(root, part, spec, out):
    """Command of one iStar / TESLA variant (spec as in PILOT, with its spot size) writing to `out`."""
    here = Path(__file__).resolve()
    root = Path(root)
    st = root / spec.get('staged', 'staged') / part / f'spot_{spec["spot"]}' / 'xenium_spot_um.h5ad'
    if spec['method'] == 'iStar':
        width = json.loads((root / 'provenance.json').read_text())['parts'][part]['spots'][str(spec['spot'])]['spot_width_microns']
        return ([str(PYTHON['iStar']), '-u', str(here), 'istar-variant',
                 '--st', str(st),
                 '--staged-image', str(root / spec['image'] / part), '--out', str(out), '--pixel-size', str(spec['pixel']),
                 '--loc-offset-px', str(spec['offset']), '--spot-width-microns', str(width), '--prune-native']
                + ([] if spec['smooth'] else ['--no-smoothen']))
    return [str(PYTHON['TESLA']), '-u', str(here), 'wrapper', '--archive', str(ARCHIVE['TESLA']),
            '--config', str(root / 'configs' / f'{part}_spot_{spec["spot"]}_TESLA.yaml'), '--staged-image', str(root / 'staged' / part),
            '--output-dir', str(out), '--neighbors', str(spec['neighbors']), '--tesla-s', str(spec['s']), '--st', str(st)]


def pilot_command(root, part, name):
    return variant_command(root, part, PILOT[name], pilot_dir(root, part, name))


def run_variants(tasks, gpus, tesla_workers):
    """tasks: (label, spec, out, argv). One attempt each; an existing output directory is reported, never overwritten."""
    free = queue.Queue()
    for g in gpus:
        free.put(g)
    cpu = threading.Semaphore(tesla_workers)
    lock = threading.Lock()
    rows = []

    def one(label, spec, out, argv):
        status = out / 'status.json'
        if out.exists():
            old = json.loads(status.read_text()) if status.is_file() else dict(variant=label, status='incomplete directory')
            with lock:
                rows.append(dict(old, skipped=True))
            print('skip', label, old.get('status'), flush=True)
            return
        gpu = None
        if spec['method'] == 'TESLA':
            cpu.acquire()
        else:
            gpu = free.get()
        try:
            out.mkdir(parents=True)
            started = time.time()
            print('start', label, 'gpu', gpu, flush=True)
            with open(out / 'run.log', 'w') as log:
                code = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, env=child_env(gpu, spec['method']),
                                      cwd=str(BI)).returncode
            product = out / 'reconstructed.h5ad'
            row = dict(variant=label, spec=spec, exit_code=code,
                       status='ok' if code == 0 and product.is_file() else 'failed', seconds=round(time.time() - started, 1),
                       gpu=gpu, output=str(product), argv=argv, host=os.uname().nodename,
                       started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(started)))
            status.write_text(json.dumps(row, indent=2))
            with lock:
                rows.append(row)
            print('done', label, row['status'], row['seconds'], 's', flush=True)
        finally:
            if spec['method'] == 'TESLA':
                cpu.release()
            else:
                free.put(gpu)

    threads = [threading.Thread(target=one, args=t) for t in tasks]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    failed = [r for r in rows if r.get('status') != 'ok']
    print('RUN SUMMARY', len(rows), 'runs,', len(failed), 'not ok:', [r.get('variant') for r in failed], flush=True)
    return 1 if failed else 0


def fixed_tasks(root, parts, spots, names):
    tree = Path(root) / FIXED_DIR
    tasks = []
    for part, spot in cases(parts, spots):
        for name in names:
            spec = dict(FIXED[name], spot=spot)
            out = run_dir(tree, part, spot, name)
            tasks.append((f'{case_name(part, spot)}/{name}', spec, out, variant_command(root, part, spec, out)))
    return tasks


def fixed(args):
    tasks = fixed_tasks(args.root, args.parts, args.spots, args.variants or list(FIXED))
    tasks.sort(key=lambda t: t[1]['spot'])          # smallest spots (longest runs) first
    return run_variants(tasks, args.gpus, args.tesla_workers)


def fixed_score(args):
    import pandas as pd
    root = Path(args.root)
    tree = root / FIXED_DIR
    names = args.variants or list(FIXED)
    ev = load_evaluate()
    rows = []
    for part, spot in cases(args.parts, args.spots):
        truth_um = root / 'staged' / part / 'selected_xenium_um.h5ad'
        for name in names:
            out = run_dir(tree, part, spot, name)
            metrics_dir = out / 'metrics'
            if (metrics_dir / 'summary.csv').is_file() and not args.force:
                row = pd.read_csv(metrics_dir / 'summary.csv').iloc[0].to_dict()
            else:
                try:
                    if not (out / 'reconstructed.h5ad').is_file():
                        raise FileNotFoundError(f'no reconstruction: {out}')
                    method = FIXED[name]['method'].lower()
                    row = ev.evaluate(str(truth_um), str(out / 'reconstructed.h5ad'), str(metrics_dir),
                                      sample=case_name(part, spot), method=method, grid_method=method)
                except Exception as exc:        # reported, not retried
                    row = dict(status='evaluation_failed', error=repr(exc)[:500])
            row.update(part=part, spot_size=spot, method_name=name)
            rows.append(row)
            print(json.dumps({k: row.get(k) for k in ('part', 'spot_size', 'method_name', 'status', 'n_evaluated_cells',
                                                      'n_genes', 'PCC', 'SSIM', 'MSE', 'error')}, default=str), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(tree / 'score_status.csv', index=False)
    statuses = []
    for part, spot in cases(args.parts, args.spots):
        for name in names:
            path = run_dir(tree, part, spot, name) / 'status.json'
            if path.is_file():
                st = json.loads(path.read_text())
                statuses.append(dict(part=part, spot_size=spot, method=name, status=st['status'], seconds=st['seconds'],
                                     gpu=st['gpu'], host=st['host'], started_utc=st['started_utc'], spec=json.dumps(st['spec'])))
    pd.DataFrame(statuses).to_csv(tree / 'run_status.csv', index=False)
    summarize_tree(tree, args.data, args.parts, args.spots, names, tree / 'export')
    bad = table[table['status'] != 'completed']
    print('FIXED SCORE SUMMARY', len(table), 'rows,', len(bad), 'not completed', flush=True)
    return 1 if len(bad) else 0


def pilot(args):
    names = args.variants or list(PILOT)
    return run_variants([(n, PILOT[n], pilot_dir(args.root, args.part, n), pilot_command(args.root, args.part, n))
                         for n in names], args.gpus, args.tesla_workers)


def pilot_score(args):
    import pandas as pd
    root = Path(args.root)
    ev = load_evaluate()
    rows = []
    for name in args.variants or list(PILOT):
        spec = PILOT[name]
        truth_um = root / spec.get('staged', 'staged') / args.part / 'selected_xenium_um.h5ad'
        out = pilot_dir(root, args.part, name)
        metrics_dir = out / 'metrics'
        if (metrics_dir / 'summary.csv').is_file() and not args.force:
            row = pd.read_csv(metrics_dir / 'summary.csv').iloc[0].to_dict()
        else:
            try:
                if not (out / 'reconstructed.h5ad').is_file():
                    raise FileNotFoundError(f'no reconstruction: {out}')
                method = spec['method'].lower()
                row = ev.evaluate(str(truth_um), str(out / 'reconstructed.h5ad'), str(metrics_dir),
                                  sample=f'{case_name(args.part, spec["spot"])}_{name}', method=method, grid_method=method)
            except Exception as exc:        # reported, not retried
                row = dict(status='evaluation_failed', error=repr(exc)[:500])
        row.update(variant=name, part=args.part, spot_size=spec['spot'], method_name=spec['method'], spec=json.dumps(spec))
        rows.append(row)
        print(json.dumps({k: row.get(k) for k in ('variant', 'status', 'n_evaluated_cells', 'n_genes', 'PCC', 'SSIM', 'MSE',
                                                  'error')}, default=str), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(root / PILOT_DIR / f'score_status_{args.part}.csv', index=False)
    bad = table[table['status'] != 'completed']
    print('PILOT SCORE SUMMARY', len(table), 'rows,', len(bad), 'not completed', flush=True)
    return 1 if len(bad) else 0


# ---------------------------------------------------------------- run
def child_env(gpu, method):
    e = dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0', PYTHONHASHSEED='42', PYTHONUNBUFFERED='1')
    e.pop('CONDA_PREFIX', None)
    e.pop('PYTHONPATH', None)
    e['CUDA_VISIBLE_DEVICES'] = '' if gpu is None else str(gpu)
    if method == 'Spotiphy':            # as scripts/tier1_sst_spotiphy.py
        e.update(CUBLAS_WORKSPACE_CONFIG=':4096:8', OMP_NUM_THREADS='8', OPENBLAS_NUM_THREADS='8', MKL_NUM_THREADS='8')
    return e


def command(root, data, part, spot, method):
    here = Path(__file__).resolve()
    if method in ('TESLA', 'iStar'):
        return [str(PYTHON[method]), '-u', str(here), 'wrapper', '--archive', str(ARCHIVE[method]),
                '--config', str(Path(root) / 'configs' / f'{part}_spot_{spot}_{method}.yaml'),
                '--staged-image', str(Path(root) / 'staged' / part)]
    src = Path(data) / f'cut_{part}'
    return [str(PYTHON['Spotiphy']), '-u', str(here.parent / 'baselines_qz' / 'spotiphy_sim2real.py'),
            '--st', str(src / f'spot_{spot}' / 'xenium_spot.h5ad'), '--ref', str(src / 'real_sc_ref_all.h5ad'),
            '--out', str(run_dir(root, part, spot, 'Spotiphy')), '--sample', case_name(part, spot)]


def run(args):
    root = Path(args.root)
    todo = [(p, s, m) for p, s in cases(args.parts, args.spots) for m in args.methods if m != 'Raw']
    gpus = queue.Queue()
    for g in args.gpus:
        gpus.put(g)
    cpu = threading.Semaphore(args.tesla_workers)
    lock = threading.Lock()
    rows = []

    def one(part, spot, method):
        out = run_dir(root, part, spot, method)
        status = out / 'status.json'
        if status.is_file():
            old = json.loads(status.read_text())
            if old.get('status') == 'ok' or not args.retry_failed:
                with lock:
                    rows.append(dict(old, skipped=True))
                print('skip', case_name(part, spot), method, old.get('status'), flush=True)
                return
            shutil.move(str(out), str(out.with_name(f'{method}.failed-{time.strftime("%Y%m%dT%H%M%S", time.gmtime())}')))
        gpu = None
        if method == 'TESLA':
            cpu.acquire()
        else:
            gpu = gpus.get()
        try:
            out.mkdir(parents=True, exist_ok=True)
            argv = command(root, args.data, part, spot, method)
            started = time.time()
            print('start', case_name(part, spot), method, 'gpu', gpu, flush=True)
            with open(out / 'run.log', 'w') as log:
                code = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, env=child_env(gpu, method),
                                      cwd=str(BI)).returncode
            product = out / ('ST_decomposition.h5ad' if method == 'Spotiphy' else 'reconstructed.h5ad')
            row = dict(sample=case_name(part, spot), part=part, spot_size=spot, method=method, exit_code=code,
                       status='ok' if code == 0 and product.is_file() else 'failed', seconds=round(time.time() - started, 1),
                       gpu=gpu, output=str(product), argv=argv, host=os.uname().nodename,
                       started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(started)))
            status.write_text(json.dumps(row, indent=2))
            with lock:
                rows.append(row)
            print('done', row['sample'], method, row['status'], row['seconds'], 's', flush=True)
        finally:
            if method == 'TESLA':
                cpu.release()
            else:
                gpus.put(gpu)

    threads = [threading.Thread(target=one, args=t) for t in todo]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    failed = [r for r in rows if r.get('status') != 'ok']
    print('RUN SUMMARY', len(rows), 'tasks,', len(failed), 'not ok:', [(r['sample'], r['method']) for r in failed], flush=True)
    return 1 if failed else 0


# ---------------------------------------------------------------- score
def load_evaluate():
    if sha256(ARCHIVE['evaluate']) != ARCHIVE_SHA256['evaluate'] or sha256(ARCHIVE['metrics']) != ARCHIVE_SHA256['metrics']:
        raise ValueError('archived evaluate.py or metrics.py changed')
    spec = importlib.util.spec_from_file_location('archived_sim2real_evaluate', ARCHIVE['evaluate'])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source = Path(sys.modules[module.compute_metric.__module__].__file__).resolve()
    if sha256(source) != ARCHIVE_SHA256['metrics']:
        raise ValueError(f'compute_metric was imported from {source}, not from the pinned metrics.py')
    return module


def summary_row(metrics, **fields):
    import numpy as np
    row = dict(fields, status='completed', n_genes=len(metrics), protocol='current_REVISE_reconstruction_not_held_out')
    for metric in ('PCC', 'SSIM', 'MSE'):
        values = metrics[metric].to_numpy(float)
        finite = np.isfinite(values)
        row[metric] = float(values[finite].mean()) if finite.any() else float('nan')
        row[f'n_finite_{metric}'] = int(finite.sum())
    return row


def score_spotiphy(ev, truth_path, spot_path, decomposition_path, out, sample):
    """Archived run_spotiphy.py evaluation: truth row = first cell of the decomposed cell's spot, genes intersected
    before compute_metric (so normalize_total runs on the shared genes), adata_process=False, normalize=True."""
    import logging
    import anndata as ad
    import pandas as pd
    truth = ad.read_h5ad(truth_path)
    spot = ad.read_h5ad(spot_path)
    decomposed = ad.read_h5ad(decomposition_path)
    first = spotiphy_pairs(decomposed.obs['spot_name'].astype(str).to_numpy(), spot.uns['all_cells_in_spot'])
    rows = truth.obs_names.get_indexer(first)
    if (rows < 0).any():
        raise ValueError('a paired truth cell is not in the truth')
    genes = truth.var_names.intersection(decomposed.var_names)
    truth_eval = truth[rows, genes].copy()
    truth_eval.obs_names_make_unique()
    metrics = ev.compute_metric(truth_eval, decomposed[:, genes].copy(), logging.getLogger('baseline_metrics'),
                                adata_process=False, gene_list=None, normalize=True)
    out.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(out / 'per_gene_metrics.csv', index=False)
    row = summary_row(metrics, sample=sample, method='spotiphy', n_gt_cells=int(truth.n_obs),
                      n_pred_cells=int(decomposed.n_obs), n_evaluated_cells=int(decomposed.n_obs),
                      n_distinct_truth_cells=int(pd.unique(first).size), n_native_units=int(decomposed.n_obs),
                      native_output_unit='decomposed_cell_in_spot', sampling='first_truth_cell_of_spot',
                      prediction=str(decomposition_path), expression_scale='spotiphy_decomposition')
    pd.DataFrame([row]).to_csv(out / 'summary.csv', index=False)
    return row


def score(args):
    import anndata as ad
    import pandas as pd
    root = Path(args.root)
    ev = load_evaluate()
    rows = []
    for part, spot in cases(args.parts, args.spots):
        truth_um = root / 'staged' / part / 'selected_xenium_um.h5ad'
        for method in args.methods:
            out = run_dir(root, part, spot, method)
            metrics_dir = out / 'metrics'
            sample = case_name(part, spot)
            if (metrics_dir / 'summary.csv').is_file() and not args.force:
                rows.append(pd.read_csv(metrics_dir / 'summary.csv').iloc[0].to_dict())
                continue
            try:
                if method == 'Raw':
                    out.mkdir(parents=True, exist_ok=True)
                    prediction = raw_cell_prediction(ad.read_h5ad(root / 'staged' / part / f'spot_{spot}' / 'xenium_spot_um.h5ad'),
                                                     ad.read_h5ad(truth_um))
                    prediction.write_h5ad(out / 'reconstructed.h5ad', compression='gzip')
                    row = ev.evaluate(str(truth_um), str(out / 'reconstructed.h5ad'), str(metrics_dir), sample=sample, method='raw')
                elif method in ('TESLA', 'iStar'):
                    if not (out / 'reconstructed.h5ad').is_file():
                        raise FileNotFoundError(f'no reconstruction: {out}')
                    row = ev.evaluate(str(truth_um), str(out / 'reconstructed.h5ad'), str(metrics_dir), sample=sample,
                                      method=method.lower(), grid_method=method.lower())
                else:
                    if not (out / 'ST_decomposition.h5ad').is_file():
                        raise FileNotFoundError(f'no decomposition: {out}')
                    src = Path(args.data) / f'cut_{part}'
                    row = score_spotiphy(ev, src / 'selected_xenium.h5ad', src / f'spot_{spot}' / 'xenium_spot.h5ad',
                                         out / 'ST_decomposition.h5ad', metrics_dir, sample)
            except Exception as exc:        # reported, not retried
                row = dict(sample=sample, method=method.lower(), status='evaluation_failed', error=repr(exc)[:500])
            row.update(part=part, spot_size=spot, method_name=method)
            rows.append(row)
            print(json.dumps({k: row.get(k) for k in ('sample', 'method_name', 'status', 'n_evaluated_cells', 'n_genes',
                                                      'PCC', 'SSIM', 'MSE', 'error')}, default=str), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(root / 'score_status.csv', index=False)
    bad = table[table['status'] != 'completed']
    print('SCORE SUMMARY', len(table), 'rows,', len(bad), 'not completed', flush=True)
    return 1 if len(bad) else 0


# ---------------------------------------------------------------- checks
def check(args):
    import logging
    import anndata as ad
    import pandas as pd
    root = Path(args.root)
    out = root / 'checks'
    out.mkdir(parents=True, exist_ok=True)
    ev = load_evaluate()
    report = {}
    truth = ad.read_h5ad(root / 'staged' / 'part1' / 'selected_xenium_um.h5ad')
    same = ev.compute_metric(truth, truth.copy(), logging.getLogger('check'), **METRIC_KW)
    report['truth_vs_truth'] = dict(PCC_min=float(same['PCC'].min()), SSIM_min=float(same['SSIM'].min()),
                                    MSE_max=float(same['MSE'].max()), n_genes=len(same))
    published = pd.read_csv(P1_REGRESSION / 'summary.csv').set_index('method')
    truth_p1 = BI / 'raw_data/P1CRC/spot/part1/selected_xenium.h5ad'
    for method in ('tesla', 'istar'):
        prediction = P1_REGRESSION / 'P1CRC_part1_spot_100' / method / 'reconstructed.h5ad'
        row = ev.evaluate(str(truth_p1), str(prediction), str(out / f'P1CRC_part1_spot_100_{method}'),
                          sample='P1CRC_part1_spot_100', method=method, grid_method=method)
        report[f'P1CRC_{method}'] = {m: dict(now=row[m], published=float(published.at[method, m]),
                                             abs_diff=abs(row[m] - float(published.at[method, m])))
                                     for m in ('PCC', 'SSIM', 'MSE')}
    # the published P1CRC scores came from another interpreter (numpy / scipy builds differ): compare to 1e-6
    ok = (report['truth_vs_truth']['PCC_min'] > 1 - 1e-9 and report['truth_vs_truth']['MSE_max'] < 1e-12
          and all(v['abs_diff'] < 1e-6 for k in ('P1CRC_tesla', 'P1CRC_istar') for v in report[k].values()))
    report['ok'] = bool(ok)
    (out / 'scorer_checks.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2), flush=True)
    return 0 if ok else 1


# ---------------------------------------------------------------- summarize
def notebook_hvgs(spot_path, genes, n_top=50):
    """Gene choice of reproduce/benchmark/spot.ipynb get_genes(gene_type='HVG')."""
    import scanpy as sc
    adata = sc.read(spot_path)
    adata = adata[:, [g for g in genes if g in adata.var_names]].copy()
    sc.pp.filter_genes(adata, min_cells=1)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.highly_variable_genes(adata, flavor='seurat_v3', n_top_genes=n_top)
    return adata.var[adata.var['highly_variable']].index.tolist()


def export_notebook(per_gene, path):
    """metrics_normalized.csv as spot.ipynb reads it: first column the gene, then PCC / SSIM / MSE."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = ['Gene', 'PCC', 'SSIM', 'MSE'] + [c for c in ('NRMSE',) if c in per_gene.columns]
    per_gene[columns].to_csv(path, index=False)
    return path


def summarize(args):
    root = Path(args.root)
    summarize_tree(root, args.data, args.parts, args.spots, args.methods, root / 'export', notebook=True)


def revise_case_dir(root, part, spot):
    return Path(root) / REVISE_DIR / 'output' / 'spot_size' / 'P2CRC' / f'cut_{part}' / str(spot)


def revise_cell_prediction(svc, truth):
    """The REVISE sc-SVC on the truth cells: rows in truth order, cells REVISE did not output dropped, truth coordinates
    attached (the evaluator requires them to be equal)."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    ids = pd.Index(svc.obs_names.astype(str))
    if ids.has_duplicates:
        raise ValueError('duplicated cell ids in the REVISE output')
    where = ids.get_indexer(truth.obs_names.astype(str))
    keep = where >= 0
    out = ad.AnnData(X=svc.X[where[keep]].copy(), obs=svc.obs.iloc[where[keep]].copy(), var=pd.DataFrame(index=svc.var_names.copy()),
                     obsm={'spatial': np.asarray(truth.obsm['spatial'])[keep].copy()})
    out.obs_names = truth.obs_names[keep].copy()
    out.uns['baseline_reconstruction'] = dict(
        method='REVISE', output_unit='truth_cell_sc_SVC', expression_scale='normalised_to_1e4',
        n_input_cells=int(truth.n_obs), n_cells_not_in_output=int((~keep).sum()),
        n_output_cells_not_in_truth=int(svc.n_obs - keep.sum()))
    return out


def revise_score(args):
    import anndata as ad
    import numpy as np
    import pandas as pd
    root = Path(args.root)
    tree = root / REVISE_DIR
    ev = load_evaluate()
    rows = []
    for part, spot in cases(args.parts, args.spots):
        case = revise_case_dir(root, part, spot)
        out = run_dir(tree, part, spot, 'REVISE')
        sample = case_name(part, spot)
        truth_um = root / 'staged' / part / 'selected_xenium_um.h5ad'
        try:
            source = next((case / name for name in REVISE_OUTPUTS if (case / name).is_file()), None)
            if source is None:
                raise FileNotFoundError(f'no REVISE output in {case}')
            if not (out / 'metrics' / 'summary.csv').is_file() or args.force:
                out.mkdir(parents=True, exist_ok=True)
                revise_cell_prediction(ad.read_h5ad(source), ad.read_h5ad(truth_um)).write_h5ad(out / 'reconstructed.h5ad', compression='gzip')
                row = ev.evaluate(str(truth_um), str(out / 'reconstructed.h5ad'), str(out / 'metrics'), sample=sample, method='revise')
            else:
                row = pd.read_csv(out / 'metrics' / 'summary.csv').iloc[0].to_dict()
            row.update(source=str(source), source_sha256=sha256(source))
            own = case / 'metrics_normalized.csv'          # what the benchmark CLI itself scored
            if own.is_file():
                theirs = pd.read_csv(own)
                theirs = theirs.rename(columns={theirs.columns[0]: 'Gene'}) if 'Gene' not in theirs.columns else theirs
                both = pd.read_csv(out / 'metrics' / 'per_gene_metrics.csv').merge(theirs, on='Gene', suffixes=('', '_cli'))
                row.update(cli_n_genes=len(theirs), cli_common_genes=len(both),
                           **{f'cli_max_abs_diff_{m}': float(np.nanmax(np.abs(both[m] - both[f'{m}_cli']))) for m in ('PCC', 'SSIM', 'MSE')},
                           **{f'cli_{m}': float(theirs[m].mean()) for m in ('PCC', 'SSIM', 'MSE')})
            plain = case / 'metrics' / 'sc_svc_dec_metrics_normalized.csv'      # the sc-SVC before graph aggregation
            if plain.is_file():
                table = pd.read_csv(plain, index_col=0)
                row.update({f'cli_no_graphagg_{m}': float(table[m].mean()) for m in ('PCC', 'SSIM', 'MSE')})
            manifest = case / 'provenance.json'
            if manifest.is_file():
                row['cli_provenance_sha256'] = sha256(manifest)
                row['runtime_seed'] = json.loads(manifest.read_text()).get('runtime_seed')
        except Exception as exc:        # reported, not retried
            row = dict(sample=sample, method='revise', status='evaluation_failed', error=repr(exc)[:500])
        row.update(part=part, spot_size=spot, method_name='REVISE')
        rows.append(row)
        print(json.dumps({k: row.get(k) for k in ('sample', 'status', 'n_evaluated_cells', 'n_gt_cells', 'n_genes', 'PCC', 'SSIM',
                                                  'MSE', 'cli_PCC', 'cli_max_abs_diff_PCC', 'error')}, default=str), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(tree / 'score_status.csv', index=False)
    sources = {m: (root / t, name) for m, (t, name) in MAIN_V2.items()}
    sources['REVISE'] = (tree, 'REVISE')
    summarize_tree(root, args.data, args.parts, args.spots, ('REVISE',) + METHODS, tree / 'export', notebook=True, sources=sources)
    bad = table[table['status'] != 'completed']
    print('REVISE SCORE SUMMARY', len(table), 'rows,', len(bad), 'not completed', flush=True)
    return 1 if len(bad) else 0


def main_v2(args):
    root = Path(args.root)
    summarize_tree(root, args.data, args.parts, args.spots, args.methods, root / MAIN_V2_DIR, notebook=True,
                   sources={m: (root / tree, name) for m, (tree, name) in MAIN_V2.items()})


def summarize_tree(root, data, parts, spots, methods, out, notebook=False, sources=None):
    """Tables of one runs/ tree: long.csv, case_summary.csv, method_by_spot_size.csv, method_overall.csv.
    sources: {method: (tree, run name)} for the methods whose runs live in another tree under another name."""
    import numpy as np
    import pandas as pd
    root, out = Path(root), Path(out)
    out.mkdir(exist_ok=True)
    long, case_rows = [], []
    hvg_error = None
    for part, spot in cases(parts, spots):
        spot_path = Path(data) / f'cut_{part}' / f'spot_{spot}' / 'xenium_spot.h5ad'
        for method in methods:
            tree, name = (sources or {}).get(method, (root, method))
            metrics_dir = run_dir(tree, part, spot, name) / 'metrics'
            base = dict(patient='P2CRC', part=part, spot_size=spot, method=method)
            if not (metrics_dir / 'per_gene_metrics.csv').is_file():
                case_rows.append(dict(base, status='missing'))
                continue
            per_gene = pd.read_csv(metrics_dir / 'per_gene_metrics.csv')
            summary = pd.read_csv(metrics_dir / 'summary.csv').iloc[0]
            long.append(per_gene[['Gene', 'PCC', 'SSIM', 'MSE']].assign(**base))
            if notebook:
                export_notebook(per_gene, out / 'spot_sr_baseline' / part / f'{spot}_{NOTEBOOK_ID[method]}' / 'metrics_normalized.csv')
            row = dict(base, status='completed', n_evaluated_cells=int(summary['n_evaluated_cells']),
                       n_truth_cells=int(summary['n_gt_cells']), n_genes=len(per_gene), sampling=summary['sampling'])
            for metric in ('PCC', 'SSIM', 'MSE'):
                values = per_gene[metric].to_numpy(float)
                row[f'{metric}_all_genes'] = float(np.nanmean(values)) if np.isfinite(values).any() else np.nan
                row[f'{metric}_n_finite'] = int(np.isfinite(values).sum())
            if hvg_error is None:
                try:
                    hvgs = notebook_hvgs(spot_path, per_gene['Gene'].tolist())
                    picked = per_gene.set_index('Gene').loc[hvgs]
                    row.update({f'{m}_hvg50': float(picked[m].mean()) for m in ('PCC', 'SSIM', 'MSE')}, n_hvg=len(hvgs))
                except ImportError as exc:
                    hvg_error = repr(exc)
            if sources:
                row['run'] = str(metrics_dir.parent.relative_to(root))
            case_rows.append(row)
    case = pd.DataFrame(case_rows)
    case.to_csv(out / 'case_summary.csv', index=False)
    done = case[case['status'] == 'completed']
    if long:
        pd.concat(long, ignore_index=True)[['patient', 'part', 'spot_size', 'method', 'Gene', 'PCC', 'SSIM', 'MSE']].to_csv(
            out / 'long.csv', index=False)
    value_columns = [c for c in done.columns if c.endswith('_all_genes') or c.endswith('_hvg50')]
    if len(done):
        by_spot = done.groupby(['method', 'spot_size'])[value_columns].mean().reset_index()
        by_spot.insert(2, 'n_parts', done.groupby(['method', 'spot_size']).size().to_numpy())
        by_spot.to_csv(out / 'method_by_spot_size.csv', index=False)
        overall = done.groupby('method')[value_columns].mean().reset_index()
        overall.insert(1, 'n_cases', done.groupby('method').size().to_numpy())
        overall.to_csv(out / 'method_overall.csv', index=False)
        print(by_spot.to_string(index=False), flush=True)
        print(overall.to_string(index=False), flush=True)
    note = dict(n_rows=len(case), n_completed=int(len(done)), hvg_error=hvg_error,
                notebook_method_ids=NOTEBOOK_ID, metric_kwargs=METRIC_KW)
    if sources:
        note['sources'] = {m: str(run_dir(tree, '<part>', '<spot>', name)) for m, (tree, name) in sources.items()}
    (out / 'summary_note.json').write_text(json.dumps(note, indent=2))
    print('SUMMARIZE', json.dumps(note), flush=True)


# ---------------------------------------------------------------- published values (Zenodo 21921802)
PUBLISHED_ID = {1: 'TESLA', 2: 'Spotiphy', 3: 'iStar', 4: 'REVISE'}


def read_published(archive):
    """Per-gene tables of spot_sr_baseline.zip (reproduced benchmark results): <part>/<spot>_<id>/metrics_normalized.csv."""
    import io
    import re
    import zipfile
    import pandas as pd
    frames = []
    with zipfile.ZipFile(archive) as z:
        for name in z.namelist():
            m = re.fullmatch(r'spot_sr_baseline/(part\d)/(\d+)_(\d)/metrics_normalized\.csv', name)
            if m and int(m.group(3)) in PUBLISHED_ID:
                table = pd.read_csv(io.BytesIO(z.read(name)))
                if 'Gene' not in table.columns:
                    table = table.rename(columns={table.columns[0]: 'Gene'})
                frames.append(table[['Gene', 'PCC', 'SSIM', 'MSE']].assign(
                    patient='P2CRC', part=m.group(1), spot_size=int(m.group(2)), method=PUBLISHED_ID[int(m.group(3))]))
    return pd.concat(frames, ignore_index=True)


def compare_published(new_long, published_long):
    """Per case and method: means over each table's own genes, and over the genes both tables score."""
    import pandas as pd
    keys = ['part', 'spot_size', 'method']
    rows = []
    for key, new in new_long.groupby(keys):
        old = published_long[(published_long[keys] == pd.Series(key, index=keys)).all(axis=1)]
        row = dict(zip(keys, key), n_genes_new=new['Gene'].nunique(), n_genes_published=old['Gene'].nunique())
        if len(old):
            both = new.merge(old, on='Gene', suffixes=('_new', '_published'))
            row['n_genes_common'] = len(both)
            for metric in ('PCC', 'SSIM', 'MSE'):
                row[f'{metric}_new'] = new[metric].mean()
                row[f'{metric}_published'] = old[metric].mean()
                row[f'{metric}_new_common'] = both[f'{metric}_new'].mean()
                row[f'{metric}_published_common'] = both[f'{metric}_published'].mean()
        else:
            for metric in ('PCC', 'SSIM', 'MSE'):
                row[f'{metric}_new'] = new[metric].mean()
        rows.append(row)
    return pd.DataFrame(rows)


def with_published_revise(new_long, published_long, hvgs=None):
    """Main table with the published REVISE beside the new methods, per case, on several gene sets:
    own (each method's scored genes), revise_genes (the genes the published REVISE table has), common (the genes
    every method scores with a finite PCC) and hvg50_revise_genes (hvgs: {'<part>_<spot>': genes}, the notebook's 50
    HVGs among the published REVISE genes). Means skip NaN, as the published notebook does."""
    import pandas as pd
    revise = published_long[published_long['method'] == 'REVISE'].assign(method='REVISE (published)')
    everything = pd.concat([new_long, revise], ignore_index=True)
    rows = []
    for (part, spot), block in everything.groupby(['part', 'spot_size']):
        revise_genes = set(block.loc[block['method'] == 'REVISE (published)', 'Gene'])
        finite = block.dropna(subset=['PCC'])
        common = set.intersection(*(set(g['Gene']) for _, g in finite.groupby('method')))
        sets = dict(own=None, revise_genes=revise_genes, common=common)
        if hvgs is not None:
            sets['hvg50_revise_genes'] = set(hvgs[f'{part}_{spot}'])
        for method, table in block.groupby('method'):
            for name, genes in sets.items():
                picked = table if genes is None else table[table['Gene'].isin(genes)]
                rows.append(dict(part=part, spot_size=spot, method=method, gene_set=name, n_genes=len(picked),
                                 n_finite_PCC=int(picked['PCC'].notna().sum()),
                                 **{m: float(picked[m].mean()) for m in ('PCC', 'SSIM', 'MSE')}))
    return pd.DataFrame(rows)


def published(args):
    import pandas as pd
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    old = read_published(args.archive)
    new = pd.read_csv(args.long)
    old.to_csv(out / 'published_long.csv', index=False)
    old.groupby(['method', 'part', 'spot_size']).agg(n_genes=('Gene', 'nunique'), PCC=('PCC', 'mean'), SSIM=('SSIM', 'mean'),
                                                     MSE=('MSE', 'mean')).reset_index().to_csv(out / 'published_case_summary.csv', index=False)
    table = compare_published(new, old)
    table.to_csv(out / 'new_vs_published_by_case.csv', index=False)
    numeric = [c for c in table.columns if c.split('_')[0] in ('PCC', 'SSIM', 'MSE')]
    table.groupby(['method', 'spot_size'])[numeric].mean().reset_index().to_csv(out / 'new_vs_published_by_spot_size.csv', index=False)
    # every method on one gene set: the genes scored for all methods (new) and REVISE (published) in that case
    genes = pd.concat([new.assign(source='new'), old[old['method'] == 'REVISE'].assign(source='published')])
    genes['column'] = genes['method'] + '_' + genes['source']
    rows = []
    for (part, spot), block in genes.groupby(['part', 'spot_size']):
        wide = block.pivot(index='Gene', columns='column', values='PCC').dropna()
        for metric in ('PCC', 'SSIM', 'MSE'):
            values = block.pivot(index='Gene', columns='column', values=metric).loc[wide.index]
            rows.append(dict(part=part, spot_size=spot, metric=metric, n_genes=len(wide), **values.mean().to_dict()))
    pd.DataFrame(rows).to_csv(out / 'common_genes_by_case.csv', index=False)
    hvgs = json.loads(Path(args.hvg).read_text())['hvgs'] if args.hvg else None
    case = with_published_revise(new, old, hvgs)
    case.to_csv(out / 'main_with_revise_by_case.csv', index=False)
    keys = ['gene_set', 'method', 'spot_size']
    by_spot = case.groupby(keys, sort=False)[['n_genes', 'PCC', 'SSIM', 'MSE']].mean().reset_index()
    by_spot.insert(3, 'n_parts', case.groupby(keys, sort=False).size().to_numpy())
    by_spot.to_csv(out / 'main_with_revise_by_spot_size.csv', index=False)
    overall = case.groupby(keys[:2], sort=False)[['n_genes', 'PCC', 'SSIM', 'MSE']].mean().reset_index()
    overall.insert(2, 'n_cases', case.groupby(keys[:2], sort=False).size().to_numpy())
    overall.to_csv(out / 'main_with_revise_overall.csv', index=False)
    print('PUBLISHED', len(old), 'rows;', len(table), 'case-method rows compared', flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)

    def common(p, methods=None):
        p.add_argument('--root', default=str(ROOT))
        p.add_argument('--data', default=str(DATA))
        p.add_argument('--parts', nargs='+', default=list(PARTS))
        p.add_argument('--spots', nargs='+', type=int, default=list(SPOTS))
        if methods:
            p.add_argument('--methods', nargs='+', default=list(methods), choices=METHODS)

    p = sub.add_parser('stage'); common(p)
    p.add_argument('--alignment', default=str(ROOT / 'raw_data/P2CRC/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_he_imagealignment.csv'))
    p = sub.add_parser('wrapper')
    p.add_argument('--archive', required=True); p.add_argument('--config', required=True); p.add_argument('--staged-image', required=True)
    p.add_argument('--output-dir', help='TESLA pilot: write here instead of the config output directory')
    p.add_argument('--neighbors', type=int, help='TESLA pilot: num_nbs')
    p.add_argument('--tesla-s', type=float, help='TESLA pilot: histology weight s of tesla.imputation (archived: 1)')
    p.add_argument('--st', help='pilot: another spot file than the config names')
    for name in ('fixed', 'fixed-score'):
        p = sub.add_parser(name); common(p)
        p.add_argument('--variants', nargs='+', choices=list(FIXED))
        if name == 'fixed':
            p.add_argument('--gpus', nargs='+', required=True, help='one iStar job at a time per entry; repeat an index to share a GPU')
            p.add_argument('--tesla-workers', type=int, default=8)
        else:
            p.add_argument('--force', action='store_true')
    p = sub.add_parser('control-stage')
    p.add_argument('--root', default=str(ROOT)); p.add_argument('--parts', nargs='+', default=['part1'])
    p.add_argument('--spots', nargs='+', type=int, default=[50, 100, 200])
    p = sub.add_parser('istar-variant')
    p.add_argument('--st', required=True); p.add_argument('--staged-image', required=True); p.add_argument('--out', required=True)
    p.add_argument('--pixel-size', type=float, default=TARGET_MPP, help='um/px handed to upstream rescale.py')
    p.add_argument('--loc-offset-px', type=float, default=0.0, help='shift of the spot centres, in rescaled pixels')
    p.add_argument('--spot-width-microns', type=float, required=True)
    p.add_argument('--epochs', type=int, default=400); p.add_argument('--n-states', type=int, default=5)
    p.add_argument('--no-smoothen', action='store_true'); p.add_argument('--prune-native', action='store_true')
    for name in ('pilot', 'pilot-score'):
        p = sub.add_parser(name)
        p.add_argument('--root', default=str(ROOT)); p.add_argument('--part', default='part1', choices=PARTS)
        p.add_argument('--variants', nargs='+', choices=list(PILOT))
        if name == 'pilot':
            p.add_argument('--gpus', nargs='+', required=True); p.add_argument('--tesla-workers', type=int, default=4)
        else:
            p.add_argument('--force', action='store_true')
    p = sub.add_parser('run'); common(p, ('TESLA', 'iStar', 'Spotiphy'))
    p.add_argument('--gpus', nargs='+', required=True, help='GPU indices; one iStar / Spotiphy job at a time on each')
    p.add_argument('--tesla-workers', type=int, default=4)
    p.add_argument('--retry-failed', action='store_true', help='set a failed case aside and run it again')
    p = sub.add_parser('score'); common(p, METHODS)
    p.add_argument('--force', action='store_true')
    p = sub.add_parser('check'); common(p)
    p = sub.add_parser('summarize'); common(p, METHODS)
    p = sub.add_parser('revise-score', help='score the REVISE rerun (revise_v2/) and write the five-method tables'); common(p)
    p.add_argument('--force', action='store_true')
    p = sub.add_parser('main-v2', help='main table with iStar_aligned and TESLA_s0.03_n10 (export_v2/)'); common(p, METHODS)
    p = sub.add_parser('published', help='local: compare long.csv with the Zenodo spot_sr_baseline.zip tables')
    p.add_argument('--long', required=True); p.add_argument('--archive', required=True); p.add_argument('--out', required=True)
    p.add_argument('--hvg', help='hvg50_published_revise_genes.json: adds the hvg50_revise_genes gene set to main_with_revise_*.csv')
    args = parser.parse_args(argv)
    return {'stage': stage, 'wrapper': wrapper, 'run': run, 'score': score, 'check': check, 'summarize': summarize, 'main-v2': main_v2, 'revise-score': revise_score,
            'published': published, 'istar-variant': istar_variant, 'pilot': pilot, 'pilot-score': pilot_score,
            'control-stage': control_stage, 'fixed': fixed, 'fixed-score': fixed_score}[args.command](args)


if __name__ == '__main__':
    raise SystemExit(main())
