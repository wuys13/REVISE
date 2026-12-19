#!/usr/bin/env python3
"""Spotiphy 0.1.3 on a Tier 1 Visium slice: nucleus segmentation -> deconvolution -> decomposition -> single cells.

Follows the published Spotiphy workflow with the package's own functions:
  1. register the delivered spots to the Space Ranger full-resolution pixels (affine least squares, two-pixel test, as
     tier1_visium_image_baseline.py) and map them onto the given image with the Space Ranger scale factor;
  2. crop the image to the spot extent plus --margin-um; optionally resample to --resample-um um/px (degraded images);
  3. spotiphy.segmentation.Segmentation (StarDist 2D_versatile_he, prob 0.2, nms 0.5, spot radius from the Space Ranger
     spot diameter) gives the nuclei and the number of nuclei in each spot; StarDist runs on CPU;
  4. spotiphy.initialization / marker_selection (same parameters as the archived REVISE adapter run_spotiphy.py) /
     construct_sc_ref / estimation_proportion (GPU) give the cell-type proportions of each spot;
  5. spotiphy.deconvolution.decomposition with n_cell = nuclei per spot gives one expression profile per cell, and
     assign_type_spot gives each nucleus in a spot a cell type; every decomposed cell is placed at a nucleus of its spot
     and type (counts match by construction). Nuclei outside spots get no expression and are not output; neither
     are the nuclei of a spot without counts (Spotiphy's per-spot scaling is undefined there).
Output: reconstructed.h5ad, cells x genes, X = Spotiphy decomposition (per-cell total 1e6, i.e. 'normalized' scale),
obs Spotiphy_type / spot_name, obsm['spatial'] in the delivered coordinate units, obsm['spatial_image'] in crop pixels.
The image tier ('native' <= --native-mpp-max um/px, else 'degraded') is recorded. --segment-only stops after step 3.
"""
import argparse, json, os, sys, time, traceback
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')
p = argparse.ArgumentParser()
p.add_argument('--sample', required=True); p.add_argument('--st', required=True); p.add_argument('--out', required=True)
p.add_argument('--ref'); p.add_argument('--label', default='Level1', help='reference broad cell-type column')
p.add_argument('--positions', required=True); p.add_argument('--scalefactors', required=True); p.add_argument('--image', required=True)
p.add_argument('--image-scale-key'); p.add_argument('--spot-diameter-um', type=float, default=55.0)
p.add_argument('--min-cells-per-type', type=int, default=2, help='drop reference types smaller than this');
p.add_argument('--native-mpp-max', type=float, default=1.0); p.add_argument('--margin-um', type=float, default=100.0)
p.add_argument('--resample-um', type=float, default=0.0, help='resample the crop to this um/px before StarDist (degraded hires / CytAssist images)')
p.add_argument('--prob-thresh', type=float, default=0.2); p.add_argument('--nms-thresh', type=float, default=0.5)
p.add_argument('--tile-px', type=int, default=2048)
p.add_argument('--n-epoch', type=int, default=8000); p.add_argument('--seed', type=int, default=42)
p.add_argument('--segment-only', action='store_true')
a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
record = dict(method='Spotiphy', sample=a.sample, config=vars(a), started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))


def finish(status, **extra):
    record.update(status=status, finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), **extra)
    (out / 'run_record.json').write_text(json.dumps(record, indent=2, default=str))


POSITION_COLUMNS = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres']

try:
    import numpy as np, pandas as pd, anndata as ad
    t0 = time.time()
    np.random.seed(a.seed)
    # ---- 1. registration
    st = ad.read_h5ad(a.st)
    st.var_names_make_unique()
    codes = pd.Index(st.obs_names.astype(str)).str.extract(r'([ACGT]{16}-[0-9]+)$', expand=False)
    if codes.isna().any() or not codes.is_unique:
        raise ValueError('observation IDs do not map uniquely to Visium barcodes')
    head = pd.read_csv(a.positions, nrows=1, header=None).iloc[0].astype(str).tolist()
    table = (pd.read_csv(a.positions, dtype={'barcode': str}) if 'barcode' in head else
             pd.read_csv(a.positions, header=None, names=POSITION_COLUMNS, dtype={'barcode': str})).set_index('barcode')
    sel = table.loc[codes.to_numpy()]
    if not sel['in_tissue'].eq(1).all():
        raise ValueError('the delivered spot axis includes off-tissue barcodes')
    xy = np.asarray(st.obsm['spatial'], dtype=float)[:, :2]
    full = sel[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    design = np.column_stack((xy, np.ones(len(xy))))
    fit, _, rank, _ = np.linalg.lstsq(design, full, rcond=None)
    residual = np.linalg.norm(design @ fit - full, axis=1)
    if rank != 3 or residual.max() > 2:
        raise ValueError(f'registration fails the two-pixel test: {residual.max():.3f}')
    sf = json.loads(Path(a.scalefactors).read_text())
    scale = float(sf[a.image_scale_key]) if a.image_scale_key else 1.0
    from scipy.spatial import cKDTree       # um/px from the 100 um spot pitch (spot_diameter_fullres varies by release)
    full_mpp = 100.0 / float(np.median(cKDTree(full).query(full, k=2)[0][:, 1]))
    image_mpp = full_mpp / scale
    tier = 'native' if image_mpp <= a.native_mpp_max else 'degraded'
    record.update(n_spots=int(st.n_obs), registration_residual_px=float(residual.max()), image_scale=scale,
                  image_um_per_px=image_mpp, input_tier=tier, um_per_px_from='100 um spot pitch')
    print(f'{a.sample}: {st.n_obs} spots, image {image_mpp:.3f} um/px ({tier})', flush=True)

    # ---- 2. image crop (no resampling unless --resample-um)
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    image = Image.open(a.image)
    spots_img = full * scale
    if (spots_img < 0).any() or (spots_img >= np.array(image.size)).any():
        raise ValueError(f'registered spot centres fall outside the image {image.size}: '
                         f'{spots_img.min(0).round(1).tolist()}..{spots_img.max(0).round(1).tolist()}')
    margin = a.margin_um / image_mpp
    origin = np.maximum(np.floor(spots_img.min(0) - margin).astype(int), 0)
    end = np.minimum(np.ceil(spots_img.max(0) + margin).astype(int), np.array(image.size))
    crop = image.crop((int(origin[0]), int(origin[1]), int(end[0]), int(end[1]))).convert('RGB')
    image.close()
    factor = 1.0
    if a.resample_um:
        factor = image_mpp / a.resample_um
        crop = crop.resize((int(round(crop.width * factor)), int(round(crop.height * factor))), Image.LANCZOS)
    seg_mpp = image_mpp / factor
    img = np.asarray(crop)
    spot_center = (spots_img - origin) * factor                    # (x = column, y = row), crop pixels
    radius = a.spot_diameter_um / image_mpp * factor / 2          # 55 um spot, in crop pixels
    record.update(crop_origin=origin.tolist(), crop_size=[int(img.shape[1]), int(img.shape[0])], resample_factor=factor,
                  segmentation_um_per_px=seg_mpp, spot_radius_px=radius)

    # ---- 3. StarDist nuclei (CPU)
    import tensorflow as tf
    tf.config.set_visible_devices([], 'GPU')
    import spotiphy
    tiles = (max(1, int(np.ceil(img.shape[0] / a.tile_px))), max(1, int(np.ceil(img.shape[1] / a.tile_px))), 1)
    t = time.time()
    seg = spotiphy.segmentation.Segmentation(img, spot_center, out_dir=str(out), prob_thresh=a.prob_thresh,
                                             nms_thresh=a.nms_thresh, spot_radius=radius, n_tiles=tiles)
    seg.segment_nucleus(save=False)
    nucleus_df, n_cell_df = seg.nucleus_df, seg.n_cell_df
    counts = n_cell_df['cell_count'].to_numpy(int)
    nucleus_area_px = float(np.median(np.bincount(seg.label.ravel())[1:])) if seg.label.max() > 0 else 0.0
    record.update(segmentation_seconds=round(time.time() - t, 1), n_tiles=list(tiles), n_nuclei=int(len(nucleus_df)),
                  n_nuclei_in_spots=int(counts.sum()), nuclei_per_spot_median=float(np.median(counts)),
                  nuclei_per_spot_mean=float(counts.mean()), spots_without_nuclei=int((counts == 0).sum()),
                  median_nucleus_area_um2=nucleus_area_px * seg_mpp ** 2)
    nucleus_df.to_csv(out / 'nuclei.csv.gz', index=False)
    print('SEGMENTATION', json.dumps({k: record[k] for k in ('n_nuclei', 'n_nuclei_in_spots', 'nuclei_per_spot_median',
                                                             'spots_without_nuclei', 'median_nucleus_area_um2')}), flush=True)
    del seg
    if a.segment_only:
        finish('ok', stage='segment_only', wall_seconds=round(time.time() - t0, 1))
        sys.exit(0)
    if counts.sum() == 0:
        raise RuntimeError('StarDist found no nucleus inside any spot')
    # Spotiphy scales every spot by its total (spotiphy.initialization: Y * 1e6 / Y.sum(axis=1)), so one spot without a
    # single count turns the deconvolution input NaN. Such a spot has nothing to decompose: it is left out of steps 4-5
    # and its nuclei, like the nuclei outside spots, are not output (zenodo.4739739 delivers 5-49 such spots a slice).
    has_counts = np.asarray(st.X.sum(axis=1)).ravel() > 0
    record.update(n_spots_without_counts=int((~has_counts).sum()),
                  n_nuclei_in_spots_without_counts=int(counts[~has_counts].sum()))
    if not has_counts.all():
        print('leaving out', record['n_spots_without_counts'], 'spots without counts (',
              record['n_nuclei_in_spots_without_counts'], 'nuclei )', flush=True)
        st, spot_center, counts = st[has_counts].copy(), spot_center[has_counts], counts[has_counts]
        n_cell_df = n_cell_df[has_counts].reset_index(drop=True)
        if counts.sum() == 0:
            raise RuntimeError('StarDist found no nucleus inside any spot that has counts')

    # ---- 4. deconvolution
    import torch
    torch.manual_seed(a.seed)
    import pyro
    pyro.set_rng_seed(a.seed)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    ref = ad.read_h5ad(a.ref)
    ref.var_names_make_unique()
    key = 'clusters'
    labels = ref.obs[a.label]
    keep = labels.notna().to_numpy()
    sizes = labels[keep].astype(str).value_counts()
    too_small = sorted(sizes[sizes < a.min_cells_per_type].index)
    if too_small:   # a one-cell type makes Spotiphy's marker test undefined and empties the whole marker list
        keep &= ~labels.astype(str).isin(too_small).to_numpy()
        print('dropping reference types with <', a.min_cells_per_type, 'cells:', {k: int(sizes[k]) for k in too_small}, flush=True)
    record.update(min_cells_per_type=a.min_cells_per_type, dropped_reference_types={k: int(sizes[k]) for k in too_small})
    ref = ref[keep].copy()
    ref.obs = pd.DataFrame({key: ref.obs[a.label].astype(str).to_numpy()}, index=ref.obs_names)
    type_list = sorted(ref.obs[key].unique().astype(str))
    adata_st = ad.AnnData(X=st.X.copy(), obs=pd.DataFrame(index=st.obs_names.astype(str)), var=st.var[[]].copy())
    adata_st.obsm['spatial'] = spot_center.astype(np.int32)
    sc_proc, st_proc = spotiphy.initialization(ref, adata_st, verbose=1, min_genes=1, min_cells=1)
    if st_proc.n_obs != adata_st.n_obs:
        raise RuntimeError(f'spotiphy.initialization dropped spots: {adata_st.n_obs} -> {st_proc.n_obs}')
    markers = spotiphy.sc_reference.marker_selection(sc_proc, key_type=key, return_dict=True, n_select=50,
                                                     threshold_p=0.1, threshold_fold=1.2, q=0.3)
    marker_genes = [g for t_ in type_list for g in markers[t_]]
    if not marker_genes:
        raise RuntimeError('Spotiphy marker selection returned no marker genes')
    sc_marker, st_marker = sc_proc[:, marker_genes], st_proc[:, marker_genes]
    sc_ref = spotiphy.construct_sc_ref(sc_marker, key_type=key)
    X = st_marker.X.toarray() if hasattr(st_marker.X, 'toarray') else np.asarray(st_marker.X)
    t = time.time()
    proportion = spotiphy.deconvolution.estimation_proportion(X, sc_marker, sc_ref, type_list, key, device=device,
                                                              n_epoch=a.n_epoch, batch_prior=1)
    np.save(out / 'proportion.npy', proportion)
    record.update(deconvolution_seconds=round(time.time() - t, 1), device=device, n_types=len(type_list),
                  n_marker_genes=len(marker_genes), n_reference_cells=int(ref.n_obs))

    # ---- 5. decomposition and placement at nuclei
    t = time.time()
    dec = spotiphy.deconvolution.decomposition(adata_st, ref, key, proportion, save=False, n_cell=counts,
                                               spot_location=spot_center, filtering_gene=True, verbose=1)
    cell_count = np.asarray(dec.uns['cell_count']).astype(int)
    np.random.seed(a.seed)
    nucleus_df = spotiphy.deconvolution.assign_type_spot(nucleus_df, n_cell_df, cell_count, type_list)
    spot_index = {name: i for i, name in enumerate(adata_st.obs_names)}
    pools = {}
    for j in range(len(n_cell_df)):
        for k in np.asarray(n_cell_df.at[j, 'Nucleus indices'], dtype=int):
            pools.setdefault((j, nucleus_df.at[k, 'cell_type']), []).append(int(k))
    used = {}
    nucleus_rows = []
    for spot, ctype in zip(dec.obs['spot_name'], dec.obs['cell_type']):
        key_ = (spot_index[spot], ctype)
        n = used.get(key_, 0)
        nucleus_rows.append(pools[key_][n])
        used[key_] = n + 1
    if any(len(pools[k]) != used[k] for k in used) or len(set(nucleus_rows)) != len(nucleus_rows):
        raise RuntimeError('decomposed cells and typed nuclei do not match one to one')
    centers = nucleus_df.loc[nucleus_rows, ['x', 'y']].to_numpy(float)          # crop pixels
    full_px = (centers / factor + origin) / scale
    linear, shift = fit[:2], fit[2]
    delivered = (full_px - shift) @ np.linalg.inv(linear)
    obs = pd.DataFrame({'Spotiphy_type': pd.Categorical(dec.obs['cell_type'].astype(str).to_numpy()),
                        'spot_name': dec.obs['spot_name'].astype(str).to_numpy(),
                        'n_cell_in_spot': dec.obs['n_cell'].to_numpy()},
                       index=[f'nucleus_{k}' for k in nucleus_rows])
    result = ad.AnnData(X=np.asarray(dec.X, dtype=np.float32), obs=obs, var=pd.DataFrame(index=dec.var_names.astype(str)),
                        obsm={'spatial': delivered, 'spatial_image': centers})
    result.uns['baseline_reconstruction'] = dict(
        method='Spotiphy', version='0.1.3', expression_scale='normalized_per_cell_1e6',
        output_unit='segmented_nucleus_in_spot', input_tier=tier, image_um_per_px=image_mpp,
        n_epoch=a.n_epoch, stardist_model='2D_versatile_he', prob_thresh=a.prob_thresh, nms_thresh=a.nms_thresh,
        uses_ST_celltype_labels=False, config_json=json.dumps(vars(a)))
    path = out / 'reconstructed.h5ad'
    result.write_h5ad(path, compression='gzip')
    finish('ok', output=str(path), shape=list(result.shape), decomposition_seconds=round(time.time() - t, 1),
           wall_seconds=round(time.time() - t0, 1))
    print('SPOTIPHY OK', result.shape, flush=True)
except SystemExit:
    raise
except BaseException as exc:
    traceback.print_exc()
    finish('failed', error=repr(exc)[:2000], traceback=traceback.format_exc()[-4000:])
    sys.exit(1)
