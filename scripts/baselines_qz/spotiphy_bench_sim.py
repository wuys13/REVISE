#!/usr/bin/env python3
"""Spotiphy 0.1.3 on one simulated Visium-geometry case of the sST placement benchmark (2026-12-16).

Same package calls as spotiphy_visium.py (Tier 1): StarDist segmentation on the H&E crop with the spot circles,
initialization / marker_selection / construct_sc_ref / estimation_proportion (GPU), decomposition with n_cell = nuclei
per spot, assign_type_spot (random shuffle inside each spot), and in addition Spotiphy's own out-of-spot rule
assign_type_out (kernel-smoothed spot proportions, one random draw per gap nucleus).

Units: the crop is 0.5 um/px; assign_type_out works in pixels: band_width = 100 px (package default, 50 um here);
max_distance = --max-distance-um converted to pixels (package default 100 px = 50 um would leave the nuclei farthest from
any spot untyped: the hex gap reaches 57.7 um), recorded in run_record.json.
Nuclei outside the truth bounding box (grid.json bounds) are dropped, as in the harness 'seg' condition.

Output (in --out): nuclei_typed.csv (nucleus_id, x, y [um], in_spot, spot, label), expression.h5ad (in-spot decomposed
cells, X = Spotiphy per-cell profile, obs nucleus_id), run_record.json.
"""
import argparse
import json
import os
import sys
import time
import traceback
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')
p = argparse.ArgumentParser()
p.add_argument('--sim', required=True, help='sim/<slice>/off<k> with spots.h5ad and grid.json')
p.add_argument('--image', required=True)
p.add_argument('--meta', required=True)
p.add_argument('--ref', required=True)
p.add_argument('--label', required=True)
p.add_argument('--out', required=True)
p.add_argument('--prob-thresh', type=float, default=0.2)
p.add_argument('--nms-thresh', type=float, default=0.5)
p.add_argument('--max-distance-um', type=float, default=60.0)
p.add_argument('--band-width-px', type=float, default=100.0)
p.add_argument('--n-epoch', type=int, default=8000)
p.add_argument('--seed', type=int, default=42)
p.add_argument('--min-cells-per-type', type=int, default=2)
a = p.parse_args()
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)
record = dict(method='Spotiphy', version='0.1.3', config=vars(a), started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))


def finish(status, **extra):
    record.update(status=status, finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), **extra)
    (out / 'run_record.json').write_text(json.dumps(record, indent=2, default=str))


try:
    import numpy as np
    import pandas as pd
    import anndata as ad
    from PIL import Image

    t0 = time.time()
    np.random.seed(a.seed)
    meta = json.loads(Path(a.meta).read_text())
    mpp = float(meta['target_mpp'])

    def to_px(xy):
        return ((np.asarray(xy, float) / meta['xenium_mpp'] @ np.asarray(meta['linear']) + np.asarray(meta['shift'])
                 - np.asarray(meta['crop_origin'])) * meta['resize_scale'])

    def to_um(px):
        return ((np.asarray(px, float) / meta['resize_scale'] + np.asarray(meta['crop_origin']) - np.asarray(meta['shift']))
                @ np.linalg.inv(np.asarray(meta['linear']))) * meta['xenium_mpp']

    st = ad.read_h5ad(Path(a.sim) / 'spots.h5ad')
    bounds = json.loads((Path(a.sim) / 'grid.json').read_text())['bounds']
    Image.MAX_IMAGE_PIXELS = None
    img = np.asarray(Image.open(a.image).convert('RGB'))
    spot_center = to_px(st.obsm['spatial'])
    radius = 27.5 / mpp
    import tensorflow as tf
    tf.config.set_visible_devices([], 'GPU')
    import spotiphy
    tiles = (max(1, int(np.ceil(img.shape[0] / 2048))), max(1, int(np.ceil(img.shape[1] / 2048))), 1)
    t = time.time()
    seg = spotiphy.segmentation.Segmentation(img, spot_center, out_dir=str(out), prob_thresh=a.prob_thresh,
                                             nms_thresh=a.nms_thresh, spot_radius=radius, n_tiles=tiles)
    seg.segment_nucleus(save=False)
    nucleus_df, n_cell_df = seg.nucleus_df, seg.n_cell_df
    del seg
    counts = n_cell_df['cell_count'].to_numpy(int)
    record.update(segmentation_seconds=round(time.time() - t, 1), n_nuclei=int(len(nucleus_df)),
                  n_nuclei_in_spots=int(counts.sum()), spots_without_nuclei=int((counts == 0).sum()),
                  nucleus_columns=list(nucleus_df.columns))

    import torch
    import pyro
    torch.manual_seed(a.seed)
    pyro.set_rng_seed(a.seed)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    ref = ad.read_h5ad(a.ref)
    ref.var_names_make_unique()
    key = 'clusters'
    labels = ref.obs[a.label].astype(str)
    sizes = labels.value_counts()
    keep = ~labels.isin(sizes[sizes < a.min_cells_per_type].index).to_numpy()
    ref = ref[keep].copy()
    ref.obs = pd.DataFrame({key: ref.obs[a.label].astype(str).to_numpy()}, index=ref.obs_names)
    type_list = sorted(ref.obs[key].unique().astype(str))
    adata_st = ad.AnnData(X=st.X.copy(), obs=pd.DataFrame(index=st.obs_names.astype(str)), var=st.var[[]].copy())
    adata_st.obsm['spatial'] = spot_center.astype(np.int32)
    sc_proc, st_proc = spotiphy.initialization(ref, adata_st, verbose=1, min_genes=1, min_cells=1)
    markers = spotiphy.sc_reference.marker_selection(sc_proc, key_type=key, return_dict=True, n_select=50,
                                                     threshold_p=0.1, threshold_fold=1.2, q=0.3)
    marker_genes = [g for t_ in type_list for g in markers[t_]]
    sc_marker, st_marker = sc_proc[:, marker_genes], st_proc[:, marker_genes]
    sc_ref = spotiphy.construct_sc_ref(sc_marker, key_type=key)
    X = st_marker.X.toarray() if hasattr(st_marker.X, 'toarray') else np.asarray(st_marker.X)
    t = time.time()
    proportion = spotiphy.deconvolution.estimation_proportion(X, sc_marker, sc_ref, type_list, key, device=device,
                                                              n_epoch=a.n_epoch, batch_prior=1)
    record.update(deconvolution_seconds=round(time.time() - t, 1), n_marker_genes=len(marker_genes), types=type_list)
    dec = spotiphy.deconvolution.decomposition(adata_st, ref, key, proportion, save=False, n_cell=counts,
                                               spot_location=spot_center, filtering_gene=True, verbose=1)
    cell_count = np.asarray(dec.uns['cell_count']).astype(int)
    np.random.seed(a.seed)
    nucleus_df = spotiphy.deconvolution.assign_type_spot(nucleus_df, n_cell_df, cell_count, type_list)
    nucleus_df, _ = spotiphy.deconvolution.assign_type_out(nucleus_df, proportion, spot_center, type_list,
                                                           max_distance=a.max_distance_um / mpp,
                                                           band_width=a.band_width_px)
    # spot of each in-spot nucleus, and the decomposed expression placed at its nucleus (as spotiphy_visium.py)
    spot_of = np.full(len(nucleus_df), '', dtype=object)
    names = st.obs_names.astype(str).to_numpy()
    pools = {}
    for j in range(len(n_cell_df)):
        for k in np.asarray(n_cell_df.at[j, 'Nucleus indices'], dtype=int):
            spot_of[k] = names[j]
            pools.setdefault((names[j], nucleus_df.at[k, 'cell_type']), []).append(int(k))
    used, rows = {}, []
    for spot, ctype in zip(dec.obs['spot_name'].astype(str), dec.obs['cell_type'].astype(str)):
        n = used.get((spot, ctype), 0)
        rows.append(pools[(spot, ctype)][n])
        used[(spot, ctype)] = n + 1
    um = to_um(nucleus_df[['x', 'y']].to_numpy(float))
    table = pd.DataFrame({'nucleus_id': [f'sp{k:06d}' for k in range(len(nucleus_df))], 'x': um[:, 0], 'y': um[:, 1],
                          'in_spot': spot_of != '', 'spot': spot_of,
                          'label': nucleus_df['cell_type'].astype(str).replace('unknown', '').to_numpy()})
    xmin, xmax, ymin, ymax = bounds
    inside = (table['x'] >= xmin) & (table['x'] <= xmax) & (table['y'] >= ymin) & (table['y'] <= ymax)
    table[inside].to_csv(out / 'nuclei_typed.csv', index=False)
    expr = ad.AnnData(X=np.asarray(dec.X, dtype=np.float32), var=pd.DataFrame(index=dec.var_names.astype(str)),
                      obs=pd.DataFrame({'nucleus_id': table['nucleus_id'].to_numpy()[rows]},
                                       index=table['nucleus_id'].to_numpy()[rows]))
    expr.write_h5ad(out / 'expression.h5ad', compression='gzip')
    finish('ok', n_output=int(inside.sum()), n_gap_typed=int((inside & ~table['in_spot'] & (table['label'] != '')).sum()),
           n_gap_untyped=int((inside & ~table['in_spot'] & (table['label'] == '')).sum()),
           wall_seconds=round(time.time() - t0, 1))
    print('SPOTIPHY OK', record['n_output'], flush=True)
except SystemExit:
    raise
except BaseException as exc:
    traceback.print_exc()
    finish('failed', error=repr(exc)[:2000], traceback=traceback.format_exc()[-4000:])
    sys.exit(1)
