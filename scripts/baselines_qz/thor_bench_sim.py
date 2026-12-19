"""Official Thor (GuangyuWangLab2021/Thor, fineST) on one sST placement-bench case.

Thor gets the harness nuclei (in-spot and gap, synthetic spot placeholders excluded) and computes its own default
cell features from the H&E around each centroid (thor.preprocess.image.extract_image_features: gray mean/std/entropy,
RGB mean/std in a patch of 2 x mean nearest-nucleus distance). Positions are then given in um, the spots of the
`export-bag` folder (engine-kept spots) carry the log1p CP10k simulated spot expression, spot_diameter_fullres = 55.
fineST runs with the parameters of the published DCIS tutorial (recipe 'gene', all panel genes).

Thor predicts expression, not types. Cell types: Pearson correlation of each cell's predicted profile with the
reference type means (log1p CP10k, shared genes), softmax at temperature 0.05 -> probs.csv for
`sst_placement_bench.py arm-from-probs` (argmax = Thor's own call; LAP = harness quota). Synthetic placeholders get
their spot's proportions.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd


def lognorm(x):
    from scipy import sparse

    m = sparse.csr_matrix(x, dtype=np.float64)
    total = np.asarray(m.sum(1)).ravel()
    m = sparse.diags(1e4 / np.clip(total, 1e-12, None)) @ m
    return np.log1p(m.toarray())


def um_to_image(xy_um, meta):
    """Microns -> he-raw.jpg pixels (same transform as sst_placement_bench.um_to_image)."""
    return ((np.asarray(xy_um, float) / meta['xenium_mpp'] @ np.asarray(meta['linear']) + np.asarray(meta['shift'])
             - np.asarray(meta['crop_origin'])) * meta['resize_scale'])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', required=True)
    ap.add_argument('--sim', required=True)
    ap.add_argument('--meta', required=True, help='image_transform.json of the H&E crop (um -> crop pixels)')
    ap.add_argument('--bag', required=True, help='export-bag dir of the same case')
    ap.add_argument('--image', required=True, help='H&E crop the nuclei pixels refer to')
    ap.add_argument('--reference', required=True)
    ap.add_argument('--broad-column', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--thor-src', required=True)
    ap.add_argument('--n-iter', type=int, default=20)
    ap.add_argument('--temperature', type=float, default=0.05)
    ap.add_argument('--n-jobs', type=int, default=8)
    args = ap.parse_args(argv)

    import anndata as ad
    from thor.finest import fineST
    from thor.preprocess.image import extract_image_features

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    nuclei = pd.read_csv(Path(args.case) / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    synthetic = nuclei['synthetic'].astype(str).str.lower() == 'true'
    real = nuclei.loc[~synthetic].copy()
    meta = json.loads(Path(args.meta).read_text())
    centroids = um_to_image(real[['x', 'y']].to_numpy(float), meta)
    feat_px = out / 'cell_features_px.csv'
    if not feat_px.exists():
        extract_image_features(real['nucleus_id'].tolist(), centroids, args.image, context_size='mean',
                               save_path=str(feat_px))
    feats = pd.read_csv(feat_px, index_col=0)
    feats.index = feats.index.astype(str)
    feats = feats.reindex(real['nucleus_id'])
    feats['x'] = real['x'].to_numpy(float)
    feats['y'] = real['y'].to_numpy(float)
    feats.to_csv(out / 'cell_features.csv')

    bag_spots = ad.read_h5ad(Path(args.bag) / 'spots.h5ad')
    sim_spots = ad.read_h5ad(Path(args.sim) / 'spots.h5ad')
    spots = sim_spots[bag_spots.obs_names].copy()
    spots.X = lognorm(spots.X).astype(np.float32)
    spots.obsm['spatial'] = np.asarray(bag_spots.obsm['spatial'], float)
    spots.uns['spatial'] = {'sim': {'scalefactors': {'spot_diameter_fullres': 55.0, 'tissue_hires_scalef': 1.0,
                                                     'tissue_lowres_scalef': 1.0}}}
    spots.write_h5ad(out / 'spots_thor.h5ad')

    run_dir = out / 'fineST'
    model = fineST(args.image, name='sim', spot_adata_path=str(out / 'spots_thor.h5ad'),
                   cell_features_csv_path=str(out / 'cell_features.csv'), save_dir=str(run_dir))
    model.prepare_input(mapping_margin=10)
    model.set_genes_for_prediction(genes_selection_key='all')
    model.recipe = 'gene'
    model.set_params(is_rawCount=False, out_prefix='fineST', write_freq=10, n_iter=args.n_iter,
                     conn_csr_matrix='force', smoothing_scale=0.8, node_features_obs_list=['spot_heterogeneity'],
                     n_neighbors=5, geom_morph_ratio=1, geom_constraint=0, inflation_percentage=None,
                     regulate_expression_mean=False, stochastic_expression_neighbors_level='spot',
                     smooth_predicted_expression_steps=1, reduced_dimension_transcriptome_obsm_key=None,
                     adjust_cell_network_by_transcriptome_scale=0, n_jobs=args.n_jobs)
    model.predict_gene_expression()
    result_file = sorted(glob.glob(str(run_dir / f'fineST_{args.n_iter}_*.npz')))[0]
    pred = model.load_result(os.path.basename(result_file))
    cell_ids = pred.obs['seg_label'].astype(str).to_numpy()

    reference = ad.read_h5ad(args.reference)
    genes = pred.var_names.intersection(reference.var_names)
    ref_x = lognorm(reference[:, genes].X)
    labels = reference.obs[args.broad_column].astype(str).to_numpy()
    types = sorted(np.unique(labels))
    means = np.vstack([ref_x[labels == t].mean(0) for t in types])
    x = pred[:, genes].X
    x = x.toarray() if hasattr(x, 'toarray') else np.asarray(x)
    xc = x - x.mean(1, keepdims=True)
    mc = means - means.mean(1, keepdims=True)
    corr = (xc / np.clip(np.linalg.norm(xc, axis=1, keepdims=True), 1e-12, None)) @ \
        (mc / np.clip(np.linalg.norm(mc, axis=1, keepdims=True), 1e-12, None)).T
    z = corr / args.temperature
    z = np.exp(z - z.max(1, keepdims=True))
    probs = pd.DataFrame(z / z.sum(1, keepdims=True), index=cell_ids, columns=types)
    props = pd.read_csv(Path(args.bag) / 'proportions.csv', index_col=0)
    props.index = props.index.astype(str)
    synth = nuclei.loc[synthetic]
    synth_probs = props.reindex(synth['spot'].astype(str)).reindex(columns=types).fillna(0.0)
    synth_probs.index = synth['nucleus_id'].to_numpy()
    dropped = sorted(set(real['nucleus_id']) - set(cell_ids))
    prior_rows = pd.DataFrame(1.0 / len(types), index=dropped, columns=types)
    pd.concat([probs, synth_probs, prior_rows]).to_csv(out / 'probs.csv')
    pd.DataFrame(x, index=cell_ids, columns=list(genes)).to_csv(out / 'predicted_expression_genes.csv.gz')

    commit_file = Path(args.thor_src) / 'COMMIT'
    commit = commit_file.read_text().strip() if commit_file.exists() else subprocess.run(
        ['git', 'rev-parse', 'HEAD'], cwd=Path(args.thor_src), capture_output=True, text=True).stdout.strip()
    record = dict(tool='Thor fineST', commit=commit, case=args.case, n_real_nuclei=int(len(real)),
                  n_synthetic=int(synthetic.sum()), n_predicted=int(len(cell_ids)), n_dropped_by_thor=len(dropped),
                  n_genes=int(len(genes)), n_iter=args.n_iter, temperature=args.temperature, result=result_file,
                  features='thor default patch features (extract_image_features, context_size=mean)',
                  seconds=round(time.time() - t0, 1))
    (out / 'run_record.json').write_text(json.dumps(record, indent=2))
    print('THOR OK', json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
