#!/usr/bin/env python3
"""Spotiphy on one Sim2Real-ST pseudo-spot case, the archived Sim2Real protocol.

Port of REVISE/spotiphy_fad1_eval_v4/source/run_spotiphy.py (sha256 b111272771a5...), the batch_num=2 branch
("real data, pair ref with all sc": xenium_spot.h5ad + real_sc_ref_all.h5ad). The Spotiphy calls and their arguments
are the archived ones, in the archived order:

  * no image and no nucleus segmentation: the number of cells of a spot is the number of truth cells the benchmark
    put into it (uns['all_cells_in_spot']), passed as n_cell to spotiphy.deconvolution.decomposition;
  * cell types come from the reference column 'clusters' when the reference has one, else from --celltype-col
    (the archived rule); the column used and its types are written to run_record.json;
  * initialization(min_genes=1, min_cells=1), marker_selection(n_select=50, threshold_p=0.1, threshold_fold=1.2, q=0.3),
    estimation_proportion(n_epoch=4000, batch_prior=1), decomposition(filtering_gene=True).

Differences from the archived file, none of which changes a Spotiphy argument:
  * the inputs and the output folder are arguments instead of ../REVISE/data/... relative paths;
  * numpy, torch and pyro are seeded with --seed (the archived script set no seed);
  * the marker heat map figure (spotiphy.sc_reference.plot_heatmap) is not drawn;
  * the evaluation block is not run here: scripts/sim2real_sst_baselines.py score applies the archived pairing
    (every decomposed cell against the first truth cell of its spot) with the current compute_metric.
Output: ST_decomposition.h5ad (written by Spotiphy), proportion.npy / proportion.csv, marker_gene.csv, run_record.json.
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
p.add_argument('--sample', required=True)
p.add_argument('--st', required=True, help='xenium_spot.h5ad with uns[all_cells_in_spot]')
p.add_argument('--ref', required=True, help='real_sc_ref_all.h5ad')
p.add_argument('--out', required=True)
p.add_argument('--n-epoch', type=int, default=4000)
p.add_argument('--celltype-col', default='Level1')
p.add_argument('--seed', type=int, default=42)
a = p.parse_args()
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)
result_dir = str(out)
record = dict(method='Spotiphy', protocol='archived_sim2real_true_cell_number', sample=a.sample, config=vars(a),
              started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))


def finish(status, **extra):
    record.update(status=status, finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), **extra)
    (out / 'run_record.json').write_text(json.dumps(record, indent=2, default=str))


def get_cell_num(spot_names, all_cells_in_spot):
    """Number of cells in every spot (archived function)."""
    import numpy as np
    return np.array([len(all_cells_in_spot[spot_name]) for spot_name in spot_names])


try:
    t0 = time.time()
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import torch
    import pyro
    import matplotlib.pyplot as plt
    import spotiphy

    np.random.seed(a.seed)
    torch.manual_seed(a.seed)
    pyro.set_rng_seed(a.seed)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'

    adata_st = sc.read_h5ad(a.st)
    adata_sc_ref = sc.read_h5ad(a.ref)

    key_type = 'clusters'
    label_source = key_type
    if key_type not in adata_sc_ref.obs.columns:
        adata_sc_ref.obs[key_type] = adata_sc_ref.obs[a.celltype_col].astype(str)
        label_source = a.celltype_col
    type_list = sorted(list(adata_sc_ref.obs[key_type].unique().astype(str)))
    print(f'There are {len(type_list)} cell types: {type_list}', flush=True)
    reference_counts = adata_sc_ref.X[:200].toarray() if hasattr(adata_sc_ref.X, 'toarray') else np.asarray(adata_sc_ref.X[:200])
    record.update(device=device, n_spots=int(adata_st.n_obs), n_st_genes=int(adata_st.n_vars),
                  n_reference_cells=int(adata_sc_ref.n_obs), label_column_used=label_source, type_list=type_list,
                  reference_X_integer_in_first_200_cells=bool(np.allclose(reference_counts, np.round(reference_counts))),
                  reference_X_max_in_first_200_cells=float(reference_counts.max()))
    if a.celltype_col in adata_sc_ref.obs and label_source != a.celltype_col:
        table = pd.crosstab(adata_sc_ref.obs[key_type].astype(str), adata_sc_ref.obs[a.celltype_col].astype(str))
        record['clusters_equal_' + a.celltype_col] = bool(
            (adata_sc_ref.obs[key_type].astype(str).to_numpy() == adata_sc_ref.obs[a.celltype_col].astype(str).to_numpy()).all())
        record['clusters_by_' + a.celltype_col] = {k: {c: int(v) for c, v in row.items() if v} for k, row in table.iterrows()}

    adata_st.var_names_make_unique()
    adata_st.obsm['spatial'] = adata_st.obsm['spatial'].astype(np.int32)

    adata_sc_proc, adata_st_proc = spotiphy.initialization(adata_sc_ref, adata_st, verbose=1, min_genes=1, min_cells=1)

    marker_gene_dict = spotiphy.sc_reference.marker_selection(
        adata_sc_proc, key_type=key_type, return_dict=True, n_select=50, threshold_p=0.1, threshold_fold=1.2, q=0.3)
    marker_gene = []
    marker_gene_label = []
    for type_ in type_list:
        marker_gene.extend(marker_gene_dict[type_])
        marker_gene_label.extend([type_] * len(marker_gene_dict[type_]))
    marker_gene_df = pd.DataFrame({'gene': marker_gene, 'label': marker_gene_label})
    marker_gene_df.to_csv(os.path.join(result_dir, 'marker_gene.csv'))

    adata_sc_marker = adata_sc_proc[:, marker_gene]
    adata_st_marker = adata_st_proc[:, marker_gene]
    print(marker_gene_df['label'].value_counts(), flush=True)

    sc_ref = spotiphy.construct_sc_ref(adata_sc_marker, key_type=key_type)

    # archived: X = np.array(adata_st_marker.X); a sparse matrix is densified first so the same values reach Spotiphy
    X = adata_st_marker.X.toarray() if hasattr(adata_st_marker.X, 'toarray') else np.array(adata_st_marker.X)
    t = time.time()
    plt.figure(figsize=(10, 10))
    cell_proportion = spotiphy.deconvolution.estimation_proportion(
        X, adata_sc_marker, sc_ref, type_list, key_type, n_epoch=a.n_epoch, plot=True, batch_prior=1, device=device)
    plt.savefig(os.path.join(result_dir, 'train.png'), dpi=150)
    plt.close('all')
    adata_st_proc.obs[type_list] = cell_proportion
    np.save(os.path.join(result_dir, 'proportion.npy'), cell_proportion)
    np.savetxt(os.path.join(result_dir, 'proportion.csv'), adata_st_proc.obs[type_list], delimiter=',')
    record.update(deconvolution_seconds=round(time.time() - t, 1), n_marker_genes=len(marker_gene))
    print('Finish deconvolution; start decomposition...', flush=True)

    num_list = get_cell_num(adata_st.obs.index, adata_st.uns['all_cells_in_spot'])
    t = time.time()
    adata_st_decomposed = spotiphy.deconvolution.decomposition(
        adata_st, adata_sc_ref, key_type, cell_proportion, save=True, out_dir=result_dir, verbose=1,
        spot_location=adata_st.obsm['spatial'], filtering_gene=True, n_cell=num_list, filename='ST_decomposition.h5ad')
    path = out / 'ST_decomposition.h5ad'
    if not path.is_file():
        raise RuntimeError('Spotiphy did not write ST_decomposition.h5ad')
    finish('ok', output=str(path), shape=list(adata_st_decomposed.shape), n_true_cells_in_spots=int(num_list.sum()),
           decomposition_seconds=round(time.time() - t, 1), wall_seconds=round(time.time() - t0, 1))
    print('SPOTIPHY OK', adata_st_decomposed.shape, flush=True)
except BaseException as exc:
    traceback.print_exc()
    finish('failed', error=repr(exc)[:2000], traceback=traceback.format_exc()[-4000:])
    sys.exit(1)
