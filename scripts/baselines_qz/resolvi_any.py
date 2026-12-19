#!/usr/bin/env python3
"""Whole-slice ResolVI on any hST platform (Visium HD bins, Slide-seq / Slide-seqV2 beads, Stereo-seq bins).

Generalises tier1_runs_20261117/baselines_external/_scripts/run_resolvi.py (Visium HD only, latent only):
  * kept: tier-1 hST prefilter (min_counts 20), native QC (min_counts 5, min_cells 3), setup_anndata(n_neighbors=10,
    spatial_rep=obsm['spatial']), unsupervised RESOLVI, train(max_epochs=100, batch_size=256), seed 42;
  * new: the corrected expression is exported, not only the latent, so ResolVI is scored on expression like every
    other method. To keep the file bounded, the exported genes are the top --n-hvg highly variable genes of the
    delivered Raw (normalize_total 1e4 + log1p, Seurat flavour; a superset of the scorer's 2,000) plus every gene of
    the given gene-set files, restricted to the genes the model kept. Values: get_normalized_expression with
    library_size 1e4, i.e. the 'normalized' scale (log1p still to apply).
"""
import argparse, inspect, json, os, sys, time, traceback
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')


def pick_gpu(min_free_mib=12288):
    """Use the card with the most free memory unless CUDA_VISIBLE_DEVICES is set; the notebooks are shared."""
    if os.environ.get('CUDA_VISIBLE_DEVICES'):
        return os.environ['CUDA_VISIBLE_DEVICES']
    import subprocess
    rows = subprocess.run(['nvidia-smi', '--query-gpu=index,memory.free', '--format=csv,noheader,nounits'],
                          capture_output=True, text=True, check=True).stdout.strip().splitlines()
    free = sorted(((int(f), i.strip()) for i, f in (r.split(',') for r in rows)), reverse=True)
    if not free or free[0][0] < min_free_mib:
        raise SystemExit(f'no GPU with {min_free_mib} MiB free: {free}')
    os.environ['CUDA_VISIBLE_DEVICES'] = free[0][1]
    return free[0][1]


GPU = pick_gpu()
p = argparse.ArgumentParser()
p.add_argument('--sample', required=True); p.add_argument('--st', required=True); p.add_argument('--out', required=True)
p.add_argument('--raw', required=True, help='delivered raw.h5ad (HVG selection)')
p.add_argument('--gmt', action='append', default=[], help='gene-set files whose genes are exported as well')
p.add_argument('--epochs', type=int, default=100); p.add_argument('--batch-size', type=int, default=256)
p.add_argument('--neighbors', type=int, default=10); p.add_argument('--tier1-min-counts', type=int, default=20)
p.add_argument('--n-hvg', type=int, default=3000); p.add_argument('--export-chunk', type=int, default=20000)
p.add_argument('--max-bins', type=int, default=0, help='test only: first N bins')
p.add_argument('--threads', type=int, default=8)
p.add_argument('--model', help='saved model trained with these settings on the same input (export only, no retraining)')
a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
config = dict(inputs=dict(st=a.st, raw=a.raw, gmt=a.gmt), tier1_prefilter=dict(min_counts=a.tier1_min_counts),
              preprocessing=dict(spatial=dict(min_counts=5, min_cell_counts=3)),
              method=dict(neighbors=a.neighbors, epochs=a.epochs, batch_size=a.batch_size, semisupervised=False),
              export=dict(n_hvg=a.n_hvg, library_size=1e4, scale='normalized'), execution=dict(seed=42))
record = dict(method='resolvi', sample=a.sample, config=config, gpu=GPU, started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))


def finish(status, **extra):
    record.update(status=status, finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), **extra)
    (out / 'run_record.json').write_text(json.dumps(record, indent=2, default=str))


try:
    import anndata as ad, numpy as np, pandas as pd, scanpy as sc, scvi, torch
    from importlib.metadata import version
    from lightning.pytorch.callbacks import Callback
    torch.set_num_threads(a.threads)
    t0 = time.time()
    spatial = ad.read_h5ad(a.st)
    spatial.var_names_make_unique()
    n_input = spatial.n_obs
    sc.pp.filter_cells(spatial, min_counts=a.tier1_min_counts)
    n_tier1 = spatial.n_obs
    if a.max_bins:
        spatial = spatial[:a.max_bins].copy()
    sc.pp.filter_cells(spatial, min_counts=5)
    sc.pp.filter_genes(spatial, min_cells=3)
    print(f'ResolVI input {n_input} -> tier-1 {n_tier1} -> QC {spatial.shape}', flush=True)
    xy = np.asarray(spatial.obsm['spatial'], dtype=float)[:, :2].copy()
    spatial.obsm.clear(); spatial.obsm['spatial'] = xy; spatial.obsm['X_spatial'] = xy.copy()
    spatial.obsp.clear(); spatial.layers.clear(); spatial.raw = None
    for key in list(spatial.uns.keys()):
        del spatial.uns[key]

    # genes to export
    raw = ad.read_h5ad(a.raw)
    raw.var_names_make_unique()
    raw.X = raw.X.astype(np.float32)
    sc.pp.normalize_total(raw, target_sum=1e4); sc.pp.log1p(raw)
    n_top = min(a.n_hvg, raw.n_vars)
    hvg = sc.pp.highly_variable_genes(raw, n_top_genes=n_top, flavor='seurat', inplace=False)
    wanted = list(raw.var_names[hvg['highly_variable'].to_numpy()])
    set_genes = set()
    for path in a.gmt:
        for line in Path(path).read_text().splitlines():
            set_genes.update(line.split('\t')[2:])
    wanted += sorted(set_genes - set(wanted))
    del raw
    model_genes = set(spatial.var_names)
    genes = [g for g in dict.fromkeys(wanted) if g in model_genes]
    record.update(n_hvg_requested=n_top, n_gene_set_genes=len(set_genes), n_exported_genes=len(genes))
    print(f'export genes {len(genes)} (HVG {n_top}, gene-set genes {len(set_genes)})', flush=True)

    scvi.settings.seed = 42
    scvi.external.RESOLVI.setup_anndata(spatial, prepare_data_kwargs={'n_neighbors': a.neighbors, 'spatial_rep': 'X_spatial'})
    model = scvi.external.RESOLVI(spatial, semisupervised=False)

    class Timer(Callback):
        def on_train_epoch_start(self, trainer, module): self.t = time.time()
        def on_train_epoch_end(self, trainer, module):
            print(f'epoch {trainer.current_epoch + 1}/{trainer.max_epochs} {time.time() - self.t:.0f}s', flush=True)

    if a.model:
        # The archived HD runs trained with the same prefilter, QC, setup and settings; reuse instead of retraining.
        model = scvi.external.RESOLVI.load(a.model, adata=spatial)
        record['model_reused'] = a.model
        record['model_history_epochs'] = int(len(model.history.get('elbo_train', []))) if model.history else None
    else:
        t = time.time()
        model.train(max_epochs=a.epochs, batch_size=a.batch_size, enable_progress_bar=False, callbacks=[Timer()])
        record['train_seconds'] = round(time.time() - t, 1)
        model.save(out / 'model', overwrite=True, save_anndata=False)
    latent = model.get_latent_representation(spatial).astype(np.float32)

    sig = inspect.signature(model.get_normalized_expression)
    record['normalized_expression_signature'] = str(sig)
    matrix = np.empty((spatial.n_obs, len(genes)), dtype=np.float32)
    t = time.time()
    for start in range(0, spatial.n_obs, a.export_chunk):
        idx = np.arange(start, min(spatial.n_obs, start + a.export_chunk))
        kwargs = dict(adata=spatial, indices=idx, gene_list=genes, library_size=1e4, return_numpy=True,
                      batch_size=a.batch_size * 8)
        kwargs = {k: v for k, v in kwargs.items() if k in sig.parameters}
        part = model.get_normalized_expression(**kwargs)
        part = part.to_numpy() if hasattr(part, 'to_numpy') else np.asarray(part)
        if part.ndim == 3:                     # (samples, cells, genes)
            part = part.mean(axis=0)
        if part.shape != (len(idx), len(genes)):
            raise ValueError(f'unexpected expression block shape {part.shape}')
        matrix[idx] = part
        print(f'exported {idx[-1] + 1}/{spatial.n_obs}', flush=True)
    record['export_seconds'] = round(time.time() - t, 1)
    obs = spatial.obs.copy()
    for column in list(obs.columns):
        if column.startswith('_'):
            del obs[column]
    var = pd.DataFrame(index=pd.Index(genes))
    result = ad.AnnData(X=matrix, obs=obs, var=var, obsm={'spatial': xy, 'X_resolVI': latent})
    result.uns['baseline_reconstruction'] = dict(
        method='ResolVI', version=version('scvi-tools'), expression_scale='normalized_library_size_1e4',
        output_unit='input_unit', n_input_cells=int(n_input), n_after_tier1_prefilter=int(n_tier1), semisupervised=False,
        exported_genes='top Raw HVG plus gene-set genes', config_json=json.dumps(config))
    path = out / 'reconstructed.h5ad'
    result.write_h5ad(path, compression='gzip')
    finish('ok', n_units=int(result.n_obs), latent_dim=int(latent.shape[1]), output=str(path),
           wall_seconds=round(time.time() - t0, 1),
           torch_peak_alloc_mib=round(torch.cuda.max_memory_allocated() / 2**20) if torch.cuda.is_available() else None)
    print('RESOLVI OK', result.shape, flush=True)
except BaseException as exc:
    traceback.print_exc()
    finish('failed', error=repr(exc)[:2000], traceback=traceback.format_exc()[-4000:])
    sys.exit(1)
