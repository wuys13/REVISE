#!/usr/bin/env python3
"""Fit-score pilot: rerun approved GA pairs and score how well the reference explains each spot.

For one ST-SC pair, GA gives spot weights W (spots x types, read fractions).  The
TACCO-processed reference gives one expression profile per type.  Each spot is
reconstructed as n_s * W_s @ M and compared with its counts by multinomial
deviance; the gain is measured against the same reference's pseudobulk profile.
Concentration metrics are recomputed from the same posterior and checked against
the saved full-run unit metrics.  The full-run directory is read only.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import contextlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np
import pandas as pd
from scipy import sparse

PILOT_ST = {
    'BRCA': 'all', 'Glioma': 'all', 'KIRC': 'all',
    'LUNG': 3,  # first three evaluable ST (sorted st_id) per ST cohort
}
SMOOTH = 1e-4


def pilot_pairs(full, st_set='pilot'):
    st = pd.read_csv(full / 'A/st_meta.csv')
    st = st[st.evaluable.astype(str).str.lower() == 'true'].sort_values('st_id')
    chosen = []
    for (cancer, cohort), g in st.groupby(['cancer', 'cohort']):
        rule = PILOT_ST[cancer]
        chosen += g.st_id.tolist() if rule == 'all' else g.st_id.tolist()[:rule]
    if st_set == 'heldout':  # evaluable ST never used in the pilot
        chosen = sorted(set(st.st_id) - set(chosen))
    pairs = pd.read_csv(full / 'A/pair_results.csv')
    pairs = pairs[(pairs.status == 'success') & pairs.st_id.isin(chosen)]
    return sorted(chosen), pairs.pair_id.tolist()


def type_profiles(ref_x, labels, types):
    """Read-normalized profile per type (rows sum to 1) and the reference pseudobulk."""
    ref_x = sparse.csr_matrix(ref_x, dtype=np.float64)
    labels = pd.Series(np.asarray(labels).astype(str))
    rows = []
    for t in types:
        idx = np.flatnonzero(labels.eq(str(t)).to_numpy())
        if not len(idx):
            raise ValueError(f'type {t} absent from processed reference')
        rows.append(np.asarray(ref_x[idx].sum(axis=0)).ravel())
    sums = np.vstack(rows)
    if (sums < 0).any() or (sums.sum(axis=1) <= 0).any():
        raise ValueError('reference profiles must be non-negative with positive mass')
    pseudobulk = sums.sum(axis=0)
    return sums / sums.sum(axis=1, keepdims=True), pseudobulk / pseudobulk.sum()


def smooth(p):
    return (1 - SMOOTH) * p + SMOOTH / p.shape[-1]


def fit_scores(counts, weights, profiles, pseudobulk):
    """Per-spot multinomial deviance of the GA reconstruction and of the pseudobulk null."""
    x = sparse.csr_matrix(counts, dtype=np.float64)
    if x.data.size and x.data.min() < 0:
        raise ValueError('ST values must be non-negative')
    w = np.asarray(weights, dtype=np.float64)
    w = w / w.sum(axis=1, keepdims=True)
    n = np.asarray(x.sum(axis=1)).ravel()
    data = x.data
    xlogx = np.bincount(np.repeat(np.arange(x.shape[0]), np.diff(x.indptr)), weights=data * np.log(data), minlength=x.shape[0])
    with np.errstate(divide='ignore', invalid='ignore'):
        nlogn = np.where(n > 0, n * np.log(n), 0.0)
    log_p = np.log(smooth(w @ profiles))
    model = np.asarray(x.multiply(log_p).sum(axis=1)).ravel()
    null = x @ np.log(smooth(pseudobulk))
    dev = 2 * (xlogx - nlogn - model)
    dev0 = 2 * (xlogx - nlogn - null)
    with np.errstate(divide='ignore', invalid='ignore'):
        gain = np.where(dev0 > 0, 1 - dev / dev0, np.nan)
        per_read = np.where(n > 0, dev / n, np.nan)
    return pd.DataFrame({'n_reads': n, 'deviance': dev, 'null_deviance': dev0, 'fit_gain': gain, 'deviance_per_read': per_read})


def pseudobulk_similarity(counts, pseudobulk):
    st = np.asarray(sparse.csr_matrix(counts).sum(axis=0)).ravel()
    a = np.log1p(st / st.sum() * 1e6)
    b = np.log1p(pseudobulk * 1e6)
    return float(np.corrcoef(a, b)[0, 1])


def compute(full, out, variant, pair_id, threads):
    import ga_pairing as ga
    from threadpoolctl import threadpool_limits
    started = time.time()
    done = out / variant / 'pairs' / (pair_id + '.json')
    if done.exists():
        return json.loads(done.read_text())
    work = out / variant / '.work' / pair_id
    work.mkdir(parents=True, exist_ok=True)
    with (work / 'worker.log').open('a', buffering=1) as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log), \
            threadpool_limits(limits=threads):
        run = json.loads((full / variant / 'run.json').read_text())
        pair = ga.read_csv(full / variant / 'pair_results.csv').set_index('pair_id', drop=False).loc[pair_id]
        st = ga.read_csv(full / variant / 'st_meta.csv').set_index('st_id').loc[pair.st_id]
        sc = ga.read_csv(full / variant / 'sc_meta.csv').set_index('sc_id').loc[pair.sc_id]
        ga.check_inputs(st, sc)
        config = ga.compile_pair_config(run['config'], st.path, sc.path, out / variant, pair_id)
        import anndata as ad
        from revise.application.config import _compile_engine_config
        from revise.application.inputs import preprocess_data
        from revise.backend.ops.tacco_runtime import require_tacco
        from revise.framework import REVISEPipeline
        spatial = ad.read_h5ad(st.path)
        reference = ad.read_h5ad(sc.path)
        reference = reference[ga.evaluated_label_mask(reference.obs['Level 1'], run.get('exclude_unknown_labels', False))].copy()
        spatial, reference = preprocess_data(spatial, reference, config)
        expected = spatial.obs_names.astype(str).tolist()
        runtime, io, algorithm = _compile_engine_config(config)
        experiment = run.get('experiment')
        if experiment:
            from ga_platform_off import platform_off
            context = platform_off(experiment)
        else:
            context = contextlib.nullcontext({})
        captured = {}
        with context:
            tl = require_tacco().tl
            inner = tl.annotate

            def capture(*args, **kwargs):
                target = args[0] if args else kwargs['adata']
                captured.update(x=sparse.csr_matrix(target.X, copy=True), obs=target.obs_names.astype(str).tolist(),
                                var=target.var_names.astype(str).tolist(),
                                key=args[2] if len(args) > 2 else kwargs['annotation_key'])
                result = inner(*args, **kwargs)
                captured['reference'] = result[1]
                captured['calls'] = captured.get('calls', 0) + 1
                return result

            tl.annotate = capture
            try:
                execution = REVISEPipeline().run_global_anchoring(
                    svc_type=config.svc_type, application_mode=config.mode,
                    runtime_overrides=runtime, io_overrides=io, algorithm_overrides=algorithm,
                    st_adata=spatial, sc_ref_adata=reference)
            finally:
                tl.annotate = inner
        if captured.get('calls') != 1:
            raise RuntimeError('expected exactly one captured TACCO call')
        posterior = execution.annotated_spatial.obsm['Level 1']
        if posterior.index.astype(str).tolist() != expected or captured['obs'] != expected:
            raise ValueError('spot axis changed')
        types = posterior.columns.astype(str).tolist()
        units = ga.unit_metrics(posterior.to_numpy(), expected, types)
        saved = pd.read_csv(full / variant / 'unit_metrics' / (pair_id + '.csv.gz')).set_index('st_unit_id').loc[expected]
        repro = {m: float(np.abs(units[m].to_numpy() - saved[m].to_numpy()).max()) for m in ga.METRICS}
        ref = captured['reference']
        genes = ref.var_names.astype(str)
        gene_index = pd.Index(captured['var']).get_indexer(genes)
        if (gene_index < 0).any():
            raise ValueError('processed reference genes missing from ST input')
        counts = captured['x'][:, gene_index]
        profiles, pseudobulk = type_profiles(ref.X, ref.obs[captured['key']], types)
        spots = fit_scores(counts, posterior.to_numpy(), profiles, pseudobulk)
        spots.insert(0, 'st_unit_id', expected)
        for m in ga.METRICS:
            spots[m] = units[m].to_numpy()
        (out / variant / 'spots').mkdir(parents=True, exist_ok=True)
        spots.to_csv(out / variant / 'spots' / (pair_id + '.csv.gz'), index=False)
        values = counts.data
        result = dict(pair_id=pair_id, st_id=pair.st_id, sc_id=pair.sc_id, variant=variant,
                      n_units=len(expected), n_genes=len(genes), n_classes=len(types),
                      st_integer_fraction=float(np.mean(np.isclose(values, np.round(values)))) if values.size else 1.0,
                      reproduction_max_abs_diff=repro, pseudobulk_logcpm_pearson=pseudobulk_similarity(counts, pseudobulk),
                      seconds=time.time() - started)
        for col in ['fit_gain', 'deviance_per_read'] + list(ga.METRICS):
            result[col] = float(np.nanmedian(spots[col]))
            result[col + '_mean'] = float(np.nanmean(spots[col]))
        result['fit_gain_nan_spots'] = int(spots.fit_gain.isna().sum())
    done.parent.mkdir(parents=True, exist_ok=True)
    tmp = done.with_suffix('.tmp')
    tmp.write_text(json.dumps(result))
    tmp.replace(done)
    return result


def task(args):
    full, out, variant, pair_id, threads = args
    try:
        return dict(ok=True, result=compute(Path(full), Path(out), variant, pair_id, threads))
    except Exception as exc:
        err = dict(pair_id=pair_id, variant=variant, type=type(exc).__name__, message=str(exc), trace=traceback.format_exc())
        path = Path(out) / variant / 'errors' / (pair_id + '.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(err))
        return dict(ok=False, error=err)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--code', type=Path, required=True)
    ap.add_argument('--full', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--variants', nargs='+', default=['A', 'C'])
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--limit', type=int, default=0, help='first N pairs per variant (smoke test)')
    ap.add_argument('--st-set', choices=['pilot', 'heldout'], default='pilot')
    args = ap.parse_args()
    # The qz job inherits the Jupyter inline backend; ga_pairing.run_all sets the same.
    os.environ['MPLBACKEND'] = 'Agg'
    sys.path[:0] = [str(args.code / 'scripts'), str(args.code)]
    os.environ['PYTHONPATH'] = os.pathsep.join([str(args.code / 'scripts'), str(args.code), os.environ.get('PYTHONPATH', '')])
    sts, pair_ids = pilot_pairs(args.full, args.st_set)
    if args.limit:
        pair_ids = pair_ids[:args.limit]
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = dict(created=time.time(), code=str(args.code), full=str(args.full), variants=args.variants, st=sts,
                    st_set=args.st_set, pairs_per_variant=len(pair_ids), workers=args.workers, threads=args.threads, smooth=SMOOTH,
                    interpreter=sys.executable, limit=args.limit)
    (args.out / ('manifest-limit%d.json' % args.limit if args.limit else 'manifest.json')).write_text(json.dumps(manifest, indent=2))
    jobs = [(str(args.full), str(args.out), v, p, args.threads) for v in args.variants for p in pair_ids]
    done = failed = 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs]):
            r = future.result()
            done += r['ok']
            failed += not r['ok']
            print(time.strftime('%H:%M:%S'), 'done', done, 'failed', failed, 'of', len(jobs),
                  '' if r['ok'] else r['error']['type'] + ': ' + r['error']['message'][:200], flush=True)
    print(json.dumps(dict(status='complete' if not failed else 'complete_with_errors', done=done, failed=failed)), flush=True)


if __name__ == '__main__':
    main()
