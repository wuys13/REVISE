#!/usr/bin/env python3
"""Rerun approved GA pairs with an alternative in-memory reference label set.

The H5AD files are never modified: labels are replaced in memory before preprocessing.
  level1         obs['Level 1'] as delivered (reproduces the frozen run)
  author_broad   obs['author_broad_raw'], the upstream coarse label kept for every cell
  level1_filled  obs['Level 1'], blank cells filled from obs['annotation_level1']
A setting is a label set, optionally followed by '@lamb' (for example level1@0.001): lamb is
TACCO's prefactor of the KL term that ties the type totals to the prior; smaller values let
the data set the type composition.  Without '@' the frozen call is left unchanged.
For every pair the per-spot weights are kept, and concentration is also computed after
summing weights inside fixed lineage compartments, so label granularity can be separated
from the score definition.  Fit scores reuse ga_fit_pilot.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import contextlib
import json
import os
from pathlib import Path
import re
import sys
import time
import traceback

import numpy as np
import pandas as pd
from scipy import sparse

from ga_fit_pilot import SMOOTH, fit_scores, pseudobulk_similarity, type_profiles

LABEL_SETS = ('level1', 'author_broad', 'level1_filled')
COMPARTMENT = {
    'Epithelial': 'parenchyma', 'Epithelial cell': 'parenchyma', 'Malignant': 'parenchyma', 'Malignant cell': 'parenchyma',
    'Gliacyte': 'parenchyma', 'Astrocyte': 'parenchyma', 'Oligodendrocyte': 'parenchyma', 'Neurons': 'parenchyma',
    'Fibroblast': 'stromal', 'Pericyte': 'stromal', 'SMC': 'stromal', 'Mural': 'stromal',
    'Vascular EC': 'endothelial', 'Lymphatic EC': 'endothelial', 'Endothelial': 'endothelial', 'Endothlial': 'endothelial',
    'T': 'T/NK', 'NK': 'T/NK', 'T/NK': 'T/NK', 'B': 'B/Plasma', 'Plasma': 'B/Plasma', 'B/Plasma': 'B/Plasma',
    'Macro': 'myeloid', 'DC': 'myeloid', 'Microglia': 'myeloid', 'Myeloid': 'myeloid', 'Mast': 'mast', 'Prolif': 'prolif',
}
STATS = ('median', 'mean', 'q25', 'q75')


def _key(label):
    return re.sub(r'[^a-z0-9]+', '_', str(label).lower()).strip('_')


_COMPARTMENT_BY_KEY = {_key(k): v for k, v in COMPARTMENT.items()}


def compartment_of(label):
    """Compartment of a label; the pipeline rewrites separators in type names (T/NK -> T_NK), so names are compared by key."""
    try:
        return _COMPARTMENT_BY_KEY[_key(label)]
    except KeyError:
        raise ValueError(f'label without a compartment: {label}') from None


def reference_labels(obs, label_set):
    """Label per cell as text; '' marks a cell without a label."""
    def clean(column):
        s = obs[column].astype(object)
        return s.where(s.notna(), '').astype(str).str.strip()
    level1 = clean('Level 1')
    if label_set == 'level1':
        return level1
    if label_set == 'author_broad':
        return clean('author_broad_raw')
    if label_set == 'level1_filled':
        return level1.where(level1.ne(''), clean('annotation_level1'))
    raise ValueError(label_set)


def parse_setting(text):
    """'level1@0.001' -> ('level1', 0.001, 'level1_lamb0.001'); no '@' keeps the frozen TACCO call."""
    label_set, _, value = text.partition('@')
    if label_set not in LABEL_SETS:
        raise ValueError(f'unknown label set: {label_set}')
    lamb = float(value) if value else None
    if lamb is not None and not lamb > 0:
        raise ValueError('lamb must be positive')
    return label_set, lamb, label_set if lamb is None else f'{label_set}_lamb{lamb:g}'


def collapse(weights, types):
    """Sum type weights inside lineage compartments; unknown labels are an error."""
    groups = [compartment_of(t) for t in types]
    names = sorted(set(groups))
    out = np.zeros((weights.shape[0], len(names)))
    for j, g in enumerate(groups):
        out[:, names.index(g)] += weights[:, j]
    return out, names


def concentration(a):
    a = a / a.sum(axis=1, keepdims=True)
    top = np.sort(a, axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        entropy = -np.where(a > 0, a * np.log(a), 0.0).sum(axis=1)
    k = a.shape[1]
    return pd.DataFrame({'confidence': top[:, -1], 'certainty': 1 - entropy / np.log(k) if k > 1 else np.ones(len(a)),
                         'margin': top[:, -1] - top[:, -2] if k > 1 else top[:, -1], 'entropy': entropy})


def summarize(values):
    x = np.asarray(values, dtype=float)
    x = x[~np.isnan(x)]
    return dict(median=float(np.median(x)), mean=float(x.mean()), q25=float(np.quantile(x, 0.25)), q75=float(np.quantile(x, 0.75)))


def compute(full, out, variant, setting, pair_id, threads):
    import ga_pairing as ga
    from threadpoolctl import threadpool_limits
    started = time.time()
    label_set, lamb, name = parse_setting(setting)
    root = out / name
    done = root / 'pairs' / (pair_id + '.json')
    if done.exists():
        return json.loads(done.read_text())
    work = root / '.work' / pair_id
    work.mkdir(parents=True, exist_ok=True)
    with (work / 'worker.log').open('a', buffering=1) as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log), \
            threadpool_limits(limits=threads):
        run = json.loads((full / variant / 'run.json').read_text())
        pair = ga.read_csv(full / variant / 'pair_results.csv').set_index('pair_id', drop=False).loc[pair_id]
        st = ga.read_csv(full / variant / 'st_meta.csv').set_index('st_id').loc[pair.st_id]
        sc = ga.read_csv(full / variant / 'sc_meta.csv').set_index('sc_id').loc[pair.sc_id]
        ga.check_inputs(st, sc)
        config = ga.compile_pair_config(run['config'], st.path, sc.path, root, pair_id)
        import anndata as ad
        from revise.application.config import _compile_engine_config
        from revise.application.inputs import preprocess_data
        from revise.backend.ops.tacco_runtime import require_tacco
        from revise.framework import REVISEPipeline
        spatial = ad.read_h5ad(st.path)
        reference = ad.read_h5ad(sc.path)
        raw_n = reference.n_obs
        if label_set != 'level1':
            labels = reference_labels(reference.obs, label_set)
            reference.obs['Level 1'] = pd.Categorical(labels.where(labels.ne(''), np.nan))
        reference = reference[ga.evaluated_label_mask(reference.obs['Level 1'], run.get('exclude_unknown_labels', False))].copy()
        labeled_n = reference.n_obs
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
                if lamb is not None:
                    if 'lamb' in kwargs:
                        raise RuntimeError('Unexpected pre-existing lamb override')
                    kwargs['lamb'] = lamb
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
        weights = posterior.to_numpy(dtype=float)
        units = ga.unit_metrics(weights, expected, types)
        repro = None
        if label_set == 'level1' and lamb is None:
            saved = pd.read_csv(full / variant / 'unit_metrics' / (pair_id + '.csv.gz')).set_index('st_unit_id').loc[expected]
            repro = {m: float(np.abs(units[m].to_numpy() - saved[m].to_numpy()).max()) for m in ga.METRICS}
        ref = captured['reference']
        genes = ref.var_names.astype(str)
        gene_index = pd.Index(captured['var']).get_indexer(genes)
        if (gene_index < 0).any():
            raise ValueError('processed reference genes missing from ST input')
        counts = captured['x'][:, gene_index]
        profiles, pseudobulk = type_profiles(ref.X, ref.obs[captured['key']], types)
        spots = fit_scores(counts, weights, profiles, pseudobulk)
        spots.insert(0, 'st_unit_id', expected)
        for m in ga.METRICS:
            spots[m] = units[m].to_numpy()
        merged, compartments = collapse(weights, types)
        coarse = concentration(merged)
        for m in coarse.columns:
            spots['c_' + m] = coarse[m].to_numpy()
        spots['top_compartment'] = np.asarray(compartments, dtype=object)[merged.argmax(axis=1)]
        for d in ['spots', 'weights']:
            (root / d).mkdir(parents=True, exist_ok=True)
        spots.to_csv(root / 'spots' / (pair_id + '.csv.gz'), index=False)
        np.savez_compressed(root / 'weights' / (pair_id + '.npz'), weights=weights.astype(np.float32), types=np.asarray(types, dtype=str),
                            units=np.asarray(expected, dtype=str))
        cells = ref.obs[captured['key']].astype(str).value_counts()
        mass = pd.Series(np.asarray(ref.X.sum(axis=1)).ravel(), index=ref.obs_names).groupby(ref.obs[captured['key']].astype(str).to_numpy()).sum()
        winners = pd.Series(np.asarray(types, dtype=object)[weights.argmax(axis=1)]).value_counts(normalize=True)
        result = dict(pair_id=pair_id, st_id=pair.st_id, sc_id=pair.sc_id, variant=variant, setting=name, label_set=label_set, lamb=lamb,
                      n_units=len(expected), n_genes=len(genes), n_classes=len(types), n_compartments=len(compartments),
                      reference_n_raw=int(raw_n), reference_n_labeled=int(labeled_n), reference_n_cells=int(ref.n_obs),
                      reproduction_max_abs_diff=repro, pseudobulk_logcpm_pearson=pseudobulk_similarity(counts, pseudobulk),
                      deviance_pooled=float(spots.deviance.sum() / spots.n_reads.sum()),
                      types=[dict(cell_type=t, compartment=compartment_of(t), cells=int(cells[t]), rna_fraction=float(mass[t] / mass.sum()),
                                  mean_weight=float(weights[:, j].mean()), winner_fraction=float(winners.get(t, 0.0)))
                             for j, t in enumerate(types)],
                      compartment_mean_weight={c: float(merged[:, j].mean()) for j, c in enumerate(compartments)},
                      seconds=time.time() - started)
        for col in ['deviance_per_read', 'fit_gain'] + list(ga.METRICS) + ['c_' + m for m in coarse.columns]:
            result.update({f'{col}_{k}': v for k, v in summarize(spots[col]).items()})
    done.parent.mkdir(parents=True, exist_ok=True)
    tmp = done.with_suffix('.tmp')
    tmp.write_text(json.dumps(result))
    tmp.replace(done)
    return result


def task(args):
    full, out, variant, setting, pair_id, threads = args
    try:
        return dict(ok=True, result=compute(Path(full), Path(out), variant, setting, pair_id, threads))
    except Exception as exc:
        err = dict(pair_id=pair_id, setting=setting, type=type(exc).__name__, message=str(exc), trace=traceback.format_exc())
        path = Path(out) / parse_setting(setting)[2] / 'errors' / (pair_id + '.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(err))
        return dict(ok=False, error=err)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--code', type=Path, required=True)
    ap.add_argument('--full', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--pairs', type=Path, required=True, help='text file with one approved pair_id per line')
    ap.add_argument('--settings', nargs='+', default=list(LABEL_SETS), help="label set, optionally '@lamb'")
    ap.add_argument('--variant', default='C')
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--limit', type=int, default=0, help='first N pairs per label set (smoke test)')
    args = ap.parse_args()
    # The qz job inherits the Jupyter inline backend; ga_pairing.run_all sets the same.
    os.environ['MPLBACKEND'] = 'Agg'
    sys.path[:0] = [str(args.code / 'scripts'), str(args.code)]
    os.environ['PYTHONPATH'] = os.pathsep.join([str(args.code / 'scripts'), str(args.code), os.environ.get('PYTHONPATH', '')])
    for setting in args.settings:
        parse_setting(setting)
    pair_ids = [p for p in args.pairs.read_text().split() if p]
    approved = set(pd.read_csv(args.full / args.variant / 'pair_results.csv').query("status == 'success'").pair_id)
    if set(pair_ids) - approved:
        raise ValueError('pairs outside the frozen successful set')
    if args.limit:
        pair_ids = pair_ids[:args.limit]
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = dict(created=time.time(), code=str(args.code), full=str(args.full), variant=args.variant, settings=args.settings,
                    pairs=len(pair_ids), workers=args.workers, threads=args.threads, smooth=SMOOTH, compartment=COMPARTMENT,
                    interpreter=sys.executable, limit=args.limit)
    (args.out / ('manifest-limit%d.json' % args.limit if args.limit else 'manifest-%d.json' % time.time())).write_text(json.dumps(manifest, indent=2))
    jobs = [(str(args.full), str(args.out), args.variant, s, p, args.threads) for s in args.settings for p in pair_ids]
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
