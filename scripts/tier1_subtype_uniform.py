"""C1 and C2 for hST and sST (spot level) with one subtype rule for every method (user decision 2026-12-14).

hST and sST REVISE outputs have no Level2: only the iST cluster route sets ``local_refinement.subtype_column``. So the
subtype-dependent metrics are n/a for every hST/sST method in the 2026-12-09 rescoring. Here every method, REVISE
included, gets the same treatment:

* subtype count per Level1 = number of distinct fine labels (Level2) of the slice's scRNA reference within that Level1
  (the reference that REVISE used, recorded in the core scoring argv as ``--reference`` / ``--reference-label-col``);
* subtypes = Leiden inside each Level1 of the method's own scored units, on the method's own PCA embedding
  (``tier1_metrics.subcluster_within_types``, the routine the core scorer uses for methods without their own Level2);
* C1 and C2 are then computed as in the core scorer: C1 by ``c1_region_specific_subtypes`` on the Raw region map of the
  scored units, C2 as the fraction of subtype pairs with |z| > 2 under 1,000 seeded label permutations on the
  spatial kNN graph.

Inputs are the finished core cases, read only: hST from ``tier1_protocol_rescore_20261209`` and sST from the spot track
``tier1_sst_spot_20261210``. Results go to an isolated root, one folder per slice and method.

    run      --root R --modality hST|sST [--sample-id ...] [--workers N]
    collect  --root R --out long.csv
"""

from __future__ import annotations

import argparse
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_metrics as metrics  # noqa: E402
from revise.utils.labels import normalize_cell_type_label  # noqa: E402

PROJECT = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
CELL = PROJECT / 'tier1_protocol_rescore_20261209'
SPOT = PROJECT / 'tier1_sst_spot_20261210'
CELL_BASELINES = PROJECT / 'tier1_sst_cell_baselines_20261213'
CELL_BASELINES_GAPFILL = PROJECT / 'tier1_sst_cell_baselines_gapfill_20261214'   # 12 slices whose images arrived 2026-12-14
CELL_RAW = PROJECT / 'tier1_sst_cell_raw_20261214'
# 'sST-cell': the sST cell-level cases (REVISE virtual cells; Raw-cell = the parent spot's Raw profile on those cells)
METHODS = {'hST': ('Raw', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg', 'REVISE'),
           'sST': ('Raw', 'TESLA', 'iStar', 'Spotiphy', 'REVISE'),
           'sST-cell': ('Raw-cell', 'TESLA', 'iStar', 'Spotiphy', 'REVISE')}
FINE_COLUMNS = ('Level2', 'Level 2', 'revise_Level2', 'revise_fine', 'subclass_label')
METRIC_NAMES = ('C1_region_subtypes', 'C2_nhood_enrichment')
RULE = 'subtypes=Leiden within Level1 for every method; count per Level1 = reference Level2 count'


def now():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 22), b''):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write_json(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.next')
    temp.write_text(json.dumps(value, indent=2, sort_keys=True, default=str))
    temp.replace(path)


def write_csv(path, table):
    path = Path(path)
    temp = path.with_name(path.name + '.next')
    table.to_csv(temp, index=False)
    temp.replace(path)


def switch(argv, name, default=None):
    return argv[argv.index(name) + 1] if name in argv else default


def values_after(argv, name):
    if name not in argv:
        return []
    out = []
    for value in argv[argv.index(name) + 1:]:
        if value.startswith('--'):
            break
        out.append(value)
    return out


def norm_label(value):
    return normalize_cell_type_label(str(value))


# ---------------------------------------------------------------- cases
def cell_receipt(sid, method):
    return CELL / 'work' / sid / 'detail' / sid / method / 'receipt.json'


def slices(modality):
    out = []
    for work in sorted((CELL / 'work').iterdir()):
        path = cell_receipt(work.name, 'REVISE')
        if path.is_file() and switch(read(path)['argv'], '--modality') == modality.split('-')[0]:
            out.append(work.name)
    return out


def core_case(sid, modality, method):
    """(case dir, argv, input path) of the finished core score this pass reads, or (None, reason)."""
    if modality == 'hST' or (modality == 'sST-cell' and method == 'REVISE'):
        case = cell_receipt(sid, method).parent
        if not (case / 'receipt.json').is_file():
            return None, 'no core case'
        receipt = read(case / 'receipt.json')
        if receipt.get('metric_file_sha256') != sha256(case / 'metrics.csv'):
            return None, 'core metrics differ from their receipt'
        return (case, receipt['argv'], receipt['input_path']), None
    if modality == 'sST-cell':
        case, level = (CELL_RAW if method == 'Raw-cell' else CELL_BASELINES) / 'work' / sid / method / 'score', 'cell'
        if method != 'Raw-cell' and not (case / 'receipt.json').is_file():
            case = CELL_BASELINES_GAPFILL / 'work' / sid / method / 'score'
    else:
        case, level = SPOT / 'work' / sid / 'detail' / method, 'spot'
    if not (case / 'receipt.json').is_file():
        return None, f'no {level}-level case'
    receipt = read(case / 'receipt.json')
    if receipt.get('status') != 'ok' or receipt.get('metric_file_sha256') != sha256(case / 'metrics.csv'):
        return None, f"{level}-level case not ok ({receipt.get('status')})"
    argv = receipt['argv']
    return (case, argv, switch(argv, '--adata') or switch(argv, '--raw')), None


# ---------------------------------------------------------------- subtype counts from the reference
def reference_targets(sid):
    """Level2 count per Level1 of the slice's scRNA reference, from the core REVISE argv of the slice."""
    argv = read(cell_receipt(sid, 'REVISE'))['argv']
    path, label_col = switch(argv, '--reference'), switch(argv, '--reference-label-col')
    record = {'reference': path, 'reference_label_col': label_col}
    if not path or not Path(path).is_file():
        return {}, dict(record, note='no reference in the core argv')
    reference = ad.read_h5ad(path, backed='r')
    try:
        obs = reference.obs
        label_col = label_col if label_col in obs else metrics._first_filled(obs, metrics.LABEL_CANDIDATES)
        fine_col = next((c for c in FINE_COLUMNS if c in obs and metrics._clean_labels(obs[c]).notna().any()), None)
        record.update(reference_label_col=label_col, fine_column=fine_col,
                      reference_state=[os.path.getsize(path), os.stat(path).st_mtime_ns])
        if label_col is None or fine_col is None:
            return {}, dict(record, note='reference has no Level2 column')
        table = pd.DataFrame({'l1': metrics._clean_labels(obs[label_col]).to_numpy(),
                              'l2': metrics._clean_labels(obs[fine_col]).to_numpy()}).dropna()
    finally:
        reference.file.close()
    table['l1'] = table.l1.map(norm_label)
    counts = table.groupby('l1').l2.nunique()
    return {str(k): int(v) for k, v in counts.items()}, dict(record, note='ok')


# ---------------------------------------------------------------- embedding (as the core scorer builds it)
def embedding_for(argv, input_path, method, units, eligible):
    """PCA embedding of the eligible units, built the way the core scorer did for this case."""
    source = ad.read_h5ad(input_path, backed='r')
    raw_path = switch(argv, '--raw')
    raw = source if input_path == raw_path else ad.read_h5ad(raw_path, backed='r')
    try:
        if not source.obs_names.astype(str).equals(units.index):
            raise ValueError('scored units differ from the method input axis')
        positions = np.flatnonzero(eligible.to_numpy())
        embedding_key = switch(argv, '--embedding-key')
        if embedding_key:
            return np.asarray(source.obsm[embedding_key], dtype=np.float32)[positions, :metrics.N_PCS]
        modality = switch(argv, '--modality')
        raw_scale = metrics.resolve_scale(switch(argv, '--raw-scale', 'auto'), modality, 'Raw', raw)
        axes = []
        for value in values_after(argv, '--common-with'):
            other = ad.read_h5ad(value, backed='r')
            try:
                axes.append(other.var_names.copy())
            finally:
                other.file.close()
        raw_features = None
        if modality != 'iST':
            raw_ln = metrics._normalized_raw(raw.to_memory(), raw_scale, raw.obs_names)
            raw_features = metrics.raw_feature_genes(raw_ln, modality)
            del raw_ln
        genes = metrics.shared_genes(raw, source.var_names, axes, modality, raw_features=raw_features)
        if len(genes) < 2:
            return None
        block = source[positions, :].to_memory()
        scale = metrics.resolve_scale(switch(argv, '--scale', 'auto'), modality, method, source)
        block = metrics.lognorm(block, scale if method != 'Raw' else raw_scale)
        block.var_names_make_unique()
        return metrics.pca_embedding(block[:, genes].X, int(switch(argv, '--seed', 0)))
    finally:
        source.file.close()
        if raw is not source:
            raw.file.close()


# ---------------------------------------------------------------- one case
def truthy(series):
    return series.map(lambda x: str(x).lower() == 'true')


def score_case(root, sid, modality, method, targets_path):
    dest = root / 'work' / sid / method
    dest.mkdir(parents=True, exist_ok=True)
    found, reason = core_case(sid, modality, method)
    targets = pd.read_csv(targets_path, dtype={'level1': str}, keep_default_na=False)
    target = dict(zip(targets.level1, targets.k.astype(int)))
    script = Path(__file__).resolve()
    if found is None:
        signature = {'missing': reason, 'targets_sha256': sha256(targets_path)}
    else:
        case, argv, input_path = found
        signature = {'core_metrics_sha256': sha256(case / 'metrics.csv'), 'units_sha256': sha256(case / 'units.csv'),
                     'input_state': [os.path.getsize(input_path), os.stat(input_path).st_mtime_ns],
                     'targets_sha256': sha256(targets_path), 'metrics_module_sha256': sha256(metrics.__file__),
                     'script_sha256': sha256(script)}
    done = dest / 'receipt.json'
    if done.is_file() and read(done).get('signature') == signature:
        return method, 'cached'
    start = time.monotonic()
    rows, extra = {}, {}
    if found is None:
        rows = {m: metrics.na(reason) for m in METRIC_NAMES}
    elif targets.empty:
        rows = {m: metrics.na('reference has no Level2 to set the subtype count') for m in METRIC_NAMES}
    else:
        units = pd.read_csv(case / 'units.csv', dtype={'unit_id': str}, keep_default_na=False).set_index('unit_id')
        eligible = truthy(units['included']) & units['Level1'].ne('')
        n = int(eligible.sum())
        emb = embedding_for(argv, input_path, method, units, eligible) if n >= 10 else None
        if emb is None:
            rows = {m: metrics.na('no embedding or fewer than ten units', n) for m in METRIC_NAMES}
        else:
            seed = int(switch(argv, '--seed', 0))
            broad = units.loc[eligible, 'Level1'].to_numpy().astype(str)
            fine = metrics.subcluster_within_types(emb, broad, target, seed)
            split = sorted({b for b, f in zip(broad, fine) if not f.endswith('|0')})
            extra['subtyped_level1'] = split
            extra['n_subtypes'] = int(len(np.unique(fine)))
            write_csv(dest / 'subtypes.csv', pd.DataFrame({'unit_id': units.index[eligible], 'subtype': fine}))
            spatial = truthy(units.loc[eligible, 'spatial_eligible']).to_numpy()
            xy = units.loc[eligible, ['x', 'y']].apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
            spatial &= np.isfinite(xy).all(axis=1)
            note = f'{RULE}; subtyped Level1={len(split)}'
            if spatial.sum() < 2:
                rows = {m: metrics.na('needs finite spatial coordinates', int(spatial.sum())) for m in METRIC_NAMES}
            else:
                region = units.loc[eligible, 'region'].replace('', None).to_numpy()[spatial]
                region = None if pd.isna(region).all() else region
                c1, table = metrics.c1_region_specific_subtypes(broad[spatial], fine[spatial], region, seed)
                rows['C1_region_subtypes'] = replace(c1, note=f'{note}; {c1.note}') if c1.status == 'ok' else c1
                if table is not None:
                    write_csv(dest / 'region_enrichment.csv', table)
                categories = pd.Categorical(fine[spatial])
                if not split:   # every Level1 kept whole: C2 would measure Level1, not subtype, neighbourhoods
                    rows['C2_nhood_enrichment'] = metrics.na('no Level1 with two or more reference Level2 subtypes',
                                                             int(spatial.sum()))
                elif len(categories.categories) < 2:
                    rows['C2_nhood_enrichment'] = metrics.na('fewer than 2 subtypes', int(spatial.sum()))
                else:
                    graph = metrics.knn_graph(xy[spatial])
                    z, contacts = metrics.full_slice_neighborhood_enrichment(graph, categories, metrics.N_PERMS_NHOOD, seed)
                    left, right = np.triu_indices(len(z), k=1)
                    write_csv(dest / 'neighborhood_pairs.csv', pd.DataFrame({
                        'subtype_a': categories.categories[left], 'subtype_b': categories.categories[right],
                        'z_score': z[left, right], 'contacts': contacts[left, right]}))
                    pairs = np.nan_to_num(np.asarray(z)[left, right])
                    rows['C2_nhood_enrichment'] = metrics.ok(
                        np.mean(np.abs(pairs) > 2), int(spatial.sum()),
                        f'{note}; pairs={len(pairs)}; perms={metrics.N_PERMS_NHOOD}')
    table = pd.DataFrame([{'sample_id': sid, 'modality': modality, 'method': method, 'metric': m,
                           'value': r.value, 'n_units': r.n_units, 'status': r.status, 'note': r.note}
                          for m, r in rows.items()])
    write_csv(dest / 'metrics.csv', table)
    write_json(done, {'signature': signature, 'metrics_sha256': sha256(dest / 'metrics.csv'),
                      'core_case': None if found is None else str(found[0]), 'input_path': None if found is None
                      else found[2], 'elapsed_seconds': round(time.monotonic() - start, 1),
                      'host': os.uname().nodename, 'utc': now(), **extra})
    return method, 'ok'


def run_slice(root, sid, modality):
    work = root / 'work' / sid
    work.mkdir(parents=True, exist_ok=True)
    with open(work / '.lock', 'a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return sid, 'locked elsewhere'
        targets_path = work / 'targets.csv'
        target, record = reference_targets(sid)
        labels = set()
        for method in METHODS[modality]:
            found, _ = core_case(sid, modality, method)
            if found is not None:
                labels |= set(pd.read_csv(found[0] / 'units.csv', usecols=['Level1'], dtype=str,
                                          keep_default_na=False).Level1) - {''}
        rows = [{'level1': l1, 'k': int(target.get(norm_label(l1), 1)), 'in_reference': norm_label(l1) in target}
                for l1 in sorted(labels)]
        table = pd.DataFrame(rows, columns=['level1', 'k', 'in_reference'])
        if not target:
            table = table.iloc[0:0]
        write_csv(targets_path, table)
        write_json(work / 'targets.json', dict(record, units_level1=len(labels),
                                               matched=int(table.in_reference.sum()) if len(table) else 0,
                                               subtyped=int((table.k >= 2).sum()) if len(table) else 0, utc=now()))
        statuses = {}
        for method in METHODS[modality]:
            try:
                statuses[method] = score_case(root, sid, modality, method, targets_path)[1]
            except Exception as error:  # keep going; the receipt is not written, so a rerun retries
                statuses[method] = f'error: {type(error).__name__}: {error}'
                (work / method).mkdir(exist_ok=True)
                (work / method / 'error.txt').write_text(traceback.format_exc())
            print(time.strftime('%H:%M:%S'), sid, method, statuses[method], flush=True)
        write_json(work / 'done.json', {'statuses': statuses, 'utc': now(), 'host': os.uname().nodename})
        return sid, 'ok' if all(s in ('ok', 'cached') for s in statuses.values()) else 'failed'


def run(args):
    root = Path(args.root)
    root.mkdir(parents=True, exist_ok=True)
    sids = args.sample_id or slices(args.modality)
    print(now(), f'{len(sids)} {args.modality} slices, {args.workers} workers', flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        futures = {pool.submit(run_slice, root, sid, args.modality): sid for sid in sids}
        for future in as_completed(futures):
            try:
                print(now(), 'SLICE', *future.result(), flush=True)
            except Exception as error:
                print(now(), 'SLICE', futures[future], 'error', error, flush=True)


def collect(args):
    root = Path(args.root)
    frames = []
    for path in sorted(root.glob('work/*/*/metrics.csv')):
        receipt = path.with_name('receipt.json')
        if receipt.is_file() and read(receipt)['metrics_sha256'] == sha256(path):
            frames.append(pd.read_csv(path, keep_default_na=False))
    table = pd.concat(frames, ignore_index=True)
    write_csv(Path(args.out), table)
    print(table.groupby(['modality', 'metric', 'status']).size().to_string())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    r = sub.add_parser('run')
    r.add_argument('--root', required=True)
    r.add_argument('--modality', required=True, choices=sorted(METHODS))
    r.add_argument('--sample-id', action='append')
    r.add_argument('--workers', type=int, default=4)
    c = sub.add_parser('collect')
    c.add_argument('--root', required=True)
    c.add_argument('--out', required=True)
    args = parser.parse_args(argv)
    {'run': run, 'collect': collect}[args.command](args)


if __name__ == '__main__':
    main()
