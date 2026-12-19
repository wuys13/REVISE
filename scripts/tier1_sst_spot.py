#!/usr/bin/env python3
"""sST spot track: every sST method summed back to the Raw Visium spots and scored on the delivered spot labels.

Why (user decision 2026-12-10): at cell level the sST REVISE virtual cells carry REVISE's own predicted Level1, so
its label metrics measure self-consistency, while Raw / type-mean use the delivered spot annotation and TESLA / iStar /
Spotiphy have no labels at all. The spot track puts every method on the same units (Raw spots) and the same labels
(raw.h5ad revise_Level1). Both tracks are kept and compared; the cell-level root is never written to.

  aggregate : one method output -> spots x genes (h5ad). REVISE and Spotiphy by obs['spot_name']; TESLA and iStar by
              the pixels whose centre lies inside the 55 um spot (radius 0.275 x the median spot pitch, in the
              delivered coordinate units that obsm['spatial'] of every image baseline uses). A log1p-flagged matrix is
              expm1-ed before summing. Only spots with at least one unit are written; obs has no label column, so the
              scorer labels every spot with Raw's own Level1.
  run       : QZ driver. Takes sST slices whose cell-level scoring is done, aggregates their methods, then scores
              REVISE (selects the slice resolution on the protocol graph), Raw, type-mean and the image baselines with
              the cell-level Raw argv as template (same reference, gene sets, CellPhoneDB, gene-axis rule), and C4 as
              a second --c4-only pass. Output: <root>/work/<sid>/.
  compare   : cell-level (core + cluster overlay + C4 overlay) and spot-level values in one long table.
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

# numpy advises transparent huge pages for large arrays; reads into such memory crawl on the shared hcufs disk
# (h5py ~1 MB/s with it, ~100 MB/s without, measured 2026-12-10). Memory advice only: values are unchanged.
os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tier1_protocol_rescore as rescore  # noqa: E402  (standard library only)

R = rescore.R
CELL = R / 'tier1_protocol_rescore_20261209'
SPOT = R / 'tier1_sst_spot_20261210'
LOCAL_ENV = Path('/root/revise_envs/rescore_20261209')
SPOT_RADIUS_OVER_PITCH = 27.5 / 100.0          # Visium: 55 um spots on a 100 um centre-to-centre pitch
BY_NAME = ('REVISE', 'Spotiphy')
BY_POSITION = ('TESLA', 'iStar')
ORDER = ('REVISE', 'Raw', 'type-mean', 'TESLA', 'iStar', 'Spotiphy')
CHUNK_VALUES = 150_000_000                     # values per dense read block (~600 MB float32)


# ---------------------------------------------------------------- aggregation
def spot_radius(raw_xy):
    import numpy as np
    from scipy.spatial import cKDTree
    raw_xy = np.asarray(raw_xy, float)
    pitch = float(np.median(cKDTree(raw_xy).query(raw_xy, k=2)[0][:, 1]))
    return SPOT_RADIUS_OVER_PITCH * pitch, pitch


def assign_by_name(spot_names, raw_names):
    """Row -> Raw spot index; every name must be a Raw spot."""
    import pandas as pd
    index = pd.Index(raw_names).get_indexer(pd.Index(spot_names).astype(str))
    if (index < 0).any():
        missing = pd.Index(spot_names)[index < 0].unique()
        raise ValueError(f'{len(missing)} spot_name values are not Raw spots, e.g. {list(missing[:3])}')
    return index


def assign_by_position(xy, raw_xy, radius):
    """Row -> index of the Raw spot whose circle holds the row's centre, or -1 (between spots)."""
    import numpy as np
    from scipy.spatial import cKDTree
    distance, nearest = cKDTree(np.asarray(raw_xy, float)).query(np.asarray(xy, float), distance_upper_bound=radius)
    return np.where(np.isfinite(distance), nearest, -1).astype(np.int64)


READ_WORKERS = 12                              # processes that read / decompress row bands of one matrix


def dense_layout(path):
    """Dense X: dict(n_obs, n_vars, band_rows), bands aligned to whole chunk rows (a chunk is never decompressed
    twice); None when X is not a dense array."""
    import h5py
    with h5py.File(path, 'r') as handle:
        X = handle['X']
        if not isinstance(X, h5py.Dataset):
            return None
        n_obs, n_vars = X.shape
        rows = max(1, CHUNK_VALUES // max(n_vars, 1))
        if X.chunks:
            rows = max(X.chunks[0], rows // X.chunks[0] * X.chunks[0])
        return dict(n_obs=n_obs, n_vars=n_vars, band_rows=int(rows), chunked=bool(X.chunks))


def read_rows(path, start, end):
    import h5py
    import numpy as np
    with h5py.File(path, 'r') as handle:
        return np.asarray(handle['X'][start:end])


def band_sums(path, layout, start, end, rows, logged):
    """Sum rows [start, end) of a dense X into their spots: (spot ids, sums). rows = spot id per row, -1 = none."""
    import numpy as np
    from scipy import sparse
    keep = np.flatnonzero(rows >= 0)
    block = read_rows(path, start, end)[keep]
    if logged:
        block = np.expm1(block)
    ids, inverse = np.unique(rows[keep], return_inverse=True)
    pool = sparse.csr_matrix((np.ones(len(keep)), (inverse, np.arange(len(keep)))), shape=(len(ids), len(keep)))
    return ids, np.asarray(pool @ block, dtype=np.float64)


def _dense_sums(path, layout, spots, logged, total, workers):
    import concurrent.futures as cf
    import multiprocessing
    import numpy as np
    step = layout['band_rows']
    bands = [(lo, min(layout['n_obs'], lo + step)) for lo in range(0, layout['n_obs'], step)]
    bands = [(lo, hi) for lo, hi in bands if (spots[lo:hi] >= 0).any()]
    if workers <= 1 or len(bands) <= 1:
        for lo, hi in bands:
            ids, sums = band_sums(path, layout, lo, hi, spots[lo:hi], logged)
            total[ids] += sums
        return
    with cf.ProcessPoolExecutor(min(workers, len(bands)), mp_context=multiprocessing.get_context('spawn')) as pool:
        futures = [pool.submit(band_sums, path, layout, lo, hi, spots[lo:hi], logged) for lo, hi in bands]
        for future in cf.as_completed(futures):
            ids, sums = future.result()
            total[ids] += sums


def _sparse_sums(handle, n_vars, spots, logged, total):
    import anndata as ad
    import numpy as np
    from scipy import sparse
    X = handle['X']
    n_obs = int(X.attrs['shape'][0])
    step = max(256, CHUNK_VALUES // max(n_vars, 1))
    if X.attrs.get('encoding-type') == 'csr_matrix':
        indptr = X['indptr'][:]
        pieces = ((s, min(n_obs, s + step)) for s in range(0, n_obs, step))
        blocks = ((s, sparse.csr_matrix((X['data'][int(indptr[s]):int(indptr[e])],
                                         X['indices'][int(indptr[s]):int(indptr[e])],
                                         indptr[s:e + 1] - indptr[s]), shape=(e - s, n_vars))) for s, e in pieces)
    else:
        blocks = [(0, sparse.csr_matrix(ad.io.read_elem(X)))]
    for start, block in blocks:
        rows = spots[start:start + block.shape[0]]
        keep = np.flatnonzero(rows >= 0)
        if not len(keep):
            continue
        block = block[keep]
        if logged:
            block = block.expm1()
        pool = sparse.csr_matrix((np.ones(len(keep)), (rows[keep], np.arange(len(keep)))),
                                 shape=(total.shape[0], len(keep)))
        total += (pool @ block).toarray()


def aggregate(path, raw_names, raw_xy, method, workers=READ_WORKERS):
    """Sum one method's units to the Raw spots. Returns (AnnData spots x genes, record)."""
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    from scipy import sparse
    raw_names = pd.Index(raw_names).astype(str)
    radius, pitch = spot_radius(raw_xy)
    with h5py.File(path, 'r') as handle:
        var_names = pd.Index(ad.io.read_elem(handle['var']).index.astype(str))
        logged = 'log1p' in handle['uns'] if 'uns' in handle else False
        if method in BY_NAME:
            spots = assign_by_name(np.asarray(ad.io.read_elem(handle['obs']['spot_name'])).astype(str), raw_names)
            how = "obs['spot_name']"
        elif method in BY_POSITION:
            spots = assign_by_position(np.asarray(handle['obsm']['spatial'][:], float)[:, :2], raw_xy, radius)
            how = f"obsm['spatial'] inside the spot circle (radius {radius:.4g} = 0.275 x pitch {pitch:.4g})"
        else:
            raise ValueError(f'no spot assignment rule for {method}')
        total = np.zeros((len(raw_names), len(var_names)), dtype=np.float64)
        layout = dense_layout(path)
        if layout is None:
            _sparse_sums(handle, len(var_names), spots, logged, total)
    if layout is not None:
        _dense_sums(path, layout, spots, logged, total, workers)
    units = np.bincount(spots[spots >= 0], minlength=len(raw_names))
    covered = np.flatnonzero(units > 0)
    out = ad.AnnData(X=sparse.csr_matrix(total[covered].astype(np.float32)),
                     obs=pd.DataFrame({'units_in_spot': units[covered]}, index=raw_names[covered]),
                     var=pd.DataFrame(index=var_names))
    out.obsm['spatial'] = np.asarray(raw_xy, float)[covered]
    record = dict(method=method, source=str(path), source_bytes=os.path.getsize(path),
                  source_mtime_ns=os.stat(path).st_mtime_ns, assignment=how, spot_radius=radius, spot_pitch=pitch,
                  n_source_units=int(len(spots)), n_units_in_spots=int((spots >= 0).sum()),
                  n_raw_spots=int(len(raw_names)), n_spots_covered=int(len(covered)),
                  spot_coverage=float(len(covered) / len(raw_names)),
                  units_per_spot_median=float(np.median(units[covered])) if len(covered) else 0.0,
                  source_scale='log1p, expm1 before summing' if logged else 'as delivered (not logged)',
                  read=('sparse rows' if layout is None else f"{layout['band_rows']}-row bands") + f', {workers} workers',
                  scored_with="--scale counts (normalize_total + log1p of the spot sums)")
    out.uns['spot_aggregate'] = record
    return out, record


def read_raw_axis(raw_path):
    import anndata as ad
    import numpy as np
    raw = ad.read_h5ad(raw_path, backed='r')
    try:
        return raw.obs_names.astype(str), np.asarray(raw.obsm['spatial'], float)[:, :2]
    finally:
        raw.file.close()


# ---------------------------------------------------------------- scoring commands
def _replace(argv, flag, values):
    """Replace the value(s) of one flag (a nargs='+' flag takes every value up to the next --flag)."""
    i = argv.index(flag)
    j = i + 1
    while j < len(argv) and not argv[j].startswith('--'):
        j += 1
    return argv[:i + 1] + list(values) + argv[j:]


def _drop(argv, flags, with_value=()):
    out, skip = [], False
    for arg in argv:
        if skip:
            skip = False
            continue
        if arg in with_value:
            skip = True
            continue
        if arg not in flags:
            out.append(arg)
    return out


def spot_argv(template, *, python, scorer, method, adata, common, case, resolution_file, c4_threads=None):
    """The cell-level Raw command of the slice, pointed at the spot track. c4_threads: the --c4-only pass."""
    if '--adata' in template or '--positions' in template or '--units-file' in template:
        raise ValueError('the template must be the cell-level Raw command')
    argv = list(template)
    argv[0], argv[1] = str(python), str(scorer)
    argv[argv.index('--method') + 1] = method
    argv = _replace(argv, '--common-with', [str(p) for p in common])
    argv = _replace(argv, '--resolution-file', [str(resolution_file)])
    if c4_threads is None:
        argv = _replace(argv, '--detail', [str(case)])
        argv = _replace(argv, '--out', [str(case / 'computing.csv')])
    else:
        argv = _drop(argv, {'--defer-c4', '--reuse-silhouette-distances'}, with_value={'--exact-threads'})
        argv = _replace(argv, '--detail', [str(case / 'c4')])
        argv = _replace(argv, '--out', [str(case / 'c4' / 'computing.csv')])
        argv += ['--c4-only', '--c4-threads', str(c4_threads)]
    if adata is not None:
        argv += ['--adata', str(adata), '--scale', 'counts']
    return argv


def cell_outputs(sid):
    """{method: output path} that the cell-level scoring of this slice actually used, plus the Raw template argv."""
    detail = CELL / 'work' / sid / 'detail' / sid
    template = rescore.read(detail / 'Raw' / 'receipt.json')['argv']
    raw = template[template.index('--raw') + 1]
    outputs = {'Raw': None, 'type-mean': None, 'REVISE': template[template.index('--revise-h5ad') + 1]}
    for method in BY_POSITION + ('Spotiphy',):
        receipt = detail / method / 'receipt.json'
        if receipt.is_file():
            argv = rescore.read(receipt)['argv']
            if '--adata' in argv and Path(argv[argv.index('--adata') + 1]).is_file():
                outputs[method] = argv[argv.index('--adata') + 1]
    return raw, outputs, template


def local_env():
    for name in ('venv', 'optional', 'package'):
        if not (LOCAL_ENV / f'.{name}.json').is_file():
            raise SystemExit(f'{LOCAL_ENV / name} is not a verified local copy (run the cell-level scorer here first)')
    env = dict(os.environ, PYTHONPATH=str(LOCAL_ENV / 'optional'), REVISE_TIER1_PACKAGE_ROOT=str(LOCAL_ENV / 'package'),
               MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')
    return str(LOCAL_ENV / 'venv' / 'bin' / 'python'), env


def run_scorer(argv, case, env, out_name='metrics.csv'):
    """Run one scorer command into case/; write metrics + receipt. Returns the status."""
    temp = Path(argv[argv.index('--out') + 1])
    temp.parent.mkdir(parents=True, exist_ok=True)
    temp.unlink(missing_ok=True)
    start = time.monotonic()
    with (temp.parent / 'compute.log').open('w') as log:
        code = subprocess.run(argv, cwd=R, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    status = 'ok' if code == 0 and temp.is_file() else f'error (exit {code})'
    if status == 'ok':                        # the scorer exits 0 with an 'error' row when one metric fails
        with temp.open(newline='') as handle:
            failed = [row['metric'] for row in csv.DictReader(handle) if row['status'] == 'error']
        if failed:
            status = f'error in {", ".join(failed)}'
    target = temp.with_name(out_name)
    if status == 'ok':
        temp.replace(target)
    rescore.write(temp.parent / 'receipt.json', {
        'status': status, 'argv': argv, 'scorer_sha256': rescore.sha256(argv[1]),
        'inputs': {p: [os.path.getsize(p), os.stat(p).st_mtime_ns] for p in argv
                   if p.endswith('.h5ad') and Path(p).is_file()},
        'metric_file_sha256': rescore.sha256(target) if status == 'ok' else None,
        'elapsed_seconds': round(time.monotonic() - start, 2), 'host': os.uname().nodename, 'utc': rescore.now()})
    return status


def run_slice(sid, args, python, env):
    work = args.root / 'work' / sid
    raw, outputs, template = cell_outputs(sid)
    raw_names, raw_xy = read_raw_axis(raw)
    spot_files, records = {}, {}
    for method, path in outputs.items():
        if path is None:
            continue
        target = work / 'spot' / f'{method}.h5ad'
        manifest = target.with_suffix('.json')
        source = [os.path.getsize(path), os.stat(path).st_mtime_ns]
        if manifest.is_file() and target.is_file() and rescore.read(manifest).get('source_state') == source:
            records[method] = rescore.read(manifest)
        else:
            start = time.monotonic()
            adata, record = aggregate(path, raw_names, raw_xy, method, workers=args.read_workers)
            target.parent.mkdir(parents=True, exist_ok=True)
            adata.write_h5ad(target.with_suffix('.h5ad.next'))
            target.with_suffix('.h5ad.next').replace(target)
            record.update(source_state=source, output=str(target), output_sha256=rescore.sha256(target),
                          elapsed_seconds=round(time.monotonic() - start, 1), utc=rescore.now())
            rescore.write(manifest, record)
            records[method] = record
            print(time.strftime('%H:%M:%S'), 'AGGREGATED', sid, method,
                  f"{record['n_spots_covered']}/{record['n_raw_spots']} spots", f"{record['elapsed_seconds']}s",
                  flush=True)
        spot_files[method] = target
    common = [raw] + [spot_files[m] for m in ORDER if m in spot_files]
    scorer = args.root / 'scripts' / 'tier1_metrics.py'
    resolution = work / 'detail' / 'REVISE' / 'resolution.json'
    statuses = {}
    for method in ORDER:
        if method not in ('Raw', 'type-mean') and method not in spot_files:
            continue
        case = work / 'detail' / method
        if method != 'REVISE' and statuses.get('REVISE') not in (None, 'ok'):
            statuses[method] = 'skipped: REVISE failed'
            continue
        for c4 in (None, args.c4_threads):
            folder = case if c4 is None else case / 'c4'
            done = folder / 'receipt.json'
            if done.is_file() and rescore.read(done).get('status') == 'ok':
                status = 'ok'
            else:
                argv = spot_argv(template, python=python, scorer=scorer, method=method,
                                 adata=spot_files.get(method), common=common, case=case,
                                 resolution_file=resolution, c4_threads=c4)
                status = run_scorer(argv, folder, env)
                print(time.strftime('%H:%M:%S'), 'SCORED', sid, method, 'C4' if c4 else 'core', status, flush=True)
            statuses[method if c4 is None else f'{method} C4'] = status
    record = {'statuses': statuses, 'aggregates': records, 'utc': rescore.now()}
    # spot_done.json only when every score is ok; otherwise the next run retries (finished cases are kept)
    rescore.write(work / ('spot_done.json' if all(s == 'ok' for s in statuses.values()) else 'spot_failed.json'), record)


def sst_slices():
    return sorted(sid for sid, modality in rescore.slices().items() if modality == 'sST')


def run(args):
    import fcntl
    python, env = local_env()
    env.update(OPENBLAS_NUM_THREADS=str(args.threads), OMP_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads), NUMBA_NUM_THREADS=str(args.threads))
    scorer = args.root / 'scripts' / 'tier1_metrics.py'
    setup = rescore.read(args.root / 'setup.json')
    if setup['scripts']['tier1_metrics.py'] != rescore.sha256(scorer):
        raise SystemExit(f'{scorer} differs from setup.json')
    wanted = args.sample_id or sst_slices()
    lock = threading.Lock()
    taken = set()

    def ready():
        return [sid for sid in wanted if sid not in taken
                and (CELL / 'work' / sid / 'scoring_done.json').is_file()
                and not (args.root / 'work' / sid / 'spot_done.json').is_file()]

    def finished():
        return all((args.root / 'work' / sid / 'spot_done.json').is_file() for sid in wanted)

    def worker():
        while True:
            held = None
            with lock:
                for sid in ready():
                    work = args.root / 'work' / sid
                    work.mkdir(parents=True, exist_ok=True)
                    handle = open(work / '.spot.lock', 'a')
                    try:
                        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        handle.close()
                        continue
                    if (work / 'spot_done.json').is_file():
                        handle.close()
                        continue
                    taken.add(sid)
                    held = (sid, handle)
                    break
                if held is None and (finished() or not args.follow):
                    return
            if held is None:
                time.sleep(300)
                continue
            sid, handle = held
            try:
                rescore.wait_for_memory(f'SPOT {sid}', args.min_free_gb)
                run_slice(sid, args, python, env)
            except Exception as exc:  # keep the other slices going; the slice stays unfinished
                print(time.strftime('%H:%M:%S'), 'SPOT ERROR', sid, repr(exc), flush=True)
            finally:
                handle.close()

    threads = [threading.Thread(target=worker) for _ in range(args.workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    print('SPOT ALL DONE' if finished() else 'SPOT STOPPED', flush=True)


# ---------------------------------------------------------------- comparison
LONG = ('sample_id', 'method', 'metric', 'status', 'value', 'n_units', 'note')


def _rows(path, level, source):
    if not Path(path).is_file():
        return []
    with open(path, newline='') as handle:
        return [dict({k: row.get(k, '') for k in LONG}, level=level, source=source) for row in csv.DictReader(handle)]


def cell_rows(sid):
    """Cell-level values: core metrics, A1 / B3-B5 from the cluster overlay, C4 from the C4 overlay."""
    detail = CELL / 'work' / sid / 'detail' / sid
    rows = []
    for case in sorted(p for p in detail.iterdir() if p.is_dir()):
        receipt = case / 'receipt.json'
        core = _rows(case / 'metrics.csv', 'cell', 'core')
        if receipt.is_file():
            signature = rescore.read(receipt)['signature']
            overlays = {}
            for name in ('cluster', 'c4'):
                folder = case / name / signature
                if (folder / 'receipt.json').is_file() and (folder / 'metrics.csv').is_file():
                    for row in _rows(folder / 'metrics.csv', 'cell', name):
                        overlays[row['metric']] = row
            core = [overlays.get(row['metric'], row) for row in core]
        rows += core
    return rows


def spot_rows(root, sid):
    rows = []
    for case in sorted(p for p in (root / 'work' / sid / 'detail').glob('*') if p.is_dir()):
        core = _rows(case / 'metrics.csv', 'spot', 'core')
        c4 = {r['metric']: r for r in _rows(case / 'c4' / 'metrics.csv', 'spot', 'c4')}
        rows += [c4.get(row['metric'], row) for row in core]
    return rows


def spot_raw_agreement(raw_path, spot_path):
    """Per-spot Pearson r between a method's spot sums and Raw, both log1p(normalize_total) on their shared genes."""
    import anndata as ad
    import numpy as np
    from scipy import sparse
    raw, spot_sum = ad.read_h5ad(raw_path), ad.read_h5ad(spot_path)
    raw.var_names_make_unique()
    genes = spot_sum.var_names.intersection(raw.var_names)
    a = raw[spot_sum.obs_names, genes].X
    b = spot_sum[:, genes].X

    def norm(m):
        m = (m.toarray() if sparse.issparse(m) else np.asarray(m)).astype(np.float64)
        total = m.sum(1, keepdims=True)
        return np.log1p(np.divide(m * 1e4, total, out=np.zeros_like(m), where=total > 0))
    a, b = norm(a), norm(b)
    a, b = a - a.mean(1, keepdims=True), b - b.mean(1, keepdims=True)
    r = (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))
    r = r[np.isfinite(r)]
    return dict(n_spots=int(len(r)), n_genes=int(len(genes)), r_median=float(np.median(r)) if len(r) else None,
                r_p05=float(np.quantile(r, .05)) if len(r) else None)


def compare(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    rows, coverage = [], []
    for sid in sst_slices():
        done = args.root / 'work' / sid / 'spot_done.json'
        if not done.is_file():
            continue
        rows += cell_rows(sid) + spot_rows(args.root, sid)
        raw = cell_outputs(sid)[0]
        for method, record in rescore.read(done)['aggregates'].items():
            agreement = spot_raw_agreement(raw, record['output'])
            coverage.append(dict(sample_id=sid, method=method, **{k: record.get(k) for k in (
                'n_source_units', 'n_units_in_spots', 'n_raw_spots', 'n_spots_covered', 'spot_coverage',
                'units_per_spot_median', 'source_scale', 'assignment')},
                **{f'raw_agreement_{k}': v for k, v in agreement.items()}))
    for name, table in (('cell_vs_spot_long.csv', rows), ('spot_coverage.csv', coverage)):
        if table:
            with open(out / name, 'w', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=list(table[0]))
                writer.writeheader()
                writer.writerows(table)
    print(len({r['sample_id'] for r in rows}), 'slices,', len(rows), 'rows ->', out, flush=True)


CLUSTER_DEPENDENT = ('A1_ARI', 'A1_NMI', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy')


def summarize(long_path, out):
    """Local: cell vs spot tables from cell_vs_spot_long.csv. Ranks are within a slice (1 = best, by the metric's
    direction), over the methods with a value at that level; the method mean ranks of the two levels are compared."""
    import numpy as np
    import pandas as pd
    import tier1_metrics as tm
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    long = pd.read_csv(long_path)
    long = long[long['metric'].isin(tm.METRICS)]
    long['value'] = pd.to_numeric(long['value'], errors='coerce').where(long['status'] == 'ok')
    wide = long.pivot_table(index=['sample_id', 'method', 'metric'], columns='level', values='value', aggfunc='first')
    wide = wide.reindex(columns=['cell', 'spot']).reset_index()
    wide['spot_minus_cell'] = wide['spot'] - wide['cell']
    wide.to_csv(out / 'cell_vs_spot_wide.csv', index=False)

    ok = long.dropna(subset=['value']).copy()
    sign = ok['metric'].map(lambda m: 1 if tm.METRICS[m].higher_is_better else -1)
    ok['rank'] = (ok.assign(score=ok['value'] * sign)
                  .groupby(['level', 'sample_id', 'metric'])['score'].rank(ascending=False, method='average'))
    medians = (ok.groupby(['metric', 'method', 'level'])
               .agg(median=('value', 'median'), mean_rank=('rank', 'mean'), n_slices=('value', 'size'))
               .reset_index())
    table = medians.pivot_table(index=['metric', 'method'], columns='level',
                                values=['median', 'mean_rank', 'n_slices'])
    table.columns = [f'{a}_{b}' for a, b in table.columns]
    table = table.reset_index()
    table['scored'] = table['metric'].map(lambda m: tm.METRICS[m].scored)
    table.to_csv(out / 'method_by_metric.csv', index=False)

    agreement = []
    for metric, group in table.groupby('metric'):
        both = group.dropna(subset=['mean_rank_cell', 'mean_rank_spot'])
        rho = both['mean_rank_cell'].rank().corr(both['mean_rank_spot'].rank()) if len(both) >= 3 else np.nan
        best = lambda col: group.loc[group[col].idxmin(), 'method'] if group[col].notna().any() else ''  # noqa: E731
        agreement.append(dict(metric=metric, scored=tm.METRICS[metric].scored, methods_both=len(both),
                              spearman_mean_rank=rho, best_cell=best('mean_rank_cell'), best_spot=best('mean_rank_spot')))
    pd.DataFrame(agreement).to_csv(out / 'rank_agreement.csv', index=False)

    # Raw / type-mean see the same spots, labels and gene axis at both levels: everything but the clustering
    # metrics (protocol resolution chosen on REVISE, which differs between the levels) must match.
    same = wide[wide['method'].isin(['Raw', 'type-mean']) & ~wide['metric'].isin(CLUSTER_DEPENDENT)
                & ~wide['metric'].str.contains('kmatched')]
    differ = same[~np.isclose(same['cell'], same['spot'], rtol=1e-6, atol=1e-9, equal_nan=True)]
    differ.to_csv(out / 'check_raw_type_mean_mismatches.csv', index=False)
    print(f'{wide["sample_id"].nunique()} slices; Raw/type-mean checks: {len(same)} values, {len(differ)} differ')
    return wide, table, pd.DataFrame(agreement), differ


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    a = sub.add_parser('aggregate', help='one method output -> spots x genes h5ad')
    a.add_argument('--raw', type=Path, required=True)
    a.add_argument('--adata', type=Path, required=True)
    a.add_argument('--method', required=True, choices=BY_NAME + BY_POSITION)
    a.add_argument('--out', type=Path, required=True)
    a.add_argument('--read-workers', type=int, default=READ_WORKERS)
    r = sub.add_parser('run', help='QZ driver over the sST slices')
    r.add_argument('--root', type=Path, default=SPOT)
    r.add_argument('--sample-id', action='append')
    r.add_argument('--workers', type=int, default=2)
    r.add_argument('--threads', type=int, default=8)
    r.add_argument('--c4-threads', type=int, default=8)
    r.add_argument('--min-free-gb', type=float, default=200)
    r.add_argument('--read-workers', type=int, default=READ_WORKERS)
    r.add_argument('--follow', action='store_true', help='wait for slices whose cell-level scoring is not done')
    c = sub.add_parser('compare', help='cell vs spot long table')
    c.add_argument('--root', type=Path, default=SPOT)
    c.add_argument('--out', type=Path, required=True)
    s = sub.add_parser('summarize', help='local: cell vs spot tables from cell_vs_spot_long.csv')
    s.add_argument('--long', type=Path, required=True)
    s.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == 'summarize':
        return summarize(args.long, args.out)
    if args.command == 'aggregate':
        names, xy = read_raw_axis(args.raw)
        adata, record = aggregate(args.adata, names, xy, args.method, workers=args.read_workers)
        adata.write_h5ad(args.out)
        print(json.dumps(record, indent=1))
    elif args.command == 'run':
        run(args)
    else:
        compare(args)


if __name__ == '__main__':
    main()
