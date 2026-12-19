"""Run the staged tier-1 batch projects on qz, one REVISE batch process per slice, a few at a time.

Each slice has its own batch project (see scripts/tier1_prepare.py stage), so runs are independent and a rerun
skips slices whose reconstruction.json already says succeeded. After each run the outputs are checked against the
row and coordinate rules of the three routes and one record is appended to <work>/prep/run_status.json.

  python tier1_run.py --work <work> --python <venv python> --select pilot --workers 3
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

LOCK = Lock()


def names_and_xy(path):
    import h5py
    import numpy as np
    with h5py.File(path, 'r') as f:
        obs = f['obs']
        key = obs.attrs.get('_index', '_index')
        names = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in obs[key.decode() if isinstance(key, bytes) else key][:]], dtype=object)
        xy = np.asarray(f['obsm']['spatial'][:], dtype=float)[:, :2] if 'obsm' in f and 'spatial' in f['obsm'] else None
        X = f['X']
        shape = [int(v) for v in X.attrs['shape']] if hasattr(X, 'keys') else list(X.shape)
        sparse = hasattr(X, 'keys')
        cols = sorted(k for k in obs.keys() if not k.startswith('_'))
        spot = None
        if 'spot_name' in obs:
            g = obs['spot_name']
            if hasattr(g, 'keys'):
                cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g['categories'][:]], dtype=object)
                spot = cats[g['codes'][:]]
            else:
                spot = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g[:]], dtype=object)
    return names, xy, shape, sparse, cols, spot


def check(entry: dict, scan_st: dict) -> dict:
    """Output facts and the route's row / coordinate rule."""
    import numpy as np
    out = Path(entry['output'])
    r = {'files': sorted(p.name for p in out.iterdir() if p.is_file()) if out.exists() else []}
    handoff = out / 'reconstruction.json'
    r['handoff_status'] = json.loads(handoff.read_text()).get('status') if handoff.exists() else None
    svc = out / 'SVC.h5ad'
    if not svc.exists():
        return r | {'ok': False, 'why': 'no SVC.h5ad'}
    names, xy, shape, sparse, cols, spot = names_and_xy(svc)
    in_names, in_xy, in_shape, _, _, _ = names_and_xy(out / 'raw.h5ad')
    r.update(svc_shape=shape, svc_sparse=sparse, svc_bytes=svc.stat().st_size, raw_shape=in_shape, svc_obs_columns=cols[:40],
             names_unique=bool(len(set(names.tolist())) == len(names)),
             new_file=os.path.realpath(svc) not in {os.path.realpath(Path(entry['project']) / 'ST' / entry['sample_id'] / 'spatial.h5ad'),
                                                    os.path.realpath(entry['reference'])})
    if entry['modality'] in ('iST', 'hST'):
        position = {n: i for i, n in enumerate(in_names.tolist())}
        idx = np.array([position.get(n, -1) for n in names.tolist()])
        subset = bool((idx >= 0).all())
        same_xy = bool(subset and xy is not None and np.allclose(xy, in_xy[idx]))
        r.update(rows_subset_of_input=subset, coordinates_unchanged=same_xy, rows_kept_fraction=round(len(names) / len(in_names), 4),
                 ok=bool(subset and same_xy and r['names_unique']))
    else:
        counts = np.unique(spot, return_counts=True)[1] if spot is not None else np.array([])
        r.update(virtual_cells=int(len(names)), input_spots=int(len(in_names)), predicted_virtual_cells=scan_st.get('virtual_cells'),
                 spots_represented=int(len(counts)), cells_per_spot_median=float(np.median(counts)) if len(counts) else None,
                 parents_known=bool(spot is not None and set(spot.tolist()) <= set(in_names.tolist())),
                 rows_differ_from_spots=bool(len(names) != len(in_names)))
        r['ok'] = bool(r['parents_known'] and r['names_unique'] and xy is not None)
    return r


def run_one(entry: dict, work: Path, python: str, threads: int, scan_st: dict, status_path: Path, code_dir: str = 'code') -> dict:
    out, log = Path(entry['output']), work / 'logs' / f"{entry['sample_id']}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    handoff = out / 'reconstruction.json'
    record = dict(sample_id=entry['sample_id'], modality=entry['modality'], threads=int(threads),
                  started=time.strftime('%Y-%m-%d %H:%M:%S'))
    if handoff.exists() and json.loads(handoff.read_text()).get('status') == 'succeeded':
        record.update(skipped='already succeeded', returncode=0)
    else:
        # MPLBACKEND: the notebook kernel exports an inline backend that makes scanpy / tacco fail to import in a plain process
        # NUMPY_MADVISE_HUGEPAGE=0: on this host numpy's huge-page request makes every large allocation stall in kernel
        # memory compaction (0.5 GB: 0.3 s with the request off, no result after 240 s with it on; measured 2026-11-18).
        env = dict(os.environ, PYTHONPATH=str(work / code_dir), MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0', OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads),
                   MKL_NUM_THREADS=str(threads), NUMEXPR_NUM_THREADS=str(threads), NUMBA_NUM_THREADS=str(threads))
        timer = ['/usr/bin/time', '-v'] if os.path.exists('/usr/bin/time') else []
        t0 = time.time()
        with open(log, 'w') as handle:
            code = subprocess.run(timer + [python, '-m', 'revise.batch.cli', '--config', entry['config']], cwd=str(work / code_dir),
                                  env=env, stdout=handle, stderr=subprocess.STDOUT).returncode
        text = log.read_text(errors='replace')
        rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', text)
        record.update(returncode=code, code_dir=code_dir, seconds=round(time.time() - t0), max_rss_gb=round(int(rss.group(1)) / 1e6, 2) if rss else None,
                      log_tail=text[-1500:] if code else '')
        inner = out / '.revise' / 'reconstruction.log'
        if code and inner.exists():
            record['engine_log_tail'] = inner.read_text(errors='replace')[-2500:]
    try:
        record.update(check(entry, scan_st))
    except Exception as error:
        record.update(ok=False, why='check failed: ' + repr(error)[:300])
    with LOCK:
        status = json.loads(status_path.read_text()) if status_path.exists() else {}
        status[entry['sample_id']] = record
        status_path.write_text(json.dumps(status, ensure_ascii=False, indent=1))
    print(json.dumps({k: record.get(k) for k in ('sample_id', 'returncode', 'seconds', 'max_rss_gb', 'ok', 'svc_shape', 'why')}), flush=True)
    return record


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work', type=Path, required=True)
    ap.add_argument('--python', required=True)
    ap.add_argument('--select', default='pilot', help='pilot, all, a modality (iST/hST/sST), or comma-separated sample ids')
    ap.add_argument('--workers', type=int, default=3)
    ap.add_argument('--cores', type=int, default=72, help='cores available; only checked against workers x threads')
    ap.add_argument('--threads', type=int, default=8,
                    help='BLAS / OpenMP / numba threads per slice. Fixed (user decision 2026-12-17: 8), because the engine '
                         'output depends on it: sST P17-B2 in-spot SVC differs by up to 165 between 8 and 12 threads')
    ap.add_argument('--largest-first', action='store_true')
    ap.add_argument('--code-dir', default='code', help="code tree under <work>: 'code' (a3449ba) or 'code_patched' (a3449ba + tier1_code_patch.diff)")
    ap.add_argument('--max-obs', type=int, default=None, help='only slices with at most this many input rows')
    ap.add_argument('--min-obs', type=int, default=None, help='only slices with more than this many input rows')
    ap.add_argument('--status-name', default='run_status.json', help='status file under <work>/prep; use another name for a concurrent driver')
    args = ap.parse_args()
    staged = json.loads((args.work / 'prep' / 'staged.json').read_text())
    scan = json.loads((args.work / 'prep' / 'scan.json').read_text())['st']
    if args.select == 'pilot':
        chosen = [s for s in staged if s['pilot']]
    elif args.select == 'all':
        chosen = staged
    elif args.select in ('iST', 'hST', 'sST'):
        chosen = [s for s in staged if s['modality'] == args.select]
    else:
        wanted = set(args.select.split(','))
        chosen = [s for s in staged if s['sample_id'] in wanted]
    if args.max_obs is not None:
        chosen = [s for s in chosen if scan[s['sample_id']]['n_obs'] <= args.max_obs]
    if args.min_obs is not None:
        chosen = [s for s in chosen if scan[s['sample_id']]['n_obs'] > args.min_obs]
    chosen.sort(key=lambda s: scan[s['sample_id']].get('n_obs', 0), reverse=args.largest_first)
    threads = int(args.threads)
    if threads < 1:
        raise SystemExit('--threads must be at least 1')
    if threads * max(1, args.workers) > args.cores:
        print(f'warning: {args.workers} workers x {threads} threads exceed --cores {args.cores}', flush=True)
    print('running', len(chosen), 'slices with', args.workers, 'workers,', threads, 'threads each', flush=True)
    status_path = args.work / 'prep' / args.status_name
    with ThreadPoolExecutor(args.workers) as pool:
        records = list(pool.map(lambda s: run_one(s, args.work, args.python, threads, scan[s['sample_id']], status_path, args.code_dir), chosen))
    print('finished', sum(1 for r in records if r.get('returncode') == 0 and r.get('ok')), 'ok of', len(records))


if __name__ == '__main__':
    main()
