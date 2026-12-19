#!/usr/bin/env python3
"""Score the refinement v2 deliveries of the 25 Tier 1 iST slices with the official Tier 1 scorer (QZ).

For every slice, Raw and REVISE are scored with the stored A1 command of the slice (tier1_a1_raw_resolution root):
same scorer file, interpreter, units file, reference, gene axes of the other methods and protocol (Leiden resolution
chosen on Raw from 0.3 / 0.5 / 0.8).  Changed: the REVISE delivery (and its raw.h5ad) is the v2 one, the full metric
set is computed (no --cluster-only), and outputs, detail and the resolution file go to the v2 root.  Raw is scored
again because the shared genes (and the Raw-selected resolution) follow the deliveries.

Deliveries:
  sc-SVC   <root>/pilot/posterior/full/<sid>   (development and confirmation slices)
  sp-SVC   <root>/sp/outputs/<sid>/<sid>        (SPATCH Xenium 5K and Stereo-seq, moved to sp-SVC)
  sp-SVC   the delivered output                 (CosMx 6K and 267T, unchanged)

  plan     write <root>/score/manifest.json (cases and commands)
  run      workers; Raw of a slice before REVISE; resumable, one lock per case
  collect  <root>/score/long.csv and <root>/score/paired.csv (REVISE vs Raw, paired Wilcoxon by set)
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
ROOT = R / 'tier1_ist_refine_v2_20261216'
A1 = R / 'tier1_a1_raw_resolution_20261214'
SCRATCH = Path('/root/revise_scratch') / ROOT.name
LOCAL_ENV = Path('/root/revise_envs/rescore_20261209')
DEVELOPMENT = ('BaristaSeq__BaristaSeq__slice1', 'STARmap__STARmap__BY3-1kgenes', 'MERFISH__MERFISH-Allen-VISp__MERFISH',
               'osmFISH__osmFISH__TonT-segmented-cells', 'CosMx-SMI__CosMx-AD__fov01-08',
               'MERSCOPE__Vizgen-MERSCOPE-CRC__HumanColonCancerPatient2', 'Xenium__10x-CRC__P2CRC')
CONFIRMATION = ('BaristaSeq__BaristaSeq__slice2', 'BaristaSeq__BaristaSeq__slice3', 'CosMx-SMI__CosMx-AD__fov09-20',
                'Xenium__Xenium-AD__FAD-1', 'Xenium__10x-FFPE__Rep1', 'Xenium__10x-FFPE__Rep2', 'Xenium__10x-CRC__P1CRC',
                'Xenium__10x-CRC__P5CRC')
SP_NEW = ('Xenium__SPATCH__COAD-xenium-5k', 'Xenium__SPATCH__HCC-xenium-5k', 'Xenium__SPATCH__OV-xenium-5k',
          'Stereo-seq__SPATCH__COAD-stereo-seq', 'Stereo-seq__SPATCH__HCC-stereo-seq', 'Stereo-seq__SPATCH__OV-stereo-seq')
SP_DELIVERED = ('CosMx-SMI__SPATCH__COAD-cosmx-6k', 'CosMx-SMI__SPATCH__HCC-cosmx-6k', 'CosMx-SMI__SPATCH__OV-cosmx-6k',
                'CosMx-SMI__CosMx-SMI-CRC__267T-not')
METHODS = ('Raw', 'REVISE')
# The six slices moved to sp-SVC have a new gene axis, so the shared genes (and the Raw-selected resolution) of
# every method change there: with --baselines their baselines are scored again too (other slices keep theirs).
BASELINES = ('Tangram', 'moscot-strict', 'uniPort')
MAIN = ('A1_ARI', 'A1_NMI', 'A5_TMP', 'A5_MER')


def read(path):
    return json.loads(Path(path).read_text())


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(data, indent=2, ensure_ascii=False))
    temporary.replace(path)


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 24), b''):
            digest.update(block)
    return digest.hexdigest()


def option(argv, flag):
    return argv[argv.index(flag) + 1] if flag in argv else None


def replace_option(argv, flag, value):
    out = list(argv)
    out[out.index(flag) + 1] = str(value)
    return out


def delivery(root: Path, sid: str) -> tuple[str, Path | None]:
    """(set name, output folder of the v2 REVISE delivery; None: the delivered one)."""
    if sid in DEVELOPMENT or sid in CONFIRMATION:
        status = root / 'pilot' / 'posterior' / 'full' / sid / 'status.json'
        name = 'development' if sid in DEVELOPMENT else 'confirmation'
        return name, Path(read(status)['output']) if status.is_file() and read(status).get('status') == 'ok' else None
    if sid in SP_NEW:
        status = root / 'sp' / 'status' / f'{sid}.json'
        return 'sp_new', Path(read(status)['output']) if status.is_file() and read(status).get('status') == 'verified' else None
    return 'sp_delivered', None


def plan(args) -> None:
    cases = []
    for sid in DEVELOPMENT + CONFIRMATION + SP_NEW + SP_DELIVERED:
        group, out = delivery(args.root, sid)
        if out is None and group != 'sp_delivered':
            print('not ready', sid, flush=True)
            continue
        methods = METHODS + (BASELINES if args.baselines and group == 'sp_new' else ())
        stored = {m: read(args.a1_root / 'work' / sid / m / 'receipt.json') for m in methods}
        old_svc = option(stored['REVISE']['argv'], '--adata')
        old_raw = option(stored['REVISE']['argv'], '--raw')
        new_svc = str(out / 'SVC.h5ad') if out else old_svc
        new_raw = str(out / 'raw.h5ad') if out else old_raw
        resolution = args.root / 'score' / 'work' / sid / 'resolution.json'
        for method in methods:
            argv = [new_svc if v == old_svc else new_raw if v == old_raw else v for v in stored[method]['argv']]
            if '--cluster-only' in argv:
                argv.remove('--cluster-only')
            folder = args.root / 'score' / 'work' / sid / method
            argv = replace_option(argv, '--out', folder / 'scoring.csv')
            argv = replace_option(argv, '--detail', SCRATCH / sid / method)
            argv = replace_option(argv, '--resolution-file', resolution)
            for path in (new_svc, new_raw):
                if not Path(path).is_file():
                    raise SystemExit(f'{sid}: {path} is missing')
            cases.append(dict(sample_id=sid, set=group, method=method, argv=argv, folder=str(folder),
                              svc=new_svc, raw=new_raw, stored_svc=old_svc, stored_raw=old_raw,
                              stored_receipt=str(args.a1_root / 'work' / sid / method / 'receipt.json'),
                              stored_resolution=stored['Raw'].get('resolution')))
    write(args.root / 'score' / 'manifest.json', dict(cases=cases, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())))
    print(len(cases), 'cases', flush=True)


def state(case) -> str:
    receipt = Path(case['folder']) / 'receipt.json'
    return read(receipt).get('status', 'unknown') if receipt.is_file() else 'todo'


def scorer_env(threads: int) -> dict:
    """The environment of the A1 driver (tier1_a1_raw_resolution.py run): the verified local scorer copy, with its
    optional packages and package root, and a fixed number of BLAS threads (OpenBLAS aborts above 64)."""
    for name in ('venv', 'optional', 'package'):
        if not (LOCAL_ENV / f'.{name}.json').is_file():
            raise SystemExit(f'{LOCAL_ENV / name} is not a verified local copy')
    env = dict(os.environ, PYTHONPATH=str(LOCAL_ENV / 'optional'), REVISE_TIER1_PACKAGE_ROOT=str(LOCAL_ENV / 'package'),
               MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')
    env.update({name: str(threads) for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                                                'NUMBA_NUM_THREADS')})
    return env


def score_one(case, threads: int = 8) -> None:
    folder = Path(case['folder'])
    folder.mkdir(parents=True, exist_ok=True)
    out = Path(option(case['argv'], '--out'))
    if out.exists():
        out.unlink()                                       # the scorer appends rows
    started = time.time()
    with (folder / 'compute.log').open('w') as log:
        code = subprocess.run(case['argv'], stdout=log, stderr=subprocess.STDOUT, env=scorer_env(threads)).returncode
    record = dict(status='ok' if code == 0 and out.is_file() else 'failed', exit=code, argv=case['argv'],
                  seconds=round(time.time() - started, 1), sample_id=case['sample_id'], method=case['method'],
                  set=case['set'], host=os.uname().nodename, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    if record['status'] == 'ok':
        record['metrics_sha256'] = sha256(out)
        record['inputs'] = {p: sha256(p) for p in (case['svc'], case['raw'])} if case['set'] != 'sp_delivered' else {}
    write(folder / 'receipt.json', record)
    print(case['sample_id'], case['method'], record['status'], record['seconds'], 's', flush=True)


def run(args) -> None:
    cases = read(args.root / 'score' / 'manifest.json')['cases']
    if args.sample_id:
        cases = [c for c in cases if c['sample_id'] in args.sample_id]
    lock = threading.Lock()
    taken: set = set()

    def blocked(case) -> bool:
        # every other method waits for Raw (same resolution file); a Raw that failed and will not be retried blocks it
        if case['method'] == 'Raw':
            return False
        raw = next(c for c in cases if c['sample_id'] == case['sample_id'] and c['method'] == 'Raw')
        return state(raw) == 'failed' and (not args.retry or (raw['sample_id'], 'Raw') in taken)

    def next_case():
        with lock:
            for case in cases:
                key = (case['sample_id'], case['method'])
                if key in taken or state(case) == 'ok' or (state(case) == 'failed' and not args.retry):
                    continue
                if case['method'] != 'Raw':
                    raw = next(c for c in cases if c['sample_id'] == case['sample_id'] and c['method'] == 'Raw')
                    if state(raw) != 'ok':
                        continue
                taken.add(key)
                return case
        return None

    def worker():
        while True:
            case = next_case()
            if case is None:
                with lock:
                    waiting = [c for c in cases if (c['sample_id'], c['method']) not in taken and state(c) == 'todo'
                               and not blocked(c)]
                if not waiting:
                    return
                time.sleep(30)
                continue
            path = Path(case['folder']) / 'lock'
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open('a') as handle:
                try:
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                if state(case) != 'ok':
                    score_one(case, args.threads)

    threads = [threading.Thread(target=worker) for _ in range(args.workers)]
    for t in threads:
        t.start()
        time.sleep(5)
    for t in threads:
        t.join()


def collect(args) -> None:
    import numpy as np
    from scipy.stats import wilcoxon
    cases = read(args.root / 'score' / 'manifest.json')['cases']
    rows = []
    for case in cases:
        out = Path(option(case['argv'], '--out'))
        if state(case) != 'ok':
            continue
        with out.open() as stream:
            for row in csv.DictReader(stream):
                rows.append(dict(sample_id=case['sample_id'], set=case['set'], method=case['method'], metric=row['metric'],
                                 value=row.get('value'), status=row.get('status'), n=row.get('n_units', row.get('n')),
                                 note=row.get('note', '')))
    columns = ['sample_id', 'set', 'method', 'metric', 'value', 'status', 'n', 'note']
    with (args.root / 'score' / 'long.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    table = {}
    for row in rows:
        if row['status'] == 'ok' and row['value'] not in (None, ''):
            table[(row['sample_id'], row['method'], row['metric'])] = float(row['value'])
    sets = {'all': None, 'sc-SVC': ('development', 'confirmation'), 'sp-SVC': ('sp_new', 'sp_delivered'),
            'development': ('development',), 'confirmation': ('confirmation',), 'sp_new': ('sp_new',)}
    group = {c['sample_id']: c['set'] for c in cases}
    metrics = sorted({r['metric'] for r in rows})
    out = []
    for name, members in sets.items():
        for metric in metrics:
            pairs = [(table[(s, 'REVISE', metric)], table[(s, 'Raw', metric)]) for s in sorted(group)
                     if (members is None or group[s] in members) and (s, 'REVISE', metric) in table and (s, 'Raw', metric) in table]
            if not pairs:
                continue
            a, b = np.array(pairs).T
            diff = a - b
            p = float(wilcoxon(a, b).pvalue) if len(pairs) >= 5 and np.any(diff != 0) else float('nan')
            out.append(dict(set=name, metric=metric, slices=len(pairs), revise_median=float(np.median(a)),
                            raw_median=float(np.median(b)), median_difference=float(np.median(diff)),
                            revise_higher=int((diff > 0).sum()), wilcoxon_p=p))
    with (args.root / 'score' / 'paired.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    for row in out:
        if row['metric'] in MAIN:
            print(json.dumps(row), flush=True)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    for name, func in (('plan', plan), ('run', run), ('collect', collect)):
        p = sub.add_parser(name)
        p.add_argument('--root', type=Path, default=ROOT)
        p.add_argument('--a1-root', type=Path, default=A1)
        if name == 'plan':
            p.add_argument('--baselines', action='store_true', help='also the baselines of the slices moved to sp-SVC')
        if name == 'run':
            p.add_argument('--workers', type=int, default=6)
            p.add_argument('--retry', action='store_true')
            p.add_argument('--threads', type=int, default=8)
            p.add_argument('--sample-id', nargs='+')
        p.set_defaults(func=func)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == '__main__':
    sys.exit(main())
