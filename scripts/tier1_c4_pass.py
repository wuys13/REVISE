"""Run queued full-slice C4 scores and publish verified result overlays."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
from pathlib import Path
import subprocess
import time

from tier1_full_slice import c4_inputs, metrics, read_method_details, sha256, write_csv, write_json


def c4_request(marker):
    core_path = marker.with_name('receipt.json')
    table = marker.with_name('metrics.csv')
    if not core_path.exists() or not table.exists():
        return None
    expected = json.loads(marker.read_text())['signature']
    core = json.loads(core_path.read_text())
    if expected != core['signature'] or not core.get('c4_inputs'):
        return None
    if core['metric_file_sha256'] != sha256(table):
        return None
    latest = read_method_details(table)
    row = latest.loc[latest['metric'] == metrics.C4_METRIC]
    if len(row) != 1 or row.iloc[0]['status'] != 'pending':
        return None
    return core, row.copy()


def run_one(marker, threads):
    item = c4_request(marker)
    if item is None:
        return
    core, status_row = item
    directory = marker.parent / 'c4' / core['signature']
    directory.mkdir(parents=True, exist_ok=True)
    tmp = directory / 'scoring.csv'
    tmp.unlink(missing_ok=True)
    argv = [arg for arg in core['argv'] if arg != '--defer-c4']
    for flag, value in {'--out': str(tmp), '--detail': str(directory)}.items():
        argv[argv.index(flag) + 1] = value
    argv.extend(['--c4-only', '--c4-threads', str(threads)])
    start = time.monotonic()
    name = marker.parent.parent.name
    method = marker.parent.name
    print(f'C4 START {name} {method}', flush=True)
    try:
        if c4_inputs(argv) != core['c4_inputs']:
            raise ValueError('core C4 inputs changed after the score receipt was written')
        with (directory / 'compute.log').open('w') as log:
            result = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=False)
        if result.returncode or not tmp.is_file():
            raise RuntimeError(f'C4 scorer exited {result.returncode}; see compute.log')
        if c4_inputs(argv) != core['c4_inputs']:
            raise ValueError('core C4 inputs changed during scoring')
        table = metrics.read_long(tmp)
        identity = ['sample_id', 'method', 'modality', 'platform', 'metric']
        if len(table) != 1 or table[identity].iloc[0].to_dict() != status_row[identity].iloc[0].to_dict():
            raise ValueError('C4 scorer returned a different result identity')
    except (OSError, ValueError, RuntimeError) as exc:
        table = status_row.assign(status='error', note=str(exc))
    finally:
        tmp.unlink(missing_ok=True)
    target = directory / 'metrics.csv'
    write_csv(target, table)
    write_json(directory / 'receipt.json', {
        'argv': argv, 'core_signature': core['signature'],
        'core_metric_sha256': core['metric_file_sha256'], 'metric_file_sha256': sha256(target),
        'inputs': core['c4_inputs'], 'scorer_sha256': sha256(Path(argv[1])),
        'threads': threads, 'elapsed_seconds': round(time.monotonic() - start, 2),
    })
    print(f'C4 {table.iloc[0]["status"]} {name} {method}', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--producer-status', type=Path, help='follow the core QZ job until it terminates')
    p.add_argument('--workers', type=int, default=1, help='concurrent C4 slice–method combinations')
    p.add_argument('--threads', type=int, default=1, help='CellPhoneDB processes per combination')
    args = p.parse_args()
    with (args.out / '.c4.lock').open('a') as lock, ThreadPoolExecutor(args.workers) as pool:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        submitted = set()
        futures = set()
        while True:
            running = args.producer_status and args.producer_status.read_text().strip() == 'running'
            for marker in sorted(args.out.glob('detail/*/*/c4_pending.json')):
                signature = json.loads(marker.read_text())['signature']
                key = (marker, signature)
                if key not in submitted:
                    submitted.add(key)
                    futures.add(pool.submit(run_one, marker, args.threads))
            for future in list(futures):
                if future.done():
                    future.result()
                    futures.remove(future)
            if not running:
                for future in futures:
                    future.result()
                break
            time.sleep(20)


if __name__ == '__main__':
    main()
