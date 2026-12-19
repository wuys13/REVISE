"""Dispatch approved CPU repair cases when a notebook has capacity."""

import argparse
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess
import time


CGROUP = Path('/sys/fs/cgroup')
ACTIVE = {'starting', 'running'}


def moment():
    return datetime.now(timezone.utc).isoformat()


def write(path, data):
    temporary = path.with_name(f'.{path.name}.{os.getpid()}.next')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


def read(path):
    return json.loads(path.read_text())


def counters(path):
    return {name: int(value) for name, value in (line.split() for line in path.read_text().splitlines())}


def idle(after_job):
    status = Path('/tmp/qz_jobs', after_job, 'status')
    if not status.is_file() or status.read_text().strip() in ACTIVE:
        return 'waiting for existing job'
    used = counters(CGROUP / 'memory.stat')
    limit = int((CGROUP / 'memory.max').read_text())
    if limit - used['anon'] - used['shmem'] < 5 * 2**30:
        return 'waiting for memory'
    quota, period = (int(v) for v in (CGROUP / 'cpu.max').read_text().split())
    initial = counters(CGROUP / 'cpu.stat')['usage_usec']
    start = time.monotonic()
    time.sleep(2)
    work = counters(CGROUP / 'cpu.stat')['usage_usec'] - initial
    if work / (1e6 * (time.monotonic() - start) * quota / period) >= .25:
        return 'waiting for CPU capacity'
    return 'idle'


def statuses(path):
    with path.open(newline='') as stream:
        return {row['status'] for row in csv.DictReader(stream)}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_task(task, claim, queue, settings):
    sample = task['sample_id']
    method = 'type-mean'
    if task['operation'] != 'retry_type_mean' or task['raw_elements'] > 100_000_000:
        raise ValueError('Task is outside the approved CPU workload')
    cohort = Path(settings['cohort'])
    original = cohort / 'detail' / sample / method / 'metrics.csv'
    if original.is_file() and statuses(original) != {'error'}:
        return {'status': 'superseded', 'original': str(original)}
    raw_receipt = original.parent.parent / 'Raw' / 'receipt.json'
    if sha256(raw_receipt) != task['original_raw_receipt_sha256']:
        raise ValueError('Original Raw receipt changed after task registration')
    if sha256(original) != task['prior_method_error_sha256']:
        raise ValueError('Original method error changed after task registration')
    write(claim / 'task.json', {sample: [method]})
    scripts = queue / 'scripts'
    env = dict(os.environ, NUMPY_MADVISE_HUGEPAGE='0', REVISE_TIER1_PACKAGE_ROOT=str(cohort), TMPDIR='/tmp',
               PYTHONPATH=settings['package_directory'], CUDA_VISIBLE_DEVICES='', MPLBACKEND='Agg',
               OPENBLAS_NUM_THREADS='4', OMP_NUM_THREADS='4', MKL_NUM_THREADS='4', NUMBA_NUM_THREADS='4')
    output = claim / 'output'
    cli = [settings['interpreter'], '-u', str(scripts / 'tier1_fast_pending.py'), '--cohort', str(cohort),
           '--out', str(output), '--scorer', str(scripts / 'tier1_metrics.py'),
           '--tasks', str(claim / 'task.json'), '--retry-errors']
    case = output / 'detail' / sample / method
    before = counters(CGROUP / 'memory.events')['oom_kill']
    with (claim / 'task.log').open('w') as log:
        process = subprocess.run(cli, env=env, stdout=log, stderr=subprocess.STDOUT)
    if process.returncode:
        killed = counters(CGROUP / 'memory.events')['oom_kill'] - before
        return {'status': 'failed', 'scoring_driver_returncode': process.returncode,
                'notebook_oom_kill_delta': killed, 'task_log': str(claim / 'task.log'),
                'compute_log': str(case / 'compute.log')}
    metrics = case / 'metrics.csv'
    units = case / 'units.csv'
    if not metrics.is_file() and original.is_file() and statuses(original) != {'error'}:
        return {'status': 'superseded', 'original': str(original)}
    if not (case / 'receipt.json').is_file() or not units.is_file() or 'ok' not in statuses(metrics):
        raise ValueError('No verified score and per-unit output')
    return {'status': 'completed', 'metrics_csv': str(metrics), 'units_csv': str(units),
            'receipt': str(case / 'receipt.json')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--queue', type=Path, required=True)
    parser.add_argument('--node', required=True)
    parser.add_argument('--after-job', required=True)
    args = parser.parse_args()
    hostname = socket.gethostname()
    if not hostname.startswith(args.node + '--'):
        raise SystemExit('Queue worker started on an unexpected notebook')
    queue = args.queue
    lock = (Path('/tmp') / f'{queue.name}-{args.node}.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state_file = queue / 'workers' / f'{args.node}.json'
    settings = read(queue / 'settings.json')
    previous = None
    while not (queue / 'stop').exists():
        state = idle(args.after_job)
        if (queue / 'stop').exists():
            break
        if state == 'idle':
            state = 'waiting for approved work'
            for task in read(queue / 'tasks.json'):
                name = task['id']
                if re.fullmatch(r'[A-Za-z0-9_-]+', name) is None:
                    raise ValueError(f'Unsafe task ID: {name}')
                claim = queue / 'claims' / name
                try:
                    claim.mkdir()
                except FileExistsError:
                    continue
                write(claim / 'owner.json', {'node': args.node, 'hostname': hostname, 'claimed_utc': moment(),
                                              'task': task})
                write(state_file, {'node': args.node, 'state': 'running', 'task': name, 'utc': moment()})
                print(f'CLAIM {args.node} {name}', flush=True)
                start = time.monotonic()
                try:
                    result = run_task(task, claim, queue, settings)
                except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
                    result = {'status': 'failed', 'message': str(exc)}
                write(claim / 'result.json', {**result, 'node': args.node, 'finished_utc': moment(),
                                               'elapsed_seconds': round(time.monotonic() - start, 2)})
                print(f'RESULT {args.node} {name} {result["status"]}', flush=True)
                state = 'checking capacity'
                break
        write(state_file, {'node': args.node, 'state': state, 'utc': moment()})
        if previous != state:
            print(f'QUEUE {args.node} {state}', flush=True)
            previous = state
        time.sleep(20)


if __name__ == '__main__':
    main()
