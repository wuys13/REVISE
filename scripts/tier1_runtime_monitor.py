"""Monitor Tier 1 publication and QZ capacity without changing scoring jobs."""

import argparse
from collections import defaultdict, deque
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import time


QZ_JOBS = Path('/tmp/qz_jobs')
CGROUP = Path('/sys/fs/cgroup')
ACTIVE = {'starting', 'running'}


def read_json(path):
    return json.loads(path.read_text())


def write_latest(path, value):
    temporary = path.with_suffix('.next')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def fields(path):
    return dict(line.split() for line in path.read_text().splitlines())


def host_sample(previous):
    quota, period = (CGROUP / 'cpu.max').read_text().split()
    cpu_limit = os.cpu_count() if quota == 'max' else int(quota) / int(period)
    cpu = time.monotonic(), int(fields(CGROUP / 'cpu.stat')['usage_usec'])
    busy = None
    if previous is not None:
        elapsed = cpu[0] - previous[0]
        busy = round((cpu[1] - previous[1]) / (elapsed * 1e6 * cpu_limit) * 100, 1)
    limit = (CGROUP / 'memory.max').read_text().strip()
    used = int((CGROUP / 'memory.current').read_text())
    return cpu, {'cpu_limit': cpu_limit, 'cpu_busy_percent': busy,
                 'memory_used_gib': round(used / 2**30, 1),
                 'memory_limit_gib': None if limit == 'max' else round(int(limit) / 2**30, 1)}


def gpu_leased(path):
    try:
        with path.open('rb') as lease:
            fcntl.flock(lease, fcntl.LOCK_SH | fcntl.LOCK_NB)
    except FileNotFoundError:
        return False
    except BlockingIOError:
        return True
    return False


def gpu_sample(leases):
    command = ['nvidia-smi', '--query-gpu=index,uuid,utilization.gpu,memory.free,memory.total',
               '--format=csv,noheader,nounits']
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=True, timeout=10)
        cards = []
        for line in result.stdout.splitlines():
            index, uuid, busy, free, total = (value.strip() for value in line.split(','))
            cards.append({'index': int(index), 'busy_percent': int(busy), 'free_mib': int(free),
                          'total_mib': int(total), 'leased': gpu_leased(leases / f'{uuid}.lock')})
        return cards
    except (OSError, subprocess.SubprocessError, ValueError):
        return []


def process_tree():
    command = ['ps', '-e', '-o', 'pid=,ppid=,stat=,wchan:32=']
    result = subprocess.run(command, capture_output=True, text=True, check=True, timeout=10)
    children = defaultdict(list)
    for line in result.stdout.splitlines():
        pid, parent, state, *channel = line.split()
        children[int(parent)].append((int(pid), state, channel[0] if channel else ''))
    return children


def wait_counts(children, pid):
    queue = deque(children.get(pid, []))
    storage = lock = 0
    while queue:
        child, state, channel = queue.popleft()
        queue.extend(children.get(child, []))
        storage += channel in {'cl_sync_io_wait', 'io_schedule', 'folio_wait_bit_common'}
        lock += channel in {'locks_lock_inode_wait', 'flock_lock_inode_wait'}
    return storage, lock


def read_job(label, job_id, children):
    directory = QZ_JOBS / job_id
    status = directory / 'status'
    if not status.is_file():
        return {'name': label, 'job_id': job_id, 'state': 'missing'}
    state = status.read_text().strip()
    log = directory / 'log'
    lines = []
    if log.is_file():
        with log.open('rb') as stream:
            stream.seek(max(0, log.stat().st_size - 1800))
            lines = stream.read().decode(errors='replace').splitlines()[-3:]
    process = directory / 'process.json'
    storage, lock = (0, 0)
    if state in ACTIVE and process.is_file():
        storage, lock = wait_counts(children, read_json(process).get('pid'))
    return {'name': label, 'job_id': job_id, 'state': state,
            'storage_wait_processes': storage, 'lock_wait_processes': lock, 'log_tail': lines}


def candidates(work, gpu, previous_gpu, jobs, host):
    previous_idle = {card['index'] for card in previous_gpu
                     if not card['leased'] and card['busy_percent'] <= 10 and card['free_mib'] >= 16384}
    idle = [card['index'] for card in gpu if card['index'] in previous_idle
            and not card['leased'] and card['busy_percent'] <= 10 and card['free_mib'] >= 16384]
    hints = {}
    if idle:
        more = ('MERFISH__MERFISH-Allen-VISp__MERFISH', 'CosMx-SMI__CosMx-SMI-CRC__267T-not')
        pending = [sample for sample in more if not (work / 'baseline' / sample).exists()]
        if pending:
            hints['gpu'] = {'cards_with_headroom': idle, 'unstarted_repair_slices': pending,
                            'suggestion': 'Queue an independent leased GPU baseline repair.'}
    waiting = [job['name'] for job in jobs if job.get('lock_wait_processes')]
    if waiting and (host['cpu_busy_percent'] is not None and host['cpu_busy_percent'] < 70):
        hints['locks'] = {'jobs': waiting,
                          'suggestion': 'Check for disjoint cases that can use independent workspaces.'}
    blocked = [job['name'] for job in jobs if job.get('storage_wait_processes')]
    if blocked:
        hints['storage'] = {'jobs': blocked,
                            'suggestion': 'Compare shared and node-local reads before adding more readers.'}
    return hints


def monitor(args, node):
    manifest = read_json(args.work / 'manifest.json')
    inventory = Path(manifest['source_cohort']) / 'reconstructed-receipt.json'
    leases = Path(manifest['project']) / '.tier1_gpu_locks'
    if hashlib.sha256(inventory.read_bytes()).hexdigest() != manifest['input_index_sha256']:
        raise SystemExit('The registered input inventory differs from the repair manifest')
    plan = {label: job_id for label, job_id in (item.split('=', 1) for item in args.job)}
    cohort_targets = set(manifest['level2_tasks'])
    window = None
    previous_gpu = []
    previous_event = None
    while True:
        current = datetime.now(timezone.utc).isoformat()
        try:
            window, host = host_sample(window)
            gpu = gpu_sample(leases)
            tree = process_tree() if plan else {}
            jobs = [read_job(name, job_id, tree) for name, job_id in plan.items()]
            progress = read_json(args.work / 'publication' / 'progress.json')
            level2 = {receipt.parent.name for receipt in (args.work / 'level2').glob('*/receipt.json')}
            hints = candidates(args.work, gpu, previous_gpu, jobs, host) if plan else {}
            snapshot = {'observed_utc': current, 'notebook': node, 'host': host, 'gpu': gpu,
                        'publication': progress, 'level2_targets_done': len(cohort_targets & level2),
                        'level2_targets': len(cohort_targets), 'jobs': jobs, 'opportunities': hints}
            write_latest(args.out / f'latest.{node}.json', snapshot)
            previous_gpu = gpu
            event = {'method_files': progress['published_method_files'],
                     'metric_status_counts': progress['metric_status_counts'],
                     'level2_targets_done': snapshot['level2_targets_done'],
                     'job_states': {job['name']: job['state'] for job in jobs}, 'opportunities': hints}
            if event != previous_event:
                previous_event = event
                line = json.dumps({'observed_utc': current, **event}, separators=(',', ':'))
                with (args.out / f'events.{node}.jsonl').open('a') as stream:
                    stream.write(line + '\n')
                print(line, flush=True)
            if (progress['published_method_files'] == args.planned_methods
                    and progress['metric_status_counts'].get('pending', 0) == 0
                    and cohort_targets <= level2):
                return
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            print(f'{current} monitor retry on next interval: {exc}', flush=True)
        time.sleep(args.interval)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--node', required=True)
    parser.add_argument('--job', action='append', default=[])
    parser.add_argument('--interval', type=int, default=60)
    parser.add_argument('--planned-methods', type=int, required=True)
    args = parser.parse_args()
    if args.interval < 1 or not socket.gethostname().startswith(args.node + '--'):
        parser.error('Expected a positive interval and the selected QZ notebook')
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / f'.{args.node}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        monitor(args, args.node)


if __name__ == '__main__':
    main()
