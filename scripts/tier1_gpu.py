"""Coordinate GPU use between REVISE baseline processes."""

from contextlib import contextmanager
import csv
import fcntl
from pathlib import Path
import subprocess
import time


def gpu_load():
    args = ['nvidia-smi', '--query-gpu=uuid,memory.free,utilization.gpu', '--format=csv,noheader,nounits']
    output = subprocess.check_output(args, text=True, timeout=10)
    cards = []
    for uuid, free, utilization in csv.reader(output.splitlines(), skipinitialspace=True):
        if free.strip().isdigit() and utilization.strip().isdigit():
            cards.append({'uuid': uuid.strip(), 'free_mib': int(free), 'utilization': int(utilization)})
    return sorted(cards, key=lambda card: (card['utilization'], -card['free_mib'], card['uuid']))


@contextmanager
def gpu_slot(project, *, min_free_mib=4096, max_utilization=100):
    """Hold one device reservation for the lifetime of a baseline subprocess."""
    directory = Path(project) / '.tier1_gpu_locks'
    directory.mkdir(exist_ok=True)
    last_report = None
    while True:
        cards = gpu_load()
        if not cards:
            raise RuntimeError('nvidia-smi reported no usable CUDA devices')
        for card in cards:
            if card['free_mib'] < min_free_mib or card['utilization'] > max_utilization:
                continue
            with (directory / f'{card["uuid"]}.lock').open('a') as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                yield card
                return
        now = time.monotonic()
        if last_report is None or now - last_report >= 60:
            print('Waiting for a GPU for a baseline', cards, flush=True)
            last_report = now
        time.sleep(10)
