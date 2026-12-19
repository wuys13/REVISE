"""Prepare whole Visium HD slices for scoring on another notebook.

For each slice this links the kNN, Gaussian and SPLIT matrices that the live fast-first workspace already
prepared into the slice's own workspace, then supplies ResolVI: a finished run of the same registered spatial
input is linked, otherwise the archived recipe runs here through tier1_full_slice.method_path with its GPU
lease. ResolVI/prepared.json records the outcome; the scorer (tier1_full_slice.py --prepared-only) starts from it.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path

from tier1_full_slice import inventory, method_path, write_json

SEEDS = {'kNN': ('reconstructed.h5ad',), 'Gaussian': ('reconstructed.h5ad',),
         'SPLIT': ('reconstructed.h5ad', 'run_record.json', 'spatial_for_split.h5ad')}


def now():
    return datetime.now(timezone.utc).isoformat()


def state(path):
    stat = path.stat()
    return {'path': str(path), 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def record_ok(path, row, method):
    """A native run record that finished for this slice's registered spatial input."""
    if not path.is_file():
        return False
    record = json.loads(path.read_text())
    return (record.get('status') == 'ok' and record.get('method', '').lower() == method.lower()
            and record.get('sample') == row['sample_id'])


def link(source, destination):
    if destination.exists():
        if state(destination)['size'] != state(source)['size']:
            raise ValueError(f'{destination} differs from {source}')
        return
    os.link(source, destination)


def prepare(sample, args):
    work = args.root / sample
    detail = work / 'detail' / sample
    marker = detail / 'ResolVI' / 'prepared.json'
    if marker.is_file():
        print(f'AHEAD PRESENT {sample} {json.loads(marker.read_text())["status"]}', flush=True)
        return
    row = next(item for item in inventory(work, args.project) if item['sample_id'] == sample)
    live = args.live / 'detail' / sample
    seeded = {}
    if not record_ok(live / 'SPLIT' / 'run_record.json', row, 'SPLIT'):
        raise ValueError(f'The prepared SPLIT of {sample} has no finished run record')
    for method, names in SEEDS.items():
        (detail / method).mkdir(parents=True, exist_ok=True)
        for name in names:
            link(live / method / name, detail / method / name)
            seeded[f'{method}/{name}'] = state(live / method / name)
    write_json(detail / 'seeded.json', {'from': str(live), 'files': seeded, 'observed_utc': now()})
    folder = detail / 'ResolVI'
    folder.mkdir(exist_ok=True)
    finished = next((Path(root) / 'detail' / sample / 'ResolVI' for root in args.finished_resolvi
                     if record_ok(Path(root) / 'detail' / sample / 'ResolVI' / 'run_record.json', row, 'ResolVI')
                     and (Path(root) / 'detail' / sample / 'ResolVI' / 'reconstructed.h5ad').is_file()), None)
    outcome = {'sample_id': sample, 'spatial_input': row['spatial_input']}
    if finished is not None:
        used = json.loads((finished / 'run_record.json').read_text()).get('st')
        if Path(used).resolve() != Path(row['spatial_input']).resolve():
            raise ValueError(f'The finished ResolVI of {sample} used another spatial input')
        for name in ('reconstructed.h5ad', 'run_record.json'):
            link(finished / name, folder / name)
        outcome.update(status='ok', source='linked', linked_from=str(finished),
                       output=state(folder / 'reconstructed.h5ad'))
        print(f'AHEAD LINKED {sample} ResolVI from {finished}', flush=True)
    else:
        print(f'AHEAD START {sample} ResolVI', flush=True)
        try:
            output, embedding, record = method_path(row, 'ResolVI', folder, args.project, {},
                                                    balance_gpu_baselines=True)
            outcome.update(status='ok', source='trained here', output=state(output), embedding_key=embedding,
                           record=str(record) if record else None)
        except Exception as exc:                    # the scorer reports the failed baseline as the driver would
            outcome.update(status='failed', reason=f'{type(exc).__name__}: {exc}'[:2000])
        print(f'AHEAD {outcome["status"].upper()} {sample} ResolVI', flush=True)
    write_json(marker, {**outcome, 'finished_utc': now()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True, help='one workspace per slice is kept below this folder')
    parser.add_argument('--live', type=Path, required=True, help='workspace holding the prepared kNN, Gaussian and SPLIT')
    parser.add_argument('--finished-resolvi', action='append', default=[],
                        help='workspace whose finished ResolVI of the same slice may be linked')
    parser.add_argument('--sample-id', action='append', required=True)
    args = parser.parse_args()
    failures = []
    with ThreadPoolExecutor(max_workers=len(args.sample_id)) as pool:
        jobs = {sample: pool.submit(prepare, sample, args) for sample in args.sample_id}
        for sample, job in jobs.items():
            try:
                job.result()
            except Exception as exc:
                failures.append(f'{sample}: {type(exc).__name__}: {exc}')
                print(f'AHEAD ERROR {failures[-1]}', flush=True)
                write_json(args.root / sample / 'ahead_error.json', {'reason': failures[-1], 'observed_utc': now()})
    if failures:
        raise SystemExit(f'{len(failures)} slices were not prepared')
    print('AHEAD COMPLETE', flush=True)


if __name__ == '__main__':
    main()
