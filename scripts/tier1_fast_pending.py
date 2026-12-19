"""Score delayed methods against the original slice's frozen scoring inputs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import pandas as pd

from tier1_full_slice import c4_inputs, matrix_axes, sha256, write_json


def score_sample(cohort, out, scorer, sample, methods, *, retry_errors=False, exact_threads=1):
    source = cohort / 'detail' / sample
    raw_receipt = source / 'Raw' / 'receipt.json'
    template = json.loads(raw_receipt.read_text())
    if template['metric_file_sha256'] != sha256(raw_receipt.with_name('metrics.csv')):
        raise ValueError(f'Original Raw metric checksum differs for {sample}')
    template_argv = template['argv']
    if template_argv[template_argv.index('--sample-id') + 1] != sample or '--full-slice' not in template_argv:
        raise ValueError(f'Original Raw receipt does not describe whole-slice scoring for {sample}')
    original_units = Path(template_argv[template_argv.index('--units-file') + 1])
    directory = out / 'detail' / sample
    directory.mkdir(parents=True)
    units = directory / 'matched_unit_ids.csv'
    shutil.copy2(original_units, units)
    unit_hash = sha256(units)
    if sha256(original_units) != unit_hash:
        raise ValueError(f'Original matched units changed while copying {sample}')
    for method in methods:
        existing = source / method / 'metrics.csv'
        if existing.is_file():
            statuses = set(pd.read_csv(existing, usecols=['status'], keep_default_na=False)['status'])
            if not retry_errors or statuses != {'error'}:
                print(f'ORIGINAL RESULT PRESENT {sample} {method}', flush=True)
                continue
        case = directory / method
        case.mkdir()
        temporary = case / 'computing.csv'
        argv = [sys.executable, str(scorer.resolve()), *template_argv[2:]]
        for switch, value in {'--method': method, '--detail': str(case), '--out': str(temporary),
                              '--units-file': str(units)}.items():
            argv[argv.index(switch) + 1] = value
        matrix_option = '--revise-h5ad' if method == 'REVISE' else '--raw'
        matrix = Path(argv[argv.index(matrix_option) + 1])
        if method == 'REVISE':
            argv.extend(('--adata', str(matrix)))
        argv.extend(('--defer-c4', '--reuse-silhouette-distances'))
        if exact_threads > 1:
            argv.extend(('--exact-threads', str(exact_threads)))
        inputs = c4_inputs(argv)
        before = matrix.stat()
        started = time.monotonic()
        print(f'FAST START {sample} {method}', flush=True)
        with (case / 'compute.log').open('w') as log:
            subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=True)
        if inputs != c4_inputs(argv) or sha256(original_units) != unit_hash:
            raise ValueError(f'Scoring inputs changed during {sample} {method}')
        observed = pd.read_csv(case / 'units.csv', usecols=['unit_id'], dtype=str, keep_default_na=False)
        expected, _, _ = matrix_axes(matrix)
        if list(observed['unit_id']) != list(expected.astype(str)):
            raise ValueError(f'Spatial-unit export differs for {sample} {method}')
        table = pd.read_csv(temporary)
        if (table.empty or set(table['sample_id']) != {sample} or set(table['method']) != {method}
                or table['metric'].duplicated().any() or 'ok' not in set(table['status'])):
            raise ValueError(f'Invalid scoring result for {sample} {method}')
        result = case / 'metrics.csv'
        temporary.replace(result)
        signature = hashlib.sha256(json.dumps({'argv': argv, 'input': inputs, 'units': unit_hash},
                                               sort_keys=True).encode()).hexdigest()
        write_json(case / 'receipt.json', {
            'signature': signature, 'argv': argv, 'interpreter': sys.executable, 'input_path': str(matrix),
            'input_size': before.st_size, 'input_mtime_ns': before.st_mtime_ns,
            'source_inputs': template['source_inputs'], 'reconstruction_receipt': template['reconstruction_receipt'],
            'reconstruction_receipt_sha256': template['reconstruction_receipt_sha256'],
            'template_receipt_sha256': sha256(raw_receipt), 'matched_unit_ids_sha256': unit_hash,
            'metric_file_sha256': sha256(result), 'observation_rows': len(observed), 'c4_inputs': inputs,
            'elapsed_seconds': round(time.monotonic() - started, 2),
        })
        if 'pending' in set(table['status']):
            write_json(case / 'c4_pending.json', {'signature': signature})
        print(f'FAST DONE {sample} {method} {len(observed)} units', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cohort', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--scorer', type=Path, required=True)
    parser.add_argument('--tasks', type=Path, required=True)
    parser.add_argument('--retry-errors', action='store_true', help='score cases with a recorded original error')
    parser.add_argument('--exact-threads', type=int, default=1,
                        help='threads per scorer for exact silhouette chunks and seeded C3 shuffles')
    args = parser.parse_args()
    tasks = json.loads(args.tasks.read_text())
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(score_sample, args.cohort, args.out, args.scorer, sample, methods,
                            retry_errors=args.retry_errors, exact_threads=args.exact_threads)
                for sample, methods in tasks.items()]
        for job in jobs:
            job.result()


if __name__ == '__main__':
    main()
