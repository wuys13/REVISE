"""Prepare verified Tier 1 baselines in independent workspaces for the repair pass."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
from pathlib import Path
import time

import anndata as ad
import numpy as np

from tier1_full_slice import (
    baseline_file_state,
    baseline_input_state,
    inventory,
    matrix_axes,
    method_path,
    sha256,
    verified_prepared_baseline,
    verify_delivery,
    write_json,
)


def verified_pilot(row, method, pilot):
    directory = pilot / 'detail' / row['sample_id'] / method
    receipt_path = directory / 'receipt.json'
    if not receipt_path.is_file():
        return None
    receipt = json.loads(receipt_path.read_text())
    output = directory / 'reconstructed.h5ad'
    record = directory / 'run_record.json'
    if receipt.get('input_path') != str(output) or receipt.get('baseline_receipt') != str(record):
        return None
    stamp = output.stat()
    if (receipt['source_inputs'] != row['input_fingerprints']
            or receipt['baseline_receipt_sha256'] != sha256(record)
            or (receipt['input_size'], receipt['input_mtime_ns']) != (stamp.st_size, stamp.st_mtime_ns)
            or receipt['metric_file_sha256'] != sha256(directory / 'metrics.csv')):
        raise ValueError(f'Existing pilot receipt failed verification: {directory}')
    return output, record, directory / 'baseline_recipe.json'


def verify_split_axes(path, raw):
    output = ad.read_h5ad(path, backed='r')
    try:
        source = ad.read_h5ad(raw, backed='r')
        try:
            take = source.obs_names.get_indexer(output.obs_names)
            if np.any(take < 0) or not output.var_names.isin(source.var_names).all():
                raise ValueError('SPLIT output axis is outside the registered spatial axis')
            if not np.array_equal(output.obsm['spatial'], source.obsm['spatial'][take]):
                raise ValueError('SPLIT output coordinates differ from the matched input coordinates')
        finally:
            source.file.close()
    finally:
        output.file.close()


def prepare(row, method, project, repair, directory, *, balance_gpu_baselines=False):
    start = time.monotonic()
    sample = row['sample_id']
    print(f'START {sample} {method}', flush=True)
    verify_delivery(row)
    inputs = baseline_input_state(row)
    pilot = verified_pilot(row, method, repair / 'pilot')
    if pilot is None:
        case = directory / 'detail' / sample / method
        case.mkdir(parents=True)
        output, embedding_key, record = method_path(
            row, method, case, project, {}, repair / 'run_ist_fixed.py',
            balance_gpu_baselines=balance_gpu_baselines,
        )
        recipe = case / 'baseline_recipe.json'
    else:
        output, record, recipe = pilot
        embedding_key = None
    args = json.loads(recipe.read_text())['argv']
    native = json.loads(record.read_text())
    if (native.get('method'), native.get('sample'), native.get('status')) != (method.lower(), sample, 'ok'):
        raise ValueError('native record did not verify the intended slice and method')
    shape = matrix_axes(output)[2]
    if not min(shape):
        raise ValueError('baseline output is empty')
    if method == 'SPLIT':
        verify_split_axes(output, row['spatial_input'])
    if baseline_input_state(row) != inputs:
        raise ValueError('source inputs changed while preparing the baseline')
    status = {
        'sample_id': sample, 'method': method, 'inputs': inputs, 'output': baseline_file_state(output),
        'run_record_sha256': sha256(record), 'shape': list(shape), 'script': args[2],
        'script_sha256': sha256(Path(args[2])), 'interpreter': args[0], 'argv': args,
        'source': 'verified pilot' if pilot is not None else 'parallel preparation',
        'elapsed_seconds': round(time.monotonic() - start, 2),
    }
    receipt = directory / 'prepared_receipt.json'
    write_json(receipt, status)
    entry = {'output': str(output), 'record': str(record), 'embedding_key': embedding_key,
             'prepared_receipt': str(receipt), 'prepared_receipt_sha256': sha256(receipt)}
    verified_prepared_baseline(row, method, entry)
    print(f'VERIFIED {sample} {method} {shape} {status["source"]} {status["elapsed_seconds"]}s', flush=True)
    return entry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--cohort', type=Path, required=True)
    parser.add_argument('--repair', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--gpu-repair-slice', action='append', default=[], metavar='SAMPLE_ID',
                        help='prepare audited GPU-baseline failures for this iST slice')
    args = parser.parse_args()
    args.out.mkdir()
    coordinates = json.loads((args.repair / 'coordinate_overrides.json').read_text())
    rows = {row['sample_id']: row for row in inventory(args.cohort, args.project)}
    for sample, config in coordinates.items():
        rows[sample]['coordinates'] = config
    with (args.repair / 'retry_audit.csv').open() as handle:
        audit = list(csv.DictReader(handle))
    if args.gpu_repair_slice:
        requested = set(args.gpu_repair_slice)
        jobs = [(row['sample_id'], row['method']) for row in audit
                if row['sample_id'] in requested and row['modality'] == 'iST' and row['status'] == 'failed'
                and row['method'] in {'Tangram', 'moscot', 'uniPort'}]
        missing = requested.difference(sample for sample, _ in jobs)
        if missing:
            parser.error(f'No audited GPU-baseline failures for {sorted(missing)}')
    else:
        jobs = [('BaristaSeq__BaristaSeq__slice1', method) for method in ('Tangram', 'moscot', 'uniPort')]
        jobs.extend((row['sample_id'], 'SPLIT') for row in audit
                    if row['method'] == 'SPLIT' and row['sample_id'] in coordinates and row['status'] == 'unavailable')
    registry, failures = {}, []
    print(f'Preparing {len(jobs)} approved slice–method cases with up to {args.workers} workers in {args.out}', flush=True)
    with ThreadPoolExecutor(args.workers) as pool:
        futures = {}
        for sample, method in jobs:
            workspace = args.out / f'{sample}--{method}'
            workspace.mkdir()
            future = pool.submit(prepare, rows[sample], method, args.project, args.repair, workspace,
                                 balance_gpu_baselines=bool(args.gpu_repair_slice))
            futures[future] = sample, method
        for future in as_completed(futures):
            sample, method = futures[future]
            try:
                entry = future.result()
            except Exception as exc:
                failure = {'sample_id': sample, 'method': method, 'error': f'{type(exc).__name__}: {exc}'}
                failures.append(failure)
                print(f'FAILED {sample} {method}: {failure["error"]}', flush=True)
            else:
                registry.setdefault(sample, {})[method] = entry
            write_json(args.out / 'prepared_baseline_recipes.json', registry)
            write_json(args.out / 'summary.json', {
                'planned': len(jobs), 'verified': sum(map(len, registry.values())), 'failures': failures,
                'retry_audit_sha256': sha256(args.repair / 'retry_audit.csv'),
                'coordinate_overrides_sha256': sha256(args.repair / 'coordinate_overrides.json'),
            })
    if not registry:
        raise SystemExit('No prepared baselines passed verification')


if __name__ == '__main__':
    main()
