"""Rerun Tangram on marker genes for registered iST slices whose full gene set does not fit one GPU, and score it.

For each slice: train Tangram with the recorded recipe through a copy of the iST runner whose code root holds the
marker-gene Tangram adapter (--runner), then check
that the new output keeps the slice's matched units and does not narrow the gene set shared by the slice's
expression outputs, then score it with the scorer and arguments of the slice's registered moscot result
(method, matrix, output folder changed, no lognorm scale as for Tangram in tier1_full_slice.run_slice; the Tangram matrix
added to --common-with as run_slice does).
Writes everything below --root/<sample_id>/Tangram and touches nothing registered.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import anndata as ad
import pandas as pd

from tier1_full_slice import c4_inputs, matrix_axes, metrics, sha256, write_json
from tier1_gpu import gpu_slot

PROJECT = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
WORK = PROJECT / 'tier1_verified_repairs_20261130T0350Z'


def now():
    return datetime.now(timezone.utc).isoformat()


def genes(path):
    matrix = ad.read_h5ad(path, backed='r')
    try:
        return set(map(str, matrix.var_names))
    finally:
        matrix.file.close()


def option_values(argv, name):
    start = argv.index(name) + 1
    end = start
    while end < len(argv) and not argv[end].startswith('--'):
        end += 1
    return start, end


def rerun(sample, args):
    registered = WORK / 'baseline' / sample / 'detail' / sample
    case = args.root / sample / 'Tangram'
    if (case / 'receipt.json').is_file():
        print(f'TANGRAM PRESENT {sample}', flush=True)
        return
    case.mkdir(parents=True, exist_ok=True)
    quiet = dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')
    recipe = json.loads((registered / 'Tangram' / 'baseline_recipe.json').read_text())
    train = list(recipe['argv'])
    if Path(train[2]).name != 'run_ist_fixed.py' or train[train.index('--method') + 1] != 'tangram':
        raise ValueError('unexpected Tangram recipe')
    train[2] = str(args.runner / 'run_ist_fixed.py')
    train[train.index('--out') + 1] = str(case)
    output, record = case / 'reconstructed.h5ad', case / 'run_record.json'
    if not (output.is_file() and record.is_file() and json.loads(record.read_text()).get('status') == 'ok'):
        print(f'TANGRAM TRAIN {sample}', flush=True)
        with gpu_slot(PROJECT, min_free_mib=8192) as card:
            env = {**quiet, **recipe.get('env', {}), 'CUDA_VISIBLE_DEVICES': card['uuid']}
            write_json(case / 'baseline_recipe.json', {**recipe, 'argv': train, 'output': str(output), 'record': str(record),
                                                       'env': {**recipe.get('env', {}), 'CUDA_VISIBLE_DEVICES': card['uuid']},
                                                       'tangram_runner': str(args.runner), 'gpu_lease': card})
            with (case / 'baseline.log').open('w') as log:
                subprocess.run(train, cwd=str(PROJECT), env=env, stdout=log, stderr=subprocess.STDOUT)
        state = json.loads(record.read_text()).get('status') if record.is_file() else 'missing'
        if state != 'ok' or not output.is_file():
            raise RuntimeError(f'Tangram training {state}; see {case / "baseline.log"}')
    print(f'TANGRAM TRAINED {sample}', flush=True)

    template = json.loads((registered / 'moscot' / 'receipt.json').read_text())
    argv = list(template['argv'])
    if argv[argv.index('--method') + 1] != 'moscot':
        raise ValueError('the template is not the moscot scoring call')
    matched = registered / 'matched_unit_ids.csv'
    units = pd.Index(pd.read_csv(matched, dtype=str, keep_default_na=False)['unit_id'])
    axis, gene_axis, shape = matrix_axes(output)
    raw_axis = matrix_axes(Path(argv[argv.index('--raw') + 1]))[0]
    paired = bool(axis.isin(raw_axis).all())
    if paired and not units.isin(axis).all():
        raise ValueError('the new Tangram output does not cover the matched units; adding it would change every method')
    start, end = option_values(argv, '--common-with')
    common = argv[start:end]
    shared = set.intersection(*(genes(path) for path in common))
    if not shared <= set(map(str, gene_axis)):
        raise ValueError('the new Tangram output would narrow the gene set shared by the expression outputs')
    argv[start:end] = common + [str(output)]
    if '--scale' in argv:
        position = argv.index('--scale')
        del argv[position:position + 2]
    for name, value in (('--method', 'Tangram'), ('--adata', str(output)), ('--detail', str(case)),
                        ('--out', str(case / 'computing.csv'))):
        argv[argv.index(name) + 1] = value
    if '--units-file' in argv and not paired:
        position = argv.index('--units-file')
        del argv[position:position + 2]
    if '--units-file' in argv and Path(argv[argv.index('--units-file') + 1]) != matched:
        raise ValueError('the template uses other matched units')
    temp = case / 'computing.csv'
    temp.unlink(missing_ok=True)
    env = dict(quiet, PYTHONPATH=f'{WORK / "scripts"}:{args.optional}', REVISE_TIER1_PACKAGE_ROOT=str(args.package_root),
               OPENBLAS_NUM_THREADS='4', OMP_NUM_THREADS='4', MKL_NUM_THREADS='4', NUMBA_NUM_THREADS='4')
    print(f'TANGRAM SCORE {sample} {shape}', flush=True)
    started = time.monotonic()
    with (case / 'compute.log').open('w') as log:
        code = subprocess.run(argv, cwd=str(PROJECT), env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    if code or not temp.is_file():
        raise RuntimeError(f'Tangram scoring exited {code}; see {case / "compute.log"}')
    temp.replace(case / 'metrics.csv')
    observed = pd.read_csv(case / 'units.csv', usecols=['unit_id'], dtype=str, keep_default_na=False)
    if list(observed['unit_id']) != list(axis.astype(str)):
        raise ValueError('unit export axis differs from the Tangram output')
    row = {r['sample_id']: r for r in json.loads((args.package_root / 'reconstructed-receipt.json').read_text())['rows']}[sample]
    signature = hashlib.sha256(json.dumps(dict(argv=argv, matched_unit_ids=sha256(matched), source_inputs=row['inputs']),
                                          sort_keys=True).encode()).hexdigest()
    receipt = {
        'signature': signature, 'argv': argv, 'interpreter': argv[0], 'input_path': str(output),
        'input_size': output.stat().st_size, 'input_mtime_ns': output.stat().st_mtime_ns, 'source_inputs': row['inputs'],
        'reconstruction_receipt': template['reconstruction_receipt'],
        'reconstruction_receipt_sha256': template['reconstruction_receipt_sha256'],
        'baseline_receipt': str(record), 'baseline_receipt_sha256': sha256(record),
        'metric_file_sha256': sha256(case / 'metrics.csv'), 'observation_rows': len(observed),
        'c4_inputs': c4_inputs(argv), 'elapsed_seconds': round(time.monotonic() - started, 2),
        'template_receipt': str(registered / 'moscot' / 'receipt.json'),
        'template_receipt_sha256': sha256(registered / 'moscot' / 'receipt.json'),
        'tangram_runner': str(args.runner), 'training_genes': 'markers (top 100 per Level1)', 'paired': paired,
        'matched_unit_ids_sha256': sha256(matched),
    }
    write_json(case / 'receipt.json', receipt)
    status = metrics.read_long(case / 'metrics.csv').set_index('metric').loc[metrics.C4_METRIC, 'status']
    if status == 'pending':
        write_json(case / 'c4_pending.json', {'signature': signature})
    counts = metrics.read_long(case / 'metrics.csv')['status'].value_counts().to_dict()
    print(f'TANGRAM DONE {sample} {json.dumps(counts)} {receipt["elapsed_seconds"]}s', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--runner', type=Path, required=True, help='folder with run_ist_fixed.py, be_common.py and baselines/tangram')
    parser.add_argument('--package-root', type=Path, required=True, help='cohort folder with reconstructed-receipt.json')
    parser.add_argument('--optional', required=True, help='optional dependency directory on PYTHONPATH for scoring')
    parser.add_argument('--sample-id', action='append', required=True)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if not (args.runner / 'baselines' / 'tangram' / 'reconstruct.py').is_file():
        raise SystemExit('marker-gene Tangram runner missing')
    failures = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = {sample: pool.submit(rerun, sample, args) for sample in args.sample_id}
        for sample, job in jobs.items():
            try:
                job.result()
            except Exception as exc:                    # one slice must not stop the others
                failures[sample] = f'{type(exc).__name__}: {exc}'
                print(f'TANGRAM ERROR {sample} {failures[sample]}', flush=True)
    write_json(args.root / 'rerun_completion.json', {'samples': args.sample_id, 'failures': failures, 'completed_utc': now()})
    print('TANGRAM RERUN COMPLETE', json.dumps(failures), flush=True)
    raise SystemExit(1 if failures else 0)


if __name__ == '__main__':
    main()
