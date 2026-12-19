"""Score waiting methods of slices whose scoring inputs are frozen, with threaded exact stages.

Each task names the live slice directory (`frozen`: matched_unit_ids.csv, prepared baselines and, when a method
has finished there, its receipt). The scorer arguments are derived from the slice's own Raw call exactly as
tier1_full_slice.run_slice writes them; every receipt already in the frozen directory must reproduce from that
derivation before anything is scored. Results go to an independent workspace. Methods listed under `compare`
are scored again and their CSVs compared byte for byte with the frozen ones.
"""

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

from tier1_full_slice import METHODS, c4_inputs, matrix_axes, sha256, write_json

TRAILING = ('--defer-c4', '--reuse-silhouette-distances')
PREPARED = ('kNN', 'Gaussian', 'ResolVI', 'SPLIT')


def option(argv, name):
    return argv[argv.index(name) + 1]


def method_argv(template, method, *, adata=None, embedding=None, paired=True):
    """Arguments run_slice gives `method`, from the Raw arguments of the same slice (trailing switches left out)."""
    argv = [item for item in template if item not in TRAILING]
    if option(argv, '--method') != 'Raw' or '--adata' in argv or '--embedding-key' in argv:
        raise ValueError('The template must be the Raw scoring call of the slice')
    detail = Path(option(argv, '--detail')).with_name(method)
    for name, value in (('--method', method), ('--detail', str(detail)), ('--out', str(detail / 'computing.csv'))):
        argv[argv.index(name) + 1] = value
    after_common = argv.index('--common-with') + 1
    while after_common < len(argv) and not argv[after_common].startswith('--'):
        after_common += 1
    extra = ['--adata', str(adata)] if method not in ('Raw', 'type-mean') else []
    if '--units-file' in argv:
        units = argv.index('--units-file')
        if units != after_common:
            raise ValueError('Unexpected argument order in the template')
        extra += argv[units:units + 2] if paired else []
        del argv[units:units + 2]
    if embedding:
        extra += ['--embedding-key', embedding]
    return argv[:after_common] + extra + argv[after_common:]


def method_input(frozen, template, method):
    """Matrix, embedding key and baseline receipt of one method, or None while it has no usable output."""
    if method in ('Raw', 'type-mean'):
        return Path(option(template, '--raw')), None, None
    if method == 'REVISE':
        return Path(option(template, '--revise-h5ad')), None, None
    output = frozen / method / 'reconstructed.h5ad'
    recipe = frozen / method / 'baseline_recipe.json'
    if method not in PREPARED or not output.is_file():
        return None
    if not recipe.is_file():                        # kNN and Gaussian smoothing has no native run record
        return (output, None, None) if method in ('kNN', 'Gaussian') else None
    entry = json.loads(recipe.read_text())
    record = Path(entry['record']) if entry.get('record') else None
    if Path(entry['output']) != output or (record is not None and not (
            record.is_file() and json.loads(record.read_text()).get('status') == 'ok')):
        return None
    return output, entry.get('embedding_key'), record


def frozen_slice(task):
    """Check the frozen slice against the derivation and return what each method is scored from."""
    sample, frozen = task['sample_id'], Path(task['frozen'])
    template = task.get('template_argv') or json.loads((frozen / 'Raw' / 'receipt.json').read_text())['argv']
    if option(template, '--sample-id') != sample or '--full-slice' not in template or frozen.name != sample:
        raise ValueError(f'The template does not describe whole-slice scoring of {sample}')
    if Path(option(template, '--detail')) != frozen / 'Raw':
        raise ValueError(f'The template was not written for {frozen}')
    inputs = {method: method_input(frozen, template, method) for method in METHODS[option(template, '--modality')]}
    inputs = {method: found for method, found in inputs.items() if found is not None}
    axes = {method: matrix_axes(path)[0] for method, (path, _, _) in inputs.items()}
    paired = [method for method in inputs if axes[method].isin(axes['Raw']).all()]
    matched = axes['Raw']
    for method in paired:
        matched = matched.intersection(axes[method], sort=False)
    units = frozen / 'matched_unit_ids.csv'
    if list(pd.read_csv(units, dtype=str, keep_default_na=False)['unit_id']) != list(matched.astype(str)):
        raise ValueError(f'The frozen matched units of {sample} differ from the current method outputs')
    common = [str(path) for path, embedding, _ in inputs.values() if embedding is None]
    listed = template[template.index('--common-with') + 1:]
    if listed[:len(dict.fromkeys(common))] != list(dict.fromkeys(common)):
        raise ValueError(f'The expression files of {sample} differ from the Raw scoring call')
    calls = {method: method_argv(template, method, adata=path, embedding=embedding, paired=method in paired)
             for method, (path, embedding, _) in inputs.items()}
    for receipt in frozen.glob('*/receipt.json'):
        saved = json.loads(receipt.read_text())['argv']
        if [item for item in saved if item not in TRAILING] != calls.get(receipt.parent.name):
            raise ValueError(f'The derived arguments differ from the finished {receipt.parent.name} of {sample}')
    return template, inputs, axes, calls


def compare_csvs(case, reference):
    """Byte comparison of every CSV of a rescored method with the frozen result."""
    names = sorted({path.name for folder in (case, reference) for path in folder.glob('*.csv')})
    files = {}
    for name in names:
        ours, theirs = case / name, reference / name
        files[name] = {'candidate_sha256': sha256(ours) if ours.is_file() else None,
                       'frozen_sha256': sha256(theirs) if theirs.is_file() else None}
        files[name]['identical'] = files[name]['candidate_sha256'] == files[name]['frozen_sha256'] is not None
    return {'reference': str(reference), 'files': files, 'identical': all(item['identical'] for item in files.values())}


def score_method(task, state, out, scorer, method, exact_threads, env_note):
    sample, frozen = task['sample_id'], Path(task['frozen'])
    template, inputs, axes, calls = state
    case = out / 'detail' / sample / method
    if (case / 'receipt.json').is_file():
        print(f'EXACT PRESENT {sample} {method}', flush=True)
        return
    case.mkdir(parents=True, exist_ok=True)
    units = out / 'detail' / sample / 'matched_unit_ids.csv'
    temporary = case / 'computing.csv'
    temporary.unlink(missing_ok=True)
    argv = [sys.executable, str(scorer.resolve()), *calls[method][2:]]
    replaced = {'--detail': str(case), '--out': str(temporary)}
    if '--units-file' in argv:
        replaced['--units-file'] = str(units)
    for name, value in replaced.items():
        argv[argv.index(name) + 1] = value
    argv.extend((*TRAILING, '--exact-threads', str(exact_threads)))
    matrix = inputs[method][0]
    before = matrix.stat()
    scoring_inputs = c4_inputs(argv)
    unit_hash = sha256(units)
    started = time.monotonic()
    print(f'EXACT START {sample} {method} {len(axes[method])} units', flush=True)
    with (case / 'compute.log').open('w') as log:
        subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=True)
    after = matrix.stat()
    if (scoring_inputs != c4_inputs(argv) or sha256(frozen / 'matched_unit_ids.csv') != unit_hash
            or (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns)):
        raise ValueError(f'Scoring inputs changed during {sample} {method}')
    observed = pd.read_csv(case / 'units.csv', usecols=['unit_id'], dtype=str, keep_default_na=False)
    if list(observed['unit_id']) != list(axes[method].astype(str)):
        raise ValueError(f'Spatial-unit export differs for {sample} {method}')
    table = pd.read_csv(temporary)
    if (table.empty or set(table['sample_id']) != {sample} or set(table['method']) != {method}
            or table['metric'].duplicated().any() or 'ok' not in set(table['status'])):
        raise ValueError(f'Invalid scoring result for {sample} {method}')
    result = case / 'metrics.csv'
    temporary.replace(result)
    log_text = (case / 'compute.log').read_text(errors='replace')
    signature = hashlib.sha256(json.dumps({'argv': argv, 'input': scoring_inputs, 'units': unit_hash},
                                           sort_keys=True).encode()).hexdigest()
    baseline = inputs[method][2]
    receipt = {
        'signature': signature, 'argv': argv, 'interpreter': sys.executable, 'input_path': str(matrix),
        'input_size': before.st_size, 'input_mtime_ns': before.st_mtime_ns, 'source_inputs': task['source_inputs'],
        'reconstruction_receipt': task['reconstruction_receipt'],
        'reconstruction_receipt_sha256': sha256(Path(task['reconstruction_receipt'])),
        'baseline_receipt': str(baseline) if baseline else None,
        'baseline_receipt_sha256': sha256(baseline) if baseline else None,
        'frozen_slice': str(frozen), 'live_arguments': [*calls[method], *TRAILING],
        'matched_unit_ids_sha256': unit_hash, 'metric_file_sha256': sha256(result),
        'observation_rows': len(observed), 'c4_inputs': scoring_inputs, 'scorer_sha256': sha256(scorer),
        'exact_threads': exact_threads, 'single_stream_fallback': 'using the single stream' in log_text,
        'environment': env_note, 'elapsed_seconds': round(time.monotonic() - started, 2),
    }
    if method in task.get('compare', ()):
        receipt['byte_comparison'] = compare_csvs(case, frozen / method)
        print(f'EXACT PARITY {sample} {method} identical={receipt["byte_comparison"]["identical"]}', flush=True)
    write_json(case / 'receipt.json', receipt)
    if 'pending' in set(table['status']):
        write_json(case / 'c4_pending.json', {'signature': signature})
    print(f'EXACT DONE {sample} {method} {receipt["elapsed_seconds"]}s', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--scorer', type=Path, required=True)
    parser.add_argument('--tasks', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=4, help='methods scored at the same time')
    parser.add_argument('--exact-threads', type=int, default=16)
    parser.add_argument('--environment', default='', help='free-text record of the node and thread settings')
    parser.add_argument('--check-only', action='store_true', help='verify the frozen slices and stop before scoring')
    args = parser.parse_args()
    tasks = json.loads(args.tasks.read_text())
    jobs = []
    for task in tasks:
        state = frozen_slice(task)
        sample = task['sample_id']
        wanted = [*task['methods'], *task.get('compare', ())]
        missing = [method for method in wanted if method not in state[1]]
        if missing:
            raise ValueError(f'No usable input for {sample}: {missing}')
        folder = args.out / 'detail' / sample
        folder.mkdir(parents=True, exist_ok=True)
        units = folder / 'matched_unit_ids.csv'
        if not units.is_file():
            shutil.copy2(Path(task['frozen']) / 'matched_unit_ids.csv', units)
        if sha256(units) != sha256(Path(task['frozen']) / 'matched_unit_ids.csv'):
            raise ValueError(f'Matched units of {sample} changed while copying')
        print(f'EXACT CHECKED {sample}: {len(state[1])} method inputs, scoring {wanted}', flush=True)
        jobs.extend((task, state, method) for method in wanted)
    if args.check_only:
        return
    failures = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        running = {pool.submit(score_method, task, state, args.out, args.scorer, method, args.exact_threads,
                               args.environment): (task['sample_id'], method) for task, state, method in jobs}
        for job, (sample, method) in running.items():
            try:
                job.result()
            except Exception as exc:                # one failed method must not stop the others
                failures.append(f'{sample} {method}: {type(exc).__name__}: {exc}')
                print(f'EXACT ERROR {failures[-1]}', flush=True)
    if failures:
        raise SystemExit(f'{len(failures)} methods failed')
    print('EXACT PENDING COMPLETE', flush=True)


if __name__ == '__main__':
    main()
