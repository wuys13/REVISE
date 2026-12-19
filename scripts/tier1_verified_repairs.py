"""Execute verified whole-slice repair cases and publish a separate repair rollup."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from tier1_c4_pass import run_one as run_c4
from tier1_fast_pending import score_sample
from tier1_full_slice import (
    METHODS, aggregate, inventory, metrics, read_method_details, run_slice,
    sha256, verified_prepared_baseline, write_csv, write_json,
)
from tier1_subtype_backfill import METRIC_NAMES, VARIANTS, score as score_subtypes


def read(path):
    return json.loads(path.read_text())


def now():
    return datetime.now(timezone.utc).isoformat()


def setup(work):
    config = read(work / 'manifest.json')
    project, cohort, publication = (Path(config[k]) for k in ('project', 'source_cohort', 'live_publication'))
    if sha256(cohort / 'reconstructed-receipt.json') != config['input_index_sha256']:
        raise ValueError('Registered cohort inventory changed')
    return config, project, cohort, publication


def index(publication):
    data = pd.read_csv(publication / 'detail_index.csv', dtype=str, keep_default_na=False)
    return {(row.sample_id, row.method): Path(row.metrics_csv).parent
            for row in data.itertuples(index=False)}


@contextmanager
def claim(directory):
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / '.run.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def choose_resource(files):
    return next((path for path in files if path.is_file()), Path('/dev/null/unavailable-resource'))


def split_inputs_are_counts(row):
    for role in ('spatial_input', 'reference'):
        path = row[role]
        data = ad.read_h5ad(path, backed='r')
        try:
            for begin in range(0, data.n_obs, 2048):
                block = data.X[begin:begin + 2048]
                values = block.data if sparse.issparse(block) else np.asarray(block)
                if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
                    return False, f'the registered {role} X fails the raw integer count check'
        finally:
            data.file.close()
    return True, ''


def run_baseline(work, row, failed_methods, project, cohort):
    sample = row['sample_id']
    out = work / 'baseline' / sample
    with claim(out):
        result = out / 'result.json'
        if result.is_file():
            return read(result)
        if failed_methods == {'SPLIT'}:
            has_counts, reason = split_inputs_are_counts(row)
            if not has_counts:
                data = {'sample_id': sample, 'status': 'unavailable', 'reason': reason,
                        'methods': sorted(failed_methods), 'finished_utc': now()}
                write_json(result, data)
                return data
        repair = project / 'tier1_full_slice_repairs_20261128T052647Z'
        registry = repair / 'prepared_baseline_recipes.json'
        prepared = read(registry).get(sample, {}) if registry.exists() else {}
        baselines = {}
        for method, entry in prepared.items():
            try:
                verified_prepared_baseline(row, method, entry)
            except (OSError, ValueError, KeyError) as exc:
                print(f'BASELINE PREPARED REJECTED {sample} {method}: {exc}', flush=True)
            else:
                baselines[method] = entry
        print(f'BASELINE SLICE {sample} pending={sorted(failed_methods)} verified_precomputed={sorted(baselines)}',
              flush=True)
        # Rebuild the affected slice together so new baselines share its evaluation axes.
        release = Path(sys.executable).resolve()
        runtime = Path('/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/zz/0_REVISE_developing/REVISE_code/REVISE')
        argv = SimpleNamespace(
            out=out, project=project, core_only=False, isolate_scoring=True,
            balance_gpu_baselines=True, defer_c4=True, reuse_silhouette_distances=True,
            method_workers=1, signature_metrics_script=None, aucell='rank',
            ist_runner=repair / 'run_ist_fixed.py',
            gmt=choose_resource([cohort / 'h.all.v2025.1.Hs.symbols.gmt',
                                 runtime / 'reproduce/case/pathway/h.all.v2025.1.Hs.symbols.gmt']),
            cellphonedb=choose_resource([runtime / 'reproduce/case/CCI/cellphonedb.zip']),
        )
        raw_receipt = cohort / 'detail' / sample / 'Raw' / 'receipt.json'
        if raw_receipt.is_file():
            original_argv = read(raw_receipt)['argv']
            for flag, attribute in (('--aucell', 'aucell'), ('--gmt', 'gmt'), ('--cellphonedb', 'cellphonedb')):
                if flag in original_argv:
                    value = original_argv[original_argv.index(flag) + 1]
                    setattr(argv, attribute, value if flag == '--aucell' else Path(value))
        run_slice(row, argv, {sample: baselines})
        statuses = {}
        for method in METHODS[row['modality']]:
            case = out / 'detail' / sample / method
            frame = read_method_details(case / 'metrics.csv')
            statuses[method] = dict(Counter(frame.status))
        repaired = sorted(m for m in failed_methods if statuses[m].get('ok'))
        data = {'sample_id': sample, 'status': 'verified' if repaired else 'error',
                'methods': sorted(failed_methods), 'repaired_methods': repaired, 'method_statuses': statuses,
                'input_fingerprints': row['input_fingerprints'], 'interpreter': str(release), 'finished_utc': now()}
        write_json(result, data)
        return data


def type_mean_queue(work, config, project, cohort):
    queue = project / 'tier1_cpu_queue_20261130T0140Z'
    tasks_file = queue / 'tasks.json'
    out = work / 'type_mean'
    out.mkdir(exist_ok=True)
    audit = {r['sample_id']: r for r in read(cohort / 'reconstructed-receipt.json')['rows']}
    # The live queue only dispatches one bounded task per notebook when resources are available.
    with (queue / '.manifest-writer.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        tasks = read(tasks_file)
        known = {task['sample_id'] for task in tasks}
        big = []
        appended = []
        for sample, method in config['errors']:
            if method != 'type-mean' or sample in known:
                continue
            case = cohort / 'detail' / sample
            previous = case / method / 'metrics.csv'
            raw = case / 'Raw' / 'receipt.json'
            if not previous.is_file() or not raw.is_file() or set(metrics.read_long(previous).status) != {'error'}:
                continue
            elements = int(np.prod(audit[sample]['raw_shape']))
            if elements > 100_000_000:
                big.append(sample)
                continue
            from hashlib import sha256 as digest
            task_id = f'type-mean-{digest(sample.encode()).hexdigest()[:16]}'
            tasks.append({'id': task_id, 'sample_id': sample, 'operation': 'retry_type_mean',
                          'raw_elements': elements, 'original_raw_receipt_sha256': sha256(raw),
                          'prior_method_error_sha256': sha256(previous)})
            appended.append(task_id)
        if appended:
            write_json(tasks_file, tasks)
        write_json(out / 'dispatch.json', {'new_cpu_tasks': appended, 'high_memory_samples': big,
                                          'queue': str(queue), 'manifest_sha256': sha256(tasks_file),
                                          'observed_utc': now()})
    for sample in big:
        case_root = out / sample
        with claim(case_root):
            if (case_root / 'result.json').is_file():
                continue
            try:
                score_sample(cohort, case_root, work / 'scripts' / 'tier1_metrics.py', sample,
                             ['type-mean'], retry_errors=True)
                case = case_root / 'detail' / sample / 'type-mean'
                data = {'status': 'verified' if (case / 'receipt.json').exists() else 'superseded',
                        'case': str(case), 'sample_id': sample}
            except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
                data = {'status': 'error', 'sample_id': sample, 'reason': str(exc)}
            write_json(case_root / 'result.json', {**data, 'finished_utc': now()})


def case_compatible(row, case):
    try:
        receipt = read(case / 'receipt.json')
        return (receipt['source_inputs'] == row['input_fingerprints']
                and receipt['metric_file_sha256'] == sha256(case / 'metrics.csv')
                and (case / 'units.csv').is_file())
    except (OSError, KeyError, ValueError):
        return False


def compatible_type_mean(work, project, key, case, row):
    """Only reuse a different type-mean attempt if its common axis matches the live Raw score."""
    out = []
    queue = project / 'tier1_cpu_queue_20261130T0140Z'
    for f in (queue / 'claims').glob('*/result.json'):
        result = read(f)
        if result['status'] == 'completed':
            other = Path(result['metrics_csv']).parent
            if other.parent.name == key[0]:
                out.append(other)
    other = work / 'type_mean' / key[0] / 'detail' / key[0] / 'type-mean'
    if other.is_dir():
        out.append(other)
    if key not in case or (key[0], 'Raw') not in case:
        return None
    root = case[key[0], 'Raw']
    frozen = root.parent / 'matched_unit_ids.csv'
    if not frozen.is_file():
        return None
    for other in out:
        if not case_compatible(row, other):
            continue
        saved = read(other / 'receipt.json')
        if saved.get('matched_unit_ids_sha256') == sha256(frozen) and (
                saved.get('template_receipt_sha256') == sha256(root / 'receipt.json')):
            return other
    return None


def metric_table(work, key, case):
    table = read_method_details(case / 'metrics.csv')
    c4 = c4_scope(work, key, case)
    if (c4 / 'metrics.csv').is_file() and sha256(c4 / 'metrics.csv') == sha256(case / 'metrics.csv'):
        overlay = read_method_details(c4 / 'metrics.csv').loc[lambda df: df.metric == metrics.C4_METRIC]
        if len(overlay) == 1 and overlay.status.iloc[0] != 'pending':
            table.loc[table.metric == metrics.C4_METRIC, :] = overlay.to_numpy()
    return table


def current_cases(work, project, rows, publication):
    active = index(publication)
    by_id = {r['sample_id']: r for r in rows}
    for f in sorted((work / 'baseline').glob('*/result.json')):
        result = read(f)
        if result['status'] != 'verified':
            continue
        sample = result['sample_id']
        row = by_id[sample]
        cases = {method: f.parent / 'detail' / sample / method for method in METHODS[row['modality']]}
        good = True
        for method, new in cases.items():
            newer = metric_table(work, (sample, method), new)
            if 'ok' in set(newer.status) and not case_compatible(row, new):
                good = False
                break
            old = active.get((sample, method))
            if old is not None:
                before = read_method_details(old / 'metrics.csv')
                old_ok = set(before.loc[before.status == 'ok', 'metric'])
                now_ok = set(newer.loc[newer.status == 'ok', 'metric'])
                if not old_ok.issubset(now_ok):
                    good = False
                    break
        if good:
            active.update({(sample, method): path for method, path in cases.items()})
    for row in rows:
        key = row['sample_id'], 'type-mean'
        old = active.get(key)
        if old is not None and set(metrics.read_long(old / 'metrics.csv').status) == {'error'}:
            repaired = compatible_type_mean(work, project, key, active, row)
            if repaired is not None:
                active[key] = repaired
    return active


def c4_scope(work, key, case):
    return work / 'c4' / sha256(case / 'metrics.csv') / key[0] / key[1]


def c4_one(work, source, key):
    scope = c4_scope(work, key, source)
    with claim(scope):
        live = read_method_details(source / 'metrics.csv')
        if not (live.metric.eq(metrics.C4_METRIC) & live.status.eq('pending')).any():
            return
        receipt = read(source / 'receipt.json')
        sent = ['metrics.csv', 'receipt.json', 'c4_pending.json']
        for name in sent:
            src = source / name
            dst = scope / name
            if dst.is_file() and sha256(src) != sha256(dst):
                raise ValueError('Deferred C4 core score changed, keeping previous result')
            if not dst.is_file():
                shutil.copy2(src, dst)
        folder = scope / 'c4' / receipt['signature']
        if (folder / 'receipt.json').is_file():
            result = metrics.read_long(folder / 'metrics.csv')
            if not result.note.str.contains("No module named 'tier1_c4_parallel'", regex=False).any():
                return
        if folder.exists():
            folder.rename(folder.with_name(f'{folder.name}.prior-{time.time_ns()}'))
        run_c4(scope / 'c4_pending.json', 4)


def c4_pass(work, project, rows, publication):
    cases = list(current_cases(work, project, rows, publication).items())
    cases.extend(((path.parent.parent.name, path.parent.name), path.parent)
                 for path in (work / 'baseline').glob('*/detail/*/*/c4_pending.json'))
    for key, case in cases:
        if (case / 'c4_pending.json').exists():
            try:
                c4_one(work, case, key)
            except (OSError, ValueError, KeyError) as exc:
                print(f'C4 SKIP {key}: {exc}', flush=True)


def level2_pass(work, rows, project, cohort, publication, index_number, worker_count, pilot=False,
                level2_driver='tier1_level2.py'):
    config = read(work / 'manifest.json')
    source = index(publication)
    if pilot:
        samples = sorted(config['pilots'].values())
    else:
        samples = set(config['level2_tasks'])
        for sample in config['pending_revise']:
            case = source.get((sample, 'REVISE'))
            if case and 'no Level2 column in the reconstruction' in set(metrics.read_long(case / 'metrics.csv').note):
                samples.add(sample)
        sizes = {row['sample_id']: row['after_cells'] for row in rows}
        samples = sorted(samples, key=lambda sample: (sizes[sample], sample))
    active = current_cases(work, project, rows, publication)
    for sample in samples[index_number::worker_count]:
        destination = work / 'level2' / sample
        if not (destination / 'receipt.json').is_file():
            cmd = [sys.executable, '-u', str(work / 'scripts' / level2_driver),
                   '--project', str(project), '--cohort', str(cohort), '--work', str(work), '--sample-id', sample]
            destination.mkdir(exist_ok=True)
            with (destination / 'job.log').open('a') as log:
                job = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
            if job.returncode:
                write_json(destination / 'error.json', {'status': 'error', 'exit_code': job.returncode,
                                                        'log': str(destination / 'job.log'), 'observed_utc': now()})
                continue
        sidecar = work / 'level2' / sample
        for (sid, method), case in active.items():
            if sid != sample or not (case / 'units.csv').is_file():
                continue
            for variant in VARIANTS:
                destination = work / 'subtype_metrics' / sample / method / variant
                with claim(destination):
                    try:
                        score_subtypes(case, sidecar, destination, variant)
                    except (ValueError, OSError, KeyError, RuntimeError) as exc:
                        write_json(destination / 'error.json', {'status': 'error', 'reason': str(exc),
                                                                'observed_utc': now()})
                        print(f'SUBTYPE ERROR {sample} {method} {variant}: {exc}', flush=True)
        print(f'LEVEL2 PASS {sample}', flush=True)


def publish(work, project, rows, publication):
    cases = current_cases(work, project, rows, publication)
    out = work / 'publication'
    with claim(out):
        detail = out / 'detail'
        detail.mkdir(exist_ok=True)
        explorer = []
        composite_index = []
        for (sample, method), case in sorted(cases.items()):
            table = metric_table(work, (sample, method), case)
            failed_case = work / 'baseline' / sample / 'result.json'
            if failed_case.exists():
                stamp = read(failed_case)
                if stamp['status'] == 'unavailable' and method in stamp['methods']:
                    error = table.status.eq('error')
                    table.loc[error, ['status', 'note']] = ('n/a', stamp['reason'])
            for variant in VARIANTS:
                sub = work / 'subtype_metrics' / sample / method / variant
                if not (sub / 'receipt.json').is_file():
                    continue
                saved = read(sub / 'receipt.json')
                if (saved['signature']['core_metric_sha256'] != sha256(case / 'metrics.csv') or
                        saved['metrics_sha256'] != sha256(sub / 'metrics.csv')):
                    continue
                new = metrics.read_long(sub / 'metrics.csv')
                explorer.append(new.assign(subtype_variant=variant, exploratory=saved['exploratory']))
                if not saved['exploratory']:
                    for name in METRIC_NAMES:
                        mask = table.metric.eq(name)
                        other = new.loc[new.metric.eq(name) & new.status.eq('ok')]
                        if len(other) == 1 and not table.loc[mask, 'status'].eq('ok').any():
                            table.loc[mask, ['value','n_units','status','note']] = other[
                                ['value','n_units','status','note']].to_numpy()
            output = detail / sample / method
            output.mkdir(parents=True, exist_ok=True)
            write_csv(output / 'metrics.csv', table)
            unit_file = case / 'units.csv'
            composite_index.append({'sample_id': sample, 'method': method, 'metrics_csv': str(output / 'metrics.csv'),
                                    'core_case': str(case), 'units_csv': str(unit_file) if unit_file.exists() else ''})
        tallies = aggregate(rows, out)
        write_csv(out / 'detail_index.csv', pd.DataFrame(composite_index))
        baseline = metrics.read_long(work / 'snapshot' / 'metrics_long.csv')
        latest = metrics.read_long(out / 'metrics_long.csv')
        fields = ['sample_id','method','metric','status','value','note']
        delta = baseline[fields].merge(latest[fields], on=fields[:3], suffixes=('_before', '_after'),
                                      validate='one_to_one')
        changed = (delta.status_before != delta.status_after) | (delta.note_before != delta.note_after)
        changed |= ~np.isclose(delta.value_before, delta.value_after, equal_nan=True)
        write_csv(out / 'before_after_status.csv', delta.loc[changed])
        if explorer:
            write_csv(out / 'subtype_metrics.csv', pd.concat(explorer, ignore_index=True))
        sweeps = sorted((work / 'level2').glob('*/resolution_sweep.csv'))
        if sweeps:
            write_csv(out / 'resolution_sweep.csv', pd.concat([pd.read_csv(f) for f in sweeps], ignore_index=True))
        subtype_index = []
        for receipt in sorted((work / 'level2').glob('*/receipt.json')):
            data = read(receipt)
            subtype_index.append({k: data[k] for k in (
                'sample_id', 'modality', 'unit_rows', 'level2_assigned', 'spatial_clustered')})
            subtype_index[-1].update(
                units_csv=str(receipt.parent / 'units.csv'),
                resolution_sweep_csv=str(receipt.parent / 'resolution_sweep.csv'),
                receipt=str(receipt))
        if subtype_index:
            write_csv(out / 'level2_index.csv', pd.DataFrame(subtype_index))
        write_json(out / 'progress.json', {'observed_utc': now(), 'published_method_files': len(cases),
                                           'metric_status_counts': tallies, 'status_changes': int(changed.sum()),
                                           'level2_receipts': len(subtype_index)})
        print('REPAIR PUBLICATION', tallies, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('baseline', 'type-mean', 'level2', 'c4', 'publish'))
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--sample-id', action='append')
    parser.add_argument('--pilot', action='store_true')
    parser.add_argument('--worker-index', type=int, default=0)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--watch', action='store_true')
    parser.add_argument('--level2-driver', default='tier1_level2.py')
    args = parser.parse_args()
    cfg, project, cohort, publication = setup(args.work)
    rows = list(inventory(cohort, project))
    if args.phase == 'baseline':
        jobs = defaultdict(set)
        active = index(publication)
        for sample, method in cfg['errors']:
            known = active.get((sample, method))
            if method != 'type-mean' and (known is None or 'error' in set(metrics.read_long(known / 'metrics.csv').status)):
                jobs[sample].add(method)
        by_sample = {row['sample_id']: row for row in rows}
        for sample in (args.sample_id or sorted(jobs))[args.worker_index::args.workers]:
            try:
                run_baseline(args.work, by_sample[sample], jobs[sample], project, cohort)
            except (OSError, ValueError, RuntimeError, KeyError, subprocess.SubprocessError) as exc:
                print(f'BASELINE ERROR {sample}: {exc}', flush=True)
                write_json(args.work / 'baseline' / sample / 'error.json',
                           {'status': 'error', 'reason': str(exc), 'observed_utc': now()})
    elif args.phase == 'type-mean':
        type_mean_queue(args.work, cfg, project, cohort)
    elif args.phase == 'level2':
        while True:
            level2_pass(args.work, rows, project, cohort, publication, args.worker_index, args.workers,
                        args.pilot, args.level2_driver)
            if not args.watch:
                break
            time.sleep(300)
    elif args.phase == 'c4':
        while True:
            c4_pass(args.work, project, rows, publication)
            if not args.watch:
                break
            time.sleep(300)
    else:
        while True:
            publish(args.work, project, rows, publication)
            if not args.watch:
                break
            time.sleep(300)


if __name__ == '__main__':
    main()
