#!/usr/bin/env python3
"""A1 (ARI / NMI) with the Leiden resolution chosen on Raw from 0.3 / 0.5 / 0.8 (user decisions 2026-12-14).

Until now the A1 resolution of a slice was the one of 25 grid values (0.01 to 2.0) where REVISE has the highest
ARI + NMI. The original Visium HD analysis (reproduce/case/VisiumHD_sp_SVC.ipynb) scans 0.3 / 0.5 / 0.8 and takes the
resolution where Raw scores highest. This track adopts that rule and nothing else of the notebook:

  * grid 0.3, 0.5, 0.8; the resolution where the selecting method has the highest ARI + NMI (ties: the lower one);
  * selecting method: Raw on iST and hST, Raw-cell on sST (the Raw that Fig. 3 plots: the REVISE virtual cells, each
    with the Raw profile of its parent spot);
  * every method of the slice is clustered at that resolution;
  * unchanged: full slice, shared genes, 50 PCs, the connected protocol graph, seed 0.

Only the --cluster-only overlay is recomputed (A1_ARI, A1_NMI and the metrics of the same clustering: B3_CHAOS, B4_PAS,
B5_local_entropy). The cases are the slice-methods Fig. 3 reads; each command is the stored overlay command of the case
with a new scorer, output, resolution file and the two selector options. The earlier roots are only read.

Reuse (run --reuse-equal-resolution): the selecting method is always scanned. When the resolution it selects is the
one the stored overlays of the slice were clustered at, and its own fresh rows equal its stored rows value for value,
the other methods of the slice would repeat their stored computation (same inputs, graph, seed and resolution), so
their stored rows are taken over instead, the note naming the new selecting method; the receipt says so (reused_from).

  plan    : enumerate the cases from the stored overlay receipts, write manifest.json and setup.json (--dry-run: print).
  preview : REVISE's stored 25-value grids and the case list (nothing is computed).
  run     : QZ driver. Selecting methods first; the other methods of a slice once its resolution exists. Shared between
            notebooks by a cluster-wide lock per case; resumable.
  collect : long.csv (new rows), old_long.csv (the rows they replace), resolution.csv, raw_resolution_grid.csv,
            revise_resolution_grid_old.csv, runs.csv.

Another grid (2026-12-15: 0.1 added below 0.3) is a further version in its own root: plan --grid ... --source-tag ...
--previous <root of an earlier version>. Its cases and commands come from the earlier version's receipts, "stored"
then means that version, and the reuse rule applies to the slices whose resolution does not change.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
import threading
import time
from pathlib import Path

os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tier1_protocol_rescore as rescore  # noqa: E402  (standard library only)
import tier1_sst_cell_baselines as cells  # noqa: E402  (standard library only at import)

R = rescore.R
ROOT = R / 'tier1_a1_raw_resolution_20261214'
SCRATCH = Path('/root/revise_scratch')                 # notebook-local, <SCRATCH>/<root name>: per-unit tables
GRID = (0.3, 0.5, 0.8)
SOURCE = 'cluster_raw_resolution_20261214'
FIG3_METHODS = {'iST': ('Raw', 'REVISE', 'Tangram', 'moscot-strict', 'uniPort'),
                'hST': ('Raw', 'REVISE', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg'),
                'sST': (cells.RAW_CELL, 'REVISE') + cells.METHODS}
SELECTOR = {'iST': 'Raw', 'hST': 'Raw', 'sST': cells.RAW_CELL}
EXPECTED = {'iST': 125, 'hST': 196, 'sST': 280}
STAGED = ('tier1_metrics.py', 'tier1_a1_raw_resolution.py', 'tier1_protocol_rescore.py', 'tier1_sst_spot.py',
          'tier1_sst_cell_baselines.py')
LONG = ['modality', 'sample_id', 'platform', 'method', 'metric', 'status', 'value', 'n_units', 'note', 'level', 'source']


def stamp():
    return time.strftime('%H:%M:%S')


def source_receipt(sid, modality, method, cell=cells.CELL, baseline_roots=(cells.ROOT, cells.GAPFILL_ROOT),
                   raw_root=cells.RAW_ROOT, previous=None):
    """The stored --cluster-only receipt of one Fig. 3 case, or None when the case was never scored.
    `previous`: the root of an earlier version of this track, whose receipts are then the stored ones."""
    if previous is not None:
        receipt = Path(previous) / 'work' / sid / method / 'receipt.json'
        return receipt if receipt.is_file() else None
    if modality == 'sST' and method != 'REVISE':
        for root in (raw_root,) if method == cells.RAW_CELL else baseline_roots:
            folder = root / 'work' / sid / method
            if (folder / 'done.json').is_file():
                return folder / 'score' / 'cluster' / 'receipt.json'
        return None
    case = cell / 'work' / sid / 'detail' / sid / method
    if not (case / 'receipt.json').is_file():
        return None
    return case / 'cluster' / rescore.read(case / 'receipt.json')['signature'] / 'receipt.json'


def new_argv(old, sid, modality, method, python, scorer, root, scratch, grid=GRID):
    """The stored overlay command with the new scorer, outputs and the Raw-selected resolution options."""
    if '--cluster-only' not in old or cells.option(old, '--method') != method or cells.option(old, '--sample-id') != sid:
        raise ValueError(f'{sid} {method}: the stored command is not its cluster overlay')
    argv = list(old)
    argv[0], argv[1] = str(python), str(scorer)
    case = root / 'work' / sid / method
    for flag, value in (('--out', case / 'scoring.csv'), ('--detail', scratch / sid / method),
                        ('--resolution-file', root / 'work' / sid / 'resolution.json')):
        if flag not in argv:
            raise ValueError(f'{sid} {method}: the stored command has no {flag}')
        argv = cells._set(argv, flag, value)
    argv = cells._set(argv, '--resolution-selector', SELECTOR[modality])
    return cells._set(argv, '--resolution-grid', [f'{value:g}' for value in grid])


def metric_rows(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle))


def enumerate_cases(root=ROOT, scratch=None, python=None, slices=None, expected=EXPECTED, grid=GRID, **sources):
    """One record per Fig. 3 slice-method, from its stored overlay receipt."""
    import tier1_sst_spot as spot
    scratch = scratch or SCRATCH / Path(root).name
    python = python or spot.LOCAL_ENV / 'venv' / 'bin' / 'python'
    scorer = root / 'scripts' / 'tier1_metrics.py'
    found, problems = [], []
    for sid, modality in sorted((slices or rescore.slices()).items()):
        for method in FIG3_METHODS[modality]:
            receipt_path = source_receipt(sid, modality, method, **sources)
            if receipt_path is None:
                continue
            if not receipt_path.is_file():
                problems.append(f'{sid} {method}: no cluster overlay ({receipt_path})')
                continue
            receipt = rescore.read(receipt_path)
            metrics = receipt_path.with_name('metrics.csv')
            if receipt.get('status') != 'ok' or not metrics.is_file() or \
                    rescore.sha256(metrics) != receipt.get('metric_file_sha256'):
                problems.append(f'{sid} {method}: stored overlay is not ok or its metrics changed')
                continue
            old = receipt['argv']
            rows = metric_rows(metrics)
            old_file = Path(cells.option(old, '--resolution-file'))
            found.append(dict(
                sample_id=sid, modality=modality, method=method, selector=method == SELECTOR[modality],
                n_units=max([int(float(r['n_units'])) for r in rows if r['n_units'] not in ('', 'nan')] or [0]),
                source_receipt=str(receipt_path), source_receipt_sha256=rescore.sha256(receipt_path),
                source_metrics_sha256=receipt['metric_file_sha256'], source_scorer_sha256=receipt.get('scorer_sha256'),
                old_resolution_file=str(old_file),
                old_resolution=rescore.read(old_file)['resolution'] if old_file.is_file() else None,
                old_elapsed_seconds=receipt.get('elapsed_seconds'), old_host=receipt.get('host'),
                argv=new_argv(old, sid, modality, method, python, scorer, root, scratch, grid)))
    counts = {m: sum(c['modality'] == m for c in found) for m in FIG3_METHODS}
    have_selector = {c['sample_id'] for c in found if c['selector']}
    problems += [f'{sid}: no {SELECTOR[modality]} case to select the resolution on'
                 for sid, modality in sorted({(c['sample_id'], c['modality']) for c in found})
                 if sid not in have_selector]
    if expected is not None and counts != expected:
        problems.append(f'case counts {counts} differ from the Fig. 3 scope {expected}')
    return found, counts, problems


def summary(found, counts):
    by_method = {}
    for c in found:
        key = f"{c['modality']}:{c['method']}"
        by_method[key] = by_method.get(key, 0) + 1
    elapsed = [c['old_elapsed_seconds'] or 0 for c in found]
    return dict(cases=len(found), by_modality=counts, by_method=by_method,
                selectors=sum(c['selector'] for c in found),
                slices_300k=len({c['sample_id'] for c in found if c['n_units'] >= 300_000}),
                cases_300k=sum(c['n_units'] >= 300_000 for c in found),
                old_elapsed_hours=round(sum(elapsed) / 3600, 2),
                old_elapsed_hours_selectors=round(sum(c['old_elapsed_seconds'] or 0 for c in found if c['selector']) / 3600, 2),
                old_resolutions=sorted({c['old_resolution'] for c in found if c['old_resolution'] is not None}))


def planned(args):
    """Grid, source tag and earlier version of a root: from its setup.json once planned, else from the command line."""
    setup = rescore.read(args.root / 'setup.json') if (args.root / 'setup.json').is_file() else {}
    grid = tuple(getattr(args, 'grid', None) or setup.get('grid') or GRID)
    tag = getattr(args, 'source_tag', None) or setup.get('source') or SOURCE
    previous = getattr(args, 'previous', None) or setup.get('previous')
    for name, given, stored in (('grid', list(grid), setup.get('grid')), ('source tag', tag, setup.get('source')),
                                ('previous root', previous and str(previous), setup.get('previous'))):
        if setup and given != stored:
            raise SystemExit(f'{args.root} was planned with {name} {stored}, not {given}')
    return grid, tag, Path(previous) if previous else None


def plan(args):
    grid, tag, previous = planned(args)
    found, counts, problems = enumerate_cases(args.root, grid=grid, previous=previous)
    print(json.dumps(summary(found, counts), indent=1), flush=True)
    for line in problems:
        print('PROBLEM', line, flush=True)
    if problems:
        raise SystemExit(f'{len(problems)} problems; nothing written')
    if args.dry_run:
        return
    scripts = args.root / 'scripts'
    missing = [name for name in STAGED if not (scripts / name).is_file()]
    if missing:
        raise SystemExit(f'stage {missing} into {scripts} first')
    setup = dict(root=str(args.root), grid=list(grid), selector=SELECTOR, source=tag,
                 previous=str(previous) if previous else None, utc=rescore.now(),
                 scripts={name: rescore.sha256(scripts / name) for name in STAGED},
                 rule='Leiden resolution of the grid with the highest ARI + NMI on the selecting method of the slice '
                      '(ties: the lower one); every method of the slice clustered at it; --cluster-only overlay')
    previous = args.root / 'setup.json'
    if previous.is_file() and rescore.read(previous)['scripts'] != setup['scripts'] and not args.restage:
        raise SystemExit('the staged scripts differ from setup.json (pass --restage to accept the new files)')
    rescore.write(args.root / 'setup.json', setup)
    rescore.write(args.root / 'manifest.json', dict(summary=summary(found, counts), cases=found))
    print('PLANNED', len(found), 'cases ->', args.root / 'manifest.json', flush=True)


def revise_grid_rows(found):
    """REVISE's stored 25-value scan of every slice (the old protocol's selection table)."""
    rows = []
    for c in found:
        if c['method'] != 'REVISE':
            continue
        grid = Path(c['old_resolution_file']).with_name('resolution_grid.csv')
        if grid.is_file():
            rows += [dict(sample_id=c['sample_id'], modality=c['modality'], old_resolution=c['old_resolution'], **r)
                     for r in metric_rows(grid)]
    return rows


def write_table(path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = columns or list(dict.fromkeys(key for row in rows for key in row))
    if not columns:                                          # nothing to write (e.g. no REVISE scan in an earlier version)
        return
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def preview(args):
    grid, _, previous = planned(args)
    found, counts, problems = enumerate_cases(args.root, grid=grid, previous=previous)
    for line in problems:
        print('PROBLEM', line, flush=True)
    write_table(args.out / 'revise_resolution_grid_old.csv', revise_grid_rows(found))
    write_table(args.out / 'cases.csv', [{k: v for k, v in c.items() if k != 'argv'} for c in found])
    print(json.dumps(summary(found, counts), indent=1), flush=True)


# ---------------------------------------------------------------- run
def case_dir(root, case):
    return root / 'work' / case['sample_id'] / case['method']


def state(root, case):
    """'ok', 'error' or 'todo' for the case's own command."""
    receipt = case_dir(root, case) / 'receipt.json'
    if not receipt.is_file():
        return 'todo'
    record = rescore.read(receipt)
    if record.get('argv') != case['argv']:
        return 'todo'
    return 'ok' if record.get('status') == 'ok' else 'error'


def ready(root, cases, selectors, taken, retry=False, dead=()):
    """Cases that can start now (selecting methods first, then small slices first) and whether any is still waiting
    for its slice's resolution. `dead`: slices whose selecting method failed in this run."""
    out, waiting = [], False
    for case in cases:
        key = (case['sample_id'], case['method'])
        own = state(root, case)
        if own == 'ok' or (own == 'error' and not retry):
            continue
        if key in taken:
            continue
        if not case['selector']:
            chosen = state(root, selectors[case['sample_id']])
            if chosen == 'error' or (chosen != 'ok' and case['sample_id'] in dead):
                continue                                     # no resolution for this slice
            if chosen != 'ok' or not (root / 'work' / case['sample_id'] / 'resolution.json').is_file():
                waiting = True
                continue
        out.append(case)
    out.sort(key=lambda c: (not c['selector'], c['n_units'], c['sample_id'], c['method']))
    return out, waiting


def same_rows(new, old):
    """Do two metric files hold the same metrics with the same value, status and number of units?"""
    def table(path):
        return {r['metric']: (r['status'], r['n_units'], float(r['value']) if r['value'] not in ('', 'nan') else None)
                for r in metric_rows(path)}
    return Path(new).is_file() and Path(old).is_file() and table(new) == table(old)


def same_resolution(root, case):
    chosen = root / 'work' / case['sample_id'] / 'resolution.json'
    return case['old_resolution'] is not None and chosen.is_file() and \
        abs(float(rescore.read(chosen)['resolution']) - float(case['old_resolution'])) < 1e-12


def reusable(root, case, selectors):
    """The stored rows of a case can be taken over when its slice keeps the stored resolution and the selecting
    method's fresh rows reproduce its stored ones."""
    if case['selector'] or not same_resolution(root, case):
        return False
    chosen = selectors[case['sample_id']]
    return state(root, chosen) == 'ok' and same_rows(case_dir(root, chosen) / 'metrics.csv',
                                                     Path(chosen['source_receipt']).with_name('metrics.csv'))


def reuse(root, case, modality_selector=None):
    """Take the stored overlay rows over (the note names the new selecting method) and write the receipt."""
    folder = case_dir(root, case)
    folder.mkdir(parents=True, exist_ok=True)
    source = Path(case['source_receipt']).with_name('metrics.csv')
    if rescore.sha256(source) != case['source_metrics_sha256']:
        raise RuntimeError(f'{source} changed after plan')
    selector = modality_selector or SELECTOR[case['modality']]
    with open(source, newline='') as handle:
        reader = csv.DictReader(handle)
        columns, rows = reader.fieldnames, list(reader)
    for row in rows:
        row['note'] = row['note'].replace('selected on REVISE', f'selected on {selector}')
    stage = folder / 'scoring.csv'
    with open(stage, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    stage.replace(folder / 'metrics.csv')
    rescore.write(folder / 'receipt.json', {
        'status': 'ok', 'argv': case['argv'], 'reused_from': case['source_receipt'],
        'reused_metrics_sha256': case['source_metrics_sha256'], 'scorer_sha256': case['source_scorer_sha256'],
        'reason': 'the slice keeps the resolution of the stored overlay and the selecting method reproduced its stored '
                  'rows; only the note names the new selecting method',
        'metric_file_sha256': rescore.sha256(folder / 'metrics.csv'), 'elapsed_seconds': 0.0,
        'host': os.uname().nodename, 'utc': rescore.now()})
    return 'ok'


def finish(root, case, status):
    """Keep the selecting method's scan, drop the per-unit table, complete the receipt."""
    folder = case_dir(root, case)
    detail = Path(cells.option(case['argv'], '--detail'))
    if (detail / 'resolution_grid.csv').is_file():
        shutil.copyfile(detail / 'resolution_grid.csv', folder / 'resolution_grid.csv')
    shutil.rmtree(detail, ignore_errors=True)
    record = rescore.read(folder / 'receipt.json')
    chosen = root / 'work' / case['sample_id'] / 'resolution.json'
    record.update({key: case[key] for key in ('sample_id', 'modality', 'method', 'selector', 'source_receipt',
                                              'source_receipt_sha256', 'source_metrics_sha256', 'old_resolution')})
    record.update(resolution_file=str(chosen),
                  resolution_sha256=rescore.sha256(chosen) if chosen.is_file() else None,
                  resolution=rescore.read(chosen)['resolution'] if chosen.is_file() else None)
    if status == 'ok' and same_resolution(root, case):       # same resolution as the stored overlay: same rows expected
        record['same_as_stored'] = same_rows(folder / 'metrics.csv', Path(case['source_receipt']).with_name('metrics.csv'))
    rescore.write(folder / 'receipt.json', record)
    return status


def run(args):
    import fcntl
    import tier1_sst_spot as spot
    root = args.root
    setup = rescore.read(root / 'setup.json')
    for name, digest in setup['scripts'].items():
        if rescore.sha256(root / 'scripts' / name) != digest:
            raise SystemExit(f'{name} changed after plan')
    manifest = rescore.read(root / 'manifest.json')['cases']
    selectors = {c['sample_id']: c for c in manifest if c['selector']}
    cases = [c for c in manifest
             if (not args.sample_id or c['sample_id'] in args.sample_id)
             and (not args.modality or c['modality'] in args.modality)
             and (not args.method or c['method'] in args.method)
             and args.min_units <= c['n_units'] <= args.max_units
             and (not args.selectors_only or c['selector'])]
    python, env = spot.local_env()
    env.update({name: str(args.threads) for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                                                     'NUMBA_NUM_THREADS')})
    if any(c['argv'][0] != python for c in cases):
        raise SystemExit('the manifest was planned for another interpreter')
    print(stamp(), 'RUN', len(cases), 'of', len(manifest), 'cases on', os.uname().nodename, flush=True)
    lock, taken = threading.Lock(), set()

    def worker():
        while True:
            held = None
            with lock:
                candidates, waiting = ready(root, cases, selectors, taken, args.retry_errors, dead)
                for case in candidates:
                    folder = case_dir(root, case)
                    folder.mkdir(parents=True, exist_ok=True)
                    handle = open(folder / '.lock', 'a')
                    try:
                        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:                   # another notebook has it
                        handle.close()
                        waiting = True
                        continue
                    if state(root, case) == 'ok':
                        handle.close()
                        continue
                    taken.add((case['sample_id'], case['method']))
                    held = (case, handle)
                    break
                if held is None and not waiting and not taken - done:
                    return
            if held is None:
                time.sleep(args.poll)
                continue
            case, handle = held
            label = f"{case['sample_id']} {case['method']}"
            try:
                start = time.monotonic()
                if args.reuse_equal_resolution and reusable(root, case, selectors):
                    status = finish(root, case, reuse(root, case))
                    print(stamp(), 'A1 reused', label, f"n={case['n_units']}", flush=True)
                else:
                    rescore.wait_for_memory(f'A1 {label}', args.min_free_gb)
                    status = finish(root, case, spot.run_scorer(case['argv'], case_dir(root, case), env))
                    print(stamp(), 'A1', status, label, f"n={case['n_units']}", f'{time.monotonic() - start:.0f}s',
                          flush=True)
            except Exception as exc:                         # a broken case must not stop the queue
                print(stamp(), 'A1 FAILED', label, f'{type(exc).__name__}: {exc}', flush=True)
            finally:
                handle.close()
                with lock:
                    done.add((case['sample_id'], case['method']))
                    if state(root, case) != 'ok':            # leave it for --retry-errors, not for this run
                        cases.remove(case)
                        if case['selector']:
                            dead.add(case['sample_id'])

    done, dead = set(), set()
    absent = sorted({c['sample_id'] for c in cases if not c['selector'] and selectors[c['sample_id']] not in cases
                     and state(root, selectors[c['sample_id']]) != 'ok'})
    if absent:
        print(stamp(), 'NOTE', len(absent), 'slices wait for a selecting method that this run does not score', flush=True)
    threads = [threading.Thread(target=worker) for _ in range(args.workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    states = [state(root, c) for c in manifest]
    print(stamp(), 'A1 DONE', {s: states.count(s) for s in ('ok', 'error', 'todo')}, flush=True)


# ---------------------------------------------------------------- collect
def long_rows(case, metrics, source):
    return [dict(modality=case['modality'], sample_id=case['sample_id'], platform=r.get('platform', ''),
                 method=case['method'], metric=r['metric'], status=r['status'], value=r['value'], n_units=r['n_units'],
                 note=r['note'], level='cell', source=source) for r in metric_rows(metrics)]


def collect(args):
    root, out = args.root, args.out
    manifest = rescore.read(root / 'manifest.json')['cases']
    source_tag = rescore.read(root / 'setup.json').get('source', SOURCE)
    new, old, runs, chosen, grids = [], [], [], [], []
    for case in manifest:
        folder = case_dir(root, case)
        status = state(root, case)
        record = rescore.read(folder / 'receipt.json') if (folder / 'receipt.json').is_file() else {}
        runs.append(dict(sample_id=case['sample_id'], modality=case['modality'], method=case['method'],
                         selector=case['selector'], n_units=case['n_units'], status=record.get('status', status),
                         state=status, resolution=record.get('resolution'), old_resolution=case['old_resolution'],
                         elapsed_seconds=record.get('elapsed_seconds'), old_elapsed_seconds=case['old_elapsed_seconds'],
                         host=record.get('host'), utc=record.get('utc'), scorer_sha256=record.get('scorer_sha256'),
                         reused=bool(record.get('reused_from')), same_as_stored=record.get('same_as_stored'),
                         metric_file_sha256=record.get('metric_file_sha256'),
                         source_metrics_sha256=case['source_metrics_sha256']))
        old += long_rows(case, Path(case['source_receipt']).with_name('metrics.csv'), 'cluster')
        if status != 'ok':
            continue
        new += long_rows(case, folder / 'metrics.csv', source_tag)
        if case['selector']:
            record = rescore.read(root / 'work' / case['sample_id'] / 'resolution.json')
            scan = metric_rows(folder / 'resolution_grid.csv')
            grids += [dict(sample_id=case['sample_id'], modality=case['modality'], method=case['method'], **r)
                      for r in scan]
            row = dict(sample_id=case['sample_id'], modality=case['modality'], selector=record['method'],
                       resolution=record['resolution'], clusters=record['clusters'], level1_types=record['level1_types'],
                       n_units=record['n_units'], selection=record['selection'], grid=json.dumps(record['grid']),
                       old_resolution=case['old_resolution'])
            for r in scan:
                tag = f"{float(r['resolution']):g}"
                row.update({f'ARI_{tag}': r['ARI'], f'NMI_{tag}': r['NMI'], f'clusters_{tag}': r['clusters']})
            row['ari_only_resolution'] = float(max(scan, key=lambda r: (float(r['ARI']), -float(r['resolution'])))['resolution'])
            chosen.append(row)
    write_table(out / 'long.csv', new, LONG)
    write_table(out / 'old_long.csv', old, LONG)
    write_table(out / 'runs.csv', runs)
    write_table(out / 'resolution.csv', chosen)
    write_table(out / 'raw_resolution_grid.csv', grids)
    write_table(out / 'revise_resolution_grid_old.csv', revise_grid_rows(manifest))
    shutil.copyfile(root / 'setup.json', out / 'setup.json')
    counts = {s: sum(r['state'] == s for r in runs) for s in ('ok', 'error', 'todo')}
    print('COLLECTED', counts, len(new), 'rows,', len(chosen), 'resolutions ->', out, flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('plan')
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--restage', action='store_true', help='accept staged scripts that differ from setup.json')
    p.set_defaults(func=plan)
    for q in (p, sub.add_parser('preview')):
        q.add_argument('--grid', type=float, nargs='+', help=f'candidate resolutions (default {GRID})')
        q.add_argument('--source-tag', help=f'source column of the new rows (default {SOURCE})')
        q.add_argument('--previous', type=Path, help='root of an earlier version whose receipts are the stored overlays')
    p = sub.choices['preview']
    p.add_argument('--out', type=Path, required=True)
    p.set_defaults(func=preview)
    p = sub.add_parser('run')
    p.add_argument('--sample-id', nargs='*', default=[])
    p.add_argument('--modality', nargs='*', default=[])
    p.add_argument('--method', nargs='*', default=[])
    p.add_argument('--min-units', type=int, default=0)
    p.add_argument('--max-units', type=int, default=10 ** 12)
    p.add_argument('--selectors-only', action='store_true')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--threads', type=int, default=8)
    p.add_argument('--min-free-gb', type=float, default=60)
    p.add_argument('--poll', type=float, default=60)
    p.add_argument('--retry-errors', action='store_true')
    p.add_argument('--reuse-equal-resolution', action='store_true',
                   help='take the stored rows over where the slice keeps its stored resolution (see the module text)')
    p.set_defaults(func=run)
    p = sub.add_parser('collect')
    p.add_argument('--out', type=Path, required=True)
    p.set_defaults(func=collect)
    for p in sub.choices.values():
        p.add_argument('--root', type=Path, default=ROOT)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == '__main__':
    main()
