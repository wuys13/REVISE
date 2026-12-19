"""Rescore Tier 1 under the frozen A1 resolution protocol in a new, isolated QZ root.

  setup  Build <root>: scripts/ (scorer copies + pathway_evaluator.py), pkg/revise (scorer package snapshot),
         baseline_recipes.json + baseline_provenance.csv (every non-built-in method of every slice), and one work
         folder per slice holding the cohort inventory, deployment.json and that slice's recipes.
  score  Run tier1_full_slice.py --resolution-protocol on chosen slices, one driver per slice work folder, with the
         deployment settings of the 2026-12 scoring runs (prepared baselines only, deferred C4, exact silhouettes).
         A slice starts only with --min-free-gb of container memory headroom; --local-env runs the scorer from local disk.
         --follow-modality scores each slice of a modality once none of its method outputs is still on its way
         (shared between notebooks by a cluster-wide lock per slice); --refresh-every rebuilds the registry meanwhile.
  restage  Install updated scorer files, record the change, and set aside scores made with the previous files.
  cluster  Rescore A1 and B3-B5 of every scored slice-method on the connected protocol graph (overlay).
  c4     Run the deferred C4 scores (tier1_c4_pass.run_one) of all work folders as core scoring writes them;
         --reuse-published copies a published C4-only result instead when inputs, options and C4 code are the same.

Method sources (setup):
  * Tangram, uniPort, moscot (Level1-assisted), SPLIT: the published repair (tier1_verified_repairs_20261130T0350Z):
    the core case named in publication/detail_index.csv, whose receipt.json records the scored input
    (input_path, baseline_receipt, --embedding-key). SPLIT from the hST gap-fill registry where present.
  * moscot-strict: tier1_moscot_strict_20261207/baseline_recipes.json.
  * ResolVI (expression export) and Proseg (bin input): tier1_hst_gapfill_20261207/baseline_recipes.json.
  * TESLA, iStar: tier1_sst_image_20261207b runs with status ok; Spotiphy: tier1_sst_spotiphy_20261207b runs with
    status ok, except slices whose nuclear segmentation put a nucleus in fewer than 1% of spots (reported n/a).
A method without a usable source gets an entry whose output does not exist; tier1_full_slice reports it n/a with
the reason in the path name. Nothing under the source roots is modified.
Runs with the notebook's python3 (standard library only); `score` starts the scorer interpreter given in --python.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
COHORT = R / 'tier1_full_slice_evaluation_20261126T110525Z'
PUBLICATION = R / 'tier1_verified_repairs_20261130T0350Z' / 'publication'
GAPFILL = R / 'tier1_hst_gapfill_20261207'
MOSCOT_STRICT = R / 'tier1_moscot_strict_20261207'
SST_IMAGE = R / 'tier1_sst_image_20261207b'
SST_SPOTIPHY = R / 'tier1_sst_spotiphy_20261207b'
PATHWAY_EVALUATOR = R / 'tier1_resources_20261207' / 'pathway_evaluator.py'
INVENTORY = ('before-after-counts.csv', 'reconstructed-receipt.json', 'xenium-crc-alltypes-counts.csv',
             'xenium-crc-alltypes-run.json')
INDEX_SHA256 = '843c26751a1511e990eee291d540ab498f2b8501a54a3e78b30f9169a214116e'
BUILT_IN = {'Raw', 'REVISE', 'type-mean', 'kNN', 'Gaussian'}
METHODS = {
    'iST': ('Raw', 'REVISE', 'type-mean', 'Tangram', 'moscot-strict', 'uniPort', 'moscot'),
    'hST': ('Raw', 'REVISE', 'type-mean', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg'),
    'sST': ('Raw', 'REVISE', 'type-mean', 'TESLA', 'iStar', 'Spotiphy'),
}
SPOTIPHY_MIN_NUCLEATED_SPOT_FRACTION = 0.01
SCORER_FILES = ('tier1_full_slice.py', 'tier1_metrics.py', 'tier1_gpu.py')


def now():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, data):
    path = Path(path)
    stage = path.with_name(path.name + '.next')
    stage.write_text(json.dumps(data, indent=2) + '\n')
    stage.replace(path)


def slices():
    rows = list(csv.DictReader(open(COHORT / 'before-after-counts.csv', encoding='utf-8-sig')))
    return {row['sample_id']: row['modality'] for row in rows}


def missing_output(root, sid, method, reason):
    """An entry whose output does not exist: tier1_full_slice reports the method n/a with this path in the note."""
    safe = ''.join(c if c.isalnum() or c in '-_.' else '_' for c in reason)[:150]
    return dict(output=str(root / 'unavailable' / sid / method / f'NA_{safe}'), record=None, embedding_key=None)


def published_cases():
    cases = {}
    with open(PUBLICATION / 'detail_index.csv') as handle:
        for row in csv.DictReader(handle):
            cases[(row['sample_id'], row['method'])] = (Path(row['metrics_csv']), Path(row['core_case']) if row['core_case'] else None)
    return cases


def published_ok(metrics_csv):
    with open(metrics_csv) as handle:
        return any(row['status'] == 'ok' for row in csv.DictReader(handle))


def from_publication(cases, sid, method):
    metrics_csv, case = cases.get((sid, method), (None, None))
    if metrics_csv is None or not metrics_csv.is_file() or not published_ok(metrics_csv):
        return None, 'no ok metric in the published repair'
    receipt = case / 'receipt.json' if case else None
    if receipt is None or not receipt.is_file():
        return None, f'published core case has no receipt ({case})'
    data = read(receipt)
    argv = data.get('argv', [])
    embedding = argv[argv.index('--embedding-key') + 1] if '--embedding-key' in argv else None
    output = Path(data['input_path'])
    if not output.is_file():
        return None, f'published input missing: {output}'
    record = data.get('baseline_receipt')
    if record and (not Path(record).is_file() or read(record).get('status') != 'ok'):
        record = None      # receipts of prepared baselines are not always run records; the output was scored as is
    return dict(output=str(output), record=record, embedding_key=embedding,
                source=f'published core case {case}', published_receipt=str(receipt)), 'publication'


def from_registry(path, sid, method):
    if not path.is_file():
        return None, f'registry missing: {path}'
    entry = read(path).get(sid, {}).get(method)
    if entry is None:
        return None, f'not in {path.parent.name}'
    record = entry.get('record')
    if record and read(record).get('status') != 'ok':
        return None, f'run record not ok: {record}'
    if not Path(entry['output']).is_file():
        return None, f'output missing: {entry["output"]}'
    extra = {k: entry[k] for k in ('input_tier', 'segmentation_um_per_px', 'image_um_per_px') if entry.get(k) is not None}
    return dict(output=entry['output'], record=record, embedding_key=entry.get('embedding_key'),
                source=str(path), **extra), path.parent.name


def spotiphy_entry(sid):
    run = SST_SPOTIPHY / 'runs' / sid / 'Spotiphy'
    rec_path = run / 'run_record.json'
    if not rec_path.is_file():
        return None, 'no Spotiphy run (no public image for this slice)'
    rec = read(rec_path)
    if rec.get('status') != 'ok':
        return None, f'Spotiphy run status {rec.get("status")}'
    spots, nucleated = rec.get('n_spots'), rec.get('n_nuclei_in_spots')
    spots_with = (spots or 0) - (rec.get('spots_without_nuclei') or 0)
    fraction = spots_with / spots if spots else None
    if fraction is not None and fraction < SPOTIPHY_MIN_NUCLEATED_SPOT_FRACTION:
        return None, (f'nuclear segmentation found nuclei in {100 * fraction:.1f}% of spots (< 1%); '
                      f'{nucleated} nuclei on a {rec.get("image_um_per_px")} um/px image')
    return dict(output=rec['output'], record=str(rec_path), embedding_key=None, source=str(rec_path),
                input_tier=rec.get('input_tier'), segmentation_um_per_px=rec.get('segmentation_um_per_px'),
                image_um_per_px=rec.get('image_um_per_px'), nucleated_spot_fraction=fraction), 'tier1_sst_spotiphy_20261207b'


def image_entry(sid, method):
    rec_path = SST_IMAGE / 'runs' / sid / method / 'run_record.json'
    if not rec_path.is_file():
        pre = {r['sample_id']: r for r in read(SST_IMAGE / 'preflight.json')}.get(sid, {})
        if pre.get('status') == 'unavailable':
            return None, pre.get('reason', 'no image')
        return None, f'{method} not finished yet'
    rec = read(rec_path)
    if rec.get('status') != 'ok':
        return None, f'{method} run status {rec.get("status")}'
    output = rec.get('output') or str(rec_path.parent / 'reconstructed.h5ad')
    return dict(output=output, record=str(rec_path), embedding_key=None, source=str(rec_path),
                input_tier=rec.get('input_tier'), image_um_per_px=rec.get('image_um_per_px'),
                adopted=bool(rec.get('adopted'))), 'tier1_sst_image_20261207b'


def build_registry(root):
    cases = published_cases()
    registry, provenance = {}, []
    for sid, modality in sorted(slices().items()):
        for method in METHODS[modality]:
            if method in BUILT_IN:
                continue
            if method in ('Tangram', 'uniPort', 'moscot'):
                entry, how = from_publication(cases, sid, method)
            elif method == 'moscot-strict':
                entry, how = from_registry(MOSCOT_STRICT / 'baseline_recipes.json', sid, method)
            elif method in ('ResolVI', 'Proseg'):
                entry, how = from_registry(GAPFILL / 'baseline_recipes.json', sid, method)
            elif method == 'SPLIT':
                entry, how = from_registry(GAPFILL / 'baseline_recipes.json', sid, method)
                if entry is None:
                    entry, how = from_publication(cases, sid, method)
            elif method == 'Spotiphy':
                entry, how = spotiphy_entry(sid)
            else:
                entry, how = image_entry(sid, method)
            if entry is None:
                reason = how
                entry, how = missing_output(root, sid, method, reason), 'unavailable'
                entry['reason'] = reason
            registry.setdefault(sid, {})[method] = entry
            out = Path(entry['output'])
            provenance.append(dict(sample_id=sid, modality=modality, method=method, source=how,
                                   output=str(out), output_bytes=out.stat().st_size if out.is_file() else '',
                                   output_mtime_ns=out.stat().st_mtime_ns if out.is_file() else '',
                                   record=entry.get('record') or '', embedding_key=entry.get('embedding_key') or '',
                                   input_tier=entry.get('input_tier') or '', reason=entry.get('reason', '')))
    return registry, provenance


def setup(args):
    root = args.root
    if (root / 'setup.json').is_file() and not args.refresh_registry:
        raise SystemExit(f'{root} is already set up; use --refresh-registry to rebuild only the method registry')
    if sha256(COHORT / 'reconstructed-receipt.json') != INDEX_SHA256:
        raise SystemExit('registered cohort inventory changed')
    root.mkdir(parents=True, exist_ok=True)
    here = Path(__file__).resolve().parent
    if not args.refresh_registry:
        scripts = root / 'scripts'
        scripts.mkdir(exist_ok=True)
        for name in SCORER_FILES:
            shutil.copy2(here / name, scripts / name)
        shutil.copy2(PATHWAY_EVALUATOR, scripts / 'pathway_evaluator.py')
        package = root / 'pkg'
        shutil.copytree(COHORT / 'revise', package / 'revise', ignore=shutil.ignore_patterns('__pycache__'))
        patched = here / 'biological_metrics.py'
        if patched.is_file():                       # memory-streaming Moran's I / sparse type-mean (same values)
            shutil.copy2(patched, package / 'revise' / 'analysis' / 'biological_metrics.py')
        deployment = read(COHORT / 'deployment.json')
        deployment.update(scope='Tier 1 rescoring under the A1 resolution protocol (REVISE-selected Leiden resolution)',
                          package_root=str(package), created_utc=now())
        write(root / 'deployment.json', deployment)
        record = dict(created_utc=now(), cohort=str(COHORT), input_index_sha256=INDEX_SHA256,
                      scripts={p.name: sha256(p) for p in sorted(scripts.iterdir()) if p.is_file()},
                      package_biological_metrics_sha256=sha256(package / 'revise/analysis/biological_metrics.py'),
                      cohort_biological_metrics_sha256=sha256(COHORT / 'revise/analysis/biological_metrics.py'),
                      setup_script_sha256=sha256(Path(__file__)))
        write(root / 'setup.json', record)
    write_registry(root)


def write_registry(root):
    """(Re)build the method registry. Safe while slices are being scored: a work folder file is rewritten only when
    its content changes, and a slice whose recipes change after its scoring started is reported (not rescored)."""
    import fcntl
    with open(root / '.registry.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)              # cluster-wide on the shared filesystem
        registry, provenance = build_registry(root)
        write(root / 'baseline_recipes.json', registry)
        staged = root / 'baseline_provenance.csv.next'
        with open(staged, 'w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(provenance[0]))
            writer.writeheader()
            writer.writerows(provenance)
        staged.replace(root / 'baseline_provenance.csv')
        changed, late = [], []
        for sid, recipes in registry.items():
            work = root / 'work' / sid
            work.mkdir(parents=True, exist_ok=True)
            for name in INVENTORY:
                if not (work / name).is_file() or sha256(work / name) != sha256(COHORT / name):
                    shutil.copy2(COHORT / name, work / name)
            if not (work / 'deployment.json').is_file() or sha256(work / 'deployment.json') != sha256(root / 'deployment.json'):
                shutil.copy2(root / 'deployment.json', work / 'deployment.json')
            target = work / 'baseline_recipes.json'
            if not target.is_file() or read(target) != {sid: recipes}:
                write(target, {sid: recipes})
                changed.append(sid)
                if (work / 'scoring_argv.json').is_file():
                    late.append(sid)
        counts = {}
        for row in provenance:
            key = f"{row['modality']}/{row['method']}/{row['source'] if row['source'] == 'unavailable' else 'ok'}"
            counts[key] = counts.get(key, 0) + 1
        record = read(root / 'setup.json')
        record.update(registry_built_utc=now(), registry_sha256=sha256(root / 'baseline_recipes.json'),
                      registry_counts=counts)
        record.setdefault('registry_refreshes', []).append(dict(
            utc=now(), script_sha256=sha256(Path(__file__)), changed=changed, changed_after_scoring_started=late))
        write(root / 'setup.json', record)
    print('REGISTRY', len(changed), 'work folders updated', json.dumps(counts, sort_keys=True), flush=True)
    if late:
        print('REGISTRY WARNING recipes changed after scoring started:', ' '.join(late), flush=True)


def waiting_reason(reason):
    """A missing method output that will still arrive (run in progress or not yet recorded ok)."""
    return reason.endswith('not finished yet') or any(reason.startswith(f'{m} run status') for m in ('TESLA', 'iStar', 'Spotiphy'))


def slice_states(root, modality):
    """{sample_id: [waiting methods]} for one modality, from the current provenance table."""
    states = {}
    with open(root / 'baseline_provenance.csv', newline='') as handle:
        for row in csv.DictReader(handle):
            if row['modality'] == modality:
                waiting = states.setdefault(row['sample_id'], [])
                if row['source'] == 'unavailable' and waiting_reason(row['reason']):
                    waiting.append(row['method'])
    return states


def tree_manifest(path):
    files = total = 0
    for base, _, names in os.walk(path):
        for name in names:
            full = os.path.join(base, name)
            if not os.path.islink(full):
                files += 1
                total += os.path.getsize(full)
    return dict(files=files, bytes=total)


def localize(local, python, optional, package):
    """Copy the scorer venv, the optional dependencies and the package snapshot to the notebook's local disk once:
    imports from the shared filesystem take minutes for every fresh scoring interpreter. Returns the local paths."""
    local = Path(local)
    local.mkdir(parents=True, exist_ok=True)
    venv = Path(os.path.realpath(Path(python).parent.parent))
    sources = {'venv': venv, 'optional': Path(optional), 'package': Path(package)}
    with open(local / '.localize.lock', 'a') as lock:
        import fcntl
        fcntl.flock(lock, fcntl.LOCK_EX)
        for name, source in sources.items():
            dest, marker = local / name, local / f'.{name}.json'
            want = dict(source=str(source), **tree_manifest(source))
            if marker.is_file() and read(marker) == want and dest.exists():
                continue
            if dest.exists():
                shutil.rmtree(dest)
            subprocess.run(['cp', '-a', str(source), str(dest)], check=True)
            got = tree_manifest(dest)
            if got != {k: want[k] for k in ('files', 'bytes')}:
                raise SystemExit(f'local copy of {source} differs: {got} vs {want}')
            write(marker, want)
            print('LOCALIZED', name, source, want['files'], 'files', round(want['bytes'] / 1e9, 2), 'GB', flush=True)
    return str(local / 'venv' / 'bin' / Path(python).name), str(local / 'optional'), str(local / 'package')


def headroom_gb():
    try:
        limit = Path('/sys/fs/cgroup/memory.max').read_text().strip()
        used = int(Path('/sys/fs/cgroup/memory.current').read_text())
        return (int(limit) - used) / 1e9 if limit != 'max' else float('inf')
    except (OSError, ValueError):
        return float('inf')


def restage(args):
    """Install updated scorer files into <root>/scripts, record old and new SHA-256 with the reason, and move the
    detail folders of already scored slices aside (they were scored by the previous files)."""
    root = args.root
    record = read(root / 'setup.json')
    here = Path(__file__).resolve().parent
    change = dict(utc=now(), reason=args.reason, files={}, set_aside={})
    for name in args.file:
        source, target = here / name, root / 'scripts' / name
        change['files'][name] = dict(before=record['scripts'].get(name), after=sha256(source))
        shutil.copy2(source, target)
        record['scripts'][name] = sha256(target)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    for sid in args.set_aside or []:
        work = root / 'work' / sid
        for name in ('detail', 'metrics_long.csv', 'metrics_by_sample.csv', 'scores_by_modality.csv', 'scoring_done.json'):
            if (work / name).exists():
                moved = work / f'superseded_{stamp}' / name
                moved.parent.mkdir(exist_ok=True)
                (work / name).replace(moved)
                change['set_aside'].setdefault(sid, []).append(str(moved))
    if args.cluster_scorer:
        target = root / CLUSTER_SCORER_DIR / 'tier1_metrics.py'
        target.parent.mkdir(exist_ok=True)
        shutil.copy2(here / 'tier1_metrics.py', target)
        record['cluster_scorer'] = dict(path=str(target), sha256=sha256(target), utc=now(), reason=args.reason)
        change['cluster_scorer'] = record['cluster_scorer']
    record.setdefault('script_changes', []).append(change)
    write(root / 'setup.json', record)
    print('RESTAGED', json.dumps(change), flush=True)


def scorer_env(args):
    """Verify the installed scorer files and return (python, optional, package, deployment, env)."""
    root = args.root
    setup_record = read(root / 'setup.json')
    for name, digest in setup_record['scripts'].items():
        if sha256(root / 'scripts' / name) != digest:
            raise SystemExit(f'{name} changed after setup')
    deployment = read(root / 'deployment.json')
    python, optional, package = args.python, deployment['optional_dependency_directory'], deployment['package_root']
    if args.local_env:
        python, optional, package = localize(args.local_env, args.python, optional, package)
    env = dict(os.environ, PYTHONPATH=optional, NUMPY_MADVISE_HUGEPAGE='0',
               REVISE_TIER1_PACKAGE_ROOT=package, MPLBACKEND='Agg',
               OPENBLAS_NUM_THREADS='8', OMP_NUM_THREADS='8', MKL_NUM_THREADS='8', NUMBA_NUM_THREADS='8')
    return python, optional, package, deployment, env


def wait_for_memory(label, min_free_gb):
    waited = 0
    while headroom_gb() < min_free_gb:                  # the notebook's memory limit is shared with other jobs
        if waited % 6 == 0:
            print(f'MEMORY WAIT {label}: {headroom_gb():.0f} GB free < {min_free_gb} GB', flush=True)
        time.sleep(300)
        waited += 1


def score(args):
    """Score the --sample-id slices, or with --follow-modality every slice of that modality as soon as none of its
    method outputs is still on its way. Following drivers on several notebooks share the work: a slice is taken under
    a cluster-wide lock on its work folder and skipped once scoring_done.json exists. --refresh-every rebuilds the
    registry on this notebook (run it on one notebook only)."""
    import fcntl
    root = args.root
    if bool(args.sample_id) == bool(args.follow_modality):
        raise SystemExit('give either --sample-id or --follow-modality')
    python, optional, package, deployment, env = scorer_env(args)
    queue = list(args.sample_id or [])
    lock = threading.Lock()
    refreshed = [0.0]

    def one(sid):
        work = root / 'work' / sid
        argv = [python, '-u', str(root / 'scripts' / 'tier1_full_slice.py'), '--project', str(R), '--out', str(work),
                '--gmt', deployment['gmt'], '--cellphonedb', deployment['cellphonedb'], '--workers', '1',
                '--isolate-scoring', '--reuse-silhouette-distances', '--defer-c4', '--prepared-only',
                '--method-workers', str(args.method_workers), '--exact-threads', str(args.exact_threads),
                '--resolution-protocol', '--sample-id', sid]
        write(work / 'scoring_argv.json', {'argv': argv, 'host': os.uname().nodename, 'started_utc': now(),
                                           'source_python': args.python, 'package_root': package,
                                           'optional_dependency_directory': optional,
                                           'recipes_sha256': sha256(work / 'baseline_recipes.json')})
        print(f'SCORING START {sid}', flush=True)
        with (work / 'driver.log').open('a') as log:
            process = subprocess.Popen(argv, cwd=R, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for line in process.stdout:
                log.write(line)
                log.flush()
                if line.startswith(('START', 'DONE', 'ERROR', 'REUSE', 'SLICE ERROR', 'PREPARED', 'BASELINE')):
                    print(f'{sid.split("__")[-1]} {line.rstrip()[:240]}', flush=True)
            code = process.wait()
        write(work / 'scoring_done.json', {'exit': code, 'completed_utc': now()})
        print(f'SCORING END {sid} exit {code}', flush=True)

    def next_followed():
        """Take the next ready, unscored slice of the followed modality: (sid, held lock), 'wait', or None when all
        slices of the modality are scored."""
        if args.refresh_every and time.monotonic() - refreshed[0] > 60 * args.refresh_every:
            write_registry(root)
            refreshed[0] = time.monotonic()
        states = slice_states(root, args.follow_modality)
        pending = [sid for sid in sorted(states) if not (root / 'work' / sid / 'scoring_done.json').is_file()]
        if not pending:
            return None
        for sid in pending:
            if states[sid]:
                continue
            handle = open(root / 'work' / sid / '.scoring.lock', 'a')
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                handle.close()
                continue
            if (root / 'work' / sid / 'scoring_done.json').is_file():
                handle.close()
                continue
            return sid, handle
        return 'wait'

    def worker():
        while True:
            held = None
            with lock:
                if args.follow_modality:
                    item = next_followed()
                    if item is None:
                        return
                    if item != 'wait':
                        sid, held = item
                else:
                    if not queue:
                        return
                    sid = queue.pop(0)
                if held is not None or not args.follow_modality:
                    wait_for_memory(sid, args.min_free_gb)
            if args.follow_modality and held is None:
                time.sleep(300)                             # nothing ready: method outputs still on their way
                continue
            try:
                one(sid)
            finally:
                if held is not None:
                    held.close()
            time.sleep(120)                                 # let the slice's memory ramp before the next gate check

    count = args.slices_at_once if args.follow_modality else min(args.slices_at_once, len(queue))
    threads = [threading.Thread(target=worker) for _ in range(count)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    print('SCORING ALL DONE', flush=True)


# Old C4-only scorers whose C4 code path (native_cellphonedb, c4_ligand_receptor, score_c4, the c4_only branch of
# compute_slice_metrics and its helpers) equals the current scorer's apart from unused keyword parameters; checked
# 2026-12-09, and every rescored C4 of tier1_verified_repairs_20261130T0350Z reproduced its published value exactly.
C4_REUSABLE_SCORERS = {
    'f37d834c0c5a437ed7e429c4fec1479ea6c9d81c085a93b305b5c136e1d5863b',
    '5b2d4b7f6a406cabcd0327d48a4b6e265c25555f1f71c7b2382cce82c2b4e6ed',
    '58dadb7bb8967347f05c87c7b49ae31017861238515295870a1af6e28f4a5def',
    'f305a1b8f0f53f9eea091c01ef594feed0e64ad8bac4d0cd7681919dcf78eb01',
}
# Options the C4-only branch reads; everything else (gene axis, resolution, markers, gene sets) does not touch C4.
C4_OPTIONS = ('--sample-id', '--platform', '--modality', '--method', '--raw', '--adata', '--positions', '--scale',
              '--raw-scale', '--label-col', '--units-from', '--embedding-key', '--seed', '--species', '--cellphonedb')
C4_FLAGS = ('--full-slice',)


def c4_options(argv):
    found = {flag: flag in argv for flag in C4_FLAGS}
    for option in C4_OPTIONS:
        found[option] = argv[argv.index(option) + 1] if option in argv else None
    return found


def csv_rows(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle))


class C4Reuse:
    """Find the published C4-only result of the same slice-method and accept it when the inputs, the C4 options and
    the scorer code are the same as for the pending score."""
    IDENTITY = ('sample_id', 'modality', 'platform', 'method', 'metric')

    def __init__(self, root):
        self.cases = {(r['sample_id'], r['method']): Path(r['core_case'])
                      for r in csv_rows(PUBLICATION / 'detail_index.csv')}
        self.parallel_sha = sha256(root / 'scripts' / 'tier1_c4_parallel.py')
        self.scorer_sha = sha256(root / 'scripts' / 'tier1_metrics.py')

    def old_receipt(self, sid, method):
        case = self.cases.get((sid, method))
        if case is None or not (case / 'receipt.json').is_file():
            return None, 'no published core case'
        signature = read(case / 'receipt.json').get('signature')
        candidates = [case / 'c4' / str(signature) / 'receipt.json']
        if (case / 'metrics.csv').is_file():
            candidates.append(PUBLICATION.parent / 'c4' / sha256(case / 'metrics.csv') / sid / method / 'c4' /
                              str(signature) / 'receipt.json')
        for path in candidates:
            if path.is_file():
                return path, ''
        return None, 'published C4 was not a separate C4-only run'

    def check(self, marker):
        """(old receipt path, old metrics path) when reusable, else (None, reason)."""
        sid, method = marker.parent.parent.name, marker.parent.name
        core = read(marker.with_name('receipt.json'))
        path, why = self.old_receipt(sid, method)
        if path is None:
            return None, why
        old = read(path)
        argv = old.get('argv') or []
        if '--c4-only' not in argv:
            return None, 'old C4 was not C4-only'
        if old.get('scorer_sha256') not in C4_REUSABLE_SCORERS:
            return None, f'old scorer {str(old.get("scorer_sha256"))[:12]} not checked'
        sibling = Path(argv[1]).with_name('tier1_c4_parallel.py')
        if not sibling.is_file() or sha256(sibling) != self.parallel_sha:
            return None, 'old tier1_c4_parallel.py differs'
        if old.get('inputs') != core.get('c4_inputs'):
            return None, 'C4 inputs differ'
        if c4_options(argv) != c4_options(core['argv']):
            return None, 'C4 options differ'
        rows = csv_rows(path.with_name('metrics.csv'))
        pending = [r for r in csv_rows(marker.with_name('metrics.csv')) if r['metric'] == 'C4_ligand_receptor']
        if len(rows) != 1 or len(pending) != 1 or any(rows[0][k] != pending[0][k] for k in self.IDENTITY):
            return None, 'result identity differs'
        if rows[0]['status'] not in ('ok', 'n/a'):
            return None, f'old status {rows[0]["status"]}'
        if sha256(path.with_name('metrics.csv')) != old.get('metric_file_sha256'):
            return None, 'old C4 table does not match its receipt'
        return (path, path.with_name('metrics.csv')), ''

    def apply(self, marker, threads):
        """Write the reused result where tier1_c4_pass.run_one would write it. True when reused."""
        found, why = self.check(marker)
        if found is None:
            return False, why
        path, table = found
        core = read(marker.with_name('receipt.json'))
        directory = marker.parent / 'c4' / core['signature']
        directory.mkdir(parents=True, exist_ok=True)
        argv = [arg for arg in core['argv'] if arg != '--defer-c4']
        for flag, value in {'--out': str(directory / 'scoring.csv'), '--detail': str(directory)}.items():
            argv[argv.index(flag) + 1] = value
        argv.extend(['--c4-only', '--c4-threads', str(threads)])
        shutil.copy2(table, directory / 'metrics.csv.next')
        (directory / 'metrics.csv.next').replace(directory / 'metrics.csv')
        write(directory / 'receipt.json', {
            'argv': argv, 'core_signature': core['signature'], 'core_metric_sha256': core['metric_file_sha256'],
            'metric_file_sha256': sha256(directory / 'metrics.csv'), 'inputs': core['c4_inputs'],
            'scorer_sha256': self.scorer_sha, 'threads': threads, 'elapsed_seconds': 0.0,
            'reused_from': {'receipt': str(path), 'receipt_sha256': sha256(path), 'metrics': str(table),
                            'scorer_sha256': read(path)['scorer_sha256'], 'utc': now(),
                            'checks': 'same C4 inputs, C4 options, checked scorer and tier1_c4_parallel.py'}})
        return True, ''


def c4(args):
    """Run the deferred C4 (CellPhoneDB) scores of every work folder as core scoring writes them, using the scorer's
    tier1_c4_pass.run_one under a cluster-wide lock per slice-method, so C4 drivers on several notebooks share the
    queue. Stops once every slice has finished core scoring and no C4 score is left to run."""
    import fcntl
    root = args.root
    for name in ('tier1_c4_pass.py', 'tier1_c4_parallel.py'):
        if name not in read(root / 'setup.json')['scripts']:
            raise SystemExit(f'{name} is not installed in {root / "scripts"} (restage it first)')
    python, optional, package, deployment, env = scorer_env(args)
    env.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
    runner = ('import sys; from pathlib import Path; sys.path.insert(0, sys.argv[1]); '
              'from tier1_c4_pass import run_one; run_one(Path(sys.argv[2]), int(sys.argv[3]))')
    lock = threading.Lock()
    taken = set()
    reuse = C4Reuse(root) if args.reuse_published else None

    def todo():
        found = []
        for marker in sorted(root.glob('work/*/detail/*/*/c4_pending.json')):
            signature = read(marker)['signature']
            if (marker, signature) in taken or (marker.parent / 'c4' / signature / 'receipt.json').is_file():
                continue
            found.append((marker, signature))
        return found

    def finished():
        return all((work / 'scoring_done.json').is_file() for work in (root / 'work').iterdir() if work.is_dir())

    def worker():
        while True:
            held = None
            with lock:
                for marker, signature in todo():
                    handle = open(marker.parent / '.c4.lock', 'a')
                    try:
                        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        handle.close()
                        continue
                    if (marker.parent / 'c4' / signature / 'receipt.json').is_file():
                        handle.close()
                        continue
                    taken.add((marker, signature))
                    held = (marker, handle)
                    break
                if held is None and finished() and not todo():
                    return
            if held is None:
                time.sleep(300)
                continue
            marker, handle = held
            try:
                if reuse is not None:
                    try:
                        reused, why = reuse.apply(marker, args.threads)
                    except (OSError, ValueError, KeyError) as exc:
                        reused, why = False, f'reuse check failed ({type(exc).__name__}: {exc})'
                    name = f'{marker.parent.parent.name} {marker.parent.name}'
                    if reused:
                        print(time.strftime('%H:%M:%S'), 'C4 REUSED', name, flush=True)
                        continue
                    print(time.strftime('%H:%M:%S'), 'C4 COMPUTE', name, '-', why, flush=True)
                wait_for_memory(f'C4 {marker.parent.parent.name} {marker.parent.name}', args.min_free_gb)
                with (root / 'work' / marker.parent.parent.name / 'c4_driver.log').open('a') as log:
                    process = subprocess.run([python, '-c', runner, str(root / 'scripts'), str(marker), str(args.threads)],
                                             cwd=R, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                    log.write(process.stdout)
                for line in process.stdout.splitlines():
                    if line.startswith('C4 '):
                        print(time.strftime('%H:%M:%S'), line, flush=True)
                if process.returncode:
                    print(f'C4 DRIVER ERROR {marker} exit {process.returncode}: {process.stdout[-400:]}', flush=True)
            finally:
                handle.close()
            time.sleep(60)

    threads = [threading.Thread(target=worker) for _ in range(args.workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    print('C4 ALL DONE', flush=True)


CLUSTER_SCORER_DIR = 'scripts_cluster'


def cluster_argv(core_argv, scorer, overlay, resolution_file):
    """The core scorer command, turned into the A1/B3-B5 overlay command (--cluster-only)."""
    argv, skip = [], 0
    for i, arg in enumerate(core_argv):
        if skip:
            skip -= 1
            continue
        if arg in ('--defer-c4', '--reuse-silhouette-distances'):
            continue
        if arg in ('--exact-threads', '--c4-threads'):
            skip = 1
            continue
        argv.append(arg)
    argv[1] = str(scorer)
    for flag, value in {'--out': str(overlay / 'scoring.csv'), '--detail': str(overlay),
                        '--resolution-file': str(resolution_file)}.items():
        argv[argv.index(flag) + 1] = value
    return argv + ['--cluster-only']


def cluster(args):
    """Rescore A1 and B3-B5 of every scored slice-method under the connected protocol graph (--cluster-only), into
    <method>/cluster/<core signature>/. REVISE first: it reselects the slice resolution; the other methods of the
    slice then read that new resolution.json. Shared between notebooks by a cluster-wide lock per slice-method."""
    import fcntl
    root = args.root
    scorer = root / CLUSTER_SCORER_DIR / 'tier1_metrics.py'
    record = read(root / 'setup.json')
    if record.get('cluster_scorer', {}).get('sha256') != sha256(scorer):
        raise SystemExit(f'{scorer} is not the installed cluster scorer (restage it with --cluster-scorer)')
    python, optional, package, deployment, env = scorer_env(args)
    env.update(OPENBLAS_NUM_THREADS=str(args.threads), OMP_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads), NUMBA_NUM_THREADS=str(args.threads))
    lock = threading.Lock()
    taken = set()

    def overlay_dir(case):
        return case / 'cluster' / read(case / 'receipt.json')['signature']

    def todo():
        """Ready (case, overlay, resolution file) items, REVISE before the other methods."""
        ready = []
        for receipt in sorted(root.glob('work/*/detail/*/*/receipt.json')):
            case = receipt.parent
            if case in taken:
                continue
            overlay = overlay_dir(case)
            if (overlay / 'receipt.json').is_file():
                continue
            if case.name == 'REVISE':
                ready.append((0, case, overlay, overlay / 'resolution.json'))
                continue
            revise = case.parent / 'REVISE'
            if not (revise / 'receipt.json').is_file():
                continue
            done = overlay_dir(revise) / 'receipt.json'
            if done.is_file() and read(done).get('status') == 'ok':
                ready.append((1, case, overlay, overlay_dir(revise) / 'resolution.json'))
        return [item[1:] for item in sorted(ready, key=lambda item: item[0])]

    def finished():
        return all((work / 'scoring_done.json').is_file() for work in (root / 'work').iterdir() if work.is_dir())

    def run(case, overlay, resolution_file):
        core = read(case / 'receipt.json')
        overlay.mkdir(parents=True, exist_ok=True)
        argv = cluster_argv(core['argv'], scorer, overlay, resolution_file)
        argv[0] = python
        (overlay / 'scoring.csv').unlink(missing_ok=True)
        start = time.monotonic()
        with (overlay / 'compute.log').open('w') as log:
            code = subprocess.run(argv, cwd=R, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        status = 'ok' if code == 0 and (overlay / 'scoring.csv').is_file() else f'error (exit {code})'
        if status == 'ok':
            (overlay / 'scoring.csv').replace(overlay / 'metrics.csv')
        write(overlay / 'receipt.json', {
            'status': status, 'argv': argv, 'core_signature': core['signature'],
            'core_metric_sha256': core['metric_file_sha256'], 'scorer_sha256': sha256(scorer),
            'graph': 'see tier1_metrics.PROTOCOL_GRAPH', 'resolution_file': str(resolution_file),
            'resolution_sha256': sha256(resolution_file) if Path(resolution_file).is_file() else None,
            'metric_file_sha256': sha256(overlay / 'metrics.csv') if status == 'ok' else None,
            'elapsed_seconds': round(time.monotonic() - start, 2), 'host': os.uname().nodename, 'utc': now()})
        print(time.strftime('%H:%M:%S'), 'CLUSTER', status, case.parent.name, case.name,
              f'{time.monotonic() - start:.0f}s', flush=True)

    def worker():
        while True:
            held = None
            with lock:
                for case, overlay, resolution_file in todo():
                    handle = open(case / '.cluster.lock', 'a')
                    try:
                        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        handle.close()
                        continue
                    if (overlay / 'receipt.json').is_file():
                        handle.close()
                        continue
                    taken.add(case)
                    held = (case, overlay, resolution_file, handle)
                    break
                if held is None and finished() and not todo():
                    return
            if held is None:
                time.sleep(300)
                continue
            case, overlay, resolution_file, handle = held
            try:
                wait_for_memory(f'CLUSTER {case.parent.name} {case.name}', args.min_free_gb)
                run(case, overlay, resolution_file)
            finally:
                handle.close()

    threads = [threading.Thread(target=worker) for _ in range(args.workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    print('CLUSTER ALL DONE', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    s = sub.add_parser('setup')
    s.add_argument('--root', type=Path, required=True)
    s.add_argument('--refresh-registry', action='store_true', help='rebuild only the method registry and work folders')
    c = sub.add_parser('score')
    c.add_argument('--root', type=Path, required=True)
    c.add_argument('--python', required=True, help='scorer interpreter (the REVISE venv of the 2026-11 deployment)')
    c.add_argument('--sample-id', action='append')
    c.add_argument('--follow-modality', choices=sorted(METHODS), help='score every slice of this modality once ready')
    c.add_argument('--refresh-every', type=float, default=0, help='minutes between registry rebuilds while following')
    c.add_argument('--slices-at-once', type=int, default=1)
    c.add_argument('--method-workers', type=int, default=4)
    c.add_argument('--exact-threads', type=int, default=8)
    c.add_argument('--local-env', type=Path, help='copy venv, optional deps and package here first (local disk)')
    c.add_argument('--min-free-gb', type=float, default=200, help='container memory headroom needed to start a slice')
    r = sub.add_parser('restage')
    r.add_argument('--root', type=Path, required=True)
    r.add_argument('--file', action='append', default=[], help='scorer file next to this script to install')
    r.add_argument('--cluster-scorer', action='store_true',
                   help='install tier1_metrics.py next to this script as the A1/B3-B5 overlay scorer (scripts_cluster/)')
    r.add_argument('--reason', required=True)
    r.add_argument('--set-aside', action='append', help='slice whose existing scores came from the previous files')
    q = sub.add_parser('c4')
    q.add_argument('--root', type=Path, required=True)
    q.add_argument('--python', required=True, help='scorer interpreter (as for score)')
    q.add_argument('--local-env', type=Path, help='local scorer copy (as for score)')
    q.add_argument('--workers', type=int, default=2, help='concurrent C4 slice-method scores on this notebook')
    q.add_argument('--threads', type=int, default=8, help='CellPhoneDB permutation processes per score')
    q.add_argument('--min-free-gb', type=float, default=200, help='container memory headroom needed to start a score')
    q.add_argument('--reuse-published', action='store_true',
                   help='copy the published C4-only result when inputs, C4 options and scorer code are the same')
    k = sub.add_parser('cluster')
    k.add_argument('--root', type=Path, required=True)
    k.add_argument('--python', required=True, help='scorer interpreter (as for score)')
    k.add_argument('--local-env', type=Path, help='local scorer copy (as for score)')
    k.add_argument('--workers', type=int, default=2, help='concurrent slice-method overlays on this notebook')
    k.add_argument('--threads', type=int, default=8, help='BLAS threads per overlay')
    k.add_argument('--min-free-gb', type=float, default=200, help='container memory headroom needed to start one')
    args = parser.parse_args()
    {'setup': setup, 'score': score, 'restage': restage, 'c4': c4, 'cluster': cluster}[args.command](args)


if __name__ == '__main__':
    main()
