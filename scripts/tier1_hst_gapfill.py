#!/usr/bin/env python3
"""Run the gap-fill hST baselines (ResolVI with expression export, Proseg bin-input, SPLIT) over Tier 1 slices on QZ.

SPLIT runs the archived run_split.py unchanged on inputs prepared by baselines_qz/split_prep.py (micron obs x/y from
the scales below; near-integer float counts rounded and recorded), for the slices whose staged inputs it refused.

Each slice x method writes <root>/runs/<sample_id>/<method>/{reconstructed.h5ad, run_record.json, run.log}; a slice whose
run_record says 'ok' is skipped, so the driver can be restarted. After every slice, <root>/baseline_recipes.json is
rewritten with {sample_id: {method: {output, record}}}, the format tier1_full_slice.py reads from its --out folder.

Coordinate scales (microns per coordinate) come from the staged inventory; slices staged without one use the scales
verified on 2026-12-07 from bead / bin spacing (tier1-gapfill audit): Slide-seq 0.65, Slide-seqV2 HTAPP 1.0 (already
microns), Slide-seqV2 tutorials 0.65, Stereo-seq zebrafish 0.5 (DNB units, bin15).
"""
import argparse, csv, fcntl, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
T = R / 'tier1_runs_20261117'
COHORT = R / 'tier1_full_slice_evaluation_20261126T110525Z'
GMT = T / 'code/reproduce/case/pathway/h.all.v2025.1.Hs.symbols.gmt'
PROSEG = R / 'baseline_integration_20261009_run1/baselines/proseg/upstream/target/release/proseg'
PY = {'ResolVI': T / 'baselines_external/_env/venv_resolvi/bin/python',
      'Proseg': T / 'baselines_external/_env/venv_proseg/bin/python',
      'SPLIT': T / 'baselines_external/_env/venv_split/bin/python'}
SPLIT_RUNNER = T / 'baselines_external/_scripts/run_split.py'     # archived runner, unchanged
SCALE_OVERRIDES = {'Slide-seq': 0.65, 'Stereo-seq': 0.5}
# Archived 100-epoch ResolVI models (same prefilter, QC, setup, epochs, batch size, seed). Reused for export only when
# the model's recorded input file is the slice's current spatial input.
RESOLVI_MODELS = [
    'tier1_runs_20261117/baselines_external/resolvi/P1CRC/model',
    'tier1_runs_20261117/baselines_external/resolvi/P2CRC/model',
    'tier1_runs_20261117/baselines_external/resolvi/P5CRC/model',
    'tier1_fast_first_20261129T1014Z/jyf-h800-spatch/detail/Visium-HD__SPATCH__HCC-visium-hd-ff/ResolVI/model',
    'tier1_fast_first_20261129T1014Z/jyf-h800-spatch/detail/Visium-HD__SPATCH__COAD-visium-hd-ffpe/ResolVI/model',
    'tier1_exact_slices_20261204T0800Z/Visium-HD__SPATCH__COAD-visium-hd-ff/detail/Visium-HD__SPATCH__COAD-visium-hd-ff/ResolVI/model',
    'tier1_exact_slices_20261204T0800Z/Visium-HD__SPATCH__OV-visium-hd-ffpe/detail/Visium-HD__SPATCH__OV-visium-hd-ffpe/ResolVI/model',
    'tier1_full_slice_evaluation_20261126T110525Z/detail/Visium-HD__SPATCH__OV-visium-hd-ff/ResolVI/model',
    'tier1_exact_slices_20261205T0750Z/Visium-HD__SPATCH__HCC-visium-hd-ffpe/detail/Visium-HD__SPATCH__HCC-visium-hd-ffpe/ResolVI/model',
]


def archived_model(st):
    for rel in RESOLVI_MODELS:
        model = R / rel
        record = model.parent / 'run_record.json'
        if not (model / 'model.pt').is_file() or not record.is_file():
            continue
        data = json.loads(record.read_text())
        source = data.get('st') or (data.get('config') or {}).get('inputs', {}).get('st')
        method = (data.get('config') or {}).get('method') or {}
        if (data.get('status') == 'ok' and source and Path(source).resolve() == Path(st).resolve()
                and method.get('epochs') == 100 and method.get('batch_size') == 256):
            return str(model)
    return None


def microns_per_coordinate(sid, staged):
    value = staged.get(sid, {}).get('coordinates', {}).get('microns_per_coordinate')
    if value:
        return float(value)
    platform, dataset = sid.split('__')[:2]
    if platform == 'Slide-seqV2':
        return 1.0 if dataset == 'HTAPP' else 0.65
    return SCALE_OVERRIDES[platform]


def slices(modality='hST'):
    inv = {r['sample_id']: r for r in csv.DictReader(open(COHORT / 'before-after-counts.csv', encoding='utf-8-sig'))}
    rows = {x['sample_id']: x for x in json.loads((COHORT / 'reconstructed-receipt.json').read_text())['rows']}
    staged = {x['sample_id']: x for x in json.loads((T / 'prep/staged.json').read_text())}
    out = []
    for sid, row in rows.items():
        if inv[sid]['modality'] != modality:
            continue
        out.append(dict(sample_id=sid, st=row['inputs']['spatial']['path'], raw=inv[sid]['raw_path'],
                        reference=(row['inputs'].get('reference') or {}).get('path'),
                        broad=staged.get(sid, {}).get('broad') or 'Level1',
                        species=staged.get(sid, {}).get('species') or '', mpc=microns_per_coordinate(sid, staged)))
    return sorted(out, key=lambda r: r['sample_id'])


def register(root):
    recipes = {}
    for record in sorted((root / 'runs').glob('*/*/run_record.json')):
        data = json.loads(record.read_text())
        if data.get('status') == 'ok' and (record.parent / 'reconstructed.h5ad').is_file():
            recipes.setdefault(record.parent.parent.name, {})[record.parent.name] = dict(
                output=str(record.parent / 'reconstructed.h5ad'), record=str(record), embedding_key=None)
    target = root / 'baseline_recipes.json'
    with open(root / '.register.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        tmp = target.with_suffix('.next')
        tmp.write_text(json.dumps(recipes, indent=1, sort_keys=True))
        tmp.replace(target)
    return recipes


def run_one(item, method, args, scripts):
    out = args.root / 'runs' / item['sample_id'] / method
    record = out / 'run_record.json'
    previous = json.loads(record.read_text()) if record.is_file() else {}
    relabel = method == 'Proseg' and previous.get('status') == 'ok' and previous.get('labels_version') != 2
    if previous.get('status') == 'ok' and not relabel:
        print('SKIP', item['sample_id'], method, flush=True)
        return 'skip'
    out.mkdir(parents=True, exist_ok=True)
    if method == 'ResolVI':
        argv = [str(PY[method]), '-u', str(scripts / 'resolvi_any.py'), '--sample', item['sample_id'], '--st', item['st'],
                '--raw', item['raw'], '--out', str(out), '--epochs', str(args.epochs)]
        if item['species'].lower() in ('human', 'homo sapiens') and GMT.is_file():
            argv += ['--gmt', str(GMT)]
        argv += [x for g in args.extra_gmt for x in ('--gmt', g)]
        model = archived_model(item['st']) if args.epochs == 100 and not args.retrain else None
        if model:
            argv += ['--model', model]
    elif method == 'SPLIT':
        # prepare micron x/y and count-checked inputs, then the archived runner unchanged
        prep = out / 'prep'
        argv = [str(PY[method]), '-u', str(scripts / 'split_prep.py'), '--st', item['st'], '--ref', item['reference'],
                '--out', str(prep), '--microns-per-coordinate', str(item['mpc']), '--reference-label', item['broad']]
        print('PREP', item['sample_id'], ' '.join(argv), flush=True)
        prep.mkdir(parents=True, exist_ok=True)
        with open(prep / 'prep.log', 'w') as log:
            code = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')).returncode
        if code:
            record.write_text(json.dumps(dict(status='failed', stage='split_prep', exit=code, log=str(prep / 'prep.log'))))
            print('END', item['sample_id'], method, 'prep failed', flush=True)
            return 'failed'
        argv = [str(PY[method]), '-u', str(SPLIT_RUNNER), '--sample', item['sample_id'],
                '--st', str(prep / 'spatial_for_split.h5ad'), '--ref', str(prep / 'reference_for_split.h5ad'),
                '--out', str(out), '--cores', str(args.threads)]
    else:
        argv = [str(PY[method]), '-u', str(scripts / 'proseg_bins.py'), '--sample', item['sample_id'], '--st', item['st'],
                '--raw', item['raw'], '--out', str(out), '--proseg', str(PROSEG),
                '--microns-per-coordinate', str(item['mpc']), '--threads', str(args.threads)]
        if relabel or (out / 'native' / 'transcript_metadata.parquet').is_file():
            argv.append('--reuse-native')    # finished native run: redo labels / packaging only
    argv += args.method_args
    print('START', item['sample_id'], method, ' '.join(argv), flush=True)
    t = time.time()
    waited = 0
    while True:
        with open(out / 'run.log', 'w') as log:
            code = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')).returncode
        # resolvi_any.py exits at once when no card has 12 GB free (the notebook is shared): wait and retry
        if not (code and method == 'ResolVI' and (out / 'run.log').read_text().startswith('no GPU with')):
            break
        if waited == 0:
            print('WAIT GPU', item['sample_id'], method, flush=True)
        time.sleep(300)
        waited += 300
    status = json.loads(record.read_text()).get('status') if record.is_file() else 'no record'
    print('END', item['sample_id'], method, 'exit', code, status, f'{time.time() - t:.0f}s', f'gpu wait {waited}s', flush=True)
    register(args.root)
    return status


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--method', choices=['ResolVI', 'Proseg', 'SPLIT'], required=True)
    p.add_argument('--sample-id', action='append', help='limit to these slices (default: every hST slice)')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--threads', type=int, default=16, help='Proseg threads / SPLIT (RCTD) cores per slice')
    p.add_argument('--epochs', type=int, default=100)
    p.add_argument('--extra-gmt', action='append', default=[])
    p.add_argument('--smallest-first', action='store_true')
    p.add_argument('--retrain', action='store_true', help='ResolVI: never reuse an archived model')
    p.add_argument('--stagger', type=int, default=180, help='seconds between the first worker starts')
    p.add_argument('method_args', nargs='*', help='passed to the method runner after --')
    args = p.parse_args()
    scripts = Path(__file__).resolve().parent
    items = slices()
    if args.sample_id:
        items = [i for i in items if i['sample_id'] in set(args.sample_id)]
    if args.smallest_first:
        items.sort(key=lambda i: Path(i['st']).stat().st_size)
    print(f'{args.method}: {len(items)} slices', flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        def staggered(pair):
            position, item = pair
            if position < args.workers:            # GPU pick happens at start; do not race for the same card
                time.sleep(args.stagger * position)
            return run_one(item, args.method, args, scripts)
        results = list(pool.map(staggered, enumerate(items)))
    register(args.root)
    print('DRIVER DONE', {s: results.count(s) for s in set(results)}, flush=True)


if __name__ == '__main__':
    main()
