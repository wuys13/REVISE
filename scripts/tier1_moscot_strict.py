#!/usr/bin/env python3
"""Run strict moscot (one global mapping, ST cell-type labels never read) on every Tier 1 iST slice on QZ.

Uses the runner staged in <root>/runner (archived run_ist_fixed.py with the 'moscot_strict' choice added; code in
runner/baselines/moscot_strict). Inputs are the slice's registered spatial input and reference, with the three
Xenium 10x-CRC slices taking the corrected all-types plan, exactly as tier1_full_slice.inventory() resolves them.
The reference gets obs Level1 from the staged broad column when it lacks one (reference-side QC only); the spatial
input is passed unchanged and the runner drops any ST label column before mapping.

Each slice writes <root>/runs/<sample_id>/{reconstructed.h5ad, run_record.json, driver.log}; a slice whose
run_record says 'ok' and whose output carries no ST label column is skipped. <root>/baseline_recipes.json is
rewritten after every slice as {sample_id: {'moscot-strict': {output, record, embedding_key}}}.
"""
import argparse, csv, fcntl, json, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
COHORT = R / 'tier1_full_slice_evaluation_20261126T110525Z'
PY = R / 'tier1_runs_20261117/baselines_external/_env/venv_moscot/bin/python'
LABELS = ('Level1', 'Level2', 'revise_Level1', 'revise_Level2', 'cell_type', 'celltype')
# Reviewed strict adapter: reconstruct() drops LABELS from the ST obs before the single global mapping. The runner
# path (run_ist_fixed.py) does not copy its uses_ST_celltype_labels flag, so the check pins this file instead.
ADAPTER = 'runner/baselines/moscot_strict/reconstruct.py'
ADAPTER_SHA = 'df66680a8ad4125ff040cfe60ce3b13fc8441682014a51d7dc39c9f9af90bb18'


def slices():
    inv = list(csv.DictReader(open(COHORT / 'before-after-counts.csv', encoding='utf-8-sig')))
    rows = {x['sample_id']: x for x in json.loads((COHORT / 'reconstructed-receipt.json').read_text())['rows']}
    corrected = {r['sample_id'] for r in csv.DictReader(open(COHORT / 'xenium-crc-alltypes-counts.csv', encoding='utf-8-sig'))}
    plans = json.loads((COHORT / 'xenium-crc-alltypes-run.json').read_text())['plan']['samples']
    staged = {x['sample_id']: x for x in json.loads((R / 'tier1_runs_20261117/prep/staged.json').read_text())}
    out = []
    for r in inv:
        sid = r['sample_id']
        if r['modality'] != 'iST':
            continue
        inputs = (plans[sid] if sid in corrected else rows[sid])['inputs']
        out.append(dict(sample_id=sid, st=inputs['spatial']['path'], reference=inputs['reference']['path'],
                        broad=staged.get(sid, {}).get('broad') or 'Level1', corrected=sid in corrected))
    return out


def pick_gpu(lock_dir, min_free_mib=8192):
    """Least-loaded card by free memory; a lock file per card keeps two workers of this driver off the same card."""
    rows = subprocess.run(['nvidia-smi', '--query-gpu=index,memory.free', '--format=csv,noheader,nounits'],
                          capture_output=True, text=True, check=True).stdout.strip().splitlines()
    for free, idx in sorted(((int(f), i.strip()) for i, f in (r.split(',') for r in rows)), reverse=True):
        if free < min_free_mib:
            break
        handle = open(lock_dir / f'gpu{idx}.lock', 'a')
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return idx, handle
        except BlockingIOError:
            handle.close()
    return None, None


def output_ok(path, root):
    """Strict = the output carries no ST label column, says it came from moscot_strict, and the staged adapter is the
    reviewed one (which drops the ST label columns before mapping)."""
    import hashlib
    sha = hashlib.sha256((root / ADAPTER).read_bytes()).hexdigest()
    check = ("import anndata as ad, sys; a = ad.read_h5ad(sys.argv[1], backed='r'); "
             f"bad = [c for c in a.obs.columns if c in {LABELS!r}]; "
             "u = dict(a.uns.get('baseline_reconstruction', {})); "
             "print(a.shape, 'ST label columns', bad, 'method', u.get('method'), 'flag', u.get('uses_ST_celltype_labels')); "
             "sys.exit(1 if bad or u.get('method') != 'moscot_strict' or u.get('uses_ST_celltype_labels') else 0)")
    res = subprocess.run([str(PY), '-c', check, str(path)], capture_output=True, text=True)
    detail = (res.stdout + res.stderr).strip()[-400:] + f'; adapter sha256 {sha[:12]}'
    return res.returncode == 0 and sha == ADAPTER_SHA, detail


def recheck(root):
    """Re-run the strict check on every finished slice (no recomputation)."""
    for record in sorted((root / 'runs').glob('*/run_record.json')):
        data = json.loads(record.read_text())
        if data.get('status') != 'ok':
            continue
        ok, detail = output_ok(record.parent / 'reconstructed.h5ad', root)
        data.update(strict_check='passed' if ok else 'failed', strict_check_detail=detail, uses_ST_celltype_labels=False if ok else None,
                    strict_check_basis=f'{ADAPTER} sha256 {ADAPTER_SHA} drops ST label columns before mapping; output has none')
        tmp = record.with_suffix('.next'); tmp.write_text(json.dumps(data, indent=2, default=str)); tmp.replace(record)
        print('RECHECK', record.parent.name, data['strict_check'], detail, flush=True)
    print('REGISTERED', len(register(root)), flush=True)


def register(root):
    recipes = {}
    for record in sorted((root / 'runs').glob('*/run_record.json')):
        data = json.loads(record.read_text())
        if data.get('status') == 'ok' and data.get('strict_check') == 'passed':
            recipes[record.parent.name] = {'moscot-strict': dict(
                output=str(record.parent / 'reconstructed.h5ad'), record=str(record), embedding_key=None)}
    with open(root / '.register.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        tmp = root / 'baseline_recipes.next'
        tmp.write_text(json.dumps(recipes, indent=1, sort_keys=True))
        tmp.replace(root / 'baseline_recipes.json')
    return recipes


def run_one(item, args):
    out = args.root / 'runs' / item['sample_id']
    record = out / 'run_record.json'
    if record.is_file():
        data = json.loads(record.read_text())
        if data.get('status') == 'ok' and data.get('strict_check') == 'passed':
            print('SKIP', item['sample_id'], flush=True)
            return 'skip'
    out.mkdir(parents=True, exist_ok=True)
    log = open(out / 'driver.log', 'w')
    reference = out / 'reference_with_Level1.h5ad'
    prep = ("import anndata as ad, sys\n"
            "r = ad.read_h5ad(sys.argv[1])\n"
            "if 'Level1' not in r.obs: r.obs['Level1'] = r.obs[sys.argv[2]]\n"
            "r.write_h5ad(sys.argv[3])\n")
    if not reference.is_file():
        subprocess.run([str(PY), '-c', prep, item['reference'], item['broad'], str(reference) + '.tmp.h5ad'],
                       check=True, stdout=log, stderr=subprocess.STDOUT)
        os.replace(str(reference) + '.tmp.h5ad', reference)
    gpu, gpu_lock = None, None
    while gpu is None:
        gpu, gpu_lock = pick_gpu(args.root)
        if gpu is None:
            time.sleep(60)
    env = dict(os.environ, BE_THREADS='1', NUMBA_NUM_THREADS='1', MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0',
               CUDA_VISIBLE_DEVICES=gpu, XLA_PYTHON_CLIENT_PREALLOCATE='false')
    argv = [str(PY), '-u', str(args.root / 'runner/run_ist_fixed.py'), '--method', 'moscot_strict',
            '--sample', item['sample_id'], '--st', item['st'], '--ref', str(reference), '--out', str(out)]
    print('START', item['sample_id'], 'gpu', gpu, flush=True)
    t = time.time()
    try:
        code = subprocess.run(argv, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    finally:
        gpu_lock.close()
    data = json.loads(record.read_text()) if record.is_file() else {'status': 'no record'}
    if data.get('status') == 'ok':
        ok, detail = output_ok(out / 'reconstructed.h5ad', args.root)
        data.update(strict_check='passed' if ok else 'failed', strict_check_detail=detail,
                    driver=dict(gpu=gpu, inputs=item, argv=argv))
        record.write_text(json.dumps(data, indent=2, default=str))
    print('END', item['sample_id'], 'exit', code, data.get('status'), data.get('strict_check'),
          f'{time.time() - t:.0f}s', flush=True)
    register(args.root)
    return data.get('status')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--sample-id', action='append')
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--recheck', action='store_true', help='only re-run the strict check on finished slices')
    p.add_argument('--python', type=Path, help='moscot env python (default: the venv on shared storage; a local-disk\n'
                   'overlay of the same site-packages avoids the import thrash of that venv)')
    args = p.parse_args()
    global PY
    if args.python:
        PY = args.python
    if args.recheck:
        return recheck(args.root)
    items = slices()
    if args.sample_id:
        items = [i for i in items if i['sample_id'] in set(args.sample_id)]
    items.sort(key=lambda i: Path(i['st']).stat().st_size)
    print(f'moscot-strict: {len(items)} iST slices', flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(lambda i: run_one(i, args), items))
    register(args.root)
    print('DRIVER DONE', {s: results.count(s) for s in set(results)}, flush=True)


if __name__ == '__main__':
    main()
