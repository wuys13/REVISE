#!/usr/bin/env python3
"""Spotiphy on every Tier 1 sST slice with an image, plus a one-slice hires segmentation test.

Image assets come from tier1_sst_image_baselines.assets() (same sources and registration rules as TESLA / iStar).
  --hires-test SAMPLE : StarDist segmentation only, on that slice's Space Ranger hires image (a) as published and
                        (b) resampled to 0.5 um/px; writes <root>/hires_test/<variant>/run_record.json with nuclei counts.
  default             : full Spotiphy (baselines_qz/spotiphy_visium.py) on every slice with an image. A native image
                        (<= 1 um/px) is segmented as is; a degraded one (hires / CytAssist) is first upsampled to
                        --resample-um (0.5) and the run is labelled input_tier='degraded' (user decision 2026-12-08: the
                        hires test found nucleus-sized objects only after upsampling, which cannot resolve real nuclei,
                        so these results are reported separately). Registry: <root>/baseline_recipes.json.
"""
import argparse, csv, json, os, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_sst_image_baselines as images  # noqa: E402

R = images.R
SPOT_PY = R / 'fad1_paper_runtime/spotiphy013/be754f06_jax0418/env/bin/python'


def slice_inputs():
    rows = {x['sample_id']: x for x in json.loads((images.COHORT / 'reconstructed-receipt.json').read_text())['rows']}
    staged = {x['sample_id']: x for x in json.loads((R / 'tier1_runs_20261117/prep/staged.json').read_text())}
    inv = {r['sample_id']: r for r in csv.DictReader(open(images.COHORT / 'before-after-counts.csv', encoding='utf-8-sig'))}
    return {sid: dict(st=rows[sid]['inputs']['spatial']['path'], ref=rows[sid]['inputs']['reference']['path'],
                      label=staged.get(sid, {}).get('broad') or 'Level1')
            for sid in rows if inv[sid]['modality'] == 'sST'}


def image_mpp(a):
    """Image um/px from the 100 um spot pitch of the in-tissue spots (as spotiphy_visium.py computes it)."""
    import numpy as np
    from scipy.spatial import cKDTree
    sf = json.loads(Path(a['scalefactors']).read_text())
    scale = float(sf[a['key']]) if a['key'] else 1.0
    head = open(a['positions']).readline()
    cols = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres']
    with open(a['positions'], newline='') as f:
        rows = list(csv.DictReader(f) if 'barcode' in head else csv.DictReader(f, fieldnames=cols))
    xy = np.array([(float(r['pxl_col_in_fullres']), float(r['pxl_row_in_fullres'])) for r in rows if r['in_tissue'] == '1'])
    return 100.0 / float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])) / scale


def env(gpu=None):
    e = dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0', PYTHONHASHSEED='42', PYTHONUNBUFFERED='1', CUBLAS_WORKSPACE_CONFIG=':4096:8',
             OMP_NUM_THREADS='8', OPENBLAS_NUM_THREADS='8', MKL_NUM_THREADS='8')
    e.pop('CONDA_PREFIX', None); e.pop('PYTHONPATH', None)
    e['CUDA_VISIBLE_DEVICES'] = gpu if gpu is not None else ''
    return e


def run(argv, out, gpu=None):
    out.mkdir(parents=True, exist_ok=True)
    t = time.time()
    with open(out / 'run.log', 'w') as log:
        code = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, env=env(gpu)).returncode
    record = json.loads((out / 'run_record.json').read_text()) if (out / 'run_record.json').is_file() else {}
    print('END', out, 'exit', code, record.get('status'), f'{time.time() - t:.0f}s', flush=True)
    return code, record


def base_argv(sid, item, a, out, scripts):
    # SPOT_PY may be replaced by --python (a byte copy of the env on local disk)
    argv = [str(SPOT_PY), '-u', str(scripts / 'spotiphy_visium.py'), '--sample', sid, '--st', item['st'],
            '--positions', str(a['positions']), '--scalefactors', str(a['scalefactors']), '--image', str(a['image']),
            '--out', str(out)]
    return argv + (['--image-scale-key', a['key']] if a['key'] else [])


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--hires-test')
    p.add_argument('--sample-id', action='append')
    p.add_argument('--exclude-sample-id', action='append', default=[],
                   help='leave these slices to another driver (runs still going elsewhere)')
    p.add_argument('--n-epoch', type=int, default=8000)
    p.add_argument('--python', type=Path, help='Spotiphy env python (default: the archived env on shared storage)')
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--native-mpp-max', type=float, default=1.0)
    p.add_argument('--resample-um', type=float, default=0.5, help='segmentation um/px for degraded images')
    args = p.parse_args()
    global SPOT_PY
    if args.python:
        SPOT_PY = args.python
    scripts = Path(__file__).resolve().parent
    inputs = slice_inputs()
    if args.hires_test:
        sid = args.hires_test
        a = images.assets(sid, args.root)
        for variant, extra in (('as_published', []), ('resampled_0p5um', ['--resample-um', '0.5'])):
            out = args.root / 'hires_test' / sid / variant
            if (out / 'run_record.json').is_file() and json.loads((out / 'run_record.json').read_text()).get('status') == 'ok':
                continue
            print('HIRES TEST', sid, variant, flush=True)
            _, rec = run(base_argv(sid, inputs[sid], a, out, scripts) + ['--segment-only'] + extra, out)
            print('HIRES RESULT', variant, json.dumps({k: rec.get(k) for k in (
                'status', 'image_um_per_px', 'segmentation_um_per_px', 'n_spots', 'n_nuclei', 'n_nuclei_in_spots',
                'nuclei_per_spot_median', 'nuclei_per_spot_mean', 'spots_without_nuclei', 'median_nucleus_area_um2',
                'error')}), flush=True)
        return
    registry_lock = threading.Lock()

    def register():
        recipes = {}
        for r in sorted((args.root / 'runs').glob('*/Spotiphy/run_record.json')):
            d = json.loads(r.read_text())
            if d.get('status') == 'ok':
                recipes[r.parent.parent.name] = {'Spotiphy': dict(
                    output=d['output'], record=str(r), embedding_key=None, input_tier=d.get('input_tier'),
                    segmentation_um_per_px=d.get('segmentation_um_per_px'), image_um_per_px=d.get('image_um_per_px'))}
        with registry_lock:
            images.write_json(args.root / 'baseline_recipes.json', recipes)

    def run_slice(sid, item, a, mpp):
        out = args.root / 'runs' / sid / 'Spotiphy'
        rec_path = out / 'run_record.json'
        tier = 'native' if mpp <= args.native_mpp_max else 'degraded'
        if rec_path.is_file() and json.loads(rec_path.read_text()).get('status') == 'ok':
            return dict(sample_id=sid, status='ok', tier=tier, um_per_px=round(mpp, 3))
        extra = [] if tier == 'native' else ['--resample-um', str(args.resample_um)]
        gpu, lock = None, None
        while gpu is None:
            gpu, lock = images.pick_gpu(args.root, min_free_mib=12000)
            if gpu is None:
                time.sleep(120)
        print('START', sid, f'{mpp:.3f} um/px', tier, 'gpu', gpu, flush=True)
        try:
            _, rec = run(base_argv(sid, item, a, out, scripts) + extra + [
                '--ref', item['ref'], '--label', item['label'], '--n-epoch', str(args.n_epoch)], out, gpu)
        finally:
            lock.close()
        register()
        return dict(sample_id=sid, status=rec.get('status', 'no record'), tier=tier, um_per_px=round(mpp, 3),
                    segmentation_um_per_px=rec.get('segmentation_um_per_px'), shape=rec.get('shape'),
                    nuclei_in_spots=rec.get('n_nuclei_in_spots'), error=rec.get('error'))

    table, todo = [], []
    for sid, item in sorted(inputs.items()):
        if (args.sample_id and sid not in args.sample_id) or sid in args.exclude_sample_id:
            continue
        try:
            a = images.assets(sid, args.root)
        except FileNotFoundError as exc:
            table.append(dict(sample_id=sid, status='unavailable', reason=str(exc)))
            continue
        todo.append((sid, item, a, image_mpp(a)))
    todo.sort(key=lambda x: x[3])                       # native slices first
    with ThreadPoolExecutor(args.workers) as pool:
        table += list(pool.map(lambda x: run_slice(*x), todo))
    register()
    images.write_json(args.root / 'spotiphy_status.json', table)
    for row in table:
        print('STATUS', json.dumps(row), flush=True)


if __name__ == '__main__':
    main()
