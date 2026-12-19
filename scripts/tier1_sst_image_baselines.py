#!/usr/bin/env python3
"""TESLA and iStar on Tier 1 sST (Visium) slices from their public image assets, on QZ.

Assets per slice (all from REVISE/raw_data_he_20261207 unless noted; extracted into <root>/assets/<sample_id>/):
  * E-MTAB-13530 (40): <sample>-spatial.tar -> hires PNG + scalefactors + tissue_positions_list.csv (degraded tier);
  * GSE210041 (2): GLMF*_spatial.tar.gz (hires, degraded);
  * GSE276841 (2): tissue_hires_image.png + scalefactors + positions (degraded);
  * 10x-CRC (3): image.tif is the CytAssist image; spots mapped into it with alignment cytAssistInfo.transformImages;
  * GSE243280 Sample-1: the registered microscope TIFF of tier1_full_slice_repairs_20261128T052647Z (native);
  * Visium mouse brain: pilot inputs of tier1_sst_baselines_mouse_20261205T0815Z_v2 (positions derived from the spot
    pitch, 0.89 um/px, native).
Slices without assets (GSE189487, GSE225690, zenodo.4739739 until uploaded) are listed as unavailable with the reason.
Tier = 'native' when the image is at most 1 um/px, otherwise 'degraded' (upsampled to the runners' 0.5 um/px); the tier
is written into every run_record and the registry so results can be reported separately.

Steps (resumable): assets -> preflight registration -> TESLA (CPU) / iStar (GPU) -> <root>/baseline_recipes.json
{sample_id: {method: {output, record, embedding_key, input_tier}}}. The TESLA output of the 2026-12-05 mouse-brain pilot is
registered as is (same archived runner, image and scale) instead of being recomputed; the image um/px
comes from the 100 um spot pitch (tier1_visium_image_baseline.pitch_um_per_px).
"""
import argparse, csv, fcntl, gzip, json, os, shutil, socket, subprocess, tarfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
COHORT = R / 'tier1_full_slice_evaluation_20261126T110525Z'
HE = R / 'raw_data_he_20261207'
CODE = R / 'baseline_integration_20261009_run1/baselines'
BREAST = R / 'tier1_full_slice_repairs_20261128T052647Z/native_visium_breast'
MOUSE = R / 'tier1_sst_baselines_mouse_20261205T0815Z_v2'
# Only the mouse-brain pilot is reused: its positions and scale were already derived from the spot pitch. The breast
# pilot took um/px from spot_diameter_fullres (0.43; the 100 um pitch gives 0.55), so breast TESLA is recomputed.
# The pilot's TESLA output lives in the _v3 root (its inputs/ are byte-identical to MOUSE/inputs; same raw, image, archive).
MOUSE_PILOT = R / 'tier1_sst_baselines_mouse_20261205T0815Z_v3'
PILOT_TESLA = {
    'Visium__Visium-mouse-brain__ST-mouse-brain': MOUSE_PILOT / 'Visium__Visium-mouse-brain__ST-mouse-brain/detail/Visium__Visium-mouse-brain__ST-mouse-brain/TESLA',
}
ENV_PY = {'TESLA': R / 'tier1_sst_baselines_20261205T0815Z_v3/env/tesla/bin/python'}
ARCHIVE = {'TESLA': CODE / 'tesla/reconstruct.py', 'iStar': CODE / 'istar/reconstruct.py'}


def sst_slices():
    inv = {r['sample_id']: r for r in csv.DictReader(open(COHORT / 'before-after-counts.csv', encoding='utf-8-sig'))}
    rows = {x['sample_id']: x for x in json.loads((COHORT / 'reconstructed-receipt.json').read_text())['rows']}
    return {sid: rows[sid]['inputs']['spatial']['path'] for sid in rows if inv[sid]['modality'] == 'sST'}


def gunzip(src, dst):
    if not dst.is_file():
        with gzip.open(src, 'rb') as a, open(str(dst) + '.tmp', 'wb') as b:
            shutil.copyfileobj(a, b)
        os.replace(str(dst) + '.tmp', dst)
    return dst


def extract(archive, dest, wanted):
    """Extract the named members (basename match) of a Space Ranger spatial tar into dest; never follows links."""
    found = {}
    with tarfile.open(archive) as tar:
        for member in tar.getmembers():
            name = Path(member.name).name
            if member.isfile() and name in wanted:
                target = dest / name
                if not target.is_file():
                    with tar.extractfile(member) as src, open(str(target) + '.tmp', 'wb') as out:
                        shutil.copyfileobj(src, out)
                    os.replace(str(target) + '.tmp', target)
                found[name] = target
    return found


def assets(sid, root):
    """Return dict(image, positions, scalefactors, image_scale_key|None) or raise FileNotFoundError(reason)."""
    platform, dataset, sample = sid.split('__')
    dest = root / 'assets' / sid
    dest.mkdir(parents=True, exist_ok=True)
    if sid == 'Visium__GSE243280__Sample-1':
        return dict(image=BREAST / 'GSM7782699_tissue_image.tif', positions=BREAST / 'tissue_positions.csv',
                    scalefactors=BREAST / 'scalefactors.json', key=None, source='GEO GSM7782699 microscope TIFF')
    if dataset == 'Visium-mouse-brain':
        return dict(image=R / 'raw_data/visium_mouse_brain/img_mouse_brain.png', positions=MOUSE / 'inputs/tissue_positions.csv',
                    scalefactors=MOUSE / 'inputs/scalefactors.json', key=None,
                    source='Spotiphy tutorial image; positions and scale derived from the spot pitch (2026-12-05 pilot)')
    if dataset == 'E-MTAB-13530':
        tar = HE / dataset / sample.replace('-', '_') / f"{sample.replace('-', '_')}-spatial.tar"
        if not tar.is_file():
            raise FileNotFoundError(f'not downloaded yet: {tar.name}')
        got = extract(tar, dest, {'tissue_hires_image.png', 'scalefactors_json.json', 'tissue_positions_list.csv',
                                  'tissue_positions.csv'})
        pos = got.get('tissue_positions.csv') or got.get('tissue_positions_list.csv')
        return dict(image=got['tissue_hires_image.png'], positions=pos, scalefactors=got['scalefactors_json.json'],
                    key='tissue_hires_scalef', source=f'ArrayExpress {dataset} {tar.name} (Space Ranger hires)')
    if dataset == 'GSE210041':
        tars = sorted((HE / dataset / sample).glob('*_spatial.tar.gz'))
        if not tars:
            raise FileNotFoundError('not downloaded yet')
        got = extract(tars[0], dest, {'tissue_hires_image.png', 'scalefactors_json.json', 'tissue_positions_list.csv',
                                      'tissue_positions.csv'})
        pos = got.get('tissue_positions.csv') or got.get('tissue_positions_list.csv')
        return dict(image=got['tissue_hires_image.png'], positions=pos, scalefactors=got['scalefactors_json.json'],
                    key='tissue_hires_scalef', source=f'GEO {tars[0].name} (Space Ranger hires)')
    if dataset == 'GSE276841':
        gsm = sample.replace('-', '_')
        d = HE / dataset / gsm
        need = {k: d / f'{gsm}_{k}.gz' for k in ('tissue_hires_image.png', 'scalefactors_json.json', 'tissue_positions.csv')}
        missing = [p.name for p in need.values() if not p.is_file()]
        if missing:
            raise FileNotFoundError(f'not downloaded yet: {missing}')
        out = {k: gunzip(p, dest / k) for k, p in need.items()}
        return dict(image=out['tissue_hires_image.png'], positions=out['tissue_positions.csv'],
                    scalefactors=out['scalefactors_json.json'], key='tissue_hires_scalef', source=f'GEO {gsm} (hires)')
    if dataset == '10x-CRC':
        d = HE / dataset / sample
        gsm = {p.name.split('_')[0] for p in d.glob('GSM*')} if d.is_dir() else set()
        if not gsm:
            raise FileNotFoundError('not downloaded yet')
        g = gsm.pop()
        need = {k: d / f'{g}_{sample}_{k}.gz' for k in ('image.tif', 'scalefactors_json.json', 'tissue_positions.csv',
                                                        'alignment_file.json')}
        missing = [p.name for p in need.values() if not p.is_file()]
        if missing:
            raise FileNotFoundError(f'not downloaded yet: {missing}')
        out = {k: gunzip(p, dest / k) for k, p in need.items()}
        pos, sf = cytassist_frame(out, dest)
        return dict(image=out['image.tif'], positions=pos, scalefactors=sf, key=None,
                    source=f'GEO {g} CytAssist image (image.tif), spots mapped with the alignment file '
                           'cytAssistInfo.transformImages; the microscope image is not public')
    if dataset == 'zenodo.4739739':
        d = HE / dataset / sample                       # zenodo answers 403 from QZ: spatial.tar.gz members uploaded 2026-12-14
        need = {k: d / k for k in ('tissue_hires_image.png', 'scalefactors_json.json', 'tissue_positions_list.csv')}
        missing = [p.name for p in need.values() if not p.is_file()]
        if missing:
            raise FileNotFoundError(f'not uploaded yet: {missing}')
        return dict(image=need['tissue_hires_image.png'], positions=need['tissue_positions_list.csv'],
                    scalefactors=need['scalefactors_json.json'], key='tissue_hires_scalef',
                    source=f'zenodo 4739739 spatial.tar.gz spatial/{sample}_spatial (Space Ranger hires)')
    raise FileNotFoundError('no public image for this slice (GSE189487 / GSE225690)')


def cytassist_frame(files, dest):
    """10x-CRC: positions and scalefactors refer to the (unpublished) microscope image; image.tif is the 3000x3000
    CytAssist image. Map the full-resolution pixels into it with the alignment file's cytAssistInfo.transformImages
    (3x3 affine, microscope -> CytAssist; checked on all three slices: every spot lands inside the image and in-tissue
    spots are darker than background). Writes positions/scalefactors in the CytAssist frame (image scale 1)."""
    import numpy as np
    pos_out, sf_out = dest / 'tissue_positions_cytassist.csv', dest / 'scalefactors_cytassist.json'
    if pos_out.is_file() and sf_out.is_file():
        return pos_out, sf_out
    T = np.array(json.loads(files['alignment_file.json'].read_text())['cytAssistInfo']['transformImages'], float)
    if T.shape != (3, 3) or not np.allclose(T[2], [0, 0, 1]):
        raise ValueError(f'unexpected transformImages {T.tolist()}')
    scale = float(np.sqrt(abs(np.linalg.det(T[:2, :2]))))
    with open(files['tissue_positions.csv'], newline='') as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        x, y = float(r['pxl_col_in_fullres']), float(r['pxl_row_in_fullres'])
        r['pxl_col_in_fullres'] = repr(T[0, 0] * x + T[0, 1] * y + T[0, 2])
        r['pxl_row_in_fullres'] = repr(T[1, 0] * x + T[1, 1] * y + T[1, 2])
    tmp = pos_out.with_suffix('.next')
    with open(tmp, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    sf = json.loads(files['scalefactors_json.json'].read_text())
    derived = dict(spot_diameter_fullres=sf['spot_diameter_fullres'] * scale, frame='CytAssist image.tif pixels',
                   microscope_scalefactors=sf, transformImages=T.tolist(), linear_scale=scale)
    write_json(sf_out, derived)
    tmp.replace(pos_out)
    return pos_out, sf_out


def write_json(path, data):
    tmp = path.with_suffix('.next')
    tmp.write_text(json.dumps(data, indent=2, default=str))
    tmp.replace(path)


def register(root):
    recipes = {}
    for record in sorted((root / 'runs').glob('*/*/run_record.json')):
        data = json.loads(record.read_text())
        if data.get('status') == 'ok' and Path(data.get('output', '')).is_file():
            recipes.setdefault(record.parent.parent.name, {})[record.parent.name] = dict(
                output=data['output'], record=str(record), embedding_key=None, input_tier=data.get('input_tier'))
    with open(root / '.register.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        write_json(root / 'baseline_recipes.json', recipes)
    return recipes


def pick_gpu(root, min_free_mib=16000):
    rows = subprocess.run(['nvidia-smi', '--query-gpu=index,memory.free', '--format=csv,noheader,nounits'],
                          capture_output=True, text=True, check=True).stdout.strip().splitlines()
    for free, idx in sorted(((int(f), i.strip()) for i, f in (r.split(',') for r in rows)), reverse=True):
        if free < min_free_mib:
            break
        # GPU indices and memory headroom are per host, while flock on the shared filesystem is cluster-wide
        handle = open(root / f'.gpu{idx}.{socket.gethostname()}.lock', 'a')
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return idx, handle
        except BlockingIOError:
            handle.close()
    return None, None


def memory_headroom_gb():
    """Container (cgroup v2) memory limit minus current usage, in GB; the host's free memory is not the constraint."""
    try:
        limit = Path('/sys/fs/cgroup/memory.max').read_text().strip()
        used = int(Path('/sys/fs/cgroup/memory.current').read_text())
        return (int(limit) - used) / 1e9 if limit != 'max' else float('inf')
    except (OSError, ValueError):
        return float('inf')


def live_run_dirs():
    """Run directories (runs/<sid>/<method>) named on the command line of a live process: runs that an earlier,
    stopped driver left running. They are neither restarted nor recorded until they exit."""
    live = set()
    for cmd in Path('/proc').glob('[0-9]*/cmdline'):
        try:
            text = cmd.read_bytes().replace(b'\0', b' ').decode(errors='replace')
        except OSError:
            continue
        for marker in ('/TESLA', '/iStar'):
            for part in text.split():
                if '/runs/' in part and marker in part:
                    live.add(part.split(marker)[0] + marker)
    return live


def adopt(root, live, only=None):
    """Record runs whose wrapper outlived a stopped driver: output present, no live process, output readable."""
    for out in sorted((root / 'runs').glob('*/*')):
        if out.name not in ARCHIVE or str(out) in live or (out / 'run_record.json').is_file():
            continue
        if only is not None and out.parent.name not in only:   # another notebook's runs are not visible in /proc
            continue
        output = out / 'reconstructed.h5ad'
        if not output.is_file():
            continue
        probe = subprocess.run([str(ENV_PY['TESLA']), '-c', 'import anndata, sys; print(anndata.read_h5ad(sys.argv[1], backed="r").shape)',
                                str(output)], capture_output=True, text=True)
        pre = json.loads((out.parent / 'image_input.json').read_text())
        ok = probe.returncode == 0
        write_json(out / 'run_record.json', dict(
            method=out.name, sample=out.parent.name, input_tier=pre['input_tier'], image_um_per_px=pre['image_um_per_px'],
            archive=str(ARCHIVE[out.name]), status='ok' if ok else 'failed', exit_code=None,
            output=str(output) if ok else None, adopted=True, adopted_probe=(probe.stdout + probe.stderr).strip()[-300:],
            note='the wrapper outlived its driver (stopped to relieve the container memory limit); exit code not observed'))
        print('ADOPT', out.parent.name, out.name, 'ok' if ok else 'failed', flush=True)


def run_method(sid, st, method, a, args, scripts):
    out = args.root / 'runs' / sid / method
    record_path = out / 'run_record.json'
    if record_path.is_file() and json.loads(record_path.read_text()).get('status') == 'ok':
        return 'skip'
    if str(out) in args.live:
        print('LIVE', sid, method, '(left running by an earlier driver; recorded on a later pass)', flush=True)
        return 'live'
    out.mkdir(parents=True, exist_ok=True)
    pre = json.loads((args.root / 'runs' / sid / 'image_input.json').read_text())
    base = dict(method=method, sample=sid, st=st, input_tier=pre['input_tier'], image_um_per_px=pre['image_um_per_px'],
                image_source=a['source'], archive=str(ARCHIVE[method]))
    if method == 'TESLA' and sid in PILOT_TESLA:
        pilot = PILOT_TESLA[sid]
        if not (pilot / 'run_record.json').is_file():
            raise FileNotFoundError(f'pilot TESLA record missing: {pilot}')
        old = json.loads((pilot / 'run_record.json').read_text())
        if old.get('status') == 'ok' and (pilot / 'reconstructed.h5ad').is_file():
            write_json(record_path, dict(base, status='ok', output=str(pilot / 'reconstructed.h5ad'),
                                         reused_pilot_record=str(pilot / 'run_record.json')))
            return 'reused'
    python = args.istar_python if method == 'iStar' else str(ENV_PY['TESLA'])
    argv = [python, '-u', str(scripts / 'tier1_visium_image_baseline.py'), '--raw', st, '--positions', str(a['positions']),
            '--scalefactors', str(a['scalefactors']), '--image', str(a['image']), '--archive', str(ARCHIVE[method]),
            '--out', str(out)]
    if a['key']:
        argv += ['--image-scale-key', a['key']]
    if method == 'iStar' and args.istar_fast:
        argv += ['--istar-fast']
    env = dict(os.environ, MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')
    gpu_lock = start_lock = None
    if method == 'TESLA':
        # One TESLA start at a time: wait for container headroom, start, and keep the lock for 10 min so the next
        # start reads the headroom after this run's memory has ramped up.
        start_lock = open(args.root / f'.tesla_start.{socket.gethostname()}.lock', 'a')
        fcntl.flock(start_lock, fcntl.LOCK_EX)
        while memory_headroom_gb() < args.tesla_min_free_gb:
            time.sleep(300)
        base['memory_headroom_gb_at_start'] = round(memory_headroom_gb(), 1)
    if method == 'iStar':
        gpu = None
        while gpu is None:
            gpu, gpu_lock = pick_gpu(args.root)
            if gpu is None:
                time.sleep(120)
        env['CUDA_VISIBLE_DEVICES'] = gpu
        base['gpu'] = gpu
    print('START', sid, method, flush=True)
    t = time.time()
    if (out / 'baseline.log').is_file():        # keep the log of an earlier (stopped) attempt
        (out / 'baseline.log').rename(out / time.strftime('baseline.%Y%m%dT%H%M%S.log'))
    try:
        with open(out / 'baseline.log', 'w') as log:
            proc = subprocess.Popen(argv, cwd=out, stdout=log, stderr=subprocess.STDOUT, env=env)
            if start_lock:
                try:
                    proc.wait(timeout=600)
                except subprocess.TimeoutExpired:
                    pass
                start_lock.close()
                start_lock = None
            code = proc.wait()
    finally:
        if gpu_lock:
            gpu_lock.close()
        if start_lock:
            start_lock.close()
    output = out / 'reconstructed.h5ad'
    status = 'ok' if code == 0 and output.is_file() else 'failed'
    tail = (out / 'baseline.log').read_text()[-1500:] if status == 'failed' else ''
    write_json(record_path, dict(base, status=status, exit_code=code, argv=argv, wall_seconds=round(time.time() - t, 1),
                                 output=str(output) if status == 'ok' else None, log_tail=tail))
    print('END', sid, method, status, f'{time.time() - t:.0f}s', flush=True)
    register(args.root)
    return status


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--method', action='append', choices=['TESLA', 'iStar'])
    p.add_argument('--sample-id', action='append')
    p.add_argument('--exclude-sample-id', action='append', default=[],
                   help='leave these slices to another driver (e.g. runs still going on another notebook)')
    p.add_argument('--istar-fast', action='store_true',
                   help='iStar: GPU prediction via istar_impute_fast.py (same values); resumes runs whose model states exist')
    p.add_argument('--istar-python', required=True, help='python of an environment that imports the archived iStar stack')
    p.add_argument('--tesla-workers', type=int, default=6)
    p.add_argument('--istar-workers', type=int, default=3)
    p.add_argument('--preflight-only', action='store_true')
    p.add_argument('--tesla-python', help='python of a TESLA environment (default: the 2026-12-05 pilot overlay)')
    p.add_argument('--tesla-min-free-gb', type=float, default=250,
                   help='start a TESLA run only when the container memory limit leaves this much headroom (TESLA on\n'
                        'upsampled degraded images peaks at 150+ GB; the cgroup OOM killer ended earlier runs)')
    args = p.parse_args()
    if args.tesla_python:
        ENV_PY['TESLA'] = Path(args.tesla_python)
    scripts = Path(__file__).resolve().parent
    methods = args.method or ['TESLA', 'iStar']
    slices = sst_slices()
    if args.sample_id:
        slices = {s: v for s, v in slices.items() if s in set(args.sample_id)}
    slices = {s: v for s, v in slices.items() if s not in set(args.exclude_sample_id)}
    table, ready = [], {}
    for sid, st in sorted(slices.items()):
        run_dir = args.root / 'runs' / sid
        run_dir.mkdir(parents=True, exist_ok=True)
        try:
            a = assets(sid, args.root)
        except FileNotFoundError as exc:
            table.append(dict(sample_id=sid, status='unavailable', reason=str(exc)))
            continue
        pre = run_dir / 'image_input.json'
        if not pre.is_file():
            argv = [str(ENV_PY['TESLA']), str(scripts / 'tier1_visium_image_baseline.py'), '--preflight', '--raw', st,
                    '--positions', str(a['positions']), '--scalefactors', str(a['scalefactors']), '--image', str(a['image']),
                    '--out', str(run_dir)] + (['--image-scale-key', a['key']] if a['key'] else [])
            res = subprocess.run(argv, capture_output=True, text=True)
            if res.returncode:
                table.append(dict(sample_id=sid, status='preflight_failed', reason=(res.stderr or res.stdout).strip()[-400:]))
                continue
        info = json.loads(pre.read_text())
        table.append(dict(sample_id=sid, status='ready', tier=info['input_tier'], um_per_px=round(info['image_um_per_px'], 3),
                          residual_px=round(info['max_registration_residual_px_fullres'], 4), source=a['source']))
        ready[sid] = (st, a)
    if (args.sample_id or args.exclude_sample_id) and (args.root / 'preflight.json').is_file():   # a subset run keeps the other slices' rows
        done = {row['sample_id'] for row in table}
        table = sorted([row for row in json.loads((args.root / 'preflight.json').read_text()) if row['sample_id'] not in done]
                       + table, key=lambda row: row['sample_id'])
    write_json(args.root / 'preflight.json', table)
    for row in table:
        print('PREFLIGHT', json.dumps(row), flush=True)
    if args.preflight_only:
        return
    args.live = live_run_dirs()
    adopt(args.root, args.live, only=set(ready))
    jobs = {m: [(sid, st, m, a) for sid, (st, a) in ready.items()] for m in methods}
    with ThreadPoolExecutor(args.tesla_workers) as cpu, ThreadPoolExecutor(args.istar_workers) as gpu:
        futures = [cpu.submit(run_method, *j, args, scripts) for j in jobs.get('TESLA', [])]
        futures += [gpu.submit(run_method, *j, args, scripts) for j in jobs.get('iStar', [])]
        results = [f.result() for f in futures]
    register(args.root)
    print('DRIVER DONE', {s: results.count(s) for s in set(results)}, flush=True)


if __name__ == '__main__':
    main()
