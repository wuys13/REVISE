"""Run the sp-SVC route for large-panel iST slices that were delivered by the sc-SVC route.

Each slice keeps its delivered inputs (spatial file, reference, preprocessing, seed); the algorithm,
local-refinement and output sections are taken from a delivered sp-SVC slice of the same collection,
and the engine is the snapshot that produced that slice.  Outputs go to an isolated root.

    tier1_ist_refine_sp.py stage                       # the delivered engine plus the guard below
    tier1_ist_refine_sp.py run --sample-id <id> [<id> ...] [--workers N] [--engine <folder>]
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
ROOT = R / 'tier1_ist_refine_v2_20261216'
SOURCE = R / 'tier1_ist_soft_20261120'
TEMPLATE = 'CosMx-SMI__SPATCH__COAD-cosmx-6k'
SLICES = ('Xenium__SPATCH__COAD-xenium-5k', 'Xenium__SPATCH__HCC-xenium-5k', 'Xenium__SPATCH__OV-xenium-5k',
          'Stereo-seq__SPATCH__COAD-stereo-seq', 'Stereo-seq__SPATCH__HCC-stereo-seq', 'Stereo-seq__SPATCH__OV-stereo-seq')
FILES = ('sample.yaml', 'raw.h5ad', 'SVC.h5ad', 'reconstruction.json')
MIN_FREE_GIB = 300
# The delivered sp-SVC engine fails on a group that keeps no counts after trimming (cells without a
# reference type).  The staged engine differs from the delivered one by this guard alone.
GUARD_FILE = 'revise/backend/runners/sp_svc_application.py'
GUARD_OLD = '''            if svc_recon_adata_cell_type.shape[0] <= 50:
                self.logger.info(f"cell type: {cell_type}, has too few spots, skip OT smoothing")
                cell_type_adata_list.append(svc_recon_adata_cell_type)
'''
GUARD_NEW = GUARD_OLD + '''            elif svc_recon_adata_cell_type.X.sum() == 0:
                # A group without a reference type (the unknown label) keeps no gene after trimming:
                # there is nothing to smooth and the expression graph cannot be built.
                self.logger.info(f"cell type: {cell_type}, has no counts after trimming, skip OT smoothing")
                cell_type_adata_list.append(svc_recon_adata_cell_type)
'''


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 24), b''):
            digest.update(block)
    return digest.hexdigest()


def tree_hash(folder: Path) -> str:
    digest = hashlib.sha256()
    for path in sorted(folder.rglob('*.py')):
        digest.update(str(path.relative_to(folder)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def write(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(data, indent=2, ensure_ascii=False))
    temporary.replace(path)


def stage(args) -> None:
    base, target = args.source / 'sp_code', args.root / 'sp_code'
    if not target.exists():
        shutil.copytree(base, target, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
        text = (target / GUARD_FILE).read_text()
        if text.count(GUARD_OLD) != 1:
            raise SystemExit(f'{GUARD_FILE} does not have the expected fallback')
        (target / GUARD_FILE).write_text(text.replace(GUARD_OLD, GUARD_NEW))
    changed = [str(p.relative_to(target)) for p in sorted(target.rglob('*.py'))
               if not (base / p.relative_to(target)).is_file() or sha256(p) != sha256(base / p.relative_to(target))]
    if changed != [GUARD_FILE] or len(list(target.rglob('*.py'))) != len(list(base.rglob('*.py'))):
        raise SystemExit(f'{target} differs from {base} in {changed}')
    manifest = dict(base=str(base), base_sha256=tree_hash(base), engine=str(target), engine_sha256=tree_hash(target),
                    changed={GUARD_FILE: dict(base=sha256(base / GUARD_FILE), staged=sha256(target / GUARD_FILE))})
    write(args.root / 'sp_code_manifest.json', manifest)
    print(json.dumps(manifest, indent=2))


def run_one(args, sid: str, engine_hash: str) -> dict:
    import yaml
    status_path = args.root / args.folder / 'status' / f'{sid}.json'
    if status_path.is_file() and json.loads(status_path.read_text()).get('status') == 'verified' and not args.force:
        return json.loads(status_path.read_text())
    delivered = json.loads((args.source / 'status.json').read_text())
    entry, template_entry = delivered[sid], delivered[TEMPLATE]
    for item in (entry, template_entry):
        if sha256(Path(item['config'])) != item['config_sha256']:
            raise SystemExit(f'{item["config"]} no longer has the recorded hash')
    if template_entry['route'] != 'sp-SVC' or template_entry['status'] != 'verified':
        raise SystemExit(f'{TEMPLATE} is not a verified sp-SVC delivery')
    doc = yaml.safe_load(Path(entry['config']).read_text())
    template = yaml.safe_load(Path(template_entry['config']).read_text())
    for section in ('algorithm', 'local_refinement', 'output'):
        doc[section] = template[section]
    same = {k: v for k, v in doc.items() if k not in ('input_root', 'output_root', 'inputs')}
    if same != {k: v for k, v in template.items() if k not in ('input_root', 'output_root', 'inputs')}:
        raise SystemExit(f'{sid}: the configuration differs from {TEMPLATE} beyond its inputs')
    output_root = args.root / args.folder / 'outputs' / sid
    out = output_root / sid
    if out.exists() and any(out.iterdir()) and not args.force:
        raise SystemExit(f'{out} is not empty')
    doc['output_root'] = str(output_root)
    config = args.root / args.folder / 'configs' / sid / 'batch.yaml'
    write(config, doc)
    spatial = Path(doc['input_root']) / sid / 'spatial.h5ad'
    reference = Path(doc['inputs']['reference']['path'])
    free = shutil.disk_usage(args.root).free / 2 ** 30
    if free < MIN_FREE_GIB:
        raise SystemExit(f'{sid}: {free:.0f} GiB free, fewer than {MIN_FREE_GIB}')
    engine = args.engine
    record = dict(sample_id=sid, status='running', route='sp-SVC', previous_route=entry['route'], output=str(out),
                  config=str(config), config_sha256=sha256(config), delivered_config=entry['config'],
                  delivered_config_sha256=entry['config_sha256'], template=TEMPLATE,
                  template_config_sha256=template_entry['config_sha256'], engine=str(engine), engine_sha256=engine_hash,
                  interpreter=sys.executable, delivered_interpreter=template_entry.get('interpreter'), spatial=str(spatial),
                  reference=str(reference), free_gib_before=round(free))
    write(status_path, record)
    log = args.root / args.folder / 'logs' / f'{sid}.log'
    log.parent.mkdir(parents=True, exist_ok=True)
    started = time.time()
    try:
        command = [sys.executable, '-m', 'revise.batch.cli', '--config', str(config)]
        with log.open('a') as stream:
            env = dict(os.environ, PYTHONPATH=str(engine), NUMPY_MADVISE_HUGEPAGE='0')
            with subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT, cwd=engine, env=env) as process:
                _, code, usage = os.wait4(process.pid, 0)
                process.returncode = os.waitstatus_to_exitcode(code)
                record['peak_rss_kib'] = usage.ru_maxrss
                if process.returncode:
                    raise subprocess.CalledProcessError(process.returncode, command)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from tier1_ist_soft_rescue import verify
        record.update(verify(out, spatial, reference, None, doc), status='verified')
        record['files'] = {name: dict(bytes=(out / name).stat().st_size, sha256=sha256(out / name)) for name in FILES}
    except Exception as error:                                             # noqa: BLE001
        record.update(status='failed', error=repr(error))
    record['seconds'] = round(time.time() - started)
    write(status_path, record)
    return record


def run(args) -> None:
    args.engine = args.engine or args.source / 'sp_code'
    engine_hash = tree_hash(args.engine)
    unknown = [s for s in args.sample_id if s not in SLICES]
    if unknown:
        raise SystemExit(f'not in the sp-SVC list: {unknown}')
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for record in pool.map(lambda sid: run_one(args, sid, engine_hash), args.sample_id):
            print('SP', record['sample_id'], record['status'], record.get('seconds'), 's',
                  round((record.get('peak_rss_kib') or 0) / 2 ** 20, 1), 'GiB', record.get('raw_shape'), record.get('svc_shape'),
                  {k: round(v['bytes'] / 2 ** 30, 2) for k, v in record.get('files', {}).items()}, record.get('error', ''),
                  'engine', engine_hash[:16], flush=True)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('stage')
    p.add_argument('--root', type=Path, default=ROOT)
    p.add_argument('--source', type=Path, default=SOURCE)
    p.set_defaults(func=stage)
    p = sub.add_parser('run')
    p.add_argument('--sample-id', nargs='+', required=True)
    p.add_argument('--root', type=Path, default=ROOT)
    p.add_argument('--source', type=Path, default=SOURCE)
    p.add_argument('--engine', type=Path, help='engine snapshot (default: the delivered sp_code)')
    p.add_argument('--folder', default='sp', help='sub-folder of the root for configs, outputs, logs and status')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--force', action='store_true')
    p.set_defaults(func=run)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == '__main__':
    main()
