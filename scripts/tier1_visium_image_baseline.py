"""Run an archived image baseline (TESLA or iStar runner) on a Visium slice from its public Space Ranger image assets.

Generalises tier1_visium_baseline_repair_pil.py (kept unchanged for the 2026-12-05 pilots) to public image sets:
  * positions: Space Ranger tissue_positions.csv (header) or tissue_positions_list.csv (no header);
  * image: the full-resolution microscope image (--image-scale 1) or a downsampled one (hires / lowres PNG, or a
    CytAssist image), given with the Space Ranger scale factor that maps full-resolution pixels onto it;
  * registration: delivered spot coordinates are fitted to the full-resolution spot centres (affine least squares,
    same two-pixel test as before), then mapped onto the image with the scale factor;
  * the image is cropped (spot extent + 250 um) and resampled to 0.5 um per pixel (Lanczos), as in the pilots. An image
    coarser than --native-mpp-max um/px is upsampled and the run is labelled 'degraded' (input tier); otherwise 'native'.
Writes <out>/image_input.json (tier, source/target um/px, scale, registration residual) beside the archived outputs.

iStar combine step (2026-12-09): the archived run_application reads its ~36,600 per-gene cnts-super pickles one at a
time, which takes 4-6 h per slice on the shared filesystem. parallel_istar_combine() takes run_application's source
from the archived file (pinned by SHA-256), replaces only that loop with the same per-column load spread over threads,
and executes the result in the archived module. Every other line, the matrix layout, dtype, gene order and the h5ad
write are the archived ones.
"""

import argparse
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml

ISTAR_RECONSTRUCT_SHA256 = '22c93668c395b55c243313347d2982ba1ced8dffde64e8851966051003ba4b82'
ISTAR_SERIAL_COMBINE = """    matrix = np.empty((h*w, len(genes)), dtype=np.float32)
    for j, gene in enumerate(genes):
        with (work / "cnts-super" / (gene + ".pickle")).open("rb") as handle:
            grid = np.asarray(pickle.load(handle))
        assert grid.shape == (h, w)
        matrix[:, j] = grid.ravel()
"""
ISTAR_PARALLEL_COMBINE = """    matrix = np.empty((h*w, len(genes)), dtype=np.float32)
    def _load_column(j):
        with (work / "cnts-super" / (genes[j] + ".pickle")).open("rb") as handle:
            grid = np.asarray(pickle.load(handle))
        assert grid.shape == (h, w)
        matrix[:, j] = grid.ravel()
    from concurrent.futures import ThreadPoolExecutor as _Pool
    with _Pool(_COMBINE_THREADS) as _pool:
        for _ in _pool.map(_load_column, range(len(genes))):
            pass
"""


def parallel_istar_combine(module, archive, threads=16):
    """Replace the serial cnts-super loop of the archived iStar run_application with a threaded one (same result)."""
    digest = hashlib.sha256(Path(archive).read_bytes()).hexdigest()
    if digest != ISTAR_RECONSTRUCT_SHA256:
        raise ValueError(f'archived iStar reconstruct.py changed ({digest}); the combine patch targets {ISTAR_RECONSTRUCT_SHA256}')
    source = inspect.getsource(module.run_application)
    if source.count(ISTAR_SERIAL_COMBINE) != 1:
        raise ValueError('archived iStar combine loop not found exactly once')
    namespace = module.__dict__
    namespace['_COMBINE_THREADS'] = threads
    exec(compile(source.replace(ISTAR_SERIAL_COMBINE, ISTAR_PARALLEL_COMBINE), str(archive), 'exec'), namespace)
    return dict(archive_sha256=digest, combine_threads=threads)


ISTAR_FAST = next((p for p in (Path(__file__).resolve().parent / 'istar_impute_fast.py',          # staged flat
                                Path(__file__).resolve().parent / 'baselines_qz' / 'istar_impute_fast.py')
                   if p.is_file()), Path(__file__).resolve().parent / 'istar_impute_fast.py')
ISTAR_PREP_STEPS = {'rescale.py': (), 'preprocess.py': ('he.jpg',), 'extract_features.py': ('embeddings-hist.pickle',),
                    'get_mask.py': ('mask-small.png',)}


def istar_fast_commands(out, n_states=5, fast=ISTAR_FAST):
    """Route the archived iStar steps through istar_impute_fast.py (prediction on the GPU, same values). When an
    earlier run of this output directory already trained every model state, the preprocessing / feature steps whose
    outputs exist are skipped (re-extracting features on the GPU need not be bit-identical) and impute.py reloads the
    saved states without further training (--load-saved --epochs=0) and keeps the gene files already written. Returns (restore, record)."""
    import subprocess
    work = Path(out) / 'native'
    real_run = subprocess.run
    states = [work / 'states' / f'{i:02d}' / 'model.pt' for i in range(n_states)]
    resume = all(p.is_file() for p in states) and all((work / name).is_file()
                                                       for names in ISTAR_PREP_STEPS.values() for name in names)
    record = dict(fast_predict=str(fast), fast_predict_sha256=hashlib.sha256(Path(fast).read_bytes()).hexdigest(),
                  resumed_from_saved_states=resume, skipped_steps=[],
                  genes_present_at_start=len(list((work / 'cnts-super').glob('*.pickle'))) if resume else 0)

    def run(command, *args, **kwargs):
        script = next((Path(c).name for c in command if str(c).endswith('.py')), None)
        if resume and script in ISTAR_PREP_STEPS:
            record['skipped_steps'].append(script)
            print('ISTAR RESUME skip', script, flush=True)
            return subprocess.CompletedProcess(command, 0)
        if script == 'impute.py':
            upstream = next(str(c) for c in command if str(c).endswith('impute.py'))
            rest = list(command[command.index(upstream) + 1:])
            if resume:      # upstream --load-saved still trains --epochs more on top of the checkpoint: load only
                rest = [a for a in rest if not str(a).startswith('--epochs')] + ['--epochs=0', '--load-saved']
            command = [command[0], '-u', str(fast), upstream, *rest]
            print('ISTAR FAST', ' '.join(command[2:]), flush=True)
        return real_run(command, *args, **kwargs)

    subprocess.run = run

    def restore():
        subprocess.run = real_run
    return restore, record


POSITION_COLUMNS = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres']


def barcodes(index):
    values = pd.Index(index.astype(str))
    canonical = values.str.extract(r'([ACGT]{16}-[0-9]+)$', expand=False)
    if canonical.isna().any() or not canonical.is_unique:
        raise ValueError('observation IDs do not map uniquely to Visium barcodes')
    return canonical


def read_positions(path):
    head = pd.read_csv(path, nrows=1, header=None).iloc[0].astype(str).tolist()
    if 'barcode' in head:
        table = pd.read_csv(path, dtype={'barcode': str})
    else:
        table = pd.read_csv(path, header=None, names=POSITION_COLUMNS, dtype={'barcode': str})
    return table.set_index('barcode', verify_integrity=True)


def image_registration(spatial, positions):
    keys = barcodes(spatial.obs_names)
    table = read_positions(positions)
    columns = ['pxl_col_in_fullres', 'pxl_row_in_fullres']
    if not keys.isin(table.index).all():
        raise ValueError('Space Ranger positions do not cover the delivered spot axis')
    selected = table.loc[keys]
    if not selected['in_tissue'].eq(1).all():
        raise ValueError('the delivered spot axis includes off-tissue Space Ranger barcodes')
    xy = np.asarray(spatial.obsm['spatial'], dtype=float)[:, :2]
    native = selected[columns].to_numpy(float)
    design = np.column_stack((xy, np.ones(len(xy))))
    fit, _, rank, _ = np.linalg.lstsq(design, native, rcond=None)
    residual = np.linalg.norm(design @ fit - native, axis=1)
    if rank != 3 or not np.isfinite(fit).all() or residual.max() > 2:
        raise ValueError(f'delivered and Space Ranger coordinates fail the two-pixel registration test: {residual.max():.3f}')
    return fit[:2], fit[2], native, residual


def pitch_um_per_px(points, pitch_um=100.0):
    """Full-resolution um/px from the Visium centre-to-centre spot pitch (median nearest-neighbour distance of the
    in-tissue spots). Space Ranger's spot_diameter_fullres is not used for this: its implied spot size differs between
    releases (65 um in the E-MTAB/GSE210041 output, ~60 um for 10x-CRC, ~70 um for GSE276841 at a 100 um pitch)."""
    from scipy.spatial import cKDTree
    points = np.asarray(points, float)
    return pitch_um / float(np.median(cKDTree(points).query(points, k=2)[0][:, 1]))


def run(args):
    spatial = ad.read_h5ad(args.raw, backed='r')
    try:
        linear, shift, native, residual = image_registration(spatial, args.positions)
    finally:
        spatial.file.close()
    scalefactors = json.loads(args.scalefactors.read_text())
    if args.image_scale_key:
        scale = float(scalefactors[args.image_scale_key])
    else:
        scale = float(args.image_scale)
    full_mpp = pitch_um_per_px(native)
    image_mpp = full_mpp / scale
    if not (np.isfinite(image_mpp) and image_mpp > 0 and 0 < scale <= 1):
        raise ValueError(f'invalid image scale {scale} or spot scale')
    tier = 'native' if image_mpp <= args.native_mpp_max else 'degraded'
    linear, shift, native = linear * scale, shift * scale, native * scale     # delivered -> image pixels
    args.out.mkdir(parents=True, exist_ok=True)
    evidence = dict(max_registration_residual_px_fullres=float(residual.max()), n_spots=len(native),
                    positions=str(args.positions), raw=str(args.raw), image=str(args.image) if args.image else None,
                    image_scale=scale, image_scale_key=args.image_scale_key, fullres_um_per_px=full_mpp,
                    um_per_px_from='100 um spot pitch', spaceranger_spot_diameter_um=float(scalefactors['spot_diameter_fullres']) * full_mpp,
                    image_um_per_px=image_mpp, target_um_per_px=0.5, upsampling=image_mpp / 0.5, input_tier=tier,
                    native_mpp_max=args.native_mpp_max)
    if args.image is not None:
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        with Image.open(args.image) as probe:
            evidence['image_size'] = list(probe.size)
            if (native < 0).any() or (native >= np.array(probe.size)).any():
                raise ValueError('registered spot centres fall outside the image')
    (args.out / 'image_input.json').write_text(json.dumps(evidence, indent=2))
    print(json.dumps(evidence), flush=True)
    if args.preflight:
        return
    if args.image is None or args.archive is None:
        raise ValueError('give the image and the archived executable')
    from PIL import Image
    image = Image.open(args.image)
    bounds = np.array(image.size)
    if image.mode != 'RGB':
        image = image.convert('RGB')
    margin = 250 / image_mpp
    origin = np.maximum(np.floor(native.min(0) - margin).astype(int), 0)
    end = np.minimum(np.ceil(native.max(0) + margin).astype(int), bounds)
    width, height = end - origin
    target_mpp = 0.5
    resize = image_mpp / target_mpp
    spec = importlib.util.spec_from_file_location('archived_visium_baseline', args.archive)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if args.archive.parent.name == 'istar' and args.istar_fast:
        _restore_fast, fast_record = istar_fast_commands(args.out)
        (args.out / 'istar_fast.json').write_text(json.dumps(fast_record, indent=2))
        print('iStar fast prediction', json.dumps(fast_record), flush=True)
    if args.archive.parent.name == 'istar' and args.combine_threads > 1:
        patch = parallel_istar_combine(module, args.archive, args.combine_threads)
        (args.out / 'combine_patch.json').write_text(json.dumps(patch, indent=2))
        print('iStar combine step: threaded cnts-super load', json.dumps(patch), flush=True)

    def prepare_image(data, config, out):
        cropped = image.crop((int(origin[0]), int(origin[1]), int(origin[0] + width), int(origin[1] + height)))
        size = (max(1, int(round(cropped.width * resize))), max(1, int(round(cropped.height * resize))))
        cropped = cropped.resize(size, Image.LANCZOS)
        image_path = out / 'he-raw.jpg'
        cropped.save(str(image_path), format='JPEG', quality=92)
        transform = dict(linear=linear.tolist(), shift=shift.tolist(), crop_origin=origin.tolist(),
                         resize_scale=resize, xenium_mpp=1.0, target_mpp=target_mpp,
                         image_size=[cropped.width, cropped.height], native_visium=True,
                         input_tier=tier, source_um_per_px=image_mpp)
        (out / 'image_transform.json').write_text(json.dumps(transform, indent=2))
        return image_path, (native - origin) * resize, transform

    module.prepare_image = prepare_image
    config = yaml.safe_load(args.archive.with_name('config.yaml').read_text())
    config['paths']['root_dir'] = '/'
    config['inputs']['st']['path'] = str(args.raw)
    config['output'] = dict(dir=str(args.out), name='reconstructed')
    if 'spot_width_microns' in config['method']:
        config['method']['spot_width_microns'] = args.spot_diameter_um
    configuration = args.out / 'native_visium_config.yaml'
    configuration.write_text(yaml.safe_dump(config, sort_keys=False))
    module.run_application(configuration)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', type=Path, required=True, help='registered spatial input (spots x genes)')
    parser.add_argument('--positions', type=Path, required=True)
    parser.add_argument('--scalefactors', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--preflight', action='store_true')
    parser.add_argument('--image', type=Path)
    parser.add_argument('--archive', type=Path)
    parser.add_argument('--combine-threads', type=int, default=16,
                        help='iStar only: threads for the cnts-super combine step (1 = archived serial loop)')
    parser.add_argument('--image-scale-key', help='scalefactors key mapping full-resolution pixels to --image '
                                                  '(tissue_hires_scalef / tissue_lowres_scalef)')
    parser.add_argument('--image-scale', type=float, default=1.0, help='used when --image-scale-key is not given')
    parser.add_argument('--spot-diameter-um', type=float, default=55)
    parser.add_argument('--istar-fast', action='store_true',
                        help='iStar: prediction on the GPU via baselines_qz/istar_impute_fast.py (same values); resumes saved states')
    parser.add_argument('--native-mpp-max', type=float, default=1.0)
    run(parser.parse_args())


if __name__ == '__main__':
    main()
