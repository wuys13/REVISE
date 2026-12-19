"""Use native Space Ranger spot registration with the archived TESLA/iStar runner.

Pillow variant of tier1_visium_baseline_repair.py for notebooks without the libvips system library: the same crop
(spot extent plus a 250 um margin), the same resize to 0.5 um per pixel (Lanczos) and the same JPEG quality."""

import argparse
import importlib.util
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml


def barcodes(index):
    values = pd.Index(index.astype(str))
    canonical = values.str.extract(r'([ACGT]{16}-[0-9]+)$', expand=False)
    if canonical.isna().any() or not canonical.is_unique:
        raise ValueError('observation IDs do not map uniquely to Visium barcodes')
    return canonical


def image_registration(spatial, positions):
    keys = barcodes(spatial.obs_names)
    table = pd.read_csv(positions, dtype={'barcode': str}).set_index('barcode', verify_integrity=True)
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


def run(args):
    spatial = ad.read_h5ad(args.raw, backed='r')
    try:
        linear, shift, native, residual = image_registration(spatial, args.positions)
    finally:
        spatial.file.close()
    args.out.mkdir(parents=True, exist_ok=True)
    evidence = dict(max_registration_residual_px=float(residual.max()), n_spots=len(native),
                    positions=str(args.positions), raw=str(args.raw))
    (args.out / 'spatial_registration.json').write_text(json.dumps(evidence, indent=2))
    print(evidence, flush=True)
    if args.preflight:
        return
    if args.image is None or args.scalefactors is None or args.archive is None:
        raise ValueError('give the microscope image, scalefactors and archived executable')
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    mpp = args.spot_diameter_um / json.loads(args.scalefactors.read_text())['spot_diameter_fullres']
    if mpp <= 0 or not np.isfinite(mpp):
        raise ValueError('invalid Space Ranger spot scale')
    image = Image.open(args.image)
    bounds = np.array(image.size)
    if (native < 0).any() or (native >= bounds).any():
        raise ValueError('registered spot centres fall outside the microscope image')
    if image.mode != 'RGB':
        image = image.convert('RGB')
    margin = 250 / mpp
    origin = np.maximum(np.floor(native.min(0) - margin).astype(int), 0)
    end = np.minimum(np.ceil(native.max(0) + margin).astype(int), bounds)
    width, height = end - origin
    target_mpp = 0.5
    resize = mpp / target_mpp
    spec = importlib.util.spec_from_file_location('archived_visium_baseline', args.archive)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    def prepare_image(data, config, out):
        cropped = image.crop((int(origin[0]), int(origin[1]), int(origin[0] + width), int(origin[1] + height)))
        size = (max(1, int(round(cropped.width * resize))), max(1, int(round(cropped.height * resize))))
        cropped = cropped.resize(size, Image.LANCZOS)
        image_path = out / 'he-raw.jpg'
        cropped.save(str(image_path), format='JPEG', quality=92)
        transform = dict(linear=linear.tolist(), shift=shift.tolist(), crop_origin=origin.tolist(),
                         resize_scale=resize, xenium_mpp=1.0, target_mpp=target_mpp,
                         image_size=[cropped.width, cropped.height], native_visium=True)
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
    parser.add_argument('--raw', type=Path, required=True)
    parser.add_argument('--positions', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--preflight', action='store_true')
    parser.add_argument('--image', type=Path)
    parser.add_argument('--scalefactors', type=Path)
    parser.add_argument('--archive', type=Path)
    parser.add_argument('--spot-diameter-um', type=float, default=55)
    args = parser.parse_args()
    run(args)


if __name__ == '__main__':
    main()
