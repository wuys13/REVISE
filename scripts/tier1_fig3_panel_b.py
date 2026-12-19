#!/usr/bin/env python3
"""Cut the Fig. 3 panel b tiles: one window per example section, the scored REVISE units inside it, and the image
(H&E, or the CytAssist image of the H&E-stained section) of the same window.

Inputs
  --staging   the unit tables, image crops and registration records that the QZ jobs in <out>/qz_jobs/ wrote
              (REVISE/fig3_panel_b_20261214/extract_v1 to extract_v4 on QZ). The unit tables are rows of the scorer's
              own detail/<sample>/REVISE/units.csv (tier1_protocol_rescore_20261209): unit id, delivered x/y, and the
              Level1 label REVISE is scored with; `included` units only.
  the three 10x slides are read here through HTTP range requests (only the tiles under the window); the three SPATCH
  windows were read from BioImage Archive S-BIAD1900 into --staging: the two strip-organised CosMx images by
  scripts/tier1_fig3_strip_crop.py, the tiled Visium HD one by remote_region() below.

Outputs, per tile, under --out/<key>/
  units_REVISE.csv   unit_id, x, y (delivered), u, v (window coordinates, 0..1, v down), label[, parent_spot]
  he.jpg             the window, resampled to --pixels square (absent when the section has no image)
  meta.json          window, coordinate transform, image source, unit source, counts
and --out/index.json listing the tiles in drawing order. scripts/tier1_fig3_layout_sketch.py draws them.
"""
import argparse
import hashlib
import io
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sim2real_he_crop import read_region  # noqa: E402

TEN_X = 'https://cf.10xgenomics.com/samples/'
XENIUM_CRC = TEN_X + ('xenium/2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/'
                      'Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_he_image.ome.tif')
VISIUM_HD_CRC = TEN_X + 'spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer_P2/Visium_HD_Human_Colon_Cancer_P2_tissue_image.btf'
VISIUM_HD_CRC_P5 = TEN_X + 'spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer_P5/Visium_HD_Human_Colon_Cancer_P5_tissue_image.btf'
# GSM8594561_P2CRC_alignment_file.json cytAssistInfo.transformImages: microscope pixels -> CytAssist image pixels
P2CRC_MICROSCOPE_TO_CYTASSIST = [[0.05963253397862138, 0.0003629392019556027, -1365.0375933825424],
                                 [0.0003629392019556027, -0.05963253397862138, 2606.266662018719], [0.0, 0.0, 1.0]]
# delivered Visium P2CRC coordinates -> tissue_positions pxl_col/pxl_row (least squares over 4,269 barcodes, residual 1e-10 px)
P2CRC_DELIVERED_TO_MICROSCOPE = [[0.0, 126.98332880320325, 0.0], [126.98332880320329, 0.0, 0.0], [0.0, 0.0, 1.0]]
SPATCH = 'BioImage Archive S-BIAD1900 web/'
SPATCH_NOTE = ('H&E of the same section (SPATCH, BioImage Archive S-BIAD1900), in the frame of the delivered coordinates: '
               'image pixel = delivered micron / H&E resolution')
# The SPATCH CosMx H&E images are displaced from the cell coordinates in the windows used here.
# HCC, measured on the 800 um crop: the shift that maximises the tissue darkness (6 um Gaussian) under the Hepatocyte
# centroids, searched over +-40 um in 1 um steps, is (15, 19) um; hepatocyte density x tissue darkness correlates 0.28
# unshifted and 0.43 at the peak.
# COAD, measured on the 900 um crop: cell density x (blue - red) of the image, both on a 2 um grid with a 4 um Gaussian,
# searched over +-50 um, peaks at (0, 20) um (0.25 unshifted, 0.46 at the peak); each of the 3 x 3 sub-blocks peaks
# within 2 um of it.
# The Visium HD OV window needs none (Epithelial bins x (blue - red): 0.69 unshifted, 0.71 at the peak, 8 um away).
COSMX_HCC_SHIFT_UM = (15.0, 19.0)
COSMX_COAD_SHIFT_UM = (0.0, 20.0)
COSMX_UM_PER_PX = (0.2207310612749426, 0.2207261891623441)      # uns['H&E resolution'] of the SPATCH CosMx h5ads
# SPATCH Visium HD OV (fresh frozen): 8 um bins are 7.4540 delivered units apart (fit of x, y on the bin row and column
# over the 22,270 bins of the staged box, residual 0.02), and image px = delivered unit / 0.352778, so one image
# pixel is 8 / 21.1292 um.
HDFF_OV_UM_PER_PX = 8.0 / (7.454001685468127 / 0.35277777777777775)
V2 = 'extract_v2_meta.json'      # staging records of the 2026-12-14 extractions: per sample, delivered -> image pixels and um per pixel
V4 = 'extract_v4_meta.json'
V5S = 'extract_v5_sst_meta.json'   # 2026-12-18: P24-T1 registration on its hires image (qz_jobs/15_sst.py)
# Xenium FFPE breast Rep1 (10x): he_imagealignment.csv maps H&E pixels to morphology pixels (0.2125 um/px)
XENIUM_REP1 = TEN_X + ('xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/'
                       'Xenium_FFPE_Human_Breast_Cancer_Rep1_he_image.ome.tif')
_REP1_ALIGN = np.array([[1.7125010585876286, 0.008345081015717404, -10397.19948741904],
                        [0.008345081015717404, -1.7125010585876286, 37211.538978661185], [0.0, 0.0, 1.0]])
XENIUM_REP1_TO_HE = (np.linalg.inv(_REP1_ALIGN) @ np.diag([1 / 0.2125, 1 / 0.2125, 1.0])).tolist()
XENIUM_REP1_UM_PER_PX = 0.2125 * float(np.sqrt(abs(np.linalg.det(_REP1_ALIGN[:2, :2]))))
# SPATCH Visium HD COAD (fresh frozen): bin pitch 7.4529 delivered units, as OV
HDFF_COAD_UM_PER_PX = 8.0 / (7.452886634245059 / 0.35277777777777775)
HIRES = 'Space Ranger hires image (about 4 um/px; no full-resolution image is public), spots registered by barcode'

I3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]


def cosmx_to_image(shift_um):
    """Delivered CosMx microns -> pixels of the SPATCH H&E, with the measured displacement of the image taken off."""
    kx, ky = COSMX_UM_PER_PX
    return [[1 / kx, 0.0, -shift_um[0] / kx], [0.0, 1 / ky, -shift_um[1] / ky], [0.0, 0.0, 1.0]]

# `palette`: tiles with the same value share one colour assignment (they are labelled with the same reference).
# `to_image` / `um_per_px` set to V2 are read from the staging record instead of being repeated here.
TILES = [
    # ---- left column: one row per platform class, two sections each
    dict(key='ist_breast', group='platform', row='iST', sample_id='Xenium__10x-FFPE__Rep1', platform='Xenium',
         tissue='breast cancer (Rep1)', unit='cell', table='Xenium__10x-FFPE__Rep1.boxW.REVISE.csv',
         to_image=XENIUM_REP1_TO_HE, image=dict(url=XENIUM_REP1), um_per_px=XENIUM_REP1_UM_PER_PX, center=[10538.85, 13674.23],
         window_um=700, mark_um=8, image_kind='H&E',
         image_note='post-Xenium H&E of the same section (10x), registered by the published he_imagealignment.csv',
         um_note='Xenium morphology 0.2125 um/px; H&E px = inverse(he_imagealignment) x delivered um / 0.2125; 0.3639 um per H&E px'),
    dict(key='ist_colon', group='platform', row='iST', sample_id='CosMx-SMI__SPATCH__COAD-cosmx-6k', platform='CosMx SMI',
         tissue='colon cancer', palette='spatch', unit='cell', table='CosMx-SMI__SPATCH__COAD-cosmx-6k.boxC.REVISE.csv',
         to_image=cosmx_to_image(COSMX_COAD_SHIFT_UM),
         image=dict(file='CosMx-SMI__SPATCH__COAD-cosmx-6k.crop.jpg', origin=[22196, 36920], scale=0.25,
                    source=SPATCH + 'nanostring/COAD/nanostring_COAD_HE.tif (32812 x 46378), box [22196:26280, 36920:41004], '
                           'every 4th row and 4-px column blocks, JPEG 88 (scripts/tier1_fig3_strip_crop.py)'),
         um_per_px=0.22073, center=[24238, 38872], window_um=700, mark_um=8, image_kind='H&E',
         image_note=SPATCH_NOTE + '; in this window the published image sits (0, 20) um off the cells, corrected here',
         um_note="uns['H&E resolution'] of the SPATCH h5ad: 0.220731 x 0.220726 um/px; image px = delivered um / resolution"),
    dict(key='hst_colon', group='platform', row='hST', sample_id='Visium-HD__SPATCH__COAD-visium-hd-ff', platform='Visium HD',
         tissue='colon cancer', palette='spatch', unit='8 µm bin', table='Visium-HD__SPATCH__COAD-visium-hd-ff.c1.REVISE.csv',
         to_image=[[1 / 0.35277777777777775, 0.0, 0.0], [0.0, 1 / 0.35277777777777775, 0.0], [0.0, 0.0, 1.0]],
         image=dict(file='Visium-HD__SPATCH__COAD-visium-hd-ff.crop.jpg', origin=[12022, 4126], scale=0.5,
                    source=SPATCH + 'hdff/COAD/hdff_COAD_HE.tif (22041 x 25554, 512-px tiles), box [12022:14030, 4126:6134], '
                           '2 x 2 box average, JPEG 88'),
         um_per_px=HDFF_COAD_UM_PER_PX, center=[13028.03, 5130.71], window_um=700, mark_um=8, image_kind='H&E', image_note=SPATCH_NOTE,
         um_note="8 um bin pitch = 7.4529 delivered units = 21.126 image px, so 0.3787 um/px; uns['H&E resolution'] taken as "
                 '0.352778 as for the OV fresh-frozen section (delivered units -> image px); epithelial bins sit on the glands'),
    dict(key='hst_crc_p5', group='platform', row='hST', sample_id='Visium-HD__10x-CRC__P5CRC', platform='Visium HD',
         tissue='colorectal cancer (P5)', palette='crc', unit='8 µm bin', table='Visium-HD__10x-CRC__P5CRC.boxT.REVISE.csv',
         to_image=I3, image=dict(url=VISIUM_HD_CRC_P5), um_per_px=0.27369340955762717, center=[51729, 55517], window_um=700, mark_um=8,
         image_kind='H&E', image_note='microscope H&E of the same section (10x); delivered coordinates are its pixels',
         um_note='Space Ranger microns_per_pixel in raw.h5ad uns'),
    dict(key='sst_lung', group='platform', row='sST', sample_id='Visium__E-MTAB-13530__P24-T1', platform='Visium',
         tissue='lung cancer (P24-T1)', unit='virtual cell', table='Visium__E-MTAB-13530__P24-T1.all.REVISE.csv',
         to_image=V5S, image=dict(file='Visium__E-MTAB-13530__P24-T1.hires.jpg', origin=[0, 0], scale=1.0,
                                  source='Space Ranger tissue_hires_image.png of E-MTAB-13530 P24-T1 (QZ tier1_sst_image_gapfill_20261214/assets), whole image, JPEG 90'),
         um_per_px=V5S, center=[467, 1427], window_um=1500, mark_um=8, image_kind='H&E', image_note=HIRES,
         um_note='100 um spot pitch = 219.914 full-resolution px; hires scale from scalefactors_json.json; 4.005 um per hires px'),
    dict(key='sst_breast', group='platform', row='sST', sample_id='Visium__zenodo.4739739__CID4465', platform='Visium',
         tissue='breast cancer', unit='virtual cell', table='Visium__zenodo.4739739__CID4465.all.REVISE.csv',
         to_image=V4, image=dict(file='Visium__zenodo.4739739__CID4465.hires.jpg', origin=[0, 0], scale=1.0,
                                 source='Zenodo 4739739 spatial.tar.gz spatial/CID4465_spatial/tissue_hires_image.png (2000 x 1914), whole image, JPEG 90'),
         um_per_px=V4, center=[1040, 455], window_um=1500, mark_um=8, image_kind='H&E', image_note=HIRES,
         um_note='100 um spot pitch = 109.000 full-resolution px; hires scale 0.207297'),
    # ---- right column: one row per tissue class, two sections each
    dict(key='tumor_liver', group='tissue', row='Human tumor', sample_id='CosMx-SMI__SPATCH__HCC-cosmx-6k', platform='CosMx SMI',
         tissue='liver cancer', unit='cell', table='CosMx-SMI__SPATCH__HCC-cosmx-6k.box.REVISE.csv',
         to_image=cosmx_to_image(COSMX_HCC_SHIFT_UM),
         image=dict(file='CosMx-SMI__SPATCH__HCC-cosmx-6k.crop.jpg', origin=[7700, 36244], scale=0.25,
                    source=SPATCH + 'nanostring/HCC/nanostring_HCC_HE.tif (34783 x 41740), box [7700:11328, 36244:39868], '
                           'every 4th row and 4-px column blocks, JPEG 88 (scripts/tier1_fig3_strip_crop.py)'),
         um_per_px=0.22073, center=[9514, 38056], window_um=700, mark_um=8, image_kind='H&E',
         image_note=SPATCH_NOTE + '; in this window the published image sits (15, 19) um off the cells, corrected here',
         um_note="uns['H&E resolution'] of the SPATCH h5ad: 0.220731 x 0.220726 um/px; image px = delivered um / resolution"),
    dict(key='tumor_ovary', group='tissue', row='Human tumor', sample_id='Visium-HD__SPATCH__OV-visium-hd-ff', platform='Visium HD',
         tissue='ovarian cancer', palette='spatch', unit='8 µm bin', table='Visium-HD__SPATCH__OV-visium-hd-ff.boxA.REVISE.csv',
         to_image=[[1 / 0.35277777777777775, 0.0, 0.0], [0.0, 1 / 0.35277777777777775, 0.0], [0.0, 0.0, 1.0]],
         image=dict(file='Visium-HD__SPATCH__OV-visium-hd-ff.crop.jpg', origin=[18000, 8646], scale=0.5,
                    source=SPATCH + 'hdff/OV/hdff_OV_HE.tif (26052 x 29564, 512-px tiles), box [18000:20268, 8646:10914], '
                           '2 x 2 box average, JPEG 88'),
         um_per_px=HDFF_OV_UM_PER_PX, center=[19134, 9780], window_um=700, mark_um=8, image_kind='H&E', image_note=SPATCH_NOTE,
         um_note="8 um bin pitch = 7.454 delivered units = 21.129 image px, so 0.3786 um/px; uns['H&E resolution'] is 0.352778 "
                 '(25.4 mm / 72) and only converts delivered units to image px'),
    dict(key='normal_colon', group='tissue', row='Human normal', sample_id='Visium__10x-CRC__P5NAT', platform='Visium',
         tissue='tumor-adjacent colon (P5)', palette='crc', unit='virtual cell', table='Visium__10x-CRC__P5NAT.box.REVISE.csv',
         to_image=V2, image=dict(file='Visium__10x-CRC__P5NAT.cytassist_crop.jpg', origin=[200, 900], scale=1.0,
                                 source='GEO GSM8594563_P5NAT_image.tif.gz (3000 x 3000 CytAssist image), crop [200:1500, 900:2300], JPEG 90'),
         um_per_px=V2, center=[900, 1680], window_um=1500, mark_um=8, flip_y=True,
         image_kind='CytAssist', image_note='CytAssist image of the H&E-stained section (4.7 um/px; the microscope H&E is not public), shown in the microscope orientation',
         um_note='100 um spot pitch = 364.936 microscope px; CytAssist px = microscope px x 0.05860'),
    dict(key='normal_colon_p3', group='tissue', row='Human normal', sample_id='Visium__10x-CRC__P3NAT', platform='Visium',
         tissue='tumor-adjacent colon (P3)', palette='crc', unit='virtual cell', table='Visium__10x-CRC__P3NAT.all.REVISE.csv',
         to_image=V4, image=dict(file='Visium__10x-CRC__P3NAT.cytassist_crop.jpg', origin=[1033, 555], scale=1.0,
                                 source='GEO GSM8594562_P3NAT_image.tif.gz (3000 x 3000 CytAssist image), crop [1033:2389, 555:2388], JPEG 88'),
         um_per_px=V4, center=[1856, 1116], window_um=2000, mark_um=8, flip_y=True,
         image_kind='CytAssist', image_note='CytAssist image of the H&E-stained section (4.6 um/px; the microscope H&E is not public), shown in the microscope orientation',
         um_note='100 um spot pitch = 364.969 microscope px; CytAssist px = microscope px x 0.05916'),
    dict(key='model_hippocampus', group='tissue', row='Model organism', sample_id='Xenium__Xenium-AD__FAD-1', platform='Xenium',
         tissue='mouse brain (5xFAD)', unit='cell', table='Xenium__Xenium-AD__FAD-1.box.REVISE.csv',
         to_image=I3, image=None, um_per_px=1.0, center=[2300, 2550], window_um=1500, mark_um=10,
         image_kind=None, image_note='the public deposit (Zenodo 10520022) holds the cell table only: no morphology image of this section',
         um_note='delivered coordinates are Xenium microns'),
    dict(key='model_cerebellum', group='tissue', row='Model organism', sample_id='Slide-seqV2__Slide-seqV2__cerebellum',
         platform='Slide-seqV2', tissue='mouse cerebellum', unit='bead', table='Slide-seqV2__Slide-seqV2__cerebellum.box.REVISE.csv',
         to_image=I3, image=None, um_per_px=0.65, center=[4400, 2300], window_um=1500, mark_um=10,
         image_kind=None, image_note='Slide-seqV2 does not image the tissue: the section is digested on the bead array, and the deposit is counts and bead positions',
         um_note='0.65 um per coordinate unit (Slide-seqV2 puck pixel); the median nearest-neighbour distance, 15.4 units, is then the 10 um bead'),
]


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def remote_region(url, x0, y0, x1, y1, target):
    """Level-0 box [x0:x1, y0:y1] of a remote tiled TIFF, read from the coarsest pyramid level that still has `target`
    pixels across. Returns the array, the level-0 coordinates of its first pixel, and the level's downsampling."""
    import fsspec
    import tifffile
    with fsspec.open(url, 'rb', block_size=1 << 22, cache_type='readahead').open() as handle:
        with tifffile.TiffFile(handle, name='slide.tif' if url.endswith('.btf') else 'slide.ome.tif') as tif:
            levels = tif.series[0].levels
            full = levels[0].shape
            pick, k = levels[0], 1.0
            for level in levels[1:]:
                scale = full[1] / level.shape[1]
                if (x1 - x0) / scale >= target:
                    pick, k = level, scale
            page = pick.pages[0]
            a, b = max(int(np.floor(x0 / k)), 0), max(int(np.floor(y0 / k)), 0)
            c, d = min(int(np.ceil(x1 / k)), int(page.imagewidth)), min(int(np.ceil(y1 / k)), int(page.imagelength))
            pixels = read_region(page, handle, a, b, c, d)
            layout = dict(size=[int(full[1]), int(full[0])], level_downsample=k, tile=[int(page.tilewidth), int(page.tilelength)],
                          compression=str(page.compression))
    return pixels, (a * k, b * k), k, layout


def cut(tile, staging, out, pixels):
    from PIL import Image
    if isinstance(tile['to_image'], str):                                                    # name of a staging record
        record = json.loads((staging / tile['to_image']).read_text())[tile['sample_id']]
        tile = dict(tile, to_image=record['delivered_to_image_px'], um_per_px=record['um_per_image_px'])
    A = np.array(tile['to_image'], float)
    side = tile['window_um'] / tile['um_per_px']                                             # window side, image px
    cx, cy = tile['center']
    x0, y0 = cx - side / 2, cy - side / 2
    flip = bool(tile.get('flip_y'))
    dest = out / tile['key']
    dest.mkdir(parents=True, exist_ok=True)
    unit, mark = tile['unit'], tile['mark_um']
    meta = dict(key=tile['key'], group=tile['group'], row=tile['row'], sample_id=tile['sample_id'], platform=tile['platform'],
                tissue=tile['tissue'], palette=tile.get('palette', tile['key']), window_um=tile['window_um'], um_per_image_px=tile['um_per_px'],
                um_note=tile['um_note'], delivered_to_image_px=A.tolist(), window_image_px=[x0, y0, x0 + side, y0 + side],
                flip_y=flip, image_kind=tile['image_kind'], image_note=tile['image_note'])
    raw_bytes = (staging / tile['table']).read_bytes()
    u = pd.read_csv(io.BytesIO(raw_bytes), dtype={'unit_id': str})
    if 'included' in u:
        u = u[u.included.astype(str) == 'True']
    p = np.c_[u.x.to_numpy(float), u.y.to_numpy(float), np.ones(len(u))] @ A.T
    u = u.assign(u=(p[:, 0] - x0) / side, v=(p[:, 1] - y0) / side)
    if flip:
        u['v'] = 1 - u['v']
    keep = u[u.u.between(0, 1) & u.v.between(0, 1)].rename(columns={'Level1': 'label'})
    cols = ['unit_id', 'x', 'y', 'u', 'v', 'label'] + [c for c in ('parent_spot',) if c in keep]
    keep = keep[cols].sort_values('unit_id').reset_index(drop=True)
    keep[['u', 'v']] = keep[['u', 'v']].round(5)
    data = keep.to_csv(index=False).encode()
    (dest / 'units_REVISE.csv').write_bytes(data)
    meta['units'] = dict(unit=unit, mark=mark, n_in_window=len(keep), staged_table=tile['table'], staged_table_sha256=sha256(raw_bytes),
                         sha256=sha256(data), labels=keep.label.value_counts().to_dict())
    if 'parent_spot' in keep:
        meta['units']['n_parent_spots'] = int(keep.parent_spot.nunique())
    image = tile['image']
    if image is not None:
        if 'url' in image:
            started = time.time()
            region, (rx, ry), k, layout = remote_region(image['url'], x0, y0, x0 + side, y0 + side, pixels)
            meta['image'] = dict(url=image['url'], read='HTTP range requests', seconds=round(time.time() - started, 1), **layout)
        else:
            raw = (staging / image['file']).read_bytes()
            region = np.asarray(Image.open(io.BytesIO(raw)).convert('RGB'))
            (rx, ry), k = image['origin'], 1.0 / image['scale']
            meta['image'] = dict(file=image['file'], file_sha256=sha256(raw), source=image['source'])
        box = ((x0 - rx) / k, (y0 - ry) / k, (x0 + side - rx) / k, (y0 + side - ry) / k)
        if box[0] < 0 or box[1] < 0 or box[2] > region.shape[1] or box[3] > region.shape[0]:
            raise ValueError(f'{tile["key"]}: window {box} leaves the image region {region.shape}')
        he = Image.fromarray(region).resize((pixels, pixels), Image.LANCZOS, box=box)
        if flip:
            he = he.transpose(Image.FLIP_TOP_BOTTOM)
        buffer = io.BytesIO()
        he.save(buffer, 'JPEG', quality=80, optimize=True)
        (dest / 'he.jpg').write_bytes(buffer.getvalue())
        meta['image'].update(output='he.jpg', output_pixels=pixels, output_sha256=sha256(buffer.getvalue()),
                             source_pixels_across=round(side / k, 1))
    else:
        meta['image'] = None
    (dest / 'meta.json').write_text(json.dumps(meta, indent=1, ensure_ascii=False) + '\n')
    return meta


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--staging', type=Path, required=True)
    parser.add_argument('--out', type=Path, default=Path('docs/development/reconstruction-analysis/fig3-20261214/panel_b_data'))
    parser.add_argument('--pixels', type=int, default=480)
    parser.add_argument('--only', nargs='*')
    args = parser.parse_args()
    index = []
    for tile in TILES:
        if args.only and tile['key'] not in args.only:
            index.append(json.loads((args.out / tile['key'] / 'meta.json').read_text()))
            continue
        meta = cut(tile, args.staging, args.out, args.pixels)
        index.append(meta)
        print(tile['key'], meta['units']['n_in_window'], meta['units']['unit'], (meta['image'] or {}).get('source_pixels_across'), flush=True)
    (args.out / 'index.json').write_text(json.dumps([m['key'] for m in index], indent=1) + '\n')


if __name__ == '__main__':
    main()
