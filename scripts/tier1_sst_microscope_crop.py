#!/usr/bin/env python3
"""Crop a Visium microscope H&E (full-resolution BTF/TIFF) to the in-tissue spot region and resample it, for the sST
nucleus route on slices whose public GEO image is only the CytAssist capture (10x-CRC Visium v2: P2CRC, P3NAT, P5NAT;
the microscope images are on the 10x Genomics dataset pages, 2026-12-18).

Runs on a small machine: the full-resolution page is memory-mapped when it is stored uncompressed and contiguous,
otherwise only the tiles under each strip are decoded; strips go into a memory-mapped output, so nothing holds the
whole slide. Writes, into --out:
  <name>.tif                    the crop, RGB, --target-mpp um/px, tiled JPEG (quality --quality)
  tissue_positions.csv          Space Ranger positions moved into the crop frame (pxl_* = (fullres - origin) * scale)
  scalefactors_json.json        frame note; the route stages it with image_scale_key = None (positions are crop pixels)
  crop.json                     source file + sha256 of positions, origin, scale, um/px from the 100 um spot pitch
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image
from scipy.spatial import cKDTree


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


class Region:
    """Rows/columns of the first (full-resolution) page without decoding the whole page."""

    def __init__(self, path):
        self.tif = tifffile.TiffFile(path)
        self.page = self.tif.pages[0]
        self.shape = self.page.shape
        self.mm = None
        if self.page.is_contiguous:
            self.mm = tifffile.memmap(path, page=0, mode='r')
        print('page', self.page.shape, self.page.dtype, 'compression', self.page.compression, 'tiled', self.page.is_tiled,
              'contiguous', self.page.is_contiguous, flush=True)

    def read(self, y0, y1, x0, x1):
        if self.mm is not None:
            return np.asarray(self.mm[y0:y1, x0:x1])
        pg = self.page
        if pg.is_tiled:
            th, tw = pg.tilelength, pg.tilewidth
        else:
            th, tw = pg.rowsperstrip, pg.imagewidth
        n_across = -(-pg.imagewidth // tw)
        out = np.zeros((y1 - y0, x1 - x0) + self.shape[2:], pg.dtype)
        fh = self.tif.filehandle
        for ty in range(y0 // th, -(-y1 // th)):
            for tx in range(x0 // tw, -(-x1 // tw)):
                index = ty * n_across + tx
                fh.seek(pg.dataoffsets[index])
                data = fh.read(pg.databytecounts[index])
                tile, _, _ = pg.decode(data, index, jpegtables=pg.jpegtables)
                tile = tile.reshape(tile.shape[-3:]) if tile.ndim > 3 else tile
                ys, xs = ty * th, tx * tw
                a0, a1 = max(y0, ys), min(y1, ys + tile.shape[0])
                b0, b1 = max(x0, xs), min(x1, xs + tile.shape[1])
                if a1 > a0 and b1 > b0:
                    out[a0 - y0:a1 - y0, b0 - x0:b1 - x0] = tile[a0 - ys:a1 - ys, b0 - xs:b1 - xs]
        return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--image', required=True)
    p.add_argument('--positions', required=True, help='Space Ranger tissue_positions.csv of the same section')
    p.add_argument('--scalefactors', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--name', required=True)
    p.add_argument('--target-mpp', type=float, default=0.5)
    p.add_argument('--margin-um', type=float, default=150.0)
    p.add_argument('--strip', type=int, default=2048, help='full-resolution rows read at a time')
    p.add_argument('--quality', type=int, default=90)
    a = p.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    pos = pd.read_csv(a.positions)
    tis = pos[pos.in_tissue == 1]
    xy = tis[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    full_mpp = 100.0 / float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
    margin = a.margin_um / full_mpp
    region = Region(a.image)
    H, W = region.shape[:2]
    x0, y0 = (np.floor(xy.min(0) - margin).astype(int)).clip(0)
    x1, y1 = np.ceil(xy.max(0) + margin).astype(int)
    x1, y1 = min(x1, W), min(y1, H)
    scale = full_mpp / a.target_mpp
    ow, oh = int(round((x1 - x0) * scale)), int(round((y1 - y0) * scale))
    print('slide', (H, W), 'crop', (x0, y0, x1, y1), 'full um/px', round(full_mpp, 4), '->', (ow, oh), flush=True)
    canvas = np.lib.format.open_memmap(out / 'canvas.npy', mode='w+', dtype=np.uint8, shape=(oh, ow, 3))
    for r in range(y0, y1, a.strip):
        r1 = min(r + a.strip, y1)
        block = region.read(r, r1, x0, x1)
        if block.ndim == 2:
            block = np.repeat(block[..., None], 3, axis=2)
        block = block[..., :3]
        if block.dtype != np.uint8:
            block = (block / (np.iinfo(block.dtype).max / 255)).astype(np.uint8)
        o0, o1 = int(round((r - y0) * scale)), int(round((r1 - y0) * scale))
        if o1 > o0:
            canvas[o0:o1] = np.asarray(Image.fromarray(block).resize((ow, o1 - o0), Image.LANCZOS))
        print('rows', r1 - y0, '/', y1 - y0, flush=True)
    canvas.flush()
    tif = out / f'{a.name}.tif'
    tifffile.imwrite(tif, canvas, tile=(512, 512), compression='jpeg', compressionargs={'level': a.quality}, photometric='rgb')
    del canvas
    (out / 'canvas.npy').unlink()

    moved = pos.copy()
    moved['pxl_col_in_fullres'] = (pos.pxl_col_in_fullres - x0) * scale
    moved['pxl_row_in_fullres'] = (pos.pxl_row_in_fullres - y0) * scale
    moved.to_csv(out / 'tissue_positions.csv', index=False)
    sf = json.loads(Path(a.scalefactors).read_text())
    (out / 'scalefactors_json.json').write_text(json.dumps(dict(
        spot_diameter_fullres=sf['spot_diameter_fullres'] * scale, frame=f'{a.name}.tif pixels (crop)',
        microscope_scalefactors=sf, crop_scale=scale), indent=1))
    (out / 'crop.json').write_text(json.dumps(dict(
        image=str(a.image), image_size_bytes=Path(a.image).stat().st_size, positions=str(a.positions),
        positions_sha256=sha256(a.positions), slide_shape=[int(H), int(W)], origin_fullres_px=[int(x0), int(y0)],
        end_fullres_px=[int(x1), int(y1)], full_um_per_px=full_mpp, scale=scale, target_um_per_px=a.target_mpp,
        crop_size=[ow, oh], margin_um=a.margin_um, jpeg_quality=a.quality, crop_tif_sha256=sha256(tif),
        crop_tif_bytes=tif.stat().st_size, n_in_tissue=int(len(tis))), indent=1))
    print('WROTE', tif, tif.stat().st_size, flush=True)


if __name__ == '__main__':
    main()
