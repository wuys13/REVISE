#!/usr/bin/env python3
"""Cut the H&E crops of the Sim2Real-ST P2CRC parts out of the public 10x slide, without downloading the slide.

The QZ notebooks reach cf.10xgenomics.com at about 25 KB/s per connection, so the 6.9 GB
Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_he_image.ome.tif cannot be fetched there. This script runs where the
link is fast, reads only the level-0 tiles that overlap each crop box through HTTP range requests, and writes exactly
the intermediate the archived TESLA / iStar prepare_image writes:

  crop box   = staged/<part>/crop_request.json (scripts/sim2real_sst_baselines.py stage: transformed truth-cell extent
               plus 250 um), clamped to the image size here, as the archived code does;
  he-raw.jpg = the level-0 crop, Lanczos-resized to 0.5 um/px, JPEG quality 92 (Pillow, as the Tier 1 variant
               tier1_visium_image_baseline.py; the archived code used libvips lanczos3 and Q=92);
  image_transform.json = linear, shift, crop_origin, resize_scale, xenium_mpp, target_mpp, image_size
               (the keys the archived reconstruct.py and evaluate.sample_grid read);
  image_source.json    = URL, slide size, TIFF layout, crop box, he-raw.jpg sha256.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path

URL = ('https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/'
       'Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_he_image.ome.tif')


def clamp_box(request, width, height):
    """Archived prepare_image: origin = max(floor(min - margin), 0), end = min(ceil(max + margin), image size)."""
    origin = [max(int(v), 0) for v in request['origin_unclamped']]
    end = [min(int(v), int(limit)) for v, limit in zip(request['end_unclamped'], (width, height))]
    if end[0] <= origin[0] or end[1] <= origin[1]:
        raise ValueError(f'crop box {origin}..{end} is empty in a {width} x {height} image')
    return origin, end


def adjust_request(request, margin_um=None, native=False):
    """The same crop request with another margin and, if native, no resize: he-raw.jpg keeps the slide's own pixel
    size (used by the iStar pixel-size variants, which let upstream rescale.py do the scaling)."""
    import math
    out = dict(request)
    if margin_um is not None:
        delta = (request['margin_microns'] - margin_um) / request['he_mpp']
        out['origin_unclamped'] = [int(math.floor(v + delta)) for v in request['origin_unclamped']]
        out['end_unclamped'] = [int(math.ceil(v - delta)) for v in request['end_unclamped']]
        out['margin_microns'] = margin_um
    if native:
        out['resize_scale'] = 1.0
        out['target_mpp'] = request['he_mpp']
    return out


def resized_size(width, height, scale):
    return max(1, int(round(width * scale))), max(1, int(round(height * scale)))


def read_region(page, handle, x0, y0, x1, y1):
    """Pixels [y0:y1, x0:x1] of a tiled chunky RGB page: only the tiles that overlap the box are read and decoded."""
    import numpy as np
    length, width = int(page.tilelength), int(page.tilewidth)
    across = -(-int(page.imagewidth) // width)
    out = np.zeros((y1 - y0, x1 - x0, 3), dtype=np.uint8)
    for ty in range(y0 // length, (y1 - 1) // length + 1):
        for tx in range(x0 // width, (x1 - 1) // width + 1):
            index = ty * across + tx
            count = int(page.databytecounts[index])
            if count == 0:
                continue
            handle.seek(int(page.dataoffsets[index]))
            tile = page.decode(handle.read(count), index)[0]
            tile = tile.reshape(tile.shape[-3:])                    # (length, width, samples)
            ys, xs = ty * length, tx * width
            a0, a1 = max(y0, ys), min(y1, ys + tile.shape[0])
            b0, b1 = max(x0, xs), min(x1, xs + tile.shape[1])
            out[a0 - y0:a1 - y0, b0 - x0:b1 - x0] = tile[a0 - ys:a1 - ys, b0 - xs:b1 - xs, :3]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--request', nargs='+', required=True, metavar='PART=crop_request.json')
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--url', default=URL)
    parser.add_argument('--block-mb', type=int, default=8)
    parser.add_argument('--margin-um', type=float, help='another margin than the request (250 um)')
    parser.add_argument('--native', action='store_true', help='no resize: he-raw.jpg at the slide pixel size')
    args = parser.parse_args()
    import fsspec
    import numpy as np
    import tifffile
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    fs = fsspec.filesystem('http', client_kwargs=dict(headers={'User-Agent': 'curl/8'}))
    size_bytes = fs.size(args.url)
    with fs.open(args.url, 'rb', block_size=args.block_mb << 20, cache_type='blockcache') as handle, \
            tifffile.TiffFile(handle, name='he_image.ome.tif') as tif:
        series = tif.series[0]
        page = series.levels[0].pages[0]
        axes = series.levels[0].axes
        shape = series.levels[0].shape
        height, width = shape[axes.index('Y')], shape[axes.index('X')]
        layout = dict(axes=axes, shape=list(shape), dtype=str(series.dtype), compression=page.compression.name,
                      photometric=page.photometric.name, tile=[int(page.tilelength), int(page.tilewidth)],
                      n_levels=len(series.levels), is_ome=bool(tif.is_ome))
        print('slide', json.dumps(layout), size_bytes, 'bytes', flush=True)
        if axes != 'YXS' or not page.is_tiled or page.planarconfig != 1:
            raise ValueError(f'expected a tiled chunky RGB level 0, got {layout}')
        for item in args.request:
            part, path = item.split('=', 1)
            request = adjust_request(json.loads(Path(path).read_text()), args.margin_um, args.native)
            origin, end = clamp_box(request, width, height)
            started = time.time()
            crop = read_region(page, handle, origin[0], origin[1], end[0], end[1])   # first three bands, as archived
            if crop.dtype != np.uint8 or crop.ndim != 3 or crop.shape[2] != 3:
                raise ValueError(f'unexpected crop {crop.shape} {crop.dtype}')
            cropped = Image.fromarray(crop, 'RGB')
            scale = float(request['resize_scale'])
            if scale != 1.0:
                cropped = cropped.resize(resized_size(cropped.width, cropped.height, scale), Image.LANCZOS)
            out = args.out / part
            out.mkdir(parents=True, exist_ok=True)
            cropped.save(str(out / 'he-raw.jpg'), format='JPEG', quality=92)
            transform = dict(linear=request['linear'], shift=request['shift'], crop_origin=origin, resize_scale=scale,
                             xenium_mpp=request['xenium_mpp'], target_mpp=request['target_mpp'],
                             image_size=[cropped.width, cropped.height])
            (out / 'image_transform.json').write_text(json.dumps(transform, indent=2))
            source = dict(url=args.url, slide_bytes=int(size_bytes), slide=layout, he_um_per_px=request['he_mpp'],
                          crop_origin=origin, crop_end=end, crop_size_level0=[end[0] - origin[0], end[1] - origin[1]],
                          clamped=origin != list(request['origin_unclamped']) or end != list(request['end_unclamped']),
                          resize='Pillow LANCZOS' if scale != 1.0 else 'none', margin_microns=request['margin_microns'],
                          jpeg_quality=92,
                          he_raw_sha256=hashlib.sha256((out / 'he-raw.jpg').read_bytes()).hexdigest(),
                          he_raw_bytes=(out / 'he-raw.jpg').stat().st_size, mean_rgb=crop.reshape(-1, 3).mean(0).round(2).tolist(),
                          tifffile=tifffile.__version__, pillow=Image.__version__,
                          created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
            (out / 'image_source.json').write_text(json.dumps(source, indent=2))
            print(part, json.dumps(source), round(time.time() - started, 1), 's', flush=True)


if __name__ == '__main__':
    main()
