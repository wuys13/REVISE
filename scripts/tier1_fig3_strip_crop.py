#!/usr/bin/env python3
"""Cut a region out of a remote strip-organised TIFF without downloading the file.

The SPATCH images in BioImage Archive S-BIAD1900 are single-page TIFFs of 1.5 to 7 GB, written in strips of one to
three rows (LZW, deflate or uncompressed) with no pyramid. A window of a few hundred microns needs only the strips
that hold its rows, and for a tile drawn a few hundred pixels across only every k-th of those.

    .venv/bin/python scripts/tier1_fig3_strip_crop.py --url <tif> --box X0 Y0 X1 Y1 --step 6 --out crop.jpg

`--box` is in full-resolution image pixels. Rows are sampled every `--step` rows (the rows that share a strip with a
sampled row are averaged with it), columns are averaged in blocks of `--step`. The JPEG is written next to a JSON
sidecar with its origin and scale, in the form `tier1_fig3_panel_b.py` reads (`origin`, `scale`).
Fetched byte ranges are cached, so an interrupted run resumes.
"""
import argparse
import bisect
import concurrent.futures as futures
import hashlib
import http.client
import io
import json
import os
import threading
import time
import urllib.parse
import zlib
from pathlib import Path

import numpy as np

MERGE_GAP, CHUNK = 1 << 20, 8 << 20                                                       # bytes
CACHE = Path(os.environ.get('STRIP_CACHE', Path.home() / '.cache/revise-session-scratch/strip_cache'))


_LOCAL = threading.local()


def fetch(url, start, end):
    """Bytes [start, end) of `url`, cached on disk. The archive refuses a good share of new connections, so each
    thread keeps one connection alive and a refused connection is retried at once."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / (hashlib.sha1(f'{url}|{start}|{end}'.encode()).hexdigest() + '.bin')
    if path.exists() and path.stat().st_size == end - start:
        return path.read_bytes()
    parts = urllib.parse.urlsplit(url)
    for attempt in range(400):
        try:
            if getattr(_LOCAL, 'host', None) != parts.netloc:
                _LOCAL.connection, _LOCAL.host = http.client.HTTPSConnection(parts.netloc, timeout=90), parts.netloc
            _LOCAL.connection.request('GET', parts.path, headers={'Range': f'bytes={start}-{end - 1}', 'User-Agent': 'Mozilla/5.0'})
            response = _LOCAL.connection.getresponse()
            data = response.read()
            if response.status == 206 and len(data) == end - start:
                scratch = path.with_suffix(f'.tmp{os.getpid()}-{threading.get_ident()}')
                scratch.write_bytes(data)
                scratch.replace(path)
                return data
        except (OSError, http.client.HTTPException):
            pass
        _LOCAL.host = None                                                                 # reconnect
        time.sleep(min(0.2 * (attempt + 1), 5))
    raise RuntimeError(f'could not read bytes {start}-{end} of {url}')


def layout(url):
    """Strip table of the first page, read through HTTP range requests."""
    import fsspec
    import tifffile
    for attempt in range(8):
        try:
            with fsspec.open(url, 'rb', block_size=1 << 18, cache_type='readahead').open() as handle:
                with tifffile.TiffFile(handle, name='slide.tif') as tif:
                    page = tif.pages[0]
                    if page.is_tiled or int(page.predictor) != 1 or int(page.compression) not in (1, 5, 8):
                        raise ValueError(f'unsupported layout: tiled={page.is_tiled} predictor={page.predictor} compression={page.compression}')
                    height, width = page.shape[:2]
                    return dict(height=int(height), width=int(width), samples=int(page.shape[2]) if page.ndim == 3 else 1,
                                dtype=str(page.dtype), rows_per_strip=min(int(page.rowsperstrip), int(height)),
                                compression=int(page.compression), offsets=list(page.dataoffsets), counts=list(page.databytecounts))
        except (OSError, ConnectionError) as error:
            last = error
            time.sleep(4)
    raise RuntimeError(f'could not read the TIFF header of {url}: {last}')


def decode(data, compression):
    if compression == 5:
        import imagecodecs
        return imagecodecs.lzw_decode(data)
    return zlib.decompress(data) if compression == 8 else data


def region(url, x0, y0, x1, y1, step, workers=4, progress=True):
    """Box [x0:x1, y0:y1] of the image, every `step`-th row and column block. Returns the array, its first pixel's
    full-resolution position, the downsampling, and a record of what was read."""
    info = layout(url)
    width, height, samples, rps = info['width'], info['height'], info['samples'], info['rows_per_strip']
    item = np.dtype(info['dtype']).itemsize
    x0, y0 = max(int(np.floor(x0 / step)) * step, 0), max(int(np.floor(y0 / step)) * step, 0)
    x1, y1 = min(int(np.ceil(x1 / step)) * step, width // step * step), min(int(np.ceil(y1 / step)) * step, height)
    rows = list(range(y0, y1, step))
    raw = info['compression'] == 1

    spans = []                                                                             # (row, first byte, last byte + 1)
    for row in rows:
        strip, inside = divmod(row, rps)
        if raw:                                                                            # only the columns needed
            start = info['offsets'][strip] + (inside * width + x0) * samples * item
            spans.append((row, start, start + (x1 - x0) * samples * item))
        else:
            spans.append((row, info['offsets'][strip], info['offsets'][strip] + info['counts'][strip]))
    # The archive answers about one request a second whatever its size, so neighbouring spans are read together.
    chunks = []
    for _, start, end in sorted(spans, key=lambda span: span[1]):
        if chunks and start - chunks[-1][1] <= MERGE_GAP and end - chunks[-1][0] <= CHUNK:
            chunks[-1][1] = max(chunks[-1][1], end)
        else:
            chunks.append([start, end])
    started, held = time.time(), {}
    with futures.ThreadPoolExecutor(workers) as pool:
        jobs = {pool.submit(fetch, url, start, end): (start, end) for start, end in chunks}
        for done, job in enumerate(futures.as_completed(jobs), 1):
            held[jobs[job]] = job.result()
            if progress and done % 10 == 0:
                print(f'  {done}/{len(chunks)} requests, {time.time() - started:.0f} s', flush=True)
    starts = sorted(held)                                                                  # (first byte, last byte + 1)

    def take(start, end):
        first, last = starts[bisect.bisect_right(starts, (start, float('inf'))) - 1]
        assert first <= start and end <= last, (first, last, start, end)
        return held[(first, last)][start - first:end - first]

    out = []
    for row, start, end in spans:
        if raw:
            line = np.frombuffer(take(start, end), info['dtype']).reshape(1, x1 - x0, samples)
        else:
            block = np.frombuffer(decode(take(start, end), info['compression']), info['dtype']).reshape(-1, width, samples)
            first = row // rps * rps
            use = [r - first for r in range(first, first + block.shape[0]) if y0 <= r < y1 and row <= r < row + step]
            line = block[use, x0:x1].astype(np.float32).mean(0, keepdims=True)
        out.append(line.reshape(1, (x1 - x0) // step, step, samples).astype(np.float32).mean(2))
    pixels = np.concatenate(out, 0)
    record = dict(size=[width, height], rows_per_strip=rps, compression={1: 'none', 5: 'LZW', 8: 'deflate'}[info['compression']],
                  dtype=info['dtype'], step=step, rows_read=len(rows), requests=len(chunks),
                  megabytes=round(sum(end - start for start, end in chunks) / 1e6, 1), seconds=round(time.time() - started, 1))
    return pixels, (x0, y0), step, record


def main():
    from PIL import Image
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--url', required=True)
    parser.add_argument('--box', type=float, nargs=4, required=True, metavar=('X0', 'Y0', 'X1', 'Y1'))
    parser.add_argument('--step', type=int, default=1)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--quality', type=int, default=88)
    args = parser.parse_args()
    pixels, origin, step, record = region(args.url, *args.box, args.step)
    if pixels.shape[2] == 1:                                                               # 16-bit stain: stretch to 8 bit
        low, high = np.percentile(pixels, [1, 99.8])
        pixels = np.repeat(np.clip((pixels - low) / max(high - low, 1) * 255, 0, 255), 3, 2)
    buffer = io.BytesIO()
    Image.fromarray(np.clip(np.rint(pixels), 0, 255).astype(np.uint8)).save(buffer, 'JPEG', quality=args.quality)
    args.out.write_bytes(buffer.getvalue())
    side = dict(file=args.out.name, url=args.url, origin=list(origin), scale=1 / step, shape=list(pixels.shape[:2]),
                sha256=hashlib.sha256(buffer.getvalue()).hexdigest(), **record)
    args.out.with_suffix('.json').write_text(json.dumps(side, indent=1) + '\n')
    print(json.dumps(side))


if __name__ == '__main__':
    main()
