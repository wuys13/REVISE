"""Write the existing full-slice smoothing baselines with bounded memory."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from itertools import islice
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import time

import h5py
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree


def mmap_array(dataset, path, dtype):
    array = np.memmap(path, mode='w+', dtype=dtype, shape=dataset.shape)
    for start in range(0, len(array), 1 << 20):
        end = min(start + (1 << 20), len(array))
        array[start:end] = dataset[start:end]
    array.flush()
    return array


def staged_csr(group, scratch):
    if not isinstance(group, h5py.Group) or group.attrs.get('encoding-type') != 'csr_matrix':
        raise ValueError('The bounded smoother requires a registered CSR input matrix')
    shape = tuple(group.attrs['shape'])
    maximum = max(*shape, len(group['data']))
    dtype = np.int32 if maximum <= np.iinfo(np.int32).max else np.int64
    data = mmap_array(group['data'], scratch / 'data', group['data'].dtype)
    indices = mmap_array(group['indices'], scratch / 'indices', dtype)
    indptr = np.asarray(group['indptr'], dtype=dtype)
    matrix = sparse.csr_matrix((data, indices, indptr), shape=shape, copy=False)
    if not np.shares_memory(matrix.data, data) or not np.shares_memory(matrix.indices, indices):
        raise RuntimeError('Sparse input was copied out of the memory-mapped arrays')
    return matrix


def spatial_coordinates(handle):
    spatial = handle['obsm']['spatial']
    if not isinstance(spatial, h5py.Dataset) or spatial.ndim != 2 or spatial.shape[1] < 2:
        raise ValueError('The bounded smoother requires an array of spatial coordinates')
    return np.asarray(spatial, dtype=float)[:, :2]


def smoothed_rows(matrix, coords, method, block_rows, workers):
    tree = cKDTree(coords)
    count = len(coords)
    k = min(6, count)
    sigma = None
    if method == 'Gaussian':
        sigma = 2 * np.median(tree.query(coords, k=2)[0][:, 1])
        if not np.isfinite(sigma) or sigma <= 0:
            raise ValueError('unable to infer positive spatial spacing for Gaussian kernel')
    def windows():
        start = 0
        while start < count:
            end = min(start + block_rows, count)
            if sigma is not None:
                neighbors = tree.query_ball_point(coords[start:end], 3 * sigma, return_length=True)
                bounded = max(1, int(np.searchsorted(np.cumsum(neighbors), 2_000_000, side='right')))
                end = min(end, start + bounded)
            yield start, end
            start = end

    def transform_rows(window):
        start, end = window
        points = coords[start:end]
        if method == 'kNN':
            targets = tree.query(points, k=k)[1].reshape(len(points), k)
            sources = np.broadcast_to(np.arange(len(points))[:, None], targets.shape)
            keep = sources + start != targets
            row, col = sources[keep], targets[keep]
            weights = np.ones(len(row), dtype=np.float32)
        else:
            edges = cKDTree(points).sparse_distance_matrix(tree, 3 * sigma, output_type='coo_matrix')
            row, col = edges.row, edges.col
            weights = np.exp(-.5 * (edges.data / sigma) ** 2).astype(np.float32)
        graph = sparse.csr_matrix((weights, (row, col)), shape=(end - start, count))
        totals = np.asarray(graph.sum(axis=1)).ravel()
        transform = sparse.diags(np.divide(1, totals, out=np.zeros_like(totals), where=totals > 0)) @ graph
        return end, transform @ matrix

    planned = windows()
    if workers == 1:
        yield from map(transform_rows, planned)
        return
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while group := list(islice(planned, workers)):
            yield from pool.map(transform_rows, group)


def write_baseline(raw, dest, method, block_rows, workers=1):
    started = time.monotonic()
    stamp = raw.stat()
    pending = dest.with_suffix('.partial.h5ad')
    with TemporaryDirectory(prefix='revise-smooth-') as work:
        cache = Path(work)
        local = cache / 'raw.h5ad'
        shutil.copyfile(raw, local)
        with h5py.File(local) as original, h5py.File(pending, 'x') as output:
            matrix = staged_csr(original['X'], cache)
            coords = spatial_coordinates(original)
            if matrix.shape[0] != len(coords):
                raise ValueError('expression and coordinate axes differ')
            output.attrs.update(original.attrs)
            for key in original:
                if key != 'X':
                    original.copy(key, output)
            x = output.create_group('X')
            x.attrs.update({'encoding-type': 'csr_matrix', 'encoding-version': '0.1.0', 'shape': matrix.shape})
            data = x.create_dataset('data', shape=(0,), maxshape=(None,), chunks=(1 << 17,),
                                    dtype=np.result_type(np.float32, matrix.dtype))
            indices = x.create_dataset('indices', shape=(0,), maxshape=(None,), chunks=(1 << 17,), dtype=np.int32)
            indptr = x.create_dataset('indptr', shape=(matrix.shape[0] + 1,), dtype=np.int64)
            start, offset, last_report = 0, 0, time.monotonic()
            for end, block in smoothed_rows(matrix, coords, method, block_rows, workers):
                total = offset + block.nnz
                data.resize((total,))
                indices.resize((total,))
                data[offset:total] = block.data
                indices[offset:total] = block.indices
                indptr[start + 1:end + 1] = block.indptr[1:] + np.int64(offset)
                start, offset = end, total
                now = time.monotonic()
                if now - last_report >= 60 or end == matrix.shape[0]:
                    print(f'{method} wrote {end}/{matrix.shape[0]} rows and {offset} entries', flush=True)
                    last_report = now
            if start != matrix.shape[0]:
                raise ValueError('smoothing did not emit all rows')
            shape = list(matrix.shape)
    final_stamp = raw.stat()
    if (stamp.st_size, stamp.st_mtime_ns) != (final_stamp.st_size, final_stamp.st_mtime_ns):
        raise ValueError('raw matrix changed during preparation')
    with h5py.File(pending) as output:
        x = output['X']
        if (list(x.attrs['shape']) != shape or len(x['indptr']) != shape[0] + 1
                or len(x['data']) != len(x['indices']) or int(x['indptr'][-1]) != offset
                or not np.array_equal(spatial_coordinates(output), coords)):
            raise ValueError('written baseline has an invalid spatial or sparse axis')
    pending.replace(dest)
    return {'method': method, 'source': str(raw), 'source_size': stamp.st_size, 'source_mtime_ns': stamp.st_mtime_ns,
            'output': str(dest), 'shape': shape, 'nnz': offset, 'workers': workers,
            'elapsed_seconds': round(time.monotonic() - started, 2),
            'smoother_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', type=Path, required=True)
    parser.add_argument('--method', choices=['Gaussian', 'kNN'], required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--block-rows', type=int, default=256)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.block_rows < 1:
        parser.error('--block-rows must be positive')
    if args.workers < 1:
        parser.error('--workers must be positive')
    result = write_baseline(args.raw, args.out, args.method, args.block_rows, args.workers)
    args.out.with_name('smoothing_receipt.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
