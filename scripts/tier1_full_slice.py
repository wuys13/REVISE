"""Run the Tier 1 full-slice evaluation and combine the per-method CSVs."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import contextlib
import csv
import gc
import multiprocessing
import traceback
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

_DEPLOYED_C4_SETTINGS = Path(__file__).resolve().with_name('c4_settings.json')
_PREPARED_BASELINES = Path(__file__).resolve().with_name('prepared_baseline_recipes.json')
if _DEPLOYED_C4_SETTINGS.is_file():
    _settings = json.loads(_DEPLOYED_C4_SETTINGS.read_text())
    os.environ.setdefault('REVISE_TIER1_PACKAGE_ROOT', _settings['package_root'])

import tier1_metrics as metrics

METHODS = {
    'iST': ('Raw', 'REVISE', 'type-mean', 'Tangram', 'moscot-strict', 'uniPort', 'moscot'),
    'hST': ('Raw', 'REVISE', 'type-mean', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg'),
    'sST': ('Raw', 'REVISE', 'type-mean', 'TESLA', 'iStar', 'Spotiphy'),
}
COUNTS = ('before_observations', 'before_genes', 'after_cells', 'after_genes')
THREADS = {'OPENBLAS_NUM_THREADS': '8', 'OMP_NUM_THREADS': '8', 'MKL_NUM_THREADS': '8',
           'NUMBA_NUM_THREADS': '8'}


def write_json(path, payload):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + '\n')
    tmp.replace(path)


def write_csv(path, table):
    tmp = path.with_suffix('.tmp')
    table.to_csv(tmp, index=False)
    tmp.replace(path)


def sha256(path):
    fingerprint = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(2**20), b''):
            fingerprint.update(block)
    return fingerprint.hexdigest()


def baseline_file_state(path):
    path = Path(path).resolve()
    stat = path.stat()
    return {'path': str(path), 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def baseline_input_state(row):
    return {
        'registered_inputs': row['input_fingerprints'],
        'files': {key: baseline_file_state(row[key]) for key in ('spatial_input', 'reference', 'raw_path')},
        'coordinates': row['coordinates'],
        'reference_label': row['broad'],
    }


def verified_prepared_baseline(row, method, entry):
    path = Path(entry['prepared_receipt'])
    if sha256(path) != entry['prepared_receipt_sha256']:
        raise ValueError('preparation receipt checksum differs')
    receipt = json.loads(path.read_text())
    if (receipt['sample_id'], receipt['method']) != (row['sample_id'], method):
        raise ValueError('preparation receipt identifies a different slice or method')
    if receipt['inputs'] != baseline_input_state(row):
        raise ValueError('baseline inputs changed after preparation')
    if receipt['output'] != baseline_file_state(entry['output']):
        raise ValueError('prepared H5AD changed')
    native = Path(entry['record'])
    if sha256(native) != receipt['run_record_sha256'] or json.loads(native.read_text()).get('status') != 'ok':
        raise ValueError('native baseline receipt changed or failed')
    if sha256(Path(receipt['script'])) != receipt['script_sha256']:
        raise ValueError('baseline launcher changed after preparation')
    return receipt


def inventory(out, project):
    table = pd.read_csv(out / 'before-after-counts.csv')
    audit = json.loads((out / 'reconstructed-receipt.json').read_text())
    correction = pd.read_csv(out / 'xenium-crc-alltypes-counts.csv').set_index('sample_id')
    corrected_runs = json.loads((out / 'xenium-crc-alltypes-run.json').read_text())
    corrected_plans = corrected_runs['plan']['samples']
    audited = {row['sample_id']: row for row in audit['rows']}
    work = project / 'tier1_runs_20261117' / 'prep'
    manifest = json.loads((work / 'tier1_manifest.json').read_text())
    if isinstance(manifest, dict):
        manifest = manifest.get('entries', manifest.get('samples', manifest.get('datasets', [])))
    meta = {row['sample_id']: row for row in manifest}
    staged = {row['sample_id']: row for row in json.loads((work / 'staged.json').read_text())}
    for row in table.to_dict('records'):
        sid = row['sample_id']
        receipt = audited[sid]
        row['receipt_path'] = receipt['receipt_path']
        row['reference'] = receipt['inputs']['reference']['path']
        row['spatial_input'] = receipt['inputs']['spatial']['path']
        row['input_fingerprints'] = receipt['inputs']
        row['species'] = meta.get(sid, {}).get('species', '')
        row['broad'] = staged.get(sid, {}).get('broad')
        row['coordinates'] = staged.get(sid, {}).get('coordinates', {})
        if sid in correction.index:
            fixed = correction.loc[sid]
            root = Path(fixed['qz_sample_directory'])
            row.update(raw_path=str(root / 'raw.h5ad'), svc_path=str(root / 'SVC.h5ad'),
                       after_cells=int(fixed['corrected_reconstructed_cells']),
                       after_genes=int(fixed['corrected_reconstructed_genes']),
                       receipt_path=str(root / 'reconstruction.json'),
                       reference=corrected_plans[sid]['inputs']['reference']['path'],
                       spatial_input=corrected_plans[sid]['inputs']['spatial']['path'],
                       input_fingerprints=corrected_plans[sid]['inputs'])
        yield row


def matrix_axes(path):
    matrix = ad.read_h5ad(path, backed='r')
    try:
        if not matrix.obs_names.is_unique:
            raise ValueError(f'duplicate observation IDs in {path}')
        return matrix.obs_names.copy(), matrix.var_names.copy(), matrix.shape
    finally:
        matrix.file.close()


def verify_delivery(row):
    folder = Path(row['svc_path']).parent
    if not (folder / 'sample.yaml').is_file() or not Path(row['receipt_path']).is_file():
        raise FileNotFoundError('sample.yaml or reconstruction receipt is missing')
    expected = ((row['before_observations'], row['before_genes']), (row['after_cells'], row['after_genes']))
    for key, shape in zip(('raw_path', 'svc_path'), expected):
        if matrix_axes(row[key])[2] != shape:
            raise ValueError(f'{key} shape disagrees with the reconstruction inventory')


def positions(row, directory):
    if row['modality'] != 'sST':
        return None
    svc = Path(row['svc_path'])
    scale = row['coordinates'].get('microns_per_coordinate')
    if not scale or scale <= 0:
        return None
    path = directory / 'positions.csv'
    matrix = ad.read_h5ad(svc, backed='r')
    try:
        if 'spot_name' not in matrix.obs or 'spatial' not in matrix.obsm:
            return None
        radius = 27.5 / scale
        xy = np.asarray(matrix.obsm['spatial'], dtype=float)[:, :2]
        rng = np.random.default_rng(42)
        r = radius * np.sqrt(rng.random(len(xy)))
        theta = 2 * np.pi * rng.random(len(xy))
        xy += np.column_stack((r * np.cos(theta), r * np.sin(theta)))
        write_csv(path, pd.DataFrame({'cell_id': matrix.obs_names, 'x': xy[:, 0], 'y': xy[:, 1]}))
        return path
    finally:
        matrix.file.close()


def smooth(raw_path, method, dest):
    matrix = ad.read_h5ad(raw_path)
    xy = np.asarray(matrix.obsm['spatial'], dtype=float)[:, :2]
    tree = cKDTree(xy)
    if method == 'kNN':
        k = min(6, len(xy))
        target = tree.query(xy, k=k)[1].reshape(len(xy), k)
        source = np.broadcast_to(np.arange(len(xy))[:, None], target.shape)
        keep = source != target
        source, target = source[keep], target[keep]
        weights = np.ones(len(source))
    else:
        spacing = np.median(tree.query(xy, k=2)[0][:, 1])
        sigma = 2 * spacing
        if not np.isfinite(sigma) or sigma <= 0:
            raise ValueError('unable to infer positive spatial spacing for Gaussian kernel')
        pairs = tree.sparse_distance_matrix(tree, 3 * sigma, output_type='coo_matrix')
        source, target = pairs.row, pairs.col
        weights = np.exp(-.5 * (pairs.data / sigma) ** 2)
    graph = sparse.csr_matrix((weights.astype(np.float32), (source, target)), shape=(len(xy), len(xy)))
    totals = np.asarray(graph.sum(axis=1)).ravel()
    transform = sparse.diags(np.divide(1, totals, out=np.zeros_like(totals), where=totals > 0)) @ graph
    matrix.X = transform @ matrix.X
    tmp = dest.with_suffix('.tmp.h5ad')
    matrix.write_h5ad(tmp)
    tmp.replace(dest)


def missing(row, method, note, status='n/a'):
    return pd.DataFrame([
        dict(sample_id=row['sample_id'], modality=row['modality'], platform=row['platform'],
             method=method, metric=metric, value=np.nan, n_units=0, status=status, note=note)
        for metric in metrics.METRICS
    ])


def registered_archive(row, method, project):
    root = project / 'tier1_runs_20261117' / 'baselines_external'
    name = method.lower()
    archive = root / name / row['sample']
    record_path = archive / 'run_record.json'
    output = archive / 'reconstructed.h5ad'
    if not record_path.is_file() or not output.is_file():
        return None
    record = json.loads(record_path.read_text())
    if record.get('status') != 'ok' or record.get('method', '').lower() != name:
        return None
    expected = row['spatial_input']
    if name == 'proseg':
        # The published P2 assay pairs the 8 µm input with its parent 2 µm run.
        matched = row['sample_id'].endswith('__P2CRC') and record.get('sample') == 'P2CRC_VisiumHD'
    else:
        matched = Path(record.get('st', '')).resolve() == Path(expected).resolve()
    if not matched:
        return None
    if name in ('tangram', 'moscot', 'uniport', 'split'):
        previous = Path(record.get('reference', ''))
        expected = Path(row['reference'])
        if previous.resolve() != expected.resolve():
            # The archived CRC methods use the original version of the same donor-specific reference.
            expected_donor = f'adata_sc_all_reanno_{row["sample"]}.h5ad'
            if row['sample'] not in ('P1CRC', 'P2CRC', 'P5CRC') or previous.name != expected_donor:
                return None
            if not previous.is_file() or not expected.is_file():
                return None
            obs_a, genes_a, shape_a = matrix_axes(previous)
            obs_b, genes_b, shape_b = matrix_axes(expected)
            if shape_a != shape_b or set(obs_a) != set(obs_b) or set(genes_a) != set(genes_b):
                return None
    return dict(output=str(output), record=str(record_path),
                embedding_key='X_resolVI' if name == 'resolvi' else None)


def runner_input(source, destination, *, reference_label=None, coordinate_scale=None):
    backed = ad.read_h5ad(source, backed='r')
    try:
        needs_label = reference_label is not None and 'Level1' not in backed.obs
        needs_coordinates = coordinate_scale is not None and not {'x', 'y'}.issubset(backed.obs)
        if not needs_label and not needs_coordinates:
            return source
        if destination.is_file() and destination.stat().st_mtime_ns >= source.stat().st_mtime_ns:
            return destination
        if needs_label and reference_label not in backed.obs:
            raise ValueError(f'{source} is missing declared reference label {reference_label}')
        if needs_coordinates and ('spatial' not in backed.obsm or not np.isfinite(coordinate_scale) or coordinate_scale <= 0):
            raise ValueError(f'{source} lacks a validated coordinate conversion')
        prepared = backed.to_memory()
    finally:
        backed.file.close()
    if needs_label:
        prepared.obs['Level1'] = prepared.obs[reference_label]
    if needs_coordinates:
        prepared.obs[['x', 'y']] = np.asarray(prepared.obsm['spatial'])[:, :2] * coordinate_scale
    tmp = destination.with_suffix('.tmp.h5ad')
    prepared.write_h5ad(tmp)
    tmp.replace(destination)
    return destination


def labelled_ist_input(spatial, raw_path, destination):
    """Supply the delivered broad labels on the original spatial expression axis."""
    source = ad.read_h5ad(spatial, backed='r')
    try:
        if 'Level1' in source.obs and source.obs['Level1'].notna().any():
            return spatial
        if destination.is_file() and destination.stat().st_mtime_ns >= max(
            spatial.stat().st_mtime_ns, raw_path.stat().st_mtime_ns
        ):
            return destination
        raw = ad.read_h5ad(raw_path, backed='r')
        try:
            field = metrics._first_filled(raw.obs, metrics.LABEL_CANDIDATES)
            if field is None or not raw.obs_names.is_unique:
                raise ValueError('moscot requires a unique delivered broad-label axis')
            names = source.obs_names
            if not names.isin(raw.obs_names).all():
                if 'cell_id' not in source.obs:
                    raise ValueError('cannot align moscot spatial units to delivered broad labels')
                names = pd.Index(source.obs['cell_id'].astype(str))
            if not names.is_unique or not names.isin(raw.obs_names).all():
                raise ValueError('cannot align moscot spatial units to delivered broad labels')
            labels = raw.obs[field].reindex(names)
            if not labels.notna().any():
                raise ValueError('no delivered broad labels match the moscot input')
        finally:
            raw.file.close()
        prepared = source.to_memory(copy=True)
    finally:
        source.file.close()
    prepared.obs['Level1'] = pd.Categorical(labels)
    tmp = destination.with_suffix('.tmp.h5ad')
    prepared.write_h5ad(tmp)
    tmp.replace(destination)
    return destination


GAPFILL_ONLY = {'moscot-strict': 'the strict moscot run (tier1_moscot_strict_20261207)',
                'ResolVI': 'the gap-fill ResolVI run with expression export (tier1_hst_gapfill_20261207)',
                'Proseg': 'the gap-fill Proseg bin-input run (tier1_hst_gapfill_20261207)'}


def archived_recipe(row, method, directory, project, ist_runner=None):
    if method in GAPFILL_ONLY and os.environ.get('REVISE_TIER1_GAPFILL') == '1':
        raise FileNotFoundError(f'{method}: no registered output from {GAPFILL_ONLY[method]} for this slice')
    name = method.lower()
    commands = {'tangram': 'run_ist.py', 'moscot': 'run_ist.py', 'uniport': 'run_ist.py',
                'resolvi': 'run_resolvi.py', 'split': 'run_split.py'}
    if name not in commands:
        requirements = {
            'proseg': 'registered 2 µm transcript or bin source and aligned H&E',
            'tesla': 'registered full-resolution H&E with native Visium alignment',
            'istar': 'registered full-resolution H&E with native Visium alignment',
            'spotiphy': 'registered full-resolution H&E, compatible reference, and native Visium recipe',
        }
        raise FileNotFoundError(f'{method} requires {requirements[name]}; no matching input recipe in the inventory')
    if name == 'resolvi' and row['platform'] != 'Visium HD':
        raise FileNotFoundError('archived ResolVI configuration is designated for Visium HD')
    root = project / 'tier1_runs_20261117' / 'baselines_external'
    python = root / '_env' / f'venv_{name}' / 'bin' / 'python'
    script = root / '_scripts' / commands[name]
    if name in ('tangram', 'moscot', 'uniport') and ist_runner is not None:
        script = ist_runner
    for path in (python, script, Path(row['spatial_input'])):
        if not path.is_file():
            raise FileNotFoundError(f'{method} input or runtime missing: {path}')
    spatial = Path(row['spatial_input'])
    if name == 'moscot' and ist_runner is not None:
        spatial = labelled_ist_input(spatial, Path(row['raw_path']), directory / 'spatial_with_Level1.h5ad')
    if name == 'split':
        scale = row['coordinates'].get('microns_per_coordinate')
        if scale is None and row['coordinates'].get('unit') in ('um', 'micron'):
            scale = 1.0
        if scale is None:
            backed = ad.read_h5ad(spatial, backed='r')
            try:
                fields = set(backed.obs)
            finally:
                backed.file.close()
            if not {'x', 'y'}.issubset(fields):
                raise FileNotFoundError(f'SPLIT requires coordinates in microns: {spatial}')
        else:
            spatial = runner_input(spatial, directory / 'spatial_for_split.h5ad', coordinate_scale=float(scale))
    argv = [str(python), '-u', str(script), '--sample', row['sample_id'],
            '--st', str(spatial), '--out', str(directory)]
    if name in ('tangram', 'moscot', 'uniport'):
        argv.extend(['--method', name])
    if name != 'resolvi':
        if not Path(row['reference']).is_file():
            raise FileNotFoundError(f'{method} reference missing: {row["reference"]}')
        source_ref = Path(row['reference'])
        reference = runner_input(source_ref, directory / 'reference_with_Level1.h5ad',
                                 reference_label=row['broad'] or 'Level1')
        argv.extend(['--ref', str(reference)])
    env = dict(THREADS, BE_THREADS='8', MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0')
    if name in ('tangram', 'moscot', 'uniport') and ist_runner is not None:
        # These archived modules set Numba's thread count to one at import time.
        env.update(BE_THREADS='1', NUMBA_NUM_THREADS='1')
    return dict(argv=argv, output=str(directory / 'reconstructed.h5ad'),
                record=str(directory / 'run_record.json'), env=env,
                embedding_key='X_resolVI' if name == 'resolvi' else None)


def method_path(row, method, directory, project, baseline_map, ist_runner=None, *, balance_gpu_baselines=False,
                prepared_only=False):
    if method in {'Raw', 'type-mean'}:
        return Path(row['raw_path']), None, None
    if method == 'REVISE':
        return Path(row['svc_path']), None, None
    if method in {'kNN', 'Gaussian'}:
        out = directory / 'reconstructed.h5ad'
        if not out.exists():
            smooth(row['raw_path'], method, out)
        return out, None, None
    entry = baseline_map.get(row['sample_id'], {}).get(method)
    if entry is not None and 'prepared_receipt' in entry:
        try:
            verified_prepared_baseline(row, method, entry)
        except (OSError, KeyError, ValueError) as exc:
            print(f'PREPARED BASELINE SKIP {row["sample_id"]} {method}: {exc}', flush=True)
            entry = None
        else:
            print(f'PREPARED BASELINE REUSE {row["sample_id"]} {method}', flush=True)
    if entry is None:
        entry = registered_archive(row, method, project)
    if entry is None:
        entry = archived_recipe(row, method, directory, project, ist_runner)
    output = Path(entry['output'])
    record = Path(entry['record']) if entry.get('record') else None
    succeeded = output.is_file() and (record is None or (
        record.is_file() and json.loads(record.read_text()).get('status') == 'ok'))
    if not succeeded and 'argv' in entry and prepared_only:
        # Baselines were prepared ahead on another notebook; report that run instead of starting one here.
        log = directory / 'baseline.log'
        tail = '\n'.join(log.read_text(errors='replace').splitlines()[-8:]) if log.is_file() else 'no baseline log'
        raise RuntimeError(f'{method} has no prepared output: {tail}')
    if not succeeded and 'argv' in entry:
        print(f'BASELINE {row["sample_id"]} {method}', flush=True)
        shared = directory.parents[2]
        env = {**os.environ, 'NUMPY_MADVISE_HUGEPAGE': '0', **entry.get('env', {})}
        with contextlib.ExitStack() as resources:
            if (balance_gpu_baselines and method in {'Tangram', 'moscot', 'uniPort', 'ResolVI'}
                    and 'CUDA_VISIBLE_DEVICES' not in env):
                from tier1_gpu import gpu_slot

                card = resources.enter_context(gpu_slot(project, min_free_mib=12288 if method == 'ResolVI' else 4096))
                gpu_env = {'CUDA_VISIBLE_DEVICES': card['uuid']}
                if method == 'moscot':
                    gpu_env['XLA_PYTHON_CLIENT_PREALLOCATE'] = 'false'
                env.update(gpu_env)
                entry = {**entry, 'env': {**entry.get('env', {}), **gpu_env}, 'gpu_lease': card}
                print(f'BASELINE GPU {row["sample_id"]} {method} {card["uuid"]}', flush=True)
            else:
                lock = resources.enter_context((shared / '.baseline.lock').open('a'))
                fcntl.flock(lock, fcntl.LOCK_EX)
            write_json(directory / 'baseline_recipe.json', entry)
            log = resources.enter_context((directory / 'baseline.log').open('w'))
            result = subprocess.run(entry['argv'], cwd=entry.get('cwd', project), stdout=log,
                                    stderr=subprocess.STDOUT, env=env)
        if result.returncode:
            tail = '\n'.join((directory / 'baseline.log').read_text(errors='replace').splitlines()[-8:])
            raise RuntimeError(f'{method} exited {result.returncode}: {tail}')
    if not output.is_file():
        raise FileNotFoundError(f'{method} output missing: {output}')
    return output, entry.get('embedding_key'), record


def c4_inputs(argv):
    result = {}
    for option in ('--raw', '--adata', '--units-file', '--positions', '--cellphonedb'):
        if option not in argv:
            continue
        p = Path(argv[argv.index(option) + 1])
        if option in ('--units-file', '--positions'):
            result[option] = sha256(p)
        else:
            stat = p.stat()
            result[option] = [stat.st_size, stat.st_mtime_ns]
    return result


def read_method_details(source):
    frame = metrics.read_long(source)
    c4 = (frame['metric'] == metrics.C4_METRIC) & (frame['status'] == 'pending')
    if not c4.any():
        return frame
    receipt = source.with_name('receipt.json')
    if not receipt.is_file():
        return frame
    core = json.loads(receipt.read_text())
    directory = source.parent / 'c4' / core['signature']
    data, metadata = directory / 'metrics.csv', directory / 'receipt.json'
    if not data.is_file() or not metadata.is_file():
        return frame
    saved = json.loads(metadata.read_text())
    if saved.get('core_metric_sha256') != core['metric_file_sha256'] or (
        sha256(source) != core['metric_file_sha256'] or sha256(data) != saved.get('metric_file_sha256')
    ):
        return frame
    result = metrics.read_long(data)
    identity = ['sample_id', 'modality', 'platform', 'method', 'metric']
    if len(result) != 1 or result[identity].iloc[0].to_dict() != frame.loc[c4, identity].iloc[0].to_dict():
        raise ValueError(f'C4 result identity mismatch: {data}')
    return pd.concat([frame.loc[~c4], result], ignore_index=True)


def run_slice(row, args, baseline_map):
    sample = args.out / 'detail' / row['sample_id']
    sample.mkdir(parents=True, exist_ok=True)
    verify_delivery(row)
    position_file = positions(row, sample)
    methods = METHODS[row['modality']]
    if args.core_only:
        methods = [m for m in methods if m in ('Raw', 'REVISE', 'type-mean', 'kNN', 'Gaussian')]
    # Complete the method inventory first so every expression-bearing method shares the same gene axis.
    outputs = {}
    for method in methods:
        directory = sample / method
        directory.mkdir(exist_ok=True)
        try:
            outputs[method] = method_path(row, method, directory, args.project, baseline_map, args.ist_runner,
                                          balance_gpu_baselines=args.balance_gpu_baselines,
                                          prepared_only=getattr(args, 'prepared_only', False))
        except Exception as exc:
            metric_file = directory / 'metrics.csv'
            write_csv(metric_file, missing(row, method, str(exc),
                                           'n/a' if isinstance(exc, FileNotFoundError) else 'error'))
    axes = {method: matrix_axes(path) for method, (path, _, _) in outputs.items()}
    paired = [method for method in outputs if axes[method][0].isin(axes['Raw'][0]).all()]
    matched = axes['Raw'][0]
    for method in paired:
        matched = matched.intersection(axes[method][0], sort=False)
    matched_file = sample / 'matched_unit_ids.csv'
    write_csv(matched_file, pd.DataFrame({'unit_id': matched}))
    common = list(dict.fromkeys(str(path) for path, embedding, _ in outputs.values() if embedding is None))

    def score_entry(entry):
        method, (path, embedding, baseline_receipt) = entry
        directory = sample / method
        destination = directory / 'metrics.csv'
        print(f'START {row["sample_id"]} {method} {axes[method][2]}', flush=True)
        elapsed = time.monotonic()
        temp = directory / 'computing.csv'
        temp.unlink(missing_ok=True)
        argv = [
            sys.executable, str(Path(metrics.__file__).resolve()), 'compute', '--full-slice',
            '--sample-id', row['sample_id'], '--platform', row['platform'], '--modality', row['modality'],
            '--method', method, '--raw', row['raw_path'], '--revise-h5ad', row['svc_path'],
            '--species', row['species'], '--aucell', args.aucell, '--detail', str(directory), '--out', str(temp),
            '--common-with', *common,
        ]
        if method not in ('Raw', 'type-mean'):
            argv.extend(['--adata', str(path)])
        if row['modality'] != 'sST' and method in paired:
            argv.extend(['--units-file', str(matched_file)])
        if row['modality'] == 'sST' and method == 'REVISE' and position_file is not None:
            argv.extend(['--positions', str(position_file)])
        if embedding:
            argv.extend(['--embedding-key', embedding])
        if method in ('moscot', 'moscot-strict', 'uniPort'):
            argv.extend(['--scale', 'lognorm'])
        if method == 'ResolVI' and embedding is None:
            argv.extend(['--scale', 'normalized'])      # gap-fill export: get_normalized_expression, library 1e4
        if getattr(args, 'resolution_protocol', False):
            argv.extend(['--resolution-file', str(sample / 'REVISE' / 'resolution.json')])
        if Path(row['reference']).is_file():
            argv.extend(['--reference', row['reference']])
            if row['broad']:
                argv.extend(['--reference-label-col', row['broad']])
        if args.gmt.is_file() and row['species'].lower() in metrics.HUMAN:
            argv.extend(['--gmt', str(args.gmt)])
        if args.cellphonedb.is_file():
            argv.extend(['--cellphonedb', str(args.cellphonedb)])
        # Keep compatible completed outputs when the scorer is staged under a new filename.
        identity_argv = list(argv)
        if args.signature_metrics_script:
            identity_argv[1] = str(args.signature_metrics_script)
        state = dict(argv=identity_argv, matched_unit_ids=sha256(matched_file),
                     source_inputs=row['input_fingerprints'],
                     expression_files={str(p): [p.stat().st_size, p.stat().st_mtime_ns]
                                       for p in map(Path, common)})
        signature = hashlib.sha256(json.dumps(state, sort_keys=True).encode()).hexdigest()
        receipt_file = directory / 'receipt.json'
        if receipt_file.is_file() and destination.is_file():
            saved = json.loads(receipt_file.read_text())
            if saved.get('signature') == signature and saved.get('metric_file_sha256') == sha256(destination):
                print(f'REUSE {row["sample_id"]} {method}', flush=True)
                return
        if args.defer_c4:
            argv.append('--defer-c4')
        if args.reuse_silhouette_distances:
            argv.append('--reuse-silhouette-distances')
        if args.exact_threads > 1:                  # same scores, so completed outputs keep their signature
            argv.extend(['--exact-threads', str(args.exact_threads)])
        failure = None
        with (directory / 'compute.log').open('w', buffering=1) as log:
            if args.isolate_scoring:
                process = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=False)
                if process.returncode:
                    failure = f'exit {process.returncode}'
            else:
                with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                    try:
                        metrics.main(argv[2:])
                    except (Exception, SystemExit) as exc:
                        failure = type(exc).__name__
                        traceback.print_exc()
                    finally:
                        gc.collect()
        if failure or not temp.is_file():
            log_tail = '\n'.join((directory / 'compute.log').read_text(errors='replace').splitlines()[-8:])
            write_csv(destination, missing(row, method, f'score failed ({failure or "missing output"}): {log_tail}', 'error'))
            print(f'ERROR {row["sample_id"]} {method} {failure}', flush=True)
            return
        temp.replace(destination)
        units = pd.read_csv(directory / 'units.csv', usecols=['unit_id'], dtype=str, keep_default_na=False)
        if list(units['unit_id']) != list(axes[method][0].astype(str)):
            raise ValueError(f'unit export axis differs from method input: {path}')
        write_json(directory / 'receipt.json', {
            'signature': signature, 'argv': argv, 'interpreter': sys.executable, 'input_path': str(path),
            'input_size': path.stat().st_size, 'input_mtime_ns': path.stat().st_mtime_ns,
            'source_inputs': row['input_fingerprints'], 'reconstruction_receipt': row['receipt_path'],
            'reconstruction_receipt_sha256': sha256(Path(row['receipt_path'])),
            'baseline_receipt': str(baseline_receipt) if baseline_receipt else None,
            'baseline_receipt_sha256': sha256(baseline_receipt) if baseline_receipt and baseline_receipt.is_file() else None,
            'metric_file_sha256': sha256(destination), 'observation_rows': len(units),
            'c4_inputs': c4_inputs(argv) if args.defer_c4 else None,
            'elapsed_seconds': round(time.monotonic() - elapsed, 2),
        })
        if args.defer_c4:
            c4_status = metrics.read_long(destination).set_index('metric').loc[metrics.C4_METRIC, 'status']
            if c4_status == 'pending':
                write_json(directory / 'c4_pending.json', {'signature': signature})
            else:
                (directory / 'c4_pending.json').unlink(missing_ok=True)
        print(f'DONE {row["sample_id"]} {method} {time.monotonic() - elapsed:.1f}s', flush=True)

    workers = getattr(args, 'method_workers', 1)
    pending = list(outputs.items())
    if getattr(args, 'resolution_protocol', False):
        # A1 protocol: REVISE selects the slice's Leiden resolution; every other method reads it afterwards.
        first = [entry for entry in pending if entry[0] == 'REVISE']
        if not first:
            for method in outputs:
                write_csv(sample / method / 'metrics.csv',
                          missing(row, method, 'REVISE output missing: no A1 resolution for this slice', 'error'))
            return
        score_entry(first[0])
        pending = [entry for entry in pending if entry[0] != 'REVISE']
    if workers == 1:
        for entry in pending:
            score_entry(entry)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(score_entry, pending):
                pass


def paired_summaries(long):
    oriented = metrics.oriented_scores(long)
    comparisons = []
    pending_c4 = metrics.unfinished_c4(long)
    for modality, methods in METHODS.items():
        subset = oriented[oriented['modality'] == modality]
        for method in methods:
            if method == 'REVISE':
                continue
            selected = subset[subset['method'].isin(['REVISE', method])]
            pair = selected.pivot(index=['sample_id', 'metric'], columns='method', values='score')
            if not {'REVISE', method}.issubset(pair.columns):
                continue
            pair = pair[['REVISE', method]].dropna()
            for item in metrics.SCORED:
                values = pair.loc[pair.index.get_level_values('metric') == item]
                if len(values):
                    comparisons.append((modality, method, item, values, 1))
            layers = {}
            for layer in 'ABC':
                names = {name for name in metrics.SCORED if metrics.METRICS[name].layer == layer}
                values = pair.loc[pair.index.get_level_values('metric').isin(names)]
                if layer == 'C':
                    incomplete = {sid for mode, sid, label in pending_c4
                                  if mode == modality and label in ('REVISE', method)}
                    values = values[~values.index.get_level_values('sample_id').isin(incomplete)]
                layers[layer] = values.groupby(level='sample_id').mean()
                if len(values):
                    comparisons.append((modality, method, f'{layer}_score', layers[layer],
                                        values.groupby(level='sample_id').size().mean()))
            common = layers['A'].index.intersection(layers['B'].index).intersection(layers['C'].index)
            if len(common):
                overall = sum(layer.loc[common] for layer in layers.values()) / 3
                comparisons.append((modality, method, 'overall', overall,
                                    pair.groupby(level='sample_id').size().loc[common].mean()))
    rows = []
    for modality, method, item, values, metric_count in comparisons:
        rows.append(dict(modality=modality, method='REVISE', reference_method=method, item=item, kind='paired',
                         n_pairs=len(values), mean_common_metrics=metric_count,
                         mean_revise_score=values['REVISE'].mean(), mean_reference_score=values[method].mean(),
                         mean_score_delta=(values['REVISE'] - values[method]).mean(),
                         wilcoxon_p=metrics._paired_p(values['REVISE'].to_numpy(), values[method].to_numpy())))
    return pd.DataFrame(rows)


def aggregate(rows, out, distributed=None):
    distributed = distributed or {}
    sample_table = []
    long = []
    for row in rows:
        data = {key: row[key] for key in ('modality', 'platform', 'dataset', 'sample', 'sample_id', *COUNTS)}
        for method in METHODS[row['modality']]:
            sample_dir = distributed.get(row['sample_id'], out / 'detail' / row['sample_id'])
            source = sample_dir / method / 'metrics.csv'
            frame = read_method_details(source) if source.is_file() else missing(row, method, 'awaiting calculation', 'pending')
            long.append(frame)
            c4 = frame.loc[frame['metric'] == metrics.C4_METRIC, 'status']
            data[f'{method}_C4_status'] = c4.iloc[0] if len(c4) else ''
            for m in metrics.SCORED:
                values = frame.loc[frame['metric'] == m, 'value']
                data[f'{method}_{m}'] = values.iloc[0] if len(values) else np.nan
        sample_table.append(data)
    long = pd.concat(long, ignore_index=True)
    long['value'] = pd.to_numeric(long['value'], errors='coerce')
    scores, by_sample = metrics.aggregate_scores(long, require_all_layers=True)
    table = pd.DataFrame(sample_table).rename(columns={
        'modality': 'Classification', 'platform': 'Platform', 'dataset': 'Dataset', 'sample': 'Sample'})
    if len(by_sample):
        layers = by_sample.set_index(['sample_id', 'method'])
        output_scores = {}
        for method in dict.fromkeys(m for group in METHODS.values() for m in group):
            part = layers.xs(method, level='method') if method in layers.index.get_level_values('method') else None
            for name in ('A_score', 'B_score', 'C_score', 'overall', 'A_n_metrics', 'B_n_metrics', 'C_n_metrics'):
                output_scores[f'{method}_{name}'] = (
                    part[name].reindex(table['sample_id']).to_numpy() if part is not None else np.nan)
        table = pd.concat([table, pd.DataFrame(output_scores)], axis=1)
    write_csv(out / 'metrics_by_sample.csv', table)
    write_csv(out / 'metrics_long.csv', long)
    scores = scores.drop(columns=[name for name in scores if name.endswith('_vs_Raw')])
    write_csv(out / 'scores_by_modality.csv', pd.concat([scores, paired_summaries(long)], ignore_index=True))
    return long['status'].value_counts().to_dict()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--gmt', type=Path, required=True)
    parser.add_argument('--cellphonedb', type=Path, required=True)
    parser.add_argument('--pilot', action='store_true')
    parser.add_argument('--core-only', action='store_true')
    parser.add_argument('--aucell', choices=['omicverse', 'rank'], default='omicverse')
    parser.add_argument('--aggregate-only', action='store_true')
    parser.add_argument('--aggregate-every', type=int, help='refresh cohort CSVs every N completed slices')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--method-workers', type=int, default=1, help='concurrent isolated scoring methods per slice')
    parser.add_argument('--retry-audit', type=Path, help='audit CSV that identifies slices to retry')
    parser.add_argument('--sample-id', action='append', help='limit this evaluation to the named slices')
    parser.add_argument('--largest-first', action='store_true', help='prioritize slices with the most spatial units')
    parser.add_argument('--retry-existing', action='store_true', help='include failures recorded after the audit')
    parser.add_argument('--coordinate-overrides', type=Path, help='verified sample-specific coordinate metadata')
    parser.add_argument('--ist-runner', type=Path, help='archived iST adapter with input-aware filtering')
    parser.add_argument('--isolate-scoring', action='store_true', help='run each scorer in a fresh interpreter')
    parser.add_argument('--balance-gpu-baselines', action='store_true', help='lease individual GPUs for compatible baselines')
    parser.add_argument('--prepared-only', action='store_true',
                        help='score with baselines prepared ahead; never start a baseline run here')
    parser.add_argument('--defer-c4', action='store_true', help='publish core scores while C4 runs separately')
    parser.add_argument('--reuse-silhouette-distances', action='store_true', help='reuse exact silhouette distances')
    parser.add_argument('--exact-threads', type=int, default=1,
                        help='threads per scorer for exact silhouette chunks and seeded C3 shuffles')
    parser.add_argument('--resolution-protocol', action='store_true',
                        help='A1: score REVISE first and cluster every method at the Leiden resolution chosen on REVISE')
    parser.add_argument('--signature-metrics-script', type=Path, help='prior scorer path used in cached receipts')
    args = parser.parse_args()
    if args.method_workers < 1 or (args.method_workers > 1 and not args.isolate_scoring):
        parser.error('parallel method scoring requires a positive worker count and --isolate-scoring')
    settings = {}
    if args.retry_audit and _DEPLOYED_C4_SETTINGS.is_file():
        settings = json.loads(_DEPLOYED_C4_SETTINGS.read_text())
        args.defer_c4 = settings['defer_c4']
        args.signature_metrics_script = Path(settings['signature_metrics_script'])
    if args.aggregate_every is None:
        args.aggregate_every = settings.get('aggregate_every', 1)
    args.reuse_silhouette_distances |= settings.get('reuse_silhouette_distances', False)
    args.balance_gpu_baselines |= settings.get('balance_gpu_baselines', False)
    if not isinstance(args.aggregate_every, int) or args.aggregate_every < 1:
        parser.error('--aggregate-every must be a positive integer')
    lock = (args.out / '.run.lock').open('w')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    rows = list(inventory(args.out, args.project))
    coordinates = json.loads(args.coordinate_overrides.read_text()) if args.coordinate_overrides else {}
    for row in rows:
        if row['sample_id'] in coordinates:
            row['coordinates'] = coordinates[row['sample_id']]
    if len(rows) != 116 or len({row['sample_id'] for row in rows}) != 116:
        raise ValueError('expected exactly 116 audited slices with unique IDs')
    manifest = args.out / 'baseline_recipes.json'
    baseline_map = json.loads(manifest.read_text()) if manifest.exists() else {}
    if args.retry_audit and _PREPARED_BASELINES.is_file():
        for sample_id, recipes in json.loads(_PREPARED_BASELINES.read_text()).items():
            registered = baseline_map.setdefault(sample_id, {})
            for method, recipe in recipes.items():
                registered.setdefault(method, recipe)
    distributed = {}
    distributed_config = Path(__file__).resolve().with_name('distributed_cpu_repairs.json')
    if (args.retry_audit or args.aggregate_only) and distributed_config.is_file():
        from tier1_distributed_repair import ready_repairs, write_detail_index

        distributed = ready_repairs(args.out, rows, METHODS, metrics.METRICS, distributed_config, read_method_details)
        if distributed:
            write_detail_index(args.out, distributed, rows, METHODS)
    if args.pilot:
        ids = {
            'Xenium__10x-CRC__P1CRC',
            min((r for r in rows if r['modality'] == 'hST'), key=lambda r: r['after_cells'])['sample_id'],
            min((r for r in rows if r['modality'] == 'sST'), key=lambda r: r['after_cells'])['sample_id'],
        }
        selected = [row for row in rows if row['sample_id'] in ids]
        selected.sort(key=lambda r: r['after_cells'])
    else:
        selected = sorted(rows, key=lambda row: row['after_cells'], reverse=args.largest_first)
    if args.retry_audit:
        audit = pd.read_csv(args.retry_audit)
        retry_ids = set(audit.loc[audit['status'] == 'failed', 'sample_id'])
        if args.retry_existing:
            for path in (args.out / 'detail').glob('*/*/metrics.csv'):
                with path.open() as handle:
                    if any(row['status'] == 'error' for row in csv.DictReader(handle)):
                        retry_ids.add(path.parent.parent.name)
        retry_ids.update(baseline_map)
        retry_ids.update(coordinates)
        selected = [row for row in selected if row['sample_id'] in retry_ids]
    if args.sample_id:
        selected = [row for row in selected if row['sample_id'] in args.sample_id]
        if len(selected) != len(set(args.sample_id)):
            raise ValueError('an explicitly selected slice is outside this evaluation')
    if distributed:
        selected = [row for row in selected if row['sample_id'] not in distributed]
        print(f'Reusing {len(distributed)} verified distributed repair slices', flush=True)
    refreshes = 0
    aggregate_seconds = 0.0

    def refresh():
        nonlocal refreshes, aggregate_seconds
        started = time.monotonic()
        counts = aggregate(rows, args.out, distributed)
        elapsed = time.monotonic() - started
        refreshes += 1
        aggregate_seconds += elapsed
        print(f'AGGREGATE {refreshes} {elapsed:.2f}s', flush=True)
        return counts

    if not args.aggregate_only and selected:
        refresh()
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context('fork')) as pool:
            submitted = {pool.submit(run_slice, row, args, baseline_map): row for row in selected}
            for completed, result in enumerate(as_completed(submitted), start=1):
                row = submitted[result]
                try:
                    result.result()
                except Exception as exc:
                    message = f'{type(exc).__name__}: {exc}'
                    print(f'SLICE ERROR {row["sample_id"]} {message}', flush=True)
                    for method in METHODS[row['modality']]:
                        dest = args.out / 'detail' / row['sample_id'] / method / 'metrics.csv'
                        if not dest.exists():
                            dest.parent.mkdir(parents=True, exist_ok=True)
                            write_csv(dest, missing(row, method, message, 'error'))
                if completed < len(submitted) and completed % args.aggregate_every == 0:
                    refresh()
    counts = refresh()
    print(json.dumps(counts), flush=True)
    definition = json.loads((args.out / 'deployment.json').read_text())
    write_json(args.out / 'run_receipt.json', {
        **definition, 'working_directory': str(args.out), 'interpreter': sys.executable,
        'python': sys.version, 'slice_count': len(rows), 'pilot': args.pilot, 'status_counts': counts,
        'aggregation': {'every_completed_slices': args.aggregate_every, 'refreshes': refreshes,
                        'elapsed_seconds': round(aggregate_seconds, 3)},
        **({'distributed_repair_detail': 'distributed_repair_detail.csv',
            'distributed_repair_slices': sorted(distributed)} if distributed else {}),
        'scope': 'full-slice scoring and observation-axis reconciliation per successful method',
        'outputs': ['metrics_by_sample.csv', 'metrics_long.csv', 'scores_by_modality.csv', 'detail/'],
    })


if __name__ == '__main__':
    main()
