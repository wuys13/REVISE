"""Run the archived gimVI recipe with bounded spatial-only prediction storage."""

from __future__ import annotations

import argparse
from contextlib import nullcontext
import hashlib
import importlib.util
from importlib.metadata import version
import json
import os
from pathlib import Path
import resource
import sys
import time

from tier1_gpu import gpu_slot


def write_spatial_prediction(path, template, batches, compare=None):
    import h5py
    import numpy as np

    temporary = path.with_suffix('.next.h5ad')
    template.write_h5ad(temporary)
    start = 0
    with h5py.File(temporary, 'r+') as handle:
        matrix = handle.create_dataset('X', template.shape, dtype='float32',
                                       chunks=(min(128, template.n_obs), min(1024, template.n_vars)))
        matrix.attrs['encoding-type'] = 'array'
        matrix.attrs['encoding-version'] = '0.2.0'
        for prediction in batches:
            end = start + len(prediction)
            if prediction.shape != (end - start, template.n_vars) or end > template.n_obs:
                raise ValueError('Unexpected gimVI prediction dimensions')
            if not np.isfinite(prediction).all() or (prediction < 0).any():
                raise ValueError('Invalid gimVI prediction values')
            if compare is not None:
                np.testing.assert_array_equal(prediction, compare[start:end])
            matrix[start:end] = prediction
            start = end
    if start != template.n_obs:
        raise ValueError(f'Predicted only {start} of {template.n_obs} spatial observations')
    temporary.replace(path)


def spatial_batches(model, spatial, batch_size):
    # The two-domains API enumerates the reference as mode 0 and spatial as mode 1.
    # Use the latter's registered loader and the same deterministic rate decoder.
    import torch
    from scvi import REGISTRY_KEYS

    loader = model._make_data_loader(spatial, batch_size=batch_size, shuffle=False)
    model.module.eval()
    with torch.inference_mode():
        for tensors in loader:
            x, batch, labels = (tensors[key].squeeze(0) for key in (
                REGISTRY_KEYS.X_KEY, REGISTRY_KEYS.BATCH_KEY, REGISTRY_KEYS.LABELS_KEY))
            yield model.module.sample_rate(x, 1, batch, labels, deterministic=True, decode_mode=None).cpu().numpy()


def input_fingerprint(path):
    stat = path.stat()
    return {'path': str(path), 'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def run(args, card):
    if card is not None:
        os.environ['CUDA_VISIBLE_DEVICES'] = card['uuid']
        print('GIMVI GPU', card, flush=True)

    print('GIMVI loading the pinned training environment', flush=True)
    spec = importlib.util.spec_from_file_location('archived_gimvi', args.archived_runner)
    archived = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(archived)
    import anndata as ad
    import numpy as np
    import scvi
    from scipy import sparse
    import torch
    import yaml
    from scvi.external import GIMVI

    if version('scvi-tools') != '1.3.3':
        raise RuntimeError('The spatial-only decoder was validated against scvi-tools 1.3.3')
    config = yaml.safe_load(args.archived_runner.with_name('config.yaml').read_text())
    config['paths']['root_dir'] = '/'
    config['inputs']['st']['path'] = str(args.spatial)
    config['inputs']['reference']['path'] = str(args.reference)
    config['output'] = {'dir': str(args.out), 'name': 'reconstructed'}
    config['method']['gpu'] = 0
    source = {name: input_fingerprint(path) for name, path in (
        ('spatial', args.spatial), ('reference', args.reference))}
    print('GIMVI loading inputs', flush=True)
    spatial, reference = archived.load_data(config)
    for name, matrix in (('spatial', spatial), ('reference', reference)):
        qc = config['preprocessing'][name]
        if qc.get('min_transcript_counts') is not None and 'transcript_counts' not in matrix.obs:
            qc['min_transcript_counts'] = None
            print(f'{name} lacks transcript_counts; skipping the annotated-transcript filter', flush=True)
    (args.out / 'config.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
    spatial, reference = archived.preprocess_data(spatial, reference, config)
    overlap = reference.var_names.intersection(spatial.var_names, sort=False)
    spatial_train = spatial[:, overlap].copy()
    if not len(overlap) or not spatial.obs_names.is_unique or not reference.var_names.is_unique:
        raise ValueError('gimVI inputs require shared genes and unique observation and reference gene IDs')
    for data in (reference, spatial_train):
        values = data.X.data if sparse.issparse(data.X) else np.asarray(data.X).reshape(-1)
        for i in range(0, len(values), 1 << 20):
            block = values[i:i + (1 << 20)]
            if not np.isfinite(block).all() or (block < 0).any() or (block != np.floor(block)).any():
                raise ValueError('gimVI requires nonnegative integer counts')
    scvi.settings.seed = config['execution']['seed']
    scvi.settings.dl_num_workers = 0
    torch.cuda.set_device(0)
    print('GIMVI CUDA', torch.cuda.get_device_name(0), 'shared genes', len(overlap), flush=True)
    GIMVI.setup_anndata(reference)
    GIMVI.setup_anndata(spatial_train)
    model = GIMVI(reference, spatial_train)
    settings = config['method']
    batch_size = settings['batch_size']
    started = time.monotonic()
    model.train(max_epochs=settings['max_epochs'], batch_size=batch_size,
                accelerator='gpu', devices=[0], enable_checkpointing=False)
    train_seconds = round(time.monotonic() - started, 3)
    print('GIMVI trained', train_seconds, flush=True)
    expected = None
    if args.verify_native:
        reference_values, expected = model.get_imputed_values(normalized=False, batch_size=batch_size)
        del reference_values
    template = ad.AnnData(obs=spatial.obs.copy(), var=reference.var.copy(),
                          obsm={'spatial': spatial.obsm['spatial'].copy()})
    template.uns['baseline_reconstruction'] = {
        'method': 'gimvi', 'version': version('scvi-tools'), 'expression_scale': 'gimvi_native_rate_normalized_false',
        'output_unit': 'input_ST_observation', 'st_path': str(args.spatial), 'reference_path': str(args.reference),
        'config_json': json.dumps(config),
    }
    output = args.out / 'reconstructed.h5ad'
    started = time.monotonic()
    write_spatial_prediction(output, template, spatial_batches(model, spatial_train, batch_size), expected)
    predict_seconds = round(time.monotonic() - started, 3)
    observed = ad.read_h5ad(output, backed='r')
    try:
        if (not observed.obs_names.equals(template.obs_names) or not observed.var_names.equals(template.var_names)
                or not np.array_equal(observed.obsm['spatial'], template.obsm['spatial'])):
            raise ValueError('gimVI output axes or coordinates changed')
    finally:
        observed.file.close()
    if source != {name: input_fingerprint(path) for name, path in (
            ('spatial', args.spatial), ('reference', args.reference))}:
        raise ValueError('gimVI inputs changed during the run')
    receipt = {'status': 'ok', 'sample_id': args.sample_id, 'source': source,
               'archived_runner_sha256': hashlib.sha256(args.archived_runner.read_bytes()).hexdigest(),
               'interpreter': sys.executable, 'scvi_tools': version('scvi-tools'), 'gpu': card,
               'gpu_peak_mib': round(torch.cuda.max_memory_allocated() / 2**20, 1),
               'host_peak_rss_mib': round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
               'train_seconds': train_seconds, 'predict_write_seconds': predict_seconds,
               'max_epochs': settings['max_epochs'], 'batch_size': batch_size, 'shared_genes': len(overlap),
               'output': input_fingerprint(output), 'shape': list(template.shape),
               'native_prediction_equal': True if args.verify_native else None}
    (args.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print('GIMVI COMPLETE', json.dumps(receipt), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--archived-runner', type=Path, required=True)
    parser.add_argument('--sample-id', required=True)
    parser.add_argument('--spatial', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--verify-native', action='store_true', help='compare with the native decoder on a small pilot')
    args = parser.parse_args()
    args.out.mkdir()
    lease = gpu_slot(args.project) if 'CUDA_VISIBLE_DEVICES' not in os.environ else nullcontext(None)
    with lease as card:
        run(args, card)


if __name__ == '__main__':
    main()
