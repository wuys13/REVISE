"""Verify completed CPU repair shards before including them in the cohort rollup."""

import csv
import hashlib
import json
from pathlib import Path


def read_json(path):
    with path.open() as stream:
        return json.load(stream)


def sha256(path):
    fingerprint = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            fingerprint.update(block)
    return fingerprint.hexdigest()


def verify_sample(directory, row, methods, metric_names, baseline, read_details):
    for method in methods:
        case = directory / method
        score = case / 'metrics.csv'
        frame = read_details(score)
        if (set(frame['metric']) != set(metric_names) or frame['metric'].duplicated().any()
                or set(frame['sample_id']) != {row['sample_id']} or set(frame['method']) != {method}
                or not set(frame['status']).issubset({'ok', 'n/a'})):
            raise ValueError(f'{method} metrics are incomplete or identify another result')
        core_path = case / 'receipt.json'
        if not core_path.is_file() and method in {'ResolVI', 'Proseg'} and set(frame['status']) == {'n/a'}:
            continue
        core = read_json(core_path)
        if (core['source_inputs'] != row['input_fingerprints']
                or core['reconstruction_receipt'] != row['receipt_path']
                or core['reconstruction_receipt_sha256'] != sha256(Path(row['receipt_path']))
                or core['metric_file_sha256'] != sha256(score)):
            raise ValueError(f'{method} scoring receipt differs from the registered run')
        stamp = Path(core['input_path']).stat()
        if (stamp.st_size, stamp.st_mtime_ns) != (core['input_size'], core['input_mtime_ns']):
            raise ValueError(f'{method} scored matrix changed')
        if method == 'SPLIT' and (core['baseline_receipt'] != baseline['record']
                                  or core['baseline_receipt_sha256'] != sha256(Path(baseline['record']))
                                  or core['input_path'] != baseline['output']
                                  or 'ok' not in set(frame['status'])):
            raise ValueError('SPLIT scoring did not verify the registered baseline output')
        with (case / 'units.csv').open(newline='') as stream:
            units = [item['unit_id'] for item in csv.DictReader(stream)]
        if not units or len(units) != len(set(units)) or len(units) != core['observation_rows']:
            raise ValueError(f'{method} spatial-unit export differs from the scoring receipt')


def ready_repairs(out, rows, methods, metric_names, config_path, read_details):
    config = read_json(config_path)
    if out.resolve() != Path(config['cohort']).resolve():
        return {}
    baseline = read_json(config_path.with_name('prepared_baseline_recipes.json'))
    coords = read_json(config_path.with_name('coordinate_overrides.json'))
    inventory = {row['sample_id']: row for row in rows}
    expected_inputs = sha256(out / 'reconstructed-receipt.json')
    accepted = {}
    for shard in config['shards']:
        root = Path(shard['output'])
        completion = root / 'completion.json'
        if not completion.is_file():
            continue
        try:
            receipt = read_json(completion)
            prepared, spatial = (root / name for name in ('baseline_recipes.json', 'coordinate_overrides.json'))
            if (receipt['node'] != shard['node'] or receipt['samples'] != shard['samples']
                    or receipt['output'] != str(root) or receipt['input_index_sha256'] != expected_inputs
                    or receipt['source_sha256'] != config['shard_source_sha256']
                    or receipt['shard_receipt_sha256'] != sha256(root / 'run_receipt.json')
                    or receipt['metric_table_sha256'] != sha256(root / 'metrics_long.csv')
                    or receipt['baseline_recipes_sha256'] != sha256(prepared)
                    or receipt['coordinate_overrides_sha256'] != sha256(spatial)):
                raise ValueError('shard identity or fingerprints differ')
            if any(sha256(root / 'scripts' / name) != digest for name, digest in receipt['source_sha256'].items()):
                raise ValueError('shard source changed')
            shard_baselines, shard_coordinates = read_json(prepared), read_json(spatial)
        except (OSError, KeyError, ValueError) as exc:
            print(f'Distributed repair skipped {root}: {exc}', flush=True)
            continue
        for sample in shard['samples']:
            directory = root / 'detail' / sample
            try:
                if sample in accepted or shard_coordinates[sample] != coords[sample]:
                    raise ValueError('slice assignment or coordinate override differs')
                entry = baseline[sample]['SPLIT']
                if shard_baselines[sample]['SPLIT'] != entry:
                    raise ValueError('SPLIT recipe differs from the approved baseline')
                row = inventory[sample]
                verify_sample(directory, row, methods[row['modality']], metric_names, entry, read_details)
            except (OSError, KeyError, ValueError) as exc:
                print(f'Distributed repair skipped {sample}: {exc}', flush=True)
                continue
            accepted[sample] = directory
    return accepted


def write_detail_index(out, distributed, rows, methods):
    index = out / 'distributed_repair_detail.csv'
    staged = index.with_suffix('.next')
    with staged.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('sample_id', 'method', 'detail_directory', 'metrics_csv', 'units_csv'))
        for row in rows:
            sample = row['sample_id']
            if sample not in distributed:
                continue
            for method in methods[row['modality']]:
                directory = distributed[sample] / method
                units = directory / 'units.csv'
                writer.writerow((sample, method, directory, directory / 'metrics.csv', units if units.is_file() else ''))
    staged.replace(index)
