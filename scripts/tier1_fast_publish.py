"""Publish a live whole-slice rollup from the cohort and deferred-C4 workspaces."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import pandas as pd

from tier1_distributed_repair import ready_repairs
from tier1_full_slice import (
    METHODS, aggregate, inventory, metrics, read_method_details, sha256, write_csv, write_json,
)


def published_method(case, row, method):
    table = case / 'metrics.csv'
    if not table.is_file():
        return None
    try:
        frame = metrics.read_long(table)
        if (set(frame['sample_id']) != {row['sample_id']} or set(frame['method']) != {method}
                or set(frame['metric']) != set(metrics.METRICS) or frame['metric'].duplicated().any()):
            return None
        receipt = case / 'receipt.json'
        if 'ok' in set(frame['status']):
            if not receipt.is_file() or not (case / 'units.csv').is_file():
                return None
            saved = json.loads(receipt.read_text())
            if (saved['metric_file_sha256'] != sha256(table)
                    or saved['source_inputs'] != row['input_fingerprints']):
                return None
        return case, frame
    except (OSError, KeyError, ValueError):
        return None


def collect(rows, cohort, shards, pending, repaired):
    sources = {}
    for row in rows:
        sample = row['sample_id']
        methods = METHODS[row['modality']]
        original = cohort / 'detail' / sample
        source = repaired.get(sample, shards.get(sample, original))
        # Keep all methods on the same matched axis for independently prepared slices.
        selected = {m: published_method(source / m, row, m) for m in methods}
        if sample in shards and sample not in repaired:
            already_scored = {m: published_method(original / m, row, m) for m in methods}
            original_complete = all(item is not None and 'error' not in set(item[1]['status'])
                                    for item in already_scored.values())
            has_fast_result = any(item is not None and 'ok' in set(item[1]['status']) for item in selected.values())
            if original_complete or not has_fast_result:
                selected = already_scored
        for method, root in pending.get(sample, {}).items():
            if selected[method] is None:
                result = published_method(root / method, row, method)
                if result is not None:
                    receipt = json.loads((root / method / 'receipt.json').read_text())
                    if receipt['matched_unit_ids_sha256'] == sha256(original / 'matched_unit_ids.csv'):
                        selected[method] = result
        sources[sample] = selected
    return sources


def publish(rows, out, sources):
    index = []
    with TemporaryDirectory(dir=out, prefix='view-') as temporary:
        view = Path(temporary)
        cohort_view = {}
        for row in rows:
            sample = row['sample_id']
            directory = view / sample
            directory.mkdir()
            cohort_view[sample] = directory
            for method, result in sources[sample].items():
                if result is None:
                    continue
                case, _ = result
                path = case / 'metrics.csv'
                frame = read_method_details(path)
                c4 = frame.loc[frame['metric'] == metrics.C4_METRIC, 'status'].iloc[0]
                units = case / 'units.csv'
                (directory / method).symlink_to(case, target_is_directory=True)
                index.append({'sample_id': sample, 'method': method, 'metrics_csv': str(path),
                              'units_csv': str(units) if units.is_file() else '', 'c4_status': c4})
        summary = aggregate(rows, out, cohort_view)
    write_csv(out / 'detail_index.csv', pd.DataFrame(index))
    counts = {'published_method_files': len(index),
              'planned_method_files': sum(len(METHODS[row['modality']]) for row in rows),
              'published_unit_files': sum(bool(row['units_csv']) for row in index),
              'c4_pending_method_files': sum(row['c4_status'] == 'pending' for row in index),
              'metric_status_counts': summary, 'updated_unix': time.time()}
    write_json(out / 'progress.json', counts)
    print(json.dumps(counts), flush=True)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--cohort', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    rows = list(inventory(args.cohort, args.project))
    repaired = ready_repairs(args.cohort, rows, METHODS, metrics.METRICS,
                             Path(config['prepared_repairs']), read_method_details)
    shards = {sample: Path(work) / 'detail' / sample for work, samples in config['shards'].items()
              for sample in samples}
    pending = {sample: {method: Path(config['pending_root']) / 'detail' / sample for method in methods}
               for sample, methods in config['pending'].items()}
    args.out.mkdir(exist_ok=True)                   # a restarted publisher continues in its existing folder
    while True:
        sources = collect(rows, args.cohort, shards, pending, repaired)
        counts = publish(rows, args.out, sources)
        if counts['published_method_files'] == counts['planned_method_files']:
            return
        time.sleep(300)


if __name__ == '__main__':
    main()
