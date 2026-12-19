"""Write the Tier 1 full-slice publication as one wide CSV per dataset, in one folder per modality.

Input is the publication's metrics_long.csv (one row per slice x method x metric). Each output row is one
slice x method; every planned method of the modality has a row, and every metric has a value column (the
published text, empty unless the status is ok) and a <metric>_status column. Datasets are the audited inventory
datasets; the file is named after the dataset field of the sample_id (<platform>__<dataset>__<sample>), with the
sample appended when that field is shared by several inventory datasets of the modality.
"""

import argparse
import hashlib
import json
from pathlib import Path
import shutil

import pandas as pd

METHODS = {
    'iST': ['Raw', 'REVISE', 'type-mean', 'Tangram', 'moscot', 'uniPort'],
    'hST': ['Raw', 'REVISE', 'type-mean', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg'],
    'sST': ['Raw', 'REVISE', 'type-mean', 'TESLA', 'iStar', 'Spotiphy'],
}
ID_COLUMNS = ['modality', 'platform', 'dataset', 'sample', 'sample_id', 'method', 'n_units']
TESLA_PILOT = 'TESLA comes from the sST pilot run'


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def method_notes(path):
    """(sample_id, method) -> note, from the registered slices' result.json fields."""
    notes = {}
    if path is None:
        return notes
    for sample, entry in json.loads(Path(path).read_text()).items():
        for method, note in entry.get('method_replacements', {}).items():
            notes[sample, method] = note or 'replacement registered for this slice'
        if entry.get('resolvi_replacement'):
            notes[sample, 'ResolVI'] = 'ResolVI retrained on the registered spatial input and registered as a replacement'
        if TESLA_PILOT in entry.get('registration_scope', ''):
            notes[sample, 'TESLA'] = 'from the sST TESLA pilot run, which reproduced the published Raw, REVISE and type-mean'
    return notes


def file_stems(inventory):
    """(modality, dataset name) -> ASCII file stem."""
    inventory = inventory.assign(key=inventory['sample_id'].str.split('__').str[1])
    stems = {}
    for (modality, key), group in inventory.groupby(['modality', 'key'], sort=True):
        names = sorted(set(group['dataset']))
        for name in names:
            if len(names) == 1:
                stems[modality, name] = key
                continue
            samples = sorted(group.loc[group['dataset'] == name, 'sample'])
            if len(samples) != 1:
                raise SystemExit(f'{modality}/{key} holds several datasets and {name} has several slices')
            stems[modality, name] = f'{key}-{samples[0]}'
    if len({(modality, stem) for (modality, _), stem in stems.items()}) != len(stems):
        raise SystemExit('two datasets of one modality would share a file name')
    return stems


def wide(long, inventory, notes, metrics):
    slices = inventory.set_index('sample_id')
    rows = []
    for (sample_id, method), group in long.groupby(['sample_id', 'method'], sort=False):
        group = group.set_index('metric')
        meta = slices.loc[sample_id]
        row = {'modality': meta['modality'], 'platform': group['platform'].iloc[0], 'dataset': meta['dataset'],
               'sample': meta['sample'], 'sample_id': sample_id, 'method': method,
               'n_units': max((int(v) for v in group['n_units'] if v != ''), default='')}
        for metric in metrics:
            row[metric] = group.at[metric, 'value'] if group.at[metric, 'status'] == 'ok' else ''
        for metric in metrics:
            row[f'{metric}_status'] = group.at[metric, 'status']
        row['method_note'] = notes.get((sample_id, method), '')
        rows.append(row)
    return pd.DataFrame(rows)


def check_round_trip(table, long, metrics):
    melted = table.melt(id_vars=['sample_id', 'method'], value_vars=metrics, var_name='metric', value_name='value')
    status = table.melt(id_vars=['sample_id', 'method'], value_vars=[f'{m}_status' for m in metrics],
                        var_name='metric', value_name='status')
    status['metric'] = status['metric'].str.removesuffix('_status')
    back = melted.merge(status, on=['sample_id', 'method', 'metric'], validate='one_to_one')
    source = long[['sample_id', 'method', 'metric', 'value', 'status']].copy()
    source.loc[source['status'] != 'ok', 'value'] = ''
    joined = source.merge(back, on=['sample_id', 'method', 'metric'], how='outer', suffixes=('_src', '_out'),
                          indicator=True, validate='one_to_one')
    bad = joined[(joined['_merge'] != 'both') | (joined['value_src'] != joined['value_out'])
                 | (joined['status_src'] != joined['status_out'])]
    if len(bad):
        raise SystemExit(f'round trip differs on {len(bad)} cells, e.g.\n{bad.head().to_string()}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--long', type=Path, required=True, help='publication metrics_long.csv')
    parser.add_argument('--inventory', type=Path, required=True, help='audited before-after-counts.csv')
    parser.add_argument('--notes', type=Path, help='per-slice registration notes (JSON keyed by sample_id)')
    parser.add_argument('--definitions', type=Path, help='metric-definitions.csv to copy next to the tables')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()

    long = pd.read_csv(args.long, dtype=str, keep_default_na=False)
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False, encoding='utf-8-sig')
    metrics = list(dict.fromkeys(long['metric']))
    if long.duplicated(['sample_id', 'method', 'metric']).any():
        raise SystemExit('the long table repeats a slice x method x metric')
    unknown = set(long['sample_id']) - set(inventory['sample_id'])
    if unknown:
        raise SystemExit(f'slices missing from the inventory: {sorted(unknown)}')
    planned = {(s, m) for s, modality in zip(inventory['sample_id'], inventory['modality']) for m in METHODS[modality]}
    present = set(zip(long['sample_id'], long['method']))
    if planned != present:
        raise SystemExit(f'planned and published slice x method differ: missing {sorted(planned - present)[:10]}, '
                         f'extra {sorted(present - planned)[:10]}')
    full = long.groupby(['sample_id', 'method'])['metric'].nunique()
    if (full != len(metrics)).any():
        raise SystemExit(f'some slice x method lacks a metric: {full[full != len(metrics)].head().to_dict()}')

    table = wide(long, inventory, method_notes(args.notes), metrics)
    check_round_trip(table, long, metrics)
    order = {(mod, m): i for mod, methods in METHODS.items() for i, m in enumerate(methods)}
    table['_order'] = [order[mod, m] for mod, m in zip(table['modality'], table['method'])]
    table = table.sort_values(['modality', 'dataset', 'sample_id', '_order']).drop(columns='_order')
    columns = ID_COLUMNS + metrics + [f'{m}_status' for m in metrics] + ['method_note']
    table = table[columns]

    stems = file_stems(inventory)
    args.out.mkdir(parents=True, exist_ok=False)
    index = []
    for (modality, dataset), group in table.groupby(['modality', 'dataset'], sort=True):
        path = args.out / modality / f'{stems[modality, dataset]}.csv'
        path.parent.mkdir(exist_ok=True)
        group.to_csv(path, index=False, encoding='utf-8-sig')
        index.append({'modality': modality, 'dataset': dataset, 'file': str(path.relative_to(args.out)),
                      'platforms': ';'.join(sorted(set(group['platform']))), 'slices': group['sample_id'].nunique(),
                      'methods': ';'.join(METHODS[modality]), 'rows': len(group),
                      'ok_cells': int((group[[f'{m}_status' for m in metrics]] == 'ok').to_numpy().sum()),
                      'sha256': sha256(path)})
    index = pd.DataFrame(index).sort_values(['modality', 'file'])
    index.to_csv(args.out / 'index.csv', index=False, encoding='utf-8-sig')
    if args.definitions:
        shutil.copyfile(args.definitions, args.out / 'metric-definitions.csv')
    print(json.dumps({'rows': len(table), 'files': len(index), 'slices': table['sample_id'].nunique(),
                      'slices_per_modality': table.groupby('modality')['sample_id'].nunique().to_dict(),
                      'metrics': len(metrics), 'status': long['status'].value_counts().to_dict()}))


if __name__ == '__main__':
    main()
