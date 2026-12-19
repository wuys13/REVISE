"""Extract the per-unit data for Figure 3 panel e (run on QZ next to the full-slice evaluation folders).

For each representative slice and for Raw and REVISE this writes, below --out/<sample_id>/:
- umap_<method>.csv: UMAP of a Level1-stratified subsample of the scored units (same unit ids for Raw and
  REVISE where the two share units), from the expression matrix the scorer read (log1p of library-size normalized
  counts unless the matrix is already on a log scale; top-variance genes when the panel is large);
- window_<method>.csv: every scored unit inside one square window, with Level1, a subtype label (the scorer's
  subtype on iST, otherwise the method's cluster named after its majority Level1) and one Hallmark program score;
- meta.json: window bounds and how it was chosen, the program, counts, inputs and their sizes.
The window is chosen once per slice on the REVISE units: the square of the expected size (about --cells units for
cell or bin data, --spots spots for spot data) whose Level1 mix has the highest entropy while its two most common
types each make up at least 20 percent, i.e. an interface between two compartments.
"""

import argparse
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

PROGRAMS = ['HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION', 'HALLMARK_HYPOXIA', 'HALLMARK_INFLAMMATORY_RESPONSE',
            'HALLMARK_TNFA_SIGNALING_VIA_NFKB', 'HALLMARK_E2F_TARGETS']
UNIT_COLUMNS = ['unit_id', 'Level1', 'included', 'unit_type', 'x', 'y', 'cluster', 'subtype', 'parent_spot']


def log(*items):
    print(time.strftime('%H:%M:%S'), *items, flush=True)


def units(folder):
    head = pd.read_csv(folder / 'units.csv', nrows=0).columns
    table = pd.read_csv(folder / 'units.csv', usecols=[c for c in UNIT_COLUMNS if c in head], dtype={'unit_id': str},
                        keep_default_na=False, low_memory=False)
    table = table[table['included'].astype(str) == 'True'].copy()
    table['x'] = pd.to_numeric(table['x'], errors='coerce')
    table['y'] = pd.to_numeric(table['y'], errors='coerce')
    return table.dropna(subset=['x', 'y'])


def sublabels(table):
    if 'subtype' in table and (table['subtype'] != '').any():
        return table['subtype'].astype(str)
    cluster = table['cluster'].astype(str)
    majority = table.groupby(cluster)['Level1'].agg(lambda s: s.value_counts().index[0])
    return majority.reindex(cluster).to_numpy() + '|c' + cluster.to_numpy()


def matrix(path, ids, max_genes):
    import anndata as ad
    import scipy.sparse as sp
    data = ad.read_h5ad(path, backed='r')
    try:
        names = pd.Index(data.obs_names.astype(str))
        position = names.get_indexer(ids)
        if (position < 0).any():
            raise ValueError(f'{(position < 0).sum()} units missing from {path}')
        order = np.argsort(position)
        x = data.X[np.sort(position)]
        x = x.toarray() if sp.issparse(x) else np.asarray(x)
        x = x[np.argsort(order)]
        genes = np.asarray(data.var_names.astype(str))
    finally:
        data.file.close()
    x = x.astype(np.float32)
    integer = np.allclose(x[: min(len(x), 500)], np.round(x[: min(len(x), 500)]))
    if integer or x.max() > 30:
        total = x.sum(axis=1, keepdims=True)
        x = np.log1p(x / np.where(total > 0, total, 1) * 1e4)
        transform = 'normalize_total(1e4)+log1p'
    else:
        transform = 'as delivered (already log scale)'
    if x.shape[1] > max_genes:
        keep = np.argsort(x.var(axis=0))[::-1][:max_genes]
        x, genes = x[:, keep], genes[keep]
    return x, transform, len(genes)


def embed(x, seed):
    from sklearn.decomposition import PCA
    import umap
    x = x - x.mean(axis=0)
    sd = x.std(axis=0)
    x = np.clip(x / np.where(sd > 0, sd, 1), -10, 10)
    pcs = PCA(n_components=min(30, x.shape[1] - 1), random_state=seed).fit_transform(x)
    return umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=seed).fit_transform(pcs)


def stratified(table, n, seed):
    if len(table) <= n:
        return table['unit_id'].to_numpy()
    rng = np.random.default_rng(seed)
    share = table['Level1'].value_counts(normalize=True)
    picked = []
    for label, frac in share.items():
        ids = table.loc[table['Level1'] == label, 'unit_id'].to_numpy()
        k = max(1, min(len(ids), int(round(frac * n))))
        picked.append(rng.choice(ids, size=k, replace=False))
    return np.concatenate(picked)


def choose_window(table, target):
    target = min(target, max(30, len(table) // 6))   # small slices: a window of about a sixth of the units
    xy = table[['x', 'y']].to_numpy()
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    side = float(np.sqrt(target * float(np.prod(hi - lo)) / len(table)))
    step = side / 3
    for second in (0.2, 0.1, 0.0):          # relax the interface rule only when no square meets it
        best, best_score = None, -1.0
        for x0 in np.arange(lo[0], hi[0] - side + step, step):
            inx = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + side)
            for y0 in np.arange(lo[1], hi[1] - side + step, step):
                inside = inx & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + side)
                n = int(inside.sum())
                if n < 0.6 * target:
                    continue
                share = table.loc[inside, 'Level1'].value_counts(normalize=True)
                if second and (len(share) < 2 or share.iloc[1] < second):
                    continue
                entropy = float(-(share * np.log(share)).sum())
                if entropy > best_score:
                    best, best_score = (float(x0), float(y0), n), entropy
        if best is not None:
            return {'x0': best[0], 'y0': best[1], 'side': side, 'units_in_window': best[2],
                    'level1_entropy': best_score, 'min_second_type_share': second}
    raise ValueError('no window holds enough units')


def program_scores(folder, ids, program):
    path = folder / 'pathway_scores.csv'
    table = pd.read_csv(path, usecols=['unit_id', program], dtype={'unit_id': str})
    return table.set_index('unit_id')[program].reindex(ids).to_numpy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cases', type=Path, required=True, help='CSV: sample_id, method, detail folder')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--umap-units', type=int, default=8000)
    parser.add_argument('--cells', type=int, default=1200)
    parser.add_argument('--spots', type=int, default=45)
    parser.add_argument('--max-genes', type=int, default=2000)
    parser.add_argument('--seed', type=int, default=0)
    args = parser.parse_args()
    import anndata, sklearn, umap  # noqa: F401  fail before any slow read when one is missing
    args.out.mkdir(parents=True, exist_ok=False)
    cases = pd.read_csv(args.cases, names=['sample_id', 'method', 'folder'], dtype=str)
    failures = {}
    for sample, rows in cases.groupby('sample_id', sort=False):
        try:
            extract(sample, rows, args)
        except Exception as exc:                       # one slice must not stop the others
            failures[sample] = f'{type(exc).__name__}: {exc}'
            log('FAILED', sample, failures[sample])
    (args.out / 'failures.json').write_text(json.dumps(failures, indent=1))
    log('PANEL E DONE', len(failures), 'failures')


def extract(sample, rows, args):
    started = time.monotonic()
    folders = {m: Path(f) for m, f in zip(rows['method'], rows['folder'])}
    target = args.out / sample
    target.mkdir(exist_ok=True)
    tables = {m: units(f) for m, f in folders.items()}
    receipts = {m: json.loads((f / 'receipt.json').read_text())['argv'] for m, f in folders.items()}
    inputs = {m: argv[argv.index('--adata') + 1] if '--adata' in argv else argv[argv.index('--raw') + 1]
              for m, argv in receipts.items()}
    spot_data = (tables['Raw']['unit_type'] == 'spot').all()
    shared = np.intersect1d(tables['Raw']['unit_id'], tables['REVISE']['unit_id'])
    paired = len(shared) >= 0.9 * min(len(tables['Raw']), len(tables['REVISE']))
    log(sample, {m: len(t) for m, t in tables.items()}, 'spots' if spot_data else 'cells', 'paired', paired)
    meta = {'sample_id': sample, 'spot_data': bool(spot_data), 'paired_units': bool(paired),
            'inputs': {m: {'path': p, 'size': os.path.getsize(p)} for m, p in inputs.items()},
            'units_scored': {m: len(t) for m, t in tables.items()}}
    # e1: UMAP
    base = tables['Raw'][tables['Raw']['unit_id'].isin(shared)] if paired else None
    meta['umap'] = {}
    for method, table in tables.items():
        pool = base if paired else table
        ids = stratified(pool, args.umap_units, args.seed)
        x, transform, genes = matrix(inputs[method], ids, args.max_genes)
        coords = embed(x, args.seed)
        label = table.set_index('unit_id')['Level1'].reindex(ids).to_numpy()
        pd.DataFrame({'unit_id': ids, 'umap1': coords[:, 0].round(4), 'umap2': coords[:, 1].round(4),
                      'Level1': label}).to_csv(target / f'umap_{method}.csv', index=False)
        meta['umap'][method] = {'units': len(ids), 'genes': genes, 'transform': transform}
        log(sample, method, 'umap', len(ids), genes, transform)
    # e2/e3: one interface window
    reference = tables['Raw'] if spot_data else tables['REVISE']
    window = choose_window(reference, args.spots if spot_data else args.cells)
    meta['window'] = window
    headers = {m: set(pd.read_csv(f / 'pathway_scores.csv', nrows=0).columns) for m, f in folders.items()}
    program = next((p for p in PROGRAMS if all(p in h for h in headers.values())), None)
    meta['program'] = program
    for method, table in tables.items():
        x0, y0, side = window['x0'], window['y0'], window['side']
        inside = table[(table['x'] >= x0) & (table['x'] < x0 + side) & (table['y'] >= y0)
                       & (table['y'] < y0 + side)].copy()
        labels = pd.Series(sublabels(table), index=table.index)
        inside['sublabel'] = labels.reindex(inside.index).to_numpy()
        inside['program'] = program_scores(folders[method], inside['unit_id'].to_numpy(), program) \
            if program else np.nan
        keep = ['unit_id', 'x', 'y', 'Level1', 'sublabel', 'program', 'unit_type']
        inside[keep].to_csv(target / f'window_{method}.csv', index=False)
        meta.setdefault('window_units', {})[method] = len(inside)
        log(sample, method, 'window', len(inside), program)
    meta['elapsed_seconds'] = round(time.monotonic() - started, 1)
    (target / 'meta.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
