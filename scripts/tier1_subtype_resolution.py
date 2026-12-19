"""C1 and C2 for hST and sST (spot level) with the subtype resolution selected on REVISE (user decision 2026-12-14).

hST and sST REVISE outputs carry no Level2, so the subtype metrics C1 and C2 need subtypes made by clustering. The rule
mirrors the A1 protocol (``revise_reference_resolution``): one Leiden resolution per slice, chosen on REVISE, then used
for every method of that slice.

* subtypes = Leiden inside each Level1 of the method's own scored units, on the method's own PCA embedding, on the A1
  protocol graph (``tier1_metrics.PROTOCOL_GRAPH``). A Level1 with fewer than ten units is kept whole.
* REVISE is scored at every resolution of the A1 grid (``tier1_metrics.RESOLUTION_GRID``). The selected resolution is
  the one with the highest C1 + C2 of REVISE (C2 alone where C1 cannot be computed); ties go to the lower resolution.
  Selecting on the scored metric favours REVISE by construction, as the A1 selection does; reports must say so.
* every other method is sub-clustered at that one resolution and scored the same way. C1 and C2 are computed as in the
  core scorer (``c1_region_specific_subtypes``; C2 = fraction of subtype pairs with |z| > 2 under 1,000 seeded label
  permutations on the spatial kNN graph).

Inputs are the finished core cases, read only (see tier1_subtype_uniform.py). Results go to an isolated root.

    run      --root R --modality hST|sST [--sample-id ...] [--workers N]
    collect  --root R --out long.csv [--grid-out revise_grid.csv]
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import fcntl
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_metrics as metrics  # noqa: E402
import tier1_subtype_uniform as base  # noqa: E402
from tier1_subtype_uniform import (METHODS, METRIC_NAMES, core_case, embedding_for, now, read, sha256, slices,  # noqa: E402
                                   switch, truthy, write_csv, write_json)

GRID = tuple(float(r) for r in metrics.RESOLUTION_GRID)
SELECTION = 'max C1 + C2 on REVISE (C2 alone where C1 is n/a); ties to the lower resolution'
MIN_UNITS = 10


class Case:
    """The scored units of one method of one slice, with the per-Level1 Leiden graphs built once."""

    def __init__(self, sid, modality, method):
        self.sid, self.modality, self.method = sid, modality, method
        found, self.reason = core_case(sid, modality, method)
        self.found = found
        self.ready = False
        if found is None:
            return
        self.case, self.argv, self.input_path = found
        self.seed = int(switch(self.argv, '--seed', 0))

    def signature(self):
        if self.found is None:
            return {'missing': self.reason}
        return {'core_metrics_sha256': sha256(self.case / 'metrics.csv'),
                'units_sha256': sha256(self.case / 'units.csv'),
                'input_state': [os.path.getsize(self.input_path), os.stat(self.input_path).st_mtime_ns],
                'metrics_module_sha256': sha256(metrics.__file__), 'script_sha256': sha256(Path(__file__).resolve()),
                'base_sha256': sha256(base.__file__), 'grid': list(GRID)}

    def load(self):
        units = pd.read_csv(self.case / 'units.csv', dtype={'unit_id': str}, keep_default_na=False).set_index('unit_id')
        eligible = truthy(units['included']) & units['Level1'].ne('')
        self.n = int(eligible.sum())
        self.reason = 'no embedding or fewer than ten units'
        emb = embedding_for(self.argv, self.input_path, self.method, units, eligible) if self.n >= MIN_UNITS else None
        if emb is None:
            return
        self.unit_ids = units.index[eligible]
        self.broad = units.loc[eligible, 'Level1'].to_numpy().astype(str)
        spatial = truthy(units.loc[eligible, 'spatial_eligible']).to_numpy()
        xy = units.loc[eligible, ['x', 'y']].apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
        self.spatial = spatial & np.isfinite(xy).all(axis=1)
        if self.spatial.sum() < 2:
            self.reason = 'needs finite spatial coordinates'
            return
        region = units.loc[eligible, 'region'].replace('', None).to_numpy()[self.spatial]
        self.region = None if pd.isna(region).all() else region
        self.spatial_graph = metrics.knn_graph(xy[self.spatial])
        self.graphs = {}
        for label in np.unique(self.broad):
            index = np.flatnonzero(self.broad == label)
            if len(index) >= MIN_UNITS:
                self.graphs[label] = (index, metrics._protocol_graph(emb[index], self.seed))
        self.ready = True

    def subtypes(self, resolution):
        fine = np.array([f'{label}|0' for label in self.broad], dtype=object)
        for label, (index, graph) in self.graphs.items():
            sub = metrics._protocol_leiden(graph, resolution, self.seed)
            if len(np.unique(sub)) >= 2:
                fine[index] = [f'{label}|{s}' for s in sub]
        return fine.astype(str)

    def score(self, resolution, detail=None):
        """{metric: Result}, the subtype labels and the number of Level1 types that were split."""
        if not self.ready:
            return {m: metrics.na(self.reason, getattr(self, 'n', 0)) for m in METRIC_NAMES}, None, 0
        fine = self.subtypes(resolution)
        split = len({b for b, f in zip(self.broad, fine) if not f.endswith('|0')})
        n = int(self.spatial.sum())
        note = f'subtypes=Leiden within Level1 at resolution {resolution:g} selected on REVISE; split Level1={split}'
        rows = {}
        c1, table = metrics.c1_region_specific_subtypes(self.broad[self.spatial], fine[self.spatial], self.region,
                                                        self.seed)
        rows['C1_region_subtypes'] = replace(c1, note=f'{note}; {c1.note}') if c1.status == 'ok' else c1
        if table is not None and detail is not None:
            write_csv(detail / 'region_enrichment.csv', table)
        categories = pd.Categorical(fine[self.spatial])
        if not split:               # every Level1 kept whole: C2 would measure Level1, not subtype, neighbourhoods
            rows['C2_nhood_enrichment'] = metrics.na(f'no Level1 splits at resolution {resolution:g}', n)
        else:
            z, contacts = metrics.full_slice_neighborhood_enrichment(self.spatial_graph, categories,
                                                                     metrics.N_PERMS_NHOOD, self.seed)
            left, right = np.triu_indices(len(z), k=1)
            if detail is not None:
                write_csv(detail / 'neighborhood_pairs.csv', pd.DataFrame({
                    'subtype_a': categories.categories[left], 'subtype_b': categories.categories[right],
                    'z_score': z[left, right], 'contacts': contacts[left, right]}))
            pairs = np.nan_to_num(np.asarray(z)[left, right])
            rows['C2_nhood_enrichment'] = metrics.ok(np.mean(np.abs(pairs) > 2), n,
                                                     f'{note}; subtypes={len(categories.categories)}; '
                                                     f'pairs={len(pairs)}; perms={metrics.N_PERMS_NHOOD}')
        return rows, fine, split


def selection_score(rows):
    values = [r.value for r in rows.values() if r.status == 'ok' and np.isfinite(r.value)]
    return float(np.sum(values)) if values else np.nan


def select_resolution(case, work):
    """Score REVISE on the grid. Returns (resolution or None, grid table)."""
    records = []
    for resolution in GRID:
        rows, fine, split = case.score(resolution)
        records.append({'resolution': resolution, 'split_level1': split,
                        'subtypes': 0 if fine is None else int(len(np.unique(fine))),
                        **{m: rows[m].value if rows[m].status == 'ok' else np.nan for m in METRIC_NAMES},
                        'selection_score': selection_score(rows)})
        print(time.strftime('%H:%M:%S'), case.sid, 'REVISE grid', records[-1], flush=True)
    table = pd.DataFrame(records)
    table['selected'] = False
    if table['selection_score'].notna().any():
        best = table['selection_score'].idxmax()           # first maximum = lowest resolution among ties
        table.loc[best, 'selected'] = True
        return float(table.loc[best, 'resolution']), table
    return None, table


def write_case(root, case, rows, fine, extra, signature):
    dest = root / 'work' / case.sid / case.method
    table = pd.DataFrame([{'sample_id': case.sid, 'modality': case.modality, 'method': case.method, 'metric': m,
                           'value': r.value, 'n_units': r.n_units, 'status': r.status, 'note': r.note}
                          for m, r in rows.items()])
    write_csv(dest / 'metrics.csv', table)
    if fine is not None:
        write_csv(dest / 'subtypes.csv', pd.DataFrame({'unit_id': case.unit_ids, 'subtype': fine}))
    write_json(dest / 'receipt.json', {
        'signature': signature, 'metrics_sha256': sha256(dest / 'metrics.csv'),
        'core_case': None if case.found is None else str(case.case),
        'input_path': None if case.found is None else case.input_path,
        'host': os.uname().nodename, 'utc': now(), **extra})


def run_slice(root, sid, modality):
    work = root / 'work' / sid
    work.mkdir(parents=True, exist_ok=True)
    with open(work / '.lock', 'a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return sid, 'locked elsewhere'
        statuses = {}
        chosen = work / 'resolution.json'
        # ---- REVISE: the grid, the selection, its own scores at the selected resolution
        revise = Case(sid, modality, 'REVISE')
        signature = revise.signature()
        done = work / 'REVISE' / 'receipt.json'
        (work / 'REVISE').mkdir(exist_ok=True)
        if done.is_file() and chosen.is_file() and read(done).get('signature') == signature:
            statuses['REVISE'] = 'cached'
        else:
            try:
                start = time.monotonic()
                if revise.found is not None:
                    revise.load()
                resolution, grid = select_resolution(revise, work) if revise.ready else (None, pd.DataFrame())
                if len(grid):
                    write_csv(work / 'resolution_grid.csv', grid)
                if resolution is None:
                    reason = revise.reason if not revise.ready else 'no grid resolution gives REVISE a subtype score'
                    rows, fine = {m: metrics.na(reason, getattr(revise, 'n', 0)) for m in METRIC_NAMES}, None
                    extra = {}
                else:
                    rows, fine, split = revise.score(resolution, detail=work / 'REVISE')
                    extra = {'resolution': resolution, 'split_level1': split, 'n_subtypes': int(len(np.unique(fine)))}
                write_json(chosen, {'resolution': resolution, 'selection': SELECTION, 'grid': list(GRID),
                                    'graph': metrics.PROTOCOL_GRAPH, 'min_units_per_level1': MIN_UNITS,
                                    'revise_signature': signature, 'utc': now()})
                write_case(root, revise, rows, fine, dict(extra, elapsed_seconds=round(time.monotonic() - start, 1)),
                           signature)
                statuses['REVISE'] = 'ok'
            except Exception as error:
                statuses['REVISE'] = f'error: {type(error).__name__}: {error}'
                (work / 'REVISE' / 'error.txt').write_text(traceback.format_exc())
        print(time.strftime('%H:%M:%S'), sid, 'REVISE', statuses['REVISE'],
              read(chosen).get('resolution') if chosen.is_file() else None, flush=True)
        del revise
        # ---- every other method at the selected resolution
        for method in METHODS[modality]:
            if method == 'REVISE':
                continue
            if statuses['REVISE'] not in ('ok', 'cached'):
                statuses[method] = 'skipped: REVISE failed'
                continue
            try:
                resolution = read(chosen)['resolution']
                case = Case(sid, modality, method)
                signature = dict(case.signature(), resolution=resolution, resolution_sha256=sha256(chosen))
                done = work / method / 'receipt.json'
                (work / method).mkdir(exist_ok=True)
                if done.is_file() and read(done).get('signature') == signature:
                    statuses[method] = 'cached'
                else:
                    start = time.monotonic()
                    if resolution is None:
                        rows, fine, extra = {m: metrics.na('no resolution selected on REVISE')
                                             for m in METRIC_NAMES}, None, {}
                    else:
                        if case.found is not None:
                            case.load()
                        rows, fine, split = case.score(resolution, detail=work / method)
                        extra = {'resolution': resolution, 'split_level1': split,
                                 'n_subtypes': 0 if fine is None else int(len(np.unique(fine)))}
                    write_case(root, case, rows, fine,
                               dict(extra, elapsed_seconds=round(time.monotonic() - start, 1)), signature)
                    statuses[method] = 'ok'
                del case
            except Exception as error:  # the receipt is not written, so a rerun retries
                statuses[method] = f'error: {type(error).__name__}: {error}'
                (work / method / 'error.txt').write_text(traceback.format_exc())
            print(time.strftime('%H:%M:%S'), sid, method, statuses[method], flush=True)
        write_json(work / 'done.json', {'statuses': statuses, 'utc': now(), 'host': os.uname().nodename})
        return sid, 'ok' if all(s in ('ok', 'cached') for s in statuses.values()) else 'failed'


def run(args):
    root = Path(args.root)
    root.mkdir(parents=True, exist_ok=True)
    sids = args.sample_id or slices(args.modality)
    print(now(), f'{len(sids)} {args.modality} slices, {args.workers} workers', flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        futures = {pool.submit(run_slice, root, sid, args.modality): sid for sid in sids}
        for future in as_completed(futures):
            try:
                print(now(), 'SLICE', *future.result(), flush=True)
            except Exception as error:
                print(now(), 'SLICE', futures[future], 'error', error, flush=True)


def collect(args):
    root = Path(args.root)
    frames, grids = [], []
    for path in sorted(root.glob('work/*/*/metrics.csv')):
        receipt = path.with_name('receipt.json')
        if receipt.is_file() and read(receipt)['metrics_sha256'] == sha256(path):
            table = pd.read_csv(path, keep_default_na=False)
            table['resolution'] = read(receipt).get('resolution')
            frames.append(table)
    table = pd.concat(frames, ignore_index=True)
    write_csv(Path(args.out), table)
    if args.grid_out:
        for path in sorted(root.glob('work/*/resolution_grid.csv')):
            grids.append(pd.read_csv(path).assign(sample_id=path.parent.name))
        write_csv(Path(args.grid_out), pd.concat(grids, ignore_index=True))
    print(table.groupby(['modality', 'metric', 'status']).size().to_string())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    r = sub.add_parser('run')
    r.add_argument('--root', required=True)
    r.add_argument('--modality', required=True, choices=sorted(METHODS))
    r.add_argument('--sample-id', action='append')
    r.add_argument('--workers', type=int, default=4)
    c = sub.add_parser('collect')
    c.add_argument('--root', required=True)
    c.add_argument('--out', required=True)
    c.add_argument('--grid-out')
    args = parser.parse_args(argv)
    {'run': run, 'collect': collect}[args.command](args)


if __name__ == '__main__':
    main()
