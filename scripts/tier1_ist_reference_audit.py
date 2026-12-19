#!/usr/bin/env python3
"""Read-only audit of the single-cell references behind the Tier 1 iST reconstructions.

For one slice it takes the same number of cells three times, with the Level1 composition of the scored units:
Raw (measured), REVISE (delivered) and the reference itself (reference cells drawn per type). All three go through
the A1 protocol of the Tier 1 scorer (log-normalise, shared genes, 50 PCs, protocol graph, Leiden) and are compared
with Level1. The reference draw answers: how would the reference alone score on this panel, with this composition
and this resolution. Nothing is written outside --root.

    one      audit one slice -> <root>/audit/<sid>/{summary.json,types.csv,level2.csv}
    run      all iST slices of the A1 root, in worker processes
    collect  one table per kind -> --out
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
A1 = R / 'tier1_a1_raw_resolution_20261214'
PRODUCTION = (R / 'tier1_ist_soft_20261120', R / 'tier1_ist_xenium_crc_alltypes_20261126T061053Z')
RESOLUTIONS = (0.3, 0.5, 0.8)
SEED = 0


def load(name: str, path) -> object:
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    sys.path.insert(0, str(Path(path).parent))
    spec.loader.exec_module(module)
    return module


def dense(x) -> np.ndarray:
    return np.asarray(x.toarray() if sparse.issparse(x) else x, dtype=np.float32)


def proportional_draw(labels: np.ndarray, size: int, rng) -> np.ndarray:
    """Positions of a simple random sample (so the composition is that of `labels` up to sampling noise)."""
    return np.sort(rng.choice(len(labels), size=min(size, len(labels)), replace=False))


def reference_draw(ref_labels: np.ndarray, wanted: pd.Series, rng) -> tuple[np.ndarray, dict]:
    """For every type, `wanted[type]` reference cells without replacement; a type with fewer cells gives all."""
    take, capped = [], {}
    for name, n in wanted.items():
        where = np.where(ref_labels == name)[0]
        if len(where) < n:
            capped[str(name)] = [int(len(where)), int(n)]
        take.append(rng.choice(where, size=min(int(n), len(where)), replace=False))
    return np.sort(np.concatenate(take)) if take else np.array([], dtype=int), capped


def cluster_table(M, D, emb: np.ndarray, labels: np.ndarray, resolution: float) -> tuple[dict, pd.DataFrame, np.ndarray]:
    """A1 protocol on one embedding: agreement with Level1 at the grid resolutions, per-type split at `resolution`."""
    graph = M._protocol_graph(emb, SEED)
    out, chosen = {}, None
    for res in sorted(set(RESOLUTIONS) | {float(resolution)}):
        clusters = np.asarray(M._protocol_leiden(graph, res, SEED)).astype(str)
        scores = D.agreement(labels, clusters)
        out[f'{res:g}'] = dict(clusters=int(len(set(clusters))), **scores)
        if abs(res - float(resolution)) < 1e-9:
            chosen = clusters
    table = pd.DataFrame({'level1': labels, 'cluster': chosen})
    per_type = table.groupby('level1')['cluster'].agg(
        cells='size', clusters='nunique', effective=D.effective_number,
        clusters_5pct=lambda v: int((v.value_counts(normalize=True) >= 0.05).sum())).reset_index()
    out['selected'] = out[f'{float(resolution):g}']
    out['distinct_profiles'] = int(len(np.unique(emb, axis=0)))
    return out, per_type, chosen


def within_type_share(D, emb, type_codes, values) -> float | None:
    sub, n = D.codes(values)
    return None if n < 2 else D.explained(emb, type_codes, sub)


def type_mean_agreement(a: np.ndarray, la: np.ndarray, b: np.ndarray, lb: np.ndarray, min_cells: int = 20) -> dict:
    """Per type, correlation over genes between two type-mean profiles; `centred` after removing, per gene, the
    mean over the types (what distinguishes a type, not what all cells share)."""
    names = [t for t in sorted(set(la) & set(lb)) if (la == t).sum() >= min_cells and (lb == t).sum() >= min_cells]
    if len(names) < 2:
        return dict(types=len(names))
    ma = np.vstack([a[la == t].mean(0) for t in names])
    mb = np.vstack([b[lb == t].mean(0) for t in names])
    corr = lambda x, y: float(np.corrcoef(x, y)[0, 1]) if x.std() > 0 and y.std() > 0 else float('nan')  # noqa: E731
    plain = [corr(ma[i], mb[i]) for i in range(len(names))]
    ca, cb = ma - ma.mean(0), mb - mb.mean(0)
    centred = [corr(ca[i], cb[i]) for i in range(len(names))]
    return dict(types=len(names), plain_median=float(np.nanmedian(plain)), centred_median=float(np.nanmedian(centred)),
                by_type={t: [plain[i], centred[i]] for i, t in enumerate(names)})


def batch_columns(obs: pd.DataFrame, skip: set) -> list[str]:
    """Columns that could be a sample / donor / batch: non-numeric, 2 to 200 values, not a label column."""
    out = []
    for column in obs.columns:
        if column in skip or pd.api.types.is_numeric_dtype(obs[column]) and not pd.api.types.is_bool_dtype(obs[column]):
            continue
        n = obs[column].nunique(dropna=True)
        if 2 <= n <= 200:
            out.append(column)
    return out


def one(args) -> None:
    import anndata as ad
    sid = args.sample_id[0]
    started = time.time()
    P = load('tier1_ist_refine_pilot_audit', HERE / 'tier1_ist_refine_pilot.py')
    D = load('tier1_ist_refine_diag_audit', HERE / 'tier1_ist_refine_diag.py')
    receipt = P.read(args.a1_root / 'work' / sid / 'REVISE' / 'receipt.json')
    argv = list(receipt['argv'])
    M = D.load_scorer(argv[1])
    resolution = float(json.loads(args.resolutions.read_text())[sid])
    production = P.production(sid, args.a1_root, tuple(args.production_root))
    document = P.read(production['config'])
    ref_path = document['inputs']['reference']['path']
    broad = document.get('global_anchoring', {}).get('broad_column')
    subtype = (document.get('local_refinement') or {}).get('subtype_column')
    rng = np.random.default_rng(SEED)

    # ---- spatial side: scored units, their Level1, a sample of them
    raw = ad.read_h5ad(P.option(argv, '--raw'))
    svc = ad.read_h5ad(P.option(argv, '--adata'), backed='r')
    label_col = P.option(argv, '--label-col')
    label_col = label_col if label_col in raw.obs else M._first_filled(raw.obs, M.LABEL_CANDIDATES)
    units = raw.obs_names.intersection(svc.obs_names)
    units_file = P.option(argv, '--units-file')
    if units_file:
        units = units.intersection(pd.read_csv(units_file, dtype=str, keep_default_na=False)['unit_id'])
    truth = raw.obs.loc[units, label_col].astype(object)
    keep = truth.notna() & ~truth.astype(str).isin(['', 'nan', 'None', 'Unknown', 'unknown'])
    units, truth = units[keep.to_numpy()], truth[keep].astype(str)
    svc_label = svc.obs.loc[units, label_col].astype(str) if label_col in svc.obs else None
    position = proportional_draw(truth.to_numpy(), args.cells, rng)
    chosen = units[position]
    labels = truth.to_numpy()[position]
    wanted = pd.Series(labels).value_counts()

    # ---- reference
    ref = ad.read_h5ad(ref_path)
    ref_col = broad if broad in ref.obs else M._first_filled(ref.obs, M.REFERENCE_LABEL_CANDIDATES)
    ref_labels = ref.obs[ref_col].astype(str).to_numpy()
    ref_sub = subtype if subtype and subtype in ref.obs else next((c for c in ('Level2', 'revise_subtype', 'subtype') if c in ref.obs), None)
    ref_position, capped = reference_draw(ref_labels, wanted, rng)
    missing = sorted(set(wanted.index) - set(ref_labels))

    genes = [g for g in raw.var_names if g in set(svc.var_names) and g in set(ref.var_names)]
    raw_s = raw[chosen].copy()
    raw_counts = dense(raw_s.X)
    raw_s = M.lognorm(raw_s, M.resolve_scale(P.option(argv, '--raw-scale') or 'auto', 'iST', 'Raw', raw_s))
    where = svc.obs_names.get_indexer(chosen)
    order = np.argsort(where)
    rev_s = svc[where[order]].to_memory()[np.argsort(order)].copy()
    assert list(rev_s.obs_names) == list(chosen)
    rev_s = M.lognorm(rev_s, M.resolve_scale(P.option(argv, '--scale') or 'auto', 'iST', 'REVISE', rev_s))
    ref_s = ref[ref_position].copy()
    ref_scale = M.resolve_scale('auto', 'iST', 'reference', ref_s)
    ref_totals = np.asarray(ref_s.X.sum(axis=1)).ravel()
    ref_s = M.lognorm(ref_s, ref_scale)
    ref_s_labels = ref_labels[ref_position]

    x = {'Raw': dense(raw_s[:, genes].X), 'REVISE': dense(rev_s[:, genes].X), 'reference': dense(ref_s[:, genes].X)}
    lab = {'Raw': labels, 'REVISE': labels, 'reference': ref_s_labels}
    summary, per_type, emb = {}, {}, {}
    for name in x:
        emb[name] = M.pca_embedding(x[name], SEED)
        summary[name], per_type[name], _ = cluster_table(M, D, emb[name], lab[name], resolution)
        summary[name]['between_type_variance'] = D.explained(emb[name], D.codes(lab[name])[0])
        summary[name]['cells'] = int(len(lab[name]))

    # ---- what the within-type variance of the reference draw is made of
    type_codes = D.codes(ref_s_labels)[0]
    ref_obs = ref.obs.iloc[ref_position]
    shares = {}
    for column in ([ref_sub] if ref_sub else []) + batch_columns(ref.obs, {ref_col, ref_sub, 'Level1', 'Level2'}):
        value = within_type_share(D, emb['reference'], type_codes, ref_obs[column].astype(str).to_numpy())
        if value is not None:
            permuted = D.explained(emb['reference'], type_codes,
                                   D.permuted_within(type_codes, D.codes(ref_obs[column].astype(str).to_numpy())[0], rng))
            shares[column] = dict(values=int(ref.obs[column].nunique()), within_type_share=value, permuted=permuted)
    rev_obs = svc.obs.loc[chosen]
    rev_codes = D.codes(labels)[0]
    rev_shares = {c: within_type_share(D, emb['REVISE'], rev_codes, rev_obs[c].astype(str).to_numpy())
                  for c in ('SVC_cluster', 'revise_Level2') if c in rev_obs}

    # ---- per type: reference supply and subtype structure
    ref_counts = pd.Series(ref_labels).value_counts()
    level2 = pd.DataFrame()
    if ref_sub:
        level2 = (ref.obs.groupby([ref_col, ref_sub], observed=True).size().rename('cells').reset_index()
                  .rename(columns={ref_col: 'level1', ref_sub: 'level2'}))
        level2 = level2[level2.cells > 0]
    types = pd.DataFrame({'level1': wanted.index, 'spatial_cells_in_sample': wanted.to_numpy()})
    types['spatial_share'] = types.spatial_cells_in_sample / types.spatial_cells_in_sample.sum()
    types['reference_cells'] = types.level1.map(ref_counts).fillna(0).astype(int)
    if len(level2):
        grouped = level2.groupby('level1')
        types['reference_level2'] = types.level1.map(grouped.size()).fillna(0).astype(int)
        types['reference_level2_effective'] = types.level1.map(
            grouped.cells.apply(lambda v: float(np.exp(-((v / v.sum()) * np.log(v / v.sum())).sum()))))
        types['reference_level2_smallest'] = types.level1.map(grouped.cells.min())
    for name, table in per_type.items():
        table = table.set_index('level1')
        for column in ('clusters', 'effective', 'clusters_5pct'):
            types[f'{name}_{column}'] = types.level1.map(table[column])
    agreement = type_mean_agreement(x['reference'], ref_s_labels, x['Raw'], labels)
    revise_vs_raw = type_mean_agreement(x['REVISE'], labels, x['Raw'], labels)
    if 'by_type' in agreement:
        types['reference_vs_raw_marker_corr'] = types.level1.map({k: v[1] for k, v in agreement['by_type'].items()})
    for column in ([ref_sub] if ref_sub else []):                       # per type: variance share of Level2
        for name in types.level1:
            rows = ref_s_labels == name
            if rows.sum() >= 50 and ref_obs.loc[rows, column].nunique() >= 2:
                e = emb['reference'][rows]
                sub = D.codes(ref_obs.loc[rows, column].astype(str).to_numpy())[0]
                types.loc[types.level1 == name, 'reference_variance_by_level2'] = D.explained(e, np.zeros(rows.sum(), dtype=np.int64), sub)

    total = raw_counts.sum(1)
    out = dict(
        sample_id=sid, status='ok', platform=P.option(argv, '--platform'), route=document.get('algorithm', {}).get('svc_type') or 'sc-SVC cluster',
        resolution=resolution, label_column=label_col, raw_obs_columns=list(map(str, raw.obs.columns)),
        svc_label_equals_raw=None if svc_label is None else float((svc_label.to_numpy() == truth.to_numpy()).mean()),
        scored_units=int(len(units)), raw_cells=int(raw.n_obs), panel_genes=int(raw.n_vars), genes_used=int(len(genes)),
        raw_median_counts=float(np.median(total)), raw_median_genes=float(np.median((raw_counts > 0).sum(1))),
        level1_types=int(len(wanted)), largest_type=str(wanted.index[0]), largest_share=float(wanted.iloc[0] / wanted.sum()),
        reference=ref_path, reference_cells=int(ref.n_obs), reference_genes=int(ref.n_vars), reference_scale=ref_scale,
        reference_x_max=float(ref.X[ref_position[:2000]].max()),
        reference_label_column=ref_col, reference_subtype_column=ref_sub,
        reference_obs_columns={str(c): int(ref.obs[c].nunique()) for c in ref.obs.columns},
        reference_level1_types=int(pd.Series(ref_labels).nunique()), reference_level2=int(len(level2)),
        reference_median_counts=float(np.median(ref_totals)), reference_types_missing=missing, reference_capped=capped,
        reference_level2_names={t: sorted(map(str, level2[level2.level1 == t].level2))[:40] for t in wanted.index[:4]} if len(level2) else {},
        clustering=summary, reference_within_type_shares=shares, revise_within_type_shares=rev_shares,
        reference_vs_raw_type_means={k: v for k, v in agreement.items() if k != 'by_type'},
        revise_vs_raw_type_means={k: v for k, v in revise_vs_raw.items() if k != 'by_type'},
        config=production['config'], scorer=argv[1], seconds=round(time.time() - started, 1), host=os.uname().nodename,
        utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    folder = args.root / 'audit' / sid
    folder.mkdir(parents=True, exist_ok=True)
    types.insert(0, 'sample_id', sid)
    types.to_csv(folder / 'types.csv', index=False)
    if len(level2):
        level2.insert(0, 'sample_id', sid)
        level2.to_csv(folder / 'level2.csv', index=False)
    (folder / 'summary.json').write_text(json.dumps(out, indent=1, default=str))
    print(f'{sid}: audited in {out["seconds"]} s', flush=True)


def slices(a1_root: Path) -> list[str]:
    out = []
    for receipt in sorted(a1_root.glob('work/*/REVISE/receipt.json')):
        data = json.loads(receipt.read_text())
        if data.get('modality') == 'iST' and data.get('status') == 'ok':
            out.append(receipt.parent.parent.name)
    return out


def run(args) -> None:
    import subprocess
    todo = [s for s in (args.sample_id or slices(args.a1_root))
            if args.force or not (args.root / 'audit' / s / 'summary.json').is_file()]
    logs = args.root / 'logs'
    logs.mkdir(parents=True, exist_ok=True)

    def work(sid):
        argv = [sys.executable, __file__, 'one', '--root', str(args.root), '--a1-root', str(args.a1_root), '--sample-id', sid,
                '--resolutions', str(args.resolutions), '--cells', str(args.cells), '--production-root', *map(str, args.production_root)]
        with open(logs / f'{sid}.log', 'w') as log:
            return sid, subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT).returncode

    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(args.workers) as pool:
        for sid, code in pool.map(work, todo):
            print(sid, 'exit', code, flush=True)
            if code:
                print((logs / f'{sid}.log').read_text()[-1500:], flush=True)


def flat(prefix: str, value, row: dict) -> None:
    if isinstance(value, dict):
        for key, item in value.items():
            flat(f'{prefix}.{key}' if prefix else str(key), item, row)
    else:
        row[prefix] = json.dumps(value) if isinstance(value, list) else value


def collect(args) -> None:
    rows, tables = [], {'types': [], 'level2': []}
    for summary in sorted((args.root / 'audit').glob('*/summary.json')):
        data = json.loads(summary.read_text())
        row: dict = {}
        flat('', {k: v for k, v in data.items() if k not in ('raw_obs_columns', 'reference_obs_columns', 'reference_level2_names')}, row)
        row['raw_obs_columns'] = json.dumps(data['raw_obs_columns'])
        row['reference_obs_columns'] = json.dumps(data['reference_obs_columns'])
        row['reference_level2_names'] = json.dumps(data['reference_level2_names'])
        rows.append(row)
        for name in tables:
            path = summary.parent / f'{name}.csv'
            if path.is_file():
                tables[name].append(pd.read_csv(path))
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out / 'reference_audit_slices.csv', index=False)
    for name, parts in tables.items():
        if parts:
            pd.concat(parts, ignore_index=True).to_csv(args.out / f'reference_audit_{name}.csv', index=False)
    print(len(rows), 'slices', flush=True)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('command', choices=['one', 'run', 'collect'])
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--a1-root', type=Path, default=A1)
    parser.add_argument('--production-root', type=Path, nargs='+', default=list(PRODUCTION))
    parser.add_argument('--resolutions', type=Path, help='JSON: sample id -> A1 resolution selected on Raw')
    parser.add_argument('--sample-id', nargs='*')
    parser.add_argument('--cells', type=int, default=20000)
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--force', action='store_true')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args(argv)
    {'one': one, 'run': run, 'collect': collect}[args.command](args)


if __name__ == '__main__':
    main()
