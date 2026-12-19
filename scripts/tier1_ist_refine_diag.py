#!/usr/bin/env python
"""Read-only diagnosis of the iST local refinement on the existing Tier 1 outputs.

Question: REVISE splits into several times more Leiden clusters than Raw on the sc-SVC cluster route. Are those
clusters the per-type `SVC_cluster` donor pools of the local refinement, real reference subtypes, or something else?

Nothing is reconstructed. For every iST slice the REVISE cluster-only scoring of the A1 root is replayed with the
staged scorer (same argv except `--out` / `--detail`), and a hook on the scorer's block function receives exactly the
log-normalised block, shared genes, labels and A1 clustering that produced the table value. From there:

  labels     A1 Leiden clusters against SVC_cluster, Level2 and Level1 (REVISE and Raw embeddings)
  variance   share of the within-type variance of the 50 PCs explained by SVC_cluster / Level2 / Leiden
  signal     between-cluster differences of REVISE against the measured panel counts (same cells, same genes)
  space      same-type spatial neighbours that share an SVC_cluster, against a within-type permutation
  support    donors per OT group, cells per support status, refinement resolution chosen per type
  scoring    A1 of REVISE when it is normalised on the panel genes only (sensitivity; the table is not changed)

Commands: run (driver, one subprocess per slice, resumable), one (a single slice), collect (tables).
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')
os.environ['MPLBACKEND'] = 'agg'

import numpy as np
import pandas as pd
from scipy import sparse

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
ROOT = R / 'tier1_ist_refine_fix_20261215'
A1 = R / 'tier1_a1_raw_resolution_20261214'
SCRATCH = Path('/root/revise_scratch/tier1_ist_refine_fix_20261215')
CELL_SAMPLE = 10_000
CHUNK = 20_000
N_PERM = 20
TABLES = ('types', 'groups', 'refine_resolution', 'refine_all_cells', 'leiden_by_svc')


# ---------------------------------------------------------------- pure helpers
def codes(values) -> tuple[np.ndarray, int]:
    out, uniques = pd.factorize(np.asarray(values, dtype=object).astype(str), sort=True)
    return out.astype(np.int64), len(uniques)


def nested(type_codes: np.ndarray, sub_codes: np.ndarray) -> tuple[np.ndarray, int, np.ndarray]:
    """Codes of the (type, sub) pairs, their number and the type of every pair."""
    width = int(sub_codes.max()) + 1
    pair, inverse = np.unique(type_codes * width + sub_codes, return_inverse=True)
    return inverse.astype(np.int64), len(pair), (pair // width).astype(np.int64)


def onehot(group: np.ndarray, n_groups: int) -> sparse.csr_matrix:
    n = len(group)
    return sparse.csr_matrix((np.ones(n, dtype=np.float64), (group, np.arange(n))), shape=(n_groups, n))


def group_sums(group: np.ndarray, n_groups: int, x) -> np.ndarray:
    out = onehot(group, n_groups) @ x
    return np.asarray(out.todense() if sparse.issparse(out) else out, dtype=np.float64)


def explained(emb: np.ndarray, type_codes: np.ndarray, sub_codes: np.ndarray | None = None) -> float:
    """Without `sub_codes`: between-type share of the total variance. With them: share of the within-type variance
    that lies between the (type, sub) groups."""
    emb = np.asarray(emb, dtype=np.float64)
    n_types = int(type_codes.max()) + 1
    type_n = np.bincount(type_codes, minlength=n_types).astype(float)
    type_ss = ((group_sums(type_codes, n_types, emb) ** 2).sum(1) / np.maximum(type_n, 1)).sum()
    total = (emb ** 2).sum()
    if sub_codes is None:
        grand = (emb.sum(0) ** 2).sum() / len(emb)
        return float((type_ss - grand) / (total - grand)) if total > grand else float('nan')
    pair, n_pairs, _ = nested(type_codes, sub_codes)
    pair_n = np.bincount(pair, minlength=n_pairs).astype(float)
    pair_ss = ((group_sums(pair, n_pairs, emb) ** 2).sum(1) / pair_n).sum()
    return float((pair_ss - type_ss) / (total - type_ss)) if total > type_ss else float('nan')


def permuted_within(type_codes: np.ndarray, sub_codes: np.ndarray, rng) -> np.ndarray:
    out = sub_codes.copy()
    for t in np.unique(type_codes):
        where = np.where(type_codes == t)[0]
        out[where] = sub_codes[rng.permutation(where)]
    return out


def agreement(a, b) -> dict:
    """`homogeneity`: every group of b lies inside one group of a. `completeness`: every group of a inside one of b."""
    from sklearn.metrics import adjusted_rand_score, homogeneity_completeness_v_measure, normalized_mutual_info_score
    h, c, _ = homogeneity_completeness_v_measure(a, b)
    return dict(ari=float(adjusted_rand_score(a, b)), nmi=float(normalized_mutual_info_score(a, b)),
                homogeneity=float(h), completeness=float(c))


def purity(of: np.ndarray, by: np.ndarray) -> float:
    """Share of units whose group in `of` is the largest one inside their group of `by`."""
    table = pd.crosstab(by, of)
    return float(table.max(axis=1).sum() / table.to_numpy().sum())


def effective_number(values) -> float:
    p = pd.Series(values).value_counts(normalize=True).to_numpy()
    return float(np.exp(-(p * np.log(p)).sum()))


def same_group_edges(graph: sparse.spmatrix, type_codes: np.ndarray, sub_codes: np.ndarray) -> tuple[float, int]:
    """Among the edges that join two units of one type: the share that also joins one sub-group."""
    g = graph.tocoo()
    keep = (g.row != g.col) & (type_codes[g.row] == type_codes[g.col])
    if not keep.any():
        return float('nan'), 0
    return float((sub_codes[g.row[keep]] == sub_codes[g.col[keep]]).mean()), int(keep.sum())


def rowcorr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    den = np.sqrt((a ** 2).sum(1) * (b ** 2).sum(1))
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(den > 0, (a * b).sum(1) / den, np.nan)


def delta_agreement(sum_r, sum_m, n_group, parent, min_cells: int = 20) -> dict:
    """Group means minus the mean of the group's type, reconstruction against measurement.
    `energy_ratio`: size-weighted squared norm of the reconstruction's deltas over that of the measured deltas."""
    n_group = np.asarray(n_group, dtype=float)
    n_types = int(parent.max()) + 1
    type_n = np.bincount(parent, weights=n_group, minlength=n_types)

    def deltas(sums):
        type_mean = group_sums(parent, n_types, sums) / np.maximum(type_n, 1)[:, None]
        return sums / n_group[:, None] - type_mean[parent]

    dr, dm = deltas(np.asarray(sum_r, dtype=float)), deltas(np.asarray(sum_m, dtype=float))
    split = np.bincount(parent, minlength=n_types)[parent] > 1          # groups of a type that has several
    if not split.any():
        return dict(groups=0, pooled_corr=float('nan'), median_group_corr=float('nan'), energy_ratio=float('nan'))
    w = np.sqrt(n_group[split])[:, None]
    a, b = (dr[split] * w).ravel(), (dm[split] * w).ravel()
    pooled = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else float('nan')
    big = split & (n_group >= min_cells)
    per_group = rowcorr(dr[big], dm[big]) if big.any() else np.array([np.nan])
    energy_m = float((b ** 2).sum())
    return dict(groups=int(split.sum()), pooled_corr=pooled, median_group_corr=float(np.nanmedian(per_group)),
                energy_ratio=float((a ** 2).sum() / energy_m) if energy_m > 0 else float('nan'))


def refine_scores(soft: np.ndarray, clusters: np.ndarray, rng, n_perm: int = N_PERM) -> dict:
    """The engine's weighted align score (summed soft subtype score of each cluster's leading subtype, over the
    number of cells) and its mean when the cluster labels are permuted."""
    soft = np.nan_to_num(np.asarray(soft, dtype=float))
    group, n_groups = codes(clusters)

    def score(g):
        return float(group_sums(g, n_groups, soft).max(axis=1).sum() / len(g))

    observed = score(group)
    null = float(np.mean([score(rng.permutation(group)) for _ in range(n_perm)])) if n_groups > 1 else observed
    return dict(clusters=n_groups, align_score=observed, permuted_align_score=null, gain=observed - null,
                one_cluster_score=float(soft.sum(axis=0).max() / len(soft)))


def set_option(argv: list[str], flag: str, values) -> list[str]:
    values = [str(v) for v in (values if isinstance(values, (list, tuple)) else [values])]
    out = list(argv)
    if flag in out:
        start = out.index(flag)
        stop = start + 1
        while stop < len(out) and not out[stop].startswith('--'):
            stop += 1
        del out[start:stop]
    return out + [flag, *values]


def option(argv: list[str], flag: str) -> str | None:
    return argv[argv.index(flag) + 1] if flag in argv else None


def panel_lognorm(counts: np.ndarray) -> np.ndarray:
    counts = np.asarray(counts, dtype=np.float64)
    total = counts.sum(1, keepdims=True)
    out = np.zeros(counts.shape, dtype=np.float32)
    ok = total[:, 0] > 0
    out[ok] = np.log1p(counts[ok] / total[ok] * 1e4)
    return out


def dense(x) -> np.ndarray:
    return np.asarray(x.toarray() if sparse.issparse(x) else x)


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for piece in iter(lambda: stream.read(1 << 20), b''):
            digest.update(piece)
    return digest.hexdigest()


def write(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    stage = path.with_name(path.name + '.next')
    stage.write_text(json.dumps(data, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)))
    stage.replace(path)


# ---------------------------------------------------------------- the diagnosis of one block
def diagnose(M, block, ctx, raw, method_adata, totals: np.ndarray, a1: dict) -> tuple[dict, dict]:
    """`block`: the scorer's log-normalised REVISE units. `totals`: their library sizes before normalisation."""
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
    seed, resolution = ctx.seed, float(ctx.cluster_resolution)
    rng = np.random.default_rng(seed)
    names = pd.Index(block.obs_names.astype(str))
    n = len(names)
    labels = block.obs['_label'].astype(str).to_numpy()
    type_codes, n_types = codes(labels)
    genes = list(ctx.ab_genes)
    leiden = ctx.unit_table.loc[block.obs_names, 'cluster'].astype(str).to_numpy()
    out: dict = dict(n_units=n, level1_types=n_types, shared_genes=len(genes), method_genes=int(block.n_vars),
                     resolution=resolution, leiden_clusters=int(len(np.unique(leiden))),
                     a1_ari=float(adjusted_rand_score(labels, leiden)),
                     a1_nmi=float(normalized_mutual_info_score(labels, leiden)),
                     a1_ari_scorer=a1.get('A1_ARI'), a1_nmi_scorer=a1.get('A1_NMI'))
    tables: dict = {}
    obs = block.obs
    svc = obs['SVC_cluster'].astype(str).to_numpy() if 'SVC_cluster' in obs and obs['SVC_cluster'].notna().all() else None
    l2_col = next((c for c in ('revise_Level2', 'Level2') if c in obs and obs[c].notna().any()), None)
    l2 = obs[l2_col].astype(object).where(obs[l2_col].notna(), 'unassigned').astype(str).to_numpy() if l2_col else None
    out.update(route='sc-SVC cluster' if svc is not None else 'no SVC_cluster (sp-SVC)', level2_column=l2_col)

    x_panel = block[:, genes].X
    emb = M.pca_embedding(x_panel, seed)

    # Raw: the same units and genes, normalised as the scorer normalises Raw
    raw_names = pd.Index(raw.obs_names.astype(str))
    position = raw_names.get_indexer(names)
    paired = bool((position >= 0).all())
    out['paired_with_raw'] = paired
    raw_emb = raw_leiden = raw_counts = None
    if paired:
        raw_block = M._take(raw, position)
        raw_block.var_names_make_unique()
        raw_counts = raw_block[:, genes].X.copy()
        raw_block = M.lognorm(raw_block, M.resolve_scale('auto', 'iST', 'Raw', raw))
        raw_emb = M.pca_embedding(raw_block[:, genes].X, seed)
        raw_graph = M._protocol_graph(raw_emb, seed)
        raw_leiden = M._protocol_leiden(raw_graph, resolution, seed)
        out.update(raw_leiden_clusters=int(len(np.unique(raw_leiden))),
                   raw_a1_ari=float(adjusted_rand_score(labels, raw_leiden)),
                   raw_a1_nmi=float(normalized_mutual_info_score(labels, raw_leiden)),
                   raw_graph_components=raw_graph[2]['graph_components'])
        del raw_block

    # ---- labels
    groupings = {'svc': svc, 'level2': l2}
    for name, group in groupings.items():
        if group is None:
            continue
        out[f'n_{name}'] = int(len(np.unique(group)))
        out[f'leiden_vs_{name}'] = agreement(group, leiden)
        out[f'leiden_purity_in_{name}'] = purity(leiden, group)      # cells of one group land in one Leiden cluster
        out[f'{name}_purity_in_leiden'] = purity(group, leiden)      # one Leiden cluster holds one group
        if raw_leiden is not None:
            out[f'raw_leiden_vs_{name}'] = agreement(group, raw_leiden)
    out['leiden_vs_level1'] = agreement(labels, leiden)
    if svc is not None and l2 is not None:
        out['svc_vs_level2'] = agreement(l2, svc)
    if raw_leiden is not None:
        out['leiden_vs_raw_leiden'] = agreement(raw_leiden, leiden)

    # ---- variance of the embeddings
    leiden_codes = codes(leiden)[0]
    sub = {'leiden': leiden_codes}
    for name, group in groupings.items():
        if group is not None:
            sub[name] = codes(group)[0]
    for tag, e in (('revise', emb), ('raw', raw_emb)):
        if e is None:
            continue
        out[f'{tag}_between_type_variance'] = explained(e, type_codes)
        for name, group in sub.items():
            out[f'{tag}_within_type_variance_by_{name}'] = explained(e, type_codes, group)
        for name in ('svc', 'level2'):
            if name in sub:
                out[f'{tag}_within_type_variance_by_{name}_permuted'] = explained(
                    e, type_codes, permuted_within(type_codes, sub[name], rng))

    # ---- kNN graph of the embeddings: who are the neighbours
    for tag, e in (('revise', emb), ('raw', raw_emb)):
        if e is None:
            continue
        tmp = M._leiden_graph(e, seed)
        knn = tmp.obsp['distances']
        from scipy.sparse.csgraph import connected_components
        out[f'{tag}_knn_components'] = int(connected_components(tmp.obsp['connectivities'], directed=False)[0])
        g = knn.tocoo()
        out[f'{tag}_knn_same_type'] = float((type_codes[g.row] == type_codes[g.col]).mean())
        for name in ('svc', 'level2'):
            if name in sub:
                out[f'{tag}_knn_same_{name}_within_type'] = same_group_edges(knn, type_codes, sub[name])[0]
        del tmp

    # ---- space
    if ctx.has_coords:
        graph = M.knn_graph(np.asarray(block.obsm['spatial'], dtype=float)[:, :2])
        g = graph.tocoo()
        out['spatial_neighbours_same_type'] = float((type_codes[g.row] == type_codes[g.col]).mean())
        for name, group in sub.items():
            out[f'spatial_same_{name}_within_type'], out['spatial_same_type_edges'] = same_group_edges(
                graph, type_codes, group)
            out[f'spatial_same_{name}_within_type_permuted'] = same_group_edges(
                graph, type_codes, permuted_within(type_codes, group, rng))[0]
        if raw_leiden is not None:
            raw_codes = codes(raw_leiden)[0]
            out['spatial_same_raw_leiden_within_type'] = same_group_edges(graph, type_codes, raw_codes)[0]
            out['spatial_same_raw_leiden_within_type_permuted'] = same_group_edges(
                graph, type_codes, permuted_within(type_codes, raw_codes, rng))[0]

    # ---- signal: panel genes, both sides normalised on the panel
    revise_panel = np.empty((n, len(genes)), dtype=np.float32)
    for start in range(0, n, CHUNK):
        stop = min(start + CHUNK, n)
        counts = np.expm1(dense(x_panel[start:stop]).astype(np.float64)) * totals[start:stop, None] / 1e4
        revise_panel[start:stop] = panel_lognorm(counts)
    del x_panel
    emb_panel = M.pca_embedding(revise_panel, seed)
    panel_leiden, panel_graph = M.leiden_at(emb_panel, resolution, seed)
    out['panel_normalised'] = dict(
        clusters=int(len(np.unique(panel_leiden))), ari=float(adjusted_rand_score(labels, panel_leiden)),
        nmi=float(normalized_mutual_info_score(labels, panel_leiden)), graph_components=panel_graph['graph_components'],
        between_type_variance=explained(emb_panel, type_codes),
        **{f'within_type_variance_by_{name}': explained(emb_panel, type_codes, group) for name, group in sub.items()})

    if paired:
        pairs = {name: nested(type_codes, group) for name, group in sub.items()}
        if raw_leiden is not None:
            pairs['raw_leiden'] = nested(type_codes, codes(raw_leiden)[0])
        sample = np.sort(rng.choice(n, min(CELL_SAMPLE, n), replace=False))
        measured_sample = np.empty((len(sample), len(genes)), dtype=np.float32)
        sums_m = {name: np.zeros((p[1], len(genes))) for name, p in pairs.items()}
        type_sum_m = np.zeros((n_types, len(genes)))
        for start in range(0, n, CHUNK):
            stop = min(start + CHUNK, n)
            piece = panel_lognorm(dense(raw_counts[start:stop]))
            for name, p in pairs.items():
                sums_m[name] += group_sums(p[0][start:stop], p[1], piece)
            type_sum_m += group_sums(type_codes[start:stop], n_types, piece)
            inside = (sample >= start) & (sample < stop)
            measured_sample[inside] = piece[sample[inside] - start]
        type_n = np.bincount(type_codes, minlength=n_types).astype(float)
        type_mean_r = group_sums(type_codes, n_types, revise_panel) / type_n[:, None]
        type_mean_m = type_sum_m / type_n[:, None]
        out['measured_zero_panel_cells'] = int((np.asarray(raw_counts.sum(axis=1)).ravel() <= 0).sum())
        out['type_mean_corr'] = float(np.nanmedian(rowcorr(type_mean_r, type_mean_m)))
        for name, (pair, n_pairs, parent) in pairs.items():
            sum_r = group_sums(pair, n_pairs, revise_panel)
            out[f'delta_{name}'] = delta_agreement(sum_r, sums_m[name], np.bincount(pair, minlength=n_pairs), parent)
        revise_sample = revise_panel[sample]
        cell = dict(cells=int(len(sample)),
                    revise=float(np.nanmedian(rowcorr(measured_sample, revise_sample))),
                    revise_type_mean=float(np.nanmedian(rowcorr(measured_sample, type_mean_r[type_codes[sample]]))),
                    measured_type_mean=float(np.nanmedian(rowcorr(measured_sample, type_mean_m[type_codes[sample]]))),
                    residual=float(np.nanmedian(rowcorr(measured_sample - type_mean_m[type_codes[sample]],
                                                        revise_sample - type_mean_r[type_codes[sample]]))))
        for name in ('svc', 'level2'):
            if name in pairs:
                pair, n_pairs, _ = pairs[name]
                mean_r = group_sums(pair, n_pairs, revise_panel) / np.bincount(pair, minlength=n_pairs)[:, None]
                cell[f'revise_{name}_mean'] = float(np.nanmedian(rowcorr(measured_sample, mean_r[pair[sample]])))
        out['cell_corr_with_measured'] = cell

    # ---- per type
    rows = []
    soft = block.obsm['Level2'] if 'Level2' in block.obsm else None
    refine_rows = []
    stored = sorted((float(c.split('_', 1)[1]) for c in obs.columns if c.startswith('leiden_')
                     and c.split('_', 1)[1].replace('.', '', 1).isdigit()))
    for t in range(n_types):
        where = np.where(type_codes == t)[0]
        name = labels[where[0]]
        row = dict(level1=name, cells=int(len(where)),
                   leiden_clusters=int(len(np.unique(leiden[where]))),
                   leiden_effective=effective_number(leiden[where]),
                   leiden_clusters_5pct=int((pd.Series(leiden[where]).value_counts(normalize=True) >= 0.05).sum()))
        if raw_leiden is not None:
            row.update(raw_leiden_effective=effective_number(raw_leiden[where]))
        zero = np.zeros(len(where), dtype=np.int64)
        for gname, group in sub.items():
            if gname == 'leiden':
                continue
            row[f'n_{gname}'] = int(len(np.unique(group[where])))
            row[f'{gname}_effective'] = effective_number(group[where])
            for tag, e in (('revise', emb), ('raw', raw_emb)):
                if e is not None and len(where) > 2:
                    row[f'{tag}_variance_by_{gname}'] = explained(e[where], zero, group[where])
        if svc is not None:
            local = np.array([json.loads(s)[1] if s.startswith('[') else s for s in svc[where]])
            matches = [r for r in stored if (obs[f'leiden_{r:g}'].astype(str).to_numpy()[where] == local).all()]
            row['refinement_resolution'] = max(matches) if matches else None
            row['refinement_resolutions_matching'] = ';'.join(f'{r:g}' for r in matches)
            if 'revise_ist_donor_count' in obs:
                donors = obs['revise_ist_donor_count'].to_numpy()[where]
                row.update(donors_min=int(donors.min()), donors_median_cell=float(np.median(donors)),
                           cells_with_fewer_than_10_donors=int((donors < 10).sum()),
                           cells_with_fewer_than_50_donors=int((donors < 50).sum()))
            if soft is not None:
                values = soft_scores(soft, where)
                for r in stored if values.shape[1] else ():
                    refine_rows.append(dict(level1=name, cells=int(len(where)), resolution=r,
                                            selected=bool(matches and r == max(matches)),
                                            subtypes_scored=int(values.shape[1]),
                                            **refine_scores(values, obs[f'leiden_{r:g}'].astype(str).to_numpy()[where],
                                                            rng)))
        rows.append(row)
    tables['types'] = pd.DataFrame(rows)
    tables['refine_resolution'] = pd.DataFrame(refine_rows)
    if svc is not None:
        table = pd.crosstab(pd.Series(svc, name='svc_cluster'), pd.Series(leiden, name='leiden')).stack()
        tables['leiden_by_svc'] = table[table > 0].rename('cells').reset_index()
        if 'revise_ist_donor_count' in obs:
            donors = obs['revise_ist_donor_count'].to_numpy()
            out.update(cells_with_fewer_than_10_donors=int((donors < 10).sum()),
                       cells_with_fewer_than_50_donors=int((donors < 50).sum()))

    # ---- support, from the delivery itself (all cells, not only the matched units)
    meta = method_adata.uns.get('revise_reconstruction', {}) if method_adata is not None else {}
    if 'ot_group_labels' in meta:
        status = {}
        for group in meta.get('soft_rescue', {}).get('groups', {}).values():
            status[str(group['cluster'])] = (str(group['status']), int(len(group['donor_ids'])))
        groups = []
        for label, cells, donors in zip(meta['ot_group_labels'], meta['ot_group_spatial_sizes'],
                                        meta['ot_group_candidate_sizes']):
            key = str(label).split(':', 1)[1]
            broad, cluster = json.loads(key) if key.startswith('[') else ('', key)
            groups.append(dict(level1=broad, cluster=cluster, cells=int(cells), donors=int(donors),
                               status=status.get(key, ('', 0))[0]))
        for key, (state, donors) in status.items():
            if state == 'insufficient_support':
                broad, cluster = json.loads(key) if key.startswith('[') else ('', key)
                groups.append(dict(level1=broad, cluster=cluster, cells=None, donors=donors, status=state))
        tables['groups'] = pd.DataFrame(groups)
        solved = tables['groups'].dropna(subset=['cells'])
        out['ot_groups'] = dict(
            solved=int(len(solved)), insufficient=int((tables['groups']['status'] == 'insufficient_support').sum()),
            soft_rescue=int((tables['groups']['status'] == 'soft_rescue').sum()),
            groups_with_fewer_than_10_donors=int((solved['donors'] < 10).sum()),
            groups_with_more_cells_than_donors=int((solved['cells'] > solved['donors']).sum()),
            cells_in_groups_with_more_cells_than_donors=int(solved.loc[solved['cells'] > solved['donors'], 'cells'].sum()),
            cells=int(solved['cells'].sum()), median_donors=float(solved['donors'].median()))
    if 'revise_ist_support' in raw.obs:
        support = raw.obs['revise_ist_support'].astype(str)
        out['support'] = {k: int(v) for k, v in support.value_counts().items()}
        broad = next((c for c in ('revise_Level1', 'Level1') if c in raw.obs), None)
        if broad is not None:
            label = raw.obs[broad].astype(object).where(raw.obs[broad].notna(), 'no label').astype(str)
            table = pd.crosstab(label, support)
            out['support_by_level1'] = {str(k): {str(c): int(v) for c, v in row.items() if v}
                                        for k, row in table.iterrows()}
    out['skipped_cell_types'] = meta.get('skipped_cell_types', {})
    out['raw_cells'] = int(raw.n_obs)
    out['delivered_cells'] = int(method_adata.n_obs) if method_adata is not None else None
    return out, tables


# ---------------------------------------------------------------- one slice
def load_scorer(path: str):
    spec = importlib.util.spec_from_file_location('tier1_metrics_diag', path)
    module = importlib.util.module_from_spec(spec)
    sys.modules['tier1_metrics_diag'] = module
    sys.path.insert(0, str(Path(path).parent))
    spec.loader.exec_module(module)
    return module


def one(args) -> None:
    sid = args.sample_id
    out_dir = args.root / 'diag' / sid
    receipt = json.loads((args.a1_root / 'work' / sid / 'REVISE' / 'receipt.json').read_text())
    if receipt['status'] != 'ok' or receipt['modality'] != 'iST':
        raise SystemExit(f'{sid}: no finished iST REVISE scoring in {args.a1_root}')
    scratch = args.scratch / 'diag' / sid
    shutil.rmtree(scratch, ignore_errors=True)
    scratch.mkdir(parents=True)
    argv = set_option(list(receipt['argv']), '--out', scratch / 'scoring.csv')
    argv = set_option(argv, '--detail', scratch / 'detail')
    M = load_scorer(argv[1])
    state: dict = {'totals': []}
    original_block, original_slice, original_lognorm = M._block_metrics, M.compute_slice_metrics, M.lognorm

    def lognorm(adata, scale):
        if scale == 'counts':
            state['totals'].append((adata.shape, np.asarray(adata.X.sum(axis=1), dtype=np.float64).ravel()))
            state['totals'] = state['totals'][-4:]
        return original_lognorm(adata, scale)

    def slice_metrics(raw, method_adata=None, **kwargs):
        state.update(raw=raw, method_adata=method_adata)
        return original_slice(raw, method_adata, **kwargs)

    def block_metrics(block, raw_block, paired, ctx):
        totals = next((t for shape, t in reversed(state['totals']) if shape == block.shape), None)
        result = original_block(block, raw_block, paired, ctx)
        if totals is None:
            raise RuntimeError('library sizes of the REVISE block were not seen; is the matrix flagged as logged?')
        a1 = {name: float(result[name].value) for name in ('A1_ARI', 'A1_NMI') if result[name].status == 'ok'}
        state['result'] = diagnose(M, block, ctx, state['raw'], state['method_adata'], totals, a1)
        return result

    M._block_metrics, M.compute_slice_metrics, M.lognorm = block_metrics, slice_metrics, lognorm
    started = time.time()
    M.main(argv[2:])
    if 'result' not in state:
        raise SystemExit(f'{sid}: the scorer never reached the block metrics')
    summary, tables = state['result']
    stored = args.a1_root / 'work' / sid / 'REVISE' / 'metrics.csv'
    if stored.is_file():
        table = pd.read_csv(stored)
        value = table.loc[table['metric'] == 'A1_ARI', 'value']
        if len(value):
            summary['a1_ari_stored'] = float(value.iloc[0])
            summary['a1_matches_stored'] = bool(abs(float(value.iloc[0]) - summary['a1_ari']) < 1e-9)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.insert(0, 'sample_id', sid)
        table.to_csv(out_dir / f'{name}.csv', index=False)
    summary.update(sample_id=sid, platform=option(argv, '--platform'), seconds=round(time.time() - started, 1),
                   scorer=argv[1], scorer_sha256=sha256(argv[1]), script_sha256=sha256(__file__),
                   source_receipt=str(args.a1_root / 'work' / sid / 'REVISE' / 'receipt.json'),
                   raw=option(argv, '--raw'), svc=option(argv, '--adata'), host=os.uname().nodename,
                   utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), status='ok')
    if (scratch / 'scoring.csv').is_file():                      # the scorer's own rows of this run (A1, B3 to B5)
        shutil.copyfile(scratch / 'scoring.csv', out_dir / 'scoring.csv')
    write(out_dir / 'summary.json', summary)
    shutil.rmtree(scratch, ignore_errors=True)
    print(f'{sid}: diagnosed in {summary["seconds"]} s', flush=True)


# ---------------------------------------------------------------- driver and tables
def slices(a1_root: Path) -> list[tuple[str, int]]:
    found = []
    for folder in sorted((a1_root / 'work').iterdir()):
        path = folder / 'REVISE' / 'receipt.json'
        if path.is_file():
            record = json.loads(path.read_text())
            if record.get('modality') == 'iST' and record.get('status') == 'ok':
                size = Path(option(record['argv'], '--adata')).stat().st_size
                found.append((folder.name, size))
    return found


def run(args) -> None:
    todo = sorted(slices(args.a1_root), key=lambda item: item[1], reverse=args.largest_first)
    if args.sample_id:
        todo = [item for item in todo if item[0] in set(args.sample_id)]
    print(f'{len(todo)} iST slices', flush=True)
    for sid, size in todo:
        folder = args.root / 'diag' / sid
        folder.mkdir(parents=True, exist_ok=True)
        if (folder / 'summary.json').is_file() and not args.force:
            continue
        with (folder / 'lock').open('a') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                continue
            if (folder / 'summary.json').is_file() and not args.force:
                continue
            started = time.time()
            command = [sys.executable, __file__, 'one', '--sample-id', sid, '--root', str(args.root),
                       '--a1-root', str(args.a1_root), '--scratch', str(args.scratch)]
            with (folder / 'log.txt').open('w') as log:
                code = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode
            print(f'{sid} ({size / 1e9:.1f} GB) exit {code} in {time.time() - started:.0f} s', flush=True)
            if code:
                print((folder / 'log.txt').read_text()[-3000:], flush=True)


def soft_scores(table, index) -> np.ndarray | None:
    """Soft subtype scores of the cells `index`, without the columns that are empty for them."""
    if table is None:
        return None
    values = table.to_numpy(dtype=float) if isinstance(table, pd.DataFrame) else np.asarray(table, dtype=float)
    values = values[index]
    return values[:, ~np.isnan(values).all(axis=0)]


def refine(args) -> None:
    """Per type and stored refinement resolution: the engine's align score against a permutation, on all delivered
    cells. Reads obs and obsm only."""
    import anndata as ad
    for sid, _ in slices(args.a1_root):
        folder = args.root / 'diag' / sid
        target = folder / 'refine_all_cells.csv'
        if target.is_file() and not args.force:
            continue
        receipt = json.loads((args.a1_root / 'work' / sid / 'REVISE' / 'receipt.json').read_text())
        svc = ad.read_h5ad(option(receipt['argv'], '--adata'), backed='r')
        obs = svc.obs
        if 'SVC_cluster' not in obs:
            print(sid, 'no SVC_cluster', flush=True)
            continue
        table = svc.obsm['Level2'] if 'Level2' in svc.obsm else None
        print(sid, svc.shape, 'soft', type(table).__name__, getattr(table, 'shape', None),
              list(table.columns[:4]) if isinstance(table, pd.DataFrame) else '', flush=True)
        stored = sorted(float(c.split('_', 1)[1]) for c in obs.columns
                        if c.startswith('leiden_') and c.split('_', 1)[1].replace('.', '', 1).isdigit())
        broad_col = next(c for c in ('Level1', 'revise_Level1') if c in obs)
        broad = obs[broad_col].astype(str).to_numpy()
        cluster = obs['SVC_cluster'].astype(str).to_numpy()
        donors = obs['revise_ist_donor_count'].to_numpy() if 'revise_ist_donor_count' in obs else None
        rng = np.random.default_rng(0)
        rows = []
        for name in sorted(set(broad)):
            where = np.where(broad == name)[0]
            local = np.array([json.loads(s)[1] if s.startswith('[') else s for s in cluster[where]])
            labels = {r: obs[f'leiden_{r:g}'].astype(str).to_numpy()[where] for r in stored}
            matches = [r for r in stored if (labels[r] == local).all()]
            values = soft_scores(table, where)
            for r in stored:
                row = dict(sample_id=sid, level1=name, cells=int(len(where)), resolution=r,
                           selected=bool(matches and r == max(matches)), delivered_clusters=int(len(set(local))),
                           clusters_at_resolution=int(len(set(labels[r]))))
                if donors is not None:
                    row.update(min_donors=int(donors[where].min()),
                               cells_with_fewer_than_10_donors=int((donors[where] < 10).sum()))
                if values is not None and values.shape[1]:
                    row.update(subtypes_scored=int(values.shape[1]), **refine_scores(values, labels[r], rng))
                rows.append(row)
        folder.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(target, index=False)
        svc.file.close()


def flat(prefix: str, value, row: dict) -> None:
    if isinstance(value, dict):
        for key, inner in value.items():
            flat(f'{prefix}.{key}' if prefix else str(key), inner, row)
    else:
        row[prefix] = value


def collect(args) -> None:
    args.out.mkdir(parents=True, exist_ok=True)
    rows, parts = [], {name: [] for name in (*TABLES, 'scoring')}
    for sid, _ in slices(args.a1_root):
        folder = args.root / 'diag' / sid
        if not (folder / 'summary.json').is_file():
            print('missing', sid)
            continue
        summary = json.loads((folder / 'summary.json').read_text())
        row: dict = {}
        flat('', {k: v for k, v in summary.items() if k not in ('support_by_level1', 'skipped_cell_types')}, row)
        row['skipped_cell_types'] = json.dumps(summary.get('skipped_cell_types', {}), ensure_ascii=False)
        row['support_by_level1'] = json.dumps(summary.get('support_by_level1', {}), ensure_ascii=False)
        rows.append(row)
        for name in parts:
            path = folder / f'{name}.csv'
            if path.is_file() and path.stat().st_size > 1:
                try:
                    parts[name].append(pd.read_csv(path))
                except pd.errors.EmptyDataError:
                    pass
    table = pd.DataFrame(rows)
    first = [c for c in ('sample_id', 'platform', 'route') if c in table]
    table[first + [c for c in table if c not in first]].to_csv(args.out / 'slices.csv', index=False)
    for name, frames in parts.items():
        if frames:
            pd.concat(frames, ignore_index=True).to_csv(args.out / f'{name}.csv', index=False)
    print(f'{len(rows)} slices -> {args.out}')


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ('run', 'one', 'refine', 'collect'):
        p = sub.add_parser(name)
        p.add_argument('--root', type=Path, default=ROOT)
        p.add_argument('--a1-root', type=Path, default=A1)
        p.add_argument('--scratch', type=Path, default=SCRATCH)
        if name == 'run':
            p.add_argument('--sample-id', nargs='*')
            p.add_argument('--largest-first', action='store_true')
            p.add_argument('--force', action='store_true')
        elif name == 'refine':
            p.add_argument('--force', action='store_true')
        elif name == 'one':
            p.add_argument('--sample-id', required=True)
        else:
            p.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        {'run': run, 'one': one, 'refine': refine, 'collect': collect}[args.command](args)
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)


if __name__ == '__main__':
    main()
