#!/usr/bin/env python3
"""sST placement benchmark: out-of-spot cells and within-spot type placement (2026-12-16).

Ground truth is a Visium-geometry simulation built from Xenium cells with a same-section H&E:
55 um circular spots on a 100 um hexagonal pitch. A spot's counts are the sum of the cells whose centroid lies in the
circle; every other cell is a hidden out-of-spot ("gap") cell.

Subcommands (QZ root REVISE/sst_placement_bench_20261216/):
  simulate   hex grid x offsets -> sim/<slice>/<offset>/{spots.h5ad, truth_cells.csv, grid.json}
  segment    StarDist 2D_versatile_he on he-raw.jpg -> seg/<slice>/nuclei.csv (+ mask .npy)
  features   handcrafted nucleus features (+ HIPT ViT-256 embeddings when --hipt) -> seg/<slice>/features_*.npy
  nuclei     per condition (oracle / seg / ...) build the REVISE input: uns['all_cells_in_spot'] over nuclei inside
             spots, uns['revise_cell_locations'], plus the gap-nucleus table
  arms       within-spot and out-of-spot arms from one REVISE run (quota = REVISE's per-spot type counts)
  score      truth-referenced metrics for every arm
  summarize  tables

The pure functions (geometry, simulation, matching, arms, metrics) are imported by tests/test_sst_placement_bench.py.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

SPOT_DIAMETER_UM = 55.0
SPOT_PITCH_UM = 100.0
MATCH_RADIUS_UM = 8.0


def sha256(path, block=1 << 22):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(block), b''):
            digest.update(chunk)
    return digest.hexdigest()


# --------------------------------------------------------------------------------------------------------------------
# Geometry and simulation


def hex_centers(bounds, pitch=SPOT_PITCH_UM, offset=(0.0, 0.0)):
    """Visium hex lattice covering bounds = (xmin, xmax, ymin, ymax): rows pitch*sqrt(3)/2 apart, odd rows shifted by
    pitch/2. offset (dx, dy) moves the whole lattice; it is taken modulo one lattice period."""
    xmin, xmax, ymin, ymax = map(float, bounds)
    row_step = pitch * np.sqrt(3.0) / 2.0
    dx = float(offset[0]) % pitch
    dy = float(offset[1]) % (2.0 * row_step)
    rows = np.arange(ymin - 2 * row_step + dy, ymax + 2 * row_step, row_step)
    centers = []
    for index, y in enumerate(rows):
        shift = (pitch / 2.0) if index % 2 else 0.0
        xs = np.arange(xmin - 2 * pitch + dx + shift, xmax + 2 * pitch, pitch)
        centers.append(np.column_stack((xs, np.full(xs.size, y))))
    centers = np.vstack(centers)
    keep = ((centers[:, 0] >= xmin - pitch) & (centers[:, 0] <= xmax + pitch)
            & (centers[:, 1] >= ymin - pitch) & (centers[:, 1] <= ymax + pitch))
    return centers[keep]


def spot_membership(cell_xy, centers, radius=SPOT_DIAMETER_UM / 2.0):
    """Index of the spot whose circle contains each cell centroid, -1 for gap cells. Circles do not overlap when
    2 * radius < pitch, so the nearest centre decides."""
    from scipy.spatial import cKDTree

    cell_xy = np.asarray(cell_xy, float)
    if len(centers) == 0:
        return np.full(len(cell_xy), -1, dtype=np.int64)
    distance, index = cKDTree(np.asarray(centers, float)).query(cell_xy, k=1)
    return np.where(distance <= radius, index, -1).astype(np.int64)


def simulate_spots(counts, cell_xy, cell_ids, centers, radius=SPOT_DIAMETER_UM / 2.0):
    """Sum cell counts into spots. Only spots containing at least one cell are kept (tissue spots).

    Returns (spot_counts csr, spot_centers, spot_names, membership per cell as kept-spot index or -1, mapping)."""
    from scipy import sparse

    membership = spot_membership(cell_xy, centers, radius)
    used = np.unique(membership[membership >= 0])
    remap = np.full(len(centers), -1, dtype=np.int64)
    remap[used] = np.arange(used.size)
    kept = np.where(membership >= 0, remap[np.maximum(membership, 0)], -1)
    inside = np.flatnonzero(kept >= 0)
    assignment = sparse.csr_matrix((np.ones(inside.size), (kept[inside], inside)), shape=(used.size, len(cell_xy)))
    matrix = counts if sparse.issparse(counts) else sparse.csr_matrix(np.asarray(counts))
    spot_counts = sparse.csr_matrix(assignment @ matrix)
    names = np.array([f'SPOT_{int(i):05d}' for i in used])
    ids = np.asarray(cell_ids).astype(str)
    mapping = {name: [] for name in names}
    for cell, spot in zip(ids[inside], kept[inside]):
        mapping[names[spot]].append(cell)
    return spot_counts, np.asarray(centers, float)[used], names, kept, mapping


def grid_offsets(n, seed, pitch=SPOT_PITCH_UM):
    rng = np.random.default_rng(seed)
    row_period = pitch * np.sqrt(3.0)
    return [(float(rng.uniform(0, pitch)), float(rng.uniform(0, row_period))) for _ in range(n)]


# --------------------------------------------------------------------------------------------------------------------
# Matching predicted nuclei to truth cells


def match_nuclei(pred_xy, truth_xy, radius=MATCH_RADIUS_UM):
    """One-to-one matching of predicted nuclei to truth cells within radius (minimum total distance).

    Returns an int array over predictions: matched truth index or -1."""
    from scipy.optimize import linear_sum_assignment
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    pred_xy = np.asarray(pred_xy, float)
    truth_xy = np.asarray(truth_xy, float)
    out = np.full(len(pred_xy), -1, dtype=np.int64)
    if not len(pred_xy) or not len(truth_xy):
        return out
    pairs = cKDTree(pred_xy).query_ball_tree(cKDTree(truth_xy), r=radius)
    rows, cols = [], []
    for i, js in enumerate(pairs):
        rows.extend([i] * len(js))
        cols.extend(js)
    if not rows:
        return out
    rows = np.asarray(rows)
    cols = np.asarray(cols)
    n_pred = len(pred_xy)
    graph = csr_matrix((np.ones(rows.size), (rows, cols + n_pred)), shape=(n_pred + len(truth_xy),) * 2)
    _, component = connected_components(graph, directed=False)
    edge_component = component[rows]
    for comp in np.unique(edge_component):
        sel = edge_component == comp
        r_local, r_inv = np.unique(rows[sel], return_inverse=True)
        c_local, c_inv = np.unique(cols[sel], return_inverse=True)
        cost = np.full((r_local.size, c_local.size), 1e6)
        cost[r_inv, c_inv] = np.linalg.norm(pred_xy[rows[sel]] - truth_xy[cols[sel]], axis=1)
        ri, ci = linear_sum_assignment(cost)
        ok = cost[ri, ci] < 1e6
        out[r_local[ri[ok]]] = c_local[ci[ok]]
    return out


# --------------------------------------------------------------------------------------------------------------------
# Quotas and quota-exact assignment (the engine's SpotSrKernel.assign_cell_types: one LAP per spot)


def quota_from_labels(groups, labels, types):
    """groups[i] = spot / region of in-group cell i, labels[i] its type -> DataFrame groups x types of counts."""
    table = pd.crosstab(pd.Series(np.asarray(groups).astype(str), name='group'),
                        pd.Series(np.asarray(labels).astype(str), name='type'))
    return table.reindex(columns=list(types), fill_value=0).astype(np.int64)


def round_quota(expected, total):
    """Largest-remainder rounding of an expected count vector to an exact nonnegative integer total."""
    expected = np.clip(np.asarray(expected, float), 0, None)
    if total <= 0:
        return np.zeros(expected.size, dtype=np.int64)
    if expected.sum() <= 0:
        expected = np.ones(expected.size)
    scaled = expected / expected.sum() * total
    base = np.floor(scaled).astype(np.int64)
    remainder = int(total - base.sum())
    if remainder:
        base[np.argsort(-(scaled - base), kind='stable')[:remainder]] += 1
    return base


def lap_assign(groups, quota, scores, types):
    """Quota-exact assignment maximising sum of scores[i, type] inside each group (engine LAP).

    groups: array over cells; quota: DataFrame (group x types) of ints whose rows sum to the group sizes;
    scores: cells x types. Returns labels (object array)."""
    from scipy.optimize import linear_sum_assignment

    groups = np.asarray(groups).astype(str)
    scores = np.asarray(scores, float)
    types = np.asarray(list(types), dtype=object)
    labels = np.empty(len(groups), dtype=object)
    order = np.argsort(groups, kind='stable')
    bounds = np.flatnonzero(np.r_[True, groups[order][1:] != groups[order][:-1], True])
    for start, stop in zip(bounds[:-1], bounds[1:]):
        members = order[start:stop]
        counts = quota.loc[groups[members[0]]].to_numpy(np.int64)
        if counts.sum() != members.size:
            raise ValueError(f'quota of {groups[members[0]]} sums to {counts.sum()}, group has {members.size}')
        slots = np.repeat(np.arange(types.size), counts)
        if members.size == 1 or np.unique(slots).size == 1:
            labels[members] = types[slots]
            continue
        rows, cols = linear_sum_assignment(scores[np.ix_(members, slots)], maximize=True)
        labels[members[rows]] = types[slots[cols]]
    return labels


def random_assign(groups, quota, types, seed):
    rng = np.random.default_rng(seed)
    noise = rng.random((len(groups), len(types)))
    return lap_assign(groups, quota, noise, types)


# --------------------------------------------------------------------------------------------------------------------
# Spatial helpers


def knn_graph(xy, k=6, max_distance=30.0):
    """Symmetric 0/1 neighbour graph (csr) of the k nearest nuclei within max_distance um."""
    from scipy import sparse
    from scipy.spatial import cKDTree

    xy = np.asarray(xy, float)
    n = len(xy)
    if n < 2:
        return sparse.csr_matrix((n, n))
    distance, index = cKDTree(xy).query(xy, k=min(k + 1, n))
    rows = np.repeat(np.arange(n), index.shape[1] - 1)
    cols = index[:, 1:].ravel()
    ok = distance[:, 1:].ravel() <= max_distance
    graph = sparse.csr_matrix((np.ones(ok.sum()), (rows[ok], cols[ok])), shape=(n, n))
    graph = ((graph + graph.T) > 0).astype(np.float64)
    return graph.tocsr()


def interpolate_proportions(xy, spot_xy, spot_props, bandwidth=50.0, max_distance=150.0):
    """Gaussian-kernel interpolation of spot proportions to positions (Spotiphy-style out-of-spot prior).
    Positions with no spot within max_distance take the nearest spot."""
    from scipy.spatial import cKDTree

    xy = np.asarray(xy, float)
    props = np.asarray(spot_props, float)
    tree = cKDTree(np.asarray(spot_xy, float))
    out = np.zeros((len(xy), props.shape[1]))
    neighbours = tree.query_ball_point(xy, r=max_distance)
    for i, js in enumerate(neighbours):
        if not js:
            js = [int(tree.query(xy[i])[1])]
        js = np.asarray(js)
        d2 = ((np.asarray(spot_xy)[js] - xy[i]) ** 2).sum(1)
        w = np.exp(-d2 / (2 * bandwidth ** 2))
        if w.sum() <= 0:
            w = np.ones_like(w)
        out[i] = w @ props[js] / w.sum()
    out /= np.clip(out.sum(1, keepdims=True), 1e-12, None)
    return out


def gap_regions(gap_xy, spot_xy, spot_names):
    """Each gap nucleus belongs to the Voronoi region of its nearest spot: a 'virtual spot' for gap quotas."""
    from scipy.spatial import cKDTree

    if len(gap_xy) == 0:
        return np.array([], dtype=object)
    _, index = cKDTree(np.asarray(spot_xy, float)).query(np.asarray(gap_xy, float), k=1)
    return np.array([f'GAP_{name}' for name in np.asarray(spot_names)[index]], dtype=object)


def gap_quota(regions, gap_props, types):
    """Region quota = largest-remainder rounding of the summed interpolated proportions of its gap nuclei."""
    regions = np.asarray(regions).astype(str)
    frame = pd.DataFrame(np.asarray(gap_props, float), columns=list(types))
    frame['region'] = regions
    expected = frame.groupby('region', sort=True).sum()
    sizes = pd.Series(regions).value_counts()
    quota = pd.DataFrame(
        [round_quota(expected.loc[r].to_numpy(), int(sizes.loc[r])) for r in expected.index],
        index=expected.index, columns=list(types))
    return quota


# --------------------------------------------------------------------------------------------------------------------
# Arms. Every within-group arm returns labels with the group quota exactly; scores are cells x types.


def potts_icm(groups, quota, unary, graph, types, beta, sweeps=10, init=None, seed=0):
    """Quota-constrained ICM for a Potts prior: score_ik = unary_ik + beta * #(neighbours labelled k);
    each sweep re-solves every group's LAP with the neighbours' current labels (route 2, SpatialScope-like)."""
    types = list(types)
    labels = (np.asarray(init, dtype=object).copy() if init is not None
              else random_assign(groups, quota, types, seed))
    for _ in range(int(sweeps)):
        onehot = np.zeros((len(labels), len(types)))
        index = {t: j for j, t in enumerate(types)}
        onehot[np.arange(len(labels)), [index[str(l)] for l in labels]] = 1.0
        scores = np.asarray(unary, float) + beta * (graph @ onehot)
        new = lap_assign(groups, quota, scores, types)
        if (new == labels).all():
            break
        labels = new
    return labels


def constrained_kmeans(groups, quota, features, types, restarts=5, iters=30, seed=0):
    """MHAST-like route 3a: minimise the within-type scatter tr(W) (= maximise Calinski-Harabasz at fixed type
    sizes) by within-group label permutation; coordinate descent with one LAP per group; best of restarts."""
    features = np.asarray(features, float)
    types = list(types)
    best, best_w = None, np.inf
    for r in range(int(restarts)):
        labels = random_assign(groups, quota, types, seed + r)
        for _ in range(int(iters)):
            means = np.vstack([features[labels == t].mean(0) if (labels == t).any() else np.full(features.shape[1], np.nan)
                               for t in types])
            means = np.where(np.isnan(means), 0.0, means)
            scores = -((features[:, None, :] - means[None]) ** 2).sum(-1)
            new = lap_assign(groups, quota, scores, types)
            if (new == labels).all():
                break
            labels = new
        within = sum(((features[labels == t] - features[labels == t].mean(0)) ** 2).sum()
                     for t in types if (labels == t).any())
        if within < best_w:
            best, best_w = labels, within
    return best


def _softmax(z):
    z = z - z.max(1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(1, keepdims=True)


def bag_mlp(features, bag_index, bag_props, hidden=64, epochs=300, lr=1e-2, l2=1e-4, seed=0):
    """HEDeST-like route 3b classifier: g(f) = softmax(MLP(f)), trained so that each spot's mean prediction matches
    its proportions (cross-entropy of p_s against mean_i g(f_i)). Full-batch Adam, numpy. Returns predict(features)."""
    rng = np.random.default_rng(seed)
    x = np.asarray(features, float)
    bags = np.asarray(bag_index, np.int64)
    p = np.asarray(bag_props, float)
    n_bags, k = p.shape
    sizes = np.bincount(bags, minlength=n_bags).astype(float)
    d = x.shape[1]
    params = {'W1': rng.normal(0, np.sqrt(2 / d), (d, hidden)), 'b1': np.zeros(hidden),
              'W2': rng.normal(0, np.sqrt(1 / hidden), (hidden, k)), 'b2': np.zeros(k)}
    moments = {name: (np.zeros_like(v), np.zeros_like(v)) for name, v in params.items()}
    for step in range(1, int(epochs) + 1):
        z1 = x @ params['W1'] + params['b1']
        h = np.maximum(z1, 0)
        s = _softmax(h @ params['W2'] + params['b2'])
        q = np.zeros((n_bags, k))
        np.add.at(q, bags, s)
        q /= np.clip(sizes, 1, None)[:, None]
        q = np.clip(q, 1e-9, None)
        # L = -sum_b sum_k p_bk log q_bk / n_bags ; dL/ds_i = -(p_b / q_b) / (n_b * n_bags)
        ds = -(p[bags] / q[bags]) / (np.clip(sizes[bags], 1, None)[:, None] * n_bags)
        dz = s * (ds - (s * ds).sum(1, keepdims=True))
        grads = {'W2': h.T @ dz + l2 * params['W2'], 'b2': dz.sum(0)}
        dh = dz @ params['W2'].T
        dz1 = dh * (z1 > 0)
        grads['W1'] = x.T @ dz1 + l2 * params['W1']
        grads['b1'] = dz1.sum(0)
        for name in params:
            m, v = moments[name]
            m = 0.9 * m + 0.1 * grads[name]
            v = 0.999 * v + 0.001 * grads[name] ** 2
            moments[name] = (m, v)
            params[name] -= lr * (m / (1 - 0.9 ** step)) / (np.sqrt(v / (1 - 0.999 ** step)) + 1e-8)

    def predict(f):
        f = np.asarray(f, float)
        return _softmax(np.maximum(f @ params['W1'] + params['b1'], 0) @ params['W2'] + params['b2'])

    return predict


def ppsa(probs, local_prior, train_prior):
    """Prior probability shift adjustment: p'(k|i) ∝ p(k|i) * pi_local,k / pi_train,k."""
    adjusted = np.asarray(probs, float) * np.asarray(local_prior, float) / np.clip(np.asarray(train_prior, float), 1e-9, None)
    adjusted = np.clip(adjusted, 0, None)
    total = adjusted.sum(1, keepdims=True)
    return np.where(total > 0, adjusted / np.clip(total, 1e-300, None), 1.0 / adjusted.shape[1])


def gaussian_em(features, priors, iters=50, reg=1e-3):
    """STIE-like route 4a: per-type diagonal Gaussians on morphology; E-step r_ik ∝ prior_ik N(f_i | mu_k, var_k),
    with the spot (or interpolated) proportions as fixed per-cell priors. Returns log responsibilities."""
    x = np.asarray(features, float)
    pri = np.clip(np.asarray(priors, float), 1e-9, None)
    r = pri / pri.sum(1, keepdims=True)
    for _ in range(int(iters)):
        weight = r.sum(0) + 1e-9
        mu = (r.T @ x) / weight[:, None]
        var = (r.T @ (x ** 2)) / weight[:, None] - mu ** 2 + reg
        loglik = -0.5 * (((x[:, None, :] - mu[None]) ** 2) / var[None] + np.log(var)[None]).sum(-1)
        logpost = np.log(pri) + loglik
        logpost -= logpost.max(1, keepdims=True)
        new = np.exp(logpost)
        new /= new.sum(1, keepdims=True)
        if np.abs(new - r).max() < 1e-6:
            r = new
            break
        r = new
    return np.log(np.clip(r, 1e-300, None))


def markov_diffusion(graph, x0, alpha=0.5, steps=10):
    """Thor-like route 4b: X <- (1 - alpha) X0 + alpha T X on a row-normalised graph, then per-gene rescaling of the
    spread back to the seed's (anti-shrinking)."""
    from scipy import sparse

    graph = sparse.csr_matrix(graph, dtype=float)
    degree = np.asarray(graph.sum(1)).ravel()
    transition = sparse.diags(1.0 / np.clip(degree, 1e-12, None)) @ graph
    x0 = np.asarray(x0, float)
    x = x0.copy()
    for _ in range(int(steps)):
        x = (1 - alpha) * x0 + alpha * (transition @ x)
    mean0, std0 = x0.mean(0), x0.std(0)
    mean, std = x.mean(0), x.std(0)
    scale = np.divide(std0, std, out=np.ones_like(std), where=std > 0)
    return np.clip((x - mean) * scale + mean0, 0, None)


# --------------------------------------------------------------------------------------------------------------------
# Truth-referenced metrics


def label_scores(true, pred, types, rare=()):
    """Accuracy, macro-F1 over types present in the truth, per-type recall, mean recall of the rare types."""
    from sklearn.metrics import f1_score

    true = np.asarray(true).astype(str)
    pred = np.asarray(pred).astype(str)
    present = [t for t in types if (true == t).any()]
    out = {'n': int(true.size), 'accuracy': float((true == pred).mean()) if true.size else np.nan,
           'macro_f1': float(f1_score(true, pred, labels=present, average='macro', zero_division=0))
           if true.size else np.nan}
    recall = {t: float((pred[true == t] == t).mean()) for t in present}
    out['recall'] = recall
    rare_present = [t for t in rare if t in recall]
    out['rare_recall'] = float(np.mean([recall[t] for t in rare_present])) if rare_present else np.nan
    return out


def expected_random_accuracy(groups, labels_true, quota_or_labels_pred):
    """Analytic accuracy of a random within-group permutation: sum_g sum_k n_gk(true) * n_gk(pred) / n_g."""
    groups = np.asarray(groups).astype(str)
    t = pd.crosstab(groups, np.asarray(labels_true).astype(str))
    p = pd.crosstab(groups, np.asarray(quota_or_labels_pred).astype(str))
    cols = t.columns.union(p.columns)
    t = t.reindex(columns=cols, fill_value=0)
    p = p.reindex(index=t.index, columns=cols, fill_value=0)
    size = t.sum(1).to_numpy(float)
    return float(((t.to_numpy() * p.to_numpy()).sum(1) / np.clip(size, 1, None)).sum() / max(size.sum(), 1))


def neighbourhood_matrix(xy, labels, types, radius=30.0):
    """Row-normalised type-to-type neighbour frequencies within radius (cell itself excluded)."""
    from scipy.spatial import cKDTree

    labels = np.asarray(labels).astype(str)
    index = {t: j for j, t in enumerate(types)}
    code = np.array([index.get(l, -1) for l in labels])
    pairs = cKDTree(np.asarray(xy, float)).query_pairs(r=radius, output_type='ndarray')
    m = np.zeros((len(types), len(types)))
    if len(pairs):
        a, b = code[pairs[:, 0]], code[pairs[:, 1]]
        ok = (a >= 0) & (b >= 0)
        np.add.at(m, (a[ok], b[ok]), 1)
        np.add.at(m, (b[ok], a[ok]), 1)
    return m / np.clip(m.sum(1, keepdims=True), 1, None)


def neighbourhood_agreement(xy_true, labels_true, xy_pred, labels_pred, types, radius=30.0):
    """Pearson r between the truth's and the prediction's neighbour-frequency matrices (rows with truth support)."""
    a = neighbourhood_matrix(xy_true, labels_true, types, radius)
    b = neighbourhood_matrix(xy_pred, labels_pred, types, radius)
    keep = a.sum(1) > 0
    x, y = a[keep].ravel(), b[keep].ravel()
    if x.std() == 0 or y.std() == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


def local_entropy(xy, labels, radius=30.0):
    """Mean Shannon entropy of the label mix among each cell's neighbours (itself included)."""
    from scipy.spatial import cKDTree

    labels = np.asarray(labels).astype(str)
    neighbours = cKDTree(np.asarray(xy, float)).query_ball_point(np.asarray(xy, float), r=radius)
    values = []
    for js in neighbours:
        _, counts = np.unique(labels[js], return_counts=True)
        p = counts / counts.sum()
        values.append(float(-(p * np.log(p)).sum()))
    return float(np.mean(values)) if values else np.nan


def window_jsd(xy_true, labels_true, xy_pred, labels_pred, types, window=100.0):
    """Mean Jensen-Shannon distance of type composition over square windows that hold truth cells."""
    from scipy.spatial.distance import jensenshannon

    def counts(xy, labels):
        cells = np.floor(np.asarray(xy, float) / window).astype(np.int64)
        frame = pd.DataFrame({'i': cells[:, 0], 'j': cells[:, 1], 't': np.asarray(labels).astype(str)})
        return pd.crosstab([frame['i'], frame['j']], frame['t']).reindex(columns=list(types), fill_value=0)

    a = counts(xy_true, labels_true)
    b = counts(xy_pred, labels_pred).reindex(index=a.index, fill_value=0)
    values = [jensenshannon(x, y) for x, y in zip(a.to_numpy(float), b.to_numpy(float)) if y.sum() > 0 and x.sum() > 0]
    missing = int((b.sum(1) == 0).sum())
    return (float(np.mean(values)) if values else np.nan), missing


# --------------------------------------------------------------------------------------------------------------------
# QZ subcommands


def write_json(path, payload):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(payload, indent=2, default=str))


def cmd_inspect(args):
    import anndata as ad

    for path in args.h5ad:
        a = ad.read_h5ad(path, backed='r')
        print('==', path, a.shape, flush=True)
        print('obs:', list(a.obs.columns))
        print('obsm:', list(a.obsm.keys()), 'uns:', list(a.uns.keys())[:20])
        for col in a.obs.columns:
            if a.obs[col].dtype.name in ('category', 'object') and a.obs[col].nunique() <= 60:
                print(' ', col, a.obs[col].value_counts().to_dict())
        x = a.X[: min(200, a.n_obs)]
        x = x.toarray() if hasattr(x, 'toarray') else np.asarray(x)
        print('X sample: max', float(x.max()), 'integer', bool(np.allclose(x, np.round(x))), 'row sums', x.sum(1)[:5])
        a.file.close()


def cmd_simulate(args):
    import anndata as ad
    from scipy import sparse

    truth = ad.read_h5ad(args.truth)
    xy = np.asarray(truth.obsm['spatial'], float)
    labels = truth.obs[args.label_col].astype(str).to_numpy()
    ids = truth.obs_names.astype(str).to_numpy()
    counts = truth.layers[args.layer] if args.layer else truth.X
    counts = sparse.csr_matrix(counts, dtype=np.float32)
    bounds = (xy[:, 0].min(), xy[:, 0].max(), xy[:, 1].min(), xy[:, 1].max())
    for k, offset in enumerate(grid_offsets(args.offsets, args.seed)):
        out = Path(args.out) / f'off{k}'
        out.mkdir(parents=True, exist_ok=True)
        centers = hex_centers(bounds, offset=offset)
        spot_x, spot_xy, names, kept, mapping = simulate_spots(counts, xy, ids, centers)
        spots = ad.AnnData(X=sparse.csr_matrix(spot_x, dtype=np.float32), var=truth.var[[]].copy(),
                           obs=pd.DataFrame({'n_truth_cells': [len(mapping[n]) for n in names]}, index=names))
        spots.obsm['spatial'] = spot_xy
        spots.write_h5ad(out / 'spots.h5ad', compression='gzip')
        table = pd.DataFrame({'cell_id': ids, 'x': xy[:, 0], 'y': xy[:, 1], 'label': labels,
                              'spot': np.where(kept >= 0, names[np.maximum(kept, 0)], ''), 'in_spot': kept >= 0})
        table.to_csv(out / 'truth_cells.csv', index=False)
        record = dict(offset=offset, pitch_um=SPOT_PITCH_UM, diameter_um=SPOT_DIAMETER_UM, n_spots=int(len(names)),
                      n_cells=int(len(ids)), in_spot_fraction=float((kept >= 0).mean()),
                      cells_per_spot_median=float(np.median(spots.obs['n_truth_cells'])), label_col=args.label_col,
                      truth=str(args.truth), truth_sha256=sha256(args.truth), bounds=list(map(float, bounds)),
                      type_counts=table['label'].value_counts().to_dict(),
                      in_spot_type_counts=table.loc[table['in_spot'], 'label'].value_counts().to_dict())
        write_json(out / 'grid.json', record)
        print(out, json.dumps({k: record[k] for k in ('n_spots', 'n_cells', 'in_spot_fraction', 'cells_per_spot_median')}),
              flush=True)


REP1_COARSE = {
    'DCIS_1': 'Tumor', 'DCIS_2': 'Tumor', 'Invasive_Tumor': 'Tumor', 'Prolif_Invasive_Tumor': 'Tumor',
    'Myoepi_ACTA2+': 'Myoepithelial', 'Myoepi_KRT15+': 'Myoepithelial', 'Stromal': 'Stromal',
    'Endothelial': 'Endothelial', 'Perivascular-Like': 'Perivascular', 'CD4+_T_Cells': 'T', 'CD8+_T_Cells': 'T',
    'B_Cells': 'B', 'Macrophages_1': 'Myeloid', 'Macrophages_2': 'Myeloid', 'IRF7+_DCs': 'Myeloid',
    'LAMP3+_DCs': 'Myeloid', 'Mast_Cells': 'Mast'}
UNSCORED = 'Unlabeled'


def cmd_make_truth(args):
    """Truth h5ad of one Xenium region: counts + micron positions from --spatial, labels from --labels (Barcode,
    Cluster; HTML entities decoded), Level2 = published label, Level1 = REP1_COARSE (hybrids / unlabeled ->
    'Unlabeled': kept in the spots, never scored). Also writes the reference with the same coarse column (hybrid
    reference cells dropped)."""
    import html
    import anndata as ad

    spatial = ad.read_h5ad(args.spatial)
    labels = pd.read_csv(args.labels, dtype=str)
    labels.columns = ['cell_id', 'label']
    labels['label'] = labels['label'].map(html.unescape)
    lookup = labels.set_index('cell_id')['label']
    x0, y0, w = args.region
    xy = np.asarray(spatial.obsm['spatial'], float)
    keep = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + w) & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + w)
    truth = spatial[keep].copy()
    fine = lookup.reindex(truth.obs_names.astype(str)).fillna(UNSCORED).to_numpy()
    truth.obs['Level2'] = fine
    truth.obs['Level1'] = [REP1_COARSE.get(f, UNSCORED) for f in fine]
    truth.obs['cell_id'] = truth.obs_names.astype(str)
    truth.write_h5ad(Path(args.out_truth), compression='gzip')
    ref = ad.read_h5ad(args.reference)
    ref.obs['coarse'] = [REP1_COARSE.get(str(v), UNSCORED) for v in ref.obs[args.reference_fine_col]]
    ref = ref[ref.obs['coarse'] != UNSCORED].copy()
    ref.write_h5ad(Path(args.out_reference))
    record = dict(region_um=[x0, y0, w], n_cells=int(truth.n_obs), level1=truth.obs['Level1'].value_counts().to_dict(),
                  level2=truth.obs['Level2'].value_counts().to_dict(), reference_cells=int(ref.n_obs),
                  reference_coarse=ref.obs['coarse'].value_counts().to_dict(),
                  spatial_sha256=sha256(args.spatial), labels_sha256=sha256(args.labels),
                  reference_sha256=sha256(args.reference))
    write_json(Path(args.out_truth).with_suffix('.json'), record)
    print(json.dumps(record, indent=1), flush=True)


def image_to_um(xy_px, meta):
    """he-raw.jpg pixels -> microns (inverse of sim2real_sst_baselines.to_image)."""
    return ((np.asarray(xy_px, float) / meta['resize_scale'] + np.asarray(meta['crop_origin']) - np.asarray(meta['shift']))
            @ np.linalg.inv(np.asarray(meta['linear']))) * meta['xenium_mpp']


def um_to_image(xy_um, meta):
    return ((np.asarray(xy_um, float) / meta['xenium_mpp'] @ np.asarray(meta['linear']) + np.asarray(meta['shift'])
             - np.asarray(meta['crop_origin'])) * meta['resize_scale'])


def read_rgb(path):
    from PIL import Image

    Image.MAX_IMAGE_PIXELS = None
    return np.asarray(Image.open(path).convert('RGB'))


def degrade_image(image, um_per_px, target_um_per_px):
    """Resample an RGB crop at um_per_px down to target_um_per_px (area filter) and back onto its own grid (bicubic):
    the detail of a lower-resolution H&E tier on the same pixel frame, so the crop transform stays valid."""
    from PIL import Image

    factor = um_per_px / float(target_um_per_px)
    if factor >= 1:
        return image
    h, w = image.shape[:2]
    small = Image.fromarray(image).resize((max(1, int(round(w * factor))), max(1, int(round(h * factor)))), Image.BOX)
    return np.asarray(small.resize((w, h), Image.BICUBIC))


def cmd_degrade_image(args):
    from PIL import Image

    meta = json.loads(Path(args.meta).read_text())
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(degrade_image(read_rgb(args.image), meta['target_mpp'], args.um_per_px)).save(out)
    write_json(out.with_suffix('.json'), dict(image=str(args.image), image_sha256=sha256(args.image),
                                              source_um_per_px=meta['target_mpp'], um_per_px=args.um_per_px))
    print('degraded', args.um_per_px, flush=True)


def cmd_segment(args):
    """StarDist 2D_versatile_he (Spotiphy's segmentation model and thresholds) on the H&E crop, optionally upsampled
    so the model sees ~0.25 um/px (its training scale); centroids are reported in crop pixels and microns."""
    from csbdeep.utils import normalize
    from stardist.models import StarDist2D

    meta = json.loads(Path(args.meta).read_text())
    image = read_rgb(args.image)
    scale = float(args.upsample)
    if scale != 1:
        from PIL import Image
        image_s = np.asarray(Image.fromarray(image).resize((int(round(image.shape[1] * scale)),
                                                            int(round(image.shape[0] * scale))), Image.LANCZOS))
    else:
        image_s = image
    model = StarDist2D.from_pretrained('2D_versatile_he')
    tiles = (max(1, image_s.shape[0] // 2048), max(1, image_s.shape[1] // 2048), 1)
    labels, details = model.predict_instances(normalize(image_s, 1, 99.8, axis=(0, 1)), prob_thresh=args.prob_thresh,
                                              nms_thresh=args.nms_thresh, n_tiles=tiles, verbose=False)
    points = np.asarray(details['points'], float)[:, ::-1] / scale  # (row, col) -> (x, y) in crop pixels
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    np.save(out / 'labels.npy', labels.astype(np.int32))
    um = image_to_um(points, meta)
    table = pd.DataFrame({'nucleus_id': [f'n{i:06d}' for i in range(len(points))], 'label_value': np.arange(1, len(points) + 1),
                          'x_px': points[:, 0], 'y_px': points[:, 1], 'x': um[:, 0], 'y': um[:, 1],
                          'prob': np.asarray(details['prob'], float)})
    table.to_csv(out / 'nuclei.csv', index=False)
    write_json(out / 'segment.json', dict(image=str(args.image), image_sha256=sha256(args.image), upsample=scale,
                                          prob_thresh=args.prob_thresh, nms_thresh=args.nms_thresh, n_nuclei=len(table),
                                          mask_scale=scale, model='2D_versatile_he'))
    print('nuclei', len(table), flush=True)


def handcrafted_features(image, points_px, mask=None, mask_scale=1.0, um_per_px=0.5):
    """Per point: H / E / residual optical density mean and std in 4 um and 10 um disks (nucleus and its surround),
    plus nucleus shape from the segmentation label under the point (area, eccentricity, solidity, axes; 0 + flag when
    no label covers it)."""
    from skimage.color import rgb2hed
    from skimage.measure import regionprops

    hed = rgb2hed(image)
    h, w = hed.shape[:2]
    points_px = np.asarray(points_px, float)
    feats = []
    radii = [4.0 / um_per_px, 10.0 / um_per_px]
    for r in radii:
        rr = int(np.ceil(r))
        dy, dx = np.mgrid[-rr:rr + 1, -rr:rr + 1]
        disk = (dx ** 2 + dy ** 2) <= r ** 2
        offsets = np.column_stack((dy[disk], dx[disk]))
        rows = np.clip(np.round(points_px[:, 1])[:, None].astype(int) + offsets[None, :, 0], 0, h - 1)
        cols = np.clip(np.round(points_px[:, 0])[:, None].astype(int) + offsets[None, :, 1], 0, w - 1)
        values = hed[rows, cols]  # points x pixels x 3
        feats.append(values.mean(1))
        feats.append(values.std(1))
    names = [f'{stat}_{ch}_r{int(r * um_per_px)}' for r in radii for stat in ('mean', 'std') for ch in 'HED']
    shape = np.zeros((len(points_px), 6))
    if mask is not None:
        props = {p.label: p for p in regionprops(mask)}
        rows = np.clip(np.round(points_px[:, 1] * mask_scale).astype(int), 0, mask.shape[0] - 1)
        cols = np.clip(np.round(points_px[:, 0] * mask_scale).astype(int), 0, mask.shape[1] - 1)
        for i, value in enumerate(mask[rows, cols]):
            p = props.get(int(value))
            if p is None:
                continue
            px_um = um_per_px / mask_scale
            shape[i] = [1.0, p.area * px_um ** 2, p.eccentricity, p.solidity, p.major_axis_length * px_um,
                        p.minor_axis_length * px_um]
    names += ['has_nucleus', 'area_um2', 'eccentricity', 'solidity', 'major_um', 'minor_um']
    return np.hstack(feats + [shape]), names


def cmd_features(args):
    meta = json.loads(Path(args.meta).read_text())
    image = read_rgb(args.image)
    seg = Path(args.seg)
    mask = np.load(seg / 'labels.npy') if (seg / 'labels.npy').exists() else None
    mask_scale = json.loads((seg / 'segment.json').read_text())['mask_scale'] if mask is not None else 1.0
    for name, path in (('seg', seg / 'nuclei.csv'), ('truth', args.truth_points)):
        if not path or not Path(path).exists():
            continue
        table = pd.read_csv(path)
        points = um_to_image(table[['x', 'y']].to_numpy(float), meta)
        values, columns = handcrafted_features(image, points, mask, mask_scale, um_per_px=meta['target_mpp'])
        ids = table['nucleus_id' if 'nucleus_id' in table else 'cell_id'].astype(str).to_numpy()
        np.save(seg / f'features_hand_{name}.npy', values.astype(np.float32))
        pd.Series(ids).to_csv(seg / f'features_{name}_ids.csv', index=False, header=['id'])
        write_json(seg / f'features_hand_{name}.json', dict(columns=columns, n=len(ids)))
        print(name, values.shape, flush=True)



def hipt_token_grid(image, upstream_dir, weights, device='cuda', batch=32):
    """HIPT ViT-256 (vit_small, DINO) patch tokens over the whole crop: 256 px tiles at 0.5 um/px (the 20x scale
    HIPT-256 was trained at), 16 px = 8 um tokens -> array (H/16, W/16, 384) float16. The model and transform come
    from iStar's upstream hipt_model_utils (the copy the Tier 1 iStar runs use)."""
    import torch

    sys.path.insert(0, str(upstream_dir))
    from hipt_model_utils import eval_transforms, get_vit256  # noqa: E402

    model = get_vit256(pretrained_weights=str(weights), device=device)
    model.eval()
    transform = eval_transforms()
    h, w = image.shape[:2]
    ph, pw = -(-h // 256) * 256, -(-w // 256) * 256
    padded = np.full((ph, pw, 3), 255, dtype=np.uint8)
    padded[:h, :w] = image
    grid = np.zeros((ph // 16, pw // 16, 384), dtype=np.float16)
    tiles = [(r, c) for r in range(0, ph, 256) for c in range(0, pw, 256)]
    with torch.no_grad():
        for start in range(0, len(tiles), batch):
            chunk = tiles[start:start + batch]
            x = torch.stack([transform(padded[r:r + 256, c:c + 256]) for r, c in chunk]).to(device)
            if hasattr(model, 'forward_all'):
                tokens = model.forward_all(x)
            else:
                tokens = model.get_intermediate_layers(x, 1)[0]
            tokens = tokens[:, 1:, :].reshape(len(chunk), 16, 16, -1).float().cpu().numpy()
            for (r, c), t in zip(chunk, tokens):
                grid[r // 16:r // 16 + 16, c // 16:c // 16 + 16] = t
    return grid[: -(-h // 16), : -(-w // 16)]


def token_features(grid, points_px):
    """Per point: its own 8 um token and the mean of the 3 x 3 token neighbourhood (24 um)."""
    gh, gw = grid.shape[:2]
    r = np.clip((np.asarray(points_px)[:, 1] // 16).astype(int), 0, gh - 1)
    c = np.clip((np.asarray(points_px)[:, 0] // 16).astype(int), 0, gw - 1)
    own = grid[r, c].astype(np.float32)
    acc = np.zeros_like(own)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            acc += grid[np.clip(r + dr, 0, gh - 1), np.clip(c + dc, 0, gw - 1)].astype(np.float32)
    return np.hstack([own, acc / 9.0])


def cmd_hipt(args):
    meta = json.loads(Path(args.meta).read_text())
    image = read_rgb(args.image)
    seg = Path(args.seg)
    grid_path = seg / 'hipt_tokens.npy'
    if grid_path.exists():
        grid = np.load(grid_path)
    else:
        grid = hipt_token_grid(image, args.upstream, args.weights, device=args.device)
        np.save(grid_path, grid)
    sources = []
    for name, path in (('seg', seg / 'nuclei.csv'), ('truth', args.truth_points)):
        if path and Path(path).exists():
            table = pd.read_csv(path)
            sources.append((name, table, token_features(grid, um_to_image(table[['x', 'y']].to_numpy(float), meta))))
    stacked = np.vstack([f for _, _, f in sources])
    mean = stacked.mean(0)
    _, _, vt = np.linalg.svd(stacked[np.random.default_rng(0).permutation(len(stacked))[:50000]] - mean,
                             full_matrices=False)
    for name, table, f in sources:
        reduced = (f - mean) @ vt[:args.components].T
        np.save(seg / f'features_hipt_{name}.npy', reduced.astype(np.float32))
        ids = table['nucleus_id' if 'nucleus_id' in table else 'cell_id'].astype(str)
        ids_path = seg / f'features_{name}_ids.csv'
        if ids_path.exists() and not (pd.read_csv(ids_path)['id'].astype(str).to_numpy() == ids.to_numpy()).all():
            raise ValueError(f'{ids_path} order differs from the hipt rows')
        ids.to_frame('id').to_csv(ids_path, index=False)
        print('hipt', name, reduced.shape, flush=True)


APPLICATION_TEMPLATE = {
    'schema_version': 1,
    'application': {'svc_type': 'sc-SVC', 'mode': 'sr'},
    'algorithm': {'ot_method': 'tacco', 'sr_cell_count_method': 'cyto_linear_v1'},
    'preprocessing': {'spatial': {'min_transcript_counts': None, 'min_counts': 20, 'min_cell_counts': 20},
                      'reference': {'min_transcript_counts': None, 'min_genes': 20, 'min_cell_counts': 20}},
    'local_refinement': {'strength': 0.0, 'graph': {'method': 'pca', 'alpha': 0.2, 'n_neighbors': 10,
                                                    'exp_neighbors': 10, 'spatial_neighbors': 10}},
    'execution': {'seed': 42},
}
CONDITIONS = ('current', 'oracle', 'seg')
# Robustness (confirm slice): seg_d<X> = segmentation + features on the H&E resampled to X um/px (and back onto the
# crop grid); seg_shift<N> = seg nuclei displaced N um against the spot grid (image-to-spot registration error), at a
# fixed angle. Truth matching always uses the undisplaced nuclei.
ROBUST_CONDITIONS = ('seg_d2', 'seg_d4.6', 'seg_shift5', 'seg_shift10')
ALL_CONDITIONS = CONDITIONS + ROBUST_CONDITIONS
SHIFT_ANGLE_DEG = 30.0


def seg_variant(condition):
    """(degrade um/px or None, shift um) of a seg* condition."""
    m = re.fullmatch(r'seg(?:_d([0-9.]+))?(?:_shift([0-9.]+))?', condition)
    if not m:
        raise ValueError(condition)
    return (float(m.group(1)) if m.group(1) else None), (float(m.group(2)) if m.group(2) else 0.0)


def seg_dir_for(root, slice_name, condition):
    degrade, _ = seg_variant(condition)
    return Path(root) / 'seg' / (slice_name if degrade is None else f'{slice_name}_d{degrade:g}')


def condition_nuclei(condition, sim_dir, seg_dir):
    """Nucleus table of a condition: nucleus_id, x, y (um), plus matched truth row (-1 when unmatched)."""
    truth = pd.read_csv(Path(sim_dir) / 'truth_cells.csv')
    if condition == 'oracle':
        table = pd.DataFrame({'nucleus_id': truth['cell_id'].astype(str), 'x': truth['x'], 'y': truth['y'],
                              'truth_index': np.arange(len(truth))})
    elif condition.startswith('seg'):
        table = pd.read_csv(Path(seg_dir) / 'nuclei.csv')[['nucleus_id', 'x', 'y']].copy()
        table['nucleus_id'] = table['nucleus_id'].astype(str)
        # The H&E crop extends 250 um beyond the truth region; nuclei outside the truth bounding box are tissue the
        # simulation does not contain (not part of any spot's counts), so they are left out.
        xmin, xmax, ymin, ymax = json.loads((Path(sim_dir) / 'grid.json').read_text())['bounds']
        inside = (table['x'] >= xmin) & (table['x'] <= xmax) & (table['y'] >= ymin) & (table['y'] <= ymax)
        table = table[inside].reset_index(drop=True)
        table['truth_index'] = match_nuclei(table[['x', 'y']].to_numpy(float), truth[['x', 'y']].to_numpy(float))
        _, shift = seg_variant(condition)
        if shift:
            angle = np.deg2rad(SHIFT_ANGLE_DEG)
            table['x'] = table['x'] + shift * np.cos(angle)
            table['y'] = table['y'] + shift * np.sin(angle)
    else:
        raise ValueError(condition)
    return table


def cmd_prepare(args):
    """REVISE input of one simulated case and condition: spots.h5ad + uns['all_cells_in_spot'] over the nuclei inside
    spot circles (a spot without a nucleus keeps one synthetic cell at its centre) + uns['revise_cell_locations'];
    'current' gives the spots alone (engine cyto_linear counts). Writes input/spatial.h5ad, nuclei_all.csv,
    application.yaml."""
    import anndata as ad
    import yaml

    sim = Path(args.sim)
    out = Path(args.out)
    (out / 'input').mkdir(parents=True, exist_ok=True)
    spots = ad.read_h5ad(sim / 'spots.h5ad')
    record = dict(condition=args.condition, sim=str(sim), seg=str(args.seg) if args.seg else None)
    if args.condition != 'current':
        nuclei = condition_nuclei(args.condition, sim, args.seg)
        membership = spot_membership(nuclei[['x', 'y']].to_numpy(float), spots.obsm['spatial'])
        names = spots.obs_names.astype(str).to_numpy()
        nuclei['spot'] = np.where(membership >= 0, names[np.maximum(membership, 0)], '')
        nuclei['in_spot'] = membership >= 0
        nuclei['synthetic'] = False
        empty = sorted(set(names) - set(nuclei.loc[nuclei['in_spot'], 'spot']))
        if empty:
            centre = pd.DataFrame(spots[empty].obsm['spatial'], columns=['x', 'y'])
            synthetic = pd.DataFrame({'nucleus_id': [f'{s}_vc00' for s in empty], 'x': centre['x'], 'y': centre['y'],
                                      'truth_index': -1, 'spot': empty, 'in_spot': True, 'synthetic': True})
            nuclei = pd.concat([nuclei, synthetic], ignore_index=True)
        inside = nuclei[nuclei['in_spot']]
        mapping = {s: [] for s in names}
        for nid, s in zip(inside['nucleus_id'], inside['spot']):
            mapping[s].append(str(nid))
        spots.uns['all_cells_in_spot'] = mapping
        locations = pd.DataFrame({'spot_name': inside['spot'].astype(str).to_numpy(),
                                  'x': inside['x'].to_numpy(float), 'y': inside['y'].to_numpy(float)},
                                 index=inside['nucleus_id'].astype(str).to_numpy())
        spots.uns['revise_cell_locations'] = locations
        nuclei.to_csv(out / 'nuclei_all.csv', index=False)
        record.update(n_nuclei=int(len(nuclei)), n_in_spot=int(nuclei['in_spot'].sum()), n_synthetic=len(empty),
                      n_gap=int((~nuclei['in_spot']).sum()),
                      matched=int((nuclei['truth_index'] >= 0).sum()))
    spots.write_h5ad(out / 'input' / 'spatial.h5ad')
    config = json.loads(json.dumps(APPLICATION_TEMPLATE))
    config['inputs'] = {'st': {'path': str((out / 'input' / 'spatial.h5ad').resolve()).lstrip('/'), 'format': 'h5ad'},
                        'reference': {'path': str(Path(args.reference).resolve()).lstrip('/'), 'format': 'h5ad'}}
    if args.pm_on_cell:
        config['inputs']['pm_on_cell'] = {'path': str(Path(args.pm_on_cell).resolve()).lstrip('/')}
    config['global_anchoring'] = {'broad_column': args.broad_column}
    config['paths'] = {'root_dir': '/'}
    config['output'] = {'dir': str((out / (args.output_name or 'revise')).resolve()).lstrip('/'), 'name': 'SVC'}
    config['delivery'] = {'sample_id': args.sample_id,
                          'coordinates': {'key': 'spatial', 'unit': 'micron', 'microns_per_coordinate': 1.0}}
    (out / f'application{args.config_suffix}.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
    write_json(out / 'prepare.json', record)
    print(json.dumps(record), flush=True)


LABEL_CANDIDATES = ('revise_Level1', 'cell_type', 'Level1', 'revise_broad')


def label_key(label):
    """Case- and punctuation-free key: the engine writes 'Mono/Macro' as 'Mono_Macro'."""
    return re.sub(r'[^0-9a-z]+', '', str(label).lower())


def canonical_labels(labels, vocabulary):
    """Map each label to the vocabulary entry with the same label_key; others ('' included) are kept."""
    mapping = {label_key(v): str(v) for v in vocabulary if str(v) != ''}
    return np.asarray([mapping.get(label_key(l), l) if str(l) != '' else l for l in labels], dtype=object)


def read_revise_labels(svc_path, vocabulary=None):
    import anndata as ad

    svc = ad.read_h5ad(svc_path, backed='r')
    try:
        col = next(c for c in LABEL_CANDIDATES if c in svc.obs.columns)
        ids = svc.obs['cell_id'].astype(str).to_numpy() if 'cell_id' in svc.obs else svc.obs_names.astype(str).to_numpy()
        labels = svc.obs[col].astype(str).to_numpy()
        if vocabulary is not None:
            labels = canonical_labels(labels, vocabulary)
        return pd.Series(labels, index=ids, name=col)
    finally:
        svc.file.close()


def standardise(x):
    x = np.asarray(x, float)
    col_mean = np.nanmean(x, 0)
    x = np.where(np.isnan(x), col_mean[None], x)
    sd = x.std(0)
    return (x - x.mean(0)) / np.where(sd > 0, sd, 1.0)


def load_features(seg_dir, source, ids, sets):
    """Feature matrix for nucleus ids from features_<set>_<source>.npy (+ ids); synthetic / missing rows -> column
    means. sets: 'hand', 'hipt', or 'hand+hipt'."""
    blocks = []
    lookup = pd.read_csv(Path(seg_dir) / f'features_{source}_ids.csv')['id'].astype(str)
    position = pd.Series(np.arange(len(lookup)), index=lookup.to_numpy())
    rows = position.reindex(np.asarray(ids).astype(str)).to_numpy()
    for name in sets.split('+'):
        values = np.load(Path(seg_dir) / f'features_{name}_{source}.npy').astype(float)
        block = np.full((len(ids), values.shape[1]), np.nan)
        ok = ~np.isnan(rows)
        block[ok] = values[rows[ok].astype(int)]
        blocks.append(standardise(block))
    return np.hstack(blocks)


def pca(x, n):
    x = np.asarray(x, float) - np.asarray(x, float).mean(0)
    n = min(n, x.shape[1], max(1, x.shape[0] - 1))
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    return x @ vt[:n].T


def expression_profiles(spots, reference, broad_column, n_genes=None):
    """log1p CP10k spot expression and reference type means on the shared genes (Thor-like annotation inputs)."""
    from scipy import sparse

    genes = spots.var_names.intersection(reference.var_names)
    def lognorm(m):
        m = sparse.csr_matrix(m, dtype=np.float64)
        total = np.asarray(m.sum(1)).ravel()
        m = sparse.diags(1e4 / np.clip(total, 1e-12, None)) @ m
        return np.log1p(m.toarray())
    spot_x = lognorm(spots[:, genes].X)
    ref_x = lognorm(reference[:, genes].X)
    labels = reference.obs[broad_column].astype(str).to_numpy()
    types = sorted(np.unique(labels))
    means = np.vstack([ref_x[labels == t].mean(0) for t in types])
    return spot_x, means, types, list(genes)


def correlation_scores(x, means):
    xc = x - x.mean(1, keepdims=True)
    mc = means - means.mean(1, keepdims=True)
    xc /= np.clip(np.linalg.norm(xc, axis=1, keepdims=True), 1e-12, None)
    mc /= np.clip(np.linalg.norm(mc, axis=1, keepdims=True), 1e-12, None)
    return xc @ mc.T


def case_context(case, sim, bandwidth, graph_um):
    """Shared inputs of every placement arm on one case: nuclei, engine labels -> per-spot quotas, gap regions and
    their quotas, interpolated proportions, priors and the nucleus graph."""
    import anndata as ad
    from types import SimpleNamespace

    case = Path(case)
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    truth = pd.read_csv(Path(sim) / 'truth_cells.csv')
    spots = ad.read_h5ad(Path(sim) / 'spots.h5ad')
    revise = read_revise_labels(case / 'revise' / 'SVC.h5ad', vocabulary=truth['label'].astype(str).unique())
    inside = nuclei['in_spot'].to_numpy(copy=True)
    ids = nuclei['nucleus_id'].to_numpy()
    lost = ~pd.Index(ids[inside]).isin(revise.index)
    if lost.any():  # spots the engine filtered: their nuclei become gap nuclei, the spot leaves the grid
        rows = nuclei.index[np.flatnonzero(inside)[lost]]
        dropped = set(nuclei.loc[rows, 'spot'])
        nuclei.loc[rows, 'in_spot'] = False
        nuclei.loc[rows, 'spot'] = ''
        spots = spots[~spots.obs_names.isin(list(dropped))].copy()
        inside = nuclei['in_spot'].to_numpy(copy=True)
        print('engine dropped spots', len(dropped), 'nuclei', int(lost.sum()), flush=True)
    types = sorted(set(revise.unique()) | set(truth['label'].astype(str).unique()))
    xy = nuclei[['x', 'y']].to_numpy(float)
    spot_names = spots.obs_names.astype(str).to_numpy()
    spot_xy = np.asarray(spots.obsm['spatial'], float)

    in_groups = nuclei.loc[inside, 'spot'].astype(str).to_numpy()
    in_labels = revise.reindex(ids[inside]).to_numpy()
    quota_in = quota_from_labels(in_groups, in_labels, types)
    spot_props = (quota_in.reindex(spot_names).fillna(0).to_numpy(float))
    spot_props /= np.clip(spot_props.sum(1, keepdims=True), 1, None)
    props_cell = interpolate_proportions(xy, spot_xy, spot_props, bandwidth=bandwidth)
    gap = ~inside
    regions = gap_regions(xy[gap], spot_xy, spot_names)
    quota_gap = gap_quota(regions, props_cell[gap], types) if gap.any() else pd.DataFrame(columns=types)
    groups = np.empty(len(nuclei), dtype=object)
    groups[inside] = in_groups
    groups[gap] = regions
    quota = pd.concat([quota_in, quota_gap]).astype(np.int64)
    log_props = np.log(np.clip(props_cell, 1e-6, None))
    own = np.zeros_like(props_cell)
    own[inside] = spot_props[pd.Index(spot_names).get_indexer(in_groups)]
    prior = np.where(inside[:, None], own, props_cell)
    graph = knn_graph(xy, k=6, max_distance=graph_um)
    return SimpleNamespace(nuclei=nuclei, truth=truth, spots=spots, revise=revise, inside=inside, gap=gap, ids=ids,
                           types=types, xy=xy, spot_names=spot_names, spot_xy=spot_xy, in_groups=in_groups,
                           in_labels=in_labels, quota_in=quota_in, spot_props=spot_props, props_cell=props_cell,
                           groups=groups, quota=quota, log_props=log_props, prior=prior, graph=graph)


FREE_ARMS = ('revise', 'interp_argmax')
FREE_PREFIXES = ('thor_', 'hedest_argmax')


def write_arm(out, ctx, name, labels, note='', arms=None, exact=None):
    """Write arms/<name>.csv; quota arms must reproduce every group's quota exactly."""
    labels = np.asarray(labels, dtype=object)
    if exact is None:
        exact = name not in FREE_ARMS and not name.startswith(FREE_PREFIXES) and not name.endswith('_argmax')
    if exact:
        got = quota_from_labels(ctx.groups, labels, ctx.types).reindex(index=ctx.quota.index, fill_value=0)
        if not (got.to_numpy() == ctx.quota.reindex(columns=ctx.types).to_numpy()).all():
            raise AssertionError(f'{name}: quota not exact')
    pd.DataFrame({'nucleus_id': ctx.ids, 'label': labels, 'in_spot': ctx.inside}).to_csv(out / f'{name}.csv', index=False)
    if arms is not None:
        arms[name] = note
    print('arm', name, note, flush=True)


def cmd_arms(args):
    import anndata as ad

    case = Path(args.case)
    out = case / 'arms'
    out.mkdir(exist_ok=True)
    ctx = case_context(case, args.sim, args.bandwidth, args.graph_um)
    (nuclei, truth, spots, revise, inside, gap, ids, types, xy, spot_names, spot_xy, in_groups, in_labels, quota_in,
     spot_props, props_cell, groups, quota, log_props, prior, graph) = (
        ctx.nuclei, ctx.truth, ctx.spots, ctx.revise, ctx.inside, ctx.gap, ctx.ids, ctx.types, ctx.xy, ctx.spot_names,
        ctx.spot_xy, ctx.in_groups, ctx.in_labels, ctx.quota_in, ctx.spot_props, ctx.props_cell, ctx.groups,
        ctx.quota, ctx.log_props, ctx.prior, ctx.graph)
    arms = {}
    only = set(args.only) if getattr(args, 'only', None) else None

    def want(name):
        return only is None or name in only

    def emit(name, labels, note=''):
        write_arm(out, ctx, name, labels, note, arms)

    revise_labels = np.full(len(ids), '', dtype=object)
    revise_labels[inside] = in_labels
    if want('revise'):
        emit('revise', revise_labels, 'engine labels in spots, no gap cells')
    for s in range(args.random_seeds):
        if want(f'random_s{s}'):
            emit(f'random_s{s}', random_assign(groups, quota, types, seed=s))
    if want('interp_argmax'):
        emit('interp_argmax', np.where(inside, revise_labels, np.asarray(types, dtype=object)[props_cell.argmax(1)]))
    if want('field'):
        emit('field', lap_assign(groups, quota, log_props, types), 'route 2 unary only')
    for beta in args.betas:
        if want(f'potts_b{beta:g}'):
            emit(f'potts_b{beta:g}', potts_icm(groups, quota, log_props, graph, types, beta=beta), 'route 2')
    if args.truth_oracle:
        t = np.full(len(ids), '', dtype=object)
        ok = nuclei['truth_index'].to_numpy() >= 0
        t[ok] = truth['label'].astype(str).to_numpy()[nuclei['truth_index'].to_numpy()[ok]]
        emit('oracle', lap_assign(groups, quota, (t[:, None] == np.asarray(types)[None]).astype(float), types),
             'truth one-hot under the same quotas')

    tags_of = {fs: [fs] + ([f'{fs}_shuf'] if args.controls else []) for fs in args.feature_sets}
    thor_needed = any(want(f'{prefix}_{tag}') for tags in tags_of.values() for tag in tags
                      for prefix in ('thor', 'thor_quota'))
    if thor_needed:
        # Thor-like diffusion needs expression only (+ features in the graph when given).
        reference = ad.read_h5ad(args.reference)
        spot_x, ref_means, ref_types, _ = expression_profiles(spots, reference, args.broad_column)
        ref_types = list(canonical_labels(ref_types, types))
        ref_means = np.vstack([ref_means[ref_types.index(t)] if t in ref_types else np.zeros(ref_means.shape[1])
                               for t in types])
        w = np.exp(-((xy[:, None, :] - spot_xy[None]) ** 2).sum(-1) / (2 * args.bandwidth ** 2)) if len(xy) * len(spot_xy) < 4e8 else None
        if w is None:
            raise MemoryError('case too large for the dense spot-weight matrix; tile it')
        w[inside] = 0
        w[np.flatnonzero(inside), pd.Index(spot_names).get_indexer(in_groups)] = 1.0
        x0 = (w / np.clip(w.sum(1, keepdims=True), 1e-12, None)) @ spot_x
    feature_prefixes = ('mhast', 'hedest', 'hedest_argmax', 'stie', 'combo', 'thor', 'thor_quota')

    feature_source = 'truth' if args.condition == 'oracle' else 'seg'
    for fs in args.feature_sets:
        if not any(want(f'{prefix}_{tag}') for tag in tags_of[fs] for prefix in feature_prefixes):
            continue
        try:
            f = load_features(args.seg, feature_source, ids, fs)
        except FileNotFoundError as exc:
            print('skip feature set', fs, exc, flush=True)
            continue
        rng = np.random.default_rng(0)
        for tag, feats in ((fs, f), (f'{fs}_shuf', rng.permutation(f))):
            if tag.endswith('_shuf') and not args.controls:
                continue
            if want(f'mhast_{tag}'):
                emit(f'mhast_{tag}', constrained_kmeans(groups, quota, feats, types, restarts=args.restarts), 'route 3a')
            if any(want(f'{prefix}_{tag}') for prefix in ('hedest', 'hedest_argmax', 'combo')):
                bag = pd.Index(spot_names).get_indexer(in_groups)
                predict = bag_mlp(feats[inside], bag, spot_props, hidden=args.hidden, epochs=args.epochs, lr=args.lr)
                probs = ppsa(predict(feats), prior, spot_props[np.unique(bag)].mean(0))
                log_probs = np.log(np.clip(probs, 1e-12, None))
                if want(f'hedest_{tag}'):
                    emit(f'hedest_{tag}', lap_assign(groups, quota, log_probs, types), 'route 3b PPSA + LAP')
                if want(f'hedest_argmax_{tag}'):
                    hedest_free = lap_assign(groups, quota, log_probs, types)
                    hedest_free[gap] = np.asarray(types, dtype=object)[probs[gap].argmax(1)]
                    emit(f'hedest_argmax_{tag}', hedest_free, 'route 3b, gap = PPSA argmax (no gap quota)')
                if want(f'combo_{tag}'):
                    emit(f'combo_{tag}', potts_icm(groups, quota, log_probs, graph, types, beta=args.combo_beta,
                                                     init=lap_assign(groups, quota, log_probs, types)), 'route 3b + 2')
            if want(f'stie_{tag}'):
                emit(f'stie_{tag}', lap_assign(groups, quota, gaussian_em(pca(feats, 16), prior), types), 'route 4a')
            if want(f'thor_{tag}') or want(f'thor_quota_{tag}'):
                joint = np.hstack([xy / args.thor_pos_um, pca(feats, 16) / np.sqrt(16)])
                diffused = markov_diffusion(knn_graph(joint, k=8, max_distance=np.inf), x0, alpha=0.5, steps=10)
                scores = correlation_scores(diffused, ref_means)
                if want(f'thor_{tag}'):
                    emit(f'thor_{tag}', np.asarray(types, dtype=object)[scores.argmax(1)], 'route 4b, no quota')
                if want(f'thor_quota_{tag}'):
                    emit(f'thor_quota_{tag}', lap_assign(groups, quota, scores, types), 'route 4b + LAP')
    write_json(out / 'arms.json', dict(arms=arms, types=types, n_nuclei=int(len(ids)), n_in_spot=int(inside.sum()),
                                      n_gap=int(gap.sum()), bandwidth=args.bandwidth, betas=args.betas,
                                      quota_in_total=int(quota_in.to_numpy().sum())))


# --------------------------------------------------------------------------------------------------------------------
# Training-free gap typing (no fitted model): the in-spot nuclei, whose labels the spot quota already fixed, are the
# labelled set; a gap nucleus gets type scores from its features against them plus the interpolated local prior.


def centroid_loglik(features, labelled, labels, types):
    """Gaussian class-conditional log-likelihood with per-type means and one pooled diagonal within-type variance,
    both closed-form from the labelled nuclei (nearest-centroid / diagonal LDA). Types absent from the labelled set
    get the global mean (no evidence either way)."""
    x = np.asarray(features, float)
    xl = np.asarray(labelled, float)
    labels = np.asarray(labels).astype(str)
    mean = xl.mean(0)
    mu = np.vstack([xl[labels == t].mean(0) if (labels == t).any() else mean for t in types])
    resid = xl - mu[pd.Index(list(types)).get_indexer(labels)]
    var = np.clip(resid.var(0), 1e-6, None)
    return -0.5 * (((x[:, None, :] - mu[None]) ** 2) / var[None, None, :]).sum(-1)


def knn_vote_logratio(features, labelled, labels, types, k=15, alpha=1.0):
    """log p(type | features) / p(type) from a k-nearest-neighbour vote among the labelled nuclei (Laplace alpha);
    dividing by the labelled-set composition makes it combine with a local prior like PPSA."""
    from scipy.spatial import cKDTree

    labels = np.asarray(labels).astype(str)
    code = pd.Index(list(types)).get_indexer(labels)
    k = int(min(k, len(labels)))
    _, index = cKDTree(np.asarray(labelled, float)).query(np.asarray(features, float), k=k)
    index = index.reshape(len(features), k)
    votes = np.zeros((len(features), len(types)))
    np.add.at(votes, (np.repeat(np.arange(len(features)), k), code[index].ravel()), 1.0)
    post = (votes + alpha) / (k + alpha * len(types))
    base = (np.bincount(code, minlength=len(types)) + alpha) / (len(labels) + alpha * len(types))
    return np.log(post) - np.log(base)[None]


def sample_labels(props, types, seed):
    """Spotiphy-style: each nucleus' label drawn from its own (interpolated) proportions."""
    rng = np.random.default_rng(seed)
    p = np.asarray(props, float)
    cdf = np.cumsum(p / np.clip(p.sum(1, keepdims=True), 1e-12, None), axis=1)
    pick = (rng.random((len(p), 1)) > cdf).sum(1)
    return np.asarray(list(types), dtype=object)[np.minimum(pick, len(types) - 1)]


def gap_potts(ctx, in_labels_all, unary_gap, beta, sweeps=10):
    """Quota-constrained Potts ICM over the whole nucleus graph with the in-spot labels held fixed (their unary is a
    dominant one-hot), so gap nuclei are smoothed towards both gap and in-spot neighbours."""
    types = np.asarray(ctx.types, dtype=object)
    unary = np.zeros((len(ctx.ids), len(types)))
    unary[ctx.inside] = 1e6 * (np.asarray(in_labels_all)[ctx.inside][:, None] == types[None])
    unary[ctx.gap] = unary_gap
    init = np.asarray(in_labels_all, dtype=object).copy()
    init[ctx.gap] = lap_assign(ctx.groups[ctx.gap], ctx.quota, unary_gap, ctx.types)
    return potts_icm(ctx.groups, ctx.quota, unary, ctx.graph, ctx.types, beta=beta, sweeps=sweeps, init=init)


def check_in_spot_quota(ctx, labels, name):
    got = quota_from_labels(ctx.groups[ctx.inside], np.asarray(labels)[ctx.inside], ctx.types)
    want = ctx.quota_in.reindex(index=got.index, columns=ctx.types)
    if not (got.to_numpy() == want.to_numpy()).all():
        raise AssertionError(f'{name}: in-spot labels do not reproduce the spot quota')


def cmd_gap_arms(args):
    """Training-free gap typing arms on top of an existing in-spot arm (--in-arm, its in-spot labels kept):
    gap_sample_s<seed> (Spotiphy: sampled from the interpolated proportions), gap_centroid[_quota|_potts_b]_<fs>
    (diagonal-LDA likelihood vs the in-spot labelled nuclei x local prior; free argmax / gap-region quota LAP /
    + Potts), gap_knn[_quota]_<fs> (kNN label transfer, PPSA-combined with the local prior)."""
    case = Path(args.case)
    out = case / 'arms'
    ctx = case_context(case, args.sim, args.bandwidth, args.graph_um)
    in_arm = pd.read_csv(out / f'{args.in_arm}.csv', dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
    in_arm = in_arm.set_index('nucleus_id')['label'].reindex(ctx.ids)
    if in_arm.isna().any():
        raise ValueError(f'{args.in_arm}: {int(in_arm.isna().sum())} nuclei missing')
    base = np.asarray(canonical_labels(in_arm.to_numpy(), ctx.types), dtype=object)
    base[ctx.gap] = ''
    check_in_spot_quota(ctx, base, args.in_arm)
    meta_path = out / 'arms.json'
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else dict(arms={}, types=ctx.types)
    arms = meta.setdefault('arms', {})
    types = np.asarray(ctx.types, dtype=object)
    gap = ctx.gap
    log_prior = ctx.log_props[gap]
    only = set(args.only) if args.only else None

    def emit(name, gap_labels, note, exact):
        if only is not None and name not in only:
            return
        labels = base.copy()
        labels[gap] = gap_labels
        check_in_spot_quota(ctx, labels, name)
        if exact:
            got = quota_from_labels(ctx.groups[gap], labels[gap], ctx.types)
            want = ctx.quota.reindex(index=got.index, columns=ctx.types)
            if not (got.to_numpy() == want.to_numpy()).all():
                raise AssertionError(f'{name}: gap quota not exact')
        write_arm(out, ctx, name, labels, f'{note}; in-spot = {args.in_arm}', arms, exact=False)

    for s in range(args.sample_seeds):
        emit(f'gap_sample_s{s}', sample_labels(ctx.props_cell[gap], ctx.types, seed=s),
             'Spotiphy-style sampled from interpolated proportions', False)
    emit('gap_prior_quota', lap_assign(ctx.groups[gap], ctx.quota, log_prior + 1e-9 * np.random.default_rng(0)
                                       .random(log_prior.shape), ctx.types), 'interpolated prior only, quota LAP', True)
    feature_source = 'truth' if args.condition == 'oracle' else 'seg'
    labelled = ctx.inside
    for fs in args.feature_sets:
        try:
            f = load_features(args.seg, feature_source, ctx.ids, fs)
        except FileNotFoundError as exc:
            print('skip feature set', fs, exc, flush=True)
            continue
        z = pca(f, args.pca) if args.pca else f
        loglik = centroid_loglik(z[gap], z[labelled], base[labelled], ctx.types)
        centroid = loglik + log_prior
        emit(f'gap_centroid_{fs}', types[centroid.argmax(1)], 'in-spot centroids x local prior, free argmax', False)
        emit(f'gap_centroid_quota_{fs}', lap_assign(ctx.groups[gap], ctx.quota, centroid, ctx.types),
             'in-spot centroids x local prior, gap-region quota LAP', True)
        for beta in args.betas:
            name = f'gap_centroid_potts_b{beta:g}_{fs}'
            if only is None or name in only:
                labels = gap_potts(ctx, base, centroid, beta)
                emit(name, labels[gap], f'centroid quota + Potts beta {beta:g}', True)
        knn = knn_vote_logratio(z[gap], z[labelled], base[labelled], ctx.types, k=args.k) + log_prior
        emit(f'gap_knn_{fs}', types[knn.argmax(1)], f'kNN (k={args.k}) label transfer x local prior, free argmax', False)
        emit(f'gap_knn_quota_{fs}', lap_assign(ctx.groups[gap], ctx.quota, knn, ctx.types),
             f'kNN (k={args.k}) label transfer x local prior, gap-region quota LAP', True)
    write_json(meta_path, meta)


# --------------------------------------------------------------------------------------------------------------------
# Masked-spot confirm on real slices: hide measured spots, type their nuclei as gap nuclei, compare with what the
# spot measured (its own engine composition and its counts). No truth cells needed, no model trained.


def cmd_mask_spots(args):
    """Copy a case with a seeded --fraction of its spots hidden: the hidden spots leave spots.h5ad and the engine SVC,
    their nuclei become gap nuclei (in_spot False, spot ''), and in-spot arms listed in --arms keep their labels
    elsewhere. Writes <out>/sim (spots.h5ad, truth_cells.csv copied) and <out>/case, plus mask.json."""
    import anndata as ad
    import shutil

    case, sim, out = Path(args.case), Path(args.sim), Path(args.out)
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    spots = ad.read_h5ad(sim / 'spots.h5ad')
    held = sorted(set(nuclei.loc[nuclei['in_spot'], 'spot']) & set(spots.obs_names.astype(str)))
    rng = np.random.default_rng(args.seed)
    hidden = sorted(rng.choice(held, size=int(round(args.fraction * len(held))), replace=False).tolist())
    hide = set(hidden)
    (out / 'sim').mkdir(parents=True, exist_ok=True)
    (out / 'case' / 'revise').mkdir(parents=True, exist_ok=True)
    (out / 'case' / 'arms').mkdir(parents=True, exist_ok=True)
    spots[~spots.obs_names.isin(hidden)].copy().write_h5ad(out / 'sim' / 'spots.h5ad')
    shutil.copy(sim / 'truth_cells.csv', out / 'sim' / 'truth_cells.csv')
    rows = nuclei['spot'].isin(hide) & nuclei['in_spot']
    masked = nuclei.copy()
    masked['hidden_spot'] = np.where(rows, masked['spot'], '')
    masked.loc[rows, 'in_spot'] = False
    masked.loc[rows, 'spot'] = ''
    masked.to_csv(out / 'case' / 'nuclei_all.csv', index=False)
    svc = ad.read_h5ad(case / 'revise' / 'SVC.h5ad')
    ids = svc.obs['cell_id'].astype(str) if 'cell_id' in svc.obs else svc.obs_names.astype(str)
    lost = set(nuclei.loc[rows, 'nucleus_id'])
    svc[~pd.Index(ids).isin(lost)].copy().write_h5ad(out / 'case' / 'revise' / 'SVC.h5ad')
    for arm in args.arms:
        table = pd.read_csv(case / 'arms' / f'{arm}.csv', dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
        gone = table['nucleus_id'].isin(lost)
        table.loc[gone, 'in_spot'] = False
        table.loc[gone, 'label'] = ''
        table.to_csv(out / 'case' / 'arms' / f'{arm}.csv', index=False)
    for arm in args.keep_arms:  # an existing route: hidden nuclei keep its labels as gap predictions
        table = pd.read_csv(case / 'arms' / f'{arm}.csv', dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
        table.loc[table['nucleus_id'].isin(lost), 'in_spot'] = False
        table.to_csv(out / 'case' / 'arms' / f'{arm}.csv', index=False)
    record = dict(case=str(case), sim=str(sim), seed=args.seed, fraction=args.fraction, n_spots_with_nuclei=len(held),
                  hidden_spots=hidden, n_hidden_nuclei=int(rows.sum()), arms=list(args.arms),
                  keep_arms=list(args.keep_arms))
    write_json(out / 'mask.json', record)
    print('masked', len(hidden), 'of', len(held), 'spots,', int(rows.sum()), 'nuclei', flush=True)


def cmd_mask_score(args):
    """Per hidden spot and arm: Jensen-Shannon distance between the arm's labels of the spot's nuclei and the spot's
    own engine composition (full case SVC labels), and Pearson r (genes) between the summed predicted expression of
    its nuclei (gap expression --gap-expression from the masked SVC) and the spot's measured counts, both CP10k log1p.
    Raw-nearest = the nearest unmasked spot's counts. Mean over hidden spots per arm."""
    import anndata as ad
    from scipy import sparse
    from scipy.spatial import cKDTree
    from scipy.spatial.distance import jensenshannon

    masked = Path(args.masked)
    record = json.loads((masked / 'mask.json').read_text())
    full_case, full_sim = Path(record['case']), Path(record['sim'])
    nuclei = pd.read_csv(masked / 'case' / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str, 'hidden_spot': str},
                         keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    reference = ad.read_h5ad(args.reference, backed='r')
    ref_labels = reference.obs[args.broad_column].astype(str).to_numpy()
    types = sorted(set(canonical_labels(ref_labels, ref_labels)))
    full = read_revise_labels(full_case / 'revise' / 'SVC.h5ad', vocabulary=types)
    hidden = nuclei[nuclei['hidden_spot'] != '']
    own = pd.crosstab(hidden['hidden_spot'], full.reindex(hidden['nucleus_id']).to_numpy()).reindex(columns=types,
                                                                                                    fill_value=0)
    spots_full = ad.read_h5ad(full_sim / 'spots.h5ad')
    spots_kept = ad.read_h5ad(masked / 'sim' / 'spots.h5ad')
    svc = ad.read_h5ad(masked / 'case' / 'revise' / 'SVC.h5ad')
    genes = list(svc.var_names.intersection(spots_full.var_names))
    dense = lambda m: m.toarray() if sparse.issparse(m) else np.asarray(m)
    svc_x = dense(svc[:, genes].X).astype(float)
    svc_ids = svc.obs['cell_id'].astype(str).to_numpy() if 'cell_id' in svc.obs else svc.obs_names.astype(str).to_numpy()
    label_col = next(c for c in LABEL_CANDIDATES if c in svc.obs.columns)
    spot_of = nuclei.set_index('nucleus_id')['spot']
    lookup, profiles = type_profiles(svc_x, spot_of.reindex(svc_ids).to_numpy(),
                                     canonical_labels(svc.obs[label_col].astype(str).to_numpy(), types))
    ref_x = reference.to_memory()[:, genes].X if reference.isbacked else reference[:, genes].X
    ref_x = dense(ref_x).astype(float)
    ref_x = ref_x / np.clip(ref_x.sum(1, keepdims=True), 1e-12, None) * 1e4
    canon = canonical_labels(ref_labels, types)
    fallback = np.vstack([ref_x[canon == t].mean(0) for t in types])
    kept_names = spots_kept.obs_names.astype(str).to_numpy()
    kept_xy = np.asarray(spots_kept.obsm['spatial'], float)
    measured = pd.DataFrame(dense(spots_full[:, genes].X).astype(float), index=spots_full.obs_names.astype(str))
    full_xy = pd.DataFrame(np.asarray(spots_full.obsm['spatial'], float), index=spots_full.obs_names.astype(str))

    def logcp(v):
        v = np.clip(np.asarray(v, float), 0, None)
        return np.log1p(v / max(v.sum(), 1e-12) * 1e4)

    def pcc(a, b):
        a, b = logcp(a), logcp(b)
        return float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else np.nan

    spot_ids = own.index.to_numpy()
    nearest = kept_names[cKDTree(kept_xy).query(full_xy.loc[spot_ids].to_numpy())[1]]
    rows = [dict(arm='raw_nearest', mode='', spot=s, JSD=np.nan, PCC=pcc(measured.loc[n], measured.loc[s]))
            for s, n in zip(spot_ids, nearest)]
    arms = args.arms or sorted(p.stem for p in (masked / 'case' / 'arms').glob('*.csv'))
    for arm in arms:
        table = pd.read_csv(masked / 'case' / 'arms' / f'{arm}.csv', dtype={'nucleus_id': str, 'label': str},
                            keep_default_na=False)
        lab = pd.Series(canonical_labels(table['label'].to_numpy(), types), index=table['nucleus_id'].to_numpy())
        sub = hidden.assign(label=lab.reindex(hidden['nucleus_id']).fillna('').to_numpy())
        if (sub['label'] == '').all():
            continue
        comp = pd.crosstab(sub['hidden_spot'], sub['label']).reindex(index=spot_ids, columns=types, fill_value=0)
        for mode in args.gap_expression:
            pred, _ = predict_expression(sub[['x', 'y']].to_numpy(float), sub['label'].to_numpy(),
                                         np.zeros(len(sub), bool), np.full(len(sub), '', dtype=object), kept_xy,
                                         kept_names, lookup, profiles, fallback, types, mode=mode)
            summed = pd.DataFrame(pred, index=sub['hidden_spot'].to_numpy()).groupby(level=0).sum()
            for s in spot_ids:
                a, b = comp.loc[s].to_numpy(float), own.loc[s].to_numpy(float)
                rows.append(dict(arm=arm, mode=mode, spot=s,
                                 JSD=float(jensenshannon(a, b)) if a.sum() and b.sum() else np.nan,
                                 PCC=pcc(summed.loc[s], measured.loc[s]) if s in summed.index else np.nan))
    long = pd.DataFrame(rows)
    long.insert(0, 'case', args.case_name)
    long.to_csv(masked / 'mask_scores_long.csv', index=False)
    summary = long.groupby(['case', 'arm', 'mode'], dropna=False)[['JSD', 'PCC']].mean().reset_index()
    summary['n_spots'] = len(spot_ids)
    summary.to_csv(masked / 'mask_scores.csv', index=False)
    with pd.option_context('display.width', 200, 'display.max_rows', 200):
        print(summary.round(4).to_string(index=False), flush=True)


def cmd_score(args):
    """Truth-referenced scores of every arm of one case. Labels are compared on nuclei matched to a truth cell;
    spatial structure uses all labelled nuclei at their own positions against all truth cells."""
    case = Path(args.case)
    truth = pd.read_csv(Path(args.sim) / 'truth_cells.csv')
    truth_labels = truth['label'].astype(str).to_numpy()
    truth_xy = truth[['x', 'y']].to_numpy(float)
    meta = json.loads((case / 'arms' / 'arms.json').read_text()) if (case / 'arms' / 'arms.json').exists() else {}
    types = [t for t in dict.fromkeys(canonical_labels(meta.get('types') or sorted(set(truth_labels)),
                                                         np.unique(truth_labels))) if t != UNSCORED]
    freq = pd.Series(truth_labels).value_counts(normalize=True)
    rare = [t for t in types if freq.get(t, 0) < args.rare_fraction]
    truth_entropy = local_entropy(truth_xy, truth_labels, radius=args.radius)
    rows = []
    if args.condition == 'current':
        rows.append(score_current(case, truth, types, rare, args, truth_entropy))
    else:
        import anndata as ad

        nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
        for path in sorted((case / 'arms').glob('*.csv')):
            arm = pd.read_csv(path, dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
            merged = nuclei[['nucleus_id', 'x', 'y', 'truth_index']].merge(arm, on='nucleus_id', how='inner')
            merged['in_spot'] = merged['in_spot'].astype(str).str.lower() == 'true'
            rows.append(score_arm(path.stem, merged, truth, types, rare, args, truth_entropy))
            if path.stem == 'revise':
                spots_meta = ad.read_h5ad(Path(args.sim) / 'spots.h5ad', backed='r')
                spot_names = spots_meta.obs_names.astype(str).to_numpy()
                spot_xy = np.asarray(spots_meta.obsm['spatial'], float)
                spots_meta.file.close()
                with_spot = merged.merge(nuclei[['nucleus_id', 'spot']], on='nucleus_id')
                rows.append(score_arm('revise_disc', disc_positions(with_spot, spot_names, spot_xy, truth_xy),
                                      truth, types, rare, args, truth_entropy))
    table = pd.DataFrame(rows)
    table.insert(0, 'condition', args.condition)
    table.insert(0, 'case', args.case_name)
    table.to_csv(case / 'scores.csv', index=False)
    print(table.to_string(), flush=True)


def score_arm(arm, merged, truth, types, rare, args, truth_entropy):
    truth_labels = truth['label'].astype(str).to_numpy()
    merged = merged.copy()
    merged['label'] = canonical_labels(merged['label'].astype(str).to_numpy(), np.unique(truth_labels))
    labelled = merged[merged['label'] != '']
    matched = labelled[labelled['truth_index'] >= 0]
    matched = matched[truth_labels[matched['truth_index'].to_numpy(int)] != UNSCORED]
    row = {'arm': arm, 'n_labelled': int(len(labelled)),
           'cell_recall': float(matched['truth_index'].nunique() / len(truth)),
           'gap_cell_recall': float(matched.loc[~matched['in_spot'], 'truth_index'].nunique()
                                    / max(1, int((~truth['in_spot'].astype(bool)).sum())))}
    for part, sel in (('in', matched['in_spot']), ('gap', ~matched['in_spot'])):
        sub = matched[sel]
        t = truth_labels[sub['truth_index'].to_numpy(int)]
        s = label_scores(t, sub['label'].to_numpy(), types, rare)
        row.update({f'{part}_n': s['n'], f'{part}_acc': s['accuracy'], f'{part}_macro_f1': s['macro_f1'],
                    f'{part}_rare_recall': s['rare_recall']})
        for typ, value in s['recall'].items():
            row[f'{part}_recall::{typ}'] = value
        row[f'{part}_balanced_acc'] = float(np.mean(list(s['recall'].values()))) if s['recall'] else np.nan
        if part == 'gap' and len(sub):
            pred_frac = pd.Series(sub['label'].to_numpy()).value_counts(normalize=True).reindex(types, fill_value=0)
            true_frac = pd.Series(t).value_counts(normalize=True).reindex(types, fill_value=0)
            row['gap_composition_l1'] = float((pred_frac - true_frac).abs().sum())
            for typ in types:
                row[f'gap_frac::{typ}'] = float(pred_frac[typ])
                row[f'gap_truth_frac::{typ}'] = float(true_frac[typ])
    xy = labelled[['x', 'y']].to_numpy(float)
    lab = labelled['label'].to_numpy()
    truth_xy = truth[['x', 'y']].to_numpy(float)
    row['nhood_r'] = neighbourhood_agreement(truth_xy, truth_labels, xy, lab, types, radius=args.radius)
    row['local_entropy_gap'] = abs(local_entropy(xy, lab, radius=args.radius) - truth_entropy)
    row['window_jsd'], row['windows_empty'] = window_jsd(truth_xy, truth_labels, xy, lab, types, window=args.window)
    counts = pd.Series(lab).value_counts(normalize=True).reindex(types, fill_value=0)
    tfreq = pd.Series(truth_labels).value_counts(normalize=True).reindex(types, fill_value=0)
    row['composition_l1'] = float((counts - tfreq).abs().sum())
    return row


def disc_positions(merged, spot_names, spot_xy, truth_xy, seed=42):
    """Today's Tier 1 delivery on these cells: same labels, each cell moved to a uniform random point in the 55 um
    disc of its spot (tier1_full_slice.positions, seed 42); truth matching redone by position."""
    out = merged[(merged['label'] != '') & merged['in_spot']].copy()
    centre = spot_xy[pd.Index(spot_names).get_indexer(out['spot'].astype(str))]
    rng = np.random.default_rng(seed)
    r = (SPOT_DIAMETER_UM / 2) * np.sqrt(rng.random(len(out)))
    theta = 2 * np.pi * rng.random(len(out))
    xy = centre + np.column_stack((r * np.cos(theta), r * np.sin(theta)))
    out['x'], out['y'] = xy[:, 0], xy[:, 1]
    out['truth_index'] = match_nuclei(xy, truth_xy)
    return out

def score_current(case, truth, types, rare, args, truth_entropy):
    """Today's route: engine cyto_linear virtual cells at uniform random points in the 55 um disc (seed 42, the
    Tier 1 positions sidecar); no gap cells. Matching to truth by position within 8 um, like any other arm."""
    import anndata as ad

    svc = ad.read_h5ad(case / 'revise' / 'SVC.h5ad', backed='r')
    try:
        col = next(c for c in LABEL_CANDIDATES if c in svc.obs.columns)
        labels = canonical_labels(svc.obs[col].astype(str).to_numpy(), truth['label'].astype(str).unique())
        spot_xy = np.asarray(svc.obsm['spatial'], float)[:, :2]
    finally:
        svc.file.close()
    rng = np.random.default_rng(42)
    r = (SPOT_DIAMETER_UM / 2) * np.sqrt(rng.random(len(spot_xy)))
    theta = 2 * np.pi * rng.random(len(spot_xy))
    xy = spot_xy + np.column_stack((r * np.cos(theta), r * np.sin(theta)))
    match = match_nuclei(xy, truth[['x', 'y']].to_numpy(float))
    merged = pd.DataFrame({'x': xy[:, 0], 'y': xy[:, 1], 'truth_index': match, 'label': labels, 'in_spot': True})
    row = score_arm('current', merged, truth, types, rare, args, truth_entropy)
    row['n_virtual_cells'] = int(len(labels))
    row['n_truth_in_spot'] = int(truth['in_spot'].astype(bool).sum())
    return row


def cmd_export_bag(args):
    """Inputs for an official bag-level tool (HEDeST) from one harness case, so it sees exactly the harness nuclei,
    features and spot proportions: features.npy + ids.csv, proportions.csv, spot_dict.json, a HoVer-Net-style
    seg.json (centroids in um) and spots.h5ad (obsm['spatial'] in um, scalefactors for mpp = 1)."""
    import anndata as ad

    ctx = case_context(args.case, args.sim, args.bandwidth, args.graph_um)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    source = 'truth' if args.condition == 'oracle' else 'seg'
    feats = load_features(args.seg, source, ctx.ids, args.feature_set)
    np.save(out / 'features.npy', feats.astype(np.float32))
    pd.Series(ctx.ids, name='id').to_csv(out / 'ids.csv', index=False)
    pd.DataFrame(ctx.spot_props, index=ctx.spot_names, columns=ctx.types).to_csv(out / 'proportions.csv')
    members = pd.Series(ctx.ids[ctx.inside]).groupby(ctx.in_groups).apply(list).to_dict()
    write_json(out / 'spot_dict.json', {str(k): [str(i) for i in v] for k, v in members.items()})
    half = 2.0
    nuc = {str(i): {'centroid': [float(x), float(y)],
                    'contour': [[x - half, y - half], [x + half, y - half], [x + half, y + half], [x - half, y + half]]}
           for i, (x, y) in zip(ctx.ids, ctx.xy.tolist())}
    write_json(out / 'seg.json', {'nuc': nuc})
    spots = ad.AnnData(np.zeros((len(ctx.spot_names), 1), np.float32),
                       obs=pd.DataFrame(index=pd.Index(ctx.spot_names.astype(str))))
    spots.obsm['spatial'] = ctx.spot_xy.astype(np.float64)
    spots.uns['spatial'] = {'sim': {'scalefactors': {'spot_diameter_fullres': SPOT_DIAMETER_UM,
                                                     'tissue_hires_scalef': 1.0}}}
    spots.write_h5ad(out / 'spots.h5ad')
    record = dict(case=str(args.case), condition=args.condition, feature_set=args.feature_set, n_nuclei=int(len(ctx.ids)),
                  n_in_spot=int(ctx.inside.sum()), n_spots=int(len(ctx.spot_names)), n_features=int(feats.shape[1]),
                  types=ctx.types)
    write_json(out / 'export.json', record)
    print(json.dumps(record), flush=True)


def cmd_arm_from_probs(args):
    """Arms from an external per-nucleus probability table (nucleus_id x type): <name> = the harness quota LAP on log
    probabilities, <name>_argmax = free argmax (the tool's own call)."""
    case = Path(args.case)
    ctx = case_context(case, args.sim, args.bandwidth, args.graph_um)
    probs = pd.read_csv(args.probs, index_col=0)
    probs.index = probs.index.astype(str)
    probs.columns = canonical_labels(probs.columns.astype(str), ctx.types)
    probs = probs.T.groupby(level=0).sum().T  # spellings of one type merge
    missing = pd.Index(ctx.ids).difference(probs.index)
    if len(missing):
        raise ValueError(f'{len(missing)} nuclei have no probabilities, e.g. {list(missing[:3])}')
    p = probs.reindex(index=ctx.ids, columns=ctx.types).fillna(0.0).to_numpy(float)
    out = case / 'arms'
    out.mkdir(exist_ok=True)
    meta_path = out / 'arms.json'
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else dict(arms={}, types=ctx.types)
    arms = meta.setdefault('arms', {})
    types = np.asarray(ctx.types, dtype=object)
    write_arm(out, ctx, args.name, lap_assign(ctx.groups, ctx.quota, np.log(np.clip(p, 1e-12, None)), ctx.types),
              f'{args.note} + harness quota LAP', arms)
    write_arm(out, ctx, f'{args.name}_argmax', types[p.argmax(1)], f'{args.note}, own argmax', arms, exact=False)
    write_json(meta_path, meta)


def cmd_import_arm(args):
    """Copy an official tool's ready arm table (nucleus_id, label, in_spot; '' = untyped) into <case>/arms and
    register it in arms.json; every case nucleus must be present."""
    case = Path(args.case)
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str}, keep_default_na=False)
    arm = pd.read_csv(args.arm_csv, dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
    if set(arm['nucleus_id']) != set(nuclei['nucleus_id']):
        raise ValueError(f'{args.arm_csv}: nucleus ids differ from {case}/nuclei_all.csv')
    out = case / 'arms'
    out.mkdir(exist_ok=True)
    arm[['nucleus_id', 'label', 'in_spot']].to_csv(out / f'{args.name}.csv', index=False)
    meta_path = out / 'arms.json'
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {'arms': {}}
    meta.setdefault('arms', {})[args.name] = args.note
    write_json(meta_path, meta)
    print('arm', args.name, int((arm['label'] != '').sum()), 'typed', flush=True)


def cmd_import_external(args):
    """Turn an official tool's typed nuclei (nucleus_id, x, y [um], in_spot, spot, label; '' = untyped) into a case
    directory that `score` reads like a harness arm: nuclei_all.csv (matched to truth within 8 um) + arms/<name>.csv."""
    typed = pd.read_csv(args.typed, dtype={'nucleus_id': str, 'spot': str, 'label': str}, keep_default_na=False)
    typed['in_spot'] = typed['in_spot'].astype(str).str.lower() == 'true'
    truth = pd.read_csv(Path(args.sim) / 'truth_cells.csv')
    case = Path(args.out)
    (case / 'arms').mkdir(parents=True, exist_ok=True)
    typed['truth_index'] = match_nuclei(typed[['x', 'y']].to_numpy(float), truth[['x', 'y']].to_numpy(float))
    typed['synthetic'] = False
    typed[['nucleus_id', 'x', 'y', 'truth_index', 'spot', 'in_spot', 'synthetic']].to_csv(case / 'nuclei_all.csv', index=False)
    typed[['nucleus_id', 'label', 'in_spot']].to_csv(case / 'arms' / f'{args.name}.csv', index=False)
    types = sorted(set(truth['label'].astype(str)) | set(typed.loc[typed['label'] != '', 'label']))
    write_json(case / 'arms' / 'arms.json', dict(arms={args.name: 'official tool'}, types=types,
                                                n_nuclei=int(len(typed)), n_in_spot=int(typed['in_spot'].sum()),
                                                n_gap=int((~typed['in_spot']).sum()),
                                                untyped=int((typed['label'] == '').sum()), source=str(args.typed)))
    print(args.name, len(typed), 'matched', int((typed['truth_index'] >= 0).sum()), flush=True)


def type_profiles(svc_x, cell_spots, cell_labels):
    """Mean SVC expression per (spot, type) over REVISE's in-spot cells -> dict (spot, type) -> row index, matrix."""
    frame = pd.DataFrame({'spot': np.asarray(cell_spots).astype(str), 'type': np.asarray(cell_labels).astype(str)})
    keys = frame.groupby(['spot', 'type'], sort=True).indices
    names = list(keys)
    matrix = np.vstack([np.asarray(svc_x[idx].mean(0)).ravel() for idx in keys.values()]) if names else np.zeros((0, svc_x.shape[1]))
    return {k: i for i, k in enumerate(names)}, matrix


GAP_EXPRESSION_MODES = ('weighted', 'nearest_donor', 'diffusion')


def predict_expression(xy, labels, in_spot, spots_of, spot_xy, spot_names, lookup, profiles, fallback, types,
                       bandwidth=50.0, max_distance=150.0, mode='weighted', graph_um=30.0, alpha=0.5, steps=10):
    """In-spot cell (s, k): REVISE profile of (s, k). Gap cell (or missing (s, k)), by mode:
    weighted = Gaussian-weighted (bandwidth) mean of the (s', k) profiles of spots within max_distance that hold type k;
    nearest_donor = the (s', k) profile of the nearest such spot (a measured profile, no averaging);
    diffusion = nearest_donor, then Thor-like anti-shrinking diffusion of the gap rows on the position graph of all
    cells (in-spot rows fixed). No spot holds k: the reference mean of k."""
    if mode not in GAP_EXPRESSION_MODES:
        raise ValueError(f'unknown gap expression mode {mode}')
    if mode == 'diffusion':
        out, fallback_used = predict_expression(xy, labels, in_spot, spots_of, spot_xy, spot_names, lookup, profiles,
                                                fallback, types, bandwidth, max_distance, mode='nearest_donor')
        gap = ~np.asarray(in_spot, bool)
        if gap.any():
            diffused = markov_diffusion(knn_graph(xy, k=6, max_distance=graph_um), out, alpha=alpha, steps=steps)
            out[gap] = diffused[gap]
        return out, fallback_used
    from scipy.spatial import cKDTree

    tree = cKDTree(spot_xy)
    out = np.zeros((len(xy), profiles.shape[1]))
    fallback_used = 0
    for i, (point, label) in enumerate(zip(xy, labels)):
        own = (spots_of[i], label)
        if in_spot[i] and own in lookup:
            out[i] = profiles[lookup[own]]
            continue
        js = tree.query_ball_point(point, r=max_distance)
        rows, weights = [], []
        for j in js:
            key = (spot_names[j], label)
            if key in lookup:
                rows.append(lookup[key])
                weights.append(np.exp(-((spot_xy[j] - point) ** 2).sum() / (2 * bandwidth ** 2)))
        if rows and mode == 'nearest_donor':
            out[i] = profiles[rows[int(np.argmax(weights))]]
        elif rows and sum(weights) > 0:
            out[i] = np.asarray(weights) @ profiles[rows] / sum(weights)
        else:
            out[i] = fallback[types.index(label)] if label in types else fallback.mean(0)
            fallback_used += 1
    return out, fallback_used


def arm_expressions(args):
    """Setup shared by `expression` and `cluster-truth`: returns (truth AnnData, genes, generator). The generator yields
    (arm, table, pred, fallback_used) for Raw-nearest (each cell = the raw counts of its nearest spot) and every
    --arms arm x --gap-expression mode, over the labelled nuclei matched to a truth cell."""
    import anndata as ad
    import scanpy as sc
    from scipy import sparse
    from scipy.spatial import cKDTree

    case = Path(args.case)
    sim = Path(args.sim)
    truth = ad.read_h5ad(args.truth)
    truth_table = pd.read_csv(sim / 'truth_cells.csv', dtype={'cell_id': str})
    if not (truth.obs_names.astype(str).to_numpy() == truth_table['cell_id'].to_numpy()).all():
        raise ValueError('truth h5ad and truth_cells.csv rows differ')
    spots = ad.read_h5ad(sim / 'spots.h5ad')
    svc = ad.read_h5ad(case / 'revise' / 'SVC.h5ad')
    label_col = next(c for c in LABEL_CANDIDATES if c in svc.obs.columns)
    svc_ids = svc.obs['cell_id'].astype(str).to_numpy() if 'cell_id' in svc.obs else svc.obs_names.astype(str).to_numpy()
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    spot_of_nucleus = nuclei.set_index('nucleus_id')['spot']
    genes = list(truth.var_names.intersection(svc.var_names).intersection(spots.var_names))
    svc_x = svc[:, genes].X
    svc_x = svc_x.toarray() if sparse.issparse(svc_x) else np.asarray(svc_x)
    reference = ad.read_h5ad(args.reference)
    ref_vocab = reference.obs[args.broad_column].astype(str).unique()
    lookup, profiles = type_profiles(svc_x, spot_of_nucleus.reindex(svc_ids).to_numpy(),
                                     canonical_labels(svc.obs[label_col].astype(str).to_numpy(), ref_vocab))
    ref = reference[:, genes].copy()
    sc.pp.normalize_total(ref, target_sum=1e4)
    ref_labels = reference.obs[args.broad_column].astype(str).to_numpy()
    types = sorted(set(ref_labels))
    ref_x = ref.X.toarray() if sparse.issparse(ref.X) else np.asarray(ref.X)
    fallback = np.vstack([ref_x[ref_labels == t].mean(0) for t in types])
    spot_names = spots.obs_names.astype(str).to_numpy()
    spot_xy = np.asarray(spots.obsm['spatial'], float)
    spot_raw = spots[:, genes].X
    spot_raw = spot_raw.toarray() if sparse.issparse(spot_raw) else np.asarray(spot_raw)
    arms = args.arms or sorted(p.stem for p in (case / 'arms').glob('*.csv'))
    runs = [('raw_nearest', 'raw_nearest', 'weighted')]
    for arm in arms:
        for mode in args.gap_expression:
            runs.append((arm if mode == 'weighted' else f'{arm}@{mode}', arm, mode))

    def generate():
        for arm, label_arm, mode in runs:
            source = 'revise' if arm == 'raw_nearest' else label_arm
            table = pd.read_csv(case / 'arms' / f'{source}.csv', dtype={'nucleus_id': str, 'label': str},
                                keep_default_na=False)
            table = table.merge(nuclei[['nucleus_id', 'x', 'y', 'truth_index', 'spot']], on='nucleus_id')
            table['in_spot'] = table['in_spot'].astype(str).str.lower() == 'true'
            table['label'] = canonical_labels(table['label'].astype(str).to_numpy(), ref_vocab)
            if arm == 'raw_nearest':
                table['label'] = 'raw'
                table['in_spot'] = table['spot'] != ''
            table = table[(table['label'] != '') & (table['truth_index'] >= 0)].reset_index(drop=True)
            if table.empty:
                continue
            xy = table[['x', 'y']].to_numpy(float)
            if arm == 'raw_nearest':
                pred, fallback_used = spot_raw[cKDTree(spot_xy).query(xy)[1]], 0
            else:
                pred, fallback_used = predict_expression(xy, table['label'].to_numpy(), table['in_spot'].to_numpy(),
                                                         table['spot'].to_numpy(), spot_xy, spot_names, lookup,
                                                         profiles, fallback, types, mode=mode)
            yield arm, table, pred, fallback_used

    return truth, genes, generate()


def write_case_table(rows, args, name):
    out = pd.DataFrame(rows)
    out.insert(0, 'condition', args.condition)
    out.insert(0, 'case', args.case_name)
    target = Path(args.case) / name
    if args.arms and target.exists():  # a named subset replaces only its own rows
        kept = pd.read_csv(target)
        out = pd.concat([kept[~kept['arm'].isin(set(out['arm']))], out], ignore_index=True)
    out.to_csv(target, index=False)
    return out


def cmd_expression(args):
    """Expression of every arm's cells against the matched truth cells (benchmark compute_metric, normalize=True,
    adata_process=False; SSIM in truth order), in-spot and gap separately, plus Raw-nearest."""
    import logging
    import anndata as ad
    from revise.analysis.metrics import compute_metric

    truth, genes, runs = arm_expressions(args)
    logger = logging.getLogger('sst_bench_expression')
    rows = []
    for arm, table, pred, fallback_used in runs:
        for part, sel in (('in', table['in_spot'].to_numpy()), ('gap', ~table['in_spot'].to_numpy())):
            if sel.sum() < 20:
                continue
            idx = table['truth_index'].to_numpy(int)[sel]
            order = np.argsort(idx)
            gt = truth[idx[order], genes].copy()
            gt.obs_names_make_unique()
            pr = ad.AnnData(X=pred[sel][order], var=pd.DataFrame(index=genes))
            pr.obs_names = gt.obs_names
            metric = compute_metric(gt, pr, logger, adata_process=False, gene_list=None, normalize=True)
            row = {'arm': arm, 'part': part, 'n_cells': int(sel.sum()), 'n_genes': len(genes),
                   'fallback_cells': int(fallback_used)}
            for name in ('PCC', 'SSIM', 'MSE'):
                values = metric[name].to_numpy(float)
                row[name] = float(np.nanmean(values)) if np.isfinite(values).any() else np.nan
            rows.append(row)
            print(arm, part, {k: round(v, 4) for k, v in row.items() if isinstance(v, float)}, flush=True)
    write_case_table(rows, args, 'expression_scores.csv')


def truth_label_embedding(x, seed=0):
    """Tier 1 A1 inputs on a bench expression matrix: log1p(normalize_total 1e4), then the protocol PCA."""
    tm = tier1_metrics()
    x = np.clip(np.asarray(x, float), 0, None)
    total = x.sum(1, keepdims=True)
    x = np.log1p(x * (1e4 / np.where(total > 0, total, 1.0)))
    return tm.pca_embedding(x.astype(np.float32), seed)


def tier1_metrics():
    import importlib.util
    import sys

    if 'tier1_metrics' in sys.modules:
        return sys.modules['tier1_metrics']
    path = Path(__file__).resolve().parent / 'tier1_metrics.py'
    spec = importlib.util.spec_from_file_location('tier1_metrics', path)
    module = importlib.util.module_from_spec(spec)
    sys.modules['tier1_metrics'] = module
    spec.loader.exec_module(module)
    return module


def cmd_cluster_truth(args):
    """Non-circular A1: every arm's reconstructed expression of all its labelled cells (in-spot + gap) -> Tier 1 A1
    protocol (log1p CP10k, PCA, protocol graph, Leiden) -> ARI / NMI against the TRUTH labels of the matched cells
    ('Unlabeled' left out). One resolution for every arm of the case: the one of --grid with the highest ARI + NMI on
    Raw-nearest (the Tier 1 rule: selected on Raw, never on a reconstruction). in/gap = the same clustering scored on
    the in-spot / gap cells only. 'truth' = the truth expression of the Raw-nearest cells (ceiling)."""
    from sklearn.metrics import adjusted_rand_score as ari, normalized_mutual_info_score as nmi

    tm = tier1_metrics()
    truth, genes, runs = arm_expressions(args)
    truth_labels = pd.read_csv(Path(args.sim) / 'truth_cells.csv')['label'].astype(str).to_numpy()  # rows = truth
    results, resolution, selection = [], None, None
    for arm, table, pred, _ in runs:
        idx = table['truth_index'].to_numpy(int)
        keep = truth_labels[idx] != UNSCORED
        table, pred, idx = table[keep].reset_index(drop=True), pred[keep], idx[keep]
        lab = truth_labels[idx]
        emb = truth_label_embedding(pred, args.seed)
        if arm == 'raw_nearest':
            best = None
            selection = []
            for r in args.grid:
                c, _ = tm.leiden_at(emb, r, args.seed)
                score = ari(lab, c) + nmi(lab, c)
                selection.append(dict(resolution=r, ARI=ari(lab, c), NMI=nmi(lab, c), clusters=len(np.unique(c))))
                if best is None or score > best[0] + 1e-12:
                    best = (score, r)
            resolution = best[1]
            print('resolution (Raw-nearest)', resolution, selection, flush=True)
            runs_extra = [('truth', truth[idx, genes].X)]
        else:
            runs_extra = []
        for name, x in [(arm, pred)] + runs_extra:
            e = emb if name == arm else truth_label_embedding(
                x.toarray() if hasattr(x, 'toarray') else x, args.seed)
            c, info = tm.leiden_at(e, resolution, args.seed)
            row = {'arm': name, 'resolution': resolution, 'n_cells': int(len(lab)), 'clusters': int(len(np.unique(c))),
                   'distinct_embeddings': info.get('distinct_embeddings'), 'ARI': ari(lab, c), 'NMI': nmi(lab, c)}
            for part, sel in (('in', table['in_spot'].to_numpy()), ('gap', ~table['in_spot'].to_numpy())):
                row[f'{part}_n'] = int(sel.sum())
                row[f'{part}_ARI'] = ari(lab[sel], c[sel]) if sel.sum() >= 20 else np.nan
                row[f'{part}_NMI'] = nmi(lab[sel], c[sel]) if sel.sum() >= 20 else np.nan
            results.append(row)
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    write_case_table(results, args, 'cluster_truth.csv')
    write_json(Path(args.case) / 'cluster_truth_resolution.json', dict(grid=list(args.grid), selected=resolution,
                                                                       selector='raw_nearest', table=selection))


def decision_table(long, expr=None):
    """Per case: random = mean of random_s*; in-spot gain = (x - random) / (oracle - random) on accuracy and macro-F1;
    gap gain = macro-F1 - random gap macro-F1 (Spotiphy-like interpolated quota, O1). Guardrails: rare-type recall
    >= random - 0.02 (in and gap); the arm's shuffled control within 0.02 macro-F1 of random. Then mean over cases."""
    rows = []
    for (case, condition), frame in long.groupby(['case', 'condition']):
        frame = frame.set_index('arm')
        rnd = frame[frame.index.str.startswith('random_s')]
        if rnd.empty or 'oracle' not in frame.index:
            continue
        base = rnd.mean(numeric_only=True)
        oracle = frame.loc['oracle']
        for arm, row in frame.iterrows():
            out = {'case': case, 'condition': condition, 'arm': arm}
            for metric in ('in_acc', 'in_macro_f1'):
                span = oracle[metric] - base[metric]
                out[f'{metric}_gain_norm'] = (row[metric] - base[metric]) / span if span > 1e-9 else np.nan
                out[f'{metric}_delta'] = row[metric] - base[metric]
            out['gap_macro_f1_delta'] = row['gap_macro_f1'] - base['gap_macro_f1']
            out['gap_acc_delta'] = row['gap_acc'] - base['gap_acc']
            out['in_rare_ok'] = bool(not np.isfinite(row['in_rare_recall'])
                                     or row['in_rare_recall'] >= base['in_rare_recall'] - 0.02)
            out['gap_rare_ok'] = bool(not np.isfinite(row['gap_rare_recall'])
                                      or row['gap_rare_recall'] >= base['gap_rare_recall'] - 0.02)
            shuf = f'{arm}_shuf'
            if shuf in frame.index:
                out['shuffled_in_f1_delta'] = frame.loc[shuf, 'in_macro_f1'] - base['in_macro_f1']
                out['shuffled_gap_f1_delta'] = frame.loc[shuf, 'gap_macro_f1'] - base['gap_macro_f1']
            for metric in ('in_acc', 'in_macro_f1', 'in_rare_recall', 'gap_acc', 'gap_macro_f1', 'gap_rare_recall',
                           'gap_balanced_acc', 'gap_composition_l1', 'cell_recall', 'nhood_r', 'local_entropy_gap',
                           'window_jsd', 'composition_l1'):
                out[metric] = row.get(metric, np.nan)
            rows.append(out)
    table = pd.DataFrame(rows)
    if expr is not None and not expr.empty:
        wide = expr.pivot_table(index=['case', 'condition', 'arm'], columns='part', values=['PCC', 'MSE'])
        wide.columns = [f'expr_{part}_{metric}' for metric, part in wide.columns]
        table = table.merge(wide.reset_index(), on=['case', 'condition', 'arm'], how='left')
    numeric = [c for c in table.columns if c not in ('case', 'condition', 'arm') and table[c].dtype.kind in 'fib']
    summary = table.groupby(['condition', 'arm'])[numeric].mean()
    summary['n_cases'] = table.groupby(['condition', 'arm']).size()
    summary['in_rare_ok_all'] = table.groupby(['condition', 'arm'])['in_rare_ok'].all()
    summary['gap_rare_ok_all'] = table.groupby(['condition', 'arm'])['gap_rare_ok'].all()
    summary['rank_score'] = summary[['in_macro_f1_delta', 'gap_macro_f1_delta']].mean(axis=1)
    return table, summary.reset_index().sort_values(['condition', 'rank_score'], ascending=[True, False])


def cmd_summarize(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    frames = [pd.read_csv(p) for p in sorted(Path(args.root).glob(args.pattern))]
    if not frames:
        raise SystemExit('no scores found')
    long = pd.concat(frames, ignore_index=True)
    long.to_csv(out / 'scores_long.csv', index=False)
    expr_frames = [pd.read_csv(p) for p in sorted(Path(args.root).glob(args.expr_pattern))]
    expr = pd.concat(expr_frames, ignore_index=True) if expr_frames else None
    if expr is not None:
        expr.to_csv(out / 'expression_long.csv', index=False)
    table, summary = decision_table(long[long['condition'] != 'current'], expr)
    table.to_csv(out / 'decision_by_case.csv', index=False)
    summary.to_csv(out / 'decision_summary.csv', index=False)
    current = long[long['condition'] == 'current']
    if not current.empty:
        current.to_csv(out / 'current_route.csv', index=False)
    cols = ['condition', 'arm', 'n_cases', 'in_acc', 'in_macro_f1', 'in_macro_f1_gain_norm', 'in_rare_recall', 'gap_acc',
            'gap_macro_f1', 'gap_macro_f1_delta', 'gap_rare_recall', 'gap_balanced_acc', 'gap_composition_l1', 'local_entropy_gap', 'window_jsd',
            'composition_l1', 'expr_in_PCC', 'expr_gap_PCC', 'in_rare_ok_all', 'gap_rare_ok_all', 'rank_score']
    cols = [c for c in cols if c in summary.columns]
    with pd.option_context('display.width', 250, 'display.max_rows', 200):
        print(summary[cols].round(3).to_string(index=False), flush=True)

def cmd_engine_check(args):
    """Engine input reproducing a harness route: in-spot = one-hot pm_on_cell of --in-arm (the engine's quota LAP then
    returns exactly those labels when its quotas equal the harness quotas); gap nuclei = uns['revise_out_of_spot_cells']
    labelled by --gap-arm, with algorithm.sst_out_of_spot. Writes <out>/input/spatial.h5ad, pm_on_cell.csv,
    application.yaml (output <out>/revise)."""
    import anndata as ad
    import yaml

    case = Path(args.case)
    out = Path(args.out)
    (out / 'input').mkdir(parents=True, exist_ok=True)
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    reference = ad.read_h5ad(args.reference, backed='r')
    ref_types = sorted(reference.obs[args.broad_column].astype(str).unique())
    columns = [t.replace('/', '_') for t in ref_types]

    def arm_labels(name):
        table = pd.read_csv(case / 'arms' / f'{name}.csv', dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
        return pd.Series(canonical_labels(table['label'].to_numpy(), ref_types), index=table['nucleus_id'].to_numpy())

    in_labels = arm_labels(args.in_arm).reindex(nuclei.loc[nuclei['in_spot'], 'nucleus_id']).fillna('')
    pm = pd.DataFrame(0.0, index=in_labels.index, columns=columns)
    for i, label in enumerate(in_labels.to_numpy()):
        if label:
            pm.iat[i, columns.index(label.replace('/', '_'))] = 1.0
    pm.index.name = 'cell_id'
    pm.to_csv(out / 'pm_on_cell.csv')
    # nuclei of spots the first engine pass filtered are gap nuclei (as in case_context); the engine drops those spots
    # again, so they would otherwise be lost
    first = case / 'revise' / 'SVC.h5ad'
    engine_lost = np.zeros(len(nuclei), bool)
    if first.is_file():
        kept = pd.Index(ad.read_h5ad(first, backed='r').obs_names.astype(str))
        engine_lost = nuclei['in_spot'].to_numpy() & ~nuclei['nucleus_id'].isin(kept).to_numpy()
    gap = nuclei[~nuclei['in_spot'].to_numpy() | engine_lost]
    gap_labels = arm_labels(args.gap_arm).reindex(gap['nucleus_id']).fillna('').to_numpy()
    keep = gap_labels != ''
    spots = ad.read_h5ad(case / 'input' / 'spatial.h5ad')
    spots.uns['revise_out_of_spot_cells'] = {
        'cell_id': gap['nucleus_id'].to_numpy()[keep].astype(str), 'x': gap['x'].to_numpy(float)[keep],
        'y': gap['y'].to_numpy(float)[keep], 'cell_type': gap_labels[keep].astype(str),
        'bandwidth': float(args.bandwidth), 'max_distance': float(args.max_distance), 'source': args.gap_arm}
    if args.gap_expression != 'weighted':  # absent = the engine default (weighted)
        spots.uns['revise_out_of_spot_cells']['expression'] = args.gap_expression
    spots.write_h5ad(out / 'input' / 'spatial.h5ad')
    config = yaml.safe_load((case / 'application.yaml').read_text())
    config['inputs']['st']['path'] = str((out / 'input' / 'spatial.h5ad').resolve()).lstrip('/')
    config['inputs']['pm_on_cell'] = {'path': str((out / 'pm_on_cell.csv').resolve()).lstrip('/')}
    config['algorithm']['sst_out_of_spot'] = True
    config['output']['dir'] = str((out / 'revise').resolve()).lstrip('/')
    (out / 'application.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
    write_json(out / 'engine_check.json', dict(case=str(case), in_arm=args.in_arm, gap_arm=args.gap_arm,
                                               n_in_spot=int(len(pm)), n_in_unlabelled=int((in_labels == '').sum()),
                                               n_gap=int(keep.sum()), n_engine_filtered=int(engine_lost.sum()),
                                               bandwidth=args.bandwidth,
                                               max_distance=args.max_distance))
    print('engine-check input', out, flush=True)


def cmd_engine_compare(args):
    """Engine output vs harness: in-spot labels vs --in-arm, gap labels vs --gap-arm, gap expression vs the harness
    expression model (predict_expression on the engine's own in-spot SVC)."""
    import anndata as ad
    from scipy import sparse

    case = Path(args.case)
    out = Path(args.out)
    svc = ad.read_h5ad(out / 'revise' / 'SVC.h5ad')
    gap = ad.read_h5ad(out / 'revise' / 'SVC_out_of_spot.h5ad')
    reference = ad.read_h5ad(args.reference, backed='r')
    ref_types = sorted(reference.obs[args.broad_column].astype(str).unique())
    label_col = next(c for c in LABEL_CANDIDATES if c in svc.obs.columns)

    def arm(name):
        table = pd.read_csv(case / 'arms' / f'{name}.csv', dtype={'nucleus_id': str, 'label': str}, keep_default_na=False)
        return pd.Series(canonical_labels(table['label'].to_numpy(), ref_types), index=table['nucleus_id'].to_numpy())

    svc_ids = svc.obs['cell_id'].astype(str).to_numpy() if 'cell_id' in svc.obs else svc.obs_names.astype(str).to_numpy()
    engine_in = pd.Series(canonical_labels(svc.obs[label_col].astype(str).to_numpy(), ref_types), index=svc_ids)
    harness_in = arm(args.in_arm).reindex(svc_ids)
    labelled = harness_in.fillna('') != ''
    in_agree = float((engine_in[labelled] == harness_in[labelled]).mean())
    gap_ids = gap.obs_names.astype(str).to_numpy()
    engine_gap = pd.Series(canonical_labels(gap.obs['cell_type'].astype(str).to_numpy(), ref_types), index=gap_ids)
    gap_agree = float((engine_gap == arm(args.gap_arm).reindex(gap_ids)).mean())
    genes = list(svc.var_names)
    svc_x = svc.X.toarray() if sparse.issparse(svc.X) else np.asarray(svc.X)
    spots_of = svc.obs['spot_name'].astype(str).to_numpy()
    lookup, profiles = type_profiles(svc_x, spots_of, engine_in.to_numpy())
    spots = ad.read_h5ad(out / 'input' / 'spatial.h5ad')
    spot_names = spots.obs_names.astype(str).to_numpy()
    spot_xy = np.asarray(spots.obsm['spatial'], float)
    fallback = np.zeros((len(ref_types), len(genes)))
    harness_x, fallback_used = predict_expression(gap.obsm['spatial'], engine_gap.to_numpy(), np.zeros(len(gap_ids), bool),
                                                  np.array([''] * len(gap_ids)), spot_xy, spot_names, lookup, profiles,
                                                  fallback, ref_types, bandwidth=args.bandwidth,
                                                  max_distance=args.max_distance, mode=args.gap_expression)
    gap_x = gap[:, genes].X
    gap_x = gap_x.toarray() if sparse.issparse(gap_x) else np.asarray(gap_x)
    ok = (gap.obs['expression_source'] != 'reference_type_mean').to_numpy()
    diff = np.abs(gap_x[ok] - harness_x[ok])
    scale = np.abs(harness_x[ok]).max() if ok.any() else 1.0
    record = dict(in_spot_label_agreement=in_agree, n_in_spot_scored=int(labelled.sum()),
                  gap_label_agreement=gap_agree, n_gap=int(len(gap_ids)),
                  gap_expression_max_abs_diff=float(diff.max()) if diff.size else 0.0,
                  gap_expression_scale=float(scale), engine_fallback_cells=int((~ok).sum()),
                  harness_fallback_cells=int(fallback_used),
                  svc_n_obs=int(svc.n_obs), out_of_spot_uns=dict(gap.uns.get('sst_out_of_spot', {})))
    write_json(out / 'engine_compare.json', record)
    print(json.dumps(record, default=str), flush=True)


def run_logged(argv, log, env=None, cwd=None):
    import subprocess
    import time

    Path(log).parent.mkdir(parents=True, exist_ok=True)
    start = time.time()
    with open(log, 'a') as handle:
        handle.write(f"\n$ {' '.join(map(str, argv))}\n")
        handle.flush()
        code = subprocess.call([str(a) for a in argv], stdout=handle, stderr=subprocess.STDOUT, env=env, cwd=cwd)
    print(f'[{time.strftime("%H:%M:%S")}] rc={code} {time.time() - start:.0f}s {Path(log).name}', flush=True)
    if code:
        raise RuntimeError(f'failed ({code}): see {log}')


def cmd_pipeline(args):
    """One slice end to end on QZ: simulate, segment, features, hipt, then per offset x condition prepare, REVISE,
    arms, score. A stage whose output exists is skipped. Interpreters per stage: --py (REVISE engine + arms),
    --py-stardist, --py-hipt."""
    root = Path(args.root)
    me = Path(__file__).resolve()
    env = dict(os.environ, NUMPY_MADVISE_HUGEPAGE='0', PYTHONHASHSEED='0', MPLBACKEND='Agg', OMP_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS=str(args.threads))
    gpu_env = dict(env, CUDA_VISIBLE_DEVICES=str(args.gpu))
    sim_root = root / 'sim' / args.slice
    seg = root / 'seg' / args.slice
    logs = root / 'logs' / args.slice
    stages = set(args.stages)
    if 'simulate' in stages and not (sim_root / f'off{args.offsets - 1}' / 'grid.json').exists():
        run_logged([args.py, me, 'simulate', '--truth', args.truth, '--label-col', args.label_col, '--out', sim_root,
                    '--offsets', args.offsets], logs / 'simulate.log', env)
    if 'segment' in stages and not (seg / 'nuclei.csv').exists():
        run_logged([args.py_stardist, me, 'segment', '--image', args.image, '--meta', args.meta, '--out', seg,
                    '--upsample', args.upsample], logs / 'segment.log', gpu_env)
    truth_points = sim_root / 'off0' / 'truth_cells.csv'
    if 'features' in stages and not (seg / 'features_hand_truth.npy').exists():
        run_logged([args.py, me, 'features', '--image', args.image, '--meta', args.meta, '--seg', seg,
                    '--truth-points', truth_points], logs / 'features.log', env)
    if 'hipt' in stages and not (seg / 'features_hipt_truth.npy').exists():
        run_logged([args.py_hipt, me, 'hipt', '--image', args.image, '--meta', args.meta, '--seg', seg,
                    '--truth-points', truth_points, '--upstream', args.hipt_upstream, '--weights', args.hipt_weights],
                   logs / 'hipt.log', gpu_env)
    for degrade in sorted({seg_variant(c)[0] for c in args.conditions if c.startswith('seg')} - {None}):
        dseg = root / 'seg' / f'{args.slice}_d{degrade:g}'
        image = dseg / 'he-degraded.png'
        if 'segment' in stages and not image.exists():
            run_logged([args.py, me, 'degrade-image', '--image', args.image, '--meta', args.meta, '--um-per-px', degrade,
                        '--out', image], logs / f'degrade_d{degrade:g}.log', env)
        if 'segment' in stages and not (dseg / 'nuclei.csv').exists():
            run_logged([args.py_stardist, me, 'segment', '--image', image, '--meta', args.meta, '--out', dseg,
                        '--upsample', args.upsample], logs / f'segment_d{degrade:g}.log', gpu_env)
        if 'features' in stages and not (dseg / 'features_hand_seg.npy').exists():
            run_logged([args.py, me, 'features', '--image', image, '--meta', args.meta, '--seg', dseg],
                       logs / f'features_d{degrade:g}.log', env)
        if 'hipt' in stages and not (dseg / 'features_hipt_seg.npy').exists():
            run_logged([args.py_hipt, me, 'hipt', '--image', image, '--meta', args.meta, '--seg', dseg,
                        '--upstream', args.hipt_upstream, '--weights', args.hipt_weights], logs / f'hipt_d{degrade:g}.log',
                       gpu_env)
    engine_env = dict(env, PYTHONPATH=str(args.engine_code))
    for k in range(args.offsets):
        sim = sim_root / f'off{k}'
        for condition in args.conditions:
            case = root / 'cases' / args.slice / f'off{k}' / condition
            log = logs / f'off{k}_{condition}.log'
            seg = seg_dir_for(root, args.slice, condition) if condition.startswith('seg') else root / 'seg' / args.slice
            if 'prepare' in stages and not (case / 'application.yaml').exists():
                run_logged([args.py, me, 'prepare', '--sim', sim, '--seg', seg, '--condition', condition,
                            '--reference', args.reference, '--broad-column', args.broad_column,
                            '--sample-id', f'{args.slice}_off{k}_{condition}', '--out', case], log, env)
            if 'revise' in stages and not (case / 'revise' / 'SVC.h5ad').exists():
                run_logged([args.py, Path(args.engine_code) / 'reconstruct.py', '--config', case / 'application.yaml'],
                           log, engine_env, cwd='/')
            if condition != 'current' and 'arms' in stages and not (case / 'arms' / 'arms.json').exists():
                extra = ['--truth-oracle', '--controls'] if args.controls else ['--truth-oracle']
                run_logged([args.py, me, 'arms', '--case', case, '--sim', sim, '--seg', seg, '--condition', condition,
                            '--reference', args.reference, '--broad-column', args.broad_column,
                            '--feature-sets', *args.feature_sets, *extra], log, env)
            if 'score' in stages:
                run_logged([args.py, me, 'score', '--case', case, '--case-name', f'{args.slice}/off{k}', '--sim', sim,
                            '--condition', condition], log, env)
            if condition != 'current' and 'expression' in stages and not (case / 'expression_scores.csv').exists():
                run_logged([args.py, me, 'expression', '--case', case, '--case-name', f'{args.slice}/off{k}',
                            '--sim', sim, '--truth', args.truth, '--condition', condition, '--reference', args.reference,
                            '--broad-column', args.broad_column], log, engine_env)


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('inspect')
    p.add_argument('h5ad', nargs='+')
    p.set_defaults(func=cmd_inspect)
    p = sub.add_parser('make-truth')
    p.add_argument('--spatial', required=True)
    p.add_argument('--labels', required=True)
    p.add_argument('--region', type=float, nargs=3, required=True, metavar=('X0', 'Y0', 'WIDTH'))
    p.add_argument('--reference', required=True)
    p.add_argument('--reference-fine-col', default='revise_broad')
    p.add_argument('--out-truth', required=True)
    p.add_argument('--out-reference', required=True)
    p.set_defaults(func=cmd_make_truth)
    p = sub.add_parser('simulate')
    p.add_argument('--truth', required=True)
    p.add_argument('--label-col', required=True)
    p.add_argument('--layer')
    p.add_argument('--out', required=True)
    p.add_argument('--offsets', type=int, default=3)
    p.add_argument('--seed', type=int, default=20261216)
    p.set_defaults(func=cmd_simulate)
    p = sub.add_parser('engine-check')
    p.add_argument('--case', required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--in-arm', required=True)
    p.add_argument('--gap-arm', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--bandwidth', type=float, default=50.0)
    p.add_argument('--max-distance', type=float, default=150.0)
    p.add_argument('--gap-expression', choices=('weighted', 'nearest_donor'), default='weighted')
    p.set_defaults(func=cmd_engine_check)
    p = sub.add_parser('engine-compare')
    p.add_argument('--case', required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--in-arm', required=True)
    p.add_argument('--gap-arm', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--bandwidth', type=float, default=50.0)
    p.add_argument('--max-distance', type=float, default=150.0)
    p.add_argument('--gap-expression', choices=('weighted', 'nearest_donor'), default='weighted')
    p.set_defaults(func=cmd_engine_compare)
    p = sub.add_parser('degrade-image')
    p.add_argument('--image', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--um-per-px', type=float, required=True)
    p.add_argument('--out', required=True)
    p.set_defaults(func=cmd_degrade_image)
    p = sub.add_parser('segment')
    p.add_argument('--image', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--upsample', type=float, default=2.0)
    p.add_argument('--prob-thresh', type=float, default=0.2)
    p.add_argument('--nms-thresh', type=float, default=0.5)
    p.set_defaults(func=cmd_segment)
    p = sub.add_parser('features')
    p.add_argument('--image', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--seg', required=True)
    p.add_argument('--truth-points', help='truth_cells.csv: features at the truth centroids (oracle condition)')
    p.set_defaults(func=cmd_features)
    p = sub.add_parser('hipt')
    p.add_argument('--image', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--seg', required=True)
    p.add_argument('--truth-points')
    p.add_argument('--upstream', required=True, help='iStar upstream dir with hipt_model_utils.py')
    p.add_argument('--weights', required=True, help='vit256_small_dino.pth')
    p.add_argument('--device', default='cuda')
    p.add_argument('--components', type=int, default=64)
    p.set_defaults(func=cmd_hipt)
    p = sub.add_parser('prepare')
    p.add_argument('--sim', required=True)
    p.add_argument('--seg')
    p.add_argument('--condition', choices=ALL_CONDITIONS, required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--sample-id', required=True)
    p.add_argument('--pm-on-cell')
    p.add_argument('--output-name')
    p.add_argument('--config-suffix', default='')
    p.add_argument('--out', required=True)
    p.set_defaults(func=cmd_prepare)
    p = sub.add_parser('arms')
    p.add_argument('--case', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--seg', required=True)
    p.add_argument('--condition', choices=ALL_CONDITIONS[1:], required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--feature-sets', nargs='+', default=['hand', 'hipt', 'hand+hipt'])
    p.add_argument('--bandwidth', type=float, default=50.0)
    p.add_argument('--graph-um', type=float, default=30.0)
    p.add_argument('--betas', type=float, nargs='+', default=[0.5, 1.0, 2.0])
    p.add_argument('--combo-beta', type=float, default=0.5)
    p.add_argument('--random-seeds', type=int, default=5)
    p.add_argument('--restarts', type=int, default=5)
    p.add_argument('--hidden', type=int, default=64)
    p.add_argument('--epochs', type=int, default=400)
    p.add_argument('--lr', type=float, default=1e-2)
    p.add_argument('--thor-pos-um', type=float, default=20.0)
    p.add_argument('--truth-oracle', action='store_true')
    p.add_argument('--controls', action='store_true', help='also run shuffled-feature controls')
    p.add_argument('--only', nargs='+', help='compute only these arms (real slices: skips the dense Thor matrix)')
    p.set_defaults(func=cmd_arms)
    p = sub.add_parser('gap-arms')
    p.add_argument('--case', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--seg', required=True)
    p.add_argument('--condition', choices=ALL_CONDITIONS[1:], required=True)
    p.add_argument('--in-arm', default='mhast_hand+hipt')
    p.add_argument('--feature-sets', nargs='+', default=['hand', 'hand+hipt'])
    p.add_argument('--pca', type=int, default=32, help='PCA dimensions of the standardised features (0 = none)')
    p.add_argument('--k', type=int, default=15)
    p.add_argument('--betas', type=float, nargs='+', default=[0.5, 1.0])
    p.add_argument('--sample-seeds', type=int, default=3)
    p.add_argument('--bandwidth', type=float, default=50.0)
    p.add_argument('--graph-um', type=float, default=30.0)
    p.add_argument('--only', nargs='+')
    p.set_defaults(func=cmd_gap_arms)
    p = sub.add_parser('mask-spots')
    p.add_argument('--case', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--fraction', type=float, default=0.2)
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--arms', nargs='*', default=['mhast_hand+hipt'], help='in-spot arms: hidden nuclei unlabelled')
    p.add_argument('--keep-arms', nargs='*', default=[], help='routes whose hidden-nucleus labels are kept')
    p.set_defaults(func=cmd_mask_spots)
    p = sub.add_parser('mask-score')
    p.add_argument('--masked', required=True)
    p.add_argument('--case-name', required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--arms', nargs='*')
    p.add_argument('--gap-expression', nargs='+', choices=GAP_EXPRESSION_MODES, default=['weighted'])
    p.set_defaults(func=cmd_mask_score)
    p = sub.add_parser('score')
    p.add_argument('--case', required=True)
    p.add_argument('--case-name', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--condition', choices=list(ALL_CONDITIONS) + ['external'], required=True)
    p.add_argument('--radius', type=float, default=30.0)
    p.add_argument('--window', type=float, default=100.0)
    p.add_argument('--rare-fraction', type=float, default=0.05)
    p.set_defaults(func=cmd_score)
    p = sub.add_parser('pipeline')
    p.add_argument('--root', required=True)
    p.add_argument('--slice', required=True)
    p.add_argument('--truth', required=True)
    p.add_argument('--label-col', required=True)
    p.add_argument('--image', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--engine-code', required=True)
    p.add_argument('--py', required=True)
    p.add_argument('--py-stardist', required=True)
    p.add_argument('--py-hipt', required=True)
    p.add_argument('--hipt-upstream', required=True)
    p.add_argument('--hipt-weights', required=True)
    p.add_argument('--offsets', type=int, default=3)
    p.add_argument('--upsample', type=float, default=2.0)
    p.add_argument('--conditions', nargs='+', default=list(CONDITIONS), choices=list(ALL_CONDITIONS))
    p.add_argument('--feature-sets', nargs='+', default=['hand', 'hipt', 'hand+hipt'])
    p.add_argument('--stages', nargs='+', default=['simulate', 'segment', 'features', 'hipt', 'prepare', 'revise',
                                                   'arms', 'score', 'expression'])
    p.add_argument('--controls', action='store_true')
    p.add_argument('--gpu', default='0')
    p.add_argument('--threads', type=int, default=8)
    p.set_defaults(func=cmd_pipeline)
    p = sub.add_parser('export-bag')
    p.add_argument('--case', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--seg', required=True)
    p.add_argument('--condition', choices=ALL_CONDITIONS[1:], required=True)
    p.add_argument('--feature-set', default='hand+hipt')
    p.add_argument('--out', required=True)
    p.add_argument('--bandwidth', type=float, default=50.0)
    p.add_argument('--graph-um', type=float, default=30.0)
    p.set_defaults(func=cmd_export_bag)
    p = sub.add_parser('arm-from-probs')
    p.add_argument('--case', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--probs', required=True)
    p.add_argument('--name', required=True)
    p.add_argument('--note', default='external probabilities')
    p.add_argument('--bandwidth', type=float, default=50.0)
    p.add_argument('--graph-um', type=float, default=30.0)
    p.set_defaults(func=cmd_arm_from_probs)
    p = sub.add_parser('import-arm')
    p.add_argument('--case', required=True)
    p.add_argument('--arm-csv', required=True)
    p.add_argument('--name', required=True)
    p.add_argument('--note', default='official tool')
    p.set_defaults(func=cmd_import_arm)
    p = sub.add_parser('import-external')
    p.add_argument('--typed', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--name', required=True)
    p.add_argument('--out', required=True)
    p.set_defaults(func=cmd_import_external)
    p = sub.add_parser('expression')
    p.add_argument('--case', required=True)
    p.add_argument('--case-name', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--truth', required=True)
    p.add_argument('--condition', choices=ALL_CONDITIONS[1:], required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--arms', nargs='*')
    p.add_argument('--gap-expression', nargs='+', choices=GAP_EXPRESSION_MODES, default=['weighted'],
                   help='gap expression modes; non-default modes are reported as <arm>@<mode>')
    p.set_defaults(func=cmd_expression)
    p = sub.add_parser('cluster-truth')
    p.add_argument('--case', required=True)
    p.add_argument('--case-name', required=True)
    p.add_argument('--sim', required=True)
    p.add_argument('--truth', required=True)
    p.add_argument('--condition', choices=ALL_CONDITIONS[1:], required=True)
    p.add_argument('--reference', required=True)
    p.add_argument('--broad-column', required=True)
    p.add_argument('--arms', nargs='*')
    p.add_argument('--gap-expression', nargs='+', choices=GAP_EXPRESSION_MODES, default=['weighted'])
    p.add_argument('--grid', type=float, nargs='+', default=[0.3, 0.5, 0.8])
    p.add_argument('--seed', type=int, default=0)
    p.set_defaults(func=cmd_cluster_truth)
    p = sub.add_parser('summarize')
    p.add_argument('--root', required=True)
    p.add_argument('--pattern', default='cases/*/*/*/scores.csv')
    p.add_argument('--expr-pattern', default='cases/*/*/*/expression_scores.csv')
    p.add_argument('--out', required=True)
    p.set_defaults(func=cmd_summarize)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == '__main__':
    main()
