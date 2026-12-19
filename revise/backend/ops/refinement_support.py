"""Repairs of the sc-SVC cluster-route Local Refinement: resolution choice and donor support."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

RESOLUTION_SELECTIONS = ("align", "align_gain")
# align_gain: a split has to score above every permutation of its own labels (20 permutations, so about the
# 5 % level) and beat their mean by this much purity.
MIN_ALIGN_GAIN = 0.01
ALIGN_GAIN_PERMUTATIONS = 20


def align_gain(scores, clusters, seed: int = 0, n_permutations: int = ALIGN_GAIN_PERMUTATIONS):
    """Weighted align score of `clusters`, and its mean and maximum after permuting the cluster labels.

    The align score (summed soft score of each cluster's leading subtype, over the number of cells) cannot fall
    when clusters are split, so by itself it always prefers the finest partition. Its excess over permutations
    with the same cluster sizes does not have that bias: random splits score no gain.
    """
    values = np.nan_to_num(np.asarray(scores, dtype=np.float64))
    codes, uniques = pd.factorize(np.asarray(clusters, dtype=object).astype(str), sort=True)
    n = len(codes)

    def score(group):
        onehot = sparse.csr_matrix((np.ones(n), (group, np.arange(n))), shape=(len(uniques), n))
        return float(np.asarray(onehot @ values).max(axis=1).sum() / n)

    observed = score(codes)
    if len(uniques) < 2:
        return observed, observed, observed
    rng = np.random.default_rng(seed)
    permuted = [score(rng.permutation(codes)) for _ in range(n_permutations)]
    return observed, float(np.mean(permuted)), float(np.max(permuted))


def select_by_align_gain(adata, label, resolutions, seed: int = 0):
    """Choose among the Leiden partitions that the graph-cluster kernel left in `adata.obs`.

    Among the resolutions whose align score is above every permutation of their labels and at least
    MIN_ALIGN_GAIN above the permutation mean, returns the one with the largest gain (ties go to the lowest
    resolution). Returns None when there is none, i.e. the cells should stay one cluster. The second value is
    the table of scores.
    """
    rows = []
    for res in resolutions:
        clusters = adata.obs[f"leiden_{res}"]
        observed, permuted, highest = align_gain(adata.obsm[label], clusters, seed=seed)
        rows.append({
            "resolution": res,
            "cluster_num": int(clusters.nunique()),
            "align_score": observed,
            "permuted_align_score": permuted,
            "permuted_align_score_max": highest,
            "align_gain": observed - permuted,
        })
    table = pd.DataFrame(rows)
    table["supported"] = (table["align_score"] > table["permuted_align_score_max"]) & (
        table["align_gain"] >= MIN_ALIGN_GAIN
    )
    supported = table[table["supported"]]
    if supported.empty:
        return None, table
    return min(supported.loc[supported["align_gain"] == supported["align_gain"].max(), "resolution"]), table


def merge_unsupported_clusters(spatial, reference, column, min_donors):
    """Merge spatial clusters that fewer than `min_donors` reference cells were assigned to.

    Every reference cell is assigned to the one spatial cluster it fits best, so a cluster can end up with no donor
    or with a handful, and all of its cells would then be rebuilt from those few profiles (or dropped). Such a
    cluster joins the supported cluster whose mean spatial profile is closest (largest Bhattacharyya coefficient
    of the mean profiles); its donors and its posterior column go with it. If no cluster is supported, the type
    becomes one cluster. Returns the carriers and {merged cluster: target cluster}.
    """
    if min_donors <= 0:
        return spatial, reference, {}
    labels = spatial.obs[column].astype(str)
    clusters = sorted(labels.unique(), key=lambda value: (len(value), value))
    donors = reference.obs[column].astype(str).value_counts().reindex(clusters, fill_value=0)
    weak = [cluster for cluster in clusters if donors[cluster] < min_donors]
    if not weak or len(clusters) < 2:
        return spatial, reference, {}
    strong = [cluster for cluster in clusters if donors[cluster] >= min_donors]
    sizes = labels.value_counts()
    if not strong:
        # Nothing is supported: keep one cluster, named after the best supported one.
        strong = [max(clusters, key=lambda cluster: (donors[cluster], sizes[cluster]))]
        weak = [cluster for cluster in clusters if cluster not in strong]
    position = {cluster: index for index, cluster in enumerate(clusters)}
    codes = labels.map(position).to_numpy()
    onehot = sparse.csr_matrix(
        (np.ones(spatial.n_obs), (codes, np.arange(spatial.n_obs))),
        shape=(len(clusters), spatial.n_obs),
    )
    profile = np.asarray((onehot @ spatial.X).todense() if sparse.issparse(spatial.X) else onehot @ spatial.X,
                         dtype=np.float64)
    total = profile.sum(axis=1, keepdims=True)
    profile = np.sqrt(np.divide(profile, total, out=np.zeros_like(profile), where=total > 0))
    mapping = {}
    for cluster in weak:
        coefficient = profile[[position[other] for other in strong]] @ profile[position[cluster]]
        best = max(range(len(strong)), key=lambda i: (coefficient[i], donors[strong[i]], -i))
        mapping[cluster] = strong[best]

    spatial, reference = spatial.copy(), reference.copy()
    for adata in (spatial, reference):
        merged = adata.obs[column].astype(str).replace(mapping)
        present = set(merged)
        # A reference cell can carry a label that is no spatial cluster (the annotation's own "Unknown"); it is
        # no donor of any cluster before or after, and keeps its label.
        other = sorted(present.difference(clusters))
        adata.obs[column] = pd.Categorical(merged, categories=[c for c in clusters if c in present] + other)
    posterior = reference.obsm.get(column)
    if isinstance(posterior, pd.DataFrame):
        posterior = posterior.copy()
        posterior.columns = posterior.columns.astype(str)
        for cluster, target in mapping.items():
            if cluster in posterior and target in posterior:
                posterior[target] = posterior[target] + posterior[cluster]
        reference.obsm[column] = posterior.drop(columns=[c for c in mapping if c in posterior])
    return spatial, reference, mapping
