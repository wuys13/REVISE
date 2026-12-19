"""Fig. 3 BioFidelity metrics for one tier-1 slice and one method, and the per-platform score table.

Specification: docs/development/fig3-biofidelity-metrics.md (sections 2, 5 and 7).

Sub-commands
  compute    one slice x one method (Raw, REVISE, type-mean or a baseline h5ad) -> rows appended to metrics_long.csv
  aggregate  metrics_long.csv -> scores_by_platform.csv (+ scores_by_sample.csv), section 7 of the specification

Row conventions of the method h5ad
  iST / hST  rows are a subset of the Raw rows (same obs_names, own obsm['spatial'])
  sST        rows are virtual cells (obs['spot_name'], obs['cell_type']); their obsm['spatial'] is the spot centre, so the
             neighbour graph needs the sidecar table of in-spot positions (--positions: cell id, x, y)

What is computed (metric names as written to the long table)
  A  A1_ARI A1_NMI A2_ASW A3_cLISI A4_isolated_labels A5_TMP A5_MER          (+ A2_ASW_Level2, A5_off_target reported)
  B  B1_MISC B2_MIDC B3_CHAOS B4_PAS B5_local_entropy                          (+ B6_moran_plain reported)
  C  C2_nhood_enrichment C3_hallmark_programs; C1 and C4 are stubs (n/a)       (+ C6_* pathway block, reported)

Use --full-slice with --detail for the complete observation axis and local results.
The historical block mode retains C1 and C4 placeholders.
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib.util
import io
import json
import os
import sys
import tempfile
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn import config_context
from sklearn.metrics import (adjusted_rand_score, normalized_mutual_info_score, pairwise_distances,
                             pairwise_distances_chunked, silhouette_samples)
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import NearestNeighbors
from sklearn.utils import gen_batches
try:                                        # scikit-learn 1.5 moved the chunk-size helper
    from sklearn.utils._chunking import get_chunk_n_rows
except ImportError:
    from sklearn.utils import get_chunk_n_rows
from sklearn.utils.extmath import row_norms

REPO_ROOT = Path(os.environ.get('REVISE_TIER1_PACKAGE_ROOT', Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(REPO_ROOT))          # the repository copy of `revise`, not an installed one

from revise.analysis.biological_metrics import (  # noqa: E402
    _moran_i_for_matrix,
    compute_asw,
    compute_conditional_moran_i,
    compute_local_label_entropy,
    compute_tmp_mer,
    load_marker_map,
    make_cell_type_mean_baseline,
    summarize_conditional_moran_i,
    summarize_tmp_mer,
)
from revise.utils.labels import normalize_cell_type_label  # noqa: E402

# ---------------------------------------------------------------- conventions (specification section 2)
LONG_COLUMNS = ['sample_id', 'modality', 'platform', 'method', 'metric', 'value', 'n_units', 'status', 'note']
LABEL_CANDIDATES = ('revise_Level1', 'Level1', 'cell_type')
SUBTYPE_CANDIDATES = ('revise_Level2', 'Level2', 'SVC_cluster')
REFERENCE_LABEL_CANDIDATES = ('revise_broad', 'Level1', 'Level 1', 'cell_type')
MISSING_LABELS = {'', 'nan', 'NaN', 'None', 'NA', '<NA>'}
HUMAN = {'human', 'homo sapiens', 'homo_sapiens', 'hs', 'hsapiens'}
HALLMARK_GMT = REPO_ROOT / 'reproduce/case/pathway/h.all.v2025.1.Hs.symbols.gmt'
EVALUATOR_HOME = Path.home() / 'Downloads/Pathway_Spatial_Pattern_Evaluation/pathway_evaluator.py'

N_HVG, N_PCS = 2000, 50
# A1: Leiden resolutions scanned on REVISE. The low end (below 0.1) lets slices with few Level1 types reach their
# type count (pilot 2026-12-09: STARmap, 3 types, gave 2 clusters at 0.1, the former minimum).
RESOLUTION_GRID = (0.01, 0.02, 0.03, 0.05, 0.07) + tuple(round(0.1 * i, 1) for i in range(1, 21))
BLOCK_TRIGGER, N_BLOCKS, BLOCK_SIZE = 100_000, 5, 8_000      # large samples: 5 contiguous blocks of 5,000-10,000 units
SPATIAL_K, PAS_K, LISI_K = 6, 10, 90
N_PERMS_NHOOD, N_PERMS_MORAN = 1000, 999
MARKER_TOP_N, MARKER_MIN_PRESENT, MARKER_MAX_CELLS = 10, 2, 2000
AUCELL_MIN_GENES, AUCELL_TOP_FRACTION = 5, 0.05
C6_CONTRAST_GATE = 0.05                                       # README 2.4: Moran's I is forced to 0 below this contrast
NOT_IMPLEMENTED = 'not implemented yet'
C4_METRIC = 'C4_ligand_receptor'
CLUSTER_METRICS = ('A1_ARI', 'A1_NMI', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy')   # recomputed by --cluster-only


@dataclass(frozen=True)
class MetricSpec:
    layer: str
    higher_is_better: bool = True
    bounded: bool = True          # bounded: used as is; unbounded: min-max within a platform (section 7.2)
    scored: bool = True
    log: bool = False             # MER enters the score as log2


METRICS: dict[str, MetricSpec] = {
    'A1_ARI': MetricSpec('A'), 'A1_NMI': MetricSpec('A'), 'A2_ASW': MetricSpec('A'), 'A3_cLISI': MetricSpec('A'),
    'A4_isolated_labels': MetricSpec('A'), 'A5_TMP': MetricSpec('A'),
    'A5_MER': MetricSpec('A', bounded=False, log=True),
    'B1_MISC': MetricSpec('B', bounded=False), 'B2_MIDC': MetricSpec('B', higher_is_better=False, bounded=False),
    'B3_CHAOS': MetricSpec('B', higher_is_better=False, bounded=False),
    'B4_PAS': MetricSpec('B', higher_is_better=False),
    'B5_local_entropy': MetricSpec('B', higher_is_better=False, bounded=False),
    'C1_region_subtypes': MetricSpec('C', bounded=False), 'C2_nhood_enrichment': MetricSpec('C', bounded=False),
    'C3_hallmark_programs': MetricSpec('C', bounded=False), 'C4_ligand_receptor': MetricSpec('C', bounded=False),
    # reported only
    'A1_ARI_kmatched': MetricSpec('A', scored=False), 'A1_NMI_kmatched': MetricSpec('A', scored=False),
    'A2_ASW_Level2': MetricSpec('A', scored=False), 'A5_off_target': MetricSpec('A', False, False, scored=False),
    'B6_moran_plain': MetricSpec('B', bounded=False, scored=False),
    'C6_median_delta_moran': MetricSpec('C', bounded=False, scored=False),
    'C6_frac_restored': MetricSpec('C', scored=False),
    'C6_frac_oversmoothing': MetricSpec('C', higher_is_better=False, scored=False),
}
SCORED = [name for name, spec in METRICS.items() if spec.scored]


@dataclass
class Result:
    value: float = np.nan
    n_units: int = 0
    status: str = 'ok'
    note: str = ''


def na(reason: str, n_units: int = 0) -> Result:
    return Result(np.nan, int(n_units), 'n/a', reason)


def ok(value, n_units: int, note: str = '') -> Result:
    value = float(value)
    if not np.isfinite(value):
        return na('; '.join(x for x in ('value is not finite', note) if x), n_units)
    return Result(value, int(n_units), 'ok', note)


# ---------------------------------------------------------------- inputs
def lognorm(adata: AnnData, scale: str) -> AnnData:
    """Bring X to log1p(normalize_total). scale: counts | normalized (log1p only) | lognorm (untouched)."""
    if scale not in {'counts', 'normalized', 'lognorm'}:
        raise ValueError(f'unknown expression scale: {scale}')
    if scale == 'lognorm':
        return adata
    adata.X = adata.X.astype(np.float32)
    adata.uns.pop('log1p', None)
    if scale == 'counts':
        sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


def resolve_scale(scale: str, modality: str, method: str, adata: AnnData) -> str:
    """auto: counts, except a matrix flagged as logged (uns['log1p']) and the sST reconstruction, which REVISE
    delivers after normalize_total and parent-spot correction but before log1p."""
    if scale != 'auto':
        return scale
    if 'log1p' in adata.uns:
        return 'lognorm'
    if modality == 'sST' and (method == 'REVISE' or 'sst_parent_gene_correction' in adata.uns):
        return 'normalized'
    return 'counts'


def _take(adata: AnnData, index) -> AnnData:
    sub = adata[index]
    return sub.to_memory(copy=True) if adata.isbacked else sub.copy()


def _first_filled(obs: pd.DataFrame, candidates: Sequence[str]) -> str | None:
    return next((c for c in candidates if c in obs.columns and obs[c].notna().any()), None)


def _clean_labels(values: pd.Series) -> pd.Series:
    text = values.astype('string').str.strip()
    return text.mask(text.isin(MISSING_LABELS)).astype(object).where(lambda s: s.notna(), None)


def read_positions(path: str | Path) -> pd.DataFrame:
    """Sidecar of in-spot positions: one row per virtual cell with an id column and x, y. Returned indexed by id."""
    path = Path(path)
    table = pd.read_parquet(path) if path.suffix == '.parquet' else pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",", comment="#", dtype=str)
    lower = {str(c).lower(): c for c in table.columns}
    if 'x' not in lower or 'y' not in lower:
        raise ValueError(f'{path}: position table needs columns x and y, found {list(table.columns)}')
    id_col = next((lower[c] for c in ('cell_id', 'cell', 'obs_name', 'barcode', 'index') if c in lower),
                  next(c for c in table.columns if c not in (lower['x'], lower['y'])))
    out = table.rename(columns={lower['x']: 'x', lower['y']: 'y'}).set_index(id_col)[['x', 'y']].astype(float)
    out.index = out.index.astype(str)
    if not out.index.is_unique:
        raise ValueError(f'{path}: cell ids are not unique')
    return out


def read_gmt(path: str | Path) -> dict[str, list[str]]:
    sets = {}
    with open(path, encoding='utf-8') as handle:
        for line in handle:
            parts = line.rstrip('\n').split('\t')
            if len(parts) >= 3:
                sets[parts[0]] = [g for g in parts[2:] if g]
    return sets


def resolve_gene_sets(species: str, gmt: str | Path | None) -> tuple[dict | None, str]:
    """Hallmark sets for human slices; other species only with an explicit gene-set file."""
    if gmt is not None:
        return read_gmt(gmt), ''
    if str(species).strip().lower() not in HUMAN:
        return None, f'non-human slice ({species}); no gene-set file for this species'
    if not HALLMARK_GMT.exists():
        return None, f'gene-set file not found: {HALLMARK_GMT}'
    return read_gmt(HALLMARK_GMT), ''


def load_pathway_evaluator(path: str | Path | None = None) -> Callable | None:
    """The user's evaluate_pathway_spatial_pattern, imported by path and left unchanged."""
    candidates = [path, os.environ.get('PATHWAY_EVALUATOR'), Path(__file__).with_name('pathway_evaluator.py'),
                  EVALUATOR_HOME]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            spec = importlib.util.spec_from_file_location('pathway_evaluator', candidate)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            return module.evaluate_pathway_spatial_pattern
    return None


def subtype_table(obs: pd.DataFrame) -> pd.DataFrame | None:
    """Level1 / Level2 of the REVISE result, used to fix how many subtypes the other methods get per Level1."""
    l1, l2 = _first_filled(obs, LABEL_CANDIDATES), _first_filled(obs, SUBTYPE_CANDIDATES)
    if l1 is None or l2 is None:
        return None
    table = pd.DataFrame({'l1': _clean_labels(obs[l1]).to_numpy(), 'l2': _clean_labels(obs[l2]).to_numpy()},
                         index=obs.index.astype(str))
    return table.dropna()


# ---------------------------------------------------------------- genes, blocks, embedding, graph
def raw_feature_genes(raw_ln: AnnData, modality: str) -> list[str]:
    base = pd.Index(raw_ln.var_names)
    if modality != 'iST' and raw_ln.n_vars > N_HVG:
        if raw_ln.isbacked:
            raw_ln = raw_ln.to_memory()
        hvg = sc.pp.highly_variable_genes(raw_ln, n_top_genes=N_HVG, flavor='seurat', inplace=False)
        base = base[hvg['highly_variable'].to_numpy()]
    return base.tolist()


def shared_genes(raw_ln: AnnData, method_genes: Iterable[str], others: Sequence[Iterable[str]], modality: str,
                 *, raw_features: Sequence[str] | None = None) -> list:
    """A and B layers: iST panel genes, hST / sST 2,000 HVGs of Raw; then the genes every method of the slice has."""
    base = raw_feature_genes(raw_ln, modality) if raw_features is None else raw_features
    keep = set(map(str, method_genes))
    for other in others:
        keep &= set(map(str, other))
    return [g for g in base if g in keep]


def spatial_blocks(coords: np.ndarray, anchor: np.ndarray, *, trigger: int = BLOCK_TRIGGER, n_blocks: int = N_BLOCKS,
                   block_size: int = BLOCK_SIZE, seed: int = 0) -> list[np.ndarray]:
    """One block with everything, or for samples above `trigger` units the `block_size` units nearest to each of
    `n_blocks` centres. Centres are k-means centres of the Raw coordinates, so every method of a slice is cut in the
    same places."""
    n = len(coords)
    if n <= trigger:
        return [np.arange(n)]
    rng = np.random.default_rng(seed)
    sample = anchor if len(anchor) <= 50_000 else anchor[rng.choice(len(anchor), 50_000, replace=False)]
    centres = KMeans(n_clusters=n_blocks, n_init=3, random_state=seed).fit(sample).cluster_centers_
    size = min(block_size, n)
    return [np.sort(np.argpartition(((coords - c) ** 2).sum(1), size - 1)[:size]) for c in centres]


def pca_embedding(x, seed: int = 0) -> np.ndarray:
    n_comps = min(N_PCS, x.shape[0] - 1, x.shape[1] - 1)
    if n_comps < 1:
        raise ValueError('too few units or genes for PCA')
    if sparse.issparse(x):
        return sc.pp.pca(x.astype(np.float32), n_comps=n_comps, svd_solver='arpack', random_state=seed)
    return PCA(n_components=n_comps, random_state=seed).fit_transform(np.asarray(x, dtype=np.float32))


def knn_graph(coords: np.ndarray, k: int = SPATIAL_K) -> sparse.csr_matrix:
    """Symmetric 0/1 spatial k-nearest-neighbour graph."""
    n = len(coords)
    _, idx = cKDTree(coords).query(coords, k=min(k, n - 1) + 1)
    rows = np.repeat(np.arange(n), idx.shape[1])
    cols = idx.ravel()
    keep = rows != cols
    graph = sparse.csr_matrix((np.ones(keep.sum(), dtype=np.float32), (rows[keep], cols[keep])), shape=(n, n))
    graph = graph.maximum(graph.T)
    graph.data[:] = 1.0
    return graph


# ---------------------------------------------------------------- A layer
def _leiden_graph(emb: np.ndarray, seed: int = 0) -> AnnData:
    tmp = AnnData(obs=pd.DataFrame(index=pd.RangeIndex(len(emb)).astype(str)))
    tmp.obsm['X_pca'] = np.asarray(emb, dtype=np.float32)
    sc.pp.neighbors(tmp, n_neighbors=min(15, len(emb) - 1), use_rep='X_pca', random_state=seed)
    return tmp


def _leiden(tmp: AnnData, resolution: float, seed: int = 0) -> np.ndarray:
    sc.tl.leiden(tmp, resolution=resolution, key_added='c', random_state=seed, flavor='igraph', n_iterations=2,
                 directed=False)
    return tmp.obs['c'].astype(str).to_numpy()


PROTOCOL_GRAPH = ('units with identical embeddings collapsed into one node; kNN graph (n_neighbors=15) of the '
                  'distinct embeddings; remaining connected components joined by the minimum spanning tree of '
                  'their medoids, each link weighted as the weakest kNN edge')


def _minimum_spanning_edges(points: np.ndarray) -> list[tuple[int, int]]:
    """Prim's algorithm on the complete Euclidean graph of `points` (O(m) memory). Ties go to the lower index."""
    points = np.asarray(points, dtype=np.float64)
    m = len(points)
    in_tree = np.zeros(m, dtype=bool)
    in_tree[0] = True
    best = ((points - points[0]) ** 2).sum(axis=1)
    parent = np.zeros(m, dtype=np.int64)
    edges = []
    for _ in range(m - 1):
        best[in_tree] = np.inf
        nxt = int(np.argmin(best))
        edges.append((int(parent[nxt]), nxt))
        in_tree[nxt] = True
        dist = ((points - points[nxt]) ** 2).sum(axis=1)
        closer = (dist < best) & ~in_tree
        best[closer] = dist[closer]
        parent[closer] = nxt
    return edges


def connect_components(tmp: AnnData) -> int:
    """Join the connected components of the neighbour graph of distinct embeddings in place (a safeguard after the
    duplicates are collapsed), so that low Leiden resolutions can merge separate islands. Each component is
    represented by its medoid (the member closest to
    the component centroid); the minimum spanning tree of the medoids adds one link per pair of components it
    joins, weighted as the weakest edge of the kNN graph. Returns the number of components before joining."""
    graph = tmp.obsp['connectivities'].tocsr()
    count, component = sparse.csgraph.connected_components(graph, directed=False)
    if count == 1:
        return 1
    emb = np.asarray(tmp.obsm['X_pca'], dtype=np.float64)
    order = np.argsort(component, kind='stable')
    bounds = np.searchsorted(component[order], np.arange(count + 1))
    medoids = np.empty(count, dtype=np.int64)
    for c in range(count):
        members = order[bounds[c]:bounds[c + 1]]
        points = emb[members]
        medoids[c] = members[np.argmin(((points - points.mean(axis=0)) ** 2).sum(axis=1))]
    edges = np.asarray(_minimum_spanning_edges(emb[medoids]), dtype=np.int64)
    weight = graph.data[graph.data > 0].min() if graph.nnz else 1.0
    rows = np.concatenate([medoids[edges[:, 0]], medoids[edges[:, 1]]])
    cols = np.concatenate([medoids[edges[:, 1]], medoids[edges[:, 0]]])
    links = sparse.csr_matrix((np.full(len(rows), weight, dtype=graph.dtype), (rows, cols)), shape=graph.shape)
    tmp.obsp['connectivities'] = graph.maximum(links).tocsr()
    return count


def _protocol_graph(emb: np.ndarray, seed: int = 0) -> tuple[AnnData | None, np.ndarray, dict]:
    """A1 protocol graph (PROTOCOL_GRAPH). Identical embeddings (type-mean, the virtual cells of one cell type in
    one spot) otherwise form thousands of kNN components that no Leiden resolution can merge. Returns the graph
    of the distinct embeddings (None when fewer than 4), the node of every unit, and a summary."""
    emb = np.asarray(emb, dtype=np.float32)
    _, first, inverse = np.unique(emb, axis=0, return_index=True, return_inverse=True)
    order = np.argsort(first)                          # distinct rows in order of first appearance
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    node = rank[np.asarray(inverse).ravel()]
    info = dict(distinct_embeddings=int(len(order)), graph_components=1)
    if len(order) < 4:
        return None, node, info
    tmp = _leiden_graph(emb[first[order]], seed)
    info['graph_components'] = connect_components(tmp)
    return tmp, node, info


def _protocol_leiden(graph: tuple[AnnData | None, np.ndarray, dict], resolution: float, seed: int = 0) -> np.ndarray:
    tmp, node, _ = graph
    if tmp is None:                                     # fewer than 4 distinct profiles: one cluster each
        return node.astype(str)
    return _leiden(tmp, resolution, seed)[node]


def leiden_at(emb: np.ndarray, resolution: float, seed: int = 0) -> tuple[np.ndarray, dict]:
    """A1 protocol: Leiden at one fixed resolution on the protocol graph. Returns the clusters of all units and
    the graph summary (distinct embeddings, components joined)."""
    graph = _protocol_graph(emb, seed)
    return _protocol_leiden(graph, resolution, seed), graph[2]


def revise_reference_resolution(emb: np.ndarray, labels: np.ndarray, seed: int = 0,
                                grid: Sequence[float] = RESOLUTION_GRID) -> tuple[float, pd.DataFrame]:
    """A1 protocol: the Leiden resolution of `grid` with the highest ARI + NMI on the embedding of the slice's
    selecting method (REVISE unless --resolution-selector names another, e.g. Raw), on the connected graph
    (PROTOCOL_GRAPH). Every method of that slice is then clustered at this one resolution.
    Ties go to the lower resolution (`grid` ascending)."""
    graph = _protocol_graph(emb, seed)
    rows = []
    for resolution in grid:
        clusters = _protocol_leiden(graph, resolution, seed)
        rows.append(dict(resolution=float(resolution), clusters=len(np.unique(clusters)), **graph[2],
                         ARI=adjusted_rand_score(labels, clusters), NMI=normalized_mutual_info_score(labels, clusters)))
    table = pd.DataFrame(rows)
    table['ARI_plus_NMI'] = table['ARI'] + table['NMI']
    best = float(table.loc[table['ARI_plus_NMI'].idxmax(), 'resolution'])
    return best, table


def leiden_to_k(emb: np.ndarray, k: int, seed: int = 0, max_iter: int = 20) -> tuple[np.ndarray, float, int]:
    """Leiden on the embedding graph with bisection on resolution until `k` clusters (closest count otherwise)."""
    tmp = _leiden_graph(emb, seed)
    best: tuple[int, np.ndarray, float] | None = None

    def run(resolution: float) -> int:
        nonlocal best
        labels = _leiden(tmp, resolution, seed)
        found = len(np.unique(labels))
        if best is None or abs(found - k) < abs(best[0] - k):
            best = (found, labels, resolution)
        return found

    lo, hi = 0.0, 1.0
    for _ in range(8):                      # grow the upper bound until it gives at least k clusters
        if run(hi) >= k:
            break
        lo, hi = hi, hi * 2
    for _ in range(max_iter):
        if best[0] == k:
            break
        mid = (lo + hi) / 2
        if run(mid) < k:
            lo = mid
        else:
            hi = mid
    return best[1], best[2], best[0]


def best_clustering(emb: np.ndarray, labels: np.ndarray, k: int, seed: int = 0) -> tuple[np.ndarray, float, float, str]:
    """A1: K-means, GMM (tied covariance) and Leiden, each asked for k clusters; keep the highest ARI + NMI."""
    candidates: dict[str, np.ndarray] = {}
    remarks: list[str] = []
    for name, fit in (
        ('kmeans', lambda: KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(emb)),
        ('gmm', lambda: GaussianMixture(n_components=k, covariance_type='tied', random_state=seed).fit_predict(emb)),
        ('leiden', lambda: leiden_to_k(emb, k, seed)),
    ):
        try:
            out = fit()
            if name == 'leiden':
                out, _, found = out
                if found != k:
                    remarks.append(f'leiden reached {found} clusters')
            candidates[name] = np.asarray(out).astype(str)
        except Exception as exc:  # one failing algorithm must not cost the other two
            remarks.append(f'{name} failed ({type(exc).__name__})')
    if not candidates:
        raise RuntimeError('; '.join(remarks))
    scores = {name: (adjusted_rand_score(labels, c), normalized_mutual_info_score(labels, c))
              for name, c in candidates.items()}
    best = max(scores, key=lambda name: sum(scores[name]))
    note = '; '.join([f'clustering={best}', f'k={k}',
                      'ARI+NMI ' + ' '.join(f'{n}={sum(s):.3f}' for n, s in scores.items()), *remarks])
    return candidates[best], scores[best][0], scores[best][1], note


def scib_metrics_or_none():
    try:
        import scib_metrics
        from scib_metrics.nearest_neighbors import NeighborsResults
        return scib_metrics, NeighborsResults
    except Exception:  # missing package or a broken jax install
        return None


def per_unit_lisi(embedding, labels):
    """Exact neighbors and entropy-weighted inverse Simpson index, following scib-metrics."""
    n = len(labels)
    k = min(n, LISI_K)
    count = k // 3
    nn = NearestNeighbors(n_neighbors=k).fit(embedding)
    result = np.empty(n)
    n_labels = len(np.unique(labels))
    target_entropy = np.log(count)
    for start in range(0, n, 1024):
        stop = min(start + 1024, n)
        distance, index = nn.kneighbors(embedding[start:stop])
        self_edge = index == np.arange(start, stop)[:, None]
        # Include the query as one of k candidates before excluding it, even when distances tie.
        for row in np.flatnonzero(~self_edge.any(axis=1)):
            index[row, -1] = start + row
            distance[row, -1] = 0
            self_edge[row, -1] = True
        distance[self_edge] = np.inf
        distance -= np.min(distance, axis=1, keepdims=True)
        beta = np.ones(stop - start)
        lower, upper = np.zeros_like(beta), np.full_like(beta, np.inf)
        finite_distance = np.where(self_edge, 0, distance)
        for _ in range(51):
            weight = np.exp(-distance * beta[:, None])
            total = weight.sum(axis=1)
            entropy = np.log(total) + beta * (finite_distance * weight).sum(axis=1) / total
            delta = entropy - target_entropy
            if np.all(np.abs(delta) < 1e-5):
                break
            higher = delta >= 1e-5
            smaller = delta <= -1e-5
            lower = np.where(higher, beta, lower)
            upper = np.where(smaller, beta, upper)
            beta = np.where(higher, np.where(np.isfinite(upper), (beta + upper) / 2, beta * 2),
                            np.where(smaller, (beta + lower) / 2, beta))
        probability = weight / total[:, None]
        flat = labels[index] + np.arange(stop - start)[:, None] * n_labels
        by_label = np.bincount(flat.ravel(), weights=probability.ravel(),
                               minlength=(stop - start) * n_labels).reshape(-1, n_labels)
        result[start:stop] = 1 / np.square(by_label).sum(axis=1)
    return result


def subcluster_within_types(emb: np.ndarray, labels: np.ndarray, target: Mapping[str, int], seed: int = 0) -> np.ndarray:
    """Subtypes for methods without their own: Leiden inside each Level1, as many clusters as REVISE has there."""
    out = np.array([f'{label}|0' for label in labels], dtype=object)
    for label in np.unique(labels):
        index = np.where(labels == label)[0]
        k = int(target.get(label, 1))
        if k < 2 or len(index) < max(10, 3 * k):
            continue
        sub, _, _ = leiden_to_k(emb[index], k, seed)
        out[index] = [f'{label}|{s}' for s in sub]
    return out.astype(str)


def reference_markers(reference: AnnData, label_col: str, genes: Sequence[str], *, scale: str = 'counts',
                      seed: int = 0) -> dict[str, list[str]]:
    """Top Wilcoxon genes per Level1 among the shared genes, from at most 2,000 reference cells per type."""
    labels = _clean_labels(reference.obs[label_col]).to_numpy()
    rng = np.random.default_rng(seed)
    picked = []
    for label in pd.unique(labels[pd.notna(labels)]):
        rows = np.where(labels == label)[0]
        if len(rows) >= 3:
            picked.append(rows if len(rows) <= MARKER_MAX_CELLS else rng.choice(rows, MARKER_MAX_CELLS, replace=False))
    if len(picked) < 2:
        return {}
    rows = np.sort(np.concatenate(picked))
    ref = lognorm(_take(reference, rows), scale)
    ref.var_names_make_unique()
    ref = ref[:, [g for g in genes if g in ref.var_names]].copy()
    if ref.n_vars == 0:
        return {}
    ref.obs['_label'] = pd.Categorical([normalize_cell_type_label(v) for v in labels[rows]])
    sc.tl.rank_genes_groups(ref, '_label', method='wilcoxon')
    markers = {}
    for group in ref.obs['_label'].cat.categories:
        table = sc.get.rank_genes_groups_df(ref, group=group)
        markers[str(group)] = table.loc[table['scores'] > 0, 'names'].head(MARKER_TOP_N).astype(str).tolist()
    return markers


def _normalized_raw(raw: AnnData, scale: str, names: pd.Index) -> AnnData:
    materialized = raw.to_memory(copy=True) if raw.isbacked else raw.copy()
    normalized = lognorm(materialized, scale)
    normalized.obs_names = names
    return normalized


class _SliceScoringCache:
    """Share immutable scoring inputs between method processes in one evaluation batch."""

    def __init__(self, directory, raw_path, reference_path, resources):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.raw = self._identity(raw_path)
        self.reference = self._identity(reference_path) if reference_path is not None else None
        self.scorer = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        self.resources = resources

    @staticmethod
    def _identity(path):
        path = Path(path).resolve()
        stat = path.stat()
        return str(path), stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns

    def _path(self, kind, suffix, *inputs):
        identity = json.dumps([self.scorer, sys.executable, kind, inputs], separators=(',', ':'))
        key = hashlib.sha256(identity.encode()).hexdigest()
        return self.directory / f'{kind}-{key}.{suffix}'

    def _publish(self, path, write):
        with tempfile.TemporaryDirectory(dir=self.directory) as directory:
            staged = Path(directory) / path.name
            write(staged)
            staged.replace(path)

    def _json(self, path, build):
        try:
            value = json.loads(path.read_text())
        except (FileNotFoundError, json.JSONDecodeError):
            value = build()
            self._publish(path, lambda staged: staged.write_text(json.dumps(value)))
            print(f'shared cache miss: {path.name}', flush=True)
            return value
        print(f'shared cache hit: {path.name}', flush=True)
        return value

    def normalized_raw(self, raw, scale, names):
        path = self._path('normalized-raw', 'h5ad', self.raw, scale)
        try:
            normalized = sc.read_h5ad(path, backed='r')
        except (OSError, ValueError):
            normalized = _normalized_raw(raw, scale, names)
            self._publish(path, lambda staged: normalized.write_h5ad(staged, convert_strings_to_categoricals=False))
            print(f'shared cache miss: {path.name}', flush=True)
            return normalized
        self.resources.callback(normalized.file.close)
        print(f'shared cache hit: {path.name}', flush=True)
        return normalized

    def features(self, normalized, scale, modality):
        path = self._path('raw-features', 'json', self.raw, scale, modality)
        return self._json(path, lambda: raw_feature_genes(normalized, modality))

    def markers(self, reference, label_col, genes, scale, seed):
        path = self._path('reference-markers', 'json', self.reference, label_col, genes, scale, seed)
        return self._json(path, lambda: reference_markers(reference, label_col, genes, scale=scale, seed=seed))


# ---------------------------------------------------------------- B layer
def chaos_distances(clusters: np.ndarray, coords: np.ndarray) -> np.ndarray:
    spread = coords.std(axis=0)
    z = (coords - coords.mean(axis=0)) / np.where(spread > 0, spread, 1.0)
    distances = np.zeros(len(clusters))
    for cluster in np.unique(clusters):
        mask = cluster == clusters
        points = z[mask]
        if len(points) > 2:
            distances[mask] = cKDTree(points).query(points, k=2)[0][:, 1]
    return distances


def chaos_score(clusters: np.ndarray, coords: np.ndarray) -> float:
    return float(chaos_distances(clusters, coords).mean())


def pas_flags(clusters: np.ndarray, coords: np.ndarray, k: int = PAS_K) -> np.ndarray:
    k = min(k, len(coords) - 1)
    _, idx = cKDTree(coords).query(coords, k=k + 1)
    codes = pd.Categorical(clusters).codes
    return (codes[idx] != codes[:, None]).sum(axis=1) > k / 2


def pas_score(clusters: np.ndarray, coords: np.ndarray, k: int = PAS_K) -> float:
    return float(pas_flags(clusters, coords, k).mean())


def raw_regions(coords: np.ndarray, labels: np.ndarray) -> tuple[np.ndarray, float]:
    labelled = pd.notna(labels) & np.isfinite(coords).all(axis=1)
    zones = np.full(len(labels), None, dtype=object)
    tumour = pd.Series(labels[labelled]).astype('string').str.casefold().isin(['tumor', 'tumour']).to_numpy()
    if not tumour.any() or tumour.all():
        return zones, np.nan
    points, inverse = np.unique(coords[labelled], axis=0, return_inverse=True)
    if len(points) < 2:
        return zones, np.nan
    radius = float(3 * np.median(cKDTree(points).query(points, k=2)[0][:, 1]))
    tree = cKDTree(coords[labelled])
    counts = tree.query_ball_point(coords[labelled], radius, return_length=True)
    target = cKDTree(coords[labelled][tumour]).query_ball_point(coords[labelled], radius, return_length=True)
    fraction = (target - tumour) / np.maximum(counts - 1, 1)
    zones[np.flatnonzero(labelled)[counts > 1]] = np.where(
        fraction > .5, 'tumor', np.where(fraction < .1, 'normal', 'interface'))[counts > 1]
    return zones, radius


def full_slice_neighborhood_enrichment(graph, categories, n_perms, seed):
    """Count directed subtype contacts and reproduce the single-worker label shuffles."""
    if n_perms < 1:
        raise ValueError('Neighborhood enrichment requires at least one permutation')
    codes = categories.codes.astype(np.intp)
    n_types = len(categories.categories)
    starts = np.repeat(np.arange(graph.shape[0], dtype=np.intp), np.diff(graph.indptr))

    def count(labels):
        pairs = labels[starts] * n_types + labels[graph.indices]
        return np.bincount(pairs, minlength=n_types**2).reshape(n_types, n_types)

    observed = count(codes)
    totals = np.zeros(observed.shape, dtype=np.float64)
    squared_totals = np.zeros_like(totals)
    rng = np.random.RandomState(seed)
    for _ in range(n_perms):
        rng.shuffle(codes)
        permuted = count(codes).astype(np.float64)
        totals += permuted
        squared_totals += np.square(permuted)

    # These moments avoid both an observations-by-subtypes array and a permutations-by-pairs array.
    variance = np.maximum(n_perms * squared_totals - np.square(totals), 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        z = (n_perms * observed - totals) / np.sqrt(variance)
    return z, observed


def c1_region_specific_subtypes(labels, subtypes, regions, seed, n_perms=N_PERMS_MORAN):
    if subtypes is None or regions is None:
        return na('needs delivered subtypes and a Raw tumor-region map'), None
    valid = pd.notna(subtypes) & pd.notna(regions)
    valid &= ~pd.Series(subtypes).astype(str).str.endswith('|unassigned').to_numpy()
    if len(np.unique(regions[valid])) < 2:
        return na('fewer than two mapped tissue regions', int(valid.sum())), None
    rng = np.random.default_rng(seed)
    rows = []
    for label in np.unique(labels[valid]):
        mask = valid & (labels == label)
        sub = pd.Categorical(subtypes[mask])
        zone = pd.Categorical(regions[mask])
        ns, nz = len(sub.categories), len(zone.categories)
        if ns < 2 or nz < 2:
            continue
        observed = np.bincount(sub.codes.astype(np.int64) * nz + zone.codes, minlength=ns * nz)
        exceeds = np.zeros_like(observed)
        for _ in range(n_perms):
            permuted = np.bincount(sub.codes.astype(np.int64) * nz + rng.permutation(zone.codes), minlength=ns * nz)
            exceeds += permuted >= observed
        for i, subtype in enumerate(sub.categories):
            for j, region in enumerate(zone.categories):
                k = i * nz + j
                rows.append((label, subtype, region, observed[k], (1 + exceeds[k]) / (1 + n_perms)))
    if not rows:
        return na('no Level1 group with two subtypes and two tissue regions', int(valid.sum())), None
    table = pd.DataFrame(rows, columns=['Level1', 'subtype', 'region', 'count', 'p_value'])
    table['q_value'] = bh_fdr(table['p_value'].to_numpy())
    enriched = table.groupby(['Level1', 'subtype'])['q_value'].min() < .05
    return ok(enriched.mean(), valid.sum(), f'tested subtypes={len(enriched)}; permutations={n_perms}'), table


def native_cellphonedb(block, database, directory, *, threads=1, score_interactions=True):
    """Use the notebook's CellPhoneDB v5 settings without loading the OmicVerse plotting stack."""
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

    call = cpdb_statistical_analysis_method.call
    if threads > 1:
        from tier1_c4_parallel import call_with_seeded_shuffles

        call = call_with_seeded_shuffles

    labels = block.obs['_label']
    valid_labels = labels.value_counts()
    valid_labels = valid_labels.index[valid_labels > int(block.n_obs * .005)]
    selected = block[labels.isin(valid_labels)]
    keep_cells, _ = sc.pp.filter_cells(selected.X, min_genes=200)
    selected = selected[keep_cells]
    if selected.n_obs == 0 or selected.obs['_label'].nunique() < 2:
        raise ValueError('fewer than two groups retained by the CellPhoneDB expression filters')
    keep_genes, _ = sc.pp.filter_genes(selected.X, min_cells=3)
    selected = selected[:, keep_genes]
    if not selected.n_vars:
        raise ValueError('no genes retained by the CellPhoneDB expression filters')
    with tempfile.TemporaryDirectory(dir=directory) as temp:
        counts_path, meta_path = Path(temp) / 'counts.h5ad', Path(temp) / 'meta.tsv'
        AnnData(X=selected.X, obs=pd.DataFrame(index=selected.obs_names),
                var=pd.DataFrame(index=selected.var_names)).write_h5ad(counts_path)
        selected.obs['_label'].rename('cell_type').rename_axis('Cell').to_csv(meta_path, sep='\t')
        results = call(
            cpdb_file_path=str(database), counts_file_path=str(counts_path), meta_file_path=str(meta_path),
            counts_data='hgnc_symbol', output_path=str(directory), score_interactions=score_interactions,
            iterations=1000, threshold=.1, pvalue=.05, debug_seed=42,
            result_precision=3, subsampling=False, threads=threads,
        )
    return results['pvalues'], selected.obs_names


def c4_ligand_receptor(block, labels, graph, database, directory, seed, n_perms=N_PERMS_MORAN, *,
                       native_only=False, threads=1):
    from revise.analysis.advanced.cell_communication import run_cellphonedb_v5

    if database is None:
        return na('no compatible CellPhoneDB resource', len(labels)), None, None
    if len(np.unique(labels)) < 2:
        return na('fewer than two Level1 groups', len(labels)), None, None
    directory.mkdir(parents=True, exist_ok=True)
    def run_native():
        return native_cellphonedb(block, database, directory, threads=threads,
                                  score_interactions=not native_only)

    if native_only:
        table, retained = run_native()
    else:
        retained = None
        try:
            results, _ = run_cellphonedb_v5(
                block, database_path=database, celltype_key='_label', min_cell_fraction=.005,
                min_genes=200, min_cells=3, iterations=1000, threshold=.1, pvalue=.05,
                threads=1, output_dir=directory, cleanup_temp=True)
            table = results['pvalues']
        except ImportError:
            table, retained = run_native()
    if retained is not None:
        mask = block.obs_names.isin(retained)
        labels = labels[mask]
        graph = graph[mask, :][:, mask]
    groups = pd.Categorical(labels)
    group_index = {name: i for i, name in enumerate(groups.categories)}
    pair_cols = [name for name in table if '|' in name
                 and all(group in group_index for group in name.split('|', 1))]
    if not pair_cols:
        return na('CellPhoneDB returned no testable Level1 pairs', len(labels)), None, None
    values = table[pair_cols].apply(pd.to_numeric, errors='coerce')
    hits = values.lt(.05).sum(axis=0).to_numpy()
    pairs = np.asarray([[group_index[g] for g in col.split('|', 1)] for col in pair_cols])
    edge_row, edge_col = graph.nonzero()
    k = len(groups.categories)

    def adjacent(codes):
        contact = np.bincount(codes[edge_row].astype(np.int64) * k + codes[edge_col], minlength=k * k).reshape(k, k)
        return contact[pairs[:, 0], pairs[:, 1]]

    observed = adjacent(groups.codes)
    rng = np.random.default_rng(seed)
    controls = [int(hits[adjacent(rng.permutation(groups.codes)) > 0].sum()) for _ in range(n_perms)]
    pairs_table = pd.DataFrame({'group_pair': pair_cols, 'significant_interactions': hits, 'edges': observed})
    table.to_csv(directory / 'interaction_pvalues.csv', index=False)
    return ok(hits[observed > 0].sum(), len(labels), f'shuffles={n_perms}'), pairs_table, pd.DataFrame({'count': controls})


def score_c4(block, labels, graph, database, detail, seed, n_perms, *, native_only=False, threads=1):
    try:
        result, pairs, shuffles = c4_ligand_receptor(
            block, labels, graph, database, detail / 'cellphonedb', seed, n_perms,
            native_only=native_only, threads=threads)
    except Exception as exc:
        msg = f'CellPhoneDB failed ({type(exc).__name__}: {exc})'
        if native_only and str(exc) not in (
            'fewer than two groups retained by the CellPhoneDB expression filters',
            'no genes retained by the CellPhoneDB expression filters',
        ):
            return Result(np.nan, block.n_obs, 'error', msg)
        return na(msg, block.n_obs)
    for name, table in (('interaction_pairs', pairs), ('interaction_shuffle_counts', shuffles)):
        if table is not None:
            table.to_csv(detail / f'{name}.csv', index=False)
    return result


def rank_aucell(adata: AnnData, gene_sets: Mapping[str, Sequence[str]], seed: int = 0) -> pd.DataFrame:
    """Small rank-based AUCell: per unit the top 5% genes, expressed genes only, recovery-curve area scaled to 0-1.
    Ties are broken by a seeded jitter. One ranking serves all gene sets."""
    n, g = adata.shape
    names = list(gene_sets)
    position = {gene: i for i, gene in enumerate(map(str, adata.var_names))}
    member = np.zeros((g, len(names)), dtype=np.float32)
    for j, name in enumerate(names):
        member[[position[x] for x in set(gene_sets[name]) if x in position], j] = 1.0
    cutoff = min(g, max(1, int(np.ceil(AUCELL_TOP_FRACTION * g))))
    weights = (cutoff - np.arange(cutoff)).astype(np.float32)
    best = np.array([weights[:int(min(size, cutoff))].sum() for size in member.sum(axis=0)], dtype=np.float32)
    rng = np.random.default_rng(seed)
    chunk = max(1, int(2.5e7 // (cutoff * max(1, len(names)))))
    out = np.zeros((n, len(names)), dtype=np.float32)
    for start in range(0, n, chunk):
        part = adata.X[start:start + chunk]
        part = (part.toarray() if sparse.issparse(part) else np.asarray(part)).astype(np.float64)
        jittered = part + rng.random(part.shape) * 1e-9
        top = np.argpartition(-jittered, cutoff - 1, axis=1)[:, :cutoff]
        order = np.argsort(-np.take_along_axis(jittered, top, axis=1), axis=1)
        top = np.take_along_axis(top, order, axis=1)
        hits = member[top] * (np.take_along_axis(part, top, axis=1) > 0)[:, :, None]
        out[start:start + len(part)] = np.einsum('crs,r->cs', hits, weights) / np.where(best > 0, best, 1.0)
    return pd.DataFrame(out, index=adata.obs_names, columns=names)


class AucellError(RuntimeError):
    """The chosen AUCell backend could not score this matrix."""


OMICVERSE_AUC_THRESHOLD, OMICVERSE_SEED = 0.01, 42      # OmicVerse defaults, as in the paper (Fig. 5g/h, Methods)


def aucell_scores(adata: AnnData, gene_sets: Mapping[str, Sequence[str]], backend: str = 'omicverse',
                  seed: int = 0) -> tuple[pd.DataFrame, str]:
    """AUCell score per unit and gene set; sets with fewer than 5 genes present are left out.

    backend 'omicverse' (default) is OmicVerse AUCell with its defaults, the way the paper scored pathways: the
    cut-off is the 1% quantile of detected genes per unit in this matrix, ties follow one seeded gene shuffle. It
    calls ov.single.pathway_aucell, which ranks the matrix once for all sets and gives the same numbers as
    revise.analysis.advanced.aucell.score_gene_set_aucell set by set. A matrix in which (at the 1% quantile) every
    gene is detected has no cut-off below the gene count; OmicVerse stops there, and so does this (AucellError).
    When OmicVerse is not importable the built-in version is used and named in the returned backend text.
    backend 'rank' is rank_aucell above: a fixed top-5% cut-off for every matrix."""
    if backend not in {'rank', 'omicverse'}:
        raise ValueError(f'unknown AUCell backend: {backend}')
    present = set(map(str, adata.var_names))
    usable = {name: [g for g in dict.fromkeys(genes) if g in present] for name, genes in gene_sets.items()}
    usable = {name: genes for name, genes in usable.items() if len(genes) >= AUCELL_MIN_GENES}
    if not usable:
        return pd.DataFrame(index=adata.obs_names), backend
    if backend == 'rank':
        return rank_aucell(adata, usable, seed), 'rank'
    try:
        from revise.analysis.advanced.aucell import _require_omicverse
        omicverse = _require_omicverse()
    except ImportError:
        return rank_aucell(adata, usable, seed), 'rank (OmicVerse not importable)'
    matrix = sparse.csr_matrix(adata.X, dtype=np.float32)       # OmicVerse needs a sparse X
    matrix.eliminate_zeros()
    detected = np.quantile(matrix.getnnz(axis=1), OMICVERSE_AUC_THRESHOLD)
    if int(round(detected)) >= matrix.shape[1]:
        raise AucellError(f'OmicVerse AUCell: at the 1% quantile every one of the {matrix.shape[1]} genes is detected '
                          '(matrix without zeros), so its default cut-off covers every gene')
    slim = AnnData(X=matrix, obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=adata.var_names))
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            omicverse.single.pathway_aucell(slim, list(usable), usable, AUC_threshold=OMICVERSE_AUC_THRESHOLD,
                                            seed=OMICVERSE_SEED)
    except Exception as exc:
        raise AucellError(f'OmicVerse AUCell failed ({type(exc).__name__}: {str(exc)[:90]})') from exc
    scores = pd.DataFrame({name: slim.obs[f'{name}_aucell'].to_numpy(dtype=float) for name in usable},
                          index=adata.obs_names)
    return scores, 'omicverse'


def same_type_graph(graph: sparse.spmatrix, labels: np.ndarray) -> sparse.csr_matrix:
    coo = graph.tocoo()
    keep = labels[coo.row] == labels[coo.col]
    return sparse.csr_matrix((coo.data[keep], (coo.row[keep], coo.col[keep])), shape=coo.shape)


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.empty(len(p))
    q[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    return q


def significant_programs(scores: np.ndarray, labels: np.ndarray, graph: sparse.spmatrix, n_perms: int = N_PERMS_MORAN,
                         seed: int = 0, *, threads: int = 1) -> tuple[int, np.ndarray, np.ndarray]:
    """C3: Moran's I of each program on same-Level1 neighbour pairs; one-sided permutation p with scores shuffled
    inside each Level1 (type means stay, the within-type pattern goes); programs with BH FDR < 0.05 are counted.
    `threads` above 1 scores several of the same seeded shuffles at a time; the counts are unchanged."""
    same = same_type_graph(graph, labels)
    observed = _moran_i_for_matrix(scores, same)
    groups = [np.where(labels == label)[0] for label in np.unique(labels)]
    rng = np.random.default_rng(seed)
    at_least = np.zeros(scores.shape[1])

    def shuffle():                                  # always drawn here, one after another, from the one seeded stream
        perm = np.arange(len(labels))
        for index in groups:
            perm[index] = rng.permutation(index)
        return perm

    def exceeds(perm):
        return np.nan_to_num(_moran_i_for_matrix(scores[perm], same), nan=-np.inf) >= observed - 1e-12

    if threads > 1:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            waiting = deque()
            for _ in range(n_perms):
                waiting.append(pool.submit(exceeds, shuffle()))
                if len(waiting) >= 2 * threads:     # bounds the shuffled copies held in memory
                    at_least += waiting.popleft().result()
            while waiting:
                at_least += waiting.popleft().result()
    else:
        for _ in range(n_perms):
            at_least += exceeds(shuffle())
    p = (at_least + 1) / (n_perms + 1)
    p[~np.isfinite(observed)] = 1.0
    q = bh_fdr(p)
    return int(np.sum(q < 0.05)), observed, q


def gated_pathway_pattern(evaluator: Callable, raw_score, recon_score, coords, raw_coords=None) -> dict:
    """C6 for one pathway. Calls the user's evaluate_pathway_spatial_pattern and then applies the README 2.4 gate that
    the code leaves out: contrast_recon < 0.05 forces the reconstructed Moran's I to 0. With `raw_coords` the two
    sides have different units (sST): each is evaluated on its own graph and the delta is unpaired."""
    if raw_coords is None:
        out = dict(evaluator(raw_score, recon_score, coords, n_spatial_neighbors=SPATIAL_K))
    else:
        raw_side = evaluator(raw_score, raw_score, raw_coords, n_spatial_neighbors=SPATIAL_K)
        out = dict(evaluator(recon_score, recon_score, coords, n_spatial_neighbors=SPATIAL_K))
        out.update({key: raw_side[key] for key in ('moran_i_raw', 'geary_c_raw', 'contrast_raw')})
        out['delta_geary_c'] = out['geary_c_raw'] - out['geary_c_recon']
    out['moran_i_recon_ungated'] = out['moran_i_recon']
    out['gated'] = bool(out['contrast_recon'] < C6_CONTRAST_GATE)
    if out['gated']:
        out['moran_i_recon'] = 0.0
    out['delta_moran_i'] = out['moran_i_recon'] - out['moran_i_raw']
    # README section 5 decision rules
    out['restored'] = bool(out['delta_moran_i'] > 0.60 and out['contrast_recon'] > 0.10
                           and out['pathway_hotspot_pas'] < 0.20)
    out['over_smoothing'] = bool(out['moran_i_recon_ungated'] > 0.80 and out['contrast_recon'] < C6_CONTRAST_GATE)
    return out


def pathway_pattern_block(evaluator: Callable, raw_scores: pd.DataFrame, recon_scores: pd.DataFrame,
                          coords: np.ndarray, raw_coords: np.ndarray | None = None) -> tuple[dict[str, Result], pd.DataFrame]:
    """C6 for one slice: per pathway present on both sides, then the three reported numbers."""
    pathways = [p for p in recon_scores.columns if p in raw_scores.columns]
    n = len(recon_scores)
    rows = []
    for pathway in pathways:
        row = gated_pathway_pattern(evaluator, raw_scores[pathway].to_numpy(), recon_scores[pathway].to_numpy(),
                                    coords, raw_coords)
        rows.append({'pathway': pathway, **row})
    table = pd.DataFrame(rows)
    table = table[np.isfinite(table['delta_moran_i'])] if len(table) else table
    names = ('C6_median_delta_moran', 'C6_frac_restored', 'C6_frac_oversmoothing')
    if table.empty:
        return {name: na('no pathway scored on both Raw and the method', n) for name in names}, table
    note = '; '.join(x for x in (
        'reported only', f'pathways={len(table)}', f'neighbours={SPATIAL_K}',
        f'gate contrast<{C6_CONTRAST_GATE} sets Moran 0 ({int(table["gated"].sum())} gated)',
        '' if raw_coords is None else f'unpaired (Raw {len(raw_scores)} units on their own graph)') if x)
    return {
        names[0]: ok(table['delta_moran_i'].median(), n, note),
        names[1]: ok(table['restored'].mean(), n, note),
        names[2]: ok(table['over_smoothing'].mean(), n, note),
    }, table


# ---------------------------------------------------------------- one block of units
@dataclass
class _Context:
    ab_genes: list
    marker_map: Mapping | None
    marker_note: str
    gene_sets: Mapping | None
    gene_sets_note: str
    evaluator: Callable | None
    has_coords: bool
    coords_note: str
    is_raw: bool
    own_subtype_col: str | None
    subtype_reference: pd.DataFrame | None
    subtype_note: str
    embedding_key: str | None
    aucell_backend: str
    seed: int
    n_perms_nhood: int
    n_perms_moran: int
    detail: Path | None = None
    unit_table: pd.DataFrame | None = None
    cellphonedb: Path | None = None
    full_slice: bool = False
    label_free: bool = False
    defer_c4: bool = False
    reuse_silhouette_distances: bool = False
    exact_threads: int = 1
    cluster_resolution: float | str | None = None   # None: legacy k-matched A1; 'select': choose on this method
    resolution_grid: tuple = RESOLUTION_GRID         # the Leiden resolutions the selecting method scans
    resolution_selector: str = 'REVISE'              # the method the slice resolution is (or was) selected on
    resolution_record: dict | None = None
    cluster_only: bool = False                       # A1 (protocol resolution) and B3-B5 only


def _subtypes(block: AnnData, labels: np.ndarray, emb: np.ndarray | None, ctx: _Context) -> tuple[np.ndarray | None, str]:
    if ctx.own_subtype_col is not None:
        own = _clean_labels(block.obs[ctx.own_subtype_col]).fillna('unassigned').astype(str).to_numpy()
        return np.array([f'{a}|{b}' for a, b in zip(labels, own)]), f'subtypes={ctx.own_subtype_col}'
    if ctx.subtype_reference is None:
        return None, ctx.subtype_note
    if emb is None:
        return None, 'no embedding for sub-clustering'
    reference = ctx.subtype_reference
    if block.obs_names.isin(reference.index).all():           # same units: count the REVISE subtypes among them
        reference = reference.loc[block.obs_names]
    target = reference.groupby('l1')['l2'].nunique().to_dict()
    return subcluster_within_types(emb, labels, target, ctx.seed), 'subtypes=Leiden within Level1, REVISE counts'


def _reduce_silhouettes(distances: np.ndarray, start: int, groups) -> None:
    """Score one chunk of distance rows for every label set, with scikit-learn's own reduction arithmetic."""
    end = start + len(distances)
    for codes, sizes, scores in groups:
        group_distances = np.empty((len(distances), len(sizes)), dtype=distances.dtype)
        for i, row in enumerate(distances):
            group_distances[i] = np.bincount(codes, weights=row, minlength=len(sizes))
        own = (np.arange(len(distances)), codes[start:end])
        within = group_distances[own]
        group_distances[own] = np.inf
        group_distances /= sizes
        nearest = group_distances.min(axis=1)
        with np.errstate(divide='ignore', invalid='ignore'):
            within /= sizes[codes[start:end]] - 1
            scores[start:end] = np.nan_to_num((nearest - within) / np.maximum(within, nearest))


def _threaded_silhouettes(embedding: np.ndarray, norms: np.ndarray, groups, threads: int) -> bool:
    """Fill `groups` from the row chunks scikit-learn would stream, several chunks at a time.

    Every chunk has the rows, distance call, BLAS thread setting, zeroed diagonal and reduction of the single
    stream, so only the order in which chunks finish changes. (One BLAS thread per chunk would be faster but
    changes the last bit of some distances on the QZ OpenBLAS.) Three chunks are then recomputed on their own and
    their distances must match bit for bit; False tells the caller to use the single stream."""
    n = len(embedding)
    with config_context(working_memory=128):
        batches = list(gen_batches(n, get_chunk_n_rows(row_bytes=8 * n, max_n_rows=n)))
    checks = sorted({0, len(batches) // 2, len(batches) - 1})
    digests = {}

    def chunk_distances(batch):
        rows = embedding if batch.start == 0 and batch.stop == n else embedding[batch]
        distances = pairwise_distances(rows, embedding, metric='euclidean', Y_norm_squared=norms)
        distances.flat[batch.start::n + 1] = 0
        return distances

    def score(position):
        batch = batches[position]
        with config_context(assume_finite=True):     # the same finite matrix is otherwise rescanned for every chunk
            distances = chunk_distances(batch)
        if position in checks:
            digests[position] = hashlib.sha256(distances).digest()
        _reduce_silhouettes(distances, batch.start, groups)

    with ThreadPoolExecutor(max_workers=threads) as pool:
        for _ in pool.map(score, range(len(batches))):
            pass
    return all(hashlib.sha256(chunk_distances(batches[position])).digest() == digests[position]
               for position in checks)


def exact_silhouettes(embedding: np.ndarray, labels: np.ndarray,
                     subtypes: np.ndarray | None = None, *, threads: int = 1) -> tuple[np.ndarray, ...]:
    """Reuse exact row norms and, when possible, one distance stream for both levels.

    `threads` above 1 scores the same row chunks concurrently and returns the same values."""
    embedding = embedding.astype(float, copy=False)
    norms = row_norms(embedding, squared=True)
    level1 = np.unique(labels, return_inverse=True)[1]
    level2 = None if subtypes is None else np.unique(subtypes, return_inverse=True)[1]
    same_levels = level2 is not None and np.array_equal(level1, level2)
    if threads > 1:                                 # the array is passed as it is: its layout decides the BLAS call
        groups = [(codes, np.bincount(codes), np.empty(len(codes)))
                  for codes in ((level1,) if level2 is None or same_levels else (level1, level2))]
        if _threaded_silhouettes(embedding, norms, groups, threads):
            scores = tuple(group[2] for group in groups)
            return scores * 2 if same_levels else scores
        print('threaded silhouettes differed from a repeated chunk; using the single stream', flush=True)
    with config_context(working_memory=128):
        if subtypes is None:
            return (silhouette_samples(embedding, labels, Y_norm_squared=norms),)
        if same_levels:
            scores = silhouette_samples(embedding, level1, Y_norm_squared=norms)
            return scores, scores
        groups = [(codes, np.bincount(codes), np.empty(len(codes))) for codes in (level1, level2)]
        start = 0
        for distances in pairwise_distances_chunked(embedding, Y_norm_squared=norms):
            _reduce_silhouettes(distances, start, groups)
            start += len(distances)
    return groups[0][2], groups[1][2]


def _block_metrics(block: AnnData, raw_block: AnnData | None, paired: bool, ctx: _Context) -> dict[str, Result]:
    """All metrics on one set of units. `block`: log-normalised, every gene of the method, obs['_label'],
    obsm['spatial'] when positions are usable. `raw_block`: log-normalised Raw units for C6."""
    res: dict[str, Result] = {}
    n = block.n_obs
    labels = block.obs['_label'].astype(str).to_numpy()
    units = ctx.unit_table
    index = block.obs_names
    shared_scores = {}
    subtype_result = None

    def save_detail(name, table):
        if ctx.detail is not None and table is not None:
            table.to_csv(ctx.detail / f'{name}.csv', index=False)

    def silhouette(col):
        if units is None:
            return compute_asw(slim, col, 'X_pca')
        labels = slim.obs[col].astype(str).to_numpy()
        if not 2 <= len(np.unique(labels)) < n:
            return np.nan
        if col in shared_scores:
            scores = shared_scores[col]
        elif ctx.reuse_silhouette_distances or ctx.exact_threads > 1:
            scores, = exact_silhouettes(emb, labels, threads=ctx.exact_threads)
        else:
            with config_context(working_memory=128):
                scores = silhouette_samples(emb.astype(float, copy=False), labels)
        units.loc[index, f'silhouette{col}'] = scores
        return scores.mean()

    def spatial_cluster_metrics(clusters):
        """B3-B5 on the A1 clustering."""
        names = ('B3_CHAOS', 'B4_PAS', 'B5_local_entropy')
        if not ctx.has_coords:
            return {name: na(ctx.coords_note, n) for name in names}
        if clusters is None:
            return {name: na('needs the A1 clustering', n) for name in names}
        coords = np.asarray(block.obsm['spatial'], dtype=float)[:, :2]
        if 'spatial_connectivities' not in slim.obsp:
            slim.obsp['spatial_connectivities'] = knn_graph(coords)
        slim.obs['_cluster'] = clusters
        distances, flags = chaos_distances(clusters, coords), pas_flags(clusters, coords)
        local_entropy, entropy = compute_local_label_entropy(slim, '_cluster', normalize=False)
        if units is not None:
            units.loc[index, 'same_cluster_distance'] = distances
            units.loc[index, 'pas_flag'] = flags.astype(int)
            units.loc[index, 'local_entropy'] = local_entropy['local_label_entropy'].to_numpy()
        return {'B3_CHAOS': ok(distances.mean(), n), 'B4_PAS': ok(flags.mean(), n, f'neighbours={min(PAS_K, n - 1)}'),
                'B5_local_entropy': ok(entropy['local_label_entropy_mean'].iloc[0], n, f'neighbours={SPATIAL_K}; nats')}

    def label_free_clusters():
        """Label-free methods (no Level1): B3-B5 on Leiden at the slice's protocol resolution."""
        if not ctx.label_free or emb is None or ctx.cluster_resolution in (None, 'select'):
            return None
        return leiden_at(emb, float(ctx.cluster_resolution), ctx.seed)[0]

    def cluster_metrics(clusters):
        """--cluster-only: A1 at the protocol resolution and B3-B5 of that clustering."""
        if units is not None and clusters is not None:
            units.loc[index, 'cluster'] = clusters
        out = {name: res[name] for name in ('A1_ARI', 'A1_NMI')}
        out.update(spatial_cluster_metrics(clusters))
        return out

    if ctx.full_slice:
        res['C1_region_subtypes'] = na('needs coordinates and delivered subtypes', n)
        res['C4_ligand_receptor'] = na('needs coordinates and a compatible CellPhoneDB resource', n)
    k = len(np.unique(labels))
    slim = AnnData(obs=block.obs[['_label']].copy())

    ab = block[:, ctx.ab_genes].copy() if len(ctx.ab_genes) >= 2 and ctx.embedding_key is None else None
    emb, emb_note = None, 'fewer than 2 shared genes'
    try:
        if ctx.embedding_key is not None:
            emb = np.asarray(block.obsm[ctx.embedding_key], dtype=np.float32)[:, :N_PCS]
        elif ab is not None:
            emb = pca_embedding(ab.X, ctx.seed)
    except Exception as exc:
        emb_note = f'embedding failed ({type(exc).__name__}: {exc})'

    # ---- A1-A4: embedding metrics
    clusters = None
    if emb is not None:
        slim.obsm['X_pca'] = emb
    embedding_metrics = ('A1_ARI', 'A1_NMI', 'A2_ASW', 'A3_cLISI', 'A4_isolated_labels',
                         'A1_ARI_kmatched', 'A1_NMI_kmatched')
    if emb is None or k < 2:
        reason = emb_note if emb is None else 'fewer than 2 Level1 types'
        res.update({name: na(reason, n) for name in embedding_metrics})
        if ctx.cluster_only:
            return cluster_metrics(label_free_clusters())
    else:
        if ctx.cluster_resolution is None:
            try:
                clusters, ari, nmi, note = best_clustering(emb, labels, k, ctx.seed)
                res['A1_ARI'], res['A1_NMI'] = ok(ari, n, note), ok(nmi, n, note)
            except Exception as exc:
                res['A1_ARI'] = res['A1_NMI'] = na(f'clustering failed ({exc})', n)
            # legacy protocol: A1 itself is the k-matched clustering
            res['A1_ARI_kmatched'], res['A1_NMI_kmatched'] = res['A1_ARI'], res['A1_NMI']
        else:
            try:
                resolution = ctx.cluster_resolution
                if resolution == 'select':
                    resolution, grid = revise_reference_resolution(emb, labels, ctx.seed, ctx.resolution_grid)
                    save_detail('resolution_grid', grid)
                    chosen = grid.loc[grid['resolution'] == resolution].iloc[0]
                    ctx.resolution_record = dict(resolution=resolution, level1_types=k, clusters=int(chosen['clusters']),
                                                 distinct_embeddings=int(chosen['distinct_embeddings']),
                                                 graph_components=int(chosen['graph_components']), n_units=n,
                                                 seed=ctx.seed, grid=list(ctx.resolution_grid), graph=PROTOCOL_GRAPH,
                                                 selection=f'max ARI+NMI on {ctx.resolution_selector}')
                clusters, graph = leiden_at(emb, float(resolution), ctx.seed)
                note = (f'clustering=leiden; resolution={float(resolution):g} selected on {ctx.resolution_selector}; '
                        f'clusters={len(np.unique(clusters))}; k={k}; distinct embeddings={graph["distinct_embeddings"]}; '
                        f'kNN components={graph["graph_components"]}')
                res['A1_ARI'] = ok(adjusted_rand_score(labels, clusters), n, note)
                res['A1_NMI'] = ok(normalized_mutual_info_score(labels, clusters), n, note)
            except Exception as exc:
                res['A1_ARI'] = res['A1_NMI'] = na(f'clustering failed ({exc})', n)
            if not ctx.cluster_only:
                try:
                    _, ari_k, nmi_k, note_k = best_clustering(emb, labels, k, ctx.seed)
                    res['A1_ARI_kmatched'], res['A1_NMI_kmatched'] = ok(ari_k, n, note_k), ok(nmi_k, n, note_k)
                except Exception as exc:
                    res['A1_ARI_kmatched'] = res['A1_NMI_kmatched'] = na(f'clustering failed ({exc})', n)
        if ctx.cluster_only:
            return cluster_metrics(clusters)
        if ctx.reuse_silhouette_distances and units is not None and not ctx.label_free and k < n:
            subtype_result = _subtypes(block, labels, emb, ctx)
            labels_level2 = subtype_result[0]
            if labels_level2 is not None and 2 <= len(np.unique(labels_level2)) < n:
                print('computing exact Level1 and Level2 silhouettes from shared distances', flush=True)
                shared_scores['_label'], shared_scores['_subtype'] = exact_silhouettes(
                    emb, labels, labels_level2, threads=ctx.exact_threads)
        if ctx.full_slice and '_label' not in shared_scores:
            print('computing exact Level1 silhouettes', flush=True)
        res['A2_ASW'] = ok(silhouette('_label'), n)
        if ctx.full_slice and units is not None and res['A2_ASW'].status == 'ok':
            # With one batch every type is isolated. Reuse the exact silhouettes instead of recomputing them.
            scaled = (units.loc[index, 'silhouette_label'].to_numpy() + 1) / 2
            by_label = pd.DataFrame({'Level1': labels, 'isolated_label_score': scaled})
            by_label = by_label.groupby('Level1', as_index=False).mean()
            res['A4_isolated_labels'] = ok(by_label['isolated_label_score'].mean(), n, 'single-batch macro silhouette')
            save_detail('isolated_labels', by_label)
        else:
            res['A4_isolated_labels'] = na('no per-unit silhouette', n)
        module_info = None if ctx.full_slice else scib_metrics_or_none()
        codes = pd.Categorical(labels).codes
        if ctx.full_slice:
            try:
                print('computing exact cLISI neighbors', flush=True)
                lisi = per_unit_lisi(emb, codes.astype(np.int64))
                if units is not None:
                    units.loc[index, 'clisi'] = (k - lisi) / (k - 1)
                res['A3_cLISI'] = ok((k - np.nanmedian(lisi)) / (k - 1), n,
                                    f'exact neighbors={min(LISI_K, n)}; entropy-weighted')
            except Exception as exc:
                res['A3_cLISI'] = na(f'cLISI failed ({type(exc).__name__}: {exc})', n)
        elif module_info is None:
            res['A3_cLISI'] = res['A4_isolated_labels'] = na('scib-metrics not importable', n)
        else:
            module, neighbors_results = module_info
            try:
                dist, idx = NearestNeighbors(n_neighbors=min(LISI_K, n)).fit(emb).kneighbors(emb)
                res['A3_cLISI'] = ok(module.clisi_knn(neighbors_results(indices=idx, distances=dist), codes), n,
                                     f'neighbours={idx.shape[1]}')
            except Exception as exc:
                res['A3_cLISI'] = na(f'scib-metrics clisi_knn failed ({exc})', n)
            try:
                res['A4_isolated_labels'] = ok(module.isolated_labels(emb, codes, np.zeros(n, dtype=int)), n,
                                               'one batch: every Level1 counts as isolated')
            except Exception as exc:
                res['A4_isolated_labels'] = na(f'scib-metrics isolated_labels failed ({exc})', n)

    if ctx.label_free and emb is not None and ctx.cluster_resolution not in (None, 'select'):
        clusters = label_free_clusters()
    elif ctx.label_free and emb is not None:
        latent = AnnData(obs=slim.obs.copy(), obsm={'X_pca': emb})
        sc.pp.neighbors(latent, use_rep='X_pca', random_state=ctx.seed)
        sc.tl.leiden(latent, resolution=1, random_state=ctx.seed, flavor='igraph', n_iterations=2, directed=False)
        clusters = latent.obs['leiden'].cat.codes.to_numpy()
    if subtype_result is None:
        subtype_result = (None, 'no Level1 labels') if ctx.label_free else _subtypes(block, labels, emb, ctx)
    subtypes, subtype_note = subtype_result
    if units is not None:
        if clusters is not None:
            units.loc[index, 'cluster'] = clusters
        if subtypes is not None:
            units.loc[index, 'subtype'] = subtypes
    if subtypes is None or emb is None or len(np.unique(subtypes)) < 2:
        res['A2_ASW_Level2'] = na(subtype_note if subtypes is None else 'no embedding or fewer than 2 subtypes', n)
    else:
        slim.obs['_subtype'] = pd.Categorical(subtypes)
        res['A2_ASW_Level2'] = ok(silhouette('_subtype'), n, f'reported only; {subtype_note}')

    # ---- A5: marker purity on the shared genes
    marker_metrics = ('A5_TMP', 'A5_MER', 'A5_off_target')
    if ab is None or ctx.marker_map is None:
        res.update({name: na('fewer than 2 shared genes' if ab is None else ctx.marker_note, n) for name in marker_metrics})
    else:
        per_type, _ = compute_tmp_mer(ab, '_label', marker_map=ctx.marker_map)
        save_detail('marker_purity_by_type', per_type)
        usable = per_type[(per_type['metric_status'] == 'ok') & (per_type['n_on_markers_used'] >= MARKER_MIN_PRESENT)]
        if usable.empty:
            res.update({name: na(f'no Level1 type with at least {MARKER_MIN_PRESENT} markers present', n)
                        for name in marker_metrics})
        else:
            summary = summarize_tmp_mer(usable).iloc[0]
            note = f'{ctx.marker_note}; types scored={len(usable)}/{k}'
            res['A5_TMP'] = ok(summary['TMP_macro'], n, note)
            res['A5_MER'] = ok(summary['MER_macro'], n, note)
            res['A5_off_target'] = ok(summary['off_target_contamination_macro'], n, f'reported only; {note}')

    # ---- everything below needs positions
    spatial_metrics = ('B1_MISC', 'B2_MIDC', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy', 'B6_moran_plain',
                       'C2_nhood_enrichment', 'C3_hallmark_programs',
                       'C6_median_delta_moran', 'C6_frac_restored', 'C6_frac_oversmoothing')
    if not ctx.has_coords:
        res.update({name: na(ctx.coords_note, n) for name in spatial_metrics})
        return res
    coords = np.asarray(block.obsm['spatial'], dtype=float)[:, :2]
    graph = knn_graph(coords)
    slim.obsp['spatial_connectivities'] = graph

    if ctx.full_slice and not ctx.label_free and ctx.embedding_key is None:
        print('computing regional and interaction statistics', flush=True)
        region = units.loc[index, 'region'].to_numpy() if units is not None else None
        res['C1_region_subtypes'], enrichment = c1_region_specific_subtypes(
            labels, subtypes, region, ctx.seed, ctx.n_perms_moran)
        save_detail('region_enrichment', enrichment)
        if ctx.cellphonedb is not None and ctx.detail is not None:
            if ctx.defer_c4:
                res[C4_METRIC] = Result(np.nan, n, 'pending', 'awaiting separate CellPhoneDB pass')
            else:
                res[C4_METRIC] = score_c4(
                    block, labels, graph, ctx.cellphonedb, ctx.detail, ctx.seed, ctx.n_perms_moran)

    # ---- B1, B2 (and B6 reported): Moran's I of the shared genes
    if ab is None:
        res.update({name: na('fewer than 2 shared genes', n) for name in ('B1_MISC', 'B2_MIDC', 'B6_moran_plain')})
    else:
        ab.obsp['spatial_connectivities'] = graph
        moran = compute_conditional_moran_i(ab, cell_type_col='_label', normalize=False, log1p=False)
        save_detail('conditional_moran_by_gene', moran)
        summary = summarize_conditional_moran_i(moran).iloc[0]
        note = f'genes={len(moran)}; neighbours={SPATIAL_K}'
        res['B1_MISC'] = ok(summary['MISC_median'], n, note) if moran['n_same_edges'].iloc[0] and not ctx.label_free else \
            na('no same-type neighbour pairs', n)
        res['B2_MIDC'] = ok(summary['MIDC_median'], n, note) if moran['n_diff_edges'].iloc[0] else \
            na('no cross-type neighbour pairs', n)
        res['B6_moran_plain'] = ok(np.nanmedian(_moran_i_for_matrix(ab.X, graph)), n, f'reported only; {note}')

    # ---- B3-B5: the clustering chosen in A1
    res.update(spatial_cluster_metrics(clusters))

    # ---- C2: neighbourhood enrichment between subtypes
    if subtypes is None or len(np.unique(subtypes)) < 2:
        res['C2_nhood_enrichment'] = na(subtype_note if subtypes is None else 'fewer than 2 subtypes', n)
    else:
        try:
            categories = pd.Categorical(subtypes)
            if ctx.full_slice:
                z, contacts = full_slice_neighborhood_enrichment(graph, categories, ctx.n_perms_nhood, ctx.seed)
            else:
                import squidpy as sq
                slim.obs['_subtype'] = categories
                z, contacts = sq.gr.nhood_enrichment(slim, cluster_key='_subtype', n_perms=ctx.n_perms_nhood,
                                                    seed=ctx.seed, copy=True, show_progress_bar=False)
            left, right = np.triu_indices(len(z), k=1)
            save_detail('neighborhood_pairs', pd.DataFrame({
                'subtype_a': categories.categories[left], 'subtype_b': categories.categories[right],
                'z_score': z[left, right], 'contacts': contacts[left, right]}))
            pairs = np.nan_to_num(np.asarray(z)[left, right])
            res['C2_nhood_enrichment'] = ok(np.mean(np.abs(pairs) > 2), n,
                                            f'{subtype_note}; pairs={len(pairs)}; perms={ctx.n_perms_nhood}')
        except ImportError:
            res['C2_nhood_enrichment'] = na('squidpy not importable', n)

    # ---- C3 and C6: gene-set programs (every gene of the method)
    pathway_metrics = ('C3_hallmark_programs', 'C6_median_delta_moran', 'C6_frac_restored', 'C6_frac_oversmoothing')
    if ctx.embedding_key is not None:
        res.update({name: na('latent-only method', n) for name in pathway_metrics})
        return res
    if ctx.gene_sets is None:
        res.update({name: na(ctx.gene_sets_note, n) for name in pathway_metrics})
        return res
    try:
        scores, backend = aucell_scores(block, ctx.gene_sets, ctx.aucell_backend, ctx.seed)
    except AucellError as exc:
        res.update({name: na(str(exc), n) for name in pathway_metrics})
        return res
    if scores.shape[1] == 0:
        res.update({name: na(f'no gene set with at least {AUCELL_MIN_GENES} genes present', n)
                    for name in pathway_metrics})
        return res
    save_detail('pathway_scores', scores.rename_axis('unit_id').reset_index())
    count, program_moran, program_q = significant_programs(
        scores.to_numpy(dtype=float), labels, graph, ctx.n_perms_moran, ctx.seed, threads=ctx.exact_threads)
    if ctx.label_free:
        gene_sets_note = 'ordinary Moran I on a label-free spatial graph'
    else:
        gene_sets_note = 'Moran I on same-Level1 edges'
    save_detail('pathway_statistics', pd.DataFrame({
        'program': scores.columns, 'moran_i': program_moran, 'q_value': program_q}))
    res['C3_hallmark_programs'] = ok(count, n, f'programs scored={scores.shape[1]}; AUCell={backend}; '
                                               f'perms={ctx.n_perms_moran}; {gene_sets_note}; FDR<0.05')
    c6 = pathway_metrics[1:]
    if ctx.is_raw:
        res.update({name: na('Raw is the side every method is compared with', n) for name in c6})
    elif ctx.evaluator is None:
        res.update({name: na('pathway_evaluator.py not found', n) for name in c6})
    elif raw_block is None or raw_block.n_obs < 4:
        res.update({name: na('no Raw units to compare with', n) for name in c6})
    else:
        try:
            raw_scores, _ = aucell_scores(raw_block, ctx.gene_sets, ctx.aucell_backend, ctx.seed)
        except AucellError as exc:
            res.update({name: na(f'Raw side: {exc}', n) for name in c6})
            return res
        if paired:
            shared = block.obs_names[block.obs_names.isin(raw_block.obs_names)]
            position = block.obs_names.get_indexer(shared)
            c6_res, _ = pathway_pattern_block(ctx.evaluator, raw_scores.loc[shared], scores.loc[shared], coords[position])
        else:
            c6_res, _ = pathway_pattern_block(ctx.evaluator, raw_scores, scores, coords,
                                              np.asarray(raw_block.obsm['spatial'], dtype=float)[:, :2])
        for name in c6:
            c6_res[name].note += f'; AUCell={backend}'
        res.update(c6_res)
    return res


# ---------------------------------------------------------------- one slice x one method
def compute_slice_metrics(
    raw: AnnData,
    method_adata: AnnData | None = None,
    *,
    sample_id: str,
    modality: str,
    platform: str,
    method: str,
    positions: pd.DataFrame | None = None,
    other_gene_axes: Sequence[Iterable[str]] = (),
    scale: str = 'auto',
    raw_scale: str = 'auto',
    label_col: str | None = None,
    subtype_col: str | None = None,
    subtype_reference: pd.DataFrame | None = None,
    units_from: Iterable[str] | None = None,
    embedding_key: str | None = None,
    marker_map: Mapping[str, Sequence[str]] | None = None,
    reference: AnnData | None = None,
    reference_label_col: str | None = None,
    reference_scale: str = 'counts',
    gene_sets: Mapping[str, Sequence[str]] | None = None,
    gene_sets_note: str = 'no gene sets given',
    pathway_evaluator: Callable | None = None,
    aucell_backend: str = 'omicverse',
    seed: int = 0,
    block_trigger: int = BLOCK_TRIGGER,
    n_blocks: int = N_BLOCKS,
    block_size: int = BLOCK_SIZE,
    n_perms_nhood: int = N_PERMS_NHOOD,
    n_perms_moran: int = N_PERMS_MORAN,
    full_slice: bool = False,
    detail: Path | None = None,
    cellphonedb: Path | None = None,
    defer_c4: bool = False,
    c4_only: bool = False,
    c4_threads: int = 1,
    shared_cache: _SliceScoringCache | None = None,
    reuse_silhouette_distances: bool = False,
    exact_threads: int = 1,
    cluster_resolution: float | str | None = None,
    resolution_out: str | Path | None = None,
    cluster_only: bool = False,
    resolution_grid: Sequence[float] | None = None,
    resolution_selector: str | None = None,
) -> pd.DataFrame:
    """Long-table rows (LONG_COLUMNS) of every metric for one slice and one method.

    `raw` is the delivered raw.h5ad. `method_adata` is the h5ad of the method; leave it out for method 'Raw' and for
    'type-mean' (each Raw unit replaced by the mean Raw profile of its Level1, then normalised like any method).
    """
    if modality not in {'iST', 'hST', 'sST'}:
        raise ValueError(f'modality must be iST, hST or sST, not {modality!r}')
    if method_adata is None and method not in {'Raw', 'type-mean'}:
        raise ValueError(f'method {method!r} needs its h5ad')
    if (defer_c4 or c4_only) and (not full_slice or detail is None):
        raise ValueError('separate C4 passes require full-slice mode and a detail directory')
    if c4_only and (defer_c4 or c4_threads < 1):
        raise ValueError('C4-only mode requires a positive process count and cannot be deferred')
    if cluster_only and (c4_only or defer_c4 or not full_slice or detail is None or cluster_resolution is None):
        raise ValueError('cluster-only mode needs full-slice mode, a detail directory and the A1 resolution protocol')
    source = raw if method_adata is None else method_adata
    is_raw = method == 'Raw'

    def rows(results: Mapping[str, Result]) -> pd.DataFrame:
        results = dict(results)
        for name in () if cluster_only else ('C1_region_subtypes', 'C4_ligand_receptor'):
            results.setdefault(name, na('full-slice metric requires eligible inputs' if full_slice else NOT_IMPLEMENTED))
        if units is not None:
            units['local_results_available'] = ''
            for column in ('silhouette_label', 'silhouette_subtype', 'clisi', 'same_cluster_distance', 'pas_flag', 'local_entropy'):
                if column in units:
                    present = units[column].notna()
                    units.loc[present, 'local_results_available'] += column + ';'
            units.rename_axis('unit_id').to_csv(detail / 'units.csv')
        return pd.DataFrame([{'sample_id': sample_id, 'modality': modality, 'platform': platform, 'method': method,
                              'metric': name, 'value': results[name].value, 'n_units': results[name].n_units,
                              'status': results[name].status, 'note': results[name].note}
                             for name in ((C4_METRIC,) if c4_only else CLUSTER_METRICS if cluster_only else METRICS)],
                            columns=LONG_COLUMNS)

    units = None
    if detail is not None:
        if not full_slice:
            raise ValueError('per-unit details require full-slice mode')
        detail.mkdir(parents=True, exist_ok=True)
    if detail is not None and not c4_only:
        units = pd.DataFrame(index=pd.Index(source.obs_names.astype(str)))
        units['Level1'] = None
        units['coordinate_source'] = 'unavailable'
        units['region'] = None
        units['included'] = False
        units['exclusion_reason'] = 'missing Level1'
        units['parent_spot'] = source.obs['spot_name'].astype(str).to_numpy() if 'spot_name' in source.obs else None
        units['raw_id'] = units.index.where(units.index.isin(raw.obs_names), None)
        units['unit_type'] = ('virtual_cell' if 'spot_name' in source.obs else
                              {'iST': 'cell', 'hST': 'spatial_unit', 'sST': 'spot'}[modality])
        if 'spatial' in source.obsm:
            units[['x', 'y']] = np.asarray(source.obsm['spatial'])[:, :2]
            units['coordinate_source'] = 'delivered'
        if positions is not None:
            units[['x', 'y']] = positions.reindex(units.index)[['x', 'y']]
            units['coordinate_source'] = 'position_sidecar'

    # labels: the method's own Level1, else (iST / hST) the Raw label of the same unit
    names = pd.Index(source.obs_names.astype(str))
    raw_names = pd.Index(raw.obs_names.astype(str))
    raw_label_col = _first_filled(raw.obs, (label_col,) if label_col and label_col in raw.obs else LABEL_CANDIDATES)
    own = label_col if label_col and label_col in source.obs else _first_filled(source.obs, LABEL_CANDIDATES)
    if own is not None:
        labels = pd.Series(_clean_labels(source.obs[own]).to_numpy(), index=names)
    elif raw_label_col is not None and names.isin(raw_names).all():
        labels = pd.Series(_clean_labels(raw.obs[raw_label_col]).to_numpy(), index=raw_names).reindex(names)
    elif full_slice:
        labels = pd.Series(None, index=names, dtype=object)
    else:
        return rows({name: na('no Level1 labels in the method or in Raw') for name in METRICS})
    label_free = full_slice and method not in {'Raw', 'REVISE', 'type-mean'} and labels.notna().sum() == 0
    valid = np.ones(len(labels), dtype=bool) if label_free else labels.notna().to_numpy()
    if units_from is not None:
        valid &= names.isin(pd.Index(list(units_from)).astype(str))
    if units is not None:
        units['Level1'] = labels
        units['included'] = valid if valid.sum() >= 10 else False
        units['exclusion_reason'] = np.where(valid, '' if valid.sum() >= 10 else 'fewer than 10 eligible units',
                                             np.where(labels.notna(), 'outside matched unit set', 'missing Level1'))
    valid = np.where(valid)[0]
    if len(valid) < 10:
        return rows({name: na('fewer than 10 labelled units', len(valid)) for name in METRICS})

    # positions: the sidecar when given, otherwise obsm['spatial'], which for sST virtual cells is only the spot centre
    virtual = modality == 'sST' and method_adata is not None and 'spot_name' in source.obs
    has_coords, coords_note, coords = True, '', None
    if positions is not None:
        table = positions.reindex(names)
        if table.iloc[valid].isna().any().any():
            raise ValueError(f'{int(table.iloc[valid].isna().any(axis=1).sum())} units have no position in the sidecar')
        coords = table[['x', 'y']].to_numpy(dtype=float)
    elif 'spatial' in source.obsm:
        coords = np.asarray(source.obsm['spatial'], dtype=float)[:, :2]
        if virtual:
            has_coords, coords_note = False, 'sST virtual cells sit on the spot centre; needs the position sidecar'
    else:
        has_coords, coords_note = False, "no obsm['spatial']"

    if coords is not None and not np.isfinite(coords[valid]).all():
        has_coords, coords_note = False, 'nonfinite coordinates on score-eligible units'
    raw_scale = resolve_scale(raw_scale, modality, 'Raw', raw)
    if c4_only:
        if not has_coords or label_free or embedding_key is not None or cellphonedb is None:
            return rows({C4_METRIC: na(coords_note or 'no compatible labels, expression or CellPhoneDB resource', len(valid))})
        block = _take(source, valid)
        block.obs['_label'] = labels.iloc[valid].astype(str).to_numpy()
        if method == 'type-mean':
            block = make_cell_type_mean_baseline(block, '_label')
        chosen_scale = raw_scale if method_adata is None else resolve_scale(scale, modality, method, source)
        block = lognorm(block, chosen_scale)
        block.var_names_make_unique()
        labels_block = block.obs['_label'].astype(str).to_numpy()
        return rows({C4_METRIC: score_c4(
            block, labels_block, knn_graph(coords[valid]), cellphonedb, detail, seed, n_perms_moran,
            native_only=True, threads=c4_threads)})

    if shared_cache is None and raw.isbacked:
        raw = raw.to_memory()
    raw_ln = (_normalized_raw(raw, raw_scale, raw_names) if shared_cache is None
              else shared_cache.normalized_raw(raw, raw_scale, raw_names))
    raw_coords = np.asarray(raw.obsm['spatial'], dtype=float)[:, :2] if 'spatial' in raw.obsm else None
    if units is not None:
        units['spatial_eligible'] = units['included'] & has_coords
        units['spatial_exclusion_reason'] = np.where(units['spatial_eligible'], '', coords_note or units['exclusion_reason'])
    if units is not None and raw_coords is not None and raw_label_col is not None:
        region, radius = raw_regions(raw_coords, _clean_labels(raw.obs[raw_label_col]).to_numpy())
        mapped = pd.Series(region, index=raw_names)
        if np.isfinite(radius):
            keys = units['parent_spot'].where(units['parent_spot'].notna(), units['raw_id'])
            units['region'] = keys.map(mapped)
            if coords is not None:
                missing = keys.isna().to_numpy() & np.isfinite(coords).all(axis=1)
                finite_raw = np.isfinite(raw_coords).all(axis=1)
                distance, nearest = cKDTree(raw_coords[finite_raw]).query(coords[missing])
                units.loc[names[missing][distance <= radius], 'region'] = region[finite_raw][nearest[distance <= radius]]
    raw_features = shared_cache.features(raw_ln, raw_scale, modality) if shared_cache is not None else None
    ab_genes = shared_genes(raw_ln, source.var_names, other_gene_axes, modality, raw_features=raw_features)
    method_scale = None if method_adata is None else resolve_scale(scale, modality, method, method_adata)

    # markers: the YAML table when given, otherwise the reference
    marker_note = 'no marker table and no reference'
    if marker_map is not None:
        marker_note = 'markers=table'
    elif reference is not None:
        ref_col = reference_label_col or _first_filled(reference.obs, REFERENCE_LABEL_CANDIDATES)
        if ref_col is None:
            marker_note = 'no Level1 column found in the reference'
        else:
            if shared_cache is None:
                marker_map = reference_markers(reference, ref_col, ab_genes, scale=reference_scale, seed=seed)
            else:
                marker_map = shared_cache.markers(reference, ref_col, ab_genes, reference_scale, seed)
            marker_map = marker_map or None
            marker_note = f'markers=reference top {MARKER_TOP_N} Wilcoxon' if marker_map else \
                'no markers could be derived from the reference'

    # subtypes: REVISE keeps its own; every other method is sub-clustered to the REVISE count per Level1
    own_subtype_col, subtype_note = None, 'no REVISE Level2 to set the subtype count'
    if subtype_col is not None:
        if subtype_col not in source.obs:
            raise KeyError(f'subtype column {subtype_col!r} not in the method obs')
        own_subtype_col = subtype_col
    elif method == 'REVISE':
        own_subtype_col = _first_filled(source.obs, SUBTYPE_CANDIDATES)
        if own_subtype_col is not None or subtype_reference is None:
            subtype_note = 'no Level2 column in the reconstruction'
            subtype_reference = None
        # else: REVISE summed to spots (sST spot track) has no Level2 of its own; sub-cluster it like the others
    elif subtype_reference is None and not full_slice:
        subtype_reference = subtype_table(raw.obs)

    ctx = _Context(ab_genes=ab_genes, marker_map=marker_map, marker_note=marker_note, gene_sets=gene_sets,
                   gene_sets_note=gene_sets_note, evaluator=pathway_evaluator, has_coords=has_coords,
                   coords_note=coords_note, is_raw=is_raw, own_subtype_col=own_subtype_col,
                   subtype_reference=subtype_reference, subtype_note=subtype_note, embedding_key=embedding_key,
                   aucell_backend=aucell_backend, seed=seed, n_perms_nhood=n_perms_nhood, n_perms_moran=n_perms_moran,
                   detail=detail, unit_table=units, cellphonedb=cellphonedb, full_slice=full_slice, label_free=label_free,
                   defer_c4=defer_c4, reuse_silhouette_distances=reuse_silhouette_distances,
                   exact_threads=exact_threads, cluster_resolution=cluster_resolution, cluster_only=cluster_only,
                   resolution_grid=normalized_resolution_grid(resolution_grid),
                   resolution_selector=method if cluster_resolution == 'select' else resolution_selector or 'REVISE')

    # blocks (specification section 2, large samples)
    block_note = ''
    if full_slice:
        blocks = [np.arange(len(valid))]
    elif coords is not None:
        anchor = raw_coords if raw_coords is not None else coords[valid]
        blocks = spatial_blocks(coords[valid], anchor, trigger=block_trigger, n_blocks=n_blocks,
                                block_size=block_size, seed=seed)
        block_note = 'contiguous'
    elif len(valid) > block_trigger:
        rng = np.random.default_rng(seed)
        blocks = [np.sort(rng.choice(len(valid), min(block_size, len(valid)), replace=False)) for _ in range(n_blocks)]
        block_note = 'random, no coordinates'
    else:
        blocks = [np.arange(len(valid))]

    per_block = []
    for block_index in blocks:
        index = valid[block_index]                                   # sorted positions in the method
        if method_adata is None:
            block = _take(raw_ln if is_raw else raw, index)
        else:
            block = _take(method_adata, index)
            if embedding_key is None:
                block = lognorm(block, method_scale)
            block.var_names_make_unique()
        block.obs['_label'] = labels.iloc[index].fillna('unlabelled').astype(str).to_numpy()
        if coords is not None:
            block.obsm['spatial'] = coords[index]
        if method_adata is None and not is_raw:                      # type-mean of the Raw units of this block
            block = lognorm(make_cell_type_mean_baseline(block, '_label'), raw_scale)

        raw_block, paired = None, True
        if not is_raw and gene_sets is not None and pathway_evaluator is not None and has_coords:
            paired = bool(block.obs_names.isin(raw_names).all())
            if paired:
                raw_block = _take(raw_ln, raw_names.get_indexer(block.obs_names))
            elif raw_coords is not None:
                picked = np.arange(raw_ln.n_obs)
                if virtual and len(blocks) > 1:                      # the parent spots of this block's cells
                    picked = np.where(raw_names.isin(block.obs['spot_name'].astype(str).unique()))[0]
                elif len(picked) > block_trigger:                    # Raw units around this block
                    centre = coords[index].mean(axis=0)
                    picked = np.sort(np.argpartition(((raw_coords - centre) ** 2).sum(1), block_size - 1)[:block_size])
                raw_block = _take(raw_ln, picked)
                raw_block.obsm['spatial'] = raw_coords[picked]
        per_block.append(_block_metrics(block, raw_block, paired, ctx))

    if cluster_resolution == 'select':
        if ctx.resolution_record is None:
            raise RuntimeError(f'{sample_id} {method}: no A1 resolution could be selected (no embedding or <2 Level1 types)')
        record = dict(ctx.resolution_record, sample_id=sample_id, method=method)
        for target in (resolution_out, detail / 'resolution.json' if detail is not None else None):
            if target is not None:
                Path(target).parent.mkdir(parents=True, exist_ok=True)
                Path(target).write_text(json.dumps(record, indent=1))

    if full_slice:
        result = per_block[0]
        if label_free:
            for name in ('A1_ARI', 'A1_NMI', 'A1_ARI_kmatched', 'A1_NMI_kmatched', 'A2_ASW', 'A3_cLISI',
                         'A4_isolated_labels', 'A5_TMP', 'A5_MER', 'A5_off_target', 'B1_MISC', 'B2_MIDC'):
                result[name] = na('no Level1 labels for this method', len(valid))
        return rows(result)

    # average over blocks
    combined: dict[str, Result] = {}
    for name in METRICS:
        if name in {'C1_region_subtypes', 'C4_ligand_receptor'}:
            continue
        results = [r[name] for r in per_block]
        good = [r for r in results if r.status == 'ok']
        if not good:
            combined[name] = Result(np.nan, sum(r.n_units for r in results), 'n/a', results[0].note)
            continue
        note = good[0].note
        if len(blocks) > 1:
            note = '; '.join(x for x in (note, f'mean of {len(good)}/{len(blocks)} {block_note} blocks out of '
                                               f'{len(valid)} units') if x)
        combined[name] = Result(float(np.mean([r.value for r in good])), sum(r.n_units for r in good), 'ok', note)
    return rows(combined)


def append_rows(table: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fresh = not path.exists() or path.stat().st_size == 0
    with path.open('a', encoding='utf-8', newline='') as handle:
        handle.write(table[LONG_COLUMNS].to_csv(index=False, header=fresh))


def read_long(path: str | Path) -> pd.DataFrame:
    """Read a long table. Plain pd.read_csv would turn the status text 'n/a' into a missing value."""
    table = pd.read_csv(path, keep_default_na=False, na_values={'value': ['', 'nan', 'NaN']})
    table['value'] = pd.to_numeric(table['value'], errors='coerce')
    return table


# ---------------------------------------------------------------- aggregation (specification section 7)
def oriented_scores(long: pd.DataFrame, group_col: str = 'modality') -> pd.DataFrame:
    """Scored rows with a `score` column: higher is better, 0-1 for the min-max metrics."""
    table = long.drop_duplicates(['sample_id', group_col, 'method', 'metric'], keep='last').copy()
    table['value'] = pd.to_numeric(table['value'], errors='coerce')
    table = table[(table['status'] == 'ok') & np.isfinite(table['value']) & table['metric'].isin(SCORED)].copy()
    table['score'] = np.nan
    for metric, part in table.groupby('metric'):
        spec = METRICS[metric]
        value = part['value'].astype(float)
        if spec.log:
            value = np.log2(value.where(value > 0))
        if not spec.higher_is_better:
            value = 1 - value if spec.bounded else -value
        if not spec.bounded:                       # min-max over all methods x samples of the platform
            low = value.groupby(part[group_col]).transform('min')
            span = value.groupby(part[group_col]).transform('max') - low
            value = (value - low) / span.where(span > 0)
        table.loc[part.index, 'score'] = value
    return table


def _paired_p(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 1 or np.allclose(a, b):
        return np.nan
    try:
        return float(wilcoxon(a, b).pvalue)
    except ValueError:
        return np.nan


def unfinished_c4(long, groups=('modality', 'sample_id', 'method')):
    rows = long[long['metric'] == C4_METRIC].drop_duplicates(list(groups), keep='last')
    rows = rows[rows['status'].isin(('pending', 'error'))]
    return pd.MultiIndex.from_frame(rows[list(groups)])


def aggregate_scores(long: pd.DataFrame, group_col: str = 'modality', *, require_all_layers: bool = False
                     ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Section 7: orient, min-max the unbounded metrics within a platform, layer mean over the metrics a method has,
    overall mean of the layers, and each method against Raw with a paired Wilcoxon test over samples.
    Returns (scores_by_platform, scores_by_sample)."""
    index = [group_col, 'sample_id', 'method']
    latest = long.drop_duplicates(['sample_id', group_col, 'method', 'metric'], keep='last').copy()
    latest['value'] = pd.to_numeric(latest['value'], errors='coerce')
    values = latest[(latest['status'] == 'ok') & np.isfinite(latest['value'])].pivot(
        index=index, columns='metric', values='value')
    scored = oriented_scores(long, group_col)
    by_sample = scored.pivot(index=index, columns='metric', values='score').reindex(values.index)
    by_sample = by_sample.reindex(columns=[m for m in SCORED if m in by_sample.columns])
    layers = []
    for layer in 'ABC':
        members = [m for m in by_sample.columns if m in SCORED and METRICS[m].layer == layer]
        by_sample[f'{layer}_score'] = by_sample[members].mean(axis=1) if members else np.nan
        by_sample[f'{layer}_n_metrics'] = by_sample[members].notna().sum(axis=1) if members else 0
        layers.append(f'{layer}_score')
    c4_incomplete = by_sample.index.isin(unfinished_c4(latest, index))
    by_sample.loc[c4_incomplete, 'C_score'] = np.nan
    by_sample['n_layers'] = by_sample[layers].notna().sum(axis=1)
    by_sample['overall'] = by_sample[layers].mean(axis=1)
    by_sample.loc[c4_incomplete, 'overall'] = np.nan
    if require_all_layers:
        by_sample['overall'] = by_sample['overall'].where(by_sample['n_layers'] == 3)

    items = ([(m, 'metric') for m in SCORED] + [(layer, 'layer') for layer in layers] + [('overall', 'overall')]
             + [(m, 'reported') for m in METRICS if m not in SCORED])
    out = []
    for group, score_part in by_sample.groupby(level=0):
        score_part = score_part.droplevel(0)
        value_part = values.xs(group, level=0)
        methods = score_part.index.get_level_values('method').unique()
        for item, kind in items:
            score_wide = score_part[item].unstack('method') if item in score_part.columns else None
            value_wide = value_part[item].unstack('method') if item in value_part.columns else None
            spec = METRICS.get(item)
            for method in methods:
                score = None if score_wide is None or method not in score_wide else score_wide[method].dropna()
                value = None if value_wide is None or method not in value_wide else value_wide[method].dropna()
                shown = score if score is not None else value
                row = {group_col: group, 'method': method, 'item': item, 'kind': kind,
                       'layer': spec.layer if spec else (item[0] if kind == 'layer' else ''),
                       'n_samples': 0 if shown is None else len(shown),
                       'mean_value': np.nan if value is None or value.empty else value.mean(),
                       'mean_score': np.nan if score is None or score.empty else score.mean(),
                       'sd_score': np.nan if score is None or len(score) < 2 else score.std(ddof=1),
                       'n_pairs_vs_Raw': 0, 'mean_score_diff_vs_Raw': np.nan, 'pct_change_vs_Raw': np.nan,
                       'wilcoxon_p_vs_Raw': np.nan}
                if method != 'Raw' and score_wide is not None and {'Raw', method} <= set(score_wide.columns):
                    pair = score_wide[[method, 'Raw']].dropna()
                    row['n_pairs_vs_Raw'] = len(pair)
                    if len(pair):
                        row['mean_score_diff_vs_Raw'] = float((pair[method] - pair['Raw']).mean())
                        row['wilcoxon_p_vs_Raw'] = _paired_p(pair[method].to_numpy(), pair['Raw'].to_numpy())
                    if kind == 'metric' and len(pair):               # change of the original value, positive = better
                        original = value_wide.loc[pair.index, [method, 'Raw']].mean()
                        if original['Raw'] != 0:
                            sign = 1.0 if spec.higher_is_better else -1.0
                            row['pct_change_vs_Raw'] = float(
                                sign * 100 * (original[method] - original['Raw']) / abs(original['Raw']))
                out.append(row)
    return pd.DataFrame(out), by_sample.reset_index()


# ---------------------------------------------------------------- command line
def _read_backed(path: str | Path, embedding_key: str | None = None) -> AnnData:
    backed = 'r'
    if embedding_key is not None:
        # Latent-only H5ADs omit X. AnnData's backed slice reader expects that dataset.
        with h5py.File(path, 'r') as store:
            if 'X' not in store:
                backed = None
    adata = sc.read_h5ad(path, backed=backed)
    if not adata.var_names.is_unique:
        if adata.isbacked:
            materialized = adata.to_memory()
            adata.file.close()
            adata = materialized
        adata.var_names_make_unique()
    return adata


def _compute(args) -> None:
    folder = Path(args.sample_dir) if args.sample_dir else None
    raw_path = args.raw or (folder / 'raw.h5ad' if folder else None)
    if raw_path is None:
        raise SystemExit('give --raw or --sample-dir')
    adata_path = args.adata or (folder / 'SVC.h5ad' if folder and args.method == 'REVISE' else None)
    revise_path = args.revise_h5ad or (folder / 'SVC.h5ad' if folder and (folder / 'SVC.h5ad').exists() else None)

    with contextlib.ExitStack() as resources:
        cache = (_SliceScoringCache(args.shared_cache, raw_path, args.reference, resources)
                 if args.shared_cache is not None and not args.c4_only else None)
        raw = sc.read_h5ad(raw_path, backed='r' if cache is not None else None)
        if raw.isbacked:
            resources.callback(raw.file.close)
        _score_method(args, raw, adata_path, revise_path, cache)


def _score_method(args, raw, adata_path, revise_path, cache) -> None:
    raw.var_names_make_unique()
    method_adata = _read_backed(adata_path, args.embedding_key) if adata_path else None
    print(f'loaded Raw {raw.shape}, method {method_adata.shape if method_adata is not None else args.method}', flush=True)
    light = args.c4_only or args.cluster_only               # modes that skip markers, gene sets and pathways
    resolution = cluster_resolution_arg(args)
    gene_sets, gene_sets_note = (None, "") if light else resolve_gene_sets(args.species, args.gmt)
    table = compute_slice_metrics(
        raw, method_adata, sample_id=args.sample_id, modality=args.modality, platform=args.platform,
        method=args.method,
        positions=read_positions(args.positions) if args.positions else None,
        other_gene_axes=[] if args.c4_only else [sc.read_h5ad(p, backed='r').var_names for p in args.common_with],
        scale=args.scale, raw_scale=args.raw_scale, label_col=args.label_col, subtype_col=args.subtype_col,
        subtype_reference=subtype_table(sc.read_h5ad(revise_path, backed='r').obs) if revise_path and not light else None,
        units_from=(pd.read_csv(args.units_file, dtype=str, keep_default_na=False)['unit_id']
                    if args.units_file else sc.read_h5ad(args.units_from, backed='r').obs_names
                    if args.units_from else None),
        embedding_key=args.embedding_key,
        marker_map=load_marker_map(args.markers) if args.markers and not light else None,
        reference=sc.read_h5ad(args.reference, backed='r') if args.reference and not light else None,
        reference_label_col=args.reference_label_col, reference_scale=args.reference_scale,
        gene_sets=gene_sets, gene_sets_note=gene_sets_note,
        pathway_evaluator=None if light else load_pathway_evaluator(args.pathway_evaluator),
        aucell_backend=args.aucell, seed=args.seed,
        full_slice=args.full_slice, detail=Path(args.detail) if args.detail else None,
        cellphonedb=Path(args.cellphonedb) if args.cellphonedb and args.species.lower() in HUMAN else None,
        defer_c4=args.defer_c4, c4_only=args.c4_only, c4_threads=args.c4_threads, shared_cache=cache,
        reuse_silhouette_distances=args.reuse_silhouette_distances, exact_threads=args.exact_threads,
        cluster_resolution=resolution, resolution_out=args.resolution_file if resolution == 'select' else None,
        cluster_only=args.cluster_only, resolution_grid=getattr(args, 'resolution_grid', None),
        resolution_selector=resolution_selector_arg(args))
    append_rows(table, args.out)
    done = table[table['status'] == 'ok']
    print(f'{args.sample_id} {args.method}: {len(done)} metrics ok, {len(table) - len(done)} n/a -> {args.out}')
    for _, row in table[table['status'] != 'ok'].iterrows():
        print(f'  n/a {row["metric"]}: {row["note"]}')


def normalized_resolution_grid(grid: Sequence[float] | None) -> tuple:
    """The grid in ascending order without repeats (ties in the selection go to the lower resolution)."""
    if grid is None:
        return RESOLUTION_GRID
    values = tuple(sorted({float(value) for value in grid}))
    if not values or any(not np.isfinite(value) or value <= 0 for value in values):
        raise ValueError('the resolution grid needs positive finite values')
    return values


def resolution_selector_arg(args) -> str:
    return getattr(args, 'resolution_selector', None) or 'REVISE'


def cluster_resolution_arg(args):
    """--resolution-file: the selecting method (--resolution-selector, REVISE unless given) writes the slice's A1
    resolution there; every other method must read it."""
    if not getattr(args, 'resolution_file', None):
        return None
    selector = resolution_selector_arg(args)
    if args.method == selector:
        return 'select'
    path = Path(args.resolution_file)
    if not path.is_file():
        raise SystemExit(f'{path}: score {selector} on this slice first; its A1 resolution is required')
    record = json.loads(path.read_text())
    if record.get('sample_id') not in (None, args.sample_id):
        raise SystemExit(f'{path} belongs to {record.get("sample_id")}, not {args.sample_id}')
    if record.get('method') not in (None, selector):
        raise SystemExit(f'{path} was selected on {record.get("method")}, not on {selector}')
    grid = getattr(args, 'resolution_grid', None)
    if grid is not None and 'grid' in record and (
            tuple(float(value) for value in record['grid']) != normalized_resolution_grid(grid)):
        raise SystemExit(f'{path} was selected from the grid {record["grid"]}, not from --resolution-grid')
    if getattr(args, 'cluster_only', False) and record.get('graph') != PROTOCOL_GRAPH:
        raise SystemExit(f'{path} was not selected on the connected protocol graph; rescore {selector} with --cluster-only')
    return float(record['resolution'])


def _aggregate(args) -> None:
    long = pd.concat([read_long(path) for path in args.long], ignore_index=True)
    by_platform, by_sample = aggregate_scores(long, args.group_by)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    by_platform.to_csv(out, index=False)
    sample_out = Path(args.by_sample_out) if args.by_sample_out else out.with_name('scores_by_sample.csv')
    by_sample.to_csv(sample_out, index=False)
    print(f'{len(by_platform)} rows -> {out}; {len(by_sample)} sample x method rows -> {sample_out}')


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)

    c = sub.add_parser('compute', help='one slice x one method -> rows appended to the long table')
    c.add_argument('--sample-id', required=True)
    c.add_argument('--modality', required=True, choices=['iST', 'hST', 'sST'])
    c.add_argument('--platform', required=True, help='e.g. Xenium, Visium HD, Visium')
    c.add_argument('--method', required=True, help='Raw, REVISE, type-mean (built from Raw) or a baseline name')
    c.add_argument('--sample-dir', help='delivery folder with raw.h5ad and SVC.h5ad')
    c.add_argument('--raw', help='raw.h5ad (default: <sample-dir>/raw.h5ad)')
    c.add_argument('--adata', help='h5ad of the method (default for REVISE: <sample-dir>/SVC.h5ad)')
    c.add_argument('--positions', help='sST: sidecar table of in-spot positions (cell id, x, y)')
    c.add_argument('--common-with', nargs='*', default=[], metavar='H5AD',
                   help='h5ad files of the other methods of this slice; A and B use the genes all of them have')
    c.add_argument('--revise-h5ad', help='REVISE SVC.h5ad, for the subtype count per Level1 '
                                         '(default: <sample-dir>/SVC.h5ad, else Raw)')
    c.add_argument('--units-file', help='CSV of common observation IDs in the unit_id column')
    c.add_argument('--units-from', help='iST / hST: h5ad whose obs_names restrict the units that are scored')
    c.add_argument('--scale', default='auto', choices=['auto', 'counts', 'normalized', 'lognorm'],
                   help='state of the method X; auto = counts, except the sST REVISE result (log1p only)')
    c.add_argument('--raw-scale', default='auto', choices=['auto', 'counts', 'normalized', 'lognorm'])
    c.add_argument('--label-col', help=f'Level1 column (default: first of {LABEL_CANDIDATES})')
    c.add_argument('--subtype-col', help='use this column of the method as its subtypes instead of sub-clustering')
    c.add_argument('--embedding-key', help='obsm key to use instead of the first 50 PCs (latent-only baselines)')
    c.add_argument('--markers', help='marker YAML for A5 (default: derived from --reference)')
    c.add_argument('--reference', help='single-cell reference h5ad, for A5 markers when no YAML is given')
    c.add_argument('--reference-label-col')
    c.add_argument('--reference-scale', default='counts', choices=['counts', 'normalized', 'lognorm'])
    c.add_argument('--species', default='human')
    c.add_argument('--gmt', help='gene-set file (default: Hallmark, human slices only)')
    c.add_argument('--aucell', default='omicverse', choices=['omicverse', 'rank'],
                   help='omicverse: OmicVerse AUCell with its defaults, as in the paper (default; cut-off follows each '
                        'matrix, n/a for a matrix without zeros); rank: built-in, fixed top-5%% cut-off')
    c.add_argument('--pathway-evaluator', help='path to pathway_evaluator.py (default: next to this script, '
                                               '$PATHWAY_EVALUATOR, or the Downloads copy)')
    c.add_argument('--seed', type=int, default=0)
    c.add_argument('--full-slice', action='store_true', help='calculate metrics on all eligible units')
    c.add_argument('--detail', help='directory for per-unit and metric-specific CSVs, requires --full-slice')
    mode = c.add_mutually_exclusive_group()
    mode.add_argument('--defer-c4', action='store_true', help='mark eligible C4 pending while scoring the other metrics')
    mode.add_argument('--c4-only', action='store_true', help='score C4 alone on the full eligible observation axis')
    mode.add_argument('--cluster-only', action='store_true',
                      help='A1 protocol: rescore only A1 (slice resolution, connected graph) and B3-B5 of that clustering')
    c.add_argument('--c4-threads', type=int, default=1, help='seeded CellPhoneDB permutation processes in C4-only mode')
    c.add_argument('--shared-cache', type=Path, help='batch scratch directory for reusable Raw scoring inputs and markers')
    c.add_argument('--reuse-silhouette-distances', action='store_true',
                   help='reuse exact Euclidean computations for full-slice silhouette scores')
    c.add_argument('--exact-threads', type=int, default=1,
                   help='threads for the exact silhouette chunks and the seeded C3 shuffles; scores are unchanged')
    c.add_argument('--cellphonedb', help='CellPhoneDB v5 database for compatible human gene identifiers')
    c.add_argument('--resolution-file',
                   help='A1 protocol: the selecting method chooses the slice Leiden resolution and writes it here; '
                        'other methods are clustered at that resolution (without it, the legacy k-matched A1 is used)')
    c.add_argument('--resolution-selector',
                   help='A1 protocol: the method whose ARI + NMI selects the slice resolution (default REVISE); give '
                        'the same value on every command of the slice')
    c.add_argument('--resolution-grid', type=float, nargs='+',
                   help='A1 protocol: the Leiden resolutions the selecting method scans (default: the 25-value grid)')
    c.add_argument('--out', required=True, help='metrics_long.csv (rows are appended)')
    c.set_defaults(run=_compute)

    a = sub.add_parser('aggregate', help='long table -> scores_by_platform.csv')
    a.add_argument('--long', nargs='+', required=True, help='one or more metrics_long.csv')
    a.add_argument('--out', required=True, help='scores_by_platform.csv')
    a.add_argument('--by-sample-out', help='default: scores_by_sample.csv next to --out')
    a.add_argument('--group-by', default='modality', choices=['modality', 'platform'],
                   help='what the specification calls a platform: iST / hST / sST (modality, default)')
    a.set_defaults(run=_aggregate)

    args = parser.parse_args(argv)
    args.run(args)


if __name__ == '__main__':
    main()
