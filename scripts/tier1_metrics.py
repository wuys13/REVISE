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

Nothing here connects to a remote machine or runs a reconstruction.
"""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import NearestNeighbors

REPO_ROOT = Path(__file__).resolve().parents[1]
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
BLOCK_TRIGGER, N_BLOCKS, BLOCK_SIZE = 100_000, 5, 8_000      # large samples: 5 contiguous blocks of 5,000-10,000 units
SPATIAL_K, PAS_K, LISI_K = 6, 10, 90
N_PERMS_NHOOD, N_PERMS_MORAN = 1000, 999
MARKER_TOP_N, MARKER_MIN_PRESENT, MARKER_MAX_CELLS = 10, 2, 2000
AUCELL_MIN_GENES, AUCELL_TOP_FRACTION = 5, 0.05
C6_CONTRAST_GATE = 0.05                                       # README 2.4: Moran's I is forced to 0 below this contrast
NOT_IMPLEMENTED = 'not implemented yet'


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
    return sub.to_memory() if adata.isbacked else sub.copy()


def _first_filled(obs: pd.DataFrame, candidates: Sequence[str]) -> str | None:
    return next((c for c in candidates if c in obs.columns and obs[c].notna().any()), None)


def _clean_labels(values: pd.Series) -> pd.Series:
    text = values.astype('string').str.strip()
    return text.mask(text.isin(MISSING_LABELS)).astype(object).where(lambda s: s.notna(), None)


def read_positions(path: str | Path) -> pd.DataFrame:
    """Sidecar of in-spot positions: one row per virtual cell with an id column and x, y. Returned indexed by id."""
    path = Path(path)
    table = pd.read_parquet(path) if path.suffix == '.parquet' else pd.read_csv(path, sep=None, engine='python')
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
def shared_genes(raw_ln: AnnData, method_genes: Iterable[str], others: Sequence[Iterable[str]], modality: str) -> list:
    """A and B layers: iST panel genes, hST / sST 2,000 HVGs of Raw; then the genes every method of the slice has."""
    base = pd.Index(raw_ln.var_names)
    if modality != 'iST' and raw_ln.n_vars > N_HVG:
        hvg = sc.pp.highly_variable_genes(raw_ln, n_top_genes=N_HVG, flavor='seurat', inplace=False)
        base = base[hvg['highly_variable'].to_numpy()]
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
    dense = x.toarray() if sparse.issparse(x) else np.asarray(x)
    n_comps = min(N_PCS, dense.shape[0] - 1, dense.shape[1] - 1)
    if n_comps < 1:
        raise ValueError('too few units or genes for PCA')
    return PCA(n_components=n_comps, random_state=seed).fit_transform(dense.astype(np.float32))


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
def leiden_to_k(emb: np.ndarray, k: int, seed: int = 0, max_iter: int = 20) -> tuple[np.ndarray, float, int]:
    """Leiden on the embedding graph with bisection on resolution until `k` clusters (closest count otherwise)."""
    tmp = AnnData(obs=pd.DataFrame(index=pd.RangeIndex(len(emb)).astype(str)))
    tmp.obsm['X_pca'] = np.asarray(emb, dtype=np.float32)
    sc.pp.neighbors(tmp, n_neighbors=min(15, len(emb) - 1), use_rep='X_pca', random_state=seed)
    best: tuple[int, np.ndarray, float] | None = None

    def run(resolution: float) -> int:
        nonlocal best
        sc.tl.leiden(tmp, resolution=resolution, key_added='c', random_state=seed, flavor='igraph', n_iterations=2,
                     directed=False)
        labels = tmp.obs['c'].astype(str).to_numpy()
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


# ---------------------------------------------------------------- B layer
def chaos_score(clusters: np.ndarray, coords: np.ndarray) -> float:
    """B3 (SOHIB / SDMBench): distance to the nearest unit of the same cluster on standardised coordinates, summed
    and divided by the number of units; clusters of one or two units are skipped."""
    spread = coords.std(axis=0)
    z = (coords - coords.mean(axis=0)) / np.where(spread > 0, spread, 1.0)
    total = 0.0
    for cluster in np.unique(clusters):
        points = z[clusters == cluster]
        if len(points) > 2:
            total += cKDTree(points).query(points, k=2)[0][:, 1].sum()
    return float(total / len(clusters))


def pas_score(clusters: np.ndarray, coords: np.ndarray, k: int = PAS_K) -> float:
    """B4: share of units with more than half of their k spatial neighbours in another cluster (k=10: more than 5)."""
    k = min(k, len(coords) - 1)
    _, idx = cKDTree(coords).query(coords, k=k + 1)
    codes = pd.Categorical(clusters).codes
    other = (codes[idx] != codes[:, None]).sum(axis=1)         # the unit itself never counts as "other"
    return float(np.mean(other > k / 2))


# ---------------------------------------------------------------- C layer
def c1_region_specific_subtypes(*_args, **_kwargs) -> Result:
    """STUB. C1 (tumour / border / normal regions, share of subtypes enriched in one region) is not written yet."""
    return na(NOT_IMPLEMENTED)


def c4_ligand_receptor(*_args, **_kwargs) -> Result:
    """STUB. C4 (CellPhoneDB pairs between neighbouring types, with shuffled adjacency as control) is not written yet."""
    return na(NOT_IMPLEMENTED)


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
                         seed: int = 0) -> tuple[int, np.ndarray, np.ndarray]:
    """C3: Moran's I of each program on same-Level1 neighbour pairs; one-sided permutation p with scores shuffled
    inside each Level1 (type means stay, the within-type pattern goes); programs with BH FDR < 0.05 are counted."""
    same = same_type_graph(graph, labels)
    observed = _moran_i_for_matrix(scores, same)
    groups = [np.where(labels == label)[0] for label in np.unique(labels)]
    rng = np.random.default_rng(seed)
    at_least = np.zeros(scores.shape[1])
    for _ in range(n_perms):
        perm = np.arange(len(labels))
        for index in groups:
            perm[index] = rng.permutation(index)
        at_least += np.nan_to_num(_moran_i_for_matrix(scores[perm], same), nan=-np.inf) >= observed - 1e-12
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


def _block_metrics(block: AnnData, raw_block: AnnData | None, paired: bool, ctx: _Context) -> dict[str, Result]:
    """All metrics on one set of units. `block`: log-normalised, every gene of the method, obs['_label'],
    obsm['spatial'] when positions are usable. `raw_block`: log-normalised Raw units for C6."""
    res: dict[str, Result] = {}
    n = block.n_obs
    labels = block.obs['_label'].astype(str).to_numpy()
    k = len(np.unique(labels))
    slim = AnnData(obs=block.obs[['_label']].copy())

    ab = block[:, ctx.ab_genes].copy() if len(ctx.ab_genes) >= 2 else None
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
    embedding_metrics = ('A1_ARI', 'A1_NMI', 'A2_ASW', 'A3_cLISI', 'A4_isolated_labels')
    if emb is None or k < 2:
        reason = emb_note if emb is None else 'fewer than 2 Level1 types'
        res.update({name: na(reason, n) for name in embedding_metrics})
    else:
        try:
            clusters, ari, nmi, note = best_clustering(emb, labels, k, ctx.seed)
            res['A1_ARI'], res['A1_NMI'] = ok(ari, n, note), ok(nmi, n, note)
        except Exception as exc:
            res['A1_ARI'] = res['A1_NMI'] = na(f'clustering failed ({exc})', n)
        res['A2_ASW'] = ok(compute_asw(slim, '_label', 'X_pca'), n)
        scib = scib_metrics_or_none()
        if scib is None:
            res['A3_cLISI'] = res['A4_isolated_labels'] = na('scib-metrics not importable', n)
        else:
            module, neighbors_results = scib
            codes = pd.Categorical(labels).codes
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

    subtypes, subtype_note = _subtypes(block, labels, emb, ctx)
    if subtypes is None or emb is None or len(np.unique(subtypes)) < 2:
        res['A2_ASW_Level2'] = na(subtype_note if subtypes is None else 'no embedding or fewer than 2 subtypes', n)
    else:
        slim.obs['_subtype'] = pd.Categorical(subtypes)
        res['A2_ASW_Level2'] = ok(compute_asw(slim, '_subtype', 'X_pca'), n, f'reported only; {subtype_note}')

    # ---- A5: marker purity on the shared genes
    marker_metrics = ('A5_TMP', 'A5_MER', 'A5_off_target')
    if ab is None or ctx.marker_map is None:
        res.update({name: na('fewer than 2 shared genes' if ab is None else ctx.marker_note, n) for name in marker_metrics})
    else:
        per_type, _ = compute_tmp_mer(ab, '_label', marker_map=ctx.marker_map)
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

    # ---- B1, B2 (and B6 reported): Moran's I of the shared genes
    if ab is None:
        res.update({name: na('fewer than 2 shared genes', n) for name in ('B1_MISC', 'B2_MIDC', 'B6_moran_plain')})
    else:
        ab.obsp['spatial_connectivities'] = graph
        moran = compute_conditional_moran_i(ab, cell_type_col='_label', normalize=False, log1p=False)
        summary = summarize_conditional_moran_i(moran).iloc[0]
        note = f'genes={len(moran)}; neighbours={SPATIAL_K}'
        res['B1_MISC'] = ok(summary['MISC_median'], n, note) if moran['n_same_edges'].iloc[0] else \
            na('no same-type neighbour pairs', n)
        res['B2_MIDC'] = ok(summary['MIDC_median'], n, note) if moran['n_diff_edges'].iloc[0] else \
            na('no cross-type neighbour pairs', n)
        res['B6_moran_plain'] = ok(np.nanmedian(_moran_i_for_matrix(ab.X, graph)), n, f'reported only; {note}')

    # ---- B3-B5: the clustering chosen in A1
    if clusters is None:
        res.update({name: na('needs the A1 clustering', n) for name in ('B3_CHAOS', 'B4_PAS', 'B5_local_entropy')})
    else:
        slim.obs['_cluster'] = clusters
        res['B3_CHAOS'] = ok(chaos_score(clusters, coords), n)
        res['B4_PAS'] = ok(pas_score(clusters, coords), n, f'neighbours={min(PAS_K, n - 1)}')
        _, entropy = compute_local_label_entropy(slim, '_cluster', normalize=False)
        res['B5_local_entropy'] = ok(entropy['local_label_entropy_mean'].iloc[0], n, f'neighbours={SPATIAL_K}; nats')

    # ---- C2: neighbourhood enrichment between subtypes
    if subtypes is None or len(np.unique(subtypes)) < 2:
        res['C2_nhood_enrichment'] = na(subtype_note if subtypes is None else 'fewer than 2 subtypes', n)
    else:
        try:
            import squidpy as sq
            slim.obs['_subtype'] = pd.Categorical(subtypes)
            z, _ = sq.gr.nhood_enrichment(slim, cluster_key='_subtype', n_perms=ctx.n_perms_nhood, seed=ctx.seed,
                                          copy=True, show_progress_bar=False)
            pairs = np.nan_to_num(np.asarray(z)[np.triu_indices(len(z), k=1)])
            res['C2_nhood_enrichment'] = ok(np.mean(np.abs(pairs) > 2), n,
                                            f'{subtype_note}; pairs={len(pairs)}; perms={ctx.n_perms_nhood}')
        except ImportError:
            res['C2_nhood_enrichment'] = na('squidpy not importable', n)

    # ---- C3 and C6: gene-set programs (every gene of the method)
    pathway_metrics = ('C3_hallmark_programs', 'C6_median_delta_moran', 'C6_frac_restored', 'C6_frac_oversmoothing')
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
    count, _, _ = significant_programs(scores.to_numpy(dtype=float), labels, graph, ctx.n_perms_moran, ctx.seed)
    res['C3_hallmark_programs'] = ok(count, n, f'programs scored={scores.shape[1]}; AUCell={backend}; '
                                               f'perms={ctx.n_perms_moran} within Level1; FDR<0.05')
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
) -> pd.DataFrame:
    """Long-table rows (LONG_COLUMNS) of every metric for one slice and one method.

    `raw` is the delivered raw.h5ad. `method_adata` is the h5ad of the method; leave it out for method 'Raw' and for
    'type-mean' (each Raw unit replaced by the mean Raw profile of its Level1, then normalised like any method).
    """
    if modality not in {'iST', 'hST', 'sST'}:
        raise ValueError(f'modality must be iST, hST or sST, not {modality!r}')
    if method_adata is None and method not in {'Raw', 'type-mean'}:
        raise ValueError(f'method {method!r} needs its h5ad')
    source = raw if method_adata is None else method_adata
    is_raw = method == 'Raw'

    def rows(results: Mapping[str, Result]) -> pd.DataFrame:
        results = {**results, 'C1_region_subtypes': c1_region_specific_subtypes(),
                   'C4_ligand_receptor': c4_ligand_receptor()}
        return pd.DataFrame([{'sample_id': sample_id, 'modality': modality, 'platform': platform, 'method': method,
                              'metric': name, 'value': results[name].value, 'n_units': results[name].n_units,
                              'status': results[name].status, 'note': results[name].note} for name in METRICS],
                            columns=LONG_COLUMNS)

    # labels: the method's own Level1, else (iST / hST) the Raw label of the same unit
    names = pd.Index(source.obs_names.astype(str))
    raw_names = pd.Index(raw.obs_names.astype(str))
    raw_label_col = _first_filled(raw.obs, (label_col,) if label_col and label_col in raw.obs else LABEL_CANDIDATES)
    own = label_col if label_col and label_col in source.obs else _first_filled(source.obs, LABEL_CANDIDATES)
    if own is not None:
        labels = pd.Series(_clean_labels(source.obs[own]).to_numpy(), index=names)
    elif raw_label_col is not None and names.isin(raw_names).all():
        labels = pd.Series(_clean_labels(raw.obs[raw_label_col]).to_numpy(), index=raw_names).reindex(names)
    else:
        return rows({name: na('no Level1 labels in the method or in Raw') for name in METRICS})
    valid = labels.notna().to_numpy()
    if units_from is not None:
        valid &= names.isin(pd.Index(list(units_from)).astype(str))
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

    raw_scale = resolve_scale(raw_scale, modality, 'Raw', raw)
    raw_ln = lognorm(raw.copy(), raw_scale)
    raw_ln.obs_names = raw_names
    raw_coords = np.asarray(raw.obsm['spatial'], dtype=float)[:, :2] if 'spatial' in raw.obsm else None
    ab_genes = shared_genes(raw_ln, source.var_names, other_gene_axes, modality)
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
            marker_map = reference_markers(reference, ref_col, ab_genes, scale=reference_scale, seed=seed) or None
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
        subtype_note = 'no Level2 column in the reconstruction'
        subtype_reference = None
    elif subtype_reference is None:
        subtype_reference = subtype_table(raw.obs)

    ctx = _Context(ab_genes=ab_genes, marker_map=marker_map, marker_note=marker_note, gene_sets=gene_sets,
                   gene_sets_note=gene_sets_note, evaluator=pathway_evaluator, has_coords=has_coords,
                   coords_note=coords_note, is_raw=is_raw, own_subtype_col=own_subtype_col,
                   subtype_reference=subtype_reference, subtype_note=subtype_note, embedding_key=embedding_key,
                   aucell_backend=aucell_backend, seed=seed, n_perms_nhood=n_perms_nhood, n_perms_moran=n_perms_moran)

    # blocks (specification section 2, large samples)
    block_note = ''
    if coords is not None:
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
            block = lognorm(_take(method_adata, index), method_scale)
            block.var_names_make_unique()
        block.obs_names = names[index]
        block.obs['_label'] = labels.iloc[index].astype(str).to_numpy()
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


def aggregate_scores(long: pd.DataFrame, group_col: str = 'modality') -> tuple[pd.DataFrame, pd.DataFrame]:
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
    by_sample['overall'] = by_sample[layers].mean(axis=1)
    by_sample['n_layers'] = by_sample[layers].notna().sum(axis=1)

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
def _read_backed(path: str | Path) -> AnnData:
    adata = sc.read_h5ad(path, backed='r')
    if not adata.var_names.is_unique:
        adata = adata.to_memory()
        adata.var_names_make_unique()
    return adata


def _compute(args) -> None:
    folder = Path(args.sample_dir) if args.sample_dir else None
    raw_path = args.raw or (folder / 'raw.h5ad' if folder else None)
    if raw_path is None:
        raise SystemExit('give --raw or --sample-dir')
    adata_path = args.adata or (folder / 'SVC.h5ad' if folder and args.method == 'REVISE' else None)
    revise_path = args.revise_h5ad or (folder / 'SVC.h5ad' if folder and (folder / 'SVC.h5ad').exists() else None)

    raw = sc.read_h5ad(raw_path)
    raw.var_names_make_unique()
    method_adata = _read_backed(adata_path) if adata_path else None
    gene_sets, gene_sets_note = resolve_gene_sets(args.species, args.gmt)
    table = compute_slice_metrics(
        raw, method_adata, sample_id=args.sample_id, modality=args.modality, platform=args.platform,
        method=args.method,
        positions=read_positions(args.positions) if args.positions else None,
        other_gene_axes=[sc.read_h5ad(p, backed='r').var_names for p in args.common_with],
        scale=args.scale, raw_scale=args.raw_scale, label_col=args.label_col, subtype_col=args.subtype_col,
        subtype_reference=subtype_table(sc.read_h5ad(revise_path, backed='r').obs) if revise_path else None,
        units_from=sc.read_h5ad(args.units_from, backed='r').obs_names if args.units_from else None,
        embedding_key=args.embedding_key,
        marker_map=load_marker_map(args.markers) if args.markers else None,
        reference=sc.read_h5ad(args.reference, backed='r') if args.reference else None,
        reference_label_col=args.reference_label_col, reference_scale=args.reference_scale,
        gene_sets=gene_sets, gene_sets_note=gene_sets_note,
        pathway_evaluator=load_pathway_evaluator(args.pathway_evaluator),
        aucell_backend=args.aucell, seed=args.seed)
    append_rows(table, args.out)
    done = table[table['status'] == 'ok']
    print(f'{args.sample_id} {args.method}: {len(done)} metrics ok, {len(table) - len(done)} n/a -> {args.out}')
    for _, row in table[table['status'] != 'ok'].iterrows():
        print(f'  n/a {row["metric"]}: {row["note"]}')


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
