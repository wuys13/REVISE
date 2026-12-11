"""Pick the single-cell reference whose tumour profile best matches a tumour ST.

This is the pair-only "identity filter + tumour-profile matching" rule (method 2 + 3
of the GA pairing study). Each number depends only on the ST and one reference,
and no cohort statistic is used, so candidates can be added or removed freely.

1. Identity filter, computed from whole-sample read sums. A candidate is excluded
   when its sex, called from Y-chromosome genes versus XIST, is the opposite of
   the ST's. It is also excluded when a germline on/off gene has reads on one
   side and none on the other, although that side is deep enough to show them.
2. Tumour profile. For each gene, sum the reads over the whole ST and over the
   reference's malignant cells, then convert each side to CPM over the genes
   both samples share. Keep genes that reach ``min_cpm`` on either side and
   drop genes that identify a person (sex-linked, HLA, IG/TCR segments, the
   on/off genes), plus mitochondrial and ribosomal genes. The score is the
   Pearson correlation of ``log1p(CPM)`` on the genes that remain.

The pick is the highest-scoring candidate that passed the identity filter. Use
this only for tumour ST against references with author-labelled malignant
cells. A pick is always returned when some candidate passes, even when no
same-patient reference is in the pool. The study found no score threshold that
separates a right pick from a wrong one, so the score is a ranking, not a
confidence.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import sparse

ONOFF_GENES = ("GSTM1", "GSTT2B", "UGT2B17", "HLA-DRB5", "ERAP2", "HLA-DQA2", "CHI3L2")
MALE_GENES = ("DDX3Y", "EIF1AY", "KDM5D", "ZFY", "USP9Y", "UTY", "RPS4Y1")
MALIGNANT_LABELS = ("Malignant", "Malignant cell")
PERSON_GENES = frozenset({
    "XIST", "TSIX", "JPX", "RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "ZFY", "USP9Y",
    "NLGN4Y", "TXLNGY", "PRKY", "TMSB4Y", "TTTY14", "TTTY15", "GSTM1", "GSTT1", "GSTT2",
    "GSTT2B", "UGT2B17", "ERAP2", "CHI3L2", "RPS26", "PSPHP1", "KANSL1-AS1",
})
PERSON_PREFIXES = (
    "HLA-", "IGH", "IGK", "IGL", "TRAV", "TRAJ", "TRBV", "TRBJ", "TRBD", "TRGV", "TRGJ",
    "TRDV", "TRDJ", "TRAC", "TRBC", "TRGC", "TRDC", "JCHAIN", "IGJ", "MT-", "RPL", "RPS",
    "MTRNR", "KIR2", "KIR3",
)
OPPOSITE_SEX = "opposite_sex"


@dataclass(frozen=True)
class MatchParameters:
    """Thresholds of the rule; the defaults are the values of the published evaluation."""

    sex_min_reads: float = 20          # Y-gene or XIST reads needed for a sex call
    male_min_cpm: float = 5            # Y-gene CPM needed for a male call
    sex_ratio: float = 10              # one sex signal must exceed this multiple of the other
    onoff_present: float = 10          # reads on the side that has the gene
    onoff_absent: float = 1            # at most this many reads on the side that lacks it
    onoff_expected: float = 30         # reads the lacking side should have shown at its depth
    min_cpm: float = 20                # gene kept when either side reaches this CPM
    min_malignant_cells: int = 50      # references with fewer malignant cells are not candidates
    min_genes: int = 3                 # fewer scored genes than this is an error
    onoff_genes: tuple[str, ...] = ONOFF_GENES
    male_genes: tuple[str, ...] = MALE_GENES


DEFAULT_PARAMETERS = MatchParameters()


@dataclass(frozen=True)
class SampleIdentity:
    """What the identity filter needs from one sample."""

    total: float
    sex: str                                   # "male", "female" or "unclear"
    onoff: dict[str, float] = field(default_factory=dict)   # NaN when the gene is not in the sample


@dataclass(frozen=True)
class ReferenceProfile:
    """One candidate reference: whole-sample reads for identity, malignant-cell reads for the score."""

    sc_id: str
    whole_counts: pd.Series
    malignant_counts: pd.Series
    malignant_cells: int


@dataclass(frozen=True)
class MatchResult:
    """The pick (None when no candidate passed) and one row per candidate."""

    pick: str | None
    score: float | None
    table: pd.DataFrame


def _counts(counts: pd.Series, name: str) -> pd.Series:
    if not isinstance(counts, pd.Series):
        raise TypeError(f"{name} must be a pandas Series indexed by gene name")
    if not counts.index.is_unique:
        raise ValueError(f"{name} has duplicate gene names")
    values = counts.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{name} must hold finite, non-negative read counts")
    if values.sum() <= 0:
        raise ValueError(f"{name} has no reads")
    return pd.Series(values, index=counts.index.astype(str))


def sample_identity(counts: pd.Series, params: MatchParameters = DEFAULT_PARAMETERS) -> SampleIdentity:
    """Total reads, sex call and on/off gene reads of one whole sample."""
    counts = _counts(counts, "counts")
    total = float(counts.sum())
    y = float(counts.reindex(list(params.male_genes)).sum())
    x = float(counts.get("XIST", 0.0))
    if y >= params.sex_min_reads and y / total * 1e6 >= params.male_min_cpm and y > params.sex_ratio * x:
        sex = "male"
    elif x >= params.sex_min_reads and x > params.sex_ratio * y:
        sex = "female"
    else:
        sex = "unclear"
    onoff = {gene: float(value) for gene, value in counts.reindex(list(params.onoff_genes)).items()}
    return SampleIdentity(total=total, sex=sex, onoff=onoff)


def identity_conflicts(
    a: SampleIdentity, b: SampleIdentity, params: MatchParameters = DEFAULT_PARAMETERS
) -> tuple[str, ...]:
    """Reasons why two samples cannot come from one person; empty when nothing says so.

    ``"opposite_sex"`` for a male/female pair, then each on/off gene that one side
    expresses while the other, deep enough to show it, has (almost) no reads.
    A gene missing from either sample is not compared.
    """
    reasons = [OPPOSITE_SEX] if {a.sex, b.sex} == {"male", "female"} else []
    for gene in params.onoff_genes:
        for have, lack in ((a, b), (b, a)):
            n, m = have.onoff.get(gene, np.nan), lack.onoff.get(gene, np.nan)
            if n >= params.onoff_present and m <= params.onoff_absent and n / have.total * lack.total >= params.onoff_expected:
                reasons.append(gene)
                break
    return tuple(reasons)


def scored_gene_mask(genes: Iterable[str]) -> np.ndarray:
    """True for genes that do not identify a person and are not mitochondrial or ribosomal."""
    genes = pd.Index(genes).astype(str)
    return ~(genes.isin(PERSON_GENES) | genes.str.startswith(PERSON_PREFIXES))


def profile_score(
    st_counts: pd.Series, reference_counts: pd.Series, params: MatchParameters = DEFAULT_PARAMETERS
) -> float:
    """Pearson correlation of log1p(CPM) between the ST and the reference's malignant cells."""
    st_counts = _counts(st_counts, "st_counts")
    reference_counts = _counts(reference_counts, "reference_counts")
    genes = st_counts.index.intersection(reference_counts.index)
    a = st_counts[genes].to_numpy()
    b = reference_counts[genes].to_numpy()
    if a.sum() <= 0 or b.sum() <= 0:
        raise ValueError("no reads on the genes shared by the ST and the reference")
    a, b = a / a.sum() * 1e6, b / b.sum() * 1e6
    keep = scored_gene_mask(genes) & ((a >= params.min_cpm) | (b >= params.min_cpm))
    if keep.sum() < params.min_genes:
        raise ValueError(f"only {int(keep.sum())} genes left to score; need {params.min_genes}")
    u, v = np.log1p(a[keep]), np.log1p(b[keep])
    if np.ptp(u) == 0 or np.ptp(v) == 0:
        raise ValueError("scored genes have constant expression on one side; correlation is undefined")
    return float(np.corrcoef(u, v)[0, 1])


def pseudobulk(adata, *, layer: str | None = None, obs_mask: Sequence[bool] | np.ndarray | None = None) -> pd.Series:
    """Read sum per gene over the selected observations of an AnnData holding raw counts.

    Values must be finite, non-negative integers so that normalised or log data is
    not summed by mistake; pass ``layer`` when raw counts are not in ``X``.
    """
    if not adata.var_names.is_unique:
        raise ValueError("var_names must be unique")
    matrix = adata.layers[layer] if layer is not None else adata.X
    if obs_mask is not None:
        obs_mask = np.asarray(obs_mask, dtype=bool)
        if obs_mask.shape != (adata.n_obs,):
            raise ValueError("obs_mask must have one entry per observation")
        matrix = matrix[obs_mask]
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if values.size and (not np.isfinite(values).all() or (values < 0).any() or (np.mod(values, 1) != 0).any()):
        raise ValueError("pseudobulk needs raw counts: finite, non-negative integers")
    total = np.asarray(matrix.sum(axis=0), dtype=float).ravel()
    return pd.Series(total, index=pd.Index(adata.var_names.astype(str)))


def reference_profile_from_adata(
    adata,
    sc_id: str,
    label_key: str,
    *,
    malignant_labels: Sequence[str] = MALIGNANT_LABELS,
    layer: str | None = None,
) -> ReferenceProfile:
    """Build a ReferenceProfile from a single-cell AnnData with an upstream malignant label column."""
    if label_key not in adata.obs:
        raise KeyError(f"obs column {label_key!r} not found")
    mask = adata.obs[label_key].astype(str).isin(list(malignant_labels)).to_numpy()
    return ReferenceProfile(
        sc_id=str(sc_id),
        whole_counts=pseudobulk(adata, layer=layer),
        malignant_counts=pseudobulk(adata, layer=layer, obs_mask=mask),
        malignant_cells=int(mask.sum()),
    )


TABLE_COLUMNS = ["sc_id", "malignant_cells", "eligible", "conflicts", "passed_identity", "score", "rank", "rank_unfiltered"]


def rank_references(
    st_counts: pd.Series,
    references: Iterable[ReferenceProfile],
    params: MatchParameters = DEFAULT_PARAMETERS,
) -> pd.DataFrame:
    """One row per candidate, best first.

    ``eligible`` is False when the reference has fewer than ``min_malignant_cells``
    malignant cells; such rows are kept for transparency but not scored or ranked.
    ``conflicts`` joins the identity reasons with ``";"`` (empty when none).
    ``rank`` is the minimum rank among candidates that passed the identity filter,
    ``rank_unfiltered`` among all eligible candidates; ties in the row order are
    broken by ``sc_id``.
    """
    st = sample_identity(st_counts, params)
    rows, seen = [], set()
    for ref in references:
        if ref.sc_id in seen:
            raise ValueError(f"duplicate reference id {ref.sc_id!r}")
        seen.add(ref.sc_id)
        eligible = ref.malignant_cells >= params.min_malignant_cells
        conflicts = identity_conflicts(st, sample_identity(ref.whole_counts, params), params) if eligible else ()
        rows.append({
            "sc_id": ref.sc_id,
            "malignant_cells": int(ref.malignant_cells),
            "eligible": eligible,
            "conflicts": ";".join(conflicts),
            "passed_identity": eligible and not conflicts,
            "score": profile_score(st_counts, ref.malignant_counts, params) if eligible else np.nan,
        })
    table = pd.DataFrame(rows, columns=TABLE_COLUMNS[:6])
    if table.empty:
        return table.reindex(columns=TABLE_COLUMNS)
    table["rank"] = table.score.where(table.passed_identity).rank(ascending=False, method="min").astype("Int64")
    table["rank_unfiltered"] = table.score.where(table.eligible).rank(ascending=False, method="min").astype("Int64")
    table["_group"] = np.select([table.passed_identity, table.eligible], [0, 1], 2)
    table = table.sort_values(["_group", "score", "sc_id"], ascending=[True, False, True], na_position="last")
    return table.drop(columns="_group").reset_index(drop=True)


def match_reference(
    st_counts: pd.Series,
    references: Iterable[ReferenceProfile],
    params: MatchParameters = DEFAULT_PARAMETERS,
) -> MatchResult:
    """Return the best-scoring candidate that passed the identity filter, with the full table."""
    table = rank_references(st_counts, references, params)
    kept = table[table.passed_identity.astype(bool)] if not table.empty else table
    if kept.empty:
        return MatchResult(pick=None, score=None, table=table)
    return MatchResult(pick=str(kept.sc_id.iloc[0]), score=float(kept.score.iloc[0]), table=table)
