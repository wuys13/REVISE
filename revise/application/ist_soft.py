"""Evidence-weighted mapping of reference cells onto the spatial cells of one broad type.

A spatial cell receives the average of the reference cells of its type, each weighted by how well
its panel profile explains the panel counts measured in the cell::

    w_ij  proportional to  b_j * exp(-n_ij * (1 - BC_ij) / T)

``BC`` is the Bhattacharyya coefficient of the two panel profiles (row proportions), ``b`` a prior
over donors, ``T`` the temperature and ``n_ij`` the evidence scale.  With ``n_ij = 4 N_i`` (``N_i``
the panel counts of the cell) and ``T = 1`` the exponent is the second-order multinomial
log-likelihood of the cell's counts under the donor profile, so cells with few counts are averaged
over many donors and cells with many counts over few.  Rows are independent: the donor side has no
marginal constraint, so no donor has to be used, and the result does not depend on how the rows are
blocked.

The temperature is calibrated on the panel itself (:func:`calibrate_temperature`): genes are held
out in folds, predicted from the others, and the temperature is the sharpest one at which the
predicted deviations from the type mean are no larger than the measured ones support.

For the genes the platform measured, the mapped profile is the prior of the cell's rate and the
cell's own counts update it (:func:`shrinkage`).  With a Gamma prior of mean ``e`` (the mapped
profile on the scale of the measured counts, :func:`expected_counts`) and shape ``k``, the posterior
mean after counting ``x`` molecules is ``e * (x + k) / (e + k)``: the own count with weight
``e / (e + k)`` and the mapped value with the rest.  ``k`` is chosen per gene from molecules held
out by thinning (:func:`thin`, :func:`calibrate_strength`).  The detection efficiency that puts the
mapped profile on the measured scale is one value per gene for the whole slice
(:func:`efficiency`), so a type whose measured level differs from the reference keeps that
difference to the extent that its own counts support it.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
from scipy import sparse

DEPTH_MODES = ("none", "query", "harmonic")
TEMPERATURES = tuple(float(2.0 ** power) for power in range(-10, 13))
STRENGTHS = tuple(float(2.0 ** power) for power in range(-10, 11)) + (float("inf"),)


def dense32(matrix: Any) -> np.ndarray:
    values = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
    return np.ascontiguousarray(values, dtype=np.float32)


def type_neighbours(coordinates: np.ndarray, k: int, radius: float | None = None) -> sparse.csr_matrix:
    """Row-normalised graph of the ``k`` nearest cells among ``coordinates`` (one broad type).

    Neighbours farther than ``radius`` are left out; a cell without neighbours has an empty row.
    """
    from scipy.spatial import cKDTree

    coordinates = np.asarray(coordinates, dtype=np.float64)
    n = coordinates.shape[0]
    if n < 2 or k < 1:
        return sparse.csr_matrix((n, n), dtype=np.float32)
    k = min(int(k), n - 1)
    distances, indices = cKDTree(coordinates).query(coordinates, k=k + 1)
    rows = np.repeat(np.arange(n), k + 1)
    columns = indices.ravel()
    keep = (columns != rows) & np.isfinite(distances.ravel())
    if radius is not None:
        keep &= distances.ravel() <= float(radius)
    # A duplicated coordinate can push the cell itself out of its own neighbour list; cap at k per row.
    graph = sparse.csr_matrix((np.ones(int(keep.sum()), dtype=np.float32), (rows[keep], columns[keep])), shape=(n, n))
    graph.sum_duplicates()
    counts = np.asarray(graph.sum(axis=1)).ravel()
    scale = np.divide(1.0, counts, out=np.zeros_like(counts), where=counts > 0)
    return (sparse.diags(scale.astype(np.float32)) @ graph).tocsr()


def smooth(counts: np.ndarray, graph: sparse.csr_matrix, weight: float) -> np.ndarray:
    """``(1 - weight) * own + weight * neighbour mean``; cells without neighbours keep their own counts."""
    counts = dense32(counts)
    if weight <= 0 or graph.nnz == 0:
        return counts
    connected = np.asarray(graph.sum(axis=1)).ravel() > 0
    out = counts.copy()
    out[connected] = (1.0 - weight) * counts[connected] + weight * np.asarray(graph @ counts)[connected]
    return out


def gene_factors(query: np.ndarray, donors: np.ndarray, *, limit: float = 20.0) -> np.ndarray:
    """Per-gene factor that brings the donors' mean panel profile onto the measured one of the type."""
    q = np.asarray(query.sum(axis=0), dtype=np.float64).ravel()
    d = np.asarray(donors.sum(axis=0), dtype=np.float64).ravel()
    q = q / q.sum() if q.sum() > 0 else q
    d = d / d.sum() if d.sum() > 0 else d
    factor = np.divide(q, d, out=np.ones_like(q), where=(d > 0) & (q > 0))
    return np.clip(factor, 1.0 / limit, limit).astype(np.float32)


def _roots(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    totals = np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()
    scale = np.divide(1.0, np.sqrt(totals), out=np.zeros_like(totals), where=totals > 0)
    return np.sqrt(counts, dtype=np.float32) * scale[:, None].astype(np.float32), totals


def _evidence(query_depth: np.ndarray, donor_depth: np.ndarray, mode: str) -> np.ndarray | float:
    if mode == "none":
        return 1.0
    if mode == "query":
        return (4.0 * query_depth)[:, None].astype(np.float32)
    if mode == "harmonic":
        n, m = query_depth[:, None], donor_depth[None, :]
        return (4.0 * n * m / np.maximum(n + m, 1e-12)).astype(np.float32)
    raise ValueError(f"depth must be one of {DEPTH_MODES}, not {mode!r}")


def _softmax(logits: np.ndarray) -> np.ndarray:
    logits -= logits.max(axis=1, keepdims=True)
    np.exp(logits, out=logits)
    logits /= logits.sum(axis=1, keepdims=True)
    return logits


def weights(coefficient: np.ndarray, evidence: np.ndarray | float, temperature: float,
            log_prior: np.ndarray | None = None) -> np.ndarray:
    """Row-normalised donor weights from Bhattacharyya coefficients (rows x donors)."""
    logits = np.asarray(coefficient, dtype=np.float32) - 1.0
    if np.isinf(temperature):
        logits[:] = 0.0
    else:
        logits *= evidence
        logits /= np.float32(temperature)
    if log_prior is not None:
        logits += log_prior
    return _softmax(logits)


def mapping_blocks(query: np.ndarray, donors: np.ndarray, *, temperature: float, depth: str = "query",
                   query_depth: np.ndarray | None = None, prior_table: np.ndarray | None = None,
                   prior_rows: np.ndarray | None = None, block_entries: int = 50_000_000):
    """Yield ``(rows, weights)`` for consecutive blocks of query cells: ``weights`` is rows x donors, rows sum to one.

    ``query``: cells x panel genes (already smoothed), ``donors``: donors x the same genes (already
    gene-scaled).  ``prior_table`` (groups x donors, log scale) with ``prior_rows`` (group of each
    cell) is the donor prior; without it the prior is uniform.  ``query_depth`` are the counts that
    set the evidence scale (default: the row totals of ``query``).  A cell without panel counts gets
    the prior alone.
    """
    query, donors = dense32(query), dense32(donors)
    n, d = query.shape[0], donors.shape[0]
    if d == 0:
        raise ValueError("soft mapping needs at least one donor")
    root_q, total_q = _roots(query)
    root_d, total_d = _roots(donors)
    depth_q = total_q if query_depth is None else np.asarray(query_depth, dtype=np.float64)
    step = max(1, int(block_entries) // d)
    for start in range(0, n, step):
        rows = slice(start, min(start + step, n))
        log_prior = None if prior_table is None else prior_table[prior_rows[rows]]
        w = weights(root_q[rows] @ root_d.T, _evidence(depth_q[rows], total_d, depth), temperature, log_prior)
        empty = total_q[rows] <= 0
        if empty.any():
            w[empty] = 1.0 / d if log_prior is None else _softmax(log_prior[empty].astype(np.float32))
        yield rows, w


def effective_number(w: np.ndarray) -> np.ndarray:
    """Exponential of the entropy of each row of weights: how many donors a cell is averaged over."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.exp(-(w * np.log(w, out=np.zeros_like(w), where=w > 0)).sum(axis=1))


def soft_map(query: np.ndarray, donors: np.ndarray, projections: Sequence[Any], *, temperature: float,
             depth: str = "query", query_depth: np.ndarray | None = None, prior_table: np.ndarray | None = None,
             prior_rows: np.ndarray | None = None, block_entries: int = 50_000_000) -> tuple[list[np.ndarray], dict]:
    """Project donor matrices onto the query cells of one type (see :func:`mapping_blocks`).

    ``projections``: matrices with one row per donor, each returned as cells x columns.
    """
    n, d = query.shape[0], donors.shape[0]
    dense_projections = [dense32(p) if not sparse.issparse(p) or p.shape[1] <= 4096 else p.tocsr() for p in projections]
    outputs = [np.zeros((n, p.shape[1]), dtype=np.float32) for p in dense_projections]
    effective = np.zeros(n, dtype=np.float32)
    top = np.zeros(n, dtype=np.float32)
    usage = np.zeros(d, dtype=np.float64)
    for rows, w in mapping_blocks(query, donors, temperature=temperature, depth=depth, query_depth=query_depth,
                                  prior_table=prior_table, prior_rows=prior_rows, block_entries=block_entries):
        effective[rows] = effective_number(w)
        top[rows] = w.max(axis=1)
        usage += w.sum(axis=0, dtype=np.float64)
        for out, projection in zip(outputs, dense_projections):
            product = w @ projection
            out[rows] = product.toarray() if sparse.issparse(product) else product
    stats = dict(effective_donors=effective, top_weight=top, donor_usage=usage)
    return outputs, stats


def calibrate_temperature(own: np.ndarray, query: np.ndarray, donors: np.ndarray, *, depth: str = "query",
                          temperatures: Sequence[float] = TEMPERATURES, folds: int = 5, max_cells: int = 3000,
                          max_donors: int = 20000, seed: int = 0, prior_table: np.ndarray | None = None,
                          prior_rows: np.ndarray | None = None) -> dict:
    """Temperature of one type from panel genes held out in folds.

    ``own``: measured panel counts of the cells; ``query``: the (smoothed) counts used for matching;
    ``donors``: donor panel counts on the same genes.  For each temperature the genes of a fold are
    predicted from the other genes (as a share of the cell's counts on those genes) and compared with
    the cell's own counts.  Per gene both sides are divided by their mean, which removes differences
    in detection efficiency between the two technologies, and centred.

    ``slope`` is the regression of the measured deviations on the predicted ones: below one the
    predicted deviations are larger than the measurement supports, above one smaller.  Noise in the
    measurement does not bias it.  The chosen temperature is the sharpest with a slope of at least
    one; when none reaches one the widest is returned and ``calibrated`` is false.
    """
    own, query, donors = dense32(own), dense32(query), dense32(donors)
    rng = np.random.default_rng(seed)
    n, d, g = query.shape[0], donors.shape[0], query.shape[1]
    cells = np.sort(rng.choice(n, max_cells, replace=False)) if n > max_cells else np.arange(n)
    picked = np.sort(rng.choice(d, max_donors, replace=False)) if d > max_donors else np.arange(d)
    own, query, donors = own[cells], query[cells], donors[picked]
    table = None if prior_table is None else prior_table[:, picked]
    groups = None if prior_rows is None else np.asarray(prior_rows)[cells]
    temperatures = [float(t) for t in temperatures]
    folds = max(2, min(int(folds), g))
    assignment = rng.permutation(g) % folds
    root_q, root_d = np.sqrt(query), np.sqrt(donors)
    full = root_q @ root_d.T
    sums = {name: np.zeros((len(temperatures), g)) for name in ("p", "t", "pp", "tt", "pt")}
    used = np.zeros(g)
    effective = np.zeros(len(temperatures))
    for fold in range(folds):
        held = assignment == fold
        train_q = query[:, ~held].sum(axis=1, dtype=np.float64)
        train_own = own[:, ~held].sum(axis=1, dtype=np.float64)
        train_d = donors[:, ~held].sum(axis=1, dtype=np.float64)
        rows = (train_q > 0) & (train_own > 0)
        columns = train_d > 0
        if rows.sum() < 10 or columns.sum() < 2:
            continue
        numerator = (full - root_q[:, held] @ root_d[:, held].T)[np.ix_(rows, columns)]
        coefficient = numerator / np.sqrt(np.outer(train_q[rows], train_d[columns])).astype(np.float32)
        evidence = _evidence(train_own[rows], train_d[columns], depth)
        log_prior = None if table is None else table[groups[rows]][:, columns]
        truth = own[np.ix_(rows, held)] / train_own[rows][:, None]
        donor_held = donors[np.ix_(columns, held)]
        used[held] = rows.sum()
        for index, temperature in enumerate(temperatures):
            w = weights(coefficient.copy(), evidence, temperature, log_prior)
            prediction = (w @ donor_held) / (w @ train_d[columns].astype(np.float32))[:, None]
            with np.errstate(divide="ignore", invalid="ignore"):
                effective[index] += np.exp(-(w * np.log(w, out=np.zeros_like(w), where=w > 0)).sum(axis=1)).mean() / folds
            sums["p"][index, held] = prediction.sum(axis=0, dtype=np.float64)
            sums["t"][index, held] = truth.sum(axis=0, dtype=np.float64)
            sums["pp"][index, held] = (prediction.astype(np.float64) ** 2).sum(axis=0)
            sums["tt"][index, held] = (truth.astype(np.float64) ** 2).sum(axis=0)
            sums["pt"][index, held] = (prediction.astype(np.float64) * truth).sum(axis=0)
    curve = []
    for index, temperature in enumerate(temperatures):
        count = np.maximum(used, 1)
        mean_p, mean_t = sums["p"][index] / count, sums["t"][index] / count
        valid = (used > 0) & (mean_p > 0) & (mean_t > 0)
        variance_p = sums["pp"][index] / count - mean_p ** 2
        variance_t = sums["tt"][index] / count - mean_t ** 2
        covariance = sums["pt"][index] / count - mean_p * mean_t
        with np.errstate(divide="ignore", invalid="ignore"):
            relative_cov = covariance / (mean_p * mean_t)
            relative_p = variance_p / mean_p ** 2
            relative_t = variance_t / mean_t ** 2
            correlation = covariance / np.sqrt(variance_p * variance_t)
        denominator = relative_p[valid].sum()
        slope = float(relative_cov[valid].sum() / denominator) if denominator > 0 else float("nan")
        error = float((relative_p[valid] + relative_t[valid] - 2 * relative_cov[valid]).mean()) if valid.any() else float("nan")
        usable = valid & np.isfinite(correlation)
        curve.append(dict(temperature=temperature, slope=slope, error=error, genes=int(valid.sum()),
                          correlation=float(np.median(correlation[usable])) if usable.any() else float("nan"),
                          spread=float(np.sqrt(relative_p[valid].mean())) if valid.any() else float("nan"),
                          effective_donors=float(effective[index])))
    slopes = np.array([c["slope"] for c in curve])
    reached = np.flatnonzero(np.isfinite(slopes) & (slopes >= 1.0))
    errors = np.array([c["error"] for c in curve])
    best_error = int(np.nanargmin(errors)) if np.isfinite(errors).any() else len(curve) - 1
    chosen = int(reached[0]) if len(reached) else len(curve) - 1
    return dict(temperature=temperatures[chosen], calibrated=bool(len(reached)), index=chosen,
                error_temperature=temperatures[best_error], cells=int(len(cells)), donors=int(len(picked)),
                folds=folds, depth=depth, curve=curve)


def depth_shares(own: np.ndarray, mapped: np.ndarray) -> np.ndarray:
    """Each cell's measured depth distributed by its mapped profile of the measured genes."""
    own = np.asarray(own, dtype=np.float64)
    mapped = np.asarray(mapped, dtype=np.float64)
    total = mapped.sum(axis=1, keepdims=True)
    return own.sum(axis=1, keepdims=True) * np.divide(mapped, total, out=np.zeros_like(mapped), where=total > 0)


def efficiency(measured: np.ndarray, predicted: np.ndarray) -> np.ndarray:
    """Per-gene ratio of the measured totals to the totals of :func:`depth_shares`; one where nothing is predicted."""
    measured = np.asarray(measured, dtype=np.float64)
    predicted = np.asarray(predicted, dtype=np.float64)
    return np.divide(measured, predicted, out=np.ones_like(measured), where=predicted > 0)


def expected_counts(own: np.ndarray, mapped: np.ndarray, factor: np.ndarray | None = None) -> np.ndarray:
    """The mapped profile of the measured genes on the scale of the measured counts.

    Each cell gets its own depth distributed by its mapped profile; each gene is then multiplied by
    its detection efficiency ``factor`` (measured over predicted totals).  Without ``factor`` the
    efficiency is taken from these cells alone, which brings every gene to their measured total.
    """
    expected = depth_shares(own, mapped)
    if factor is None:
        factor = efficiency(np.asarray(own, dtype=np.float64).sum(axis=0), expected.sum(axis=0))
    return expected * np.asarray(factor, dtype=np.float64)[None, :]


def shrinkage(own: np.ndarray, expected: np.ndarray, strength: np.ndarray | float) -> np.ndarray:
    """Posterior mean rate over prior mean, ``(x + k) / (e + k)``, per cell and gene.

    ``strength`` (``k``) is a scalar or one value per gene: infinite keeps the mapped value, zero
    returns the own count (where the mapped value is zero the factor is one).
    """
    own = np.asarray(own, dtype=np.float64)
    expected = np.asarray(expected, dtype=np.float64)
    k = np.broadcast_to(np.asarray(strength, dtype=np.float64), (own.shape[1],))
    finite = np.isfinite(k)
    factor = np.ones_like(own)
    denominator = expected[:, finite] + k[finite]
    factor[:, finite] = np.divide(own[:, finite] + k[finite], denominator, out=np.ones_like(denominator),
                                  where=denominator > 0)
    return factor


def thin(counts: np.ndarray, rng: np.random.Generator, share: float = 0.5) -> tuple[np.ndarray, np.ndarray] | None:
    """Two independent parts of integer counts (binomial thinning); ``None`` when the counts are not integers."""
    counts = np.asarray(counts)
    whole = np.rint(counts)
    if counts.size and not np.allclose(counts, whole, atol=1e-6):
        return None
    whole = whole.astype(np.int64)
    first = rng.binomial(whole, share)
    return first.astype(np.float32), (whole - first).astype(np.float32)


def calibrate_strength(first: np.ndarray, second: np.ndarray, expected: np.ndarray, *,
                       strengths: Sequence[float] = STRENGTHS, mode: str = "auto", min_cells: int = 500,
                       folds: int = 2, floor: float = 1e-4) -> dict:
    """Shape of the Gamma prior, from molecules of the same cells held out by thinning.

    ``first`` and ``second`` are the two parts of the counts, ``expected`` the expected counts of
    ``first`` obtained by mapping ``first`` alone.  With shape ``k`` the second part is negative
    binomial given the first (shape ``k + x1``, rate ``k / e + 1``); the score of a ``k`` is the log
    predictive likelihood of the second part.

    ``mode``: ``gene`` (one ``k`` per gene), ``pooled`` (one for all genes) or ``auto``: the cells are
    split in ``folds``, each fold is predicted with the choice made on the others, and one value per
    gene is used only when that beats one pooled value.  Fewer than ``min_cells`` cells always pool.
    """
    from scipy.special import gammaln

    if mode not in ("auto", "gene", "pooled"):
        raise ValueError("strength mode must be auto, gene or pooled")
    first = np.asarray(first, dtype=np.float64)
    second = np.asarray(second, dtype=np.float64)
    expected = np.maximum(np.asarray(expected, dtype=np.float64), floor)
    strengths = [float(k) for k in strengths]
    cells, genes = first.shape
    folds = max(2, int(folds))
    fold = np.arange(cells) % folds
    likelihood = np.zeros((folds, len(strengths), genes))
    constant = gammaln(second + 1.0)
    for index, k in enumerate(strengths):
        if np.isinf(k):
            values = second * np.log(expected) - expected - constant
        else:
            shape, rate = k + first, k / expected + 1.0
            values = (gammaln(shape + second) - gammaln(shape) - constant + shape * np.log(rate / (rate + 1.0))
                      - second * np.log(rate + 1.0))
        for f in range(folds):
            likelihood[f, index] = values[fold == f].sum(axis=0)
    total = likelihood.sum(axis=0)
    pooled = int(np.argmax(total.sum(axis=1)))
    held_gene = held_pooled = 0.0
    for f in range(folds):
        rest = total - likelihood[f]
        held_gene += likelihood[f][np.argmax(rest, axis=0), np.arange(genes)].sum()
        held_pooled += likelihood[f][int(np.argmax(rest.sum(axis=1)))].sum()
    per_gene = cells >= min_cells and (mode == "gene" or (mode == "auto" and held_gene > held_pooled))
    best = np.argmax(total, axis=0) if per_gene else np.full(genes, pooled)
    scale = max(cells, 1)
    return dict(strength=np.array([strengths[i] for i in best]), pooled=strengths[pooled], per_gene=bool(per_gene),
                cells=int(cells), held_out_gene=float(held_gene / scale), held_out_pooled=float(held_pooled / scale),
                curve=[dict(strength=k, likelihood=float(total[i].sum() / scale)) for i, k in enumerate(strengths)])
