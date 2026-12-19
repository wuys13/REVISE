"""Posterior expression of iST cells from their own counts and the reference cells of their type.

Per broad type, a cell's profile over all reference genes is the average of the reference cells of
that type, weighted by how well each explains the cell's panel counts (:mod:`.ist_soft`).  The
temperature of the weights is calibrated on held-out panel genes, so the profile is only as specific
as the panel can verify.  For the genes the platform measured, the mapped value is then updated with
the cell's own counts; how far is calibrated per gene on held-out molecules.

Nothing here reads labels other than the broad type of each cell, and no evaluation metric is used.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import sparse

from . import ist_soft as soft

ESTIMATOR = "posterior"
DEFAULTS = {"temperature": "auto", "strength": "auto", "efficiency": "type", "depth": "harmonic"}
STRENGTH_MODES = ("auto", "auto_gene", "auto_type")
_STRENGTH_MODE = {"auto": "auto", "auto_gene": "gene", "auto_type": "pooled"}
EFFICIENCY_MODES = ("type", "global", "measured")
THINNED_CELLS = 20_000
CHUNK_ENTRIES = 500_000_000


def compile_posterior_options(options: dict[str, Any] | None) -> dict[str, Any]:
    """Validated options of the posterior estimator.

    ``temperature``: ``auto`` or a positive number.  ``strength``: ``auto`` (one value per gene and
    type where held-out molecules support that, else one per type), ``auto_gene`` (always per gene),
    ``auto_type`` (one per type), a non-negative number, or ``None`` to leave the mapped values as
    they are.  ``efficiency``: where the per-gene detection efficiency comes from: ``type`` (one
    per gene and type: every type mean follows the reference), ``global`` (one per gene for the
    slice) or ``measured`` (the type's value for the prior, the global one for the output: the type
    means follow the measurement).  ``depth``: the evidence scale of the weights (:mod:`.ist_soft`):
    ``harmonic`` counts the sampling noise of both the cell and the reference cell, ``query`` that of
    the cell alone, ``none`` neither.
    """
    supplied = dict(options or {})
    unknown = sorted(set(supplied) - set(DEFAULTS))
    if unknown:
        raise ValueError(f"posterior options contain unsupported key(s): {', '.join(unknown)}")
    values = {**DEFAULTS, **supplied}

    def number(value, low_open: bool) -> bool:
        if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
            return False
        return bool(np.isfinite(value) and (value > 0 if low_open else value >= 0))

    if values["temperature"] != "auto" and not number(values["temperature"], True):
        raise ValueError("posterior temperature must be auto or a positive number")
    if values["strength"] is not None and values["strength"] not in STRENGTH_MODES and not number(values["strength"], False):
        raise ValueError("posterior strength must be auto, auto_type, a non-negative number or null")
    if values["depth"] not in soft.DEPTH_MODES:
        raise ValueError(f"posterior depth must be one of {', '.join(soft.DEPTH_MODES)}")
    if values["efficiency"] not in EFFICIENCY_MODES:
        raise ValueError(f"posterior efficiency must be one of {', '.join(EFFICIENCY_MODES)}")
    for key in ("temperature", "strength"):
        if values[key] is not None and not isinstance(values[key], str):
            values[key] = float(values[key])
    return values


def _columns(curve: list[dict]) -> dict[str, list]:
    """A list of records as one list per field (storable in AnnData.uns)."""
    return {key: [float(row[key]) for row in curve] for key in curve[0]} if curve else {}


def posterior_expression(counts, types, donor_panel, donor_types, donor_full, panel_columns, *,
                         temperature="auto", strength="auto", efficiency="type", depth="harmonic", seed: int = 0,
                         block_entries: int = 50_000_000) -> tuple[np.ndarray, dict, dict]:
    """Expression of every cell over the columns of ``donor_full``.

    ``counts``: cells x panel genes, ``donor_panel``: reference cells x the same genes,
    ``donor_full``: reference cells x output genes, ``panel_columns``: the column of each panel gene in
    ``donor_full`` (``donor_full[:, panel_columns]`` equals ``donor_panel``).  ``types`` and
    ``donor_types`` give the broad type of the cells and of the reference cells.

    Returns the output (float32), per-type records and per-cell arrays (``effective_donors``,
    ``own_share``: the share of the cell's posterior counts on the panel that are its own molecules).
    """
    options = compile_posterior_options(dict(temperature=temperature, strength=strength, efficiency=efficiency,
                                             depth=depth))
    counts = sparse.csr_matrix(counts)
    donor_panel = sparse.csr_matrix(donor_panel)
    donor_full = sparse.csr_matrix(donor_full)
    types = np.asarray(types, dtype=str)
    donor_types = np.asarray(donor_types, dtype=str)
    panel_columns = np.asarray(panel_columns, dtype=np.int64)
    n, genes = counts.shape[0], donor_full.shape[1]
    if counts.shape[1] != donor_panel.shape[1] or len(panel_columns) != counts.shape[1]:
        raise ValueError("counts, donor_panel and panel_columns must describe the same panel genes")
    if len(types) != n or len(donor_types) != donor_panel.shape[0] or donor_full.shape[0] != donor_panel.shape[0]:
        raise ValueError("types and donor matrices do not match the number of cells")
    names = sorted(set(types))
    absent = [name for name in names if not (donor_types == name).any()]
    if absent:
        raise ValueError(f"no reference cells for type(s): {', '.join(absent)}")

    output = np.zeros((n, genes), dtype=np.float32)
    effective = np.zeros(n, dtype=np.float32)
    own_share = np.full(n, np.nan, dtype=np.float32)
    records: dict[str, dict] = {}
    parts: dict[str, dict] = {}
    for name in names:
        rows = np.flatnonzero(types == name)
        donors = np.flatnonzero(donor_types == name)
        own = soft.dense32(counts[rows])
        panel = soft.dense32(donor_panel[donors])
        record: dict[str, Any] = dict(cells=int(len(rows)), donors=int(len(donors)))
        value = options["temperature"]
        if value == "auto":
            calibration = soft.calibrate_temperature(own, own, panel, depth=options["depth"], seed=seed)
            value = calibration["temperature"]
            record.update(temperature_calibrated=bool(calibration["calibrated"]),
                          error_temperature=float(calibration["error_temperature"]),
                          temperature_curve=_columns(calibration["curve"]))
        record["temperature"] = float(value)
        full = donor_full[donors].tocsc()
        chunk = max(256, CHUNK_ENTRIES // max(len(donors), 1))
        mapped = np.zeros(own.shape, dtype=np.float64)
        usage = np.zeros(len(donors), dtype=np.float64)
        for block, w in soft.mapping_blocks(own, panel, temperature=float(value), depth=options["depth"],
                                            block_entries=block_entries):
            target = rows[block]
            for start in range(0, genes, chunk):
                dense = full[:, start:start + chunk].toarray().astype(np.float32, copy=False)
                output[target, start:start + chunk] = w @ dense
            mapped[block] = w @ panel
            effective[target] = soft.effective_number(w)
            usage += w.sum(axis=0, dtype=np.float64)
        usage /= max(usage.sum(), 1e-12)
        with np.errstate(divide="ignore", invalid="ignore"):
            used = float(np.exp(-(usage * np.log(usage, out=np.zeros_like(usage), where=usage > 0)).sum()))
        record.update(effective_donors_median=float(np.median(effective[rows])),
                      effective_donors_p10=float(np.percentile(effective[rows], 10)),
                      effective_donors_p90=float(np.percentile(effective[rows], 90)), donors_used_effective=used)
        records[name] = record
        if options["strength"] is None:
            continue
        part = dict(rows=rows, own=own, mapped=mapped)
        if options["strength"] in STRENGTH_MODES:
            rng = np.random.default_rng(seed)
            halves = soft.thin(own, rng)
            if halves is not None:
                first, second = halves
                pick = (np.sort(rng.choice(len(rows), THINNED_CELLS, replace=False)) if len(rows) > THINNED_CELLS
                        else np.arange(len(rows)))
                thinned, _ = soft.soft_map(first[pick], panel, [panel], temperature=float(value), depth=options["depth"],
                                           query_depth=np.asarray(first[pick].sum(axis=1), dtype=np.float64),
                                           block_entries=block_entries)
                part["thinned"] = dict(first=first[pick], second=second[pick], weight=len(rows) / len(pick),
                                       shares=soft.depth_shares(first[pick], thinned[0]))
        parts[name] = part
    if parts:
        _update_measured(output, own_share, parts, records, panel_columns, options)
    return output, records, dict(effective_donors=effective, own_share=own_share)


def _efficiencies(own_sums: dict, share_sums: dict, mode: str) -> tuple[dict, dict]:
    """Per-gene detection efficiency of each type for the prior and for the output."""
    overall = soft.efficiency(sum(own_sums.values()), sum(share_sums.values()))
    by_type = {name: soft.efficiency(own_sums[name], share_sums[name]) for name in own_sums}
    prior = {name: overall if mode == "global" else by_type[name] for name in own_sums}
    target = {name: by_type[name] if mode == "type" else overall for name in own_sums}
    return prior, target


def _update_measured(output, own_share, parts, records, panel_columns, options) -> None:
    """Update the mapped values of the panel genes with the cells' own counts, in place."""
    mode, strength_option = options["efficiency"], options["strength"]
    shares = {name: soft.depth_shares(part["own"], part["mapped"]) for name, part in parts.items()}
    prior, target = _efficiencies({name: part["own"].sum(axis=0, dtype=np.float64) for name, part in parts.items()},
                                  {name: shares[name].sum(axis=0) for name in parts}, mode)
    thinned = {name: part["thinned"] for name, part in parts.items() if "thinned" in part}
    if thinned:
        thinned_prior, _ = _efficiencies(
            {name: t["first"].sum(axis=0, dtype=np.float64) * t["weight"] for name, t in thinned.items()},
            {name: t["shares"].sum(axis=0) * t["weight"] for name, t in thinned.items()}, mode)
    for name, part in parts.items():
        record, own = records[name], part["own"]
        strength = strength_option
        if strength in STRENGTH_MODES:
            if name not in thinned:
                strength = float("inf")
                record["strength_calibrated"] = False
            else:
                t = thinned[name]
                calibration = soft.calibrate_strength(t["first"], t["second"], t["shares"] * thinned_prior[name][None, :],
                                                      mode=_STRENGTH_MODE[strength_option])
                strength = calibration["strength"]
                record.update(strength_calibrated=True, strength_pooled=float(calibration["pooled"]),
                              strength_per_gene=bool(calibration["per_gene"]),
                              strength_held_out_gene=calibration["held_out_gene"],
                              strength_held_out_pooled=calibration["held_out_pooled"],
                              strength_curve=_columns(calibration["curve"]))
        expected = shares[name] * prior[name][None, :]
        factor = soft.shrinkage(own, expected, strength)
        factor *= np.divide(prior[name], target[name], out=np.ones_like(prior[name]), where=target[name] > 0)[None, :]
        rows = part["rows"]
        block = output[rows[:, None], panel_columns[None, :]]
        output[rows[:, None], panel_columns[None, :]] = block * factor.astype(np.float32)
        k = np.broadcast_to(np.asarray(strength, dtype=np.float64), (own.shape[1],))
        with np.errstate(invalid="ignore", divide="ignore"):
            weight = np.where(np.isfinite(k)[None, :], expected / (expected + k[None, :]), 0.0)
        weight = np.nan_to_num(weight)
        posterior = weight * own + (1.0 - weight) * expected
        total = posterior.sum(axis=1)
        own_share[rows] = np.divide((weight * own).sum(axis=1), total, out=np.zeros_like(total), where=total > 0)
        record.update(strengths=[float(v) for v in k], strength_median=float(np.median(k)),
                      strength_infinite=float(np.isinf(k).mean()),
                      own_weight=float((weight * expected).sum() / max(expected.sum(), 1e-12)),
                      own_share_median=float(np.median(own_share[rows])))


def assemble_posterior(spatial, expression, *, broad_column: str, options: dict[str, Any] | None, seed: int):
    """Output matrix, metadata and per-cell columns for the carriers of one slice."""
    from .ist_ot import overlap_gene_positions, validate_matrix

    settings = compile_posterior_options(options)
    validate_matrix(spatial.X, "spatial X")
    validate_matrix(expression.X, "expression X")
    for adata, source in ((spatial, "spatial carrier"), (expression, "expression carrier")):
        if broad_column not in adata.obs:
            raise ValueError(f"{source} is missing {broad_column}")
        if adata.obs[broad_column].isna().any():
            raise ValueError(f"{source} contains null {broad_column} labels")
    spatial_positions, expression_positions = overlap_gene_positions(spatial, expression)
    spatial_x = sparse.csr_matrix(spatial.X)
    expression_x = sparse.csr_matrix(expression.X)
    output, records, cells = posterior_expression(
        spatial_x[:, spatial_positions], spatial.obs[broad_column].astype(str).to_numpy(),
        expression_x[:, expression_positions], expression.obs[broad_column].astype(str).to_numpy(),
        expression_x, expression_positions, seed=int(seed or 0), **settings)
    metadata = {
        "expression_source": "expression_carrier.X_as_is",
        "estimator": ESTIMATOR,
        "posterior_options": {key: ("none" if value is None else value) for key, value in settings.items()},
        "posterior_seed": int(seed or 0),
        "posterior_broad_column": broad_column,
        "posterior_panel_genes": int(len(spatial_positions)),
        "posterior_output_bytes": int(output.nbytes),
        "posterior_types": {str(index): dict(record, type=name) for index, (name, record) in enumerate(records.items())},
    }
    columns = {"revise_ist_effective_donors": cells["effective_donors"], "revise_ist_own_share": cells["own_share"]}
    return output, metadata, columns
