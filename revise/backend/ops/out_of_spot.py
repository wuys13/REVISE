"""Out-of-spot (gap) cells for sc-SVC super-resolution.

Spot-based sST measures only the tissue under its spots; nuclei between spots (about 70% of a Visium section) have no
measured parent. With ``algorithm.sst_out_of_spot: true`` the input carries those nuclei in
``uns['revise_out_of_spot_cells']`` together with a cell type per nucleus (from an image model run before the engine), and
the engine gives each one an expression profile from the reconstructed in-spot cells of the same type in nearby spots:
by default (payload ``expression: weighted``) a Gaussian-weighted mean of the per-(spot, type) mean SVC profiles within
``max_distance``; with ``expression: nearest_donor`` the (spot, type) profile of the nearest spot holding the type (a
reconstructed in-spot profile, not an average of several spots, so gap cells do not form a continuum between types);
the reference type mean when no spot within ``max_distance`` holds the type. Gap cells are published apart from the in-spot SVC: they have no parent spot, so
the parent-spot contracts of the in-spot output (conservation, ``spot_name``) do not apply to them.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import pandas as pd

OUT_OF_SPOT_KEY = "revise_out_of_spot_cells"
_REQUIRED = ("cell_id", "x", "y", "cell_type", "bandwidth", "max_distance")
EXPRESSION_MODES = ("weighted", "nearest_donor")


@dataclass(frozen=True)
class OutOfSpotCells:
    cells: pd.DataFrame  # cell_id (str), x, y (float), cell_type (normalized str)
    bandwidth: float
    max_distance: float
    source: str
    expression: str = "weighted"


def normalize_type(value) -> str:
    return str(value).replace("/", "_")


def read_out_of_spot_cells(payload, *, types, reserved_ids=()) -> OutOfSpotCells:
    """Validate ``uns['revise_out_of_spot_cells']``: equal-length cell_id / x / y / cell_type, positive bandwidth and
    max_distance in the spot-coordinate unit, types from the reference axis ('/' and '_' spellings are the same type),
    ids unique and distinct from the in-spot virtual cells."""
    if not isinstance(payload, Mapping):
        raise ValueError(f"uns['{OUT_OF_SPOT_KEY}'] must be a mapping")
    missing = [key for key in _REQUIRED if key not in payload]
    if missing:
        raise ValueError(f"uns['{OUT_OF_SPOT_KEY}'] is missing {missing}")
    ids = np.asarray(payload["cell_id"]).astype(str).ravel()
    x = np.asarray(payload["x"], dtype=np.float64).ravel()
    y = np.asarray(payload["y"], dtype=np.float64).ravel()
    labels = np.array([normalize_type(v) for v in np.asarray(payload["cell_type"]).ravel()], dtype=object)
    if not (len(ids) == len(x) == len(y) == len(labels)):
        raise ValueError(f"uns['{OUT_OF_SPOT_KEY}'] fields differ in length")
    if len(ids) == 0:
        raise ValueError(f"uns['{OUT_OF_SPOT_KEY}'] holds no cells")
    if pd.Index(ids).has_duplicates:
        raise ValueError("out-of-spot cell ids must be unique")
    clash = sorted(set(ids) & {str(v) for v in reserved_ids})
    if clash:
        raise ValueError(f"out-of-spot cell ids collide with in-spot cells: {clash[:5]}")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("out-of-spot coordinates must be finite")
    known = {normalize_type(t) for t in types}
    unknown = sorted(set(labels) - known)
    if unknown:
        raise ValueError(f"out-of-spot cell types are not reference types: {unknown}")
    bandwidth = float(np.asarray(payload["bandwidth"]).ravel()[0])
    max_distance = float(np.asarray(payload["max_distance"]).ravel()[0])
    if not (np.isfinite(bandwidth) and bandwidth > 0 and np.isfinite(max_distance) and max_distance > 0):
        raise ValueError("out-of-spot bandwidth and max_distance must be positive")
    source = str(np.asarray(payload.get("source", "unspecified")).ravel()[0]) if "source" in payload else "unspecified"
    expression = str(np.asarray(payload["expression"]).ravel()[0]) if "expression" in payload else "weighted"
    if expression not in EXPRESSION_MODES:
        raise ValueError(f"out-of-spot expression must be one of {EXPRESSION_MODES}, got {expression!r}")
    cells = pd.DataFrame({"cell_id": ids, "x": x, "y": y, "cell_type": labels})
    return OutOfSpotCells(cells, bandwidth, max_distance, source, expression)


def type_profiles(svc_x, cell_spots, cell_types):
    """Mean expression per (spot, type) of the in-spot cells -> (keys DataFrame[spot, cell_type], matrix)."""
    frame = pd.DataFrame({"spot": np.asarray(cell_spots).astype(str),
                          "cell_type": [normalize_type(v) for v in np.asarray(cell_types)]})
    groups = frame.groupby(["spot", "cell_type"], sort=True).indices
    keys = pd.DataFrame(list(groups), columns=["spot", "cell_type"])
    values = np.asarray(svc_x, dtype=np.float64)
    matrix = (np.vstack([values[idx].mean(axis=0) for idx in groups.values()])
              if groups else np.zeros((0, values.shape[1])))
    return keys, matrix


def out_of_spot_expression(cells, svc_x, svc_spots, svc_types, spot_names, spot_xy, fallback, *, bandwidth,
                           max_distance, mode="weighted"):
    """Expression of each gap cell (rows of ``cells``) from the same-type (spot, type) profiles of spots within
    max_distance: their Gaussian-weighted mean (mode 'weighted') or the nearest one's (mode 'nearest_donor');
    reference type mean (``fallback``: DataFrame types x genes) where none holds the type. Returns (matrix, fallback
    mask)."""
    if mode not in EXPRESSION_MODES:
        raise ValueError(f"unknown out-of-spot expression mode {mode!r}")
    from scipy.spatial import cKDTree

    keys, profiles = type_profiles(svc_x, svc_spots, svc_types)
    position = pd.Series(np.arange(len(spot_names)), index=pd.Index(np.asarray(spot_names).astype(str)))
    spot_xy = np.asarray(spot_xy, dtype=np.float64)
    fallback = fallback.copy()
    fallback.index = [normalize_type(v) for v in fallback.index]
    out = np.zeros((len(cells), np.asarray(svc_x).shape[1]), dtype=np.float64)
    used_fallback = np.zeros(len(cells), dtype=bool)
    xy = cells[["x", "y"]].to_numpy(dtype=np.float64)
    labels = cells["cell_type"].to_numpy()
    for cell_type in np.unique(labels):
        rows = np.flatnonzero(labels == cell_type)
        holders = np.flatnonzero(keys["cell_type"].to_numpy() == cell_type)
        if holders.size and mode == "nearest_donor":
            holder_xy = spot_xy[position.reindex(keys["spot"].to_numpy()[holders]).to_numpy()]
            distance, nearest = cKDTree(holder_xy).query(xy[rows], distance_upper_bound=max_distance)
            ok = np.isfinite(distance)
            out[rows[ok]] = profiles[holders[nearest[ok]]]
        elif holders.size:
            holder_xy = spot_xy[position.reindex(keys["spot"].to_numpy()[holders]).to_numpy()]
            distances = cKDTree(xy[rows]).sparse_distance_matrix(cKDTree(holder_xy), max_distance, output_type="coo_matrix")
            weights = distances.copy()
            weights.data = np.exp(-(distances.data ** 2) / (2.0 * bandwidth ** 2))  # zero distances stay (weight 1)
            weights = weights.tocsr()
            total = np.asarray(weights.sum(axis=1)).ravel()
            ok = total > 0
            if ok.any():
                out[rows[ok]] = (weights[ok] @ profiles[holders]) / total[ok, None]
        else:
            ok = np.zeros(rows.size, dtype=bool)
        missing = rows[~ok]
        if missing.size:
            out[missing] = fallback.loc[cell_type].to_numpy(dtype=np.float64)
            used_fallback[missing] = True
    return out, used_fallback


def nearest_spots(cells, spot_names, spot_xy):
    from scipy.spatial import cKDTree

    distance, index = cKDTree(np.asarray(spot_xy, dtype=np.float64)).query(cells[["x", "y"]].to_numpy(dtype=np.float64))
    return np.asarray(spot_names).astype(str)[index], distance


__all__ = [
    "EXPRESSION_MODES",
    "OUT_OF_SPOT_KEY",
    "OutOfSpotCells",
    "nearest_spots",
    "out_of_spot_expression",
    "read_out_of_spot_cells",
    "type_profiles",
]
