"""Select donor IDs before the local TACCO posterior's cluster axis is merged."""
import json

import numpy as np
import pandas as pd


MIN_SHARE = 0.25
MIN_RELATIVE = 0.8


def soft_candidates(spatial, expression, broad, *, namespace):
    scores = expression.obsm["SVC_cluster"]
    if not isinstance(scores, pd.DataFrame) or not scores.index.equals(expression.obs_names):
        raise ValueError("TACCO cluster scores must align to reference cell IDs")
    if not expression.obs_names.is_unique or not scores.columns.is_unique:
        raise ValueError("TACCO donor IDs and cluster columns must be unique")
    missing = set(spatial.obs["SVC_cluster"]) - set(expression.obs["SVC_cluster"])
    result = {}
    if not missing:
        return result
    values = scores.to_numpy(dtype=float)
    valid = np.isfinite(values).all(axis=1) & (values >= 0).all(axis=1)
    total = values.sum(axis=1)
    peak = values.max(axis=1)
    for label in missing:
        index = scores.columns.get_loc(label)
        support = values[:, index]
        qualified = valid & (total > 0) & (support >= MIN_SHARE * total) & (support >= MIN_RELATIVE * peak)
        key = json.dumps([broad, str(label)], ensure_ascii=False, separators=(",", ":")) if namespace else str(label)
        result[key] = expression.obs_names[qualified].tolist()
    return result
