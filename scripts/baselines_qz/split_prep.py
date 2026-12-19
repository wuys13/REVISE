#!/usr/bin/env python3
"""Prepare the inputs of the archived SPLIT runner (run_split.py) for slices it could not take as staged.

The archived runner reads micron coordinates from obs x/y, the reference broad label from obs Level1, and asserts that
both matrices hold integer counts. Four Tier 1 hST slices failed those preconditions:
  * Slide-seqV2 MOp / cerebellum and Stereo-seq zf5 carry pixel / DNB coordinates without obs x/y: x/y are written as
    obsm['spatial'] * --microns-per-coordinate (scales verified from bead / bin spacing, tier1-gapfill audit 2026-12-07);
  * the Slide-seq colon reference stores counts as near-integer floats (e.g. 3831.9993): when every value lies within
    --tolerance of an integer, X is rounded; the largest deviation and the number of changed entries are recorded.
    A matrix with any value farther than --tolerance from an integer is refused (no silent conversion of normalised data).
Nothing else changes: same genes, cells, labels and counts. Writes <out>/spatial_for_split.h5ad,
<out>/reference_for_split.h5ad and <out>/split_prep.json.
"""
import argparse, json, time
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

p = argparse.ArgumentParser()
p.add_argument('--st', required=True); p.add_argument('--ref', required=True); p.add_argument('--out', required=True)
p.add_argument('--microns-per-coordinate', type=float, required=True)
p.add_argument('--reference-label', default='Level1', help='broad label column of the reference')
p.add_argument('--tolerance', type=float, default=0.01)
a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)


def counts(matrix, role):
    """Return (integer-valued matrix, record). Refuses non-count data."""
    m = sparse.csr_matrix(matrix, dtype=np.float64)
    values = m.data
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f'{role}: X has non-finite or negative values')
    deviation = np.abs(values - np.round(values))
    worst = float(deviation.max()) if values.size else 0.0
    changed = int((deviation > 0).sum())
    if worst > a.tolerance:
        raise ValueError(f'{role}: X is not counts (max distance to an integer {worst:.4g} > {a.tolerance})')
    if changed:
        m.data = np.round(values)
        m.eliminate_zeros()
    return m.astype(np.float32), dict(rounded=bool(changed), entries_changed=changed, max_abs_deviation=worst,
                                      max_value=float(values.max()) if values.size else 0.0)


record = dict(started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), config=vars(a))

st = ad.read_h5ad(a.st)
st.X, record['spatial_counts'] = counts(st.X, 'spatial')
if {'x', 'y'}.issubset(st.obs):
    record['coordinates'] = 'obs x/y already present (kept)'
else:
    if not (np.isfinite(a.microns_per_coordinate) and a.microns_per_coordinate > 0):
        raise ValueError('a positive --microns-per-coordinate is required')
    xy = np.asarray(st.obsm['spatial'], dtype=float)[:, :2] * a.microns_per_coordinate
    st.obs['x'], st.obs['y'] = xy[:, 0], xy[:, 1]
    record['coordinates'] = f"obs x/y = obsm['spatial'] * {a.microns_per_coordinate} (microns)"
spatial_path = out / 'spatial_for_split.h5ad'
st.write_h5ad(spatial_path)
record['spatial'] = dict(path=str(spatial_path), shape=list(st.shape))
del st

ref = ad.read_h5ad(a.ref)
ref.X, record['reference_counts'] = counts(ref.X, 'reference')
if a.reference_label not in ref.obs:
    raise ValueError(f'reference lacks label column {a.reference_label}')
if a.reference_label != 'Level1':
    ref.obs['Level1'] = ref.obs[a.reference_label]
reference_path = out / 'reference_for_split.h5ad'
ref.write_h5ad(reference_path)
record['reference'] = dict(path=str(reference_path), shape=list(ref.shape), label=a.reference_label,
                           n_types=int(ref.obs['Level1'].nunique()))
record['finished_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
(out / 'split_prep.json').write_text(json.dumps(record, indent=2))
print('SPLIT PREP OK', json.dumps(record), flush=True)
