"""Official STIE (zhushijia/STIE, R) on one sST placement-bench case: route 4a, EM over spot expression
(NNLS on the reference signature) and per-type Gaussian nuclear morphology.

STIE gets the harness nuclei of the engine-kept spots (`cells_on_spot`) with nuclear morphology from the harness
StarDist masks (area, eccentricity, solidity, major / minor axis, haematoxylin OD in 4 um; z-scored; values of
nuclei without a mask -> median + 0.01 sd jitter) in place of its Fiji plugin, the simulated spot counts, and the reference mean counts per type as Signature.
Defaults of the STIE tutorial: lambda = 0, steps = 30, known_signature = TRUE. In-spot cells get STIE's PME_uni_cell;
gap cells get STIE's learned morphology model (calculate_morphology_probability with the fitted mu / sigma), which is
how STIE types cells outside spots. Synthetic spot placeholders get their spot's proportions.

Writes <out>/probs.csv (for `sst_placement_bench.py arm-from-probs`) and run_record.json.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

FEATURES = ('area_um2', 'eccentricity', 'solidity', 'major_um', 'minor_um', 'mean_H_r4')


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', required=True)
    ap.add_argument('--sim', required=True)
    ap.add_argument('--seg', required=True, help='bench seg dir with features_hand_<source>.npy/.json + ids')
    ap.add_argument('--condition', required=True, choices=('seg', 'oracle'))
    ap.add_argument('--bag', required=True)
    ap.add_argument('--reference', required=True)
    ap.add_argument('--broad-column', required=True)
    ap.add_argument('--stie-src', required=True)
    ap.add_argument('--rscript', required=True)
    ap.add_argument('--r-script', default=str(Path(__file__).with_name('stie_bench.R')))
    ap.add_argument('--out', required=True)
    ap.add_argument('--features', nargs='+', default=list(FEATURES))
    ap.add_argument('--steps', type=int, default=30)
    ap.add_argument('--lambda-', dest='lam', type=float, default=0.0)
    args = ap.parse_args(argv)

    import anndata as ad
    from scipy import sparse

    out = Path(args.out)
    inp = out / 'input'
    inp.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    nuclei = pd.read_csv(Path(args.case) / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    synthetic = nuclei['synthetic'].astype(str).str.lower() == 'true'
    bag_spots = ad.read_h5ad(Path(args.bag) / 'spots.h5ad')
    kept = set(bag_spots.obs_names.astype(str))
    real = nuclei.loc[~synthetic].copy()
    real.loc[~real['spot'].isin(kept), 'spot'] = ''

    source = 'truth' if args.condition == 'oracle' else 'seg'
    seg = Path(args.seg)
    columns = json.loads((seg / f'features_hand_{source}.json').read_text())['columns']
    values = np.load(seg / f'features_hand_{source}.npy')
    ids = pd.read_csv(seg / f'features_{source}_ids.csv')['id'].astype(str)
    table = pd.DataFrame(values, index=ids.to_numpy(), columns=columns)
    missing = [f for f in args.features if f not in table.columns]
    if missing:
        raise SystemExit(f'features not in {seg}: {missing}; available {columns}')
    feats = table.reindex(real['nucleus_id'])[args.features].astype(float)
    imputed = feats.isna().to_numpy()
    if 'has_nucleus' in table.columns:  # points without a StarDist mask carry placeholder shape values
        no_mask = table.reindex(real['nucleus_id'])['has_nucleus'].fillna(0).to_numpy() < 0.5
        shape = [i for i, f in enumerate(args.features) if not f.startswith(('mean_', 'std_'))]
        imputed[np.ix_(no_mask, shape)] = True
    feats = feats.mask(imputed)
    feats = feats.fillna(feats.median())
    feats = (feats - feats.mean()) / feats.std().replace(0, 1)
    # tied imputed values give a type sigma = 0 and NaN in STIE's Gaussian model: jitter them (0.01 sd, seed 0)
    jitter = np.random.default_rng(0).normal(0, 0.01, feats.shape)
    feats = feats + np.where(imputed, jitter, 0.0)
    cells = pd.concat([pd.DataFrame({'cell_id': real['nucleus_id'].to_numpy(), 'spot': real['spot'].to_numpy()}),
                       feats.reset_index(drop=True)], axis=1)
    cells.to_csv(inp / 'cells.csv', index=False)

    sim_spots = ad.read_h5ad(Path(args.sim) / 'spots.h5ad')
    spots = sim_spots[sorted(kept)].copy()
    reference = ad.read_h5ad(args.reference)
    genes = spots.var_names.intersection(reference.var_names)
    x = spots[:, genes].X
    pd.DataFrame(x.toarray() if sparse.issparse(x) else np.asarray(x), index=spots.obs_names, columns=genes) \
        .to_csv(inp / 'ST_expr.csv')
    labels = reference.obs[args.broad_column].astype(str).to_numpy()
    types = sorted(np.unique(labels))
    rx = reference[:, genes].X
    rx = rx.toarray() if sparse.issparse(rx) else np.asarray(rx)
    signature = pd.DataFrame(np.vstack([rx[labels == t].mean(0) for t in types]).T, index=genes, columns=types)
    signature.to_csv(inp / 'Signature.csv')

    cmd = [args.rscript, args.r_script, args.stie_src, str(inp), str(out / 'stie'), ','.join(args.features),
           str(args.steps), str(args.lam)]
    with open(out / 'stie_r.log', 'w') as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0 or not (out / 'stie' / 'PM_all.csv').exists():
        raise SystemExit(f'STIE R failed rc={rc}; see {out}/stie_r.log')
    pme = pd.read_csv(out / 'stie' / 'PME_uni_cell.csv', index_col=0)
    pm = pd.read_csv(out / 'stie' / 'PM_all.csv', index_col=0)
    pme.index, pm.index = pme.index.astype(str), pm.index.astype(str)
    pme = pme.groupby(level=0).first().reindex(columns=types).fillna(0.0)
    pm = pm.reindex(columns=types).fillna(0.0)
    probs = pm.copy()
    in_ids = pme.index.intersection(probs.index)
    probs.loc[in_ids] = pme.loc[in_ids].to_numpy()
    bad = ~np.isfinite(probs.to_numpy()).all(1) | (probs.sum(1).to_numpy() <= 0)
    probs.loc[bad] = 1.0 / len(types)
    props = pd.read_csv(Path(args.bag) / 'proportions.csv', index_col=0)
    props.index = props.index.astype(str)
    synth = nuclei.loc[synthetic]
    sp = props.reindex(synth['spot'].astype(str))
    sp.columns = sp.columns.astype(str)
    sp = sp.reindex(columns=types).fillna(0.0)
    sp.index = synth['nucleus_id'].to_numpy()
    pd.concat([probs, sp]).to_csv(out / 'probs.csv')
    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=args.stie_src, capture_output=True, text=True).stdout.strip()
    record = dict(tool='STIE', commit=commit, case=args.case, features=args.features, steps=args.steps, lambda_=args.lam,
                  n_cells=int(len(real)), n_on_spot=int((real['spot'] != '').sum()), n_pme=int(len(in_ids)),
                  n_fallback_uniform=int(bad.sum()), n_imputed_values=int(imputed.sum()), types_after_min_cells=list(pd.read_csv(out / 'stie' / 'mu.csv',
                                                                                           index_col=0).index.astype(str)),
                  seconds=round(time.time() - t0, 1))
    (out / 'run_record.json').write_text(json.dumps(record, indent=2))
    print('STIE OK', json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
