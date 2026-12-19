"""Official CytoSPACE (digitalcytometry/cytospace) on one sST placement-bench case: route 1 (pure transcriptome).

CytoSPACE maps reference cells to spots by an expression-correlation assignment (lapjv) under per-spot cell numbers
and global type fractions. Inputs: the simulated spot counts of the engine-kept spots, spot coordinates in um, the
per-spot nucleus counts of the case (harness nuclei; segmentation-based, as CytoSPACE recommends), and global type
fractions = the engine's global composition (the Seurat-based fraction script needs R/Seurat, not installed). CytoSPACE
places no cell inside a spot and none between spots: its per-spot types are dealt to the spot's nuclei in random
order (seed 0) and gap nuclei stay untyped (n/a for problem 1).

Writes <out>/cytospace_official.csv (for `sst_placement_bench.py import-arm`) and run_record.json.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', required=True)
    ap.add_argument('--sim', required=True)
    ap.add_argument('--bag', required=True)
    ap.add_argument('--reference', required=True)
    ap.add_argument('--broad-column', required=True)
    ap.add_argument('--cytospace', required=True, help='cytospace console script')
    ap.add_argument('--out', required=True)
    ap.add_argument('--processors', type=int, default=8)
    ap.add_argument('--name', default='cytospace_official')
    ap.add_argument('--reuse', action='store_true', help='parse an existing <out>/cytospace run instead of rerunning')
    args = ap.parse_args(argv)

    import anndata as ad
    from scipy import sparse

    out = Path(args.out)
    inp = out / 'input'
    inp.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    nuclei = pd.read_csv(Path(args.case) / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    bag_spots = ad.read_h5ad(Path(args.bag) / 'spots.h5ad')
    names = bag_spots.obs_names.astype(str)
    inside = nuclei[nuclei['in_spot'] & nuclei['spot'].isin(set(names))]
    n_cells = inside.groupby('spot').size().reindex(names, fill_value=0)

    sim_spots = ad.read_h5ad(Path(args.sim) / 'spots.h5ad')
    spots = sim_spots[names].copy()
    reference = ad.read_h5ad(args.reference)
    genes = spots.var_names.intersection(reference.var_names)
    dense = lambda m: m.toarray() if sparse.issparse(m) else np.asarray(m)
    pd.DataFrame(dense(spots[:, genes].X).T, index=genes, columns=names).to_csv(inp / 'st_expr.tsv', sep='\t')
    xy = np.asarray(bag_spots.obsm['spatial'], float)
    pd.DataFrame({'SpotID': names, 'row': xy[:, 1], 'col': xy[:, 0]}).to_csv(inp / 'coords.tsv', sep='\t', index=False)
    pd.DataFrame({'SpotID': names, 'Number of cells': n_cells.to_numpy()}).to_csv(inp / 'n_cells.tsv', sep='\t', index=False)
    cell_ids = reference.obs_names.astype(str)
    pd.DataFrame(dense(reference[:, genes].X).T, index=genes, columns=cell_ids).to_csv(inp / 'sc_expr.tsv', sep='\t')
    labels = reference.obs[args.broad_column].astype(str).to_numpy()
    pd.DataFrame({'Cell IDs': cell_ids, 'CellType': labels}).to_csv(inp / 'sc_types.tsv', sep='\t', index=False)
    props = pd.read_csv(Path(args.bag) / 'proportions.csv', index_col=0)
    props.index = props.index.astype(str)
    weights = n_cells.reindex(props.index).fillna(0).to_numpy(float)
    global_frac = (props.mul(weights, axis=0).sum(0) / max(weights.sum(), 1)).to_dict()
    ref_types = sorted(np.unique(labels))
    key = lambda s: ''.join(ch for ch in str(s).lower() if ch.isalnum())
    by_key = {key(t): v for t, v in global_frac.items()}
    frac = pd.DataFrame([[by_key.get(key(t), 0.0) for t in ref_types]], index=['Fraction'], columns=ref_types)
    frac = frac / frac.to_numpy().sum()
    frac.to_csv(inp / 'fractions.tsv', sep='\t')

    run_dir = out / 'cytospace'
    reuse = args.reuse and any(run_dir.glob('*assigned_locations.csv'))
    if run_dir.exists() and not reuse:
        shutil.rmtree(run_dir)
    cmd = [args.cytospace, '-sp', str(inp / 'sc_expr.tsv'), '-ctp', str(inp / 'sc_types.tsv'), '-stp', str(inp / 'st_expr.tsv'),
           '-cp', str(inp / 'coords.tsv'), '-ctfep', str(inp / 'fractions.tsv'), '-ncpsp', str(inp / 'n_cells.tsv'),
           '-o', str(run_dir), '-sm', 'lapjv', '-se', '1', '-nop', str(args.processors)]
    if reuse:
        rc = 0
    else:
        with open(out / 'cytospace.log', 'w') as log:
            rc = subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT).returncode
    found = sorted(run_dir.rglob('*assigned_locations.csv'))
    found = [f for f in found if not f.name.endswith('unassigned_locations.csv')]
    if not found:
        raise SystemExit(f'CytoSPACE failed rc={rc}; see {out}/cytospace.log')
    assigned = pd.read_csv(found[0])
    type_col = next(c for c in assigned.columns if c.lower().replace('_', '') == 'celltype')
    spot_col = next(c for c in assigned.columns if c.lower().replace('_', '') in ('spotid', 'spot'))
    # CytoSPACE keeps the SpotID strings given in coords.tsv; accept a stripped 'SPOT_' prefix only if that is what matches.
    assigned[spot_col] = assigned[spot_col].astype(str)
    spot_names = set(inside['spot'])
    if not spot_names & set(assigned[spot_col]):
        assigned[spot_col] = assigned[spot_col].str.replace('^SPOT_', '', regex=True)
    if not spot_names & set(assigned[spot_col]):
        raise SystemExit('CytoSPACE SpotIDs do not match the case spot names')
    rng = np.random.default_rng(0)
    label = pd.Series('', index=nuclei['nucleus_id'].to_numpy(), dtype=object)
    short = 0
    typed = 0
    for spot, members in inside.groupby('spot')['nucleus_id']:
        got = assigned.loc[assigned[spot_col] == spot, type_col].astype(str).to_numpy()
        got = rng.permutation(got)
        ids = rng.permutation(members.to_numpy())
        k = min(len(got), len(ids))
        short += len(ids) - k
        label.loc[ids[:k]] = got[:k]
        typed += k
    arm = pd.DataFrame({'nucleus_id': nuclei['nucleus_id'], 'label': label.reindex(nuclei['nucleus_id']).to_numpy(),
                        'in_spot': nuclei['in_spot'].to_numpy()})
    arm.to_csv(out / f'{args.name}.csv', index=False)
    record = dict(tool='CytoSPACE', case=args.case, rc=rc, assigned_cells=int(len(assigned)), n_in_spot=int(len(inside)),
                  nuclei_without_assignment=int(short), nuclei_typed=int(typed), reused_run=bool(reuse), fractions='engine global composition (no Seurat)',
                  solver='lapjv', seconds=round(time.time() - t0, 1))
    (out / 'run_record.json').write_text(json.dumps(record, indent=2))
    if typed == 0:
        raise SystemExit('CytoSPACE typed no nucleus')
    print('CYTOSPACE OK', json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
