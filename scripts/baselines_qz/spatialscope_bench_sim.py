"""Official SpatialScope cell-type identification (YangLabHKUST/SpatialScope src/Cell_Type_Identification.py) on one
sST placement-bench case: route 2 (RCTD warm start + Potts spatial prior over the nuclei of the spots).

Input: the simulated spot counts of the engine-kept spots (obsm['spatial'] in um) and, in uns['cell_locations'],
the harness in-spot nuclei (x, y, spot_index, cell_index, cell_nums) in place of SpatialScope's own StarDist step.
SpatialScope types in-spot nuclei only; gap nuclei stay untyped (n/a for problem 1). The spot proportions are
SpatialScope's own RCTD warm start, not the harness quota. Defaults nu = 10, n_neighbo = 10.

Writes <out>/spatialscope_official.csv (for `sst_placement_bench.py import-arm`) and <out>/run_record.json.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', required=True)
    ap.add_argument('--sim', required=True)
    ap.add_argument('--bag', required=True, help='export-bag dir (engine-kept spots)')
    ap.add_argument('--reference', required=True)
    ap.add_argument('--broad-column', required=True)
    ap.add_argument('--ss-src', required=True, help='SpatialScope checkout (with extdata/)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--nu', type=float, default=10)
    ap.add_argument('--n-neighbo', type=int, default=10)
    ap.add_argument('--name', default='spatialscope_official')
    args = ap.parse_args(argv)

    import anndata as ad

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    case = Path(args.case)
    nuclei = pd.read_csv(case / 'nuclei_all.csv', dtype={'nucleus_id': str, 'spot': str}, keep_default_na=False)
    nuclei['in_spot'] = nuclei['in_spot'].astype(str).str.lower() == 'true'
    bag_spots = ad.read_h5ad(Path(args.bag) / 'spots.h5ad')
    sim_spots = ad.read_h5ad(Path(args.sim) / 'spots.h5ad')
    spots = sim_spots[bag_spots.obs_names].copy()
    spots.obsm['spatial'] = np.asarray(bag_spots.obsm['spatial'], float)
    inside = nuclei[nuclei['in_spot'] & nuclei['spot'].isin(spots.obs_names)].copy()
    inside['cell_nums'] = inside.groupby('spot')['nucleus_id'].transform('size')
    inside['cell_index'] = inside.groupby('spot').cumcount()
    loc = pd.DataFrame({'x': inside['x'].to_numpy(float), 'y': inside['y'].to_numpy(float),
                        'spot_index': inside['spot'].astype(str).to_numpy(), 'cell_index': inside['cell_index'].to_numpy(),
                        'cell_nums': inside['cell_nums'].to_numpy()}, index=pd.Index(inside['nucleus_id'], name='nucleus_id'))
    spots.uns['cell_locations'] = loc
    # blank 'hires' image + scalefactors so SpatialScope's own Visium plot of the labels (PlotVisiumCells) can run;
    # coordinates are um, the image is 0.1 px/um
    extent = np.ceil(spots.obsm['spatial'].max(0) * 0.1 + 10).astype(int)
    spots.uns['spatial'] = {'sim': {'images': {'hires': np.ones((extent[1], extent[0], 3), np.float32)},
                                    'scalefactors': {'tissue_hires_scalef': 0.1, 'spot_diameter_fullres': 55.0}}}
    st_path = out / 'spots_spatialscope.h5ad'
    spots.write_h5ad(st_path)

    label_file = out / 'sim' / f"CellTypeLabel_nu{int(args.nu) if float(args.nu).is_integer() else args.nu}.csv"
    if not label_file.exists():
        cmd = [sys.executable, str(Path(args.ss_src) / 'src' / 'Cell_Type_Identification.py'), '--tissue', 'sim',
               '--out_dir', str(out), '--ST_Data', str(st_path), '--SC_Data', str(args.reference),
               '--cell_class_column', args.broad_column, '--nu', str(args.nu), '--n_neighbo', str(args.n_neighbo)]
        with open(out / 'cti.log', 'w') as log:
            rc = subprocess.run(cmd, cwd=Path(args.ss_src) / 'src', stdout=log, stderr=subprocess.STDOUT).returncode
        found = [label_file] if label_file.exists() else sorted(out.rglob('CellTypeLabel_nu*.csv'))
        if not found:
            raise SystemExit(f'SpatialScope CTI failed rc={rc}; see {out}/cti.log')
        if rc != 0:  # labels are written before SpatialScope's plotting / batch-effect steps; keep them, say so
            print(f'warning: CTI exited rc={rc} after writing {found[0].name}; see cti.log', flush=True)
        label_file = found[0]
        (out / 'cti_rc.txt').write_text(str(rc))
    labels = pd.read_csv(label_file, index_col=0)
    labels.index = labels.index.astype(str)
    call = labels['discrete_label_ct'].astype(str)
    arm = pd.DataFrame({'nucleus_id': nuclei['nucleus_id'],
                        'label': call.reindex(nuclei['nucleus_id']).fillna('').to_numpy(),
                        'in_spot': nuclei['in_spot'].to_numpy()})
    arm.to_csv(out / f'{args.name}.csv', index=False)  # imported with `sst_placement_bench.py import-arm`
    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=args.ss_src, capture_output=True, text=True).stdout.strip()
    record = dict(tool='SpatialScope CTI', commit=commit, case=str(case), nu=args.nu, n_neighbo=args.n_neighbo,
                  n_in_spot_given=int(len(loc)), cti_rc=(out / 'cti_rc.txt').read_text() if (out / 'cti_rc.txt').exists() else 'reused', n_typed=int((arm['label'] != '').sum()), label_file=str(label_file),
                  seconds=round(time.time() - t0, 1))
    (out / 'run_record.json').write_text(json.dumps(record, indent=2))
    print('SPATIALSCOPE OK', json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
