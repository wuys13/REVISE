"""Official HEDeST (sysbio-curie/HEDeST hedest/main.py) on one sST placement-bench case.

Input is an `sst_placement_bench.py export-bag` folder: the harness nuclei, their features, the engine's spot
proportions, spot geometry in um (mpp = 1 so HEDeST's diameter is 55 um) and a HoVer-Net-style centroid JSON, so
HEDeST's PPSA also adjusts the gap nuclei ('interpolated' = <=3 nearest spots within 2 diameters).

Deviation from the published pipeline, stated in the report: the cell embeddings are the harness features
(handcrafted + HIPT) instead of H-Optimus-0, which is gated on Hugging Face and not reachable from QZ; nuclei come
from the harness (StarDist or truth centroids) instead of HoVer-Net. Model, training, seeds and PPSA are HEDeST's own
code with its defaults. Seeds are averaged as in the README (5 seeds).

Writes <out>/probs.csv (PPSA-adjusted, seed mean), probs_raw.csv, seed_*/ (HEDeST run dirs) and run_record.json.
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--bag', required=True, help='export-bag folder')
    ap.add_argument('--hedest-src', required=True, help='HEDeST git checkout')
    ap.add_argument('--out', required=True)
    ap.add_argument('--seeds', type=int, nargs='+', default=[0, 1, 2, 3, 4])
    ap.add_argument('--epochs', type=int, default=100)
    ap.add_argument('--adjustment', default='interpolated')
    args = ap.parse_args(argv)

    import torch

    bag, out, src = Path(args.bag), Path(args.out), Path(args.hedest_src)
    out.mkdir(parents=True, exist_ok=True)
    ids = pd.read_csv(bag / 'ids.csv')['id'].astype(str).tolist()
    feats = np.load(bag / 'features.npy').astype(np.float32)
    assert len(ids) == len(feats)
    pt = out / 'features.pt'
    torch.save({i: torch.from_numpy(f) for i, f in zip(ids, feats)}, pt)
    env = dict(os.environ, PYTHONPATH=f"{src}:{os.environ.get('PYTHONPATH', '')}".rstrip(':'))
    t0 = time.time()
    raw, adj = [], []
    for seed in args.seeds:
        run_dir = out / f'seed_{seed}'
        info = run_dir / 'info.pickle'
        if not info.exists():
            cmd = [sys.executable, str(src / 'hedest' / 'main.py'), str(pt), str(bag / 'proportions.csv'),
                   '--json-path', str(bag / 'seg.json'), '--path-st-adata', str(bag / 'spots.h5ad'),
                   '--adata-name', 'sim', '--mpp', '1.0', '--spot-dict-file', str(bag / 'spot_dict.json'),
                   '--epochs', str(args.epochs), '--adjustment', args.adjustment,
                   '--out-dir', str(run_dir), '--rs', str(seed)]
            with open(out / f'seed_{seed}.log', 'w') as log:
                rc = subprocess.run(cmd, cwd=src, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
            if rc != 0:
                raise SystemExit(f'HEDeST seed {seed} failed rc={rc}; see {out}/seed_{seed}.log')
        payload = pickle.loads(info.read_bytes())
        raw.append(payload['predictions'])
        adj.append(payload['predictions_adjusted'] if payload.get('predictions_adjusted') is not None
                   else payload['predictions'])
    mean_adj = sum(a.reindex(ids) for a in adj) / len(adj)
    mean_raw = sum(r.reindex(ids) for r in raw) / len(raw)
    mean_adj.to_csv(out / 'probs.csv')
    mean_raw.to_csv(out / 'probs_raw.csv')
    calls = np.stack([a.reindex(ids).to_numpy().argmax(1) for a in adj])
    agreement = float((calls == calls[0]).all(0).mean())
    commit_file = src / 'COMMIT'
    commit = commit_file.read_text().strip() if commit_file.exists() else subprocess.run(
        ['git', 'rev-parse', 'HEAD'], cwd=src, capture_output=True, text=True).stdout.strip()
    record = dict(tool='HEDeST', commit=commit, bag=str(bag), export=json.loads((bag / 'export.json').read_text()),
                  seeds=args.seeds, epochs=args.epochs, adjustment=args.adjustment, defaults='hedest/main.py',
                  embedding='harness features (H-Optimus-0 unreachable)', n_cells=len(ids),
                  missing_after_ppsa=int(mean_adj.isna().any(axis=1).sum()), seed_argmax_agreement=agreement,
                  torch=torch.__version__, cuda=torch.cuda.is_available(), seconds=round(time.time() - t0, 1))
    (out / 'run_record.json').write_text(json.dumps(record, indent=2))
    print('HEDEST OK', json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
