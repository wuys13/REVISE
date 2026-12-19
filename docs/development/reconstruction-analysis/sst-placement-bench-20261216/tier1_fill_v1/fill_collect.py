"""Collect the route rows (QZ) of the full run (tier1_full_v1, 48 slices, 2026-12-17) and the image fill
(tier1_fill_v1, 7 slices whose image was found 2026-12-18): route_long.csv (scored_rows of every slice x variant) and
runs.csv, written to tier1_fill_v1/collect/. tier1_full_v1/collect/ (48 slices) is left as it was."""
import json, sys, hashlib
from pathlib import Path
import pandas as pd
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
Q = R / 'sst_placement_bench_20261216'
T0 = Q / 'tier1_full_v1'
T1 = Q / 'tier1_fill_v1'
sys.path.insert(0, str(Q / 'scripts_v20'))
import tier1_sst_nucleus_route as route
out = T1 / ('collect_test' if len(sys.argv) > 1 else 'collect'); out.mkdir(exist_ok=True)
rows, runs = [], []
ALL = [(T0, s) for s in (T0 / 'jobs' / 'slices.txt').read_text().split()] +       [(T1, s) for s in (T1 / 'jobs' / 'slices.txt').read_text().split()]
assert len({s for _, s in ALL}) == len(ALL)
for T, sid in [(T, s) for T, s in ALL if len(sys.argv) == 1 or (T / 'done' / s).is_file()]:
    stage = json.loads((T / 'stage' / f'{sid}.json').read_text()) if (T / 'stage' / f'{sid}.json').is_file() else {}
    cells = T / 'cells' / sid / 'cells.json'
    rec = dict(sample_id=sid, root=T.name, done=(T / 'done' / sid).is_file(), image_tier=stage.get('image_tier'),
               image_um_per_px=stage.get('image_um_per_px'), **(json.loads(cells.read_text()) if cells.is_file() else {}))
    w = T / 'cases' / sid / 'off0' / 'seg' / 'route_gap_centroid_hand+hipt_nearest_donor' / 'engine_compare.json'
    if w.is_file():
        c = json.loads(w.read_text())
        rec.update({k: v for k, v in c.items() if not isinstance(v, (dict, list))})
    for case in sorted((T / 'score' / sid).glob('*')) if (T / 'score' / sid).is_dir() else []:
        if case.is_dir():
            part = route.scored_rows(case, sid, case.name)
            if len(part):
                rows.append(part)
                rec[f'metrics_{case.name}'] = int(len(part))
    runs.append(rec)
long = pd.concat(rows, ignore_index=True)
long.to_csv(out / 'route_long.csv', index=False)
pd.DataFrame(runs).to_csv(out / 'runs.csv', index=False)
for f in ('route_long.csv', 'runs.csv'):
    print(f, hashlib.sha256((out / f).read_bytes()).hexdigest(), (out / f).stat().st_size)
print(long.groupby('method').sample_id.nunique().to_string())
print(pd.DataFrame(runs)['done'].value_counts().to_string())
