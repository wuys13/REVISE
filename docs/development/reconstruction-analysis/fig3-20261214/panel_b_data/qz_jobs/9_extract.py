import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import base64, gzip, hashlib, json, time, traceback
import numpy as np, pandas as pd
from pathlib import Path
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
OUT = R / 'fig3_panel_b_20261214' / 'extract_v3'; OUT.mkdir(parents=True, exist_ok=True)
META = {}
def emit(name, data):
    (OUT / name).write_bytes(data)
    b = base64.b64encode(gzip.compress(data, 9)).decode()
    print(f'@@FILE {name} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
    for i in range(0, len(b), 60000):
        print(b[i:i + 60000], flush=True); time.sleep(0.25)
    print('@@END', flush=True)
def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
    return h.hexdigest()
BOX = {'Stereo-seq__SPATCH__OV-stereo-seq': (4900, 2100, 6900, 4100), 'CosMx-SMI__SPATCH__HCC-cosmx-6k': (1500, 7800, 2700, 9000), 'Xenium__Xenium-AD__FAD-1': (1000, 1200, 4400, 4400)}
for sid, (x0, y0, x1, y1) in BOX.items():
    try:
        f = C / 'work' / sid / 'detail' / sid / 'REVISE' / 'units.csv'
        u = pd.read_csv(f, usecols=['unit_id', 'Level1', 'x', 'y', 'included', 'unit_type', 'coordinate_source'], dtype={'unit_id': str, 'Level1': str}, low_memory=False)
        inc = u[u.included.astype(str) == 'True']
        v = inc[inc.x.between(x0, x1) & inc.y.between(y0, y1)]
        META[sid] = dict(units_csv=str(f), units_csv_sha256=sha(f), n=len(u), n_included=len(inc), labels_included=inc.Level1.value_counts().to_dict(),
                         unit_type=inc.unit_type.value_counts().to_dict(), coordinate_source=inc.coordinate_source.value_counts().to_dict(),
                         box=[x0, y0, x1, y1], n_box=len(v), extent=[float(inc.x.min()), float(inc.y.min()), float(inc.x.max()), float(inc.y.max())])
        print(sid, {k: META[sid][k] for k in ('n', 'n_included', 'n_box', 'unit_type', 'coordinate_source')}, flush=True)
        emit(f'{sid}.box.REVISE.csv', v[['unit_id', 'x', 'y', 'Level1']].round({'x': 3, 'y': 3}).to_csv(index=False).encode())
    except Exception:
        traceback.print_exc()
emit('extract_v3_meta.json', json.dumps(META, indent=1).encode())
