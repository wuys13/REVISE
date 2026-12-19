import base64, gzip, hashlib, io, sys, time, subprocess
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__]).returncode)
import pandas as pd
from pathlib import Path
OUT = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/fig3_panel_b_20261214/extract_v1')
v = pd.read_csv(OUT / 'Visium__10x-CRC__P2CRC.crop.REVISE.csv')
b = v[v.px.between(1880, 2280) & v.py.between(1760, 2160)]
n = 'Visium__10x-CRC__P2CRC.box.REVISE.csv'; data = b.to_csv(index=False).encode(); (OUT / n).write_bytes(data); print('rows', len(b), 'of', len(v))
e = base64.b64encode(gzip.compress(data, 9)).decode()
print(f'@@FILE {n} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
for i in range(0, len(e), 60000):
    print(e[i:i + 60000], flush=True); time.sleep(0.25)
print('@@END', flush=True)
