"""Panel b replacement tiles (2026-12-18): unit tables for window choice. Rep1: all included REVISE cells; Visium HD
SPATCH COAD fresh frozen: boxes (1.6 x a 700 um window) around hand-picked centres. Writes fig3_panel_b_20261218/extract_v5."""
import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import gzip, hashlib
import pandas as pd
from pathlib import Path
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
OUT = R / 'fig3_panel_b_20261218' / 'extract_v5'


def inc(sid):
    f = C / 'work' / sid / 'detail' / sid / 'REVISE' / 'units.csv'
    u = pd.read_csv(f, usecols=['unit_id', 'Level1', 'x', 'y', 'included'], dtype={'unit_id': str, 'Level1': str}, low_memory=False)
    return u[u.included.astype(str) == 'True'][['unit_id', 'x', 'y', 'Level1']].round({'x': 3, 'y': 3})


def write(name, df):
    data = gzip.compress(df.to_csv(index=False).encode(), 9, mtime=0)
    (OUT / name).write_bytes(data)
    print('wrote', name, len(df), len(data), hashlib.sha256(data).hexdigest(), flush=True)


write('Xenium__10x-FFPE__Rep1.all.REVISE.csv.gz', inc('Xenium__10x-FFPE__Rep1'))
sid = 'Visium-HD__SPATCH__COAD-visium-hd-ff'
u = inc(sid)
um_per_unit = 8.0 / 7.452886634245059
h = 0.8 * 700 / um_per_unit
for name, (cx, cy) in {'c1': (4596, 1810), 'c3': (2081, 3673), 'g1': (2000, 5900), 'g2': (1500, 6900), 'g3': (4000, 3000)}.items():
    v = u[u.x.between(cx - h, cx + h) & u.y.between(cy - h, cy + h)]
    write(f'{sid}.{name}.REVISE.csv.gz', v)
print('BOXES-DONE', flush=True)
