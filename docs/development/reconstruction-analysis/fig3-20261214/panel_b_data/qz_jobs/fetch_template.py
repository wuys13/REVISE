import base64, gzip, hashlib, re, sys, time
from pathlib import Path
OUT = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/fig3_panel_b_20261214/extract_v2')
LOG = __LOG__
NAMES = __NAMES__
if LOG:
    for line in open(f'/tmp/qz_jobs/{LOG}/log', errors='replace'):
        if not re.fullmatch(r'[A-Za-z0-9+/=]{200,}\s*', line):
            print(line.rstrip()[:3000])
for f in sorted(OUT.iterdir()):
    print('LS', f.name, f.stat().st_size)
for n in NAMES:
    data = (OUT / n).read_bytes(); b = base64.b64encode(gzip.compress(data, 9)).decode()
    print(f'@@FILE {n} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
    for i in range(0, len(b), 60000):
        print(b[i:i + 60000], flush=True); time.sleep(0.25)
    print('@@END', flush=True); time.sleep(1)
