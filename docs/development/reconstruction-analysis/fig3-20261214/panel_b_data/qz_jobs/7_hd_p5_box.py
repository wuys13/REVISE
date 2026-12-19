import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import hashlib, io, json
import numpy as np, pandas as pd, anndata as ad
from PIL import Image
from pathlib import Path
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
OUT = R / 'fig3_panel_b_20261214' / 'extract_v2'
sid = 'Visium-HD__10x-CRC__P5CRC'
v = pd.read_csv(OUT / f'{sid}.all.REVISE.csv', dtype={'unit_id': str})      # included bins, written by the overview job
cx, cy, h = 53579, 57589, 3700
b = v[(v.x - cx).abs().le(h) & (v.y - cy).abs().le(h)]
data = b.to_csv(index=False).encode(); (OUT / f'{sid}.boxT.REVISE.csv').write_bytes(data)
print('boxT', len(b), len(data), hashlib.sha256(data).hexdigest(), b.Level1.value_counts().head(8).to_dict())
a = ad.read_h5ad(R / 'tier1_runs_20261117/outputs/hST' / sid / sid / 'raw.h5ad', backed='r')
lib = next(iter(a.uns['spatial'])); Sp = a.uns['spatial'][lib]; s = float(Sp['scalefactors']['tissue_hires_scalef'])
hi = np.asarray(Sp['images']['hires']); him = Image.fromarray((hi * (255 if hi.max() <= 1.0 else 1)).astype(np.uint8)); a.file.close()
o = io.BytesIO(); him.crop((round((cx - h) * s), round((cy - h) * s), round((cx + h) * s), round((cy + h) * s))).save(o, 'JPEG', quality=88)
(OUT / f'{sid}.hires_previewT.jpg').write_bytes(o.getvalue())
m = json.loads((OUT / 'extract_v2_meta.json').read_text())
m[sid]['boxT'] = dict(box_image_px=[cx - h, cy - h, cx + h, cy + h], n_revise_in_box=len(b), sha256=hashlib.sha256(data).hexdigest(), hires_preview_scale=s)
(OUT / 'extract_v2_meta.json').write_text(json.dumps(m, indent=1, default=str))
print('ok', him.size)
