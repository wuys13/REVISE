import os, subprocess, sys
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__]).returncode)
import base64, gzip, hashlib, io, time
from PIL import Image
from pathlib import Path
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
OUT = R / 'fig3_panel_b_20261214' / 'extract_v1'
im = Image.open(R / 'raw_data/visium_mouse_brain/img_mouse_brain.png').convert('RGB'); print('size', im.size)
im = im.resize((im.size[0] // 2, im.size[1] // 2), Image.LANCZOS); o = io.BytesIO(); im.save(o, 'JPEG', quality=88, subsampling=0); data = o.getvalue()
n = 'Visium__Visium-mouse-brain__ST-mouse-brain.image_half.jpg'; (OUT / n).write_bytes(data)
b = base64.b64encode(gzip.compress(data, 9)).decode()
print(f'@@FILE {n} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
for i in range(0, len(b), 60000):
    print(b[i:i + 60000], flush=True); time.sleep(0.25)
print('@@END', flush=True)
