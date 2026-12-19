import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__]).returncode)
import hashlib, io, json
from PIL import Image
from pathlib import Path
OUT = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/fig3_panel_b_20261214/extract_v2')
sid = 'Visium__GSE243280__Sample-1'
im = Image.open(OUT / f'{sid}.crop.jpg'); half = im.resize((im.size[0] // 2, im.size[1] // 2), Image.LANCZOS)
o = io.BytesIO(); half.save(o, 'JPEG', quality=86); (OUT / f'{sid}.crop_half.jpg').write_bytes(o.getvalue())
print(im.size, half.size, len(o.getvalue()), hashlib.sha256(o.getvalue()).hexdigest())
