import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import base64, gzip, hashlib, io, json, time, traceback
import numpy as np, pandas as pd
from PIL import Image, ImageDraw
from pathlib import Path
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
OUT = R / 'fig3_panel_b_20261214' / 'extract_v3'; OUT.mkdir(parents=True, exist_ok=True)
PAL = [(37, 125, 224), (244, 114, 48), (0, 184, 148), (242, 166, 0), (0, 138, 23), (106, 76, 226), (236, 70, 71), (150, 150, 150)]
def emit(name, data):
    (OUT / name).write_bytes(data)
    b = base64.b64encode(gzip.compress(data, 9)).decode()
    print(f'@@FILE {name} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
    for i in range(0, len(b), 60000):
        print(b[i:i + 60000], flush=True); time.sleep(0.25)
    print('@@END', flush=True)
def units(sid):
    f = C / 'work' / sid / 'detail' / sid / 'REVISE' / 'units.csv'
    u = pd.read_csv(f, usecols=['unit_id', 'Level1', 'x', 'y', 'included'], dtype={'unit_id': str, 'Level1': str}, low_memory=False)
    return u[u.included.astype(str) == 'True']
# sid: (um per coordinate unit, overview um per px, window um)
SIDS = {'CosMx-SMI__SPATCH__HCC-cosmx-6k': (1, 10, 700), 'CosMx-SMI__SPATCH__OV-cosmx-6k': (1, 10, 700), 'Xenium__SPATCH__HCC-xenium-5k': (1, 10, 700), 'Xenium__SPATCH__OV-xenium-5k': (1, 10, 700),
        'Stereo-seq__SPATCH__HCC-stereo-seq': (1, 10, 700), 'Stereo-seq__SPATCH__OV-stereo-seq': (1, 10, 700), 'Xenium__Xenium-AD__FAD-1': (1, 8, 1000)}
for sid, (um, opx, win) in SIDS.items():
    try:
        v = units(sid); x, y = v.x.to_numpy() * um, v.y.to_numpy() * um
        top = v.Level1.value_counts().index.tolist()
        code = v.Level1.map({k: i for i, k in enumerate(top[:7])}).fillna(7).astype(int).to_numpy()
        W, H = int(x.max() / opx) + 20, int(y.max() / opx) + 20
        img = np.full((H, W, 3), 255, np.uint8)
        order = np.random.default_rng(0).permutation(len(v))
        px, py = (x[order] / opx).astype(int), (y[order] / opx).astype(int)
        img[py, px] = np.array(PAL, np.uint8)[code[order]]
        im = Image.fromarray(img); d = ImageDraw.Draw(im)
        for g in range(0, int(x.max()) + 1, 1000):
            d.line([(g / opx, 0), (g / opx, H)], fill=(0, 0, 0), width=1); d.text((g / opx + 2, 2), str(g), fill=(0, 0, 0))
        for g in range(0, int(y.max()) + 1, 1000):
            d.line([(0, g / opx), (W, g / opx)], fill=(0, 0, 0), width=1); d.text((2, g / opx + 2), str(g), fill=(0, 0, 0))
        for i, k in enumerate(top[:7] + ['Other']):
            d.rectangle([W - 130, 6 + 14 * i, W - 120, 16 + 14 * i], fill=PAL[i]); d.text((W - 115, 5 + 14 * i), k, fill=(0, 0, 0))
        b = io.BytesIO(); im.save(b, 'JPEG', quality=62); name = sid + '.overview.jpg'
        # candidate windows
        step = win / 2; rows = []
        gx, gy = np.floor(x / step).astype(int), np.floor(y / step).astype(int)
        lab = v.Level1.to_numpy()
        df = pd.DataFrame(dict(gx=gx, gy=gy, lab=lab))
        ct = df.groupby(['gx', 'gy', 'lab']).size().unstack(fill_value=0)
        idx = {k: i for i, k in enumerate(ct.index)}
        for (a, b2) in ct.index:
            tot = None
            for da in (0, 1):
                for db in (0, 1):
                    if (a + da, b2 + db) in idx:
                        r = ct.iloc[idx[(a + da, b2 + db)]]; tot = r if tot is None else tot + r
            n = int(tot.sum()); sh = (tot / n).sort_values(ascending=False)
            rows.append(dict(cx=(a + 1) * step, cy=(b2 + 1) * step, n=n, top=sh.index[0], top_share=round(float(sh.iloc[0]), 2), n5=int((sh >= 0.05).sum()),
                             ent=round(float(-(sh[sh > 0] * np.log(sh[sh > 0])).sum()), 2), mix=' '.join(f'{k}:{s:.2f}' for k, s in sh.head(5).items())))
        t = pd.DataFrame(rows); med = t.n.median()
        print('=====', sid, 'n', len(v), 'extent', x.max(), y.max(), 'labels', v.Level1.value_counts().head(10).to_dict(), 'median window n', med)
        print(t[t.n >= 0.8 * med].sort_values('ent', ascending=False).head(14).to_string(index=False), flush=True)
        emit(name, b.getvalue())
    except Exception:
        traceback.print_exc()
