"""Panel b replacement tiles (2026-12-18, user: no P2CRC sections in Fig. 3): label overviews and candidate windows
for Xenium 10x-FFPE Rep1 (iST) and Visium HD SPATCH COAD fresh-frozen (hST). Writes REVISE/fig3_panel_b_20261218/extract_v5."""
import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import base64, gzip, hashlib, io, json, time, traceback
import numpy as np, pandas as pd
from PIL import Image, ImageDraw
from pathlib import Path
Image.MAX_IMAGE_PIXELS = None
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
OUT = R / 'fig3_panel_b_20261218' / 'extract_v5'; OUT.mkdir(parents=True, exist_ok=True)
META = {}
PAL = [(31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189), (140, 86, 75), (227, 119, 194),
       (188, 189, 34), (23, 190, 207), (174, 199, 232), (255, 187, 120), (152, 223, 138)]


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


def step(xy):
    from scipy.spatial import cKDTree
    return float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))


def overview(sid, um_per_unit, window_um=700, top=6):
    f = C / 'work' / sid / 'detail' / sid / 'REVISE' / 'units.csv'
    u = pd.read_csv(f, usecols=['unit_id', 'Level1', 'x', 'y', 'included'], dtype={'unit_id': str, 'Level1': str}, low_memory=False)
    inc = u[u.included.astype(str) == 'True'].reset_index(drop=True)
    xy = inc[['x', 'y']].to_numpy(float)
    META[sid] = dict(units_csv=str(f), units_csv_sha256=sha(f), n=len(u), n_included=len(inc), nn_step=step(xy),
                     um_per_unit=um_per_unit, extent=[float(xy[:, 0].min()), float(xy[:, 1].min()), float(xy[:, 0].max()), float(xy[:, 1].max())],
                     labels_included=inc.Level1.value_counts().to_dict())
    order = inc.Level1.value_counts().index.tolist()
    codes = inc.Level1.map({l: i for i, l in enumerate(order)}).to_numpy()
    side = window_um / um_per_unit
    # candidate windows on a 100 um grid: Level1 entropy x coverage (share of the window's cells relative to the best)
    g = 100 / um_per_unit
    xs = np.arange(xy[:, 0].min() + side / 2, xy[:, 0].max() - side / 2, g)
    ys = np.arange(xy[:, 1].min() + side / 2, xy[:, 1].max() - side / 2, g)
    from scipy.spatial import cKDTree
    tree = cKDTree(xy)
    rows = []
    for cx in xs:
        for cy in ys:
            idx = tree.query_ball_point([cx, cy], side / 2, p=np.inf)
            if len(idx) < 50:
                continue
            cnt = np.bincount(codes[idx], minlength=len(order)).astype(float)
            p = cnt[cnt > 0] / cnt.sum()
            rows.append(dict(cx=cx, cy=cy, n=len(idx), entropy=float(-(p * np.log(p)).sum()), types_ge2pct=int((cnt / cnt.sum() >= 0.02).sum())))
    cand = pd.DataFrame(rows)
    cand['coverage'] = cand.n / cand.n.max()
    cand['score'] = cand.entropy * cand.coverage.clip(upper=0.8) / 0.8
    picked = []
    for _, r in cand.sort_values('score', ascending=False).iterrows():
        if all(max(abs(r.cx - q.cx), abs(r.cy - q.cy)) >= side for q in picked):
            picked.append(r)
        if len(picked) == top:
            break
    META[sid]['candidates'] = [dict(k=i + 1, center=[float(r.cx), float(r.cy)], n=int(r.n), entropy=round(r.entropy, 3),
                                    types_ge2pct=int(r.types_ge2pct)) for i, r in enumerate(picked)]
    # save boxes (1.6 x window) of the candidates, fetched later only for the chosen one
    for i, r in enumerate(picked):
        h = 0.8 * side
        v = inc[inc.x.between(r.cx - h, r.cx + h) & inc.y.between(r.cy - h, r.cy + h)]
        (OUT / f'{sid}.cand{i + 1}.REVISE.csv').write_bytes(v[['unit_id', 'x', 'y', 'Level1']].round({'x': 3, 'y': 3}).to_csv(index=False).encode())
    # overview: all included units coloured by Level1 (12 colours, rest grey), grid every 500 um, candidates boxed
    W = 1400
    x0, y0, x1, y1 = META[sid]['extent']
    k = W / (x1 - x0); H = int((y1 - y0) * k) + 1
    im = Image.new('RGB', (W + 260, H), 'white'); d = ImageDraw.Draw(im)
    sel = np.random.default_rng(0).permutation(len(inc))[:300000]
    for i in sel:
        c = PAL[codes[i]] if codes[i] < len(PAL) else (200, 200, 200)
        px, py = (xy[i, 0] - x0) * k, (xy[i, 1] - y0) * k
        d.point((px, py), fill=c)
    for gx in np.arange(0, x1 - x0, 500 / um_per_unit):
        d.line([(gx * k, 0), (gx * k, 6)], fill=(0, 0, 0)); d.text((gx * k + 2, 6), f'{x0 + gx:.0f}', fill=(0, 0, 0))
    for gy in np.arange(0, y1 - y0, 500 / um_per_unit):
        d.line([(0, gy * k), (6, gy * k)], fill=(0, 0, 0)); d.text((8, gy * k), f'{y0 + gy:.0f}', fill=(0, 0, 0))
    for i, r in enumerate(picked):
        a, b = (r.cx - side / 2 - x0) * k, (r.cy - side / 2 - y0) * k
        d.rectangle([a, b, a + side * k, b + side * k], outline=(0, 0, 0), width=2); d.text((a + 3, b + 3), str(i + 1), fill=(0, 0, 0))
    for i, l in enumerate(order[:len(PAL)]):
        d.rectangle([W + 10, 10 + 16 * i, W + 22, 22 + 16 * i], fill=PAL[i]); d.text((W + 28, 10 + 16 * i), f'{l} ({int((codes == i).sum())})', fill=(0, 0, 0))
    o = io.BytesIO(); im.save(o, 'PNG', optimize=True)
    (OUT / f'{sid}.overview.png').write_bytes(o.getvalue()); print('  wrote overview', sid, len(o.getvalue()), flush=True)
    print(sid, json.dumps(META[sid]['candidates']), flush=True)


def raw_uns(sid):
    rec = json.loads((C / 'work' / sid / 'Raw' / 'receipt.json').read_text()) if (C / 'work' / sid / 'Raw' / 'receipt.json').is_file() else None
    argv = rec['argv'] if rec else []
    path = argv[argv.index('--raw') + 1] if '--raw' in argv else None
    print(sid, 'raw', path, flush=True)
    if path:
        import h5py
        with h5py.File(path, 'r') as h:
            print(' uns keys', list(h['uns'].keys())[:40], flush=True)
            for key in h['uns'].keys():
                if 'resolution' in key.lower() or 'scale' in key.lower() or 'micron' in key.lower():
                    try:
                        print('  uns', key, h['uns'][key][()], flush=True)
                    except Exception as e:
                        print('  uns', key, type(e).__name__, flush=True)
        META.setdefault(sid, {})['raw_h5ad'] = path


for sid in ('Xenium__10x-FFPE__Rep1', 'Visium-HD__SPATCH__COAD-visium-hd-ff'):
    try:
        print('=====', sid, flush=True)
        raw_uns(sid)
    except Exception:
        traceback.print_exc()
try:
    overview('Xenium__10x-FFPE__Rep1', 1.0)
except Exception:
    traceback.print_exc()
try:
    # Visium HD SPATCH: 8 um bins; um per delivered unit from the bin pitch (OV fresh frozen: 7.454 units)
    sid = 'Visium-HD__SPATCH__COAD-visium-hd-ff'
    f = C / 'work' / sid / 'detail' / sid / 'REVISE' / 'units.csv'
    u = pd.read_csv(f, usecols=['x', 'y', 'included'], nrows=400000)
    pitch = step(u[u.included.astype(str) == 'True'][['x', 'y']].to_numpy(float)[:200000])
    print(sid, 'bin pitch (delivered units)', pitch, flush=True)
    overview(sid, 8.0 / pitch)
except Exception:
    traceback.print_exc()
emit('extract_v5_meta.json', json.dumps(META, indent=1).encode())
print('OVERVIEW-DONE', flush=True)
