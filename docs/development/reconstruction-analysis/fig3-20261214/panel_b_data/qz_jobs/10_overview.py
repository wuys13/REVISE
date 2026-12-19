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
OUT = R / 'fig3_panel_b_20261214' / 'extract_v4'; OUT.mkdir(parents=True, exist_ok=True)
META = {}
PAL = [(37, 125, 224), (244, 114, 48), (0, 184, 148), (242, 166, 0), (0, 138, 23), (106, 76, 226), (236, 70, 71), (150, 150, 150)]
def emit(name, data):
    (OUT / name).write_bytes(data)
    b = base64.b64encode(gzip.compress(data, 9)).decode()
    print(f'@@FILE {name} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
    for i in range(0, len(b), 60000):
        print(b[i:i + 60000], flush=True); time.sleep(0.25)
    print('@@END', flush=True)
def save(name, data):
    (OUT / name).write_bytes(data); print('  wrote', name, len(data), hashlib.sha256(data).hexdigest()[:12], flush=True)
def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
    return h.hexdigest()
def jpg(im, q=86):
    o = io.BytesIO(); im.convert('RGB').save(o, 'JPEG', quality=q); return o.getvalue()
def step(xy):
    from scipy.spatial import cKDTree
    return float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
def units(sid, m, cols=('unit_id', 'Level1', 'x', 'y', 'included', 'parent_spot')):
    f = C / 'work' / sid / 'detail' / sid / m / 'units.csv'
    head = pd.read_csv(f, nrows=1).columns
    u = pd.read_csv(f, usecols=[c for c in cols if c in head], dtype={'unit_id': str, 'Level1': str, 'parent_spot': str}, low_memory=False)
    u['included'] = u.included.astype(str) == 'True'
    META.setdefault(sid, {})[m] = dict(units_csv=str(f), units_csv_sha256=sha(f), n=len(u), n_included=int(u.included.sum()), labels_included=u[u.included].Level1.value_counts().to_dict())
    if 'parent_spot' in u and u.parent_spot.notna().any(): META[sid][m]['n_parent_spots'] = int(u[u.included].parent_spot.nunique())
    return u
def positions(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    head = opener(path, 'rt').readline()
    t = pd.read_csv(path) if 'barcode' in head else pd.read_csv(path, header=None, names=['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres'])
    return t.set_index('barcode')
def fit(sid, tp):
    r = units(sid, 'Raw', ('unit_id', 'Level1', 'x', 'y', 'included'))
    j = r.set_index('unit_id').join(tp, how='inner')
    Aq = np.c_[j[['x', 'y']].to_numpy(float), np.ones(len(j))]; B = j[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    M = np.linalg.lstsq(Aq, B, rcond=None)[0]; resid = float(np.abs(Aq @ M - B).max()); pitch = step(B)
    F = np.vstack([M.T, [0, 0, 1]])
    META[sid].update(delivered_to_fullres=F.tolist(), fit_residual_px=resid, n_fit=len(j), n_raw=len(r), spot_pitch_fullres_px=pitch, um_per_fullres_px=100.0 / pitch)
    print('  fit', sid, 'joined', len(j), 'of', len(r), 'resid', resid, 'pitch', pitch, flush=True)
    return F
def overlay(sid, img, px, py, lab, width=1100, r=1):
    k = width / img.size[0]; small = img.convert('RGB').resize((width, round(img.size[1] * k)), Image.LANCZOS); over = small.copy(); d = ImageDraw.Draw(over)
    order = pd.Series(lab).value_counts().index.tolist(); col = {l: PAL[min(i, 7)] for i, l in enumerate(order)}
    for i in np.random.default_rng(0).permutation(len(px))[:60000]:
        x, y = px[i] * k, py[i] * k; d.rectangle([x - r, y - r, x + r, y + r], fill=col[lab[i]])
    for g in range(0, img.size[0], 250): d.line([(g * k, 0), (g * k, 8)], fill=(0, 0, 0)); d.text((g * k + 2, 8), str(g), fill=(0, 0, 0))
    for g in range(0, img.size[1], 250): d.line([(0, g * k), (8, g * k)], fill=(0, 0, 0)); d.text((10, g * k), str(g), fill=(0, 0, 0))
    both = Image.new('RGB', (small.size[0] * 2 + 6, small.size[1]), 'white'); both.paste(small, (0, 0)); both.paste(over, (small.size[0] + 6, 0))
    emit(f'{sid}.overview.jpg', jpg(both, 72))
    print('  overview', sid, 'image', img.size, 'legend', order[:8], flush=True)
def sh(cmd):
    print('$', cmd); print(subprocess.run(cmd + ' 2>&1 | head -40', shell=True, capture_output=True, text=True).stdout, flush=True)

# ---- Visium breast CID4465 (hires)
def hires(sid):
    cands = [R / 'tier1_sst_image_20261207b/assets' / sid, R / 'tier1_sst_image_gapfill_20261214/assets' / sid]
    sh(f'ls -la {cands[0]} {cands[1]}; ls {R}/raw_data_he_20261207; ls {R}/raw_data_he_20261207/* | head -40')
    d = next(c for c in cands if (c / 'tissue_hires_image.png').is_file())
    pos = d / 'tissue_positions.csv' if (d / 'tissue_positions.csv').is_file() else d / 'tissue_positions_list.csv'
    sf = json.loads((d / 'scalefactors_json.json').read_text()); s = float(sf['tissue_hires_scalef'])
    F = fit(sid, positions(pos)); A = np.diag([s, s, 1.0]) @ F
    img = Image.open(d / 'tissue_hires_image.png'); v = units(sid, 'REVISE'); v = v[v.included]
    p = np.c_[v[['x', 'y']].to_numpy(float), np.ones(len(v))] @ A.T
    overlay(sid, img, p[:, 0], p[:, 1], v.Level1.to_numpy())
    um = 100.0 / (META[sid]['spot_pitch_fullres_px'] * s)
    save(f'{sid}.hires.jpg', jpg(img, 88))
    save(f'{sid}.all.REVISE.csv', v[['unit_id', 'x', 'y', 'Level1', 'parent_spot']].round({'x': 4, 'y': 4}).to_csv(index=False).encode())
    META[sid].update(delivered_to_image_px=A.tolist(), um_per_image_px=um, image_file=f'{sid}.hires.jpg',
                     image_source=dict(path=str(d / 'tissue_hires_image.png'), sha256=sha(d / 'tissue_hires_image.png'), size=list(img.size), kind='Space Ranger tissue_hires_image.png', scalefactors=sf, positions=str(pos)))
    print('  um/px', um, 'labels', v.Level1.value_counts().head(10).to_dict())

# ---- Visium P3NAT (CytAssist)
def p3nat(sid):
    V = R / 'raw_data_he_20261207/10x-CRC/P3NAT'
    sh(f'ls -la {V}')
    f = {k: next(V.glob(f'*P3NAT_{k}*')) for k in ('alignment_file', 'tissue_positions', 'image')}
    T = np.array(json.loads(gzip.open(f['alignment_file']).read())['cytAssistInfo']['transformImages'], float)
    F = fit(sid, positions(f['tissue_positions'])); A = T @ F
    img = Image.open(io.BytesIO(gzip.open(f['image']).read()))
    lin = float(np.sqrt(abs(np.linalg.det(T[:2, :2])))); v = units(sid, 'REVISE'); v = v[v.included]
    p = np.c_[v[['x', 'y']].to_numpy(float), np.ones(len(v))] @ A.T
    overlay(sid, img, p[:, 0], p[:, 1], v.Level1.to_numpy())
    x0, y0 = max(int(p[:, 0].min()) - 40, 0), max(int(p[:, 1].min()) - 40, 0); x1, y1 = min(int(p[:, 0].max()) + 40, img.size[0]), min(int(p[:, 1].max()) + 40, img.size[1])
    save(f'{sid}.cytassist_crop.jpg', jpg(img.crop((x0, y0, x1, y1)), 88))
    save(f'{sid}.all.REVISE.csv', v[['unit_id', 'x', 'y', 'Level1', 'parent_spot']].round({'x': 4, 'y': 4}).to_csv(index=False).encode())
    um = 100.0 / (META[sid]['spot_pitch_fullres_px'] * lin)
    META[sid].update(delivered_to_image_px=A.tolist(), um_per_image_px=um, box_image_px=[x0, y0, x1, y1], image_file=f'{sid}.cytassist_crop.jpg',
                     image_source=dict(path=str(f['image']), sha256=sha(f['image']), size=list(img.size), kind='GEO CytAssist image.tif', transformImages=T.tolist(), det_sign=float(np.sign(np.linalg.det(T[:2, :2])))))
    print('  um/px', um, 'crop', (x0, y0, x1, y1), 'labels', v.Level1.value_counts().head(10).to_dict())

# ---- SPATCH sections: REVISE map and window ranking
def spatch(sid, opx=10, win=700):
    f = C / 'work' / sid / 'detail' / sid / 'REVISE' / 'units.csv'
    u = pd.read_csv(f, usecols=['unit_id', 'Level1', 'x', 'y', 'included', 'unit_type'], dtype={'unit_id': str, 'Level1': str}, low_memory=False)
    v = u[u.included.astype(str) == 'True']; x, y = v.x.to_numpy(), v.y.to_numpy()
    top = v.Level1.value_counts().index.tolist()
    code = v.Level1.map({k: i for i, k in enumerate(top[:7])}).fillna(7).astype(int).to_numpy()
    W, H = int(x.max() / opx) + 20, int(y.max() / opx) + 20
    img = np.full((H, W, 3), 255, np.uint8); o = np.random.default_rng(0).permutation(len(v))
    img[(y[o] / opx).astype(int), (x[o] / opx).astype(int)] = np.array(PAL, np.uint8)[code[o]]
    im = Image.fromarray(img); d = ImageDraw.Draw(im)
    for g in range(0, int(x.max()) + 1, 1000): d.line([(g / opx, 0), (g / opx, H)], fill=(0, 0, 0)); d.text((g / opx + 2, 2), str(g), fill=(0, 0, 0))
    for g in range(0, int(y.max()) + 1, 1000): d.line([(0, g / opx), (W, g / opx)], fill=(0, 0, 0)); d.text((2, g / opx + 2), str(g), fill=(0, 0, 0))
    for i, k in enumerate(top[:7] + ['Other']): d.rectangle([W - 130, 6 + 14 * i, W - 120, 16 + 14 * i], fill=PAL[i]); d.text((W - 115, 5 + 14 * i), k, fill=(0, 0, 0))
    st = win / 2; df = pd.DataFrame(dict(gx=np.floor(x / st).astype(int), gy=np.floor(y / st).astype(int), lab=v.Level1.to_numpy()))
    ct = df.groupby(['gx', 'gy', 'lab']).size().unstack(fill_value=0); idx = {k: i for i, k in enumerate(ct.index)}; rows = []
    for (a, b) in ct.index:
        tot = None
        for da in (0, 1):
            for db in (0, 1):
                if (a + da, b + db) in idx:
                    r = ct.iloc[idx[(a + da, b + db)]]; tot = r if tot is None else tot + r
        n = int(tot.sum()); s = (tot / n).sort_values(ascending=False)
        rows.append(dict(cx=(a + 1) * st, cy=(b + 1) * st, n=n, top=s.index[0], top_share=round(float(s.iloc[0]), 2), n5=int((s >= 0.05).sum()), ent=round(float(-(s[s > 0] * np.log(s[s > 0])).sum()), 2), mix=' '.join(f'{k}:{q:.2f}' for k, q in s.head(5).items())))
    t = pd.DataFrame(rows); med = t.n.median()
    sub = v.sample(min(len(v), 20000), random_state=0)[['x', 'y']].to_numpy()
    print('=====', sid, 'n', len(u), 'included', len(v), 'unit_type', u.unit_type.unique()[:3], 'nn step', round(step(sub), 2), 'extent', x.min(), y.min(), x.max(), y.max(), 'labels', v.Level1.value_counts().head(10).to_dict(), 'median window n', med)
    print(t[t.n >= 0.8 * med].sort_values('ent', ascending=False).head(14).to_string(index=False), flush=True)
    emit(sid + '.overview.jpg', jpg(im, 62))

for sid, fn in [('Visium__zenodo.4739739__CID4465', hires), ('Visium__10x-CRC__P3NAT', p3nat), ('CosMx-SMI__SPATCH__COAD-cosmx-6k', spatch), ('Visium-HD__SPATCH__OV-visium-hd-ff', spatch),
                ('Visium-HD__SPATCH__OV-visium-hd-ffpe', spatch)]:
    try:
        print('=====', sid, flush=True); fn(sid)
    except Exception:
        traceback.print_exc()
(OUT / 'extract_v4_meta.json').write_text(json.dumps(META, indent=1))
for f in sorted(OUT.iterdir()): print('LS', f.name, f.stat().st_size)
