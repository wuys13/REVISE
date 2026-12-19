import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import base64, gzip, hashlib, io, json, traceback
import numpy as np, pandas as pd, anndata as ad
from PIL import Image
from pathlib import Path
Image.MAX_IMAGE_PIXELS = None
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
OUT = R / 'fig3_panel_b_20261214' / 'extract_v1'; OUT.mkdir(parents=True, exist_ok=True)
META = {}


def emit(name, data):
    (OUT / name).write_bytes(data)
    print(f'@@FILE {name} sha256={hashlib.sha256(data).hexdigest()} bytes={len(data)}')
    print(base64.b64encode(gzip.compress(data, 9)).decode()); print('@@END', flush=True)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def units(sid, m):
    f = C / 'work' / sid / 'detail' / sid / m / 'units.csv'
    u = pd.read_csv(f, usecols=['unit_id', 'Level1', 'x', 'y', 'included', 'unit_type', 'coordinate_source', 'parent_spot', 'exclusion_reason'],
                    dtype={'unit_id': str, 'Level1': str, 'parent_spot': str, 'exclusion_reason': str}, low_memory=False)
    u['included'] = u.included.astype(str) == 'True'
    META.setdefault(sid, {})[m] = dict(units_csv=str(f), units_csv_sha256=sha(f), n=len(u), n_included=int(u.included.sum()),
                                       exclusion=u.exclusion_reason.fillna('').value_counts().to_dict(),
                                       unit_type=u.unit_type.value_counts().to_dict(), coordinate_source=u.coordinate_source.value_counts().to_dict(),
                                       labels_included=u[u.included].Level1.value_counts().to_dict())
    return u


def put(sid, tag, m, u, cols=('unit_id', 'x', 'y', 'Level1')):
    d = u[list(cols)].copy()
    for c in ('x', 'y'):
        d[c] = d[c].round(3)
    emit(f'{sid}.{tag}.{m}.csv', d.to_csv(index=False).encode()); print('  rows', sid, tag, m, len(d), flush=True)


def box(u, cx, cy, half, fx=lambda u: u.x, fy=lambda u: u.y):
    return u[(fx(u) - cx).abs().le(half) & (fy(u) - cy).abs().le(half)]


def jpg(im, q=88):
    o = io.BytesIO(); im.convert('RGB').save(o, 'JPEG', quality=q, subsampling=0); return o.getvalue()


def step(xy):
    from scipy.spatial import cKDTree
    d = cKDTree(xy).query(xy, k=2)[0][:, 1]; return float(np.median(d))


# ---- Xenium P2CRC and Visium HD P2CRC: a 1.6 mm box in each slide's H&E pixel frame (0.2738 um/px)
for sid in ('Xenium__10x-CRC__P2CRC', 'Visium-HD__10x-CRC__P2CRC'):
    try:
        print('=====', sid, flush=True)
        rec = json.loads((C / 'work' / sid / 'detail' / sid / 'Raw' / 'receipt.json').read_text())['argv']
        raw_path = rec[rec.index('--raw') + 1]
        a = ad.read_h5ad(raw_path, backed='r'); ann = a.obs['Level1'].astype(str).str.replace('/', '_'); ann.index = a.obs_names.astype(str)
        if 'spatial' in a.uns:
            META.setdefault(sid, {})['scalefactors'] = {k: float(v) for k, v in next(iter(a.uns['spatial'].values()))['scalefactors'].items()}
        a.file.close()
        for m in ('Raw', 'REVISE'):
            u = units(sid, m); u = u[u.included]
            b = box(u, 56300, 9900, 2925).copy()
            if m == 'Raw':
                b['raw_annotation'] = ann.reindex(b.unit_id).to_numpy()
                put(sid, 'box', m, b, ('unit_id', 'x', 'y', 'Level1', 'raw_annotation'))
            else:
                put(sid, 'box', m, b)
        META[sid]['raw_path'] = raw_path; META[sid]['box'] = dict(center=[56300, 9900], half=2925, frame='delivered obsm spatial = H&E full-resolution pixels')
    except Exception:
        traceback.print_exc()

# ---- Visium P2CRC: spots and virtual cells in a 3 mm box, CytAssist image crop
try:
    sid = 'Visium__10x-CRC__P2CRC'; print('=====', sid, flush=True)
    V = R / 'raw_data_he_20261207/10x-CRC/P2CRC'; K = 126.9833
    T = np.array(json.loads(gzip.open(V / 'GSM8594561_P2CRC_alignment_file.json.gz').read())['cytAssistInfo']['transformImages'], float)
    tp = pd.read_csv(V / 'GSM8594561_P2CRC_tissue_positions.csv.gz').set_index('barcode')
    r = units(sid, 'Raw'); v = units(sid, 'REVISE')
    j = r.set_index('unit_id').join(tp, how='inner')
    A = np.c_[j[['x', 'y']].to_numpy(), np.ones(len(j))]; B = j[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    M = np.linalg.lstsq(A, B, rcond=None)[0]; resid = float(np.abs(A @ M - B).max())
    pitch = step(B); print('  delivered -> fullres affine', M.tolist(), 'resid', resid, 'spot pitch fullres px', pitch)

    def cyt(u):
        f = np.c_[u[['x', 'y']].to_numpy(), np.ones(len(u))] @ M
        return T[0, 0] * f[:, 0] + T[0, 1] * f[:, 1] + T[0, 2], T[1, 0] * f[:, 0] + T[1, 1] * f[:, 1] + T[1, 2]
    for u in (r, v):
        u['px'], u['py'] = cyt(u)
    X0, Y0, W = 1000, 1100, 1700
    img = Image.open(io.BytesIO(gzip.open(V / 'GSM8594561_P2CRC_image.tif.gz').read())); crop = img.crop((X0, Y0, X0 + W, Y0 + W))
    emit(f'{sid}.cytassist_crop.jpg', jpg(crop, 90))
    put(sid, 'all', 'Raw', r[r.included], ('unit_id', 'x', 'y', 'Level1', 'px', 'py'))
    vb = v[v.included & v.px.between(X0, X0 + W) & v.py.between(Y0, Y0 + W)]
    put(sid, 'crop', 'REVISE', vb, ('unit_id', 'x', 'y', 'Level1', 'px', 'py', 'parent_spot'))
    lin = float(np.sqrt(abs(np.linalg.det(T[:2, :2]))))
    META[sid].update(delivered_to_fullres=M.tolist(), fit_residual_px=resid, transformImages=T.tolist(), spot_pitch_fullres_px=pitch,
                     um_per_fullres_px=100.0 / pitch, um_per_cytassist_px=100.0 / (pitch * lin), cytassist_size=list(img.size), crop=[X0, Y0, W, W],
                     image=str(V / 'GSM8594561_P2CRC_image.tif.gz'), image_sha256=sha(V / 'GSM8594561_P2CRC_image.tif.gz'),
                     px_frame='px, py = CytAssist image.tif pixels (full image, not crop-relative)', n_revise_in_crop=len(vb))
except Exception:
    traceback.print_exc()

# ---- Xenium breast Rep1: two candidate 1.6 mm boxes (microns)
try:
    sid = 'Xenium__10x-FFPE__Rep1'; print('=====', sid, flush=True)
    for m in ('Raw', 'REVISE'):
        u = units(sid, m); u = u[u.included]
        put(sid, 'boxA', m, box(u, 1300, 900, 900)); put(sid, 'boxB', m, box(u, 5900, 3300, 900))
    META[sid]['boxes'] = dict(boxA=dict(center=[1300, 900], half=900), boxB=dict(center=[5900, 3300], half=900), frame='delivered obsm spatial = Xenium microns')
except Exception:
    traceback.print_exc()

# ---- Visium mouse brain: everything + image
try:
    sid = 'Visium__Visium-mouse-brain__ST-mouse-brain'; print('=====', sid, flush=True)
    Mo = R / 'raw_data/visium_mouse_brain'
    r = units(sid, 'Raw'); v = units(sid, 'REVISE')
    put(sid, 'all', 'Raw', r[r.included]); put(sid, 'all', 'REVISE', v[v.included], ('unit_id', 'x', 'y', 'Level1', 'parent_spot'))
    img = Image.open(Mo / 'img_mouse_brain.png'); pitch = step(r[['x', 'y']].to_numpy(float))
    emit(f'{sid}.image.jpg', jpg(img, 88))
    a = ad.read_h5ad(Mo / 'ST_mouse_brain.h5ad', backed='r'); sf = {k: float(v_) for k, v_ in next(iter(a.uns['spatial'].values()))['scalefactors'].items()}; a.file.close()
    META[sid].update(image=str(Mo / 'img_mouse_brain.png'), image_sha256=sha(Mo / 'img_mouse_brain.png'), image_size=list(img.size), spot_pitch_px=pitch,
                     um_per_px=100.0 / pitch, scalefactors=sf, frame='delivered obsm spatial = img_mouse_brain.png pixels (checked by overlay)')
    print('  pitch px', pitch, sf)
except Exception:
    traceback.print_exc()

# ---- zebrafish: everything
try:
    sid = 'Stereo-seq__Stereo-seq-zebrafish-5-hpf__zf5'; print('=====', sid, flush=True)
    for m in ('Raw', 'REVISE'):
        u = units(sid, m); put(sid, 'all', m, u, ('unit_id', 'x', 'y', 'Level1', 'included'))
    rec = json.loads((C / 'work' / sid / 'detail' / sid / 'Raw' / 'receipt.json').read_text())['argv']
    a = ad.read_h5ad(rec[rec.index('--raw') + 1], backed='r')
    print('  zesta_preparation', json.dumps(a.uns['zesta_preparation'], default=str)[:1500]); print(a.obs[['spatial_x', 'spatial_y', 'slice', 'time_point']].head(4).to_string())
    print('  slices', a.obs['slice'].astype(str).value_counts().to_dict()); xy = np.asarray(a.obsm['spatial'], float)
    META[sid].update(grid_step=step(xy), zesta_preparation=json.loads(json.dumps(a.uns['zesta_preparation'], default=str))); a.file.close()
    print('  grid step', META[sid]['grid_step'])
except Exception:
    traceback.print_exc()
emit('extract_meta.json', json.dumps(META, indent=1, default=str).encode())
