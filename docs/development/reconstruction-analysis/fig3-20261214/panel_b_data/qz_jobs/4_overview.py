import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import base64, gzip, hashlib, io, json, tarfile, time, traceback
import numpy as np, pandas as pd, anndata as ad
from PIL import Image, ImageDraw
from pathlib import Path
Image.MAX_IMAGE_PIXELS = None
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
A1 = R / 'tier1_sst_image_20261207b/assets'
OUT = R / 'fig3_panel_b_20261214' / 'extract_v2'; OUT.mkdir(parents=True, exist_ok=True)
META = {}
PAL = [(37, 125, 224), (244, 114, 48), (0, 184, 148), (242, 166, 0), (0, 138, 23), (106, 76, 226), (236, 70, 71), (120, 120, 120)]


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
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def units(sid, m, cols=('unit_id', 'Level1', 'x', 'y', 'included', 'parent_spot')):
    f = C / 'work' / sid / 'detail' / sid / m / 'units.csv'
    u = pd.read_csv(f, usecols=list(cols), dtype={'unit_id': str, 'Level1': str, 'parent_spot': str}, low_memory=False)
    u['included'] = u.included.astype(str) == 'True'
    META.setdefault(sid, {})[m] = dict(units_csv=str(f), units_csv_sha256=sha(f), n=len(u), n_included=int(u.included.sum()),
                                       labels_included=u[u.included].Level1.value_counts().to_dict())
    return u


def jpg(im, q=72):
    o = io.BytesIO(); im.convert('RGB').save(o, 'JPEG', quality=q); return o.getvalue()


def step(xy):
    from scipy.spatial import cKDTree
    d = cKDTree(xy).query(xy, k=2)[0][:, 1]; return float(np.median(d))


def overview(sid, img, px, py, lab, side=1000, r=1, sub=60000):
    """img: PIL image; px, py: unit positions in its pixels. Writes <sid>.overview.jpg (plain | overlay side by side)."""
    k = side / max(img.size); small = img.convert('RGB').resize((round(img.size[0] * k), round(img.size[1] * k)), Image.BILINEAR)
    over = small.copy(); d = ImageDraw.Draw(over)
    order = pd.Series(lab).value_counts().index.tolist(); col = {l: PAL[min(i, 7)] for i, l in enumerate(order)}
    idx = np.arange(len(px))
    if len(idx) > sub:
        idx = np.random.default_rng(0).choice(idx, sub, replace=False)
    for i in idx:
        x, y = px[i] * k, py[i] * k
        d.rectangle([x - r, y - r, x + r, y + r], fill=col[lab[i]])
    both = Image.new('RGB', (small.size[0] * 2 + 6, small.size[1]), 'white'); both.paste(small, (0, 0)); both.paste(over, (small.size[0] + 6, 0))
    emit(f'{sid}.overview.jpg', jpg(both))
    inside = float(((px >= 0) & (px < img.size[0]) & (py >= 0) & (py < img.size[1])).mean())
    print('  overview', sid, 'image', img.size, 'k', round(k, 5), 'units inside image', round(inside, 4), 'legend', {l: i for i, l in enumerate(order[:8])}, flush=True)
    META[sid]['overview'] = dict(image_size=list(img.size), scale=k, inside=inside, colours=order[:8])


def positions(path):
    head = open(path).readline()
    if 'barcode' in head:
        t = pd.read_csv(path)
    else:
        t = pd.read_csv(path, header=None, names=['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres'])
    return t.set_index('barcode')


def fit(sid, tp):
    """delivered (x, y) of the Raw spots -> full-resolution pixels (col, row), least squares over barcodes."""
    r = units(sid, 'Raw', ('unit_id', 'Level1', 'x', 'y', 'included')); v = units(sid, 'REVISE')
    j = r.set_index('unit_id').join(tp, how='inner')
    Aq = np.c_[j[['x', 'y']].to_numpy(float), np.ones(len(j))]; B = j[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    M = np.linalg.lstsq(Aq, B, rcond=None)[0]; resid = float(np.abs(Aq @ M - B).max()); pitch = step(B)
    print('  fit', sid, 'raw', len(r), 'joined', len(j), 'M', np.round(M, 4).tolist(), 'resid px', resid, 'pitch fullres px', round(pitch, 3), 'um/fullres px', round(100 / pitch, 5), flush=True)
    META[sid].update(delivered_to_fullres=M.tolist(), fit_residual_px=resid, n_fit=len(j), spot_pitch_fullres_px=pitch, um_per_fullres_px=100.0 / pitch)
    return r, v, M


def hires(sid, image_scale_key='tissue_hires_scalef'):
    d = A1 / sid
    pos = d / 'tissue_positions.csv' if (d / 'tissue_positions.csv').is_file() else d / 'tissue_positions_list.csv'
    sf = json.loads((d / 'scalefactors_json.json').read_text()); s = float(sf[image_scale_key])
    r, v, M = fit(sid, positions(pos))
    img = Image.open(d / 'tissue_hires_image.png')
    v = v[v.included]; f = np.c_[v[['x', 'y']].to_numpy(float), np.ones(len(v))] @ M
    overview(sid, img, f[:, 0] * s, f[:, 1] * s, v.Level1.to_numpy(), r=1)
    META[sid].update(image=str(d / 'tissue_hires_image.png'), image_sha256=sha(d / 'tissue_hires_image.png'), scalefactors=sf, image_scale=s,
                     um_per_image_px=100.0 / (META[sid]['spot_pitch_fullres_px'] * s))
    print('  hires', sid, 'scalef', s, 'um/image px', META[sid]['um_per_image_px'], sf, flush=True)
    # the whole hires image and all units are small: stage them
    (OUT / f'{sid}.hires.jpg').write_bytes(jpg(img, 90))
    v[['unit_id', 'x', 'y', 'Level1', 'parent_spot']].round({'x': 4, 'y': 4}).to_csv(OUT / f'{sid}.all.REVISE.csv', index=False)


for sid in ('Visium__E-MTAB-13530__P17-T1', 'Visium__E-MTAB-13530__P15-B2', 'Visium__GSE276841__GSM8506649-03422', 'Visium__GSE210041__GSM6415706'):
    try:
        print('=====', sid, flush=True); hires(sid)
    except Exception:
        traceback.print_exc()

# ---- P5NAT: CytAssist image
try:
    sid = 'Visium__10x-CRC__P5NAT'; print('=====', sid, flush=True)
    V = R / 'raw_data_he_20261207/10x-CRC/P5NAT'
    T = np.array(json.loads(gzip.open(V / 'GSM8594563_P5NAT_alignment_file.json.gz').read())['cytAssistInfo']['transformImages'], float)
    r, v, M = fit(sid, pd.read_csv(V / 'GSM8594563_P5NAT_tissue_positions.csv.gz').set_index('barcode'))
    v = v[v.included]; f = np.c_[v[['x', 'y']].to_numpy(float), np.ones(len(v))] @ M
    px, py = T[0, 0] * f[:, 0] + T[0, 1] * f[:, 1] + T[0, 2], T[1, 0] * f[:, 0] + T[1, 1] * f[:, 1] + T[1, 2]
    img = Image.open(io.BytesIO(gzip.open(V / 'GSM8594563_P5NAT_image.tif.gz').read()))
    overview(sid, img, px, py, v.Level1.to_numpy())
    lin = float(np.sqrt(abs(np.linalg.det(T[:2, :2]))))
    META[sid].update(transformImages=T.tolist(), um_per_cytassist_px=100.0 / (META[sid]['spot_pitch_fullres_px'] * lin), cytassist_size=list(img.size),
                     image=str(V / 'GSM8594563_P5NAT_image.tif.gz'), image_sha256=sha(V / 'GSM8594563_P5NAT_image.tif.gz'))
    print('  cytassist um/px', META[sid]['um_per_cytassist_px'], 'T', T.tolist(), flush=True)
    v[['unit_id', 'x', 'y', 'Level1', 'parent_spot']].round({'x': 4, 'y': 4}).to_csv(OUT / f'{sid}.all.REVISE.csv', index=False)
except Exception:
    traceback.print_exc()

# ---- breast GSE243280: full-resolution microscope TIFF
try:
    sid = 'Visium__GSE243280__Sample-1'; print('=====', sid, flush=True)
    B = R / 'tier1_full_slice_repairs_20261128T052647Z/native_visium_breast'
    r, v, M = fit(sid, positions(B / 'tissue_positions.csv'))
    import tifffile
    with tifffile.TiffFile(B / 'GSM7782699_tissue_image.tif') as tif:
        for i, p in enumerate(tif.pages[:6]):
            print('  tiff page', i, p.shape, p.dtype, 'compression', p.compression, 'tiled', p.is_tiled, 'tile', getattr(p, 'tilewidth', None), 'photometric', p.photometric, flush=True)
        print('  series', [(s.shape, len(s.levels)) for s in tif.series])
    img = Image.open(B / 'GSM7782699_tissue_image.tif'); print('  PIL', img.size, img.mode, flush=True)
    small = img.reduce(8) if hasattr(img, 'reduce') else img
    v = v[v.included]; f = np.c_[v[['x', 'y']].to_numpy(float), np.ones(len(v))] @ M
    overview(sid, small, f[:, 0] / 8, f[:, 1] / 8, v.Level1.to_numpy())
    META[sid].update(image=str(B / 'GSM7782699_tissue_image.tif'), image_size=list(img.size), scalefactors=json.loads((B / 'scalefactors.json').read_text()))
    v[['unit_id', 'x', 'y', 'Level1', 'parent_spot']].round({'x': 4, 'y': 4}).to_csv(OUT / f'{sid}.all.REVISE.csv', index=False)
except Exception:
    traceback.print_exc()

# ---- Xenium FAD_1: is VisiumImage_FAD_1.jpg in the frame of the delivered coordinates?
try:
    sid = 'Xenium__Xenium-AD__FAD-1'; print('=====', sid, flush=True)
    F = R / 'raw_data/RealPair-ST/FAD_1'
    man = json.loads((F / 'manifest.json').read_text())
    print('  manifest keys', list(man.keys())[:40] if isinstance(man, dict) else type(man))
    print('  manifest head', json.dumps(man, default=str)[:2500])
    subprocess.run(f'ls -la {F}/spot_55 | head; ls -la {R}/raw_data/Real_application/public_pairs/Xenium_mouse_brain_FAD_Spotiphy {R}/raw_data/Real_application/public_pairs/Xenium_mouse_brain_FAD_Spotiphy/* | head -60', shell=True)
    img = Image.open(F / 'VisiumImage_FAD_1.jpg'); print('  image', img.size, img.mode, flush=True)
    v = units(sid, 'REVISE'); v = v[v.included]
    a = ad.read_h5ad(R / 'raw_data/Real_application/public_pairs/Xenium_mouse_brain_FAD_Spotiphy/prepared/Xenium_FAD_1.h5ad', backed='r')
    print('  prepared', a.shape, list(a.obs.columns)[:20], list(a.obsm.keys()), list(a.uns.keys())[:20]); print(a.obs.head(3).to_string()); a.file.close()
    overview(sid, img, v.x.to_numpy(float), v.y.to_numpy(float), v.Level1.to_numpy())
    META[sid].update(image=str(F / 'VisiumImage_FAD_1.jpg'), image_sha256=sha(F / 'VisiumImage_FAD_1.jpg'), image_size=list(img.size))
except Exception:
    traceback.print_exc()

# ---- Visium HD P5CRC: hires image stored in raw.h5ad, delivered coordinates = full-resolution H&E pixels
try:
    sid = 'Visium-HD__10x-CRC__P5CRC'; print('=====', sid, flush=True)
    a = ad.read_h5ad(R / 'tier1_runs_20261117/outputs/hST' / sid / sid / 'raw.h5ad', backed='r')
    lib = next(iter(a.uns['spatial'])); S = a.uns['spatial'][lib]; sf = {k: float(x) for k, x in S['scalefactors'].items()}
    him = Image.fromarray((np.asarray(S['images']['hires']) * (255 if np.asarray(S['images']['hires']).max() <= 1.0 else 1)).astype(np.uint8)); a.file.close()
    v = units(sid, 'REVISE', ('unit_id', 'Level1', 'x', 'y', 'included')); v = v[v.included]
    s = sf['tissue_hires_scalef']
    overview(sid, him, v.x.to_numpy(float) * s, v.y.to_numpy(float) * s, v.Level1.to_numpy(), r=0, sub=150000)
    META[sid].update(scalefactors=sf, library=lib)
    v[['unit_id', 'x', 'y', 'Level1']].round({'x': 2, 'y': 2}).to_csv(OUT / f'{sid}.all.REVISE.csv', index=False)
    print('  sf', sf)
except Exception:
    traceback.print_exc()
(OUT / 'overview_meta.json').write_text(json.dumps(META, indent=1, default=str))
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ('Raw', 'REVISE')} for k, v in META.items()}, default=str)[:6000])
subprocess.run(f'ls -la {OUT}', shell=True)
