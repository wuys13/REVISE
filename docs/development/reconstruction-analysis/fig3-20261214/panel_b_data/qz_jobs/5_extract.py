import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import gzip, hashlib, io, json, traceback
import numpy as np, pandas as pd, anndata as ad
from PIL import Image
from pathlib import Path
Image.MAX_IMAGE_PIXELS = None
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
A1 = R / 'tier1_sst_image_20261207b/assets'
OUT = R / 'fig3_panel_b_20261214' / 'extract_v2'; OUT.mkdir(parents=True, exist_ok=True)
META = {}


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def units(sid, m, cols=('unit_id', 'Level1', 'x', 'y', 'included', 'parent_spot', 'exclusion_reason')):
    f = C / 'work' / sid / 'detail' / sid / m / 'units.csv'
    u = pd.read_csv(f, usecols=list(cols), dtype={'unit_id': str, 'Level1': str, 'parent_spot': str, 'exclusion_reason': str}, low_memory=False)
    u['included'] = u.included.astype(str) == 'True'
    info = dict(units_csv=str(f), units_csv_sha256=sha(f), n=len(u), n_included=int(u.included.sum()), labels_included=u[u.included].Level1.value_counts().to_dict())
    if 'exclusion_reason' in u:
        info['exclusion'] = u.exclusion_reason.fillna('').value_counts().to_dict()
    if 'parent_spot' in u:
        info['n_parent_spots'] = int(u[u.included].parent_spot.nunique())
    META.setdefault(sid, {})[m] = info
    return u


def save(name, data):
    (OUT / name).write_bytes(data); print('  wrote', name, len(data), hashlib.sha256(data).hexdigest()[:12], flush=True)


def jpg(im, q=86):
    o = io.BytesIO(); im.convert('RGB').save(o, 'JPEG', quality=q, subsampling=0); return o.getvalue()


def step(xy):
    from scipy.spatial import cKDTree
    d = cKDTree(xy).query(xy, k=2)[0][:, 1]; return float(np.median(d))


def positions(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    head = opener(path, 'rt').readline()
    if 'barcode' in head:
        t = pd.read_csv(path)
    else:
        t = pd.read_csv(path, header=None, names=['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres'])
    return t.set_index('barcode')


def fit(sid, tp):
    """3x3 matrix: delivered (x, y, 1) of the Raw spots -> full-resolution pixels (col, row, 1); least squares over barcodes."""
    r = units(sid, 'Raw', ('unit_id', 'Level1', 'x', 'y', 'included'))
    j = r.set_index('unit_id').join(tp, how='inner')
    Aq = np.c_[j[['x', 'y']].to_numpy(float), np.ones(len(j))]; B = j[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    M = np.linalg.lstsq(Aq, B, rcond=None)[0]; resid = float(np.abs(Aq @ M - B).max()); pitch = step(B)
    F = np.vstack([M.T, [0, 0, 1]])
    META[sid].update(delivered_to_fullres=F.tolist(), fit_residual_px=resid, n_fit=len(j), n_raw=len(r), spot_pitch_fullres_px=pitch, um_per_fullres_px=100.0 / pitch)
    print('  fit', sid, 'joined', len(j), 'of', len(r), 'resid', resid, 'pitch', pitch, flush=True)
    return F


def stage(sid, v, A, img, box, um_per_px, source, tag='crop', q=86):
    """units inside the image box (image px), the crop itself, and the bookkeeping the builder needs."""
    x0, y0, x1, y1 = box
    p = np.c_[v[['x', 'y']].to_numpy(float), np.ones(len(v))] @ np.asarray(A).T
    keep = v[(p[:, 0] >= x0) & (p[:, 0] < x1) & (p[:, 1] >= y0) & (p[:, 1] < y1)]
    cols = ['unit_id', 'x', 'y', 'Level1'] + (['parent_spot'] if 'parent_spot' in keep and keep.parent_spot.notna().any() else [])
    save(f'{sid}.box.REVISE.csv', keep[cols].round({'x': 4, 'y': 4}).to_csv(index=False).encode())
    if img is not None:
        save(f'{sid}.{tag}.jpg', jpg(img.crop((x0, y0, x1, y1)), q))
    META[sid].update(delivered_to_image_px=np.asarray(A).tolist(), um_per_image_px=um_per_px, box_image_px=list(box), n_revise_in_box=len(keep),
                     image_file=f'{sid}.{tag}.jpg' if img is not None else None, image_source=source)


def hires(sid, centre, half=500):
    d = A1 / sid
    pos = d / 'tissue_positions.csv' if (d / 'tissue_positions.csv').is_file() else d / 'tissue_positions_list.csv'
    sf = json.loads((d / 'scalefactors_json.json').read_text()); s = float(sf['tissue_hires_scalef'])
    F = fit(sid, positions(pos)); A = np.diag([s, s, 1.0]) @ F
    img = Image.open(d / 'tissue_hires_image.png'); v = units(sid, 'REVISE'); v = v[v.included]
    box = (max(centre[0] - half, 0), max(centre[1] - half, 0), min(centre[0] + half, img.size[0]), min(centre[1] + half, img.size[1]))
    um = 100.0 / (META[sid]['spot_pitch_fullres_px'] * s)
    stage(sid, v, A, img, box, um, dict(path=str(d / 'tissue_hires_image.png'), sha256=sha(d / 'tissue_hires_image.png'), size=list(img.size),
                                         kind='Space Ranger tissue_hires_image.png', scalefactors=sf, positions=str(pos)))


JOBS = []
JOBS.append(('Visium__E-MTAB-13530__P17-T1', lambda s: hires(s, (1120, 600))))
JOBS.append(('Visium__E-MTAB-13530__P15-B2', lambda s: hires(s, (1260, 540))))
JOBS.append(('Visium__GSE210041__GSM6415706', lambda s: hires(s, (1120, 500))))


def p5nat(sid):
    V = R / 'raw_data_he_20261207/10x-CRC/P5NAT'
    T = np.array(json.loads(gzip.open(V / 'GSM8594563_P5NAT_alignment_file.json.gz').read())['cytAssistInfo']['transformImages'], float)
    F = fit(sid, positions(V / 'GSM8594563_P5NAT_tissue_positions.csv.gz')); A = T @ F
    img = Image.open(io.BytesIO(gzip.open(V / 'GSM8594563_P5NAT_image.tif.gz').read()))
    lin = float(np.sqrt(abs(np.linalg.det(T[:2, :2])))); v = units(sid, 'REVISE'); v = v[v.included]
    stage(sid, v, A, img, (200, 900, 1500, 2300), 100.0 / (META[sid]['spot_pitch_fullres_px'] * lin),
          dict(path=str(V / 'GSM8594563_P5NAT_image.tif.gz'), sha256=sha(V / 'GSM8594563_P5NAT_image.tif.gz'), size=list(img.size),
               kind='GEO GSM8594563 CytAssist image.tif', transformImages=T.tolist()), tag='cytassist_crop', q=90)


def breast(sid):
    B = R / 'tier1_full_slice_repairs_20261128T052647Z/native_visium_breast'
    F = fit(sid, positions(B / 'tissue_positions.csv'))
    img = Image.open(B / 'GSM7782699_tissue_image.tif'); v = units(sid, 'REVISE'); v = v[v.included]
    cx, cy, h = 9709, 14887, 1600
    stage(sid, v, F, img, (cx - h, cy - h, cx + h, cy + h), META[sid]['um_per_fullres_px'],
          dict(path=str(B / 'GSM7782699_tissue_image.tif'), sha256=json.loads((B / 'assets_receipt.json').read_text()).get('microscope_image_sha256'),
               sha256_of='the GEO .tif.gz (assets_receipt.json)', size=list(img.size), kind='GEO GSM7782699 microscope TIFF',
               url='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7782nnn/GSM7782699/suppl/GSM7782699_tissue_image.tif.gz'), q=84)


def hd_p5(sid):
    a = ad.read_h5ad(R / 'tier1_runs_20261117/outputs/hST' / sid / sid / 'raw.h5ad', backed='r')
    lib = next(iter(a.uns['spatial'])); Sp = a.uns['spatial'][lib]; sf = {k: float(x) for k, x in Sp['scalefactors'].items()}
    hi = np.asarray(Sp['images']['hires']); him = Image.fromarray((hi * (255 if hi.max() <= 1.0 else 1)).astype(np.uint8)); a.file.close()
    v = units(sid, 'REVISE', ('unit_id', 'Level1', 'x', 'y', 'included', 'exclusion_reason')); v = v[v.included]
    cx, cy, h = 51000, 47400, 3700
    stage(sid, v, np.eye(3), None, (cx - h, cy - h, cx + h, cy + h), sf['microns_per_pixel'],
          dict(kind='public 10x Visium_HD_Human_Colon_Cancer_P5_tissue_image.btf, read on the workstation', scalefactors=sf, library=lib))
    s = sf['tissue_hires_scalef']
    save(f'{sid}.hires_preview.jpg', jpg(him.crop((round((cx - h) * s), round((cy - h) * s), round((cx + h) * s), round((cy + h) * s))), 88))
    META[sid]['hires_preview'] = dict(scale=s, box_fullres=[cx - h, cy - h, cx + h, cy + h])


def cerebellum(sid):
    v = units(sid, 'REVISE', ('unit_id', 'Level1', 'x', 'y', 'included', 'exclusion_reason')); v = v[v.included]
    d = R / 'tier1_runs_20261117/outputs/hST' / sid / sid
    y = (d / 'sample.yaml').read_text(); print(y)
    xy = v[['x', 'y']].to_numpy(float); st = step(xy)
    save(f'{sid}.box.REVISE.csv', v[['unit_id', 'x', 'y', 'Level1']].round({'x': 3, 'y': 3}).to_csv(index=False).encode())
    a = ad.read_h5ad(d / 'raw.h5ad', backed='r'); print('  raw', a.shape, list(a.obs.columns), list(a.uns.keys())); a.file.close()
    META[sid].update(sample_yaml=y, median_nearest_neighbour=st, xy_min=xy.min(0).tolist(), xy_max=xy.max(0).tolist(), image_file=None)
    print('  nn step', st, xy.min(0), xy.max(0))
    subprocess.run(f'ls -la {R}/raw_data/Real_application/public_pairs/SlideSeqV2_mouse_cerebellum_SpatialScope {R}/raw_data/Real_application/public_pairs/SlideSeqV2_mouse_cerebellum_SpatialScope/*', shell=True)


JOBS += [('Visium__10x-CRC__P5NAT', p5nat), ('Visium__GSE243280__Sample-1', breast), ('Visium-HD__10x-CRC__P5CRC', hd_p5), ('Slide-seqV2__Slide-seqV2__cerebellum', cerebellum)]
for sid, fn in JOBS:
    print('=====', sid, flush=True)
    try:
        fn(sid)
    except Exception:
        traceback.print_exc()
save('extract_v2_meta.json', json.dumps(META, indent=1, default=str).encode())
subprocess.run(f'ls -la {OUT}', shell=True)
