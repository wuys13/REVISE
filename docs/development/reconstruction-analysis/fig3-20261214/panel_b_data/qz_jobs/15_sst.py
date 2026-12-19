"""Panel b replacement sST tile (2026-12-18): Visium E-MTAB-13530 P24-T1. Registration of the delivered coordinates
on the Space Ranger hires image (least squares over Raw barcodes), the hires image, the delivered REVISE units, and an
overview of the sST nucleus route's cells (in spot + out of spot) for the window choice. Writes fig3_panel_b_20261218/extract_v5."""
import os, subprocess, sys
os.environ['NUMPY_MADVISE_HUGEPAGE'] = '0'
PY = '/root/revise_envs/rescore_20261209/venv/bin/python'
if sys.executable != PY:
    raise SystemExit(subprocess.run([PY, '-u', __file__], env=dict(os.environ, MPLBACKEND='Agg')).returncode)
import hashlib, io, json
import numpy as np, pandas as pd
from PIL import Image, ImageDraw
from pathlib import Path
Image.MAX_IMAGE_PIXELS = None
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
C = R / 'tier1_protocol_rescore_20261209'
A1 = R / 'tier1_sst_image_gapfill_20261214/assets'   # the 2026-12-07 asset folders of P24-T1 are empty
ROUTE = R / 'sst_placement_bench_20261216/tier1_full_v1/figures'
OUT = R / 'fig3_panel_b_20261218' / 'extract_v5'
sid = 'Visium__E-MTAB-13530__P24-T1'
META = {}
PAL = [(31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189), (140, 86, 75), (227, 119, 194),
       (188, 189, 34), (23, 190, 207), (174, 199, 232), (255, 187, 120), (152, 223, 138)]


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
    return h.hexdigest()


def units(m):
    f = C / 'work' / sid / 'detail' / sid / m / 'units.csv'
    head = pd.read_csv(f, nrows=1).columns
    cols = [c for c in ('unit_id', 'Level1', 'x', 'y', 'included', 'parent_spot') if c in head]
    u = pd.read_csv(f, usecols=cols, dtype={'unit_id': str, 'Level1': str, 'parent_spot': str}, low_memory=False)
    u = u[u.included.astype(str) == 'True']
    META[m] = dict(units_csv=str(f), units_csv_sha256=sha(f), n_included=len(u), labels=u.Level1.value_counts().to_dict())
    return u


d = A1 / sid
print(sorted(p.name for p in d.iterdir()), flush=True)
pos = d / 'tissue_positions.csv' if (d / 'tissue_positions.csv').is_file() else d / 'tissue_positions_list.csv'
head = open(pos).readline()
tp = (pd.read_csv(pos) if 'barcode' in head else pd.read_csv(pos, header=None, names=['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres'])).set_index('barcode')
sf = json.loads((d / 'scalefactors_json.json').read_text()); s = float(sf['tissue_hires_scalef'])
r = units('Raw')
j = r.set_index('unit_id').join(tp, how='inner')
Aq = np.c_[j[['x', 'y']].to_numpy(float), np.ones(len(j))]; B = j[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
M = np.linalg.lstsq(Aq, B, rcond=None)[0]; resid = float(np.abs(Aq @ M - B).max())
from scipy.spatial import cKDTree
pitch = float(np.median(cKDTree(B).query(B, k=2)[0][:, 1]))
F = np.vstack([M.T, [0, 0, 1]]); A = np.diag([s, s, 1.0]) @ F
um = 100.0 / (pitch * s)
META.update(delivered_to_fullres=F.tolist(), fit_residual_px=resid, n_fit=len(j), spot_pitch_fullres_px=pitch,
            delivered_to_image_px=A.tolist(), um_per_image_px=um, scalefactors=sf, positions=str(pos))
print('fit joined', len(j), 'of', len(r), 'resid', resid, 'pitch', pitch, 'um/hires px', um, flush=True)
img = Image.open(d / 'tissue_hires_image.png').convert('RGB')
META['hires'] = dict(path=str(d / 'tissue_hires_image.png'), sha256=sha(d / 'tissue_hires_image.png'), size=list(img.size))
o = io.BytesIO(); img.save(o, 'JPEG', quality=90); (OUT / f'{sid}.hires.jpg').write_bytes(o.getvalue())
print('hires jpg', len(o.getvalue()), hashlib.sha256(o.getvalue()).hexdigest(), flush=True)
v = units('REVISE')
data = v[['unit_id', 'x', 'y', 'Level1'] + (['parent_spot'] if 'parent_spot' in v else [])].round({'x': 4, 'y': 4}).to_csv(index=False).encode()
(OUT / f'{sid}.all.REVISE.csv').write_bytes(data); print('delivered REVISE', len(v), len(data), hashlib.sha256(data).hexdigest(), flush=True)
rf = ROUTE / f'{sid}.route_all_cells.csv.gz'
META['route_units'] = dict(path=str(rf), sha256=sha(rf))
ru = pd.read_csv(rf, dtype={'unit_id': str})
print('route', len(ru), ru.in_spot.value_counts().to_dict(), ru.Level1.value_counts().to_dict(), flush=True)
# overview: hires image | route cells coloured by Level1 (out of spot drawn too), 100-px grid labels
order = ru.Level1.value_counts().index.tolist(); col = {l: PAL[i] if i < len(PAL) else (128, 128, 128) for i, l in enumerate(order)}
p = np.c_[ru.x.to_numpy(float), ru.y.to_numpy(float), np.ones(len(ru))] @ A.T
ov = img.copy(); dr = ImageDraw.Draw(ov)
for (x, y), l in zip(p[:, :2], ru.Level1):
    dr.point((x, y), fill=col[l])
for g in range(0, img.size[0], 100): dr.text((g, 2), str(g), fill=(0, 0, 0))
for g in range(0, img.size[1], 100): dr.text((2, g), str(g), fill=(0, 0, 0))
both = Image.new('RGB', (img.size[0] * 2 + 240, img.size[1]), 'white'); both.paste(img, (0, 0)); both.paste(ov, (img.size[0], 0))
dd = ImageDraw.Draw(both)
for i, l in enumerate(order[:len(PAL)]):
    dd.rectangle([2 * img.size[0] + 8, 10 + 16 * i, 2 * img.size[0] + 20, 22 + 16 * i], fill=PAL[i]); dd.text((2 * img.size[0] + 26, 10 + 16 * i), f'{l} ({int((ru.Level1 == l).sum())})', fill=(0, 0, 0))
small = both.resize((both.size[0] // 2, both.size[1] // 2), Image.LANCZOS)
o = io.BytesIO(); small.save(o, 'JPEG', quality=85); (OUT / f'{sid}.overview.jpg').write_bytes(o.getvalue())
print('overview', len(o.getvalue()), small.size, flush=True)
(OUT / 'extract_v5_sst_meta.json').write_text(json.dumps({sid: META}, indent=1))
print('SST-DONE', flush=True)
