#!/usr/bin/env python3
"""Fig. 3 panel b, sST nucleus route (2026-12-17): redraw a delivered sST tile from the route's cells.

The user asked (2026-12-17) that the Visium plots show the out-of-spot cells. This keeps the tile's window, image and
coordinate transform (panel_b_data/<key>/meta.json, he.jpg, written by tier1_fig3_panel_b.py) and replaces its units by
every nucleus of the route: the in-spot nuclei and the out-of-spot nuclei, each with its route Level1.

Input  --units: <QZ tier1_full_v1>/figures/<sid>.route_all_cells.csv.gz (unit_id, x, y in delivered coordinates, Level1,
       in_spot), fetched; --route-long: the route's long table (for the all-cells A1_ARI written into meta).
Output --out/<key>/{units_REVISE.csv, he.jpg, meta.json}, read by tier1_fig3_layout_sketch.py for tags *_sst_route*.

--he-image / --coords (2026-12-18, 10x-CRC Visium v2): the delivered tile's background is the CytAssist capture; with
these the background is cut instead from the microscope H&E crop the route ran on (scripts/tier1_sst_microscope_crop.py),
for the same window centre and width. --coords is the route's stage record coords/<sid>.json (delivered -> um, and the
um/px of the crop frame), so the units and the image share one transform.
"""
import argparse
import hashlib
import json
import io
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / 'docs/development/reconstruction-analysis'


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--key', required=True, help='tile key, e.g. sst_breast')
    parser.add_argument('--units', type=Path, required=True)
    parser.add_argument('--route-long', type=Path, default=D / 'sst-placement-bench-20261216/tier1_full_v1/route_long.csv')
    parser.add_argument('--tiles', type=Path, default=D / 'fig3-20261214/panel_b_data')
    parser.add_argument('--out', type=Path, default=D / 'fig3-20261214/panel_b_data_sst_route')
    parser.add_argument('--mark-um', type=float, default=8.0)
    parser.add_argument('--he-image', type=Path, help='microscope crop (tif) to cut the background from')
    parser.add_argument('--coords', type=Path, help="route coords/<sid>.json: delivered_to_um, full_mpp (crop frame)")
    parser.add_argument('--he-source', default='', help='provenance text for meta.image')
    parser.add_argument('--root-name', default='tier1_full_v1')
    args = parser.parse_args()

    src = args.tiles / args.key
    meta = json.loads((src / 'meta.json').read_text())
    he_bytes = None
    if args.he_image:
        import tifffile
        from PIL import Image
        A0 = np.asarray(meta['delivered_to_image_px'], float)
        wx0, wy0, wx1, wy1 = meta['window_image_px']
        centre_img = np.array([(wx0 + wx1) / 2, (wy0 + wy1) / 2, 1.0])
        centre_del = np.linalg.solve(A0, centre_img)                      # window centre, delivered coordinates
        c = json.loads(args.coords.read_text())
        to_um = np.asarray(c['delivered_to_um'], float)                   # [x, y, 1] @ to_um = um
        mpp = float(c['full_mpp'])                                        # crop frame: px = um / mpp
        B = np.eye(3)
        B[:2, :] = to_um.T / mpp
        cx, cy, _ = B @ centre_del
        half = meta['window_um'] / mpp / 2
        box = [int(round(cx - half)), int(round(cy - half)), int(round(cx + half)), int(round(cy + half))]
        img = tifffile.imread(args.he_image)
        cut = img[box[1]:box[3], box[0]:box[2]]
        n_px = meta['image'].get('output_pixels', 480) if meta.get('image') else 480
        buf = io.BytesIO()
        Image.fromarray(cut).resize((n_px, n_px), Image.LANCZOS).save(buf, 'JPEG', quality=90)
        he_bytes = buf.getvalue()
        meta.update(delivered_to_image_px=B.tolist(), window_image_px=[float(v) for v in box], flip_y=False,
                    um_per_image_px=mpp, image_kind='H&E',
                    image_note='microscope H&E of the same Visium v2 section (10x Genomics dataset page), cropped at '
                               f'{mpp:.2f} um/px; replaces the CytAssist capture of the delivered tile')
        meta['image'] = dict(file=args.he_image.name, file_sha256=sha256(args.he_image.read_bytes()),
                             source=args.he_source, output='he.jpg', output_pixels=n_px, output_sha256=sha256(he_bytes),
                             source_pixels_across=float(box[2] - box[0]))
    raw_bytes = args.units.read_bytes()
    u = pd.read_csv(args.units, dtype={'unit_id': str})
    A = np.asarray(meta['delivered_to_image_px'], float)
    x0, y0, x1, _ = meta['window_image_px']
    side = x1 - x0
    p = np.c_[u.x.to_numpy(float), u.y.to_numpy(float), np.ones(len(u))] @ A.T
    u = u.assign(u=(p[:, 0] - x0) / side, v=(p[:, 1] - y0) / side)
    if meta.get('flip_y'):
        u['v'] = 1 - u['v']
    keep = u[u.u.between(0, 1) & u.v.between(0, 1)].rename(columns={'Level1': 'label'})
    keep = keep[['unit_id', 'x', 'y', 'u', 'v', 'label', 'in_spot']].sort_values('unit_id').reset_index(drop=True)
    keep[['u', 'v']] = keep[['u', 'v']].round(5)
    data = keep.to_csv(index=False).encode()

    route = pd.read_csv(args.route_long, keep_default_na=False)
    pick = route[(route.sample_id == meta['sample_id']) & (route.metric == 'A1_ARI')].set_index('method').value
    dest = args.out / args.key
    dest.mkdir(parents=True, exist_ok=True)
    (dest / 'units_REVISE.csv').write_bytes(data)
    if he_bytes is not None:
        (dest / 'he.jpg').write_bytes(he_bytes)
    elif (src / 'he.jpg').is_file():
        shutil.copyfile(src / 'he.jpg', dest / 'he.jpg')
    in_spot = keep.in_spot.astype(str).str.lower() == 'true'
    meta['units'] = dict(
        unit='nucleus', mark=args.mark_um, n_in_window=len(keep), n_out_of_spot=int((~in_spot).sum()),
        source=f'sST nucleus route, all cells (in spot + out of spot), {args.root_name} cells_all.h5ad',
        staged_table=args.units.name, staged_table_sha256=sha256(raw_bytes), sha256=sha256(data),
        labels=keep.label.value_counts().to_dict(), labels_out_of_spot=keep[~in_spot].label.value_counts().to_dict(),
        all_cells_ari=float(pick['REVISE-nuclei-all']), in_spot_ari=float(pick['REVISE-nuclei']),
        delivered_tile=str(src.relative_to(D)))
    (dest / 'meta.json').write_text(json.dumps(meta, indent=1, ensure_ascii=False) + '\n')
    print(args.key, len(keep), 'nuclei in window,', meta['units']['n_out_of_spot'], 'out of spot')


if __name__ == '__main__':
    main()
