"""Stage records for the 7 sST slices whose usable image was found on 2026-12-18 (route `stage` reads
record['config'] = {positions, scalefactors, image, image_scale_key}):
  * 10x-CRC P2CRC / P3NAT / P5NAT: microscope H&E of the same Visium v2 section from the 10x Genomics dataset pages,
    cropped to the spot region at 0.5 um/px on the local machine (scripts/tier1_sst_microscope_crop.py), uploaded as
    tiled JPEG TIFF; converted here to PNG with PIL; positions are in crop pixels (image_scale_key None).
  * GSE225690 x4: Space Ranger hires H&E from the GEO per-sample zips (raw_data_he_20261218/GSE225690/<gsm>/spatial).
"""
import json, hashlib
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
H = R / 'raw_data_he_20261218'
T = R / 'sst_placement_bench_20261216/tier1_fill_v1'
(T / 'image_records').mkdir(parents=True, exist_ok=True)
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
done = []
for s in ('P2CRC', 'P3NAT', 'P5NAT'):
    d = H / '10x_crc_v2' / s
    tif = d / f'{s}_microscope_crop.tif'
    if not tif.is_file():
        print('missing', tif); continue
    crop = json.loads((d / 'crop.json').read_text())
    assert sha(tif) == crop['crop_tif_sha256'], s
    png = d / f'{s}_microscope_crop.png'
    if not png.is_file():
        Image.open(tif).convert('RGB').save(png)          # PIL/libtiff decodes the JPEG tiles (no imagecodecs on QZ)
    sid = f'Visium__10x-CRC__{s}'
    rec = dict(config=dict(positions=str(d / 'tissue_positions.csv'), scalefactors=str(d / 'scalefactors_json.json'),
                           image=str(png), image_scale_key=None),
               source='10x Genomics Visium v2 microscope H&E (same section as GEO GSE280313), cropped 0.5 um/px',
               crop=crop, png_sha256=sha(png))
    (T / 'image_records' / f'{sid}.json').write_text(json.dumps(rec, indent=1)); done.append(sid)
for g in ('GSM7054270', 'GSM7054271', 'GSM7054272', 'GSM7054273'):
    d = H / 'GSE225690' / g / 'spatial'
    if not (d / 'tissue_hires_image.png').is_file():
        print('missing', d); continue
    sid = f'Visium__GSE225690__{g}'
    rec = dict(config=dict(positions=str(d / 'tissue_positions_list.csv'), scalefactors=str(d / 'scalefactors_json.json'),
                           image=str(d / 'tissue_hires_image.png'), image_scale_key='tissue_hires_scalef'),
               source='GEO GSE225690 per-sample zip, Space Ranger outs/spatial hires H&E',
               source_json=json.loads((d.parent / 'source.json').read_text()))
    (T / 'image_records' / f'{sid}.json').write_text(json.dumps(rec, indent=1)); done.append(sid)
print('RECORDS', len(done), done)
