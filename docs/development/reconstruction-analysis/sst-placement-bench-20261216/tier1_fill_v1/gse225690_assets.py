"""GSE225690 (4 Visium slices): the GEO per-sample zips carry Space Ranger outs/spatial (hires H&E, positions,
scalefactors). Download each zip, keep only spatial/, record sha256 (2026-12-18)."""
import hashlib, io, json, urllib.request, zipfile
from pathlib import Path
R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
D = R / 'raw_data_he_20261218/GSE225690'
D.mkdir(parents=True, exist_ok=True)
S = [('GSM7054270', '01_034_C1d1'), ('GSM7054271', '01_034_C3d1'), ('GSM7054272', '01_039_C1d1'), ('GSM7054273', '01_039_C3d1')]
for g, n in S:
    out = D / g
    if (out / 'source.json').is_file():
        print('have', g); continue
    url = f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7054nnn/{g}/suppl/{g}_{n}.zip'
    data = urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'Wget/1.21'}), timeout=600).read()
    z = zipfile.ZipFile(io.BytesIO(data))
    files = {}
    for i in z.infolist():
        if '/outs/spatial/' in i.filename and not i.filename.endswith('/') and '__MACOSX' not in i.filename:
            b = z.read(i); name = i.filename.split('/outs/spatial/')[1]
            (out / 'spatial').mkdir(parents=True, exist_ok=True); (out / 'spatial' / name).write_bytes(b)
            files[name] = hashlib.sha256(b).hexdigest()
    (out / 'source.json').write_text(json.dumps(dict(url=url, zip_bytes=len(data), zip_sha256=hashlib.sha256(data).hexdigest(),
                                                     spatial_files=files), indent=1))
    print(g, len(data), sorted(files))
