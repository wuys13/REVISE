"""Prepare the tier-1 candidate slices for REVISE batch reconstruction.

Sub-commands
  plan    local   candidate_set.csv -> tier1_manifest.json (one entry per tier-1 slice: ids, route, config profile)
  scan    qz      read-only facts per slice and per reference that decide whether a run can start (writes one json)
  refs    qz      reference copies: blank broad labels removed, fine labels completed by Leiden where missing
  stage   qz      three batch projects (iST / hST / sST): sample folders, spatial.h5ad links, batch.yaml files
  randpos qz      seeded random in-spot positions for the virtual cells of finished sST runs (sidecar table)

Nothing here modifies an input file. Everything written on qz goes under the work folder given by --work.
Routes follow revise/batch/runner.py: iST -> sc-SVC cluster route with ist_mapping within_cluster,
hST -> sp-SVC, sST -> sc-SVC sr.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

EMPTY = {'', 'nan', 'None', 'none', 'NA', 'Unknown', 'unknown', 'Unassigned', 'UND', 'Undefined'}
LABEL_BROAD, LABEL_FINE = 'revise_broad', 'revise_fine'          # column names in prepared reference copies
FINE_MIN_FILL, FINE_MIN_CELLS, LEIDEN_RESOLUTIONS = 0.9, 40, (0.5, 0.8, 1.2, 2.0)
SPOT_DIAMETER_UM, VISIUM_PITCH_UM, HD_BIN_UM = 55.0, 100.0, 8.0
PAPER_SOURCE = '论文CRC队列'

# ---------------------------------------------------------------- config profiles (batch.yaml fragments)
# within_cluster solves one OT problem per spatial cluster; the engine refuses a cost matrix above max_cost_entries
# (default 2,000,000, i.e. 16 MB). Tier-1 slices have clusters far beyond that, so the guard is raised to 1.6 GB per cluster.
IST_OT = {'max_cost_entries': 200_000_000}
PROFILES = {
    # repo batch.yaml: the standard iST configuration of the paper CRC cohort
    'ist_crc': dict(
        modality='iST', algorithm={'ot_method': 'tacco'},
        preprocessing={'spatial': {'min_transcript_counts': 60, 'min_cell_counts': 100},
                       'reference': {'min_transcript_counts': None, 'min_cell_counts': 100}},
        local_refinement={'include_cell_types': None, 'exclude_cell_types': ['Tumor', 'Intestinal Epithelial'],
                          'mapping': 'within_cluster', 'alpha': 0.2, 'resolutions': [0.6, 0.7, 0.8]},
        output={'ist_mapping': 'within_cluster', 'ist_ot': IST_OT}),
    # same, without the CRC-specific exclusion and without the transcript-count filter (column absent / small panels)
    'ist': dict(
        modality='iST', algorithm={'ot_method': 'tacco'},
        preprocessing={'spatial': {'min_transcript_counts': None, 'min_cell_counts': 100},
                       'reference': {'min_transcript_counts': None, 'min_cell_counts': 100}},
        local_refinement={'include_cell_types': None, 'exclude_cell_types': None,
                          'mapping': 'within_cluster', 'alpha': 0.2, 'resolutions': [0.6, 0.7, 0.8]},
        output={'ist_mapping': 'within_cluster', 'ist_ot': IST_OT}),
    # revise/application/templates/VisiumHD.yaml
    'hst': dict(
        modality='hST', algorithm={'ot_method': 'pot'},
        preprocessing={'spatial': {'min_transcript_counts': None, 'min_counts': 20, 'min_cell_counts': 30},
                       'reference': {'min_transcript_counts': None, 'min_genes': 20, 'min_cell_counts': 50}},
        local_refinement={'strength': 0.2}),
    # gallery cases keep their solver, QC and strength (reproduce/case/{tacco,stereo_seq}/configs); the graph block of
    # those files is not accepted by the sp-SVC route at a3449ba and is left to the engine default
    'hst_gallery_s0': dict(
        modality='hST', algorithm={'ot_method': 'tacco'},
        preprocessing={'spatial': {'min_transcript_counts': None, 'min_counts': 50, 'min_cell_counts': 1},
                       'reference': {'min_transcript_counts': None, 'min_genes': None, 'min_cell_counts': 1}},
        local_refinement={'strength': 0.0}),
    'hst_gallery_s02': dict(
        modality='hST', algorithm={'ot_method': 'tacco'},
        preprocessing={'spatial': {'min_transcript_counts': None, 'min_counts': 50, 'min_cell_counts': 1},
                       'reference': {'min_transcript_counts': None, 'min_genes': None, 'min_cell_counts': 1}},
        local_refinement={'strength': 0.2}),
    # configs/application/Visium.yaml (no pm_on_cell prior)
    'sst': dict(
        modality='sST', algorithm={'ot_method': 'tacco', 'sr_cell_count_method': 'cyto_linear_v1'},
        preprocessing={'spatial': {'min_transcript_counts': None, 'min_counts': 20, 'min_cell_counts': 20},
                       'reference': {'min_transcript_counts': None, 'min_genes': 20, 'min_cell_counts': 20}},
        local_refinement={'strength': 0.0, 'graph': {'method': 'pca', 'alpha': 0.2, 'n_neighbors': 10,
                                                      'exp_neighbors': 10, 'spatial_neighbors': 10}}),
}
GALLERY_HST = {'Slide-seq mouse colon': 'hst_gallery_s0', 'Slide-seq mouse olfactory bulb': 'hst_gallery_s02',
               'Stereo-seq zebrafish 5 hpf (ZESTA)': 'hst_gallery_s0'}
PILOT = {'MERFISH__MERFISH-Allen-VISp__MERFISH', 'Xenium__10x-CRC__P2CRC', 'Slide-seqV2__HTAPP__HTAPP-364-SMP-1321',
         'Visium-HD__10x-CRC__P1CRC', 'Visium__Visium-mouse-brain__ST-mouse-brain', 'Visium__10x-CRC__P2CRC'}   # one small, one large per mode


def safe(text: str) -> str:
    return re.sub(r'[^A-Za-z0-9.-]+', '-', str(text)).strip('-')


# ---------------------------------------------------------------- plan (local)
def plan(candidate_csv: Path, out: Path) -> None:
    import pandas as pd

    table = pd.read_csv(candidate_csv, low_memory=False)
    tier1 = table[table.tier == '第一梯队'].reset_index(drop=True)
    entries, seen = [], set()
    for i, r in tier1.iterrows():
        mode = r['mode']
        dataset_ascii = safe(re.split(r'[（(]', str(r['dataset']))[0].encode('ascii', 'ignore').decode()) or safe(r['source'].encode('ascii', 'ignore').decode()) or 'set'
        sample_id = f"{safe(r['platform'])}__{dataset_ascii}__{safe(str(r['sample']).encode('ascii', 'ignore').decode())}"
        assert sample_id not in seen, sample_id
        seen.add(sample_id)
        if mode == 'iST':
            profile = 'ist_crc' if r['source'] == PAPER_SOURCE else 'ist'
        elif mode == 'hST':
            profile = GALLERY_HST.get(r['dataset'], 'hst')
        else:
            profile = 'sst'
        entries.append(dict(
            sample_id=sample_id, modality=mode, profile=profile, platform=r['platform'], source=r['source'], dataset=r['dataset'],
            sample=str(r['sample']), species=r['species'], st_path=r['st_path'], ref_path=r['ref_path'],
            broad=str(r['broad']), fine='' if str(r['subtype']) in ('nan', 'None', '') else str(r['subtype']),
            pairing=r['pairing'], n_obs=int(r['n_obs']), n_genes=int(r['n_genes']),
            pilot=sample_id in PILOT))
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(entries, ensure_ascii=False, indent=1))
    print(pd.DataFrame(entries).groupby(['modality', 'profile']).size().to_string())
    print('pilot:', [e['sample_id'] for e in entries if e['pilot']])
    print('references:', len({e['ref_path'] for e in entries}))


# ---------------------------------------------------------------- scan (qz; h5py, numpy, scipy)
def scan(manifest: Path, out: Path) -> None:
    import os
    import h5py
    import numpy as np
    from scipy.spatial import cKDTree

    entries = json.loads(Path(manifest).read_text())
    result = json.loads(Path(out).read_text()) if Path(out).exists() else {'st': {}, 'ref': {}}

    def text(a):
        return [x.decode() if isinstance(x, bytes) else str(x) for x in a]

    def index(g):
        key = g.attrs.get('_index', '_index')
        return np.array(text(g[key.decode() if isinstance(key, bytes) else key][:]), dtype=object)

    def column(obs, name):
        g = obs[name]
        if isinstance(g, h5py.Group):
            cats = np.array(text(g['categories'][:]) + [''], dtype=object)
            codes = g['codes'][:]
            return cats[np.where(codes < 0, len(cats) - 1, codes)]
        return np.array(text(g[:]), dtype=object)

    def filled(v):
        return np.array([str(x).strip() not in EMPTY for x in v])

    def matrix_facts(X, n_obs):
        """Shape, value checks on a sample of entries, per-observation totals when cheap."""
        if isinstance(X, h5py.Group):
            data = X['data'][:2_000_000]
            shape = [int(v) for v in X.attrs['shape']]
            enc = X.attrs.get('encoding-type', 'csr_matrix')
            enc = enc.decode() if isinstance(enc, bytes) else enc
        else:
            data, shape, enc = np.asarray(X[:200]).ravel(), list(X.shape), 'dense'
        return dict(shape=shape, encoding=enc, integer=bool(np.all(np.mod(data, 1) == 0)), finite=bool(np.isfinite(data).all()),
                    nonnegative=bool((data >= 0).all()), max_sample=float(data.max()) if len(data) else 0.0)

    def cyto_linear_cells(f, n_obs):
        """Virtual cells per spot exactly as revise/utils/spot_sr_input.py::_build_mapping_from_cyto_linear_v1."""
        X = f['X']
        if isinstance(X, h5py.Group):
            enc = X.attrs.get('encoding-type', 'csr_matrix')
            enc = enc.decode() if isinstance(enc, bytes) else enc
            data, indptr = X['data'][:].astype(np.float64), X['indptr'][:]
            rows = np.repeat(np.arange(n_obs), np.diff(indptr)) if enc.startswith('csr') else X['indices'][:]
            totals = np.bincount(rows, weights=data, minlength=n_obs)
            with np.errstate(divide='ignore', invalid='ignore'):
                term = np.log2(1.0 + 1e6 * data / totals[rows])
            score = np.bincount(rows, weights=np.where(np.isfinite(term), term, 0.0), minlength=n_obs)
        else:
            M = np.asarray(X[:], dtype=np.float64)
            totals = M.sum(1)
            prop = np.divide(M, totals[:, None], out=np.zeros_like(M), where=totals[:, None] != 0)
            score = np.log2(1.0 + 1e6 * prop).sum(1)
        return np.maximum(1, np.rint(-13.2645109457 + 0.000681111936 * score)).astype(np.int64)

    ref_genes = {}
    for path in sorted({e['ref_path'] for e in entries}):
        if path in result['ref'] and 'error' not in result['ref'][path]:
            continue
        users = [e for e in entries if e['ref_path'] == path]
        broad, fine = users[0]['broad'], users[0]['fine']
        try:
            with h5py.File(path, 'r') as f:
                obs = f['obs']
                genes = index(f['var'])
                r = dict(exists=True, size=os.path.getsize(path), obs_columns=sorted(k for k in obs.keys() if not k.startswith('_')),
                         **matrix_facts(f['X'], None), genes_head=genes[:5].tolist(), broad=broad, fine=fine, has_raw='raw' in f)
                b = column(obs, broad)
                ok = filled(b)
                r.update(n_cells=int(len(b)), broad_blank=int((~ok).sum()), broad_types=int(len(set(b[ok]))))
                fine_values = column(obs, fine) if fine and fine in obs else None
                per_type = {}
                for t in sorted(set(b[ok])):
                    m = b == t
                    rec = dict(cells=int(m.sum()))
                    if fine_values is not None:
                        fv = fine_values[m]
                        fok = filled(fv)
                        rec.update(fine_filled=round(float(fok.mean()), 4), fine_types=int(len(set(fv[fok]))))
                    per_type[t] = rec
                r['per_type'] = per_type
        except Exception as error:      # the scan reports and continues; the table shows what could not be read
            r = dict(exists=os.path.exists(path), error=repr(error)[:300])
        result['ref'][path] = r
        print('ref', path.split('/')[-1], json.dumps(r, ensure_ascii=False)[:300], flush=True)
        Path(out).write_text(json.dumps(result, ensure_ascii=False))

    def genes_of(path):
        if path not in ref_genes:
            with h5py.File(path, 'r') as f:
                ref_genes[path] = set(index(f['var']).tolist())
        return ref_genes[path]

    for e in entries:
        if e['sample_id'] in result['st'] and 'error' not in result['st'][e['sample_id']]:
            continue
        try:
            with h5py.File(e['st_path'], 'r') as f:
                obs, var = f['obs'], f['var']
                names, genes = index(obs), index(var)
                n = len(names)
                r = dict(exists=True, size=os.path.getsize(e['st_path']), n_obs=n, n_vars=len(genes),
                         obs_columns=sorted(k for k in obs.keys() if not k.startswith('_'))[:60],
                         var_columns=sorted(k for k in var.keys() if not k.startswith('_')),
                         has_transcript_counts='transcript_counts' in obs, names_unique=bool(len(set(names.tolist())) == n),
                         genes_unique=bool(len(set(genes.tolist())) == len(genes)), genes_head=genes[:5].tolist(),
                         ensembl_fraction=round(float(np.mean([bool(re.match(r'ENS[A-Z]*G\d{6,}', g)) for g in genes[:2000]])), 3),
                         **matrix_facts(f['X'], n), obsm=sorted(f['obsm'].keys()) if 'obsm' in f else [], uns=sorted(f['uns'].keys())[:20] if 'uns' in f else [])
                if r['ensembl_fraction'] > 0.5:
                    for c in r['var_columns']:       # a symbol column to convert with, if the file carries one
                        vals = column(var, c)[:2000]
                        if np.mean([bool(re.match(r'ENS[A-Z]*G\d{6,}', str(v))) for v in vals]) < 0.1 and len(set(vals.tolist())) > 1000:
                            r['symbol_column'] = c
                            genes = column(var, c)
                            break
                xy = np.asarray(f['obsm']['spatial'][:], dtype=float)[:, :2]
                r['xy_finite'] = bool(np.isfinite(xy).all())
                pick = xy if n <= 60000 else xy[np.random.default_rng(0).choice(n, 60000, replace=False)]
                d = cKDTree(xy).query(pick, k=2)[0][:, 1]
                r.update(nn_median=float(np.median(d)), nn_zero_fraction=round(float((d == 0).mean()), 4),
                         xy_min=xy.min(0).tolist(), xy_max=xy.max(0).tolist())
                r['shared_genes'] = int(len(set(genes.tolist()) & genes_of(e['ref_path'])))
                if e['modality'] == 'sST':
                    cells = cyto_linear_cells(f, n)
                    r.update(virtual_cells=int(cells.sum()), cells_per_spot_median=float(np.median(cells)),
                             cells_per_spot_max=int(cells.max()), spots_with_one_cell=round(float((cells == 1).mean()), 4))
        except Exception as error:
            r = dict(exists=os.path.exists(e['st_path']), error=repr(error)[:300])
        result['st'][e['sample_id']] = r
        print('st', e['sample_id'], json.dumps(r, ensure_ascii=False)[:260], flush=True)
        Path(out).write_text(json.dumps(result, ensure_ascii=False))
    print('scan done', len(result['st']), len(result['ref']))


# ---------------------------------------------------------------- refs (qz; anndata, scanpy)
def reference_key(path: str) -> str:
    import hashlib
    return f"{safe(Path(path).stem)}__{hashlib.sha256(path.encode()).hexdigest()[:8]}"


def fine_decision(rec: dict) -> str:
    """How one broad type gets its fine labels: the authors' labels, Leiden clusters, or none (too few cells)."""
    if rec.get('fine_filled', 0) >= FINE_MIN_FILL and rec.get('fine_types', 0) >= 2:
        return 'author'
    return 'leiden' if rec['cells'] >= FINE_MIN_CELLS else 'single'


def reference_plan(entries: list, scan_result: dict) -> dict:
    """Per reference: whether a prepared copy is needed and which label columns each modality will use."""
    plans = {}
    for path in sorted({e['ref_path'] for e in entries}):
        users = [e for e in entries if e['ref_path'] == path]
        facts = scan_result['ref'][path]
        needs_fine = any(u['modality'] == 'iST' for u in users)
        decisions = {t: fine_decision(rec) for t, rec in facts['per_type'].items()} if needs_fine else {}
        fine_blank = needs_fine and any(d == 'author' and facts['per_type'][t]['fine_filled'] < 1 for t, d in decisions.items())
        copy = facts['broad_blank'] > 0 or any(d != 'author' for d in decisions.values()) or fine_blank
        plans[path] = dict(copy=bool(copy), key=reference_key(path), needs_fine=needs_fine, decisions=decisions,
                           broad=LABEL_BROAD if copy else facts['broad'], fine=(LABEL_FINE if copy else facts['fine']) if needs_fine else '',
                           modalities=sorted({u['modality'] for u in users}), users=len(users))
    return plans


def refs(manifest: Path, scan_path: Path, work: Path) -> None:
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scanpy as sc

    entries = json.loads(Path(manifest).read_text())
    plans = reference_plan(entries, json.loads(Path(scan_path).read_text()))
    out_dir = Path(work) / 'refs'
    out_dir.mkdir(parents=True, exist_ok=True)
    report_path = out_dir / 'reference_labels.json'
    report = json.loads(report_path.read_text()) if report_path.exists() else {}

    def leiden_labels(sub, name):
        """Leiden clusters of one broad type on its own cells; at least two clusters when the ladder allows."""
        work_ad = ad.AnnData(sub.X.copy(), obs=pd.DataFrame(index=sub.obs_names), var=pd.DataFrame(index=sub.var_names))
        sample = work_ad.X[:2000]
        sample = sample.data if hasattr(sample, 'data') and not isinstance(sample, np.ndarray) else np.asarray(sample)
        if len(sample) and np.all(np.mod(sample, 1) == 0):
            sc.pp.normalize_total(work_ad, target_sum=1e4)
            sc.pp.log1p(work_ad)
        elif len(sample) and sample.max() > 50:
            sc.pp.log1p(work_ad)
        if work_ad.n_vars > 2000:
            sc.pp.highly_variable_genes(work_ad, n_top_genes=2000, flavor='seurat')
            work_ad = work_ad[:, work_ad.var.highly_variable].copy()
        n_comps = int(min(30, work_ad.n_vars - 1, work_ad.n_obs - 1))
        sc.pp.pca(work_ad, n_comps=n_comps, random_state=0)
        sc.pp.neighbors(work_ad, n_neighbors=min(15, work_ad.n_obs - 1), random_state=0)
        for resolution in LEIDEN_RESOLUTIONS:
            sc.tl.leiden(work_ad, resolution=resolution, random_state=0, flavor='igraph', n_iterations=2, directed=False, key_added='c')
            if work_ad.obs['c'].nunique() >= 2:
                break
        return (name + '__leiden_' + work_ad.obs['c'].astype(str)).to_numpy(), float(resolution), int(work_ad.obs['c'].nunique())

    for path, plan in plans.items():
        target = out_dir / f"{plan['key']}.h5ad"
        if not plan['copy']:
            report[path] = dict(copy=False, **{k: plan[k] for k in ('broad', 'fine', 'modalities', 'users')})
            continue
        if target.exists() and report.get(path, {}).get('done'):
            continue
        adata = ad.read_h5ad(path)
        broad_col = next(e['broad'] for e in entries if e['ref_path'] == path)
        fine_col = next(e['fine'] for e in entries if e['ref_path'] == path)
        broad = adata.obs[broad_col].astype(object).where(adata.obs[broad_col].notna(), '').astype(str).str.strip()
        keep = ~broad.isin(EMPTY)
        adata = adata[keep.to_numpy()].copy()
        adata.obs[LABEL_BROAD] = broad[keep].to_numpy()
        types = {}
        if plan['needs_fine']:
            author = (adata.obs[fine_col].astype(object).where(adata.obs[fine_col].notna(), '').astype(str).str.strip()
                      if fine_col and fine_col in adata.obs else pd.Series('', index=adata.obs_names))
            fine = pd.Series('', index=adata.obs_names, dtype=object)
            drop = pd.Series(False, index=adata.obs_names)
            for t, decision in plan['decisions'].items():
                m = (adata.obs[LABEL_BROAD] == t).to_numpy()
                rec = dict(cells=int(m.sum()), source=decision)
                if decision == 'author':
                    blank = author[m].isin(EMPTY)
                    fine[m] = author[m].to_numpy()
                    drop[m] = blank.to_numpy()                      # unlabelled cells of an author-labelled type leave the copy
                    rec.update(subtypes=int(author[m][~blank].nunique()), dropped_unlabelled=int(blank.sum()))
                elif decision == 'leiden':
                    labels, resolution, k = leiden_labels(adata[m], str(t))
                    fine[m] = labels
                    rec.update(subtypes=k, resolution=resolution)
                    if k < 2:
                        rec['source'] = 'leiden_single'
                else:
                    fine[m] = str(t)
                    rec.update(subtypes=1)
                types[t] = rec
            adata.obs[LABEL_FINE] = fine.to_numpy()
            adata = adata[~drop.to_numpy()].copy()
        for col in (LABEL_BROAD, LABEL_FINE):
            if col in adata.obs:
                adata.obs[col] = adata.obs[col].astype(str).astype('category')
        adata.uns['tier1_reference_preparation'] = json.dumps(dict(source=path, removed_blank_broad=int((~keep).sum()), types=types), ensure_ascii=False)
        tmp = target.with_suffix('.tmp.h5ad')
        adata.write_h5ad(tmp)
        tmp.replace(target)
        report[path] = dict(copy=True, done=True, path=str(target), cells_in=int(len(keep)), cells_out=int(adata.n_obs),
                            removed_blank_broad=int((~keep).sum()), types=types,
                            **{k: plan[k] for k in ('broad', 'fine', 'modalities', 'users')})
        report_path.write_text(json.dumps(report, ensure_ascii=False, indent=1))
        print('ref copy', target.name, adata.shape, {k: v['source'] for k, v in types.items()}, flush=True)
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=1))
    print('refs done', sum(1 for v in report.values() if v['copy']), 'copies of', len(report))


# ---------------------------------------------------------------- stage (qz; anndata only for the Ensembl conversion)
KNOWN_UM = {'Xenium__10x-FFPE__Rep1', 'Xenium__10x-FFPE__Rep2'}          # prepared from 10x cells.csv centroids (µm)
PAPER_XENIUM_UM_PER_PIXEL = 0.2125                                        # repo batch.yaml


def coordinates_of(entry: dict, facts: dict) -> tuple[dict, bool]:
    """sample.yaml coordinate metadata; REVISE records it and does not use it. Returns (block, scale_known)."""
    if entry['platform'] == 'Visium':
        return {'unit': 'pixel', 'microns_per_coordinate': round(VISIUM_PITCH_UM / facts['nn_median'], 6)}, True
    if entry['platform'] == 'Visium HD':
        return {'unit': 'pixel', 'microns_per_coordinate': round(HD_BIN_UM / facts['nn_median'], 6)}, True
    if entry['sample_id'] == 'Xenium__10x-CRC__P2CRC':
        # repo batch.yaml value; holds for P2CRC (neighbour spacing 21.8 units = 4.6 µm). P1CRC and P5CRC have a spacing of
        # 6.3 units, i.e. they are not in the same pixel units, so their scale is left unknown rather than guessed.
        return {'unit': 'pixel', 'microns_per_coordinate': PAPER_XENIUM_UM_PER_PIXEL}, True
    if entry['sample_id'] in KNOWN_UM:
        return {'unit': 'um'}, True
    return {'unit': 'pixel'}, False


def stage(manifest: Path, scan_path: Path, work: Path) -> None:
    import os

    work = Path(work)
    entries = json.loads(Path(manifest).read_text())
    scan_result = json.loads(Path(scan_path).read_text())
    labels = json.loads((work / 'refs' / 'reference_labels.json').read_text())
    staged = []
    for e in entries:
        facts, ref = scan_result['st'][e['sample_id']], labels[e['ref_path']]
        project = work / 'batch' / e['modality'] / e['sample_id']
        sample_dir = project / 'ST' / e['sample_id']
        sample_dir.mkdir(parents=True, exist_ok=True)
        link = sample_dir / 'spatial.h5ad'
        st_source = e['st_path']
        if facts.get('ensembl_fraction', 0) > 0.5:                    # gene ids -> symbols in a converted copy
            import anndata as ad
            if not link.exists():
                adata = ad.read_h5ad(e['st_path'])
                column = facts.get('symbol_column')
                if not column:
                    raise ValueError(f"{e['sample_id']}: Ensembl gene ids and no symbol column in var")
                adata.var['source_gene_id'] = adata.var_names.astype(str)
                adata.var_names = adata.var[column].astype(str).to_numpy()
                adata = adata[:, ~adata.var_names.duplicated()].copy()
                adata.write_h5ad(link)
            st_source = f'converted copy of {e["st_path"]} (var_names from var[{facts.get("symbol_column")!r}], first of duplicated symbols kept)'
        elif not link.exists():
            os.symlink(e['st_path'], link)
        profile = json.loads(json.dumps(PROFILES[e['profile']]))
        coordinates, scale_known = coordinates_of(e, facts)
        document = dict(schema_version=2, input_root='ST', output_root=str(work / 'outputs' / e['modality'] / e['sample_id']),
                        modality=profile.pop('modality'), coordinates=coordinates,
                        inputs={'reference': {'path': ref['path'] if ref['copy'] else e['ref_path']}},
                        global_anchoring={'broad_column': ref['broad']}, execution={'seed': 42}, analysis={}, **profile)
        if e['modality'] == 'iST':
            document['local_refinement']['subtype_column'] = ref['fine']
            if profile['local_refinement'].get('exclude_cell_types'):
                # The exclusion is applied to the spatial cells only when they carry the broad column themselves
                # (revise/application/preprocess.py prepare_sc_svc_pair). The paper CRC Xenium files do, under the original
                # name, so the original column is used; with a renamed column the excluded types would stay in the ST and be
                # forced onto other types by Global Anchoring.
                document['global_anchoring']['broad_column'] = e['broad']
            if e['profile'] == 'ist_crc' and not facts.get('has_transcript_counts'):
                document['preprocessing']['spatial']['min_transcript_counts'] = None
        (project / 'batch.yaml').write_text(json.dumps(document, ensure_ascii=False, indent=1))    # JSON is valid YAML
        staged.append(dict(sample_id=e['sample_id'], modality=e['modality'], project=str(project), config=str(project / 'batch.yaml'),
                           output=str(work / 'outputs' / e['modality'] / e['sample_id'] / e['sample_id']), st_source=st_source,
                           reference=document['inputs']['reference']['path'], broad=ref['broad'], fine=ref['fine'],
                           coordinates=coordinates, scale_known=scale_known, pilot=e['pilot']))
    (work / 'prep' / 'staged.json').write_text(json.dumps(staged, ensure_ascii=False, indent=1))
    print('staged', len(staged))


# ---------------------------------------------------------------- randpos (qz; h5py, numpy)
def randpos(work: Path, seed: int = 42) -> None:
    """Uniform random position inside the parent spot (55 µm disc) for every virtual cell of finished sST runs."""
    import h5py
    import numpy as np

    work = Path(work)
    staged = [s for s in json.loads((work / 'prep' / 'staged.json').read_text()) if s['modality'] == 'sST']
    for s in staged:
        svc, out = Path(s['output']) / 'SVC.h5ad', Path(s['output']) / 'cell_positions_random.csv'
        if not svc.exists() or out.exists():
            continue
        with h5py.File(svc, 'r') as f:
            obs = f['obs']
            key = obs.attrs.get('_index', '_index')
            names = [x.decode() if isinstance(x, bytes) else str(x) for x in obs[key.decode() if isinstance(key, bytes) else key][:]]
            xy = np.asarray(f['obsm']['spatial'][:], dtype=float)[:, :2]
        radius = 0.5 * SPOT_DIAMETER_UM / s['coordinates']['microns_per_coordinate']
        rng = np.random.default_rng(seed)
        r, theta = radius * np.sqrt(rng.random(len(names))), 2 * np.pi * rng.random(len(names))
        pos = xy + np.c_[r * np.cos(theta), r * np.sin(theta)]
        with open(out, 'w') as handle:
            handle.write(f'# random in-spot positions, seed={seed}, radius={radius:.6g} coordinate units (55 um spot); not real cell locations\n')
            handle.write('cell_id,x,y,spot_x,spot_y\n')
            for n, p, c in zip(names, pos, xy):
                handle.write(f'{n},{p[0]:.4f},{p[1]:.4f},{c[0]:.4f},{c[1]:.4f}\n')
        print('randpos', s['sample_id'], len(names), flush=True)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('plan')
    p.add_argument('--candidates', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    s = sub.add_parser('scan')
    s.add_argument('--manifest', type=Path, required=True)
    s.add_argument('--out', type=Path, required=True)
    for name in ('refs', 'stage'):
        x = sub.add_parser(name)
        x.add_argument('--manifest', type=Path, required=True)
        x.add_argument('--scan', type=Path, required=True)
        x.add_argument('--work', type=Path, required=True)
    x = sub.add_parser('randpos')
    x.add_argument('--work', type=Path, required=True)
    args = ap.parse_args()
    if args.cmd == 'plan':
        plan(args.candidates, args.out)
    elif args.cmd == 'scan':
        scan(args.manifest, args.out)
    elif args.cmd == 'refs':
        refs(args.manifest, args.scan, args.work)
    elif args.cmd == 'stage':
        stage(args.manifest, args.scan, args.work)
    else:
        randpos(args.work)


if __name__ == '__main__':
    main()
