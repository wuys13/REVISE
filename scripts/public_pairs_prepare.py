"""Turn downloaded public ST/SC pairs into one ST h5ad and one reference h5ad per pair (runs on qz).

Every prepared object carries raw integer counts in X, gene symbols as var_names, ST coordinates in obsm['spatial'],
and the reference labels in obs['Level1'] (broad) and, when the source has them, obs['Level2'] (fine).
Files are never overwritten. Each dataset writes prepared/registry.json; `all` merges them into public_pairs_registry.json,
which scripts/st_candidate_set.py reads (--registry).

Usage: python public_pairs_prepare.py <dataset> [<dataset> ...] | all
"""
from __future__ import annotations

import json
import os
import sys
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

QZ_ROOT = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/raw_data/Real_application/public_pairs')
ROOT = Path(os.environ.get('PUBLIC_PAIRS_ROOT', QZ_ROOT))      # set PUBLIC_PAIRS_ROOT to prepare a dataset on another machine
BANK = Path('/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/zz/0_REVISE_distribution_bundle/REVISE_st_data/'
            'ReviseSTAtlas_ST_Tumor_data/bank/05_h5ad')
REALPAIR_BRCA = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/realpair_singlecell_runtime_v1/data/RealPair-ST/BRCA_R1')
SOURCE = '公开配对数据'


def counts(matrix, name: str) -> sparse.csr_matrix:
    m = sparse.csr_matrix(matrix)
    if m.nnz and (not np.all(np.mod(m.data[:5_000_000], 1) == 0) or m.data.min() < 0):
        raise ValueError(f'{name}: X is not raw non-negative integer counts')
    return m.astype(np.float32)


def write(path: Path, adata: ad.AnnData) -> None:
    if path.exists():
        raise FileExistsError(f'{path} exists; not overwriting')
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.var_names_make_unique()
    adata.write_h5ad(path.with_suffix('.part'), compression='gzip')
    os.rename(path.with_suffix('.part'), path)
    print('wrote', path, adata.shape, flush=True)


def entry(dataset, sample, platform, technology, mode, route, species, tissue, st, ref, pairing, subtype='Level2', group='', note='', broad='Level1') -> dict:
    st, ref = (str(p).replace(str(ROOT), str(QZ_ROOT)) for p in (st, ref))      # the registry always records qz paths
    return dict(source=SOURCE, dataset=dataset, sample=sample, platform=platform, technology=technology, mode=mode, route=route,
                species=species, tissue=tissue, st_path=str(st), ref_id=Path(ref).stem, ref_path=str(ref), broad=broad,
                subtype=subtype, pairing=pairing, adjacent_group=group, gallery_cards='', note=note)


def finish(dataset: str, entries: list[dict]) -> None:
    out = ROOT / dataset / 'prepared' / 'registry.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(entries, ensure_ascii=False, indent=1))
    print(dataset, 'registry', len(entries), flush=True)


def cellxgene_counts(path: Path, keep: list[str]) -> ad.AnnData:
    """CELLxGENE object -> raw counts with gene symbols; keeps the listed obs columns that exist."""
    a = ad.read_h5ad(path)
    raw = a.raw.to_adata() if a.raw is not None else a
    names = raw.var['feature_name'].astype(str) if 'feature_name' in raw.var else pd.Series(raw.var_names, index=raw.var_names)
    var = pd.DataFrame({'gene_ids': raw.var_names.astype(str).values}, index=pd.Index(names.values, name=None))
    out = ad.AnnData(X=counts(raw.X, path.name), obs=a.obs[[c for c in keep if c in a.obs]].copy(), var=var)
    if 'spatial' in a.obsm:
        out.obsm['spatial'] = np.asarray(a.obsm['spatial'], dtype=float)[:, :2]
    return out


# ---------------------------------------------------------------- datasets
def htapp() -> None:
    ds, raw, prep = 'HTAPP_MBC_SlideSeqV2', ROOT / 'HTAPP_MBC_SlideSeqV2/raw', ROOT / 'HTAPP_MBC_SlideSeqV2/prepared'
    entries = []
    for st_path in sorted(raw.glob('*__slideseqv2.h5ad')):
        sample = st_path.name.split('__')[0]
        st = cellxgene_counts(st_path, ['cell_type', 'OT_cell_type', 'RCTD_cell_type', 'donor_id', 'tissue', 'disease'])
        ref = cellxgene_counts(raw / f'{sample}__scrna.h5ad', ['cell_type', 'labels_cl_unif', 'labels_cl_unif2_broad', 'labels_unif', 'compartments',
                                                               'donor_id', 'tissue', 'suspension_type', 'assay'])
        ref.obs['Level1'] = ref.obs['cell_type'].astype(str)
        ref.obs['Level2'] = ref.obs['labels_cl_unif'].astype(str)
        tissue = str(st.obs['tissue'].iloc[0])
        kind = '单细胞核' if str(ref.obs['suspension_type'].iloc[0]) == 'nucleus' else '单细胞'
        st_out, ref_out = prep / f'{sample}__slideseqv2.h5ad', prep / f'{sample}__reference.h5ad'
        write(st_out, st)
        write(ref_out, ref)
        entries.append(entry('HTAPP 转移性乳腺癌 (Klughammer 2024)', sample, 'Slide-seqV2', 'Slide-seqV2 (10 µm beads)', 'hST', 'sp-SVC', 'human',
                             f'转移性乳腺癌 / {tissue}', st_out, ref_out, '同病人', group=sample.split('-SMP')[0],
                             note=f'同一次活检的另一条组织芯；参考为{kind}测序'))
    finish(ds, entries)


SPATCH = {
    'COAD': ('Colorectal', '结直肠癌', {'xenium_5k': 'f605b2bd35c2109a', 'cosmx_6k': 'fabbf5044841c719', 'stereo_seq': 'd513cfbd6a35d705',
                                      'visium_hd_ff': '75aa394a40d48f23', 'visium_hd_ffpe': '5ca7f3e25ef28661'}),
    'HCC': ('Liver', '肝细胞癌', {'xenium_5k': '9f06d04ca67b8eb4', 'cosmx_6k': '324eac6cb94a8ef9', 'stereo_seq': 'f14e03f417cb98b4',
                                 'visium_hd_ff': 'a87099b9b893f856', 'visium_hd_ffpe': 'cfcd05779075e2e0'}),
    'OV': ('Ovary', '卵巢癌', {'xenium_5k': '6ba6dd10c58db0dd', 'cosmx_6k': 'df44a84bd408e625', 'stereo_seq': '1456510b8cf49cf5',
                              'visium_hd_ff': '12637d0060d95831', 'visium_hd_ffpe': 'c39f072d49fdb63d'}),
}
SPATCH_PLATFORM = {
    'xenium_5k': ('Xenium', 'Xenium Prime 5K (5001-gene panel, segmented cells)', 'iST', 'sc-SVC (cluster mode)'),
    'cosmx_6k': ('CosMx SMI', 'CosMx SMI 6K (6175-gene panel, segmented cells)', 'iST', 'sc-SVC (cluster mode)'),
    'stereo_seq': ('Stereo-seq', 'Stereo-seq v1.3 (segmented cells)', 'iST', 'sc-SVC (cluster mode)'),
    'visium_hd_ff': ('Visium HD', 'Visium HD fresh-frozen, 8 µm bins', 'hST', 'sp-SVC'),
    'visium_hd_ffpe': ('Visium HD', 'Visium HD probe panel (FFPE), 8 µm bins', 'hST', 'sp-SVC'),
}


def spatch() -> None:
    """Reference: the portal's paired scRNA-seq. ST: the files already in the collaborator's ST bank, used in place."""
    entries = []
    for cancer, (folder, tissue, keys) in SPATCH.items():
        a = ad.read_h5ad(ROOT / f'SPATCH/raw/SPATCH_{cancer}_scRNA__adata.h5ad')
        ref = ad.AnnData(X=counts(a.X, f'SPATCH {cancer} scRNA'), obs=a.obs[['major_annotation', 'minor_annotation']].copy(),
                         var=pd.DataFrame(index=a.var_names.astype(str)))
        ref.obs['Level1'] = ref.obs['major_annotation'].astype(str)
        minor = ref.obs['minor_annotation'].astype(object)
        ref.obs['Level2'] = minor.where(minor.notna(), '').astype(str)      # subtypes exist for part of the cells only; missing stays empty
        ref_out = ROOT / f'SPATCH/prepared/SPATCH_{cancer}__reference.h5ad'
        write(ref_out, ref)
        for key, sample_key in keys.items():
            platform, technology, mode, route = SPATCH_PLATFORM[key]
            st = BANK / folder / 'SPATCH' / sample_key / 'sample.h5ad'
            if not st.exists():
                raise FileNotFoundError(st)
            entries.append(entry('SPATCH (Ren 2025)', f'{cancer}_{key}', platform, technology, mode, route, 'human', tissue, st, ref_out,
                                 '同病人', group=f'SPATCH_{cancer}', note='ST 直接引用 wuyushuai ST 库里的文件；参考为同病人 scRNA-seq（10x 3′ v3.1）'))
    finish('SPATCH', entries)


def merscope_crc() -> None:
    ds = 'MERSCOPE_human_CRC_CytoSPACE'
    z = zipfile.ZipFile(ROOT / ds / 'raw/CytoSPACE_example_colon_cancer_merscope.zip')
    base = 'CytoSPACE_example_colon_cancer_merscope/HumanColonCancerPatient2_'

    def table(name):
        return pd.read_csv(z.open(base + name), sep='\t', index_col=0)

    expr, coords, st_types = table('ST_expressions_cytospace.tsv'), table('ST_coordinates_cytospace.tsv'), table('ST_celltypes_cytospace.tsv')
    st = ad.AnnData(X=counts(expr.T.values, 'MERSCOPE ST'), obs=pd.DataFrame(index=expr.columns.astype(str)), var=pd.DataFrame(index=expr.index.astype(str)))
    coords.index = coords.index.astype(str)
    st.obsm['spatial'] = coords.loc[st.obs_names].iloc[:, :2].to_numpy(dtype=float)
    st_types.index = st_types.index.astype(str)
    st.obs['cytospace_celltype'] = st_types.loc[st.obs_names].iloc[:, 0].astype(str).values
    sc_expr, sc_types = table('scRNA_expressions_cytospace.tsv'), table('scRNA_annotations_cytospace.tsv')
    ref = ad.AnnData(X=counts(sc_expr.T.values, 'MERSCOPE ref'), obs=pd.DataFrame(index=sc_expr.columns.astype(str)), var=pd.DataFrame(index=sc_expr.index.astype(str)))
    sc_types.index = sc_types.index.astype(str)
    ref.obs['Level1'] = sc_types.loc[ref.obs_names].iloc[:, 0].astype(str).values
    st_out, ref_out = ROOT / ds / 'prepared/HumanColonCancerPatient2__merscope.h5ad', ROOT / ds / 'prepared/HumanColonCancerPatient2__reference.h5ad'
    write(st_out, st)
    write(ref_out, ref)
    finish(ds, [entry('Vizgen MERSCOPE CRC (CytoSPACE 教程)', 'HumanColonCancerPatient2', 'MERSCOPE', 'MERSCOPE (500-gene panel, segmented cells)', 'iST',
                      'sc-SVC (cluster mode)', 'human', '结直肠癌', st_out, ref_out, '教程配套参考', subtype='',
                      note='参考不是同病人，且已裁到 MERSCOPE 面板基因，只有粗标签')])


def cerebellum() -> None:
    ds, raw = 'SlideSeqV2_mouse_cerebellum_SpatialScope', ROOT / 'SlideSeqV2_mouse_cerebellum_SpatialScope/raw'
    a = ad.read_h5ad(raw / 'slideseq-cerebellum.h5ad')
    src = a.raw.to_adata() if a.raw is not None else a
    st = ad.AnnData(X=counts(src.X, 'cerebellum ST'), obs=a.obs[['nUMI']].copy() if 'nUMI' in a.obs else pd.DataFrame(index=a.obs_names),
                    var=pd.DataFrame(index=(src.var['gene'] if 'gene' in src.var else a.var_names).astype(str).values))      # raw.var is indexed 0..n
    st.obsm['spatial'] = a.obs[['x', 'y']].to_numpy(dtype=float)
    b = ad.read_h5ad(raw / 'Ref_snRNA_cerebellum_qc.h5ad')
    rsrc = b.raw.to_adata()
    ref = ad.AnnData(X=counts(rsrc.X, 'cerebellum ref'), obs=b.obs[['cell_type', 'liger_ident', 'liger_ident_coarse', 'regions']].copy(),
                     var=pd.DataFrame(index=rsrc.var_names.astype(str)))
    ref.obs['Level1'] = ref.obs['cell_type'].astype(str)
    ref.obs['Level2'] = ref.obs['liger_ident'].astype(str)
    st_out, ref_out = ROOT / ds / 'prepared/slideseq_cerebellum.h5ad', ROOT / ds / 'prepared/cerebellum_snRNA__reference.h5ad'
    write(st_out, st)
    write(ref_out, ref)
    finish(ds, [entry('Slide-seqV2 小鼠小脑 (SpatialScope / RCTD 教程)', 'cerebellum', 'Slide-seqV2', 'Slide-seqV2 (10 µm beads)', 'hST', 'sp-SVC',
                      'mouse', '小鼠小脑', st_out, ref_out, '教程配套参考', note='参考为小脑 snRNA 图谱，不是同一只动物')])


def janesick() -> None:
    """Xenium Rep1 / Rep2 from the 10x per-file outputs; reference = FLEX scFFPE of the same block (already built for RealPair BRCA_R1)."""
    import gzip
    import h5py
    ds, raw, prep = 'Janesick_BRCA_Xenium', ROOT / 'Janesick_BRCA_Xenium/raw', ROOT / 'Janesick_BRCA_Xenium/prepared'
    src = ad.read_h5ad(REALPAIR_BRCA / 'sc_ref.h5ad')
    ref = ad.AnnData(X=counts(src.X, 'FLEX'), obs=src.obs[['cell_type', 'source_label']].copy(),
                     var=pd.DataFrame({'gene_ids': src.var['gene_id'].astype(str).values}, index=src.var['gene_symbol'].astype(str).values))
    ref.obs['Level1'] = ref.obs['cell_type'].astype(str)
    ref_out = prep / 'FLEX_scFFPE__reference.h5ad'
    write(ref_out, ref)
    entries = []
    for rep in ('Rep1', 'Rep2'):
        with h5py.File(raw / f'Xenium_{rep}_cell_feature_matrix.h5', 'r') as f:
            m = f['matrix']
            n_feat, n_cells = (int(v) for v in m['shape'][:])
            X = sparse.csr_matrix((m['data'][:], m['indices'][:], m['indptr'][:]), shape=(n_cells, n_feat))
            barcodes = [b.decode() for b in m['barcodes'][:]]
            ft = m['features']
            names = np.array([x.decode() for x in ft['name'][:]])
            kinds = np.array([x.decode() for x in ft['feature_type'][:]])
            ids = np.array([x.decode() for x in ft['id'][:]])
        genes = kinds == 'Gene Expression'
        cells = pd.read_csv(gzip.open(raw / f'Xenium_{rep}_cells.csv.gz'), index_col=0)
        cells.index = cells.index.astype(str)
        st = ad.AnnData(X=counts(X[:, genes], f'Xenium {rep}'), obs=cells.loc[barcodes, ['transcript_counts', 'cell_area', 'nucleus_area']].copy(),
                        var=pd.DataFrame({'gene_ids': ids[genes]}, index=names[genes]))
        st.obs_names = [str(b) for b in barcodes]
        st.obsm['spatial'] = cells.loc[barcodes, ['x_centroid', 'y_centroid']].to_numpy(dtype=float)
        st_out = prep / f'Xenium_FFPE_Human_Breast_Cancer_{rep}.h5ad'
        write(st_out, st)
        entries.append(entry('10x FFPE 乳腺癌 (Janesick 2023)', rep, 'Xenium', f'Xenium in situ imaging ({int(genes.sum())}-gene panel, segmented cells)',
                             'iST', 'sc-SVC (cluster mode)', 'human', '乳腺癌', st_out, ref_out, '同病人', subtype='', group='Janesick_BRCA',
                             note='参考为同一 FFPE 蜡块的 FLEX 单细胞（19 类，作者注释）；qz 上另有该样本的 RealPair 基准版本'))
    finish(ds, entries)


def tangram_mop() -> None:
    import gzip
    import shutil
    ds, raw = 'SlideSeqV2_mouse_MOp_Tangram', ROOT / 'SlideSeqV2_mouse_MOp_Tangram/raw'
    for name in ('slideseq_MOp_1217.h5ad', 'mop_sn_tutorial.h5ad'):
        if not (raw / name).exists():
            with gzip.open(raw / (name + '.gz')) as src, open(raw / (name + '.part'), 'wb') as dst:
                shutil.copyfileobj(src, dst, 16 << 20)
            os.rename(raw / (name + '.part'), raw / name)
    a = ad.read_h5ad(raw / 'slideseq_MOp_1217.h5ad')
    st = ad.AnnData(X=counts(a.X, 'MOp Slide-seqV2'), obs=pd.DataFrame(index=a.obs_names.astype(str)), var=pd.DataFrame(index=a.var_names.astype(str)))
    st.obsm['spatial'] = a.obs[['x', 'y']].to_numpy(dtype=float)
    b = ad.read_h5ad(raw / 'mop_sn_tutorial.h5ad')
    ref = ad.AnnData(X=counts(b.X, 'MOp snRNA'), obs=b.obs[['class_label', 'subclass_label', 'cluster_labels']].copy(), var=pd.DataFrame(index=b.var_names.astype(str)))
    ref.obs['Level1'] = ref.obs['class_label'].astype(str)
    ref.obs['Level2'] = ref.obs['subclass_label'].astype(str)
    st_out, ref_out = ROOT / ds / 'prepared/slideseq_MOp.h5ad', ROOT / ds / 'prepared/MOp_snRNA_10xv3__reference.h5ad'
    write(st_out, st)
    write(ref_out, ref)
    finish(ds, [entry('Slide-seqV2 小鼠运动皮层 (Tangram 教程)', 'MOp', 'Slide-seqV2', 'Slide-seqV2 (10 µm beads)', 'hST', 'sp-SVC', 'mouse', '小鼠运动皮层',
                      st_out, ref_out, '教程配套参考', note='参考为同脑区的 10x v3 snRNA，不是同一只动物')])


def baristaseq() -> None:
    """SpaceJam BaristaSeq mouse VISp (3 slices). Reference: Tasic 2018 raw counts cut to the 79-gene panel (TASIC_H5AD = squidpy sc_mouse_cortex.h5ad)."""
    ds, prep = 'BaristaSeq_mouse_VISp', ROOT / 'BaristaSeq_mouse_VISp/prepared'
    t = pd.read_csv(ROOT / ds / 'raw/cellxgene2_with_depth.csv', index_col=0)
    genes = [c for c in t.columns[t.columns.get_loc('Angle') + 1:t.columns.get_loc('x_um')] if not c.startswith('unused')]
    tasic = ad.read_h5ad(os.environ['TASIC_H5AD'], backed='r')
    raw_names = pd.Index(tasic.raw.var_names.astype(str))
    shared = [g for g in genes if g in raw_names]
    idx = raw_names.get_indexer(shared)
    rows = [sparse.csr_matrix(tasic.raw.X[i:i + 2000])[:, idx] for i in range(0, tasic.n_obs, 2000)]
    ref = ad.AnnData(X=counts(sparse.vstack(rows), 'Tasic'), obs=tasic.obs[['cell_class', 'cell_subclass', 'cell_cluster']].copy(), var=pd.DataFrame(index=shared))
    tasic.file.close()
    ref.obs['Level1'] = ref.obs['cell_class'].astype(str)
    ref.obs['Level2'] = ref.obs['cell_subclass'].astype(str)
    ref_out = prep / f'Tasic2018_panel{len(shared)}__reference.h5ad'
    write(ref_out, ref)
    entries = []
    for s, part in t.groupby('Slice'):
        st = ad.AnnData(X=counts(part[genes].values, 'BaristaSeq'), obs=part[['Cell ID', 'layer', 'depth_um']].rename(columns={'Cell ID': 'cell_id'}).astype({'layer': str}),
                        var=pd.DataFrame(index=genes))
        st.obs_names = [f'slice{s}_{c}' for c in part['Cell ID']]
        st.obsm['spatial'] = part[['x_um', 'y_um']].to_numpy(dtype=float)
        st_out = prep / f'BaristaSeq_VISp_slice{s}.h5ad'
        write(st_out, st)
        entries.append(entry('BaristaSeq 小鼠视皮层 (SpaceTx SpaceJam)', f'slice{s}', 'BaristaSeq', f'BaristaSeq in situ sequencing ({len(genes)}-gene panel, segmented cells)',
                             'iST', 'sc-SVC (cluster mode)', 'mouse', '小鼠视皮层', st_out, ref_out, '教程配套参考',
                             note=f'参考为 Tasic 2018 (Smart-seq)，已裁到面板的 {len(shared)} 个基因；约一半细胞在 VISp 之外'))
    finish(ds, entries)


REALPAIR_FAD = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/raw_data/RealPair-ST/FAD_1')


def xenium_fad() -> None:
    """Spotiphy paper data (Zenodo 10520022): Xenium mouse brain FAD_1. Reference: the Allen + immune-enriched scRNA already built for RealPair FAD_1, used in place."""
    ds = 'Xenium_mouse_brain_FAD_Spotiphy'
    a = ad.read_h5ad(ROOT / ds / 'raw/Xenium_FAD_1.h5ad')
    st = ad.AnnData(X=counts(a.X, 'Xenium FAD_1'), obs=a.obs[['cell_type', 'transcript_counts', 'cell_area', 'nucleus_area']].rename(columns={'cell_type': 'author_cell_type'}),
                    var=pd.DataFrame({'gene_ids': a.var['gene_ids'].astype(str).values}, index=a.var_names.astype(str)))
    st.obsm['spatial'] = np.asarray(a.obsm['spatial'], dtype=float)[:, :2]
    st_out = ROOT / ds / 'prepared/Xenium_FAD_1.h5ad'
    write(st_out, st)
    ref = REALPAIR_FAD / 'sc_ref.h5ad'
    if not ref.exists():
        raise FileNotFoundError(ref)
    finish(ds, [entry('Xenium 小鼠脑 AD 模型 (Spotiphy 论文数据)', 'FAD_1', 'Xenium', 'Xenium in situ imaging (247-gene panel, segmented cells)', 'iST',
                      'sc-SVC (cluster mode)', 'mouse', '小鼠脑（5xFAD）', st_out, ref, '同研究', subtype='', broad='cell_type', group='Spotiphy_FAD_1',
                      note='参考直接引用 qz 上 RealPair FAD_1 的 sc_ref.h5ad（Allen 10x 皮层海马图谱 + 同研究的免疫富集 scRNA，26 类）；同一样本另有相邻切片的 Visium')])


def cosmx_fad() -> None:
    """Spotiphy paper data (Zenodo 10520022): CosMx mouse brain, one Seurat object holding two sections (FOV 1-8 and FOV 9-20).
    Needs the `rdata` package (no R required). Reference: the same RealPair FAD_1 sc_ref.h5ad as the Xenium sample, used in place."""
    import rds_tools
    ds, raw, prep = 'CosMx_mouse_brain_Spotiphy', ROOT / 'CosMx_mouse_brain_Spotiphy/raw', ROOT / 'CosMx_mouse_brain_Spotiphy/prepared'
    d = rds_tools.load(str(raw / 'CosMx_WT_1_FAD_1.rds'))
    c = d['assays']['Nanostring']['counts']
    genes, cells = np.array(c['Dimnames'][0], dtype=object), c['Dimnames'][1]
    X = sparse.csc_matrix((c['x'], c['i'], c['p']), shape=tuple(int(v) for v in c['Dim'])).T.tocsr()      # cells x genes
    cen = d['images']['Ms1AB']['boundaries']['centroids']
    if cen['cells'] != cells:
        raise ValueError('centroid order differs from the count matrix')
    xy = cen['coords']['@value'].reshape(2, -1).T
    meta = pd.read_excel(raw / 'CosMx_metadata.xlsx')
    meta.index = meta['ID'].str.replace('AB_', '', regex=False)
    obs = pd.DataFrame({'fov': [int(n.split('_')[1]) for n in cells]}, index=cells).join(meta[['celltype', 'labels']].rename(
        columns={'celltype': 'author_class', 'labels': 'author_cell_type'})).fillna({'author_class': '', 'author_cell_type': ''})
    keep_genes = np.array([not g.startswith('NegPrb') for g in genes])
    ref = REALPAIR_FAD / 'sc_ref.h5ad'
    entries = []
    for name, fovs in (('fov01-08', range(1, 9)), ('fov09-20', range(9, 21))):
        rows = obs['fov'].isin(fovs).to_numpy()
        st = ad.AnnData(X=counts(X[rows][:, keep_genes], f'CosMx {name}'), obs=obs[rows].copy(), var=pd.DataFrame(index=genes[keep_genes].astype(str)))
        st.obsm['spatial'] = xy[rows]
        st_out = prep / f'CosMx_mouse_brain_{name}.h5ad'
        write(st_out, st)
        dam = int((st.obs['author_class'] == 'DAM').sum())
        entries.append(entry('CosMx 小鼠脑 AD 模型 (Spotiphy 论文数据)', name, 'CosMx SMI', f'CosMx SMI Mouse Neuroscience panel ({int(keep_genes.sum())} genes, segmented cells)',
                             'iST', 'sc-SVC (cluster mode)', 'mouse', '小鼠脑（WT_1 与 5xFAD_1 两张切片之一）', st_out, ref, '同研究', subtype='', broad='cell_type',
                             group='Spotiphy_CosMx', note=f'文件里没有记录哪张切片是 WT、哪张是 FAD；本切片作者标注的 DAM 细胞有 {dam} 个。坐标是 Seurat 对象里的像素坐标，'
                                                          '没有比例信息。参考与 Xenium FAD_1 相同'))
    finish(ds, entries)


def tasic_panel_reference(genes: list[str]) -> ad.AnnData:
    """Tasic 2018 (Smart-seq, VISp + ALM) raw counts cut to a gene panel; TASIC_H5AD = squidpy sc_mouse_cortex.h5ad."""
    tasic = ad.read_h5ad(os.environ['TASIC_H5AD'], backed='r')
    raw_names = pd.Index(tasic.raw.var_names.astype(str))
    shared = [g for g in genes if g in raw_names]
    idx = raw_names.get_indexer(shared)
    rows = [sparse.csr_matrix(tasic.raw.X[i:i + 2000])[:, idx] for i in range(0, tasic.n_obs, 2000)]
    ref = ad.AnnData(X=counts(sparse.vstack(rows), 'Tasic'), obs=tasic.obs[['cell_class', 'cell_subclass', 'cell_cluster']].copy(), var=pd.DataFrame(index=shared))
    tasic.file.close()
    ref.obs['Level1'] = ref.obs['cell_class'].astype(str)
    ref.obs['Level2'] = ref.obs['cell_subclass'].astype(str)
    return ref


def starmap() -> None:
    """STARmap mouse VISp, 1020 genes (Wang 2018), from the SpaGE Zenodo bundle 3967291. Reference: Tasic 2018 cut to the panel."""
    ds, raw, prep = 'STARmap_mouse_VISp_1020', ROOT / 'STARmap_mouse_VISp_1020/raw', ROOT / 'STARmap_mouse_VISp_1020/prepared'
    genes = pd.read_csv(raw / 'genes.csv', header=None)[0].astype(str).tolist()
    X = pd.read_csv(raw / 'cell_barcode_count.csv', header=None).values
    xy = np.loadtxt(raw / 'centroids.tsv')
    labels = pd.read_csv(raw / 'class_labels.csv').set_index('CellID')['ClusterName']
    obs = pd.DataFrame(index=[f'cell{i}' for i in range(X.shape[0])])
    obs['author_cell_type'] = [str(labels.get(i, '')) if pd.notna(labels.get(i, '')) else '' for i in range(X.shape[0])]
    st = ad.AnnData(X=counts(X, 'STARmap'), obs=obs, var=pd.DataFrame(index=genes))
    st.obsm['spatial'] = xy[:, ::-1].copy()      # the file stores (short axis, long axis); keep x = long axis
    ref = tasic_panel_reference(genes)
    st_out, ref_out = prep / 'STARmap_VISp_1020genes.h5ad', prep / f'Tasic2018_panel{ref.n_vars}__reference.h5ad'
    write(st_out, st)
    write(ref_out, ref)
    finish(ds, [entry('STARmap 小鼠视皮层 (Wang 2018；SpaGE 数据包)', 'BY3_1kgenes', 'STARmap', f'STARmap in situ sequencing ({len(genes)}-gene panel, segmented cells)',
                      'iST', 'sc-SVC (cluster mode)', 'mouse', '小鼠视皮层', st_out, ref_out, '教程配套参考',
                      note=f'只有 {X.shape[0]} 个细胞；坐标是原始像素坐标，没有比例信息。参考为 Tasic 2018 (Smart-seq)，已裁到面板的 {ref.n_vars} 个基因')])


DATASETS = {'starmap': starmap, 'cosmx_fad': cosmx_fad, 'xenium_fad': xenium_fad, 'htapp': htapp, 'spatch': spatch, 'merscope_crc': merscope_crc, 'cerebellum': cerebellum, 'janesick': janesick,
            'tangram_mop': tangram_mop, 'baristaseq': baristaseq}


def merge() -> None:
    entries = []
    for reg in sorted(ROOT.glob('*/prepared/registry.json')):
        entries += json.loads(reg.read_text())
    (ROOT / 'public_pairs_registry.json').write_text(json.dumps(entries, ensure_ascii=False, indent=1))
    print('merged', len(entries), 'pairs')


if __name__ == '__main__':
    for name in sys.argv[1:]:
        if name != 'all':
            DATASETS[name]()
    merge()
