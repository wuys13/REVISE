"""Candidate set for REVISE reconstruction: paired ST first, then high-quality ST with a good reference.

Three sources are merged:
  cnwtb    the previous run plan (results/st_sc_run_plan/20261116/st_sc_run_plan.csv), one row per delivered ST h5ad
  paper    the CRC cohort of the REVISE paper on qz (Xenium, Visium HD, Visium; same-patient FLEX references)
  gallery  the Application Gallery cases on other platforms, each with the reference it was run with

Sub-commands
  scan   runs on qz (h5py only): header, depth and label facts of the paper/gallery inputs, shared genes per pair
  build  runs locally (pandas): assigns tiers and writes candidate_set.csv / .xlsx

Tier 1: a reference from the same patient, the same study, or the one the dataset was published/run with.
Tier 2: ST passes the quality thresholds below and its same-cancer same-organ reference passes the reference thresholds.
Everything else is listed with the first reason it was left out.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

QZ = '/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/raw_data/'
APP = QZ + 'Real_application/'
BY_PATIENT = APP + 'adata_sc_all_reanno_by_patient/adata_sc_all_reanno_{}.h5ad'

# thresholds (tier 2)
MIN_GENES, MIN_SPOTS, MIN_UMI, MIN_GENES_PER_SPOT = 15000, 500, 1000, 500
REF_MIN_COMPARTMENTS, REF_MIN_FILL, REF_MIN_LABELLED = 4, 0.8, 3000
NON_TUMOUR_TISSUE = {'Normal', 'Adjacent', 'Benign', 'Precancerous', 'Mixed precancerous/normal'}

XENIUM = 'Xenium in situ imaging (422-gene panel, segmented cells)'
HD = 'Visium HD probe panel, 8 µm bins'
# paper CRC cohort: cnwtb files that belong to it -> patient sample (GEO sample titles of GSE280313 / GSE280315)
PAPER_CNWTB = {
    'CRC/0035__GSE280313__GSM8594561_P2CRC.h5ad': 'P2CRC', 'CRC/0036__GSE280313__GSM8594562_P3NAT.h5ad': 'P3NAT',
    'CRC/0037__GSE280313__GSM8594563_P5NAT.h5ad': 'P5NAT', 'CRC/0054__GSE280315__GSM8594567.h5ad': 'P1CRC',
    'CRC/0055__GSE280315__GSM8594568.h5ad': 'P2CRC', 'CRC/0056__GSE280315__GSM8594569.h5ad': 'P5CRC',
}
# processed release files (Zenodo "Real-world ST datasets") kept in the collaborator's distribution bundle on qz
ZENODO = ('/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/zz/0_REVISE_distribution_bundle/REVISE_code/'
          'workspace_applications/shared_data/CRC_zenodo/Real_application/')
SAME_COUNTS = '计数与本文件相同（总 UMI 和空 bin 数一致），另带 Level1 标签、全分辨率像素坐标和 scalefactors'
PAPER_DUPLICATE = {  # cnwtb file -> (processed release file of the same section, how the two differ)
    'CRC/0054__GSE280315__GSM8594567.h5ad': (APP + 'P1CRC_HD.h5ad', '本文件是 GEO 原始计数，已处理文件有 6279 个 bin 被清零、总 UMI 少 1.3%'),
    'CRC/0055__GSE280315__GSM8594568.h5ad': (ZENODO + 'P2CRC_HD.h5ad', SAME_COUNTS),
    'CRC/0056__GSE280315__GSM8594569.h5ad': (ZENODO + 'P5CRC_HD.h5ad', SAME_COUNTS),
}


def _paper(sample, platform, technology, mode, route, st, cards='', note=''):
    return dict(source='论文CRC队列', dataset='10x CRC (GSE280318)', sample=sample, platform=platform, technology=technology, mode=mode,
                route=route, species='human', tissue='结直肠' + ('癌' if sample.endswith('CRC') else '癌旁'), st_path=st,
                ref_id=f'adata_sc_all_reanno_{sample}', ref_path=BY_PATIENT.format(sample), broad='Level1', subtype='Level2',
                pairing='同病人', adjacent_group=sample, gallery_cards=cards, note=note)


def _gallery(dataset, sample, platform, technology, mode, route, species, tissue, st, ref, broad, subtype, cards, pairing='数据集配套参考', note=''):
    return dict(source='gallery', dataset=dataset, sample=sample, platform=platform, technology=technology, mode=mode, route=route,
                species=species, tissue=tissue, st_path=st, ref_id=Path(ref).stem, ref_path=ref, broad=broad, subtype=subtype,
                pairing=pairing, adjacent_group='', gallery_cards=cards, note=note)


EXTRAS = [
    _paper('P1CRC', 'Xenium', XENIUM, 'iST', 'sc-SVC (cluster mode)', APP + 'P1CRC_Xenium.h5ad'),
    _paper('P2CRC', 'Xenium', XENIUM, 'iST', 'sc-SVC (cluster mode)', APP + 'P2CRC_Xenium.h5ad',
           cards='Xenium sc-SVC T cells; Fibroblast; Mono/Macro'),
    _paper('P5CRC', 'Xenium', XENIUM, 'iST', 'sc-SVC (cluster mode)', APP + 'P5CRC_Xenium.h5ad'),
    _paper('P1CRC', 'Visium HD', HD, 'hST', 'sp-SVC', APP + 'P1CRC_HD.h5ad', cards='Visium HD sp-SVC',
           note='已处理的发布版（与 wuyushuai 分发包 CRC_zenodo 中的文件逐字节相同）'),
    _paper('P2CRC', 'Visium HD', HD, 'hST', 'sp-SVC', ZENODO + 'P2CRC_HD.h5ad', note='已处理的发布版，位于 wuyushuai 分发包 CRC_zenodo'),
    _paper('P5CRC', 'Visium HD', HD, 'hST', 'sp-SVC', ZENODO + 'P5CRC_HD.h5ad', note='已处理的发布版，位于 wuyushuai 分发包 CRC_zenodo'),
    _paper('P3NAT', 'Visium HD', HD, 'hST', 'sp-SVC', APP + 'P3NAT_HD.h5ad', note='2026-11-16 从 GEO GSM8594570 下载并转换（原始计数，无 Level1 标签）；qz 上另有 2025-05 旧流程的已处理版本，见 README'),
    _paper('P5NAT', 'Visium HD', HD, 'hST', 'sp-SVC', APP + 'P5NAT_HD.h5ad', note='2026-11-16 从 GEO GSM8594571 下载并转换（原始计数，无 Level1 标签）；qz 上另有 2025-05 旧流程的已处理版本，见 README'),
    _gallery('Visium mouse brain', 'ST_mouse_brain', 'Visium', "Visium poly-A 3' whole transcriptome (55 µm spots)", 'sST', 'sc-SVC (sr mode)',
             'mouse', '小鼠脑', QZ + 'visium_mouse_brain/REVISEVisiumMouseBrain_ST_mouse_brain_prepared.h5ad',
             QZ + 'visium_mouse_brain/scRNA_mouse_brain_prepared.h5ad', 'Level1', 'Level2', 'Visium sc-SVC mouse brain (SR mode)'),
    _gallery('CosMx SMI CRC', '267T_not', 'CosMx SMI', 'CosMx SMI Human RNA 6k Discovery panel (segmented cells, 9 FOV)', 'iST', 'sp-SVC（gallery 所用路由）',
             'human', '结直肠癌', APP + 'CosMx_SMI_267T_not/prepared/CosMx_SMI_267T_not_ST.h5ad',
             APP + 'CosMx_SMI_267T_not/prepared/sc_downsampled_deconvST_REVISE_panel6042.h5ad', 'Level1', '', 'CosMx SMI 267T_not sp-SVC',
             note='参考为 CRC 队列 SC（107 个病人，非同病人），已裁到 6042 个共有基因'),
    _gallery('MERFISH Allen VISp', 'MERFISH', 'MERFISH', 'MERFISH (258-gene panel, segmented cells)', 'iST', 'sc-SVC (cluster mode)',
             'mouse', '小鼠视皮层', APP + 'MERFISH_Allen_VISp/prepared/MERFISH.h5ad',
             APP + 'MERFISH_Allen_VISp/prepared/Tasic2018_sc_mouse_cortex.h5ad', 'Level1', 'Level2', 'MERFISH Allen VISp sc-SVC cluster'),
    _gallery('osmFISH', 'TonT_segmented_cells', 'osmFISH', 'osmFISH (33-gene panel, segmented cells)', 'iST', 'sc-SVC (cluster mode)',
             'mouse', '小鼠体感皮层', APP + 'osmFISH/prepared/TonT_segmented_cells.h5ad', APP + 'osmFISH/prepared/osmFISH_reference.h5ad',
             'Level1', 'Level2', 'osmFISH sc-SVC cluster', note='参考与 ST 同为 33 基因面板'),
    _gallery('Slide-seq mouse olfactory bulb', 'OB1_Slide5', 'Slide-seq', 'Slide-seq (10 µm beads)', 'hST', 'sp-SVC', 'mouse', '小鼠嗅球',
             APP + 'SlideSeq_mouse_olfactory_bulb/prepared/OB1_Slide5.h5ad',
             APP + 'SlideSeq_mouse_olfactory_bulb/prepared/GSE121891_reference.h5ad', 'Level1', 'Level2', 'Slide-seq mouse olfactory bulb sp-SVC'),
    _gallery('Slide-seq mouse colon', 'normal_Puck_200701_21', 'Slide-seq', 'Slide-seq (10 µm beads)', 'hST', 'sp-SVC', 'mouse', '小鼠结肠',
             APP + 'SlideSeq_mouse_colon/prepared/normal_Puck_200701_21.h5ad', APP + 'SlideSeq_mouse_colon/prepared/normal_scRNAseq.h5ad',
             'Level1', 'Level2', 'Slide-seq mouse colon sp-SVC', pairing='同研究'),
    _gallery('Stereo-seq zebrafish 5 hpf (ZESTA)', 'zf5', 'Stereo-seq', 'Stereo-seq DNB array (binned, zebrafish embryo)', 'hST', 'sp-SVC',
             'zebrafish', '斑马鱼胚胎 5 hpf', APP + 'StereoSeq_zebrafish_5hpf/prepared/zf5_stereoseq_counts.h5ad',
             APP + 'StereoSeq_zebrafish_5hpf/prepared/zf5_scRNA_counts.h5ad', 'celltype_new', '', 'Stereo-seq zebrafish 5 hpf sp-SVC', pairing='同研究'),
]
# set aside by the user on 2026-11-16: no processed release-format file exists; the files stay on qz
SET_ASIDE = {APP + 'P3NAT_HD.h5ad': '暂不使用（2026-11-16 决定）：没有发布版格式的已处理文件，文件保留在 qz',
             APP + 'P5NAT_HD.h5ad': '暂不使用（2026-11-16 决定）：没有发布版格式的已处理文件，文件保留在 qz'}
# cnwtb slices that belong to a study whose own reference was prepared for another platform of the same specimen
JANESICK_REF = APP + 'public_pairs/Janesick_BRCA_Xenium/prepared/FLEX_scFFPE__reference.h5ad'
CNWTB_PAIRED = {  # cnwtb file -> (reference, pairing level, evidence)
    'BC/0070__GSE243280__Sample_1.h5ad': (JANESICK_REF, '同病人', '同一 FFPE 蜡块（Janesick 2023，GSE243280：Visium CytAssist GSM7782699 与 FLEX GSM7782698）'),
}
# content-level duplicates (none found by the 2026-11-16 check; scripts/st_duplicate_check.py): dropped st_path -> (kept st_path, what the check showed)
CONTENT_DUPLICATES: dict = {}
CNWTB_CARDS = {'CRC/0035__GSE280313__GSM8594561_P2CRC.h5ad': 'Visium sc-SVC P2CRC analysis'}
EMPTY = {'', 'nan', 'None', 'Unknown', 'unknown', 'Unassigned', 'UND', 'Undefined'}


# ---------------------------------------------------------------- scan (qz)
def load_registry(path) -> list:
    """Public ST/SC pairs prepared by scripts/public_pairs_prepare.py (public_pairs_registry.json)."""
    return json.loads(Path(path).read_text()) if path else []


def scan(out: str, registry=None) -> None:
    import os
    import h5py
    import numpy as np

    def text(a):
        return [x.decode() if isinstance(x, bytes) else str(x) for x in a]

    def index(g):
        key = g.attrs.get('_index', '_index')
        return text(g[key.decode() if isinstance(key, bytes) else key][:])

    def column(obs, name):
        g = obs[name]
        if isinstance(g, h5py.Group):
            cats = np.array(text(g['categories'][:]) + [''], dtype=object)
            codes = g['codes'][:]
            return cats[np.where(codes < 0, len(cats) - 1, codes)]
        return np.array(text(g[:]), dtype=object)

    def depth(f):
        X = f['X']
        if isinstance(X, h5py.Group):
            enc = X.attrs.get('encoding-type', 'csr_matrix')
            enc = enc.decode() if isinstance(enc, bytes) else enc
            n_obs, n_var = (int(v) for v in X.attrs['shape'])
            data, indptr = X['data'][:], X['indptr'][:]
            rows = np.repeat(np.arange(n_obs), np.diff(indptr)) if enc.startswith('csr') else X['indices'][:]
            umi = np.bincount(rows, weights=data, minlength=n_obs)
            genes = np.bincount(rows, weights=data > 0, minlength=n_obs)
            integer = bool(np.all(np.mod(data[:2_000_000], 1) == 0))
        else:
            M = np.asarray(X[:])
            (n_obs, n_var), umi, genes, integer = M.shape, M.sum(1), (M > 0).sum(1), bool(np.all(np.mod(M[:2000], 1) == 0))
        return dict(n_obs=n_obs, n_var=n_var, x_integer=integer, umi_median=float(np.median(umi)), genes_median=float(np.median(genes)),
                    umi_total=float(umi.sum()))

    result = json.load(open(out)) if os.path.exists(out) else {}      # earlier results are reused; only new or failed pairs are scanned
    for e in EXTRAS + load_registry(registry):
        done = result.get(e['st_path'], {})
        if done.get('st_exists') and done.get('ref_exists') and done.get('ref_path', e['ref_path']) == e['ref_path']:
            continue
        r = dict(st_exists=os.path.exists(e['st_path']), ref_exists=os.path.exists(e['ref_path']), ref_path=e['ref_path'])
        if r['st_exists'] and r['ref_exists']:
            with h5py.File(e['st_path'], 'r') as f:
                r.update(depth(f))
                st_genes = set(index(f['var']))
                r['has_spatial'] = 'obsm' in f and 'spatial' in f['obsm']
                if r['has_spatial']:
                    xy = np.asarray(f['obsm']['spatial'][:], dtype=float)[:, :2]
                    r.update(xy_min=xy.min(0).tolist(), xy_max=xy.max(0).tolist())
            with h5py.File(e['ref_path'], 'r') as f:
                X = f['X']
                r['ref_cells'] = int(X.attrs['shape'][0]) if isinstance(X, h5py.Group) else int(X.shape[0])
                data = X['data'][:200000] if isinstance(X, h5py.Group) else np.asarray(X[:50]).ravel()
                r['ref_x_integer'] = bool(np.all(np.mod(data, 1) == 0))
                ref_genes = set(index(f['var']))
                for key, name in (('l1', e['broad']), ('l2', e['subtype'])):
                    if name:
                        v = column(f['obs'], name)
                        keep = np.array([str(x).strip() not in EMPTY for x in v])
                        r[f'ref_{key}_types'] = len(set(v[keep].tolist()))
                        r[f'ref_{key}_filled'] = round(float(keep.mean()), 4)
                        if key == 'l1':
                            r['ref_l1_labels'] = '|'.join(sorted(set(v[keep].tolist())))
            r.update(ref_genes=len(ref_genes), shared_genes=len(st_genes & ref_genes))
        result[e['st_path']] = r
        print(e['st_path'].split('/')[-1], json.dumps(r)[:400], flush=True)
    cnwtb = QZ + 'Real_application/cnwtb-record/spatial-cnwtb-record/h5ad/'
    for rel, sample in PAPER_CNWTB.items():               # paper-cohort files of the cnwtb delivery: shared genes with the patient's reference
        with h5py.File(cnwtb + rel, 'r') as f, h5py.File(BY_PATIENT.format(sample), 'r') as g:
            st_genes, ref_genes = set(index(f['var'])), set(index(g['var']))
        result[cnwtb + rel] = dict(ref_genes=len(ref_genes), shared_genes=len(st_genes & ref_genes))
        print(rel, result[cnwtb + rel], flush=True)
    for rel, (ref_path, _, _) in CNWTB_PAIRED.items():    # cnwtb slices re-paired with another dataset's reference
        with h5py.File(cnwtb + rel, 'r') as f, h5py.File(ref_path, 'r') as g:
            st_genes, ref_genes = set(index(f['var'])), set(index(g['var']))
        result[cnwtb + rel] = dict(ref_genes=len(ref_genes), shared_genes=len(st_genes & ref_genes))
        print(rel, result[cnwtb + rel], flush=True)
    json.dump(result, open(out, 'w'), indent=1)


# ---------------------------------------------------------------- build (local)
MIN_REF_CELLS = 1000      # a paired public reference with fewer cells is listed but not used


def annotate_pairing(table, meta_dir: Path, audit_csv: Path, refs) -> None:
    """Mark what the collaborator's pairing tables say about each cnwtb slice and why the candidate set pairs it as it does.

    meta_dir holds st_meta.csv and cnwtb_sc_to_spatial_mapping.csv; audit_csv is the per-pair audit of the 39 pairs
    (results/cnwtb_pairing_audit/20261018/row_audit.csv). The tables are evidence, not instructions: a designated SC
    that is a sorted immune library or is absent from the delivered references is not used.
    """
    import pandas as pd

    st_meta = pd.read_csv(meta_dir / 'st_meta.csv')
    mapping = pd.read_csv(meta_dir / 'cnwtb_sc_to_spatial_mapping.csv')
    audit = pd.read_csv(audit_csv).set_index('st_sample_id')
    designated = {(r.st_cohort_id, r.st_sample_id): r for r in st_meta.itertuples()}
    paired_cohorts = set(mapping[mapping.pairing_status == 'paired'].st_cohort_id.dropna())
    cohort_level = {r.st_cohort_id: (r.sc_patient_id, r.st_patient_id)
                    for r in mapping[mapping.pairing_level == 'cohort_level_matched'].itertuples()}
    for col in ('meta_pairing', 'meta_sc_id', 'meta_sc_used', 'pairing_evidence'):
        table[col] = ''
    for i, r in table.iterrows():
        if r['source'] == 'cnwtb':
            if any(r['st_path'].endswith(rel) for rel in CNWTB_PAIRED):     # evidence is filled from CNWTB_PAIRED below
                continue
            d = designated.get((r['dataset'], r['sample']))
            if d is not None:
                sid, a = d.evaluation_sc_id, audit.loc[r['sample']]
                table.loc[i, ['meta_pairing', 'meta_sc_id']] = ['严格配对，并写明同一切片' if d.is_direct_slice_match is True else '严格配对', sid]
                if r['ref_id'] == sid:
                    table.loc[i, ['meta_sc_used', 'pairing_evidence']] = ['是', 'meta 表指定的 SC；审计核对两侧公开记录为同一病人，未证实同一切片']
                    continue
                why = []
                if a.sc_facs == 'CD45+':
                    why.append('指定的 SC 是 CD45+ 分选文库')
                elif sid in refs.index and bool(refs.loc[sid].sc_immune_only):
                    why.append('指定的 SC 只含免疫细胞')
                if sid not in refs.index:
                    why.append('不在当前参考目录' + ('（正常或癌旁标本）' if d.st_tissue_type in ('Normal', 'Adjacent') else '')
                               + ('，来源登记有误' if 'SC_SOURCE_PATH_WRONG' in str(a.issues) else ''))
                assert why, (r['sample'], sid)
                table.loc[i, 'meta_sc_used'] = '否：' + '；'.join(why)
            elif r['dataset'] in cohort_level:
                table.loc[i, 'meta_pairing'] = '同研究（cohort_level_matched）'
            elif r['dataset'] in paired_cohorts:
                table.loc[i, 'meta_pairing'] = '所属研究有配对 SC，本切片不在 39 对里'
            if r['dataset'] in cohort_level and r['pairing'] == '同病人':      # st_sc_run_plan.norm_patient cut "1-040" and "1-034" down to "1"
                sc_p, st_p = cohort_level[r['dataset']]
                table.loc[i, ['pairing', 'pairing_evidence']] = ['同研究', f'mapping 表：SC 来自病人 {sc_p}，ST 来自病人 {st_p}，只是同一研究']
            elif r['pairing'] == '同病人' and r['tier'] != '不收':
                st_patient, sc_patient = str(r['sample']).split('_')[0], str(r['ref_id']).split('_')[1]
                assert r['dataset'] == 'E-MTAB-13530' and st_patient == sc_patient, (r['dataset'], r['sample'], r['ref_id'])
                table.loc[i, 'pairing_evidence'] = f'病人号相同（{st_patient}）；用的是该病人通过过滤的肿瘤 SC'
            elif r['pairing'] == '同研究':
                table.loc[i, 'pairing_evidence'] = '同一研究的 SC；该病人没有通过过滤的 SC'
        elif r['source'] == '论文CRC队列':
            table.loc[i, 'pairing_evidence'] = '文件名和 GEO 样本标题的病人样本号相同；未做基因型核对'
        elif 'HTAPP' in r['dataset']:
            table.loc[i, 'pairing_evidence'] = 'HTAPP 病人编号相同；同一次活检的另一条组织芯'
        elif 'SPATCH' in r['dataset']:
            table.loc[i, 'pairing_evidence'] = 'SPATCH 门户按癌种提供的同一病人 scRNA'
        elif 'Janesick' in r['dataset']:
            table.loc[i, 'pairing_evidence'] = '同一 FFPE 蜡块（Janesick 2023，GSE243280）'
        elif r['pairing'] == '同研究':
            table.loc[i, 'pairing_evidence'] = '同一研究发布的参考'
        else:
            table.loc[i, 'pairing_evidence'] = '教程或案例自带的参考，不是同一个体'
    for rel, (_, _, evidence) in CNWTB_PAIRED.items():
        table.loc[table.st_path.str.endswith(rel), 'pairing_evidence'] = evidence


def build(prev: Path, depth_path: Path, extras_path: Path, out: Path, registry=None, pairing_meta=None, pairing_audit=None) -> None:
    import pandas as pd

    plan = pd.read_csv(prev / 'st_sc_run_plan.csv')
    refs = pd.read_csv(prev / 'sc_reference_annotation.csv').drop_duplicates('sc_id').set_index('sc_id')
    depth = {r['path']: r for r in map(json.loads, depth_path.read_text().splitlines()) if 'error' not in r}
    extras = json.loads(extras_path.read_text())
    rows = []

    for p in plan.to_dict('records'):
        d = depth.get(p['st_path'], {})
        ref = refs.loc[p['sc_id']] if isinstance(p.get('sc_id'), str) else None
        row = dict(source='cnwtb', dataset=p['cohort'], sample=p['sample'], platform=p.get('platform'), technology=p.get('technology'),
                   mode=p.get('mode'), route=p.get('route'), species=p.get('species', ''), tissue=f"{p['st_folder']} / {p.get('st_organ', '')}",
                   tissue_type=p.get('tissue_type'), n_obs=p.get('n_spots'), n_genes=p.get('n_genes'), umi_median=d.get('umi_median'),
                   genes_median=d.get('genes_median'), st_path=p['st_path'], ref_id=p.get('sc_id'), ref_path=p.get('sc_path'),
                   broad='Level 1', subtype='Level 2', pairing=p.get('match_tier'), adjacent_group='',
                   gallery_cards=CNWTB_CARDS.get(p['st_file'], ''), note='', location='qz')
        if ref is not None:
            row.update(ref_cells=ref.sc_cells, ref_labelled=ref.sc_labelled, ref_l1_types=ref.sc_l1_types, ref_l1_filled=ref.sc_l1_filled,
                       ref_l2_types=ref.sc_l2_types, ref_l2_filled=ref.sc_l2_filled, ref_compartments=ref.sc_compartments,
                       ref_tissue=ref.sc_tissue, ref_cancer_group=ref.sc_cancer_group)
        status = p['status']
        if p['st_file'] in PAPER_CNWTB:                       # paper cohort: same-patient FLEX reference replaces the generic one
            sample = PAPER_CNWTB[p['st_file']]
            row.update(source='论文CRC队列', dataset=f"10x CRC (GSE280318; {p['cohort']})", sample=sample, adjacent_group=sample,
                       ref_id=f'adata_sc_all_reanno_{sample}', ref_path=BY_PATIENT.format(sample), broad='Level1', subtype='Level2',
                       pairing='同病人', tissue='结直肠' + ('癌' if sample.endswith('CRC') else '癌旁'))
            for k in ('ref_cells', 'ref_labelled', 'ref_l1_types', 'ref_l1_filled', 'ref_l2_types', 'ref_l2_filled', 'ref_compartments',
                      'ref_tissue', 'ref_cancer_group'):
                row[k] = None
            row['shared_genes'] = extras.get(p['st_path'], {}).get('shared_genes')
            if p['st_file'] in PAPER_DUPLICATE:
                kept, difference = PAPER_DUPLICATE[p['st_file']]
                tier, reason = '不收', f'与已处理的 {kept} 是同一张切片：{difference}；候选集保留已处理文件'
            else:
                tier, reason = '第一梯队', ''
        elif status == '重复':
            tier, reason = '不收', p['reason']
        elif p['st_file'] in CNWTB_PAIRED and status == '可运行':      # the study's own reference replaces the generic one
            ref_path, level, _ = CNWTB_PAIRED[p['st_file']]
            donor = next(e for e in load_registry(registry) if e['ref_path'] == ref_path)
            s = extras[donor['st_path']]
            row.update(ref_id=donor['ref_id'], ref_path=ref_path, broad=donor['broad'], subtype=donor['subtype'], pairing=level,
                       adjacent_group=donor['adjacent_group'],
                       ref_cells=s.get('ref_cells'), ref_labelled=None, ref_l1_types=s.get('ref_l1_types'), ref_l1_filled=s.get('ref_l1_filled'),
                       ref_l2_types=s.get('ref_l2_types'), ref_l2_filled=s.get('ref_l2_filled'), ref_compartments=None, ref_tissue=None,
                       ref_cancer_group=None, shared_genes=extras[p['st_path']]['shared_genes'],
                       note='参考为同一 FFPE 蜡块的 FLEX 单细胞（与 Janesick Xenium 共用）')
            tier, reason = '第一梯队', ''
        elif status == '不可运行':
            tier, reason = '不收', p['reason']
        elif p.get('match_tier') in ('同病人', '同研究'):
            tier, reason = '第一梯队', ''
            if status == '需处理':
                row['note'] = '运行前需处理：' + str(p['reason'])
        elif status != '可运行':
            tier, reason = '不收', p['reason']
        else:
            tier, reason = '第二梯队', tier2_reason(p, d, ref)
            if reason:
                tier = '不收'
        rows.append(row | dict(tier=tier, drop_reason=reason))

    by_sample_ref = {}
    for e in EXTRAS + load_registry(registry):
        s = extras.get(e['st_path'], {})
        row = {k: e[k] for k in ('source', 'dataset', 'sample', 'platform', 'technology', 'mode', 'route', 'species', 'tissue', 'st_path',
                                 'ref_id', 'ref_path', 'broad', 'subtype', 'pairing', 'adjacent_group', 'gallery_cards', 'note')}
        row.update(tissue_type='', n_obs=s.get('n_obs'), n_genes=s.get('n_var'), umi_median=s.get('umi_median'), genes_median=s.get('genes_median'),
                   ref_cells=s.get('ref_cells'), ref_l1_types=s.get('ref_l1_types'), ref_l1_filled=s.get('ref_l1_filled'),
                   ref_l2_types=s.get('ref_l2_types'), ref_l2_filled=s.get('ref_l2_filled'), shared_genes=s.get('shared_genes'), location='qz')
        ok = s.get('st_exists') and s.get('ref_exists') and s.get('has_spatial') and s.get('shared_genes', 0) > 0
        notes = [row['note']] if row['note'] else []
        if s.get('x_integer') is False:
            notes.append('ST 的 X 不是整数计数')
        if s.get('ref_x_integer') is False:
            notes.append('参考的 X 不是整数计数')
        row['note'] = '；'.join(notes)
        reason = SET_ASIDE.get(e['st_path'], '' if ok else 'qz 上缺文件、缺坐标或与参考没有共有基因')
        if not reason and (s.get('ref_cells') or 0) < MIN_REF_CELLS:
            reason = f"参考只有 {s.get('ref_cells')} 个细胞（< {MIN_REF_CELLS}）"
        rows.append(row | dict(tier='不收' if reason else '第一梯队', drop_reason=reason))
        if e['source'] == '论文CRC队列':
            by_sample_ref[e['sample']] = s

    table = pd.DataFrame(rows)
    for path, (kept, shown) in CONTENT_DUPLICATES.items():
        hit = (table.st_path == path) & (table.tier != '不收')
        assert hit.sum() == 1 and ((table.st_path == kept) & (table.tier != '不收')).sum() == 1, path
        table.loc[hit, ['tier', 'drop_reason']] = ['不收', f'与 {kept} 是同一张切片：{shown}']
    if pairing_meta:
        annotate_pairing(table, pairing_meta, pairing_audit, refs)
    # the paper cohort's cnwtb rows take the reference facts scanned for the same patient
    for i, r in table[(table.source == '论文CRC队列') & table.ref_cells.isna()].iterrows():
        s = by_sample_ref.get(r['sample'], {})
        for k in ('ref_cells', 'ref_l1_types', 'ref_l1_filled', 'ref_l2_types', 'ref_l2_filled'):
            table.loc[i, k] = s.get(k)
    table['tier'] = pd.Categorical(table.tier, ['第一梯队', '第二梯队', '不收'], ordered=True)
    table = table.sort_values(['tier', 'source', 'mode', 'platform', 'dataset', 'sample'], kind='stable').reset_index(drop=True)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / 'candidate_set.csv', index=False)
    write_excel(table, out / 'candidate_set.xlsx')
    keep = table[table.tier != '不收']
    print(pd.crosstab([keep['tier'], keep['mode'], keep['platform']], keep['source']).to_string())
    print(table.tier.value_counts().to_string())


def tier2_reason(p: dict, d: dict, ref) -> str:
    """First threshold a runnable, unpaired cnwtb ST fails; empty when it qualifies for tier 2."""
    platform, bins = p['platform'], p['mode'] == 'hST'
    if p.get('tissue_type') in NON_TUMOUR_TISSUE:
        return f"组织类型为 {p['tissue_type']}，交付的 SC 没有对应的非肿瘤参考"
    if ref is None:
        return '没有参考'
    if not ref.sc_tumor_tissue or ref.sc_compartments < REF_MIN_COMPARTMENTS or ref.sc_l1_filled < REF_MIN_FILL or ref.sc_labelled < REF_MIN_LABELLED:
        return (f'参考 {p["sc_id"]} 不达标（覆盖 {int(ref.sc_compartments)}/5 大类，Level 1 填充率 {ref.sc_l1_filled:.0%}，'
                f'已注释 {int(ref.sc_labelled)} 个细胞）')
    if p['n_genes'] < MIN_GENES:
        return f"只保留了 {int(p['n_genes'])} 个基因（< {MIN_GENES}）"
    if not d:
        return '没有深度扫描结果'
    if not bins and p['n_spots'] < MIN_SPOTS:
        return f"只有 {int(p['n_spots'])} 个 spot（< {MIN_SPOTS}）"
    if not bins and (d['umi_median'] < MIN_UMI or d['genes_median'] < MIN_GENES_PER_SPOT):
        return f"深度不足：每 spot UMI 中位数 {d['umi_median']:.0f}，基因数中位数 {d['genes_median']:.0f}"
    if platform == 'Stereo-seq' and re.search(r'hcc03_bin10\b', p['st_file']):
        return '与 hcc03_bin100 是同一切片的另一个 bin 大小（237 万个 bin），只留 bin100'
    return ''


HEADERS = {
    'tier': '梯队', 'source': '来源', 'dataset': '数据集/队列', 'sample': '样本', 'platform': '平台', 'technology': '测序技术', 'mode': '重建模式',
    'route': 'REVISE路由', 'species': '物种', 'tissue': '癌种/组织', 'tissue_type': '组织类型', 'adjacent_group': '相邻切片组(病人)',
    'n_obs': 'spot/bin/细胞数', 'n_genes': '基因数', 'umi_median': 'UMI中位数', 'genes_median': '基因数中位数', 'pairing': '参考配对级别',
    'pairing_evidence': '配对依据', 'meta_pairing': 'meta表的配对说法', 'meta_sc_id': 'meta表指定的SC', 'meta_sc_used': '是否用了指定的SC',
    'ref_id': 'SC参考', 'broad': '粗标签列', 'subtype': '细标签列', 'ref_cells': '参考细胞数', 'ref_l1_types': '粗标签类型数',
    'ref_l1_filled': '粗标签填充率', 'ref_l2_types': '细标签类型数', 'ref_l2_filled': '细标签填充率', 'ref_compartments': '覆盖大类数(5)',
    'shared_genes': '共有基因数', 'gallery_cards': 'gallery卡片', 'note': '备注', 'drop_reason': '不收原因', 'location': '数据位置',
    'st_path': 'ST路径(qz)', 'ref_path': 'SC路径(qz)',
}


def write_excel(table, path: Path) -> None:
    import pandas as pd
    keep = table[table.tier != '不收']
    cols = [c for c in HEADERS if c in table]
    stats = pd.crosstab([keep['tier'], keep['mode'], keep['platform']], keep['source'], margins=True, margins_name='合计').reset_index()
    coverage = (keep.groupby(['mode', 'platform', 'technology', 'species'], dropna=False)
                .agg(第一梯队=('tier', lambda s: (s == '第一梯队').sum()), 第二梯队=('tier', lambda s: (s == '第二梯队').sum()),
                     癌种或组织=('tissue', lambda s: '; '.join(sorted({str(x).split(' / ')[0] for x in s})))).reset_index())
    with pd.ExcelWriter(path) as xw:
        stats.rename(columns=HEADERS).to_excel(xw, sheet_name='梯队×模式×平台', index=False)
        coverage.rename(columns=HEADERS).to_excel(xw, sheet_name='平台覆盖', index=False)
        keep[[c for c in cols if c != 'drop_reason']].rename(columns=HEADERS).to_excel(xw, sheet_name='候选集明细', index=False)
        table[table.tier == '不收'][cols].rename(columns=HEADERS).to_excel(xw, sheet_name='不收清单', index=False)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('scan')
    s.add_argument('--out', required=True)
    s.add_argument('--registry')
    b = sub.add_parser('build')
    b.add_argument('--prev', type=Path, required=True)
    b.add_argument('--depth', type=Path, required=True)
    b.add_argument('--extras', type=Path, required=True)
    b.add_argument('--out', type=Path, required=True)
    b.add_argument('--registry')
    b.add_argument('--pairing-meta', type=Path, help='folder with st_meta.csv and cnwtb_sc_to_spatial_mapping.csv')
    b.add_argument('--pairing-audit', type=Path, help='row_audit.csv of the 39-pair audit')
    args = ap.parse_args()
    if args.cmd == 'scan':
        scan(args.out, args.registry)
    else:
        build(args.prev, args.depth, args.extras, args.out, args.registry, args.pairing_meta, args.pairing_audit)


if __name__ == '__main__':
    main()
