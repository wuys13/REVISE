"""Build the ST x SC run plan: every ST h5ad on qz, its platform, technology, REVISE mode and chosen SC reference.

Inputs (copied read-only from qz into --src):
  spatial_data_landscape.xlsx          ST delivery landscape (platform, tissue, sampling site per high-confidence sample)
  st_scan.jsonl                        header scan of every ST h5ad (shape, counts check, coordinates, gene names)
  sc_scan.jsonl / sc_scan_rev.jsonl    obs scan of every SC reference (Level 1 / Level 2 coverage)
  delivered_reference_h5ad_meta.csv    SC reference metadata (cancer group, tissue, specimen type)
  st_meta.csv, cnwtb_sc_to_spatial_mapping.csv   collaborator pairing tables (same patient / same study)

Reference choice per ST, in order: same patient (st_meta) > same study (mapping) > same cancer group and same organ.
Within a tier, tumour tissue beats peritumoural/normal tissue, then the most complete annotation wins (at least 4 of 5 compartments, Level 1 fill tier
>= 80 % / >= 60 % / lower, compartments covered, Level 1 types, Level 1 / Level 2 fill, labelled cells). Immune-only libraries (< 1 % non-immune labelled cells) are never chosen.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd

IMMUNE = {'B', 'DC', 'Macro', 'Mast', 'NK', 'Plasma', 'T', 'Microglia', 'Mono', 'Neutrophil', 'pDC'}
LYMPHOID = {'T', 'NK', 'B', 'Plasma', 'ILC'}
MYELOID = {'Macro', 'Mono', 'DC', 'pDC', 'Mast', 'Neutrophil', 'Microglia'}
STROMAL = {'Fibroblast', 'Pericyte', 'SMC', 'Adipocyte', 'Myofibroblast', 'Stromal'}
VASCULAR = {'Vascular EC', 'Lymphatic EC', 'Endothelial', 'EC'}
MIN_CELLS = 1000
QZ_ST = '/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/raw_data/Real_application/cnwtb-record/spatial-cnwtb-record/h5ad/'
QZ_SC = '/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/data/REVISE_ref/'

# ST delivery folder -> SC cancer groups of the same cancer (the primary-site override below handles metastases)
ST_GROUPS = {
    'BC': ['BRCA'], 'CC': ['CESC'], 'CRC': ['COADREAD'], 'EC': ['ESCA'], 'GC': ['STAD'], 'Glioma': ['GBM'],
    'Liver_cancer': ['LIHC'], 'LUNG_VX': ['LUAD', 'LUSC', 'LUNG'], 'LUNG_Visium': ['LUAD', 'LUSC', 'LUNG'],
    'PCa': ['PRAD'], 'PDAC': ['PAAD'], 'RCC': ['KIRC', 'KIRP', 'KICH'], 'UCEC': ['UCEC'],
}
PRIMARY_GROUPS = {  # primary site recorded on a metastatic ST -> SC groups of that primary cancer
    'Colorectum': ['COADREAD'], 'Pancreas': ['PAAD'], 'Lung': ['LUAD', 'LUSC', 'LUNG'], 'Breast': ['BRCA'],
    'Kidney': ['KIRC', 'KIRP', 'KICH'], 'Melanoma': ['SKCM'], 'Stomach': ['STAD'], 'Esophagus': ['ESCA'],
}
GROUP_ORGAN = {'BRCA': 'breast', 'CESC': 'cervix', 'COADREAD': 'colorectum', 'ESCA': 'esophagus', 'STAD': 'stomach',
               'GBM': 'brain', 'LGG': 'brain', 'LIHC': 'liver', 'CHOL': 'liver', 'LUAD': 'lung', 'LUSC': 'lung',
               'LUNG': 'lung', 'PRAD': 'prostate', 'PAAD': 'pancreas', 'KIRC': 'kidney', 'KIRP': 'kidney',
               'KICH': 'kidney', 'UCEC': 'endometrium', 'SKCM': 'skin'}
ORGAN_WORDS = [  # first match wins; metastatic sites are listed before primary organs
    ('liver', r'liver|hepat|\bhcc\b|icca|cholangio|crlm|intrahepatic'),
    ('lymph_node', r'lymph'),
    ('peritoneum', r'periton|omentum|ascites'),
    ('brain', r'brain|glio|gbm|astrocyt|oligodend|cerebr|cortex|svz|subventricular|medulla|pons|thalam|spinal|frontal|temporal|parietal|occipital|midbrain|brainstem|corpus callosum'),
    ('bone', r'\bbone\b|bmet'),
    ('lung', r'lung|nsclc|luad|lusc|pleura|\blll\b|\blul\b'),
    ('breast', r'breast|mammary|brca|\bibc\b|tnbc|ductal carcinoma in situ'),
    ('colorectum', r'colo|rect|\bcrc\b|intestin|cecum|caecum'),
    ('stomach', r'gastr|stomach|stad'),
    ('esophagus', r'esophag|oesophag|esca|barrett'),
    ('pancreas', r'pancrea|pdac|ipmn'),
    ('prostate', r'prostat|crpc'),
    ('kidney', r'kidney|renal|rcc|nephr'),
    ('cervix', r'cervi'),
    ('endometrium', r'endometr|uter|myometr'),
    ('skin', r'skin|cutaneous|melanom'),
]
NOT_TISSUE = re.compile(r'\bpdo\b|organoid|cell line|panc1|gliomasphere|cdx|pdx|culture|hspc|hematopoietic|cerebrospinal|'
                        r't cells|tumor-infiltrating|infiltrating lymph|\btil\b|myeloid cells|car-t|sorted|pbmc|blood|decidua|tonsil|embryo|urine')


FALLBACK_GROUPS = {'GBM': ['LGG'], 'LIHC': ['CHOL']}  # glioma grade is not recorded on the ST side: GBM first, LGG only if no GBM reference fits


def norm_patient(x) -> set:
    s = str(x or '').strip().lower()
    if not s or s in ('nan', 'mix'):
        return set()
    out = set()
    for v in (s, s.split('-')[0]):
        v = re.sub(r'^patient', 'p', v)
        v = re.sub(r'[^a-z0-9]', '', v)
        v = re.sub(r'^cid', '', v)
        if v:
            out.add(v)
    return out


def organ_of(text, default=None):
    t = str(text or '').lower()
    for organ, pattern in ORGAN_WORDS:
        if re.search(pattern, t):
            return organ
    return default


def compartments(counts: dict) -> dict:
    total = sum(counts.values()) or 1
    share = lambda labels: sum(v for k, v in counts.items() if k in labels) / total
    other = sum(v for k, v in counts.items() if k not in IMMUNE | STROMAL | VASCULAR) / total
    parts = {'parenchymal': other, 'lymphoid': share(LYMPHOID), 'myeloid': share(MYELOID),
             'stromal': share(STROMAL), 'vascular': share(VASCULAR)}
    return {k: v >= 0.01 for k, v in parts.items()} | {'nonimmune': 1 - share(IMMUNE)}


def load_sc(src: Path) -> pd.DataFrame:
    rows = {}
    for name in ('sc_scan.jsonl', 'sc_scan_rev.jsonl'):
        for line in (src / name).read_text().splitlines():
            r = json.loads(line)
            if 'error' not in r and 'Level 1' in r:
                rows[r['file']] = r
    meta = pd.read_csv(src / 'delivered_reference_h5ad_meta.csv').set_index('relative_path')
    out = []
    for path, r in rows.items():
        if path not in meta.index:
            continue
        m = meta.loc[path]
        l1, l2 = r['Level 1'], r.get('Level 2', {'filled': 0, 'n_types': 0})
        comp = compartments(l1['counts'])
        labelled = int(round(r['shape'][0] * l1['filled']))
        group = m.cancer_group
        tissue = str(m.tissue)
        organ = organ_of(tissue, GROUP_ORGAN.get(group))
        if organ_of(tissue) is None and m.specimen_type == 'metastasis':
            organ = None  # metastasis without a named site cannot count as the primary organ
        out.append(dict(
            sc_id=m.sample_id, sc_path=QZ_SC + path, sc_cancer_group=group, sc_cohort=m.cohort_id,
            sc_original_id=m.original_sample_id, sc_patient=m.patient_id, sc_tissue=tissue, sc_specimen=m.specimen_type,
            sc_organ=organ, sc_organ_inferred=organ_of(tissue) is None, sc_tissue_ok=not NOT_TISSUE.search(tissue.lower()),
            sc_cells=r['shape'][0], sc_labelled=labelled, sc_l1_filled=l1['filled'], sc_l1_types=l1['n_types'],
            sc_l1_labels='|'.join(sorted(l1['counts'])), sc_l2_filled=l2['filled'], sc_l2_types=l2['n_types'],
            sc_compartments=sum(comp[k] for k in ('parenchymal', 'lymphoid', 'myeloid', 'stromal', 'vascular')),
            sc_missing='|'.join(k for k in ('parenchymal', 'lymphoid', 'myeloid', 'stromal', 'vascular') if not comp[k]),
            sc_nonimmune=round(comp['nonimmune'], 4), sc_immune_only=comp['nonimmune'] < 0.01,
            sc_fill_tier=2 if l1['filled'] >= 0.8 else 1 if l1['filled'] >= 0.6 else 0,
            sc_tumor_tissue=not re.search(r'peritumou?r|para-?tumou?r|non-?tumou?r|normal|adjacent|surround', tissue.lower())))
    return pd.DataFrame(out)


def classify_st(r: dict, platform: str | None) -> dict:
    n_obs, n_vars = r['shape']
    head = ' '.join(r.get('obs_names_head', []))
    var_head = r.get('var_head', [])
    mouse = bool(var_head) and sum(v[:1].isupper() and v[1:].islower() for v in var_head if len(v) > 1) >= 3
    sf = next(iter(r.get('scalefactors', {}).values()), {})
    nn = r.get('nn_median')
    bin_um = None
    m = re.search(r'(\d{3})um', head)
    if m:
        bin_um = int(m.group(1))
    elif 'microns_per_pixel' in sf and nn:
        bin_um = round(nn * sf['microns_per_pixel'], 1)
    names = r.get('obs_names_head', [])
    visium_barcodes = bool(names) and all(re.search(r'[ACGT]{16}-\d', n) for n in names)
    legacy_st = bool(names) and all(re.fullmatch(r'\d+x\d+', n) for n in names)
    if bin_um or re.search(r's_0\d\dum', head):
        observed = 'Visium HD'
    elif legacy_st:
        observed = 'Spatial Transcriptomics (legacy array)'
    elif visium_barcodes:
        observed = 'Visium'
    elif n_vars <= 6000:
        observed = 'Xenium'
    else:
        observed = None
    plat = platform or observed or 'Visium'
    note = ''
    if platform and observed and observed != platform and platform != 'Stereo-seq':
        note = f'景观表标为 {platform}，文件内容为 {observed}（按文件判断）'
        plat = observed
    if plat == 'Visium':
        tech = ('Visium poly-A 3\' whole transcriptome (55 µm spots)' if n_vars >= 30000 else
                'Visium FFPE / CytAssist probe panel (55 µm spots)' if 15000 <= n_vars < 22000 else
                f'Visium (55 µm spots; {n_vars} genes kept)')
        mode, route = 'sST', 'sc-SVC (sr mode)'
    elif plat == 'Visium HD':
        tech = f'Visium HD probe panel, {bin_um} µm bins' if bin_um else 'Visium HD probe panel (bin size not recorded)'
        mode, route = 'hST', 'sp-SVC'
    elif plat == 'Spatial Transcriptomics (legacy array)':
        tech = 'Spatial Transcriptomics legacy array (100 µm spots, 200 µm pitch)'
        mode, route = 'sST', 'sc-SVC (sr mode)'
    elif plat == 'Stereo-seq':
        b = re.search(r'bin(\d+)', head + ' ' + r['file'], re.I)
        if b:
            bin_um = int(b.group(1)) * 0.5  # one DNB = 0.5 µm
        size = f'bin{b.group(1)}' if b else 'bin size not recorded'
        cellbin = 'cellbin' in head.lower()
        tech = f'Stereo-seq DNB array ({"cell bins" if cellbin else size})'
        mode, route = ('iST', 'sc-SVC (cluster mode)') if cellbin else ('hST', 'sp-SVC')
    elif plat == 'Xenium':
        tech = f'Xenium in situ imaging ({n_vars}-gene panel, segmented cells)'
        mode, route = 'iST', 'sc-SVC (cluster mode)'
    else:
        tech, mode, route = plat, '', ''
    issues = []
    if mouse:
        issues.append('mouse genes')
    if not r.get('x_integer'):
        issues.append('X is not raw counts')
    if 'spatial' not in r.get('obsm', []):
        issues.append('no obsm["spatial"]')
    if (r.get('var_ensembl_frac') or 0) > 0.5:
        issues.append('Ensembl gene IDs')
    if mode == 'hST' and not bin_um and plat == 'Stereo-seq':
        issues.append('coordinates are bin indices; bin size (µm) is not recorded')
    if nn is not None and nn == 0:
        issues.append('many spots share identical coordinates (several sections merged into one file?)')
    return dict(platform=plat, technology=tech, mode=mode, route=route, n_spots=n_obs, n_genes=n_vars,
                bin_um=bin_um, nn_spacing=nn, st_issues='; '.join(issues), species='mouse' if mouse else 'human',
                platform_note=note)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--src', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    src = args.src
    land = pd.read_excel(src / 'spatial_data_landscape.xlsx', sheet_name='sample_landscape')
    land['key'] = land.h5ad_path.str.replace('\\', '/').str.split('/').str[-2:].str.join('/')
    land = land.set_index('key')
    scan = [json.loads(l) for l in (src / 'st_scan.jsonl').read_text().splitlines()]
    sc = load_sc(src)
    sc['sc_comp_ok'] = sc.sc_compartments >= 4  # brain tissue carries few stromal cells, so 4 of 5 counts as complete
    usable = sc[~sc.sc_immune_only & sc.sc_tissue_ok & (sc.sc_labelled >= MIN_CELLS)]
    st_meta = pd.read_csv(src / 'st_meta.csv')
    patient_sc = dict(zip(st_meta.st_h5ad_file, st_meta.evaluation_sc_id))
    mapping = pd.read_csv(src / 'cnwtb_sc_to_spatial_mapping.csv')
    study_sc = mapping[mapping.st_cohort_id.notna()].groupby('st_cohort_id').sc_sample_id.apply(set).to_dict()
    sc_patient = dict(zip(mapping.sc_sample_id, mapping.sc_patient_id))
    rank_cols = ['sc_tumor_tissue', 'sc_comp_ok', 'sc_fill_tier', 'sc_compartments', 'sc_l1_types', 'sc_l1_filled', 'sc_l2_filled', 'sc_labelled']

    seen, rows = {}, []
    for r in scan:
        key = r['file']
        folder, fname = key.split('/')
        parts = fname[:-5].split('__')
        lr = land.loc[key] if key in land.index else None
        row = dict(st_file=key, st_path=QZ_ST + key, st_folder=folder,
                   cohort=lr['cohort'] if lr is not None else (parts[1] if len(parts) > 2 else ''),
                   sample=lr['sample'] if lr is not None else parts[-1], in_landscape=lr is not None)
        if 'error' in r:
            rows.append(row | dict(status='不可运行', reason=f'h5ad unreadable: {r["error"]}'))
            continue
        row |= classify_st(r, lr['platform'] if lr is not None else None)
        sig = (tuple(r['shape']), tuple(r.get('obs_names_head', [])), tuple(r.get('xy_min', [])), tuple(r.get('xy_max', [])))
        row['duplicate_of'] = seen.get(sig, '')
        seen.setdefault(sig, key)
        if lr is not None:
            row |= dict(tissue_type=lr['tissue_type'], tumor_type=lr['tumor_type'], primary_site=lr['primary_site'],
                        sampling_site=lr['sampling_site'])
        primary = row.get('primary_site') if isinstance(row.get('primary_site'), str) else None
        groups = ST_GROUPS[folder]
        if row.get('tumor_type') == 'Metastatic' and primary in PRIMARY_GROUPS:
            groups = PRIMARY_GROUPS[primary]
        default_organ = GROUP_ORGAN[ST_GROUPS[folder][0]]
        organ = organ_of(row.get('sampling_site'), None) or organ_of(primary, None) or default_organ
        row |= dict(sc_groups_allowed='|'.join(groups), st_organ=organ)
        # tier 1: same patient; tier 2: same study; tier 3: same cancer group and organ
        pick, tier = None, ''
        sid = patient_sc.get(fname)
        if sid is not None and sid in set(usable.sc_id):
            pick, tier = usable[usable.sc_id == sid].iloc[0], '同病人'
        study = usable[usable.sc_id.isin(study_sc.get(row['cohort'], set())) & (usable.sc_organ == organ)]
        st_patient = norm_patient(lr['patient_id']) if lr is not None else set()
        if pick is None and st_patient:
            cand = study[[bool(norm_patient(sc_patient.get(i)) & st_patient) for i in study.sc_id]]
            if len(cand):
                pick, tier = cand.sort_values(rank_cols, ascending=False).iloc[0], '同病人'
        if pick is None:
            cand = study
            if len(cand):
                pick, tier = cand.sort_values(rank_cols, ascending=False).iloc[0], '同研究'
        for gs in [groups] + [FALLBACK_GROUPS[g] for g in groups if g in FALLBACK_GROUPS]:
            if pick is not None:
                break
            cand = usable[usable.sc_cancer_group.isin(gs) & (usable.sc_organ == organ)]
            if len(cand):
                pick, tier = cand.sort_values(rank_cols, ascending=False).iloc[0], '同癌种同组织'
                groups = gs
        pool = usable[usable.sc_cancer_group.isin(groups) & (usable.sc_organ == organ)].sort_values(rank_cols, ascending=False)
        row['sc_candidates_same_cancer_organ'] = len(pool)
        row['sc_alternatives'] = '|'.join(pool.sc_id[pool.sc_id != (pick['sc_id'] if pick is not None else None)].head(3))
        if pick is not None:
            row |= {k: pick[k] for k in ['sc_id', 'sc_path', 'sc_cancer_group', 'sc_tissue', 'sc_organ', 'sc_specimen',
                                         'sc_cells', 'sc_labelled', 'sc_l1_types', 'sc_l1_labels', 'sc_l1_filled',
                                         'sc_l2_types', 'sc_l2_filled', 'sc_compartments', 'sc_missing']}
            row['match_tier'] = tier
            if sid is not None and tier != '同病人':
                row['match_note'] = f'st_meta 同病人参考 {sid} 不可用（纯免疫库或注释细胞不足）'
        issues = [x for x in [row.get('st_issues')] if x]
        if row['duplicate_of']:
            status, reason = '重复', f'与 {row["duplicate_of"]} 内容相同'
        elif row.get('species') == 'mouse':
            status, reason = '不可运行', '小鼠样本，无同物种 SC 参考'
        elif pick is None:
            status, reason = '不可运行', f'没有同癌种（{row["sc_groups_allowed"]}）且同组织（{organ}）的可用 SC 参考'
        elif issues:
            status, reason = '需处理', '; '.join(issues)
        else:
            status, reason = '可运行', ''
        if status == '可运行' and not row['in_landscape']:
            status, reason = '可运行（未入高置信主体表）', '样本未进入 spatial_data_landscape 主体表，来源或部位置信度不足'
        if row.get('species') == 'mouse':
            row = {k: v for k, v in row.items() if not k.startswith('sc_') and k not in ('match_tier', 'match_note')}
        rows.append(row | dict(status=status, reason=reason))

    plan = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    plan.to_csv(args.out / 'st_sc_run_plan.csv', index=False)
    sc.to_csv(args.out / 'sc_reference_annotation.csv', index=False)
    write_excel(plan, args.out / 'st_sc_run_plan.xlsx')
    print(plan.status.value_counts().to_string())
    print(pd.crosstab([plan['platform'], plan['mode']], plan['status']).to_string())


HEADERS = {
    'status': '状态', 'reason': '原因', 'st_folder': 'ST目录', 'cohort': '队列', 'sample': '样本', 'st_file': 'ST文件',
    'platform': '测序平台', 'technology': '测序技术', 'mode': '重建模式', 'route': 'REVISE路由', 'n_spots': 'spot/bin数',
    'n_genes': '基因数', 'bin_um': 'bin大小(µm)', 'tissue_type': '组织类型', 'tumor_type': '肿瘤类型', 'primary_site': '原发部位',
    'sampling_site': '取样部位', 'st_organ': '取样器官', 'sc_groups_allowed': '允许的SC癌种', 'match_tier': 'SC匹配级别',
    'sc_id': 'SC参考', 'sc_cancer_group': 'SC癌种', 'sc_tissue': 'SC组织', 'sc_cells': 'SC细胞数', 'sc_l1_types': 'Level1类型数',
    'sc_l1_labels': 'Level1标签', 'sc_l1_filled': 'Level1填充率', 'sc_l2_types': 'Level2类型数', 'sc_l2_filled': 'Level2填充率',
    'sc_compartments': '覆盖大类数(5)', 'sc_missing': '缺失大类', 'sc_alternatives': '备选SC(前3)',
    'sc_candidates_same_cancer_organ': '同癌种同组织候选数', 'match_note': '匹配备注', 'platform_note': '平台备注',
    'in_landscape': '在高置信主体表', 'duplicate_of': '重复于', 'species': '物种', 'st_path': 'ST路径(qz)', 'sc_path': 'SC路径(qz)',
}


def write_excel(plan: pd.DataFrame, path: Path) -> None:
    detail = plan[[c for c in HEADERS if c in plan]].rename(columns=HEADERS)
    keep = plan[~plan.status.isin(['重复'])]
    summary = (keep.groupby(['st_folder', 'platform', 'technology', 'mode', 'sc_cancer_group', 'sc_id', 'match_tier'], dropna=False)
               .agg(ST数=('st_file', 'size'), 可运行=('status', lambda s: s.str.startswith('可运行').sum()))
               .reset_index().rename(columns=HEADERS))
    status = pd.crosstab([keep['st_folder'], keep['platform'], keep['mode']], keep['status']).reset_index().rename(columns=HEADERS)
    with pd.ExcelWriter(path) as xw:
        status.to_excel(xw, sheet_name='按癌种平台统计', index=False)
        summary.to_excel(xw, sheet_name='按参考汇总', index=False)
        detail.to_excel(xw, sheet_name='逐张ST明细', index=False)


if __name__ == '__main__':
    main()
