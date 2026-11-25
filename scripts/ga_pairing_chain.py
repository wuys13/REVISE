#!/usr/bin/env python3
"""Our pairing chain on top of the collaborator's master metadata.

The master tables under MASTER (qz notebook jyf-h800) are the only metadata of record; they are
fetched read-only, copied byte for byte and never edited. Everything we add on top is recomputed
in memory at every run and lives only in the run's report_data.json, never in a second meta file:
1. candidates: references whose labelled non-immune cells are < 1% are removed (probe label counts);
2. positives: E-MTAB-13530 tumour ST use the same patient's CD235a- tumour library (SDRF evidence);
   all other ST keep the master's evaluation_sc_id;
3. the evaluation set is the master's benchmark_track == tumor_delivery.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
from pathlib import Path
import runpy
import time
from types import SimpleNamespace

import numpy as np
import pandas as pd

MASTER = '/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/data/REVISE_ref'
FILES = ('st_meta.csv', 'cnwtb_paired_sc_st_slice_pairs.csv', 'delivered_reference_h5ad_meta.csv')
NOTEBOOK = 'jyf-h800'
QZ_PYTHON = '/opt/miniconda3/bin/python3'       # the interpreter that has the qz client libraries
CHUNK = 524288
IMMUNE = {'B', 'DC', 'Macro', 'Mast', 'NK', 'Plasma', 'T', 'Microglia'}
THRESHOLD = 0.01
REVISED_COHORT = ('E-MTAB-13530', 'E-MTAB-13526')
RULES = [
    '主表：合作方 REVISE_ref 目录下的 st_meta.csv、cnwtb_paired_sc_st_slice_pairs.csv、delivered_reference_h5ad_meta.csv，每次运行经 qz 只读抓取并记录 sha256；我们不修改主表，也不另存派生 meta，下面的规则每次运行在内存里重新推导。',
    '评测集：主表 benchmark_track 为 tumor_delivery 的 ST 进入分母候选；evaluation_control 的 ST 只在页面上展示。',
    '候选：已标注细胞中非免疫细胞（上皮、成纤维、内皮、胶质等）占比 < 1% 的 reference 视为纯免疫，移出所有候选池；免疫标签为 B、DC、Macro、Mast、NK、Plasma、T、Microglia。',
    '正例：E-MTAB-13530 肿瘤 ST 改用同一患者的 CD235a− 肿瘤文库。公开 SDRF 与实验流程显示，SC 的 T1/T2 是同一份肿瘤消化液分出的 CD45+ / CD235a− 文库，ST 的 T1/T2 是相邻冷冻切片，二者不存在切片级一一对应；主表的 direct_same_slice 标记不成立，同患者、同标本的对应关系成立。',
    '其他 ST 保留主表的 evaluation_sc_id。正例被移出候选、或没有同患者 CD235a− 文库的 ST 不进入分母。',
    '分数、排名方式（并列最小名次）与 TopK 定义不变，均由已保存的逐 spot 结果聚合值重新排名；未重跑 GA。',
]


def fetch_master(out: Path, qz: Path, notebook: str = NOTEBOOK) -> dict:
    """Copy the master tables from the notebook byte for byte (read-only on the remote) and record their fingerprints."""
    out.mkdir(parents=True)                       # fails when the directory exists: a fetched copy is never overwritten
    ns = runpy.run_path(str(qz))
    _, bridge, nb = ns['_open_notebook'](SimpleNamespace(notebook=notebook, base_url=None))
    nid = nb['notebook_id']
    files = {}
    for name in FILES:
        remote = f'{MASTER}/{name}'
        code = (f"import hashlib,json,os\ns=os.stat({remote!r})\n"
                f"print(json.dumps(dict(size=s.st_size,mtime_ns=s.st_mtime_ns,sha256=hashlib.sha256(open({remote!r},'rb').read()).hexdigest())))")
        info = json.loads(bridge.run(nid, code, timeout=60, retry=False).strip())
        data = b''
        for offset in range(0, info['size'], CHUNK):
            code = f"import base64\nwith open({remote!r},'rb') as f:\n f.seek({offset})\n print(base64.b64encode(f.read({CHUNK})).decode())"
            data += base64.b64decode(bridge.run(nid, code, timeout=60, retry=False).strip())
        if hashlib.sha256(data).hexdigest() != info['sha256'] or len(data) != info['size']:
            raise ValueError(f'fetched copy of {remote} does not match the remote fingerprint')
        (out / name).write_bytes(data)
        files[name] = dict(remote=remote, **info)
    master = dict(fetched_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'), notebook=notebook, remote_dir=MASTER, files=files,
                  note='合作方主表的只读逐字节副本，不要编辑；我们的派生表只存在于 ../report_data.json。')
    (out / 'master.json').write_text(json.dumps(master, ensure_ascii=False, indent=2) + '\n')
    return master


def load_master(folder: Path) -> dict[str, pd.DataFrame]:
    return {name: pd.read_csv(folder / name, dtype=str, keep_default_na=False) for name in FILES}


def nonimmune_fraction(npz_path) -> float:
    """Share of labelled cells (Level 1, '<blank>' dropped) that carry a non-immune label."""
    probe = np.load(npz_path, allow_pickle=True)
    groups, n_cells = probe['groups'].astype(str), probe['n_cells'].astype(float)
    labelled = groups != '<blank>'
    return float(n_cells[labelled & ~np.isin(groups, sorted(IMMUNE))].sum() / n_cells[labelled].sum())


def revised_targets(sts, refs, sdrf, excluded):
    rows = []
    patient = refs.set_index('sc_id').patient
    for st in sts.itertuples():
        target, rule = st.meta_evaluation_sc_id, 'registered'
        if st.cohort == REVISED_COHORT[0] and st.benchmark_track == 'tumor_delivery':
            libraries = [s for s in refs.sc_id if s.startswith(REVISED_COHORT[1] + '_') and patient[s] == st.matched_patient
                         and sdrf.get(s, {}).get('sc', {}).get('Characteristics[sampling site]') == 'tumor'
                         and sdrf.get(s, {}).get('sc', {}).get('Characteristics[FACS]') == 'CD235a-']
            if len(libraries) > 1:
                raise ValueError(f'ambiguous CD235a- library for {st.st_id}: {libraries}')
            target, rule = (libraries[0], 'same_patient_cd235a_library') if libraries else (None, 'no_same_patient_cd235a_library')
        if target in excluded:
            rule = rule + '_immune_only'
        rows.append(dict(st_id=st.st_id, meta_evaluation_sc_id=st.meta_evaluation_sc_id, evaluation_sc_id=target, target_rule=rule))
    return pd.DataFrame(rows)


def revise_pairs(pairs, targets, excluded):
    pairs = pairs.drop(columns=[c for c in pairs if '_rank_' in c])
    target = pairs.st_id.map(targets.set_index('st_id').evaluation_sc_id)
    gone = pairs.sc_id.isin(excluded) & pairs.status.eq('success')
    pairs.loc[gone, ['status', 'reason']] = ['excluded', 'immune_only_reference']
    moved = pairs.sc_id.eq(target) & pairs.sc_id.ne(pairs.st_id.map(targets.set_index('st_id').meta_evaluation_sc_id))
    pairs.loc[moved, 'relation'] = 'revised_target'
    return pairs


def derive(master, frozen_sc_ids, probe_sc_dir, sdrf):
    """Map the master tables onto the chain's tables for the references that have frozen GA results."""
    st, paired, delivered = (master[n] for n in FILES)
    stem = lambda s: s.map(lambda p: Path(p).stem)  # noqa: E731
    sts = pd.DataFrame(dict(st_id=stem(st.st_h5ad_full_path), sample=st.st_sample_id, cohort=st.st_cohort_id, cancer=st.cancer_group,
                            benchmark_track=st.benchmark_track, meta_evaluation_sc_id=st.evaluation_sc_id))
    link = paired.assign(st_id=stem(paired.st_h5ad_full_path)).drop_duplicates('st_id').set_index('st_id')
    sts = sts.assign(sc_cohort=sts.st_id.map(link.sc_cohort_id), patient=sts.st_id.map(link.st_patient_id), matched_patient=sts.st_id.map(link.sc_patient_id))
    rows = delivered.set_index('sample_id').reindex(list(frozen_sc_ids))
    refs = pd.DataFrame(dict(sc_id=rows.index, patient=rows.patient_id.to_numpy(), cohort=rows.cohort_id.to_numpy()))
    refs['cancer'] = refs.cohort.map(sts.drop_duplicates('sc_cohort').set_index('sc_cohort').cancer)
    refs['nonimmune_fraction'] = [nonimmune_fraction(Path(probe_sc_dir) / f'{s}.npz') for s in refs.sc_id]
    refs['immune_only'] = refs.nonimmune_fraction < THRESHOLD
    if not sts.st_id.is_unique or sts.isna().any().any() or refs.isna().any().any():
        raise ValueError('master tables do not cover every ST or frozen reference')
    targets = revised_targets(sts, refs, sdrf, set(refs.sc_id[refs.immune_only]))
    sts = sts.merge(targets, on=['st_id', 'meta_evaluation_sc_id'])
    sts['registered_sc_id'] = sts.evaluation_sc_id.fillna(sts.meta_evaluation_sc_id)   # the column evaluate() consumes
    return sts, refs, targets


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('action', choices=['fetch'])
    ap.add_argument('--qz', type=Path, required=True, help='qz-runner script; credentials come from DSW_SKILL_MASTER')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--notebook', default=NOTEBOOK)
    args = ap.parse_args()
    master = fetch_master(args.out, args.qz, args.notebook)
    print(json.dumps({n: f['sha256'][:12] for n, f in master['files'].items()}))


if __name__ == '__main__':
    main()
