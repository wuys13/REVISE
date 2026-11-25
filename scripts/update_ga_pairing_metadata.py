#!/usr/bin/env python3
"""Build a derived report from an audited metadata snapshot and saved GA results.

Does not run GA or mutate the original run/source metadata. Existing patient-level
positive definition is retained; registered benchmark pairs are marked separately.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
from datetime import datetime, timezone

import pandas as pd
import ga_pairing as ga


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-run', type=Path, required=True)
    parser.add_argument('--audit', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    src, audit, out = args.source_run.resolve(), args.audit.resolve(), args.out.resolve()
    if out.exists():
        raise FileExistsError(out)
    evidence = json.loads((audit / 'evidence.json').read_text())
    source = evidence['source']
    paired = ga.read_csv(audit / 'cnwtb_paired_sc_st_slice_pairs.csv')
    mapping = ga.read_csv(audit / 'cnwtb_sc_to_spatial_mapping.csv')
    oldst = ga.read_csv(src / 'st_meta.csv').set_index('st_id')
    oldsc = ga.read_csv(src / 'sc_meta.csv').set_index('sc_id')
    oldpairs = ga.read_csv(src / 'pair_results.csv').set_index('pair_id')
    oldrun = json.loads((src / 'run.json').read_text())
    source_meta = evidence['h5_metadata']
    st_rows, sc_rows = [], []
    for r in paired.itertuples():
        sid = Path(r.st_h5ad_full_path).stem
        tissue = r.st_tissue_type
        tissue_source = '新版配对表'
        if not tissue:
            values = source_meta['files'][r.st_h5ad_full_path].get('Tissue_type', {})
            if len(values) == 1:
                tissue = next(iter(values))
                tissue_source = r.st_h5ad_full_path + '#obs/Tissue_type（只读补证）'
            elif sid in oldst.index:
                tissue = oldst.loc[sid, 'tissue']
                entries = [x for x in oldrun.get('meta_changes', []) if x.get('st') == Path(r.st_h5ad_full_path).name and x.get('field') == 'st_tissue_type']
                if not entries or entries[0]['value'] != tissue:
                    raise ValueError(f'Missing tissue evidence: {sid}')
                tissue_source = entries[0]['source'] + '（历史证据）'
            else:
                raise ValueError(f'Unknown tissue: {sid}')
        st_rows.append(dict(st_id=sid, sample=r.st_sample_id, patient=r.st_patient_id,
                            matched_patient=r.sc_patient_id, cohort=r.st_cohort_id, sc_cohort=r.sc_cohort_id,
                            cancer=r.sc_tcga_cancer_group, tissue=tissue, state=ga.state(tissue),
                            platform=r.st_platform, mode='sST', path=r.st_h5ad_full_path,
                            tissue_source=tissue_source, pairing_notes=r.pairing_notes,
                            registered_sc_id=r.sc_sample_id))
    groups = set(paired.sc_tcga_cancer_group)
    for r in mapping[mapping.sc_tcga_cancer_group.isin(groups)].itertuples():
        sc_rows.append(dict(sc_id=r.sc_sample_id, patient=r.sc_patient_id, cohort=r.sc_cohort_id,
                            cancer=r.sc_tcga_cancer_group, tissue=r.sc_specimen_type, state=ga.state(r.sc_specimen_type),
                            path=r.sc_revise_ref_path, pairing_notes=r.pairing_notes))
    sts = pd.DataFrame(st_rows).sort_values(['cancer','cohort','patient','st_id']).reset_index(drop=True)
    refs = pd.DataFrame(sc_rows).sort_values(['cancer','cohort','patient','sc_id']).reset_index(drop=True)
    assert sts.st_id.is_unique and refs.sc_id.is_unique
    direct = {(Path(r.st_h5ad_full_path).stem, r.sc_sample_id) for r in paired.itertuples()
              if str(r.is_direct_slice_match).lower() == 'true' or r.pairing_relation == 'direct_same_slice'}
    rows = []
    for st in sts.itertuples():
        for sc in refs.itertuples():
            pid = st.st_id + '--' + sc.sc_id
            same_patient = bool(sc.patient) and sc.cohort == st.sc_cohort and sc.patient == st.matched_patient
            same_state = bool(st.state) and st.state == sc.state
            relation = ('same_patient_same_sample' if (st.st_id, sc.sc_id) in direct else
                        'same_patient_same_state' if same_patient and same_state else
                        'same_patient_cross_state' if same_patient else 'other_patient')
            reason = ('cross_cancer_or_organ' if st.cancer != sc.cancer else
                      'unknown_tissue_state' if not st.state or not sc.state else
                      'cross_tissue_state' if not same_state else
                      'missing_SC' if not source_meta['candidate_paths'][sc.sc_id]['exists'] else '')
            row = dict(pair_id=pid, st_id=st.st_id, sc_id=sc.sc_id, phase=1 if st.sc_cohort == sc.cohort else 2,
                       relation=relation, matched=same_patient and same_state, registered_pair=sc.sc_id == st.registered_sc_id,
                       status='excluded' if reason else 'pending', reason=reason or 'not_computed_in_source_run')
            if not reason and pid in oldpairs.index and oldpairs.loc[pid, 'status'] == 'success':
                previous = oldpairs.loc[pid].to_dict()
                # Preserve historical measurement provenance even where metadata paths changed.
                previous.update(row)
                previous.update(status='success', reason='', result_source_run=str(src),
                                original_st_input_identity=oldst.loc[st.st_id, 'input_identity'],
                                original_sc_input_identity=oldsc.loc[sc.sc_id, 'input_identity'])
                row = previous
            rows.append(row)
    pairs = pd.DataFrame(rows)
    out.mkdir(parents=True)
    (out / 'unit_metrics').mkdir()
    for p in pairs[pairs.status == 'success'].itertuples():
        unit = src / 'unit_metrics' / (p.pair_id + '.csv.gz')
        if not unit.is_file():
            raise FileNotFoundError(unit)
        os.link(unit, out / 'unit_metrics' / unit.name)
    for name, frame in [('st_meta.csv', sts), ('sc_meta.csv', refs), ('pair_results.csv', pairs)]:
        ga.write_csv(frame, out / name)
    counts = pairs.status.value_counts().to_dict()
    run = dict(created=datetime.now(timezone.utc).isoformat(), status='metadata_updated_partial',
               artifact_type='derived_metadata_view', source_run=str(src),
               source_run_finished=oldrun['finished'], commit=oldrun['commit'],
               interpreter=sys.executable, config=oldrun['config'], n_st=len(sts), n_sc=len(refs),
               counts=counts, source_tables=source['identities'], audit_path=str(audit),
               update_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               metadata_update=dict(
                   description=f'采用2026-10-17核查的metadata：39份ST、131份SC候选。保留{counts.get("success",0)}个历史GA结果，{counts.get("pending",0)}个新增配对尚未计算。14份ST的缺失组织状态依据H5AD或历史landscape记录补证，仅写入本报告快照。',
                   limitations='彩色边框表示配对关系；患者汇总采用“同患者且同状态”定义。仅两个目标样本改为GBM，其他37条LGG记录按现有癌种规则退出候选；候选范围变化后的汇总不能直接与旧版比较。CID4465的Level 1完整，Level 2有308个空值且无Level 3。临床说明来自交付metadata，未独立核实原文。全局交付表患者ID尚未完全同步。'),
               verification_scope='Metadata-only derived view; numerical values reaggregated from historical unit files; no GA rerun or current expression-matrix identity claim')
    ga.write_json(run, out / 'run.json')
    result = ga.aggregate(out)
    (out / 'source_metadata').mkdir()
    for name in source['tables']:
        shutil.copy2(audit / name, out / 'source_metadata' / name)
    print(json.dumps(dict(output=str(out), counts=counts, registered=int(pairs.registered_pair.sum()),
                          registered_success=int(((pairs.status=='success') & pairs.registered_pair).sum())),ensure_ascii=False))


if __name__ == '__main__':
    main()
