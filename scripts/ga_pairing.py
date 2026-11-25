#!/usr/bin/env python3
"""CNWTB GA-only pairing experiment; source H5ADs are always read-only.

prepare updates the two source metadata CSVs (with backups), run resumes a fixed
experiment, and aggregate reads saved unit metrics without importing the GA host.
"""
from __future__ import annotations

import argparse
import csv
import copy
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
METRICS = ("confidence", "certainty", "margin")
DEFAULT_DATA = Path('/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/data/REVISE_ref')
DEFAULT_LANDSCAPE = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/raw_data/Real_application/cnwtb-record/spatial-cnwtb-record/spatial_data_landscape.xlsx')


def read_csv(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def write_csv(frame, path, *, index=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    frame.to_csv(tmp, index=index, compression='gzip' if str(path).endswith('.gz') else None)
    os.replace(tmp, path)


def write_json(value, path):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n')
    os.replace(tmp, path)


def identity(path):
    path = Path(path)
    try:
        s = path.stat()
        return {'path': str(path.resolve()), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns}
    except FileNotFoundError:
        return {'path': str(path), 'missing': True}


def code_identity():
    # Hash small code/config files, never scan large H5AD contents per candidate.
    h = hashlib.sha256()
    paths = list((ROOT / 'revise').rglob('*.py')) + list((ROOT / 'revise/config').rglob('*.yaml'))
    paths += [Path(__file__), ROOT / 'scripts/ga_pairing_report.html', ROOT / 'configs/application/Visium.yaml']
    experiment_script = ROOT / 'scripts/ga_platform_off.py'
    if experiment_script.exists():
        paths.append(experiment_script)
    for name in ['ga_reference_update.py', 'ga_reference_update_report.html']:
        path = ROOT / 'scripts' / name
        if path.exists():
            paths.append(path)
    for path in sorted(set(paths)):
        h.update(str(path.relative_to(ROOT)).encode())
        h.update(path.read_bytes())
    return h.hexdigest()


def state(value):
    value = str(value).strip().lower()
    if value in {'tumor', 'in_vivo_tumor'}:
        return 'tumor'
    if value in {'normal', 'adjacent', 'adjacent_normal'}:
        return 'non_tumor'
    return ''


def landscape_tissues(path):
    ns = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    found = {}
    with zipfile.ZipFile(path) as z:
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            shared = [''.join(n.itertext()) for n in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        tree = ET.fromstring(z.read('xl/worksheets/sheet2.xml'))
        for row in tree.findall('.//s:row', ns):
            values = {}
            for cell in row.findall('s:c', ns):
                col = ''.join(c for c in cell.attrib['r'] if c.isalpha())
                v = cell.find('s:v', ns)
                text = v.text if v is not None else ''.join(cell.itertext())
                if cell.attrib.get('t') == 's':
                    text = shared[int(text)]
                values[col] = text or ''
            if values.get('AE', '').endswith('.h5ad') and values.get('M'):
                key = values['AE']
                item = (values['M'], f'{path}#sheet2!M{row.attrib["r"]}')
                if key in found and found[key][0] != item[0]:
                    raise ValueError(f'Conflicting tissue metadata: {key}')
                found[key] = item
    return found


def h5_tissue(path):
    import h5py
    with h5py.File(path, 'r') as f:
        x = f['obs/Tissue_type']
        if isinstance(x, h5py.Group):
            codes = x['codes'][:]
            values = x['categories'].asstr()[:][np.unique(codes[codes >= 0])]
        else:
            values = np.unique(x.asstr()[:])
    if len(values) != 1 or not state(values[0]):
        raise ValueError(f'Ambiguous Tissue_type: {path}: {values}')
    return str(values[0]), f'{path}#obs/Tissue_type'


def reconcile_metadata(data, landscape, backup):
    paths = [data / 'cnwtb_paired_sc_st_slice_pairs.csv', data / 'cnwtb_sc_to_spatial_mapping.csv']
    paired, mapping = [read_csv(p) for p in paths]
    lookup = {}
    for p in data.glob('*/*.h5ad'):
        lookup.setdefault(p.name, []).append(p)
    evidence = landscape_tissues(landscape)
    paired['st_tissue_type_source'] = paired.get('st_tissue_type_source', '')
    changes = []
    for i, row in paired.iterrows():
        if not row['st_tissue_type']:
            value, source = evidence.get(row['st_h5ad_file'], ('', ''))
            if not value:
                value, source = h5_tissue(row['st_h5ad_full_path'])
            if not state(value):
                raise ValueError(f'Unknown tissue state {value}')
            paired.loc[i, ['st_tissue_type', 'st_tissue_type_source']] = [value, source]
            changes.append({'st': row['st_h5ad_file'], 'field': 'st_tissue_type', 'value': value, 'source': source})
    for path, frame in zip(paths, (paired, mapping)):
        for i, row in frame.iterrows():
            old = Path(row['sc_revise_ref_path'])
            if not old.is_file():
                matches = lookup.get(old.name, [])
                if len(matches) > 1:
                    raise ValueError(f'Ambiguous reference path: {old}')
                if matches:
                    frame.loc[i, 'sc_revise_ref_path'] = str(matches[0])
                    changes.append({'sc': row['sc_sample_id'], 'field': 'sc_revise_ref_path', 'old': str(old), 'value': str(matches[0])})
            actual = Path(frame.loc[i, 'sc_revise_ref_path'])
            if actual.is_file() and not row['sc_revise_ref_h5ad']:
                frame.loc[i, 'sc_revise_ref_h5ad'] = str(actual.relative_to(data))
            if row['st_h5ad_full_path']:
                frame.loc[i, 'st_file_exists'] = str(Path(row['st_h5ad_full_path']).is_file())
        backup.mkdir(parents=True, exist_ok=True)
        if not (backup / path.name).exists():
            shutil.copy2(path, backup / path.name)
        write_csv(frame, path)
    return paired, mapping, changes


def make_tables(paired, mapping):
    groups = set(paired.sc_tcga_cancer_group)
    refs = mapping[mapping.sc_tcga_cancer_group.isin(groups)].copy()
    if refs.sc_sample_id.duplicated().any():
        raise ValueError('Duplicate reference sample IDs')
    refs = refs.rename(columns={'sc_sample_id': 'sc_id', 'sc_patient_id': 'patient', 'sc_cohort_id': 'cohort',
                                'sc_tcga_cancer_group': 'cancer', 'sc_specimen_type': 'tissue', 'sc_revise_ref_path': 'path'})
    refs = refs[['sc_id', 'patient', 'cohort', 'cancer', 'tissue', 'path']]
    refs['state'] = refs.tissue.map(state)
    refs['input_identity'] = refs.path.map(lambda p: json.dumps(identity(p), sort_keys=True))
    refs = refs.sort_values(['cancer', 'cohort', 'patient', 'sc_id']).reset_index(drop=True)
    sts = []
    for path, block in paired.groupby('st_h5ad_full_path', sort=False):
        r = block.iloc[0]
        for col in ['st_sample_id', 'st_cohort_id', 'st_patient_id', 'st_platform', 'st_tissue_type', 'sc_cohort_id', 'sc_tcga_cancer_group']:
            if block[col].nunique() != 1:
                raise ValueError(f'Ambiguous {col} for {path}')
        if r.st_platform != 'Visium':
            raise ValueError(f'Unexpected ST platform: {r.st_platform}')
        # Pair registration establishes the patient namespace across SC/ST accessions.
        if block.sc_patient_id.nunique() != 1:
            raise ValueError(f'Ambiguous matched patient: {path}')
        sts.append(dict(st_id=Path(path).stem, sample=r.st_sample_id, patient=r.st_patient_id,
                        matched_patient=r.sc_patient_id, cohort=r.st_cohort_id, sc_cohort=r.sc_cohort_id,
                        cancer=r.sc_tcga_cancer_group, tissue=r.st_tissue_type, state=state(r.st_tissue_type),
                        platform=r.st_platform, mode='sST', path=path, input_identity=json.dumps(identity(path), sort_keys=True)))
    sts = pd.DataFrame(sts).sort_values(['cancer', 'cohort', 'patient', 'st_id']).reset_index(drop=True)
    if sts.st_id.duplicated().any():
        raise ValueError('Duplicate ST IDs')
    direct = {(r.st_h5ad_full_path, r.sc_sample_id) for r in paired.itertuples()
              if str(r.is_direct_slice_match).lower() == 'true' or r.pairing_relation == 'direct_same_slice'}
    rows = []
    for st in sts.itertuples():
        for sc in refs.itertuples():
            same_patient = bool(sc.patient) and sc.cohort == st.sc_cohort and sc.patient == st.matched_patient
            same_state = bool(st.state) and st.state == sc.state
            relation = ('same_patient_same_sample' if (st.path, sc.sc_id) in direct else
                        'same_patient_same_state' if same_patient and same_state else
                        'same_patient_cross_state' if same_patient else 'other_patient')
            reason = ('cross_cancer_or_organ' if st.cancer != sc.cancer else
                      'unknown_tissue_state' if not st.state or not sc.state else
                      'cross_tissue_state' if not same_state else
                      'missing_ST' if json.loads(st.input_identity).get('missing') else
                      'missing_SC' if json.loads(sc.input_identity).get('missing') else '')
            rows.append(dict(pair_id=f'{st.st_id}--{sc.sc_id}', st_id=st.st_id, sc_id=sc.sc_id,
                             phase=1 if st.sc_cohort == sc.cohort else 2, relation=relation,
                             matched=same_patient and same_state, status='excluded' if reason else 'pending', reason=reason))
    return sts, refs, pd.DataFrame(rows)


def prepare(args):
    out = args.out.resolve()
    if (out / 'run.json').exists():
        raise FileExistsError(f'Run already prepared; use run to resume: {out}')
    out.mkdir(parents=True, exist_ok=True)
    paired, mapping, changes = reconcile_metadata(args.data, args.landscape, out / 'meta_backup')
    sts, refs, pairs = make_tables(paired, mapping)
    write_csv(sts, out / 'st_meta.csv')
    write_csv(refs, out / 'sc_meta.csv')
    write_csv(pairs, out / 'pair_results.csv')
    import yaml
    config = yaml.safe_load((ROOT / 'configs/application/Visium.yaml').read_text())
    config['inputs'].pop('pm_on_cell', None)
    config['global_anchoring']['broad_column'] = 'Level 1'
    base = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True)
    revision = base.stdout.strip() or (ROOT / 'SOURCE_REVISION').read_text().strip()
    run = dict(created=time.strftime('%Y-%m-%dT%H:%M:%S%z'), status='prepared', code_root=str(ROOT),
               commit=revision, code_sha256=code_identity(), interpreter=sys.executable, config=config,
               input_identity_method='absolute_path,size,mtime_ns; no full H5AD hashing',
               source_tables=[identity(args.data / n) for n in ['cnwtb_paired_sc_st_slice_pairs.csv', 'cnwtb_sc_to_spatial_mapping.csv']],
               meta_changes=changes, n_st=len(sts), n_sc=len(refs), planned=int((pairs.status == 'pending').sum()))
    write_json(run, out / 'run.json')
    print(json.dumps({k:run[k] for k in ['n_st','n_sc','planned']}, ensure_ascii=False), flush=True)
    print(pairs.groupby(['phase', 'status', 'reason']).size().to_string(), flush=True)


def unit_metrics(posterior, ids, labels):
    from revise.reference_preparation.ga_contract import GlobalAnchoringResult, validate_global_anchoring_result
    from revise.utils.confidence import max_confidence, entropy_certainty, top2_margin
    checked = validate_global_anchoring_result(GlobalAnchoringResult(np.asarray(posterior, dtype=float), list(ids), list(labels), {}), list(ids))
    a = checked.distribution
    return pd.DataFrame({'st_unit_id': ids, 'confidence': max_confidence(a), 'certainty': entropy_certainty(a), 'margin': top2_margin(a)})


def evaluated_label_mask(labels, exclude_unknown=False):
    valid = labels.notna()
    if valid.any():
        valid.loc[valid] = labels.loc[valid].astype(str).str.strip().ne('').to_numpy()
    if exclude_unknown:
        text = labels.astype(str).str.strip().str.lower()
        valid &= ~text.isin({'unknown', 'unassigned', 'unclassified', 'unannotated', 'not annotated',
                            '<na>', 'nan', 'none', 'na', 'n/a'})
    return valid


def check_inputs(st, sc):
    for row in (st, sc):
        if identity(row['path']) != json.loads(row['input_identity']):
            raise RuntimeError(f'Input changed since preparation: {row["path"]}; use a new run directory')


def compile_pair_config(template, st_path, sc_path, out, label):
    from revise.application.config import ApplicationConfigSource, compile_application_config
    document = copy.deepcopy(template)
    common = Path(os.path.commonpath([str(ROOT), str(st_path), str(sc_path), str(out)]))
    document['paths']['root_dir'] = str(common)
    document['inputs'] = {
        'st': {'path': str(Path(st_path).relative_to(common)), 'format': 'h5ad'},
        'reference': {'path': str(Path(sc_path).relative_to(common)), 'format': 'h5ad'},
    }
    document['output'] = {'dir': str((Path(out) / '.work' / label).relative_to(common)), 'name': 'ga_pair'}
    source = ApplicationConfigSource(label='ga_pairing:' + label,
                                     payload=json.dumps(document, sort_keys=True).encode(), path=None)
    return compile_application_config(document, source=source)


def worker(args):
    # Persistent worker process; fresh AnnData objects for every pair.
    import faulthandler
    faulthandler.dump_traceback_later(180)
    out = args.out.resolve()
    run = json.loads((out / 'run.json').read_text())
    pair = read_csv(out / 'pair_results.csv').set_index('pair_id', drop=False).loc[args.pair]
    st = read_csv(out / 'st_meta.csv').set_index('st_id').loc[pair.st_id]
    sc = read_csv(out / 'sc_meta.csv').set_index('sc_id').loc[pair.sc_id]
    check_inputs(st, sc)
    start = time.monotonic()
    config = compile_pair_config(run['config'], st.path, sc.path, out, args.pair)
    mark_stage(out, args.pair, 'imports')
    print('WORKER imports', flush=True)
    import anndata as ad
    from revise.application.config import _compile_engine_config
    from revise.application.inputs import preprocess_data
    from revise.application.preprocess import valid_label_mask
    from revise.framework import REVISEPipeline
    mark_stage(out, args.pair, 'load_st')
    print('LOAD ST', st.path, flush=True)
    spatial = ad.read_h5ad(st.path)
    mark_stage(out, args.pair, 'load_sc')
    print('LOAD SC', sc.path, flush=True)
    reference = ad.read_h5ad(sc.path)
    raw_n = reference.n_obs
    labels = reference.obs['Level 1']
    base_valid = valid_label_mask(labels)
    valid = evaluated_label_mask(labels, run.get('exclude_unknown_labels', False))
    unknown_removed = int((base_valid & ~valid).sum())
    removed = int((~valid).sum())
    reference = reference[valid].copy()
    mark_stage(out, args.pair, 'preprocess')
    print('PREPROCESS', spatial.shape, reference.shape, flush=True)
    spatial, reference = preprocess_data(spatial, reference, config)
    if reference.obs['Level 1'].nunique() < 2:
        raise ValueError('Reference has fewer than two classes after preprocessing')
    expected = spatial.obs_names.astype(str).tolist()
    runtime, io, algorithm = _compile_engine_config(config)
    mark_stage(out, args.pair, 'ga')
    print('GA', spatial.shape, reference.shape, flush=True)
    faulthandler.cancel_dump_traceback_later()
    import contextlib
    experiment = run.get('experiment')
    if experiment:
        from ga_platform_off import platform_off
        context = platform_off(experiment)
    else:
        context = contextlib.nullcontext({})
    with context as observed:
        execution = REVISEPipeline().run_global_anchoring(
            svc_type=config.svc_type, application_mode=config.mode,
            runtime_overrides=runtime, io_overrides=io, algorithm_overrides=algorithm,
            st_adata=spatial, sc_ref_adata=reference)
    posterior = execution.annotated_spatial.obsm['Level 1']
    if not isinstance(posterior, pd.DataFrame) or posterior.index.astype(str).tolist() != expected:
        raise ValueError('GA changed the prepared ST unit axis')
    units = unit_metrics(posterior.to_numpy(), expected, posterior.columns.astype(str).tolist())
    check_inputs(st, sc)
    result = dict(n_units=len(units), reference_n_raw=raw_n, missing_labels_removed=removed,
                  unknown_labels_removed=unknown_removed, blank_labels_removed=removed-unknown_removed,
                  reference_n_cells=reference.n_obs, n_classes=posterior.shape[1],
                  scoring_n_genes=len(execution.scoring_genes),
                  class_labels=json.dumps(posterior.columns.tolist(), ensure_ascii=False),
                  seconds=time.monotonic()-start, effective_algorithm_hash=execution.algorithm_config_hash,
                  route=execution.route_key)
    result.update({m: float(units[m].median()) for m in METRICS})
    if experiment:
        from ga_platform_off import check_baseline, experiment_hash
        if run.get('artifact_type') != 'audited_reference_v2':
            check_baseline(out, pair, units, result, run)
        result.update(base_algorithm_hash=result['effective_algorithm_hash'],
                      effective_algorithm_hash=experiment_hash(result['effective_algorithm_hash'], experiment),
                      tacco_platform_iterations=-1, tacco_call=json.dumps(observed, sort_keys=True),
                      baseline_check='fresh_audited_inputs' if run.get('artifact_type') == 'audited_reference_v2' else 'spot_axis_types_genes_equal')
        if experiment['name'] == 'uniform_prior':
            labels = reference.obs['Level 1'].astype(str)
            cell_fractions = labels.value_counts(normalize=True)
            mass = np.asarray(reference[:, execution.scoring_genes].X.sum(axis=1)).ravel()
            rna = pd.Series(mass, index=labels.index).groupby(labels).sum()
            rna /= rna.sum()
            winners = posterior.idxmax(axis=1)
            result['type_allocation'] = json.dumps([
                dict(cell_type=str(k), cell_fraction=float(cell_fractions[k]),
                     rna_fraction=float(rna[k]), uniform_prior=1.0 / posterior.shape[1],
                     mean_weight=float(posterior[k].mean()), winner_fraction=float((winners == k).mean()))
                for k in posterior.columns], ensure_ascii=False)
    mark_stage(out, args.pair, 'save')
    write_csv(units, out / 'unit_metrics' / (args.pair + '.csv.gz'))
    write_json(result, out / '.work' / args.pair / 'result.json')
    return result


def rank_scores(pairs, sts):
    result = pairs.copy()
    good = result.status == 'success'
    for m in METRICS:
        result[m] = pd.to_numeric(result.get(m, pd.Series(index=result.index, dtype=float)), errors='coerce')
        for view, mask in [('all', good), ('within', good & (result.phase.astype(int) == 1))]:
            result[f'{m}_rank_{view}'] = np.nan
            result.loc[mask, f'{m}_rank_{view}'] = result.loc[mask].groupby('st_id')[m].rank(ascending=False, method='min')
    summaries = []
    st_lookup = sts.set_index('st_id')
    for view in ['within', 'all']:
        selected = result[good & ((result.phase.astype(int) == 1) if view == 'within' else True)]
        per_st = []
        for st_id, rows in selected.groupby('st_id'):
            matched = rows[rows.matched.astype(str).str.lower() == 'true']
            other = rows[rows.matched.astype(str).str.lower() != 'true']
            if matched.empty or other.empty:
                continue
            # No optimistic denominator: partially failed candidate sets do not
            # count toward patient-level success statistics.
            planned = result[(result.st_id == st_id) & (result.status != 'excluded')]
            if view == 'within':
                planned = planned[planned.phase.astype(int) == 1]
            if (planned.status != 'success').any():
                continue
            s = st_lookup.loc[st_id]
            for metric in METRICS:
                x, y = matched[metric].to_numpy(), other[metric].to_numpy()
                top = rows[metric].max()
                winners = rows[rows[metric] == top]
                per_st.append(dict(patient=s.sc_cohort + '::' + s.matched_patient, metric=metric,
                                   mean_matched_rank=float(matched[f'{metric}_rank_{view}'].mean()),
                                   fraction_beating_other=float((x[:, None] > y).mean()),
                                   mean_gap_to_other=float(x.mean()-y.mean()),
                                   exclusive_top1=float(len(winners)==1 and winners.iloc[0].matched in [True, 'True', 'true']),
                                   tied_top1=float(len(winners)>1 and winners.matched.astype(str).str.lower().eq('true').any())))
        if per_st:
            df = pd.DataFrame(per_st)
            patient = df.groupby(['patient', 'metric']).mean(numeric_only=True)
            for metric, block in patient.groupby(level='metric'):
                summary = dict(view=view, metric=metric, patients=len(block), st_count=int((df.metric == metric).sum()))
                summary.update({k:float(v) for k,v in block.mean().items()})
                summaries.append(summary)
    return result, summaries


def aggregate(out, destination=None, method='median'):
    out = Path(out)
    run = json.loads((out / 'run.json').read_text())
    if run.get('artifact_type') == 'audited_reference_v2':
        from ga_reference_update import aggregate_run
        return aggregate_run(out)
    destination = Path(destination) if destination else out
    destination.mkdir(parents=True, exist_ok=True)
    sts, refs, pairs = [read_csv(out / n) for n in ['st_meta.csv', 'sc_meta.csv', 'pair_results.csv']]
    axes = {}
    for i, pair in pairs[pairs.status == 'success'].iterrows():
        units = pd.read_csv(out / 'unit_metrics' / (pair.pair_id + '.csv.gz'), dtype={'st_unit_id': str}, keep_default_na=False, float_precision='round_trip')
        if units.empty or units.st_unit_id.duplicated().any():
            raise ValueError(f'Invalid unit file: {pair.pair_id}')
        values = units[list(METRICS)].to_numpy(dtype=float)
        if not np.isfinite(values).all():
            raise ValueError(f'Nonfinite saved metrics: {pair.pair_id}')
        axis = units.st_unit_id.tolist()
        if pair.st_id in axes and axis != axes[pair.st_id]:
            raise ValueError('Inconsistent ST units in saved results')
        axes[pair.st_id] = axis
        scores = units[list(METRICS)].agg(method)
        for metric in METRICS:
            pairs.loc[i, metric] = float(scores[metric])
    pairs, patient = rank_scores(pairs, sts)
    write_csv(pairs, destination / 'pair_results.csv')
    for metric in METRICS:
        good = pairs[pairs.status == 'success']
        matrix = good.pivot(index='st_id', columns='sc_id', values=metric).reindex(index=sts.st_id, columns=refs.sc_id)
        matrix.index.name = 'st_id'
        write_csv(matrix, destination / 'summary' / (metric + '.csv'), index=True)
    run = json.loads((out / 'run.json').read_text())
    payload = dict(run=run, snapshot_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), aggregation=method, sts=sts.to_dict('records'), scs=refs.to_dict('records'),
                   pairs=json.loads(pairs.to_json(orient='records')), patient=patient,
                   counts=pairs.status.value_counts().to_dict())
    if run.get('experiment'):
        from ga_platform_off import augment_report
        payload = augment_report(out, destination, payload, pairs, sts)
    template = (ROOT / 'scripts/ga_pairing_report.html').read_text()
    encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False).replace('</', '<\\/')
    report_tmp = destination / 'report.html.tmp'
    report_tmp.write_text(template.replace('__DATA__', encoded))
    os.replace(report_tmp, destination / 'report.html')
    if destination != out:
        write_json({'source_run':str(out.resolve()), 'aggregation':method}, destination / 'aggregation.json')
        for n in ['st_meta.csv', 'sc_meta.csv']:
            shutil.copy2(out / n, destination / n)
    return pairs


def mark_stage(out, pair_id, stage):
    path = Path(out) / '.work' / pair_id
    path.mkdir(parents=True, exist_ok=True)
    write_json(dict(pair_id=pair_id, pid=os.getpid(), stage=stage,
                    updated_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())), path / 'status.json')


def execute_pair(out, pair_id, threads):
    import contextlib
    import faulthandler
    import gc
    from threadpoolctl import threadpool_limits
    out = Path(out)
    work = out / '.work' / pair_id
    work.mkdir(parents=True, exist_ok=True)
    started = time.time()
    with (work / 'worker.log').open('a', buffering=1) as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        try:
            with threadpool_limits(limits=threads):
                result = worker(argparse.Namespace(out=out, pair=pair_id))
            result.update(worker_pid=os.getpid(), started_at=started, finished_at=time.time())
            mark_stage(out, pair_id, 'saved')
            return dict(result=result, error=None, fatal=False)
        except Exception as exc:
            traceback.print_exc()
            error = dict(type=type(exc).__name__, message=str(exc))
            write_json(error, work / 'error.json')
            mark_stage(out, pair_id, 'failed')
            return dict(result=None, error=error,
                        fatal=isinstance(exc, (OSError, ImportError, AttributeError)))
        finally:
            faulthandler.cancel_dump_traceback_later()
            # Framework loggers cache their streams by name. Release pair-owned
            # handlers before the next task redirects stderr in this process.
            module = sys.modules.get('revise.utils.logging')
            if module is not None:
                for name in list(module.Logger._instances):
                    if name.startswith('REVISEGlobalAnchoring::'):
                        logger = module.Logger._instances.pop(name).get_logger()
                        for handler in list(logger.handlers):
                            handler.close()
                            logger.removeHandler(handler)
            gc.collect()


def bounded_results(pool, tasks, workers, function, on_tick=None):
    """Submit only available slots; yield before replacing completed work."""
    from concurrent.futures import wait, FIRST_COMPLETED
    tasks = iter(tasks)
    active = {}
    exhausted = False
    while active or not exhausted:
        while not exhausted and len(active) < workers:
            try:
                key, arguments = next(tasks)
            except StopIteration:
                exhausted = True
                break
            active[pool.submit(function, *arguments)] = key
        if not active:
            break
        done, _ = wait(active, timeout=1, return_when=FIRST_COMPLETED)
        if on_tick:
            on_tick(list(active.values()))
        for future in done:
            key = active.pop(future)
            yield key, future.result()


def validate_units(out, pair, axes, result=None):
    units = pd.read_csv(Path(out) / 'unit_metrics' / (pair.pair_id + '.csv.gz'),
                        dtype={'st_unit_id': str}, keep_default_na=False, float_precision='round_trip')
    values = units[list(METRICS)].to_numpy(dtype=float)
    if units.empty or units.st_unit_id.duplicated().any() or not np.isfinite(values).all() or (values < -1e-12).any() or (values > 1+1e-12).any():
        raise ValueError('Invalid saved unit metrics: ' + pair.pair_id)
    if result is not None and len(units) != int(result['n_units']):
        raise ValueError('Saved unit count differs: ' + pair.pair_id)
    axis = units.st_unit_id.tolist()
    if pair.st_id in axes and axes[pair.st_id] != axis:
        raise ValueError('ST unit axis differs between references: ' + pair.pair_id)
    axes[pair.st_id] = axis
    return {m: float(units[m].median()) for m in METRICS}


def register_result(out, pairs, i, payload, axes):
    error = payload['error']
    if error is None:
        try:
            result = dict(payload['result'])
            result.update(validate_units(out, pairs.loc[i], axes, result))
            for k, v in result.items():
                if k not in pairs:
                    pairs[k] = ''
                pairs.loc[i, k] = v
            pairs.loc[i, ['status', 'reason']] = ['success', '']
        except (ValueError, OSError) as exc:
            error = dict(type=type(exc).__name__, message=str(exc))
            payload['fatal'] = isinstance(exc, OSError)
    if error is not None:
        pairs.loc[i, ['status', 'reason']] = ['failed', error['type'] + ': ' + error['message']]
    write_csv(pairs, Path(out) / 'pair_results.csv')
    if payload.get('fatal'):
        raise RuntimeError('System failure: ' + str(error))


def run_all(args):
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    out = args.out.resolve()
    if args.workers < 1 or args.threads < 1:
        raise ValueError('workers and threads must be positive')
    run = json.loads((out / 'run.json').read_text())
    if code_identity() != run['code_sha256']:
        raise RuntimeError('Code/config changed; prepare a new run directory')
    sts, refs, pairs = [read_csv(out / n) for n in ['st_meta.csv', 'sc_meta.csv', 'pair_results.csv']]
    for frame in (sts, refs):
        for row in frame.to_dict('records'):
            if run.get('experiment') and not row.get('input_identity'):
                continue  # Display-only metadata outside the fixed experiment manifest.
            if identity(row['path']) != json.loads(row['input_identity']):
                raise RuntimeError(f'Input changed: {row["path"]}')
    axes = {}
    for i, pair in pairs[pairs.status == 'success'].iterrows():
        validate_units(out, pair, axes, pair)
    aggregate(out)
    pending = pairs[pairs.status.isin(['pending', 'failed'] if args.retry_failed else ['pending'])].copy()
    pending['phase'] = pending.phase.astype(int)
    pending = pending.sort_values(['phase', 'st_id', 'sc_id'])
    if args.limit:
        pending = pending.head(args.limit)
    # Spawn inherits these limits before importing numpy/scipy in each child.
    os.environ['MPLBACKEND'] = 'Agg'
    os.environ['PYTHONHASHSEED'] = '42'
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS']:
        os.environ[key] = str(args.threads)
    run.update(status='running', workers=args.workers, numerical_threads=args.threads,
               started=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    write_json(run, out / 'run.json')
    last_report = time.monotonic()
    changed = False
    last_resources = 0.0
    def tick(active_indices):
        nonlocal last_report, changed, last_resources
        if time.monotonic() - last_resources >= 60:
            samples = []
            for i in active_indices:
                try:
                    status = json.loads((out / '.work' / pairs.loc[i, 'pair_id'] / 'status.json').read_text())
                    proc = Path('/proc') / str(status['pid'])
                    stat = (proc / 'stat').read_text().split()
                    status.update(cpu_ticks=int(stat[13])+int(stat[14]), rss_pages=int(stat[23]),
                                  major_faults=int(stat[11]), wchan=(proc / 'wchan').read_text())
                    samples.append(status)
                except (OSError, ValueError, KeyError):
                    pass
            with (out / 'resources.jsonl').open('a') as stream:
                stream.write(json.dumps(dict(time=time.time(), counts=pairs.status.value_counts().to_dict(), workers=samples))+'\n')
            last_resources = time.monotonic()
        if changed and time.monotonic() - last_report >= 300:
            aggregate(out)
            last_report, changed = time.monotonic(), False
    pool = ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context('spawn'))
    try:
        for phase, block in pending.groupby('phase', sort=True):
            tasks = [(i, (str(out), row.pair_id, args.threads)) for i, row in block.iterrows()]
            print(f'PHASE {phase}: {len(tasks)} pairs, workers={args.workers}, threads={args.threads}', flush=True)
            for i, payload in bounded_results(pool, tasks, args.workers, execute_pair, tick):
                register_result(out, pairs, i, payload, axes)
                changed = True
                print(json.dumps(dict(pair_id=pairs.loc[i, 'pair_id'], status=pairs.loc[i, 'status'],
                                      counts=pairs.status.value_counts().to_dict())), flush=True)
            aggregate(out)
            last_report, changed = time.monotonic(), False
        pool.shutdown(wait=True)
        # Completion is published only after full file-based aggregation succeeds.
        aggregate(out)
        final_status = ('partial' if pairs.status.eq('pending').any() else
                        'complete_with_errors' if pairs.status.eq('failed').any() else 'complete')
        run.update(status=final_status,
                   finished=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                   counts=pairs.status.value_counts().to_dict())
        write_json(run, out / 'run.json')
        aggregate(out)
    except BaseException as exc:
        # Python 3.11 has no public terminate_workers(); stop only this executor's children.
        for process in tuple((getattr(pool, '_processes', None) or {}).values()):
            if process.is_alive():
                process.terminate()
        pool.shutdown(wait=True, cancel_futures=True)
        run.update(status='blocked_error', error=type(exc).__name__ + ': ' + str(exc),
                   counts=pairs.status.value_counts().to_dict())
        write_json(run, out / 'run.json')
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('prepare'); p.add_argument('--out', type=Path, required=True)
    p.add_argument('--data', type=Path, default=DEFAULT_DATA); p.add_argument('--landscape', type=Path, default=DEFAULT_LANDSCAPE)
    p = sub.add_parser('run'); p.add_argument('--out', type=Path, required=True)
    p.add_argument('--workers', type=int, default=1); p.add_argument('--threads', type=int, default=4); p.add_argument('--limit', type=int)
    p.add_argument('--retry-failed', action='store_true')
    p = sub.add_parser('worker'); p.add_argument('--out', type=Path, required=True); p.add_argument('--pair', required=True)
    p = sub.add_parser('aggregate'); p.add_argument('--out', type=Path, required=True)
    p.add_argument('--destination', type=Path); p.add_argument('--method', choices=['median','mean'], default='median')
    args = parser.parse_args()
    if args.command == 'prepare': prepare(args)
    elif args.command == 'run':
        import fcntl
        # One writer per run; a second accidental launch must not race the CSV.
        with (args.out / '.run.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            run_all(args)
    elif args.command == 'aggregate': aggregate(args.out, args.destination, args.method)
    else:
        error = args.out / '.work' / args.pair / 'error.json'
        error.parent.mkdir(parents=True, exist_ok=True)
        error.unlink(missing_ok=True)
        try:
            worker(args)
        except Exception as exc:
            write_json({'type':type(exc).__name__, 'message':str(exc)}, error)
            traceback.print_exc()
            sys.exit(1)


if __name__ == '__main__':
    main()
