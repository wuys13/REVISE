#!/usr/bin/env python3
"""Fresh GA evaluation from the user-approved reference audit, with one HTML report."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import pandas as pd

import ga_pairing as ga
from ga_platform_off import EXPERIMENT, UNIFORM_EXPERIMENT

VARIANTS = {'A': None, 'B': EXPERIMENT, 'C': UNIFORM_EXPERIMENT}
METHODS = ('median', 'mean')


def true(value):
    return str(value).lower() == 'true'


def score_column(metric, method):
    return metric if method == 'median' else metric + '_mean'


def registered_mask(pairs, sts):
    target = sts.set_index('st_id').registered_sc_id
    return pairs.sc_id.eq(pairs.st_id.map(target))


def evaluate(pairs, sts):
    """Only complete, predeclared candidate pools enter TopK denominators."""
    pairs = pairs.copy()
    pairs['matched'] = registered_mask(pairs, sts)
    samples = []
    lookup = sts.set_index('st_id')
    for method in METHODS:
        for metric in ga.METRICS:
            col = score_column(metric, method)
            pairs[col] = pd.to_numeric(pairs.get(col, pd.Series(index=pairs.index, dtype=float)), errors='coerce')
            for view in ['within', 'all']:
                in_view = pairs.phase.astype(int).eq(1) if view == 'within' else pd.Series(True, index=pairs.index)
                good = in_view & pairs.status.eq('success')
                rank_col = col + '_rank_' + view
                pairs[rank_col] = np.nan
                pairs.loc[good, rank_col] = pairs.loc[good].groupby('st_id')[col].rank(ascending=False, method='min')
                for sid in sts.st_id:
                    scope = pairs[in_view & pairs.st_id.eq(sid) & pairs.status.ne('excluded')]
                    succeeded = scope[scope.status.eq('success')]
                    positive = scope.matched
                    reason = ('no_scheduled_candidates' if scope.empty else
                              'no_registered_positive' if not positive.any() else
                              'no_comparison_candidate' if positive.all() else
                              'candidates_incomplete' if not scope.status.eq('success').all() else '')
                    if not reason and not np.isfinite(scope[col].to_numpy(dtype=float)).all():
                        raise ValueError('Nonfinite aggregate score in successful candidates')
                    meta = lookup.loc[sid]
                    row = dict(st_id=sid, patient=meta.sc_cohort+'::'+meta.matched_patient,
                               cancer=meta.cancer, method=method, metric=metric, view=view,
                               eligible=not reason, reason=reason, n_candidates=len(scope),
                               n_success=len(succeeded), registered_sc_id=meta.registered_sc_id)
                    if not reason:
                        ranks = scope.loc[scope.matched, rank_col]
                        row['registered_rank'] = float(ranks.min())
                        for k in [1, 3, 5]:
                            row[f'top{k}'] = bool((ranks <= k).any())
                            row[f'candidates_at_least_{k}'] = len(scope) >= k
                            values = np.sort(scope[col].to_numpy(dtype=float))[::-1]
                            row[f'boundary_tie_{k}'] = bool(len(values)>k and values[k-1] == values[k])
                    samples.append(row)
    sample = pd.DataFrame(samples)
    summary = []
    for (method, metric, view), block in sample.groupby(['method', 'metric', 'view'], sort=False):
        for cancer in ['all', *sorted(sts.cancer.unique())]:
            subset = block if cancer == 'all' else block[block.cancer.eq(cancer)]
            good = subset[subset.eligible]
            row = dict(method=method, metric=metric, view=view, cancer=cancer,
                       n_st=len(good), excluded_st=len(subset)-len(good), patients=good.patient.nunique())
            for k in [1, 3, 5]:
                hits = good[f'top{k}'].astype(float) if len(good) else pd.Series(dtype=float)
                row[f'top{k}_hits'] = int(hits.sum())
                row[f'top{k}_rate'] = float(hits.mean()) if len(good) else None
                row[f'top{k}_patient_equal'] = float(good.assign(hit=hits).groupby('patient').hit.mean().mean()) if len(good) else None
                row[f'top{k}_boundary_ties'] = int(good[f'boundary_tie_{k}'].sum()) if len(good) else 0
                enough = good[good[f'candidates_at_least_{k}'].eq(True)] if len(good) else good
                row[f'top{k}_enough_candidates_st'] = len(enough)
            summary.append(row)
    return pairs, sample, pd.DataFrame(summary)


def prepare(manifest, out, pilot=False):
    import yaml
    data = json.loads(Path(manifest).read_text())
    root = Path(out).resolve()
    root.mkdir(parents=True, exist_ok=True)
    frozen = root/'approved_inputs.json'
    if frozen.exists() and frozen.read_bytes() != Path(manifest).read_bytes():
        raise ValueError('Approved manifest changed; use a new output directory')
    frozen.write_bytes(Path(manifest).read_bytes())
    sts, refs, pairs = [pd.DataFrame(data[key]) for key in ['sts', 'refs', 'pairs']]
    if pairs.pair_id.duplicated().any() or sts.st_id.duplicated().any() or refs.sc_id.duplicated().any():
        raise ValueError('Duplicate approved IDs')
    pairs['matched'] = registered_mask(pairs, sts)
    for frame in (sts, refs):
        for row in frame.to_dict('records'):
            if ga.identity(row['path']) != json.loads(row['input_identity']):
                raise ValueError('Approved input changed: '+row['path'])
    for source in data['source_tables']:
        if hashlib.sha256(Path(source['path']).read_bytes()).hexdigest()!=source['sha256']:
            raise ValueError('Delivery metadata changed since approval: '+source['path'])
    if pilot:
        chosen=set(data['pilot_pair_ids'])
        mask=pairs.status.eq('pending') & ~pairs.pair_id.isin(chosen)
        pairs.loc[mask,['status','reason']]=['excluded','outside_pilot']
    config=yaml.safe_load((ga.ROOT/'configs/application/Visium.yaml').read_text())
    config['inputs'].pop('pm_on_cell',None)
    config['global_anchoring']['broad_column']='Level 1'
    for name, experiment in VARIANTS.items():
        dest=root/name
        if (dest/'run.json').exists():
            continue
        dest.mkdir(exist_ok=True)
        for filename, frame in [('st_meta',sts),('sc_meta',refs),('pair_results',pairs)]:
            ga.write_csv(frame,dest/(filename+'.csv'))
        run=dict(created=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),status='prepared',
                 artifact_type='audited_reference_v2',variant=name,experiment=experiment,
                 exclude_unknown_labels=True,config=config,code_root=str(ga.ROOT),
                 code_sha256=ga.code_identity(),commit=data['commit'],interpreter=sys.executable,
                 approved_manifest_sha256=hashlib.sha256(frozen.read_bytes()).hexdigest(),
                 source_tables=data['source_tables'],approval=data['approval'],pilot=pilot,
                 n_st=len(sts),n_sc=len(refs),planned=int(pairs.status.eq('pending').sum()),
                 audit_summary=data['audit_summary'])
        ga.write_json(run,dest/'run.json')
        aggregate_run(dest)
    print(json.dumps({'out':str(root),'pilot':pilot,'pairs_per_variant':int(pairs.status.eq('pending').sum())}),flush=True)


def aggregate_run(out):
    out=Path(out)
    sts,refs,pairs=[ga.read_csv(out/n) for n in ['st_meta.csv','sc_meta.csv','pair_results.csv']]
    axes={}
    for i,pair in pairs[pairs.status.eq('success')].iterrows():
        units=pd.read_csv(out/'unit_metrics'/(pair.pair_id+'.csv.gz'),dtype={'st_unit_id':str},keep_default_na=False,float_precision='round_trip')
        a=units[list(ga.METRICS)].to_numpy(dtype=float)
        if units.empty or units.st_unit_id.duplicated().any() or not np.isfinite(a).all() or (a < -1e-12).any() or (a > 1+1e-12).any():
            raise ValueError('Invalid saved metrics: '+pair.pair_id)
        axis=units.st_unit_id.tolist()
        if pair.st_id in axes and axis!=axes[pair.st_id]:raise ValueError('ST spot axes differ')
        axes[pair.st_id]=axis
        for method in METHODS:
            for metric in ga.METRICS:
                pairs.loc[i,score_column(metric,method)]=float(getattr(units[metric],method)())
    pairs,sample,summary=evaluate(pairs,sts)
    ga.write_csv(pairs,out/'pair_results.csv')
    ga.write_csv(sample,out/'topk_by_st.csv')
    ga.write_csv(summary,out/'topk_summary.csv')
    good=pairs[pairs.status.eq('success')]
    for method in METHODS:
        for metric in ga.METRICS:
            col=score_column(metric,method)
            matrix=good.pivot(index='st_id',columns='sc_id',values=col).reindex(index=sts.st_id,columns=refs.sc_id)
            ga.write_csv(matrix,out/'matrices'/method/(metric+'.csv'),index=True)
    render_report(out.parent)
    return pairs


def records(frame):
    return json.loads(frame.to_json(orient='records',double_precision=15))


def render_report(root):
    root=Path(root)
    available=[name for name in VARIANTS if (root/name/'run.json').exists()]
    if not available:return
    first=root/available[0]
    sts,refs=[ga.read_csv(first/n) for n in ['st_meta.csv','sc_meta.csv']]
    runs={}
    for name in available:
        path=root/name
        run=json.loads((path/'run.json').read_text())
        pairs=ga.read_csv(path/'pair_results.csv')
        columns=['pair_id','st_id','sc_id','phase','relation','matched','status','reason','n_units','n_classes',
                 'reference_n_raw','reference_n_cells','missing_labels_removed','unknown_labels_removed','scoring_n_genes']
        columns += [score_column(m,a)+suffix for a in METHODS for m in ga.METRICS for suffix in ['', '_rank_within','_rank_all']]
        numeric=[c for c in columns if c not in ['pair_id','st_id','sc_id','relation','matched','status','reason']]
        for c in numeric:
            if c in pairs:pairs[c]=pd.to_numeric(pairs[c],errors='coerce')
        runs[name]={'run':run,'counts':pairs.status.value_counts().to_dict(),
                    'pairs':records(pairs.reindex(columns=columns)),
                    'summary':records(pd.read_csv(path/'topk_summary.csv')),
                    'samples':records(pd.read_csv(path/'topk_by_st.csv'))}
    payload=dict(snapshot_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
                 sts=records(sts),scs=records(refs),runs=runs)
    ga.write_json(payload,root/'report_data.json')
    encoded=json.dumps(payload,ensure_ascii=False,allow_nan=False).replace('</','<\\/')
    template=(ga.ROOT/'scripts/ga_reference_update_report.html').read_text()
    temp=root/'report.html.tmp';temp.write_text(template.replace('__DATA__',encoded));temp.replace(root/'report.html')


def execute(root,workers=4,threads=4,retry_failed=False):
    root=Path(root).resolve()
    for name in VARIANTS:
        dest=root/name
        cmd=[sys.executable,str(ga.ROOT/'scripts/ga_pairing.py'),'run','--out',str(dest),
             '--workers',str(workers),'--threads',str(threads)]
        if retry_failed:cmd.append('--retry-failed')
        with (root/(name+'.log')).open('a',buffering=1) as log:
            completed=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        render_report(root)
        if completed.returncode:raise RuntimeError('GA variant '+name+' stopped; see '+str(root/(name+'.log')))
        run=json.loads((dest/'run.json').read_text())
        print(json.dumps({'variant':name,'status':run['status'],'counts':run['counts']}),flush=True)
    validate_finished(root)


def validate_finished(root):
    root=Path(root);baseline=None
    for name in VARIANTS:
        out=root/name;run=json.loads((out/'run.json').read_text())
        pairs=ga.read_csv(out/'pair_results.csv');active=pairs[pairs.status.ne('excluded')]
        if active.status.eq('pending').any():raise ValueError('Pending candidates remain')
        success=pairs[pairs.status.eq('success')]
        if run.get('pilot') and len(success)!=run['planned']:raise ValueError('Pilot did not complete all pairs')
        controls=['pair_id','n_units','n_classes','reference_n_cells','scoring_n_genes','class_labels','missing_labels_removed']
        current=success.reindex(columns=controls).set_index('pair_id')
        if baseline is None:baseline=current
        else:
            common=baseline.index.intersection(current.index)
            if not baseline.loc[common].equals(current.loc[common]):raise ValueError('A/B/C input axes, classes or preprocessing counts differ')
        if name!='A':
            for r in success.itertuples():
                call=json.loads(r.tacco_call)
                if call['calls']!=1 or call['platform_iterations']!=-1:raise ValueError('TACCO override not observed')
                if name=='C':
                    p=list(call['annotation_prior'].values())
                    if len(p)!=int(r.n_classes) or not np.allclose(p,np.full(len(p),1/len(p))):raise ValueError('Prior was not uniform over effective types')
        for r in success.itertuples():
            if any(str(x).strip().lower() in {'unknown','unassigned','unclassified','unannotated','not annotated'} for x in json.loads(r.class_labels)):
                raise ValueError('Unknown class reached GA')
    ga.write_json({'status':'validated','variants':list(VARIANTS),'unit_files_read_back':True,
                   'A_B_C_input_counts_types_equal_on_common_successful_pairs':True,
                   'B_C_actual_tacco_arguments_checked':True},root/'validation.json')
    render_report(root)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare');p.add_argument('--manifest',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--pilot',action='store_true')
    p=sub.add_parser('run');p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--threads',type=int,default=4);p.add_argument('--retry-failed',action='store_true')
    p=sub.add_parser('report');p.add_argument('--out',type=Path,required=True)
    p=sub.add_parser('validate');p.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    if args.command=='prepare':prepare(args.manifest,args.out,args.pilot)
    elif args.command=='run':execute(args.out,args.workers,args.threads,args.retry_failed)
    elif args.command=='validate':validate_finished(args.out)
    else:
        for name in VARIANTS:
            if (args.out/name/'run.json').exists():aggregate_run(args.out/name)


if __name__=='__main__':main()
