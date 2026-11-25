#!/usr/bin/env python3
"""One fixed GA ablation; reuse the existing scheduler and original results."""
from contextlib import contextmanager
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
import pandas as pd
import ga_pairing as ga

EXPERIMENT = {'name': 'platform_off', 'tacco_kwargs': {'platform_iterations': -1}}
UNIFORM_EXPERIMENT = {'name': 'uniform_prior', 'tacco_kwargs': {'platform_iterations': -1, 'annotation_prior': 'uniform_over_reference_types'}}
MATCH = ['same_patient_same_sample', 'same_patient_same_state']


def axis_hash(ids):
    return hashlib.sha256(json.dumps(list(ids), ensure_ascii=False).encode()).hexdigest()


def experiment_hash(base, experiment):
    return hashlib.sha256(json.dumps({'base': base, 'experiment': experiment}, sort_keys=True).encode()).hexdigest()


@contextmanager
def platform_off(experiment, module=None):
    if experiment not in (EXPERIMENT, UNIFORM_EXPERIMENT):
        raise ValueError('Unsupported experiment settings')
    if module is None:
        from revise.backend.ops.tacco_runtime import require_tacco
        module = require_tacco().tl
    original = module.annotate
    observed = {'calls': 0}

    def annotate(*args, **kwargs):
        if 'platform_iterations' in kwargs:
            raise RuntimeError('Unexpected pre-existing platform override')
        kwargs['platform_iterations'] = -1
        if experiment == UNIFORM_EXPERIMENT:
            if 'annotation_prior' in kwargs:
                raise RuntimeError('Unexpected pre-existing prior override')
            reference = args[1] if len(args) > 1 else kwargs['reference']
            key = args[2] if len(args) > 2 else kwargs['annotation_key']
            labels = reference.obs[key].dropna().unique().tolist()
            kwargs['annotation_prior'] = pd.Series(1.0 / len(labels), index=labels)
            observed['annotation_prior'] = kwargs['annotation_prior'].to_dict()
        observed.update(calls=observed['calls'] + 1,
                        platform_iterations=-1, multi_center=kwargs.get('multi_center'),
                        lamb=kwargs.get('lamb'))
        print('EXPERIMENT_TACCO', json.dumps(observed, sort_keys=True), flush=True)
        return original(*args, **kwargs)

    module.annotate = annotate
    try:
        yield observed
        if observed['calls'] != 1:
            raise RuntimeError('Expected exactly one public TACCO GA call')
    finally:
        module.annotate = original


def check_baseline(out, pair, units, result, run):
    baseline = ga.read_csv(Path(out) / 'baseline_pairs.csv').set_index('pair_id').loc[pair.pair_id]
    if axis_hash(units.st_unit_id.tolist()) != run['baseline_spot_axes'][pair.st_id]:
        raise ValueError('ST spot axis differs from original GA')
    for key in ['n_units', 'n_classes', 'scoring_n_genes', 'reference_n_cells', 'missing_labels_removed']:
        if int(result[key]) != int(baseline[key]):
            raise ValueError(f'Baseline {key} differs: {baseline[key]} -> {result[key]}')
    if sorted(json.loads(result['class_labels'])) != sorted(json.loads(baseline.class_labels)):
        raise ValueError('Cell type set differs from original GA')
    if result['effective_algorithm_hash'] != (baseline.get('base_algorithm_hash') or baseline.effective_algorithm_hash):
        raise ValueError('Base scientific configuration differs from original GA')


def prepare(source, out, uniform_prior=False):
    source, out = Path(source).resolve(), Path(out).resolve()
    if out.exists():
        raise FileExistsError(out)
    baseline = ga.read_csv(source / 'pair_results.csv')
    selected = baseline[baseline.status == 'success'].copy()
    if len(selected) != 1299 or selected.pair_id.duplicated().any():
        raise ValueError('Expected the fixed 1299 successful source pairs')
    old = json.loads((source / 'run.json').read_text())
    if uniform_prior:
        if old.get('experiment') != EXPERIMENT or old['status'] != 'complete':
            raise ValueError('Uniform prior requires the complete platform-off control')
        historical = ga.read_csv(source / 'baseline_pairs.csv')
        baseline = pd.concat([selected, historical[~historical.pair_id.isin(selected.pair_id)]], ignore_index=True).fillna('')
    sts, refs = [ga.read_csv(source / n) for n in ['st_meta.csv', 'sc_meta.csv']]
    path_changes = []
    for frame, idcol, origin in [(sts, 'st_id', 'original_st_input_identity'),
                                  (refs, 'sc_id', 'original_sc_input_identity')]:
        if uniform_prior:
            continue  # Preserve verified current identities, including approved relocations.
        if selected.groupby(idcol)[origin].nunique().max() != 1:
            raise ValueError('Conflicting historical input identities')
        mapping = selected.drop_duplicates(idcol).set_index(idcol)[origin]
        frame['input_identity'] = frame[idcol].map(mapping).fillna('')
        for i, row in frame[frame.input_identity.ne('')].iterrows():
            old_identity = json.loads(row.input_identity)
            if old_identity['path'] != row.path:
                path_changes.append(dict(id=row[idcol], historical_path=old_identity['path'], current_path=row.path,
                                         size=old_identity['size'], mtime_ns=old_identity['mtime_ns']))
                # Metadata-approved relocation; the worker still verifies the
                # historical size/mtime against the current physical file.
                frame.loc[i, 'input_identity'] = json.dumps(dict(old_identity, path=row.path), sort_keys=True)
    axes = {}
    for sid, rows in selected.groupby('st_id'):
        u = pd.read_csv(source / 'unit_metrics' / (rows.iloc[0].pair_id + '.csv.gz'),
                        dtype={'st_unit_id': str}, usecols=['st_unit_id'])
        axes[sid] = axis_hash(u.st_unit_id.tolist())
    tasks = selected[['st_id', 'sc_id', 'phase', 'relation', 'matched', 'pair_id']].copy()
    tasks['status'], tasks['reason'] = 'pending', ''
    out.mkdir(parents=True); (out / 'unit_metrics').mkdir()
    for name, frame in [('st_meta', sts), ('sc_meta', refs), ('pair_results', tasks), ('baseline_pairs', baseline)]:
        ga.write_csv(frame, out / (name + '.csv'))
    run = dict(created=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), status='prepared',
               artifact_type='ga_prior_ablation' if uniform_prior else 'ga_platform_ablation',
               experiment=UNIFORM_EXPERIMENT if uniform_prior else EXPERIMENT,
               source_run=str(source), commit=old['commit'], config=old['config'],
               code_root=str(ga.ROOT), code_sha256=ga.code_identity(), interpreter=sys.executable,
               n_st=len(sts), n_sc=len(refs), planned=1299, baseline_spot_axes=axes,
               baseline_source_sha256={name: hashlib.sha256((source / name).read_bytes()).hexdigest()
                                       for name in ['pair_results.csv', 'st_meta.csv', 'sc_meta.csv', 'run.json']},
               historical_coverage=baseline.status.value_counts().to_dict(),
               input_path_reconciliations=path_changes,
               aggregation='spot_equal_median', comparison='same complete candidates; patient equal; ties half win; 5000 paired patient bootstrap, seed 42')
    ga.write_json(run, out / 'run.json')
    ga.aggregate(out)
    print(json.dumps({'out': str(out), 'planned': len(tasks), 'phases': tasks.phase.value_counts().to_dict()}))


def compare(baseline, current, sts, current_label='platform_off'):
    """Never drop a failed candidate to make its ST appear complete."""
    metadata = sts.set_index('st_id')
    current = current.set_index('pair_id', drop=False)
    samples, coverage = [], []
    for view in ['within', 'all']:
        base = baseline if view == 'all' else baseline[baseline.phase.astype(int) == 1]
        for sid, planned in base.groupby('st_id', sort=False):
            expected = planned[planned.status != 'excluded']
            reason = ''
            if expected.empty or not expected.status.eq('success').all():
                reason = 'source_candidates_incomplete'
            elif not expected.relation.isin(MATCH).any() or expected.relation.isin(MATCH).all():
                reason = 'no_matched_or_other_reference'
            elif not expected.pair_id.isin(current.index).all():
                reason = 'new_candidates_absent'
            elif not current.loc[expected.pair_id, 'status'].eq('success').all():
                reason = 'new_candidates_incomplete'
            coverage.append(dict(view=view, st_id=sid, eligible=not reason, reason=reason,
                                 source_complete=bool(len(expected) and expected.status.eq('success').all()),
                                 expected_candidates=len(expected)))
            if reason:
                continue
            new = current.loc[expected.pair_id]
            positive = expected.relation.isin(MATCH).to_numpy()
            meta = metadata.loc[sid]
            for version, rows in [('original', expected), (current_label, new)]:
                for metric in ga.METRICS:
                    values = rows[metric].to_numpy(dtype=float)
                    ranks = pd.Series(values).rank(ascending=False, method='min').to_numpy()
                    diff = values[positive, None] - values[None, ~positive]
                    winners = values == values.max()
                    samples.append(dict(view=view, st_id=sid, patient=meta.sc_cohort+'::'+meta.matched_patient,
                        metric=metric, version=version, concordance=float(((diff > 0)+.5*(diff == 0)).mean()),
                        mean_matched_rank=float(ranks[positive].mean()), score_gap=float(values[positive].mean()-values[~positive].mean()),
                        exclusive_top1=float(winners.sum() == 1 and (winners & positive).any()),
                        tied_top1=float(winners.sum() > 1 and (winners & positive).any()),
                        top1_any=bool((winners & positive).any()), n_candidates=len(values)))
    cols = ['view','st_id','patient','metric','version','concordance','mean_matched_rank','score_gap','exclusive_top1','tied_top1','top1_any','n_candidates']
    samples = pd.DataFrame(samples, columns=cols)
    summary = []
    for (view, metric), b in samples.groupby(['view', 'metric']):
        raw = b[b.version == 'original'].groupby('patient').concordance.mean().sort_index()
        rng = np.random.default_rng(42); draws = rng.integers(len(raw), size=(5000, len(raw)))
        for version in ['original', current_label]:
            rows = b[b.version == version]
            patient = rows.groupby('patient').mean(numeric_only=True).reindex(raw.index)
            values = patient.concordance.to_numpy(); delta = values - raw.to_numpy()
            boot = values[draws].mean(axis=1); db = delta[draws].mean(axis=1)
            summary.append(dict(view=view, metric=metric, version=version, st_count=len(rows), patients=len(raw),
                concordance=float(values.mean()), ci_low=float(np.quantile(boot,.025)), ci_high=float(np.quantile(boot,.975)),
                delta_vs_original=float(delta.mean()), delta_ci_low=float(np.quantile(db,.025)), delta_ci_high=float(np.quantile(db,.975)),
                mean_matched_rank=float(patient.mean_matched_rank.mean()), mean_gap_to_other=float(patient.score_gap.mean()),
                exclusive_top1=float(patient.exclusive_top1.mean()), tied_top1=float(patient.tied_top1.mean()),
                fraction_beating_other=float(values.mean()), top1_st_count=int(rows.top1_any.sum())))
    summary_cols = ['view','metric','version','st_count','patients','concordance','ci_low','ci_high','delta_vs_original','delta_ci_low','delta_ci_high','mean_matched_rank','mean_gap_to_other','exclusive_top1','tied_top1','fraction_beating_other','top1_st_count']
    return samples, pd.DataFrame(summary, columns=summary_cols), pd.DataFrame(coverage)


def records(frame):
    return json.loads(frame.to_json(orient='records', double_precision=15))


def augment_report(out, destination, payload, pairs, sts):
    baseline = ga.read_csv(Path(out) / 'baseline_pairs.csv')
    baseline, _ = ga.rank_scores(baseline, sts)
    current_label = payload['run']['experiment']['name']
    samples, summary, coverage = compare(baseline, pairs, sts, current_label)
    for name, frame in [('sample_comparison', samples), ('comparison', summary), ('comparison_coverage', coverage)]:
        ga.write_csv(frame, Path(destination) / (name + '.csv'))
    # Full rectangular display retains excluded and historically uncomputed cells.
    outside = baseline[~baseline.pair_id.isin(pairs.pair_id)]
    displayed = pd.concat([pairs, outside], ignore_index=True)
    columns = ['st_id','sc_id','pair_id','phase','relation','matched','status','reason','n_classes','reference_n_cells','scoring_n_genes']
    columns += [m+s for m in ga.METRICS for s in ['', '_rank_all', '_rank_within']]
    payload['pairs'] = records(displayed.reindex(columns=columns))
    payload['patient'] = records(summary[summary.version == current_label])
    payload['platform_comparison'] = dict(original_pairs=records(baseline.reindex(columns=columns)),
        summary=records(summary), samples=records(samples), coverage=records(coverage),
        historical_coverage=baseline.status.value_counts().to_dict())
    if current_label == 'uniform_prior':
        allocations = []
        for row in pairs[pairs.status == 'success'].itertuples():
            for item in json.loads(row.type_allocation):
                allocations.append(dict(st_id=row.st_id, sc_id=row.sc_id, **item))
        allocation = pd.DataFrame(allocations, columns=['st_id','sc_id','cell_type','cell_fraction','rna_fraction','uniform_prior','mean_weight','winner_fraction'])
        ga.write_csv(allocation, Path(destination) / 'type_allocation.csv')
        payload['type_allocation'] = records(allocation)
    # CSV readback confirms the source used for the embedded summary.
    saved = pd.read_csv(Path(destination) / 'comparison.csv', float_precision='round_trip')
    if records(saved) != records(summary):
        raise ValueError('Comparison CSV readback differs from HTML data')
    return payload


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--uniform-prior', action='store_true')
    args = parser.parse_args()
    prepare(args.source, args.out, args.uniform_prior)
