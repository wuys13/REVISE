#!/usr/bin/env python3
"""Re-evaluate saved GA scores with our pairing chain on top of the collaborator's master metadata.

No GA is rerun: spot-aggregated scores come from the frozen run directory. The master tables are
fetched read-only from qz at every run (or taken from an earlier fetched copy with --master); the
candidate and positive rules in ga_pairing_chain are recomputed in memory and no derived metadata
file is written. The derived tables live only in report_data.json.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ga_pairing as ga  # noqa: E402
from ga_pairing_chain import IMMUNE, QZ_PYTHON, RULES, THRESHOLD, derive, load_master, revise_pairs, revised_targets  # noqa: E402,F401
from ga_reference_update import METHODS, VARIANTS, evaluate, records, score_column  # noqa: E402


def comparison(source, revised):
    rows = []
    for variant in VARIANTS:
        for label, path in [('before', source / variant), ('after', revised / variant)]:
            s = pd.read_csv(path / 'topk_summary.csv')
            for r in s[s.cancer.eq('all')].itertuples():
                rows.append(dict(variant=variant, version=label, method=r.method, metric=r.metric, view=r.view, n_st=r.n_st,
                                 top1=r.top1_hits, top3=r.top3_hits, top5=r.top5_hits))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--source', type=Path, required=True, help='frozen run directory with A/B/C')
    ap.add_argument('--probe', type=Path, required=True, help='label audit directory with probe/sc/{sc_id}.npz')
    ap.add_argument('--evidence', type=Path, required=True, help='public_evidence.json with emt_selected_sdrf')
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--qz', type=Path, help='qz-runner script: fetch the master tables read-only into OUT/master_source')
    group.add_argument('--master', type=Path, help='an earlier fetched master_source directory (offline re-render)')
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    master_dir = args.master or args.out / 'master_source'
    if args.qz:
        subprocess.run([QZ_PYTHON, str(Path(__file__).with_name('ga_pairing_chain.py')), 'fetch', '--qz', str(args.qz), '--out', str(master_dir)], check=True)
    sdrf = json.loads(args.evidence.read_text())['emt_selected_sdrf']
    frozen = ga.read_csv(args.source / 'A' / 'sc_meta.csv').sc_id
    sts, refs, targets = derive(load_master(master_dir), frozen, args.probe / 'probe' / 'sc', sdrf)
    excluded = set(refs.sc_id[refs.immune_only])
    sts_eval = sts[sts.benchmark_track.eq('tumor_delivery')]
    runs = {}
    for variant in VARIANTS:
        out = args.out / variant
        out.mkdir(parents=True)
        pairs = revise_pairs(ga.read_csv(args.source / variant / 'pair_results.csv'), targets, excluded)
        pairs, sample, summary = evaluate(pairs, sts_eval)
        for frame, name in [(pairs, 'pair_results.csv'), (sample, 'topk_by_st.csv'), (summary, 'topk_summary.csv')]:
            ga.write_csv(frame, out / name)
        run = json.loads((args.source / variant / 'run.json').read_text())
        columns = ['pair_id', 'st_id', 'sc_id', 'phase', 'relation', 'matched', 'status', 'reason', 'n_units', 'n_classes',
                   'reference_n_raw', 'reference_n_cells', 'missing_labels_removed', 'unknown_labels_removed', 'scoring_n_genes']
        columns += [score_column(m, a) + s for a in METHODS for m in ga.METRICS for s in ['', '_rank_within', '_rank_all']]
        runs[variant] = {'run': run, 'counts': pairs.status.value_counts().to_dict(), 'pairs': records(pairs.reindex(columns=columns)),
                         'summary': records(summary), 'samples': records(sample)}
    compare = comparison(args.source, args.out)
    ga.write_csv(compare, args.out / 'topk_before_after.csv')
    master = json.loads((master_dir / 'master.json').read_text())
    revision = dict(date=time.strftime('%Y-%m-%d'), rules=RULES, threshold=THRESHOLD, immune_labels=sorted(IMMUNE),
                    master=master, master_dir=os.path.relpath(master_dir, args.out),
                    excluded=records(refs[refs.immune_only][['sc_id', 'nonimmune_fraction']]),
                    targets=records(targets[targets.evaluation_sc_id.ne(targets.meta_evaluation_sc_id) | targets.target_rule.ne('registered')]),
                    comparison=records(compare), original_report='../20261026_reference_v2/report.html',
                    evidence=['docs/development/ga-emtab-cross-library-pairing-receipt-20261104.json',
                              'docs/development/ga-emtab-cause-check-receipt-20261104.json',
                              'docs/development/ga-immune-only-excluded-receipt-20261104.json'])
    payload = dict(snapshot_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), sts=records(sts), scs=records(refs),
                   runs=runs, revision=revision)
    ga.write_json(payload, args.out / 'report_data.json')
    encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False).replace('</', '<\\/')
    template = (Path(__file__).resolve().parent / 'ga_reference_update_report.html').read_text()
    (args.out / 'report.html').write_text(template.replace('__DATA__', encoded))
    print(json.dumps({'excluded': len(excluded), 'evaluable_st': int(sample[sample.method.eq('median') & sample.metric.eq('confidence') & sample.view.eq('within')].eligible.sum())}))


if __name__ == '__main__':
    main()
