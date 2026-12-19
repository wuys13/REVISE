"""Pre-registered gap-typing rule on the 12 dev cases (P2CRC 9 + Rep1 3, seg), from the bench summaries.
Primary: gap macro-F1 (mean over cases). Guardrails: gap rare recall >= random - 0.02 in every case; gap composition L1
(mean) not worse than gap_sample (mean of its seeds). Training-free candidates only; HEDeST shown as today's reference.
Expression: per gap mode, gap PCC (expression_long) and truth ARI (cluster_truth)."""
import sys
from pathlib import Path

import pandas as pd

root = Path(sys.argv[1])
cases = pd.concat([pd.read_csv(root / d / 'decision_by_case.csv') for d in ('summary_gap_v1_dev', 'summary_gap_v1_rep1')])
cases = cases[cases['condition'] == 'seg']
long = pd.concat([pd.read_csv(root / d / 'scores_long.csv') for d in ('summary_gap_v1_dev', 'summary_gap_v1_rep1')])
long = long[long['condition'] == 'seg']
cases = cases.merge(long[['case', 'arm', 'gap_balanced_acc', 'gap_composition_l1']], on=['case', 'arm'], how='left',
                    suffixes=('', '_long'))
for c in ('gap_balanced_acc', 'gap_composition_l1'):
    if c + '_long' in cases:
        cases[c] = cases[c].fillna(cases.pop(c + '_long'))
cases['set'] = cases['case'].str.split('/').str[0].str.replace(r'_part\d', '', regex=True)
metrics = ['gap_acc', 'gap_macro_f1', 'gap_balanced_acc', 'gap_rare_recall', 'gap_composition_l1']
pooled = cases.groupby('arm')[metrics].mean()
pooled['n_cases'] = cases.groupby('arm').size()
pooled['gap_rare_ok_all'] = cases.groupby('arm')['gap_rare_ok'].all()
by_set = cases.pivot_table(index='arm', columns='set', values='gap_macro_f1')
by_set.columns = [f'macro_f1_{c}' for c in by_set.columns]
pooled = pooled.join(by_set)
sample_l1 = pooled.loc[pooled.index.str.startswith('gap_sample_s'), 'gap_composition_l1'].mean()
pooled['composition_ok'] = pooled['gap_composition_l1'] <= sample_l1 + 1e-9
show = pooled[pooled.index.str.startswith(('gap_', 'hedest_official_argmax', 'mhast_hand+hipt', 'random_s0', 'oracle',
                                           'interp_argmax', 'hedest_argmax_hand'))]
pd.set_option('display.width', 250)
print('gap_sample composition L1 (mean of seeds):', round(sample_l1, 4))
print(show.sort_values('gap_macro_f1', ascending=False).round(3).to_string())
cand = show[show.index.str.startswith('gap_') & ~show.index.str.startswith(('gap_sample', 'gap_prior'))]
ok = cand[cand['gap_rare_ok_all'] & cand['composition_ok']]
print('\npassing guardrails:', list(ok.sort_values('gap_macro_f1', ascending=False).index))
if len(ok):
    print('CHOSEN gap arm:', ok['gap_macro_f1'].idxmax())
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
pooled.to_csv(out / 'gap_pooled_12cases.csv')
cases.to_csv(out / 'gap_by_case.csv', index=False)

# expression and truth ARI
expr = pd.concat([pd.read_csv(p) for p in root.glob('cases/*/off*/seg/expression_scores.csv')])
expr = expr[expr['part'] == 'gap']
expr['base'] = expr['arm'].str.split('@').str[0]
expr['mode'] = expr['arm'].str.split('@').str[1].fillna('weighted')
ct = pd.concat([pd.read_csv(p) for p in root.glob('cases/*/off*/seg/cluster_truth.csv')])
ct['base'] = ct['arm'].str.split('@').str[0]
ct['mode'] = ct['arm'].str.split('@').str[1].fillna('weighted')
e = expr.groupby(['base', 'mode'])[['PCC', 'MSE']].mean()
c = ct.groupby(['base', 'mode'])[['ARI', 'NMI', 'in_ARI', 'gap_ARI', 'clusters']].mean()
c['n_cases'] = ct.groupby(['base', 'mode']).size()
joined = e.join(c, how='outer')
print('\n', joined.round(3).to_string())
joined.to_csv(out / 'gap_expression_truth_ari.csv')
ct.to_csv(out / 'cluster_truth_by_case.csv', index=False)
