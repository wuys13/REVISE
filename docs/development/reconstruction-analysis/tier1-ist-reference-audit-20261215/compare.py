import sys, json
import pandas as pd, numpy as np
from scipy.stats import spearmanr
pd.set_option('display.width', 320); pd.set_option('display.max_columns', 80); pd.set_option('display.max_rows', 300)
src, out = sys.argv[1], sys.argv[2]
D = 'docs/development/reconstruction-analysis/tier1-ist-refinement-20261215/'
a = pd.read_csv(src + '/reference_audit_slices.csv').set_index('sample_id')
t = pd.read_csv(src + '/reference_audit_types.csv')
s = pd.read_csv(D + 'diag/slices.csv').set_index('sample_id')
m = pd.read_csv(D + 'ist_metrics_by_slice.csv').pivot(index='sample_id', columns='metric', values=['REVISE', 'Raw'])
sub = []
batch = []
for sid, r in a.iterrows():
    col = r['reference_subtype_column']
    key = f'reference_within_type_shares.{col}.within_type_share'
    sub.append(r[key] if isinstance(col, str) and key in a.columns else np.nan)
    best = ('', np.nan)
    for c in a.columns:
        if c.startswith('reference_within_type_shares.') and c.endswith('.within_type_share') and pd.notna(r[c]):
            name = c.split('.', 1)[1].rsplit('.', 1)[0]
            if any(k in name.lower() for k in ('patient', 'orig.ident', 'donor', 'sample', 'batch', 'cohort', 'technology')) and (np.isnan(best[1]) or r[c] > best[1]):
                best = (name, r[c])
    batch.append(best)
c = lambda who, f: a[f'clustering.{who}.selected.{f}']
o = pd.DataFrame({
    'platform': a.platform, 'route': np.where(a.route.str.contains('sp'), 'sp-SVC', 'sc-SVC'),
    'cells': a.scored_units, 'genes': a.genes_used, 'raw_median_counts': a.raw_median_counts,
    'level1_types': a.level1_types, 'largest_type': a.largest_type, 'largest_share': a.largest_share, 'resolution': a.resolution,
    'ari_raw_full': s.raw_a1_ari, 'ari_revise_full': s.a1_ari, 'clusters_raw_full': s.raw_leiden_clusters, 'clusters_revise_full': s.leiden_clusters,
    'ari_kmatched_raw': m[('Raw', 'A1_ARI_kmatched')], 'ari_kmatched_revise': m[('REVISE', 'A1_ARI_kmatched')],
    'ari_raw': c('Raw', 'ari'), 'ari_revise': c('REVISE', 'ari'), 'ari_reference': c('reference', 'ari'),
    'clusters_raw': c('Raw', 'clusters'), 'clusters_revise': c('REVISE', 'clusters'), 'clusters_reference': c('reference', 'clusters'),
    'completeness_raw': c('Raw', 'completeness'), 'completeness_revise': c('REVISE', 'completeness'), 'completeness_reference': c('reference', 'completeness'),
    'homogeneity_raw': c('Raw', 'homogeneity'), 'homogeneity_revise': c('REVISE', 'homogeneity'), 'homogeneity_reference': c('reference', 'homogeneity'),
    'reference_cells': a.reference_cells, 'reference_level2': a.reference_level2, 'reference_subtype_column': a.reference_subtype_column,
    'reference_within_by_level2': sub, 'reference_batch_column': [b[0] for b in batch], 'reference_within_by_batch': [b[1] for b in batch],
    'revise_within_by_svc': a['revise_within_type_shares.SVC_cluster'], 'revise_within_by_level2': a['revise_within_type_shares.revise_Level2'],
    'between_raw': a['clustering.Raw.between_type_variance'], 'between_revise': a['clustering.REVISE.between_type_variance'], 'between_reference': a['clustering.reference.between_type_variance'],
    'type_means_reference_vs_raw': a['reference_vs_raw_type_means.centred_median'], 'type_means_revise_vs_raw': a['revise_vs_raw_type_means.centred_median'],
    'raw_knn_same_type': s.raw_knn_same_type,
    'capped_types': a[[x for x in a.columns if x.startswith('reference_capped.')]].notna().sum(axis=1),
    'reference_types_missing': a.reference_types_missing,
})
o['delta_full'] = o.ari_revise_full - o.ari_raw_full
o['reference_minus_revise'] = o.ari_reference - o.ari_revise
o['regime'] = np.select([o.route == 'sp-SVC', o.ari_reference < 0.35, o.reference_minus_revise > 0.2], ['sp-SVC', 'reference_split', 'reconstruction_split'], 'follows_reference')
o = o.sort_values(['route', 'delta_full'])
o.round(4).to_csv(out + '/ist_slice_comparison.csv')
show = ['route', 'level1_types', 'largest_share', 'genes', 'ari_raw_full', 'ari_revise_full', 'ari_raw', 'ari_revise', 'ari_reference', 'clusters_raw', 'clusters_revise', 'clusters_reference', 'reference_cells', 'reference_level2', 'reference_within_by_level2', 'reference_within_by_batch', 'revise_within_by_svc', 'type_means_reference_vs_raw', 'capped_types', 'regime']
x = o[show].copy(); x.index = x.index.str.split('__').str[0].str[:10] + '|' + x.index.str.split('__').str[2].str[:18]
x.columns = ['route', 'L1', 'big', 'genes', 'RawF', 'RevF', 'Raw', 'Rev', 'Ref', 'kRaw', 'kRev', 'kRef', 'refN', 'L2', 'L2share', 'batch', 'svc', 'tm', 'cap', 'regime']
print(x.round(2).to_string())
print(o.groupby('regime')[['ari_raw_full', 'ari_revise_full', 'ari_reference', 'ari_revise', 'ari_raw', 'largest_share', 'level1_types', 'reference_within_by_level2']].median().round(2).to_string())
print(o.regime.value_counts().to_string())
sc = o[o.route == 'sc-SVC']
print('\nSpearman over', len(sc), 'sc-SVC slices')
rows = []
for f in ['ari_reference', 'completeness_reference', 'clusters_reference', 'level1_types', 'largest_share', 'genes', 'raw_median_counts', 'cells', 'reference_cells', 'reference_level2', 'reference_within_by_level2', 'revise_within_by_svc', 'type_means_reference_vs_raw', 'raw_knn_same_type', 'ari_raw', 'capped_types', 'between_reference']:
    r = {'factor': f}
    for y in ['ari_revise_full', 'delta_full', 'ari_raw_full', 'reference_minus_revise']:
        k = sc[[f, y]].dropna(); q = spearmanr(k[f], k[y]); r[y] = round(q.statistic, 2); r[y + '_p'] = round(q.pvalue, 3)
    rows.append(r)
q = pd.DataFrame(rows); q.to_csv(out + '/ist_factor_rank_correlations.csv', index=False); print(q.to_string())

# per type: clusters in REVISE against the reference draw and Raw, by spatial cells per reference cell
t['route'] = t.sample_id.map(o.route); t['regime'] = t.sample_id.map(o.regime)
t['cells_per_donor'] = t.sample_id.map(o.cells) * t.spatial_share / t.reference_cells
t['capped'] = t.spatial_cells_in_sample > t.reference_cells          # reference draw smaller than the spatial sample of the type
t['excess_reference'] = t.REVISE_effective - t.reference_effective
t['excess_raw'] = t.REVISE_effective - t.Raw_effective
ty = t[(t.route == 'sc-SVC') & (t.spatial_cells_in_sample >= 200)]
ty.round(4).to_csv(out + '/ist_type_comparison.csv', index=False)
for label, g in [('all', ty), ('uncapped', ty[~ty.capped])]:
    for y in ['excess_reference', 'excess_raw']:
        k = g[['cells_per_donor', y]].dropna(); q = spearmanr(k.cells_per_donor, k[y])
        print(f'types {label}: cells_per_donor vs {y}: rho={q.statistic:.2f} p={q.pvalue:.2g} n={len(k)}')
