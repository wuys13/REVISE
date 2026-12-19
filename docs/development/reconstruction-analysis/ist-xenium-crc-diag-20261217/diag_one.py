"""Why REVISE (iST v2) loses A1 ARI to Raw on Xenium 10x CRC: one section, run on QZ.

Reruns the stored --cluster-only scorer commands (REVISE v2 receipt, Raw A1 receipt) in-process via
tier1_fig3_examples._capture_case and analyses what the scorer clustered. Read-only on all inputs.
"""
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
A1 = R / 'tier1_a1_raw_resolution_20261214'
V2 = R / 'tier1_ist_refine_v2_20261216/score/work'
EX = R / 'fig3_examples_20261215/scripts_v13b/tier1_fig3_examples.py'
sid, out_root = sys.argv[1], Path(sys.argv[2])
out = out_root / sid
out.mkdir(parents=True, exist_ok=True)
scratch = Path('/root/revise_scratch/ist_xenium_crc_diag_20261217') / sid

spec = importlib.util.spec_from_file_location('fx', EX)
fx = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fx)
sys.path.insert(0, str(A1 / 'scripts'))
import tier1_metrics as tm  # noqa: E402
from sklearn.metrics import adjusted_rand_score as ARI, normalized_mutual_info_score as NMI  # noqa: E402
from scipy.stats import rankdata  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

res_copy = out / 'resolution.json'
shutil.copyfile(A1 / 'work' / sid / 'resolution.json', res_copy)


def run(method, receipt):
    argv = list(json.loads(Path(receipt).read_text())['argv'])
    if '--cluster-only' not in argv:
        argv.append('--cluster-only')
    argv = fx._set(argv, '--out', out / method / 'scoring.csv')
    argv = fx._set(argv, '--detail', scratch / method)
    argv = fx._set(argv, '--resolution-file', res_copy)
    (out / method).mkdir(exist_ok=True)
    (out / method / 'scoring.csv').unlink(missing_ok=True)
    seen = fx._capture_case(tm, argv)
    return seen, argv


rev, rev_argv = run('REVISE', V2 / sid / 'REVISE' / 'receipt.json')
raw, raw_argv = run('Raw', A1 / 'work' / sid / 'Raw' / 'receipt.json')
report = dict(sample_id=sid, resolution=raw['resolution'])

ids_rev = pd.Index(rev['block'].obs_names.astype(str))
ids_raw = pd.Index(raw['block'].obs_names.astype(str))
common = ids_rev.intersection(ids_raw)
ir, iw = ids_rev.get_indexer(common), ids_raw.get_indexer(common)
lab = rev['block'].obs['_label'].astype(str).to_numpy()[ir]
assert (lab == raw['block'].obs['_label'].astype(str).to_numpy()[iw]).all()
c_rev = np.asarray(rev['clusters']).astype(str)[ir]
c_raw = np.asarray(raw['clusters']).astype(str)[iw]
report.update(n_units=len(common), ARI_REVISE=ARI(lab, c_rev), ARI_Raw=ARI(lab, c_raw),
              NMI_REVISE=NMI(lab, c_rev), NMI_Raw=NMI(lab, c_raw))

# 1. composition and contingency
comp = pd.Series(lab).value_counts()
report['composition'] = {k: int(v) for k, v in comp.items()}
report['top_type'], report['top_type_fraction'] = comp.index[0], float(comp.iloc[0] / comp.sum())
for name, cl in (('REVISE', c_rev), ('Raw', c_raw)):
    ct = pd.crosstab(pd.Series(cl, name='cluster'), pd.Series(lab, name='Level1'))
    ct.to_csv(out / f'contingency_{name}.csv')
    # majority-label merge = ARI ceiling of this clustering's purity
    maj = ct.idxmax(axis=1)
    merged = pd.Series(cl).map(maj).to_numpy()
    report[f'{name}_clusters'] = int(ct.shape[0])
    report[f'{name}_purity'] = float(ct.max(axis=1).sum() / ct.values.sum())
    report[f'{name}_ARI_after_majority_merge'] = ARI(lab, merged)
    # per type: how many clusters hold >= 5% of it, and the share of its largest cluster
    per = {}
    for t in comp.index:
        col = ct[t] / ct[t].sum()
        per[t] = dict(n=int(comp[t]), clusters_ge5pct=int((col >= 0.05).sum()), largest_share=float(col.max()),
                      largest_cluster_purity=float(ct.loc[col.idxmax(), t] / ct.loc[col.idxmax()].sum()))
    report[f'{name}_per_type'] = per

# ARI if only the top type's split were undone in REVISE (its clusters with majority = top type merged)
ct = pd.crosstab(c_rev, lab)
top = report['top_type']
top_clusters = [c for c in ct.index if ct.loc[c].idxmax() == top]
c_fix = np.where(np.isin(c_rev, top_clusters), 'TOP', c_rev)
report['REVISE_top_type_clusters'] = {c: int(ct.loc[c].sum()) for c in top_clusters}
report['REVISE_ARI_top_type_merged'] = ARI(lab, c_fix)
report['REVISE_NMI_top_type_merged'] = NMI(lab, c_fix)

# 2. A1 grid for both methods (0.3/0.5/0.8) and a coarser grid for context
grid = {}
for name, seen, ids in (('REVISE', rev, ir), ('Raw', raw, iw)):
    for r in (0.05, 0.1, 0.3, 0.5, 0.8):
        cl, _ = tm.leiden_at(seen['emb'], r, 0)
        cl = np.asarray(cl).astype(str)[ids]
        grid[f'{name}@{r}'] = dict(clusters=int(len(set(cl))), ARI=ARI(lab, cl), NMI=NMI(lab, cl))
report['grid'] = grid

# 3. the split of the top type: is it in the measured data?
in_top = lab == top
sub = c_rev[in_top]
vc = pd.Series(sub).value_counts()
report['top_type_REVISE_subclusters'] = {k: int(v) for k, v in vc.items()}
if len(vc) < 2 or vc.iloc[1] < 500:
    report['top_type_not_split'] = True
    (out / 'report.json').write_text(json.dumps(report, indent=1, default=float))
    print('DIAG-ONE-DONE', sid, 'top type not split', json.dumps({k: report[k] for k in ('ARI_REVISE', 'ARI_Raw', 'top_type', 'top_type_fraction')}), flush=True)
    sys.exit(0)
a_name, b_name = vc.index[0], vc.index[1]
xy = np.asarray(raw['block'].obsm['spatial'], dtype=float)[iw][in_top, :2]
# spatial coherence: share of the 10 nearest top-type neighbours in the same REVISE subcluster vs. permuted labels
tree = cKDTree(xy)
_, nn = tree.query(xy, k=11)
same = (sub[nn[:, 1:]] == sub[:, None]).mean()
rng = np.random.default_rng(0)
perm = rng.permutation(sub)
same_perm = (perm[nn[:, 1:]] == perm[:, None]).mean()
report['top_split_spatial_same_neighbour'] = float(same)
report['top_split_spatial_same_neighbour_permuted'] = float(same_perm)
# Raw clusters at 0.8 inside the top type vs the REVISE split
raw08, _ = tm.leiden_at(raw['emb'], 0.8, 0)
raw08 = np.asarray(raw08).astype(str)[iw][in_top]
report['top_split_vs_Raw08_ARI_within_top'] = ARI(sub, raw08)
pd.crosstab(pd.Series(sub, name='REVISE_sub'), pd.Series(raw08, name='Raw_0.8')).to_csv(out / 'top_split_vs_raw08.csv')
# spatially smoothed measured profile: Raw within-top Leiden on 10-NN spatially averaged expression is too heavy;
# instead gene-level separation between the two largest REVISE subclusters, measured (Raw) vs REVISE
Xr = raw['block'].X
Xv = rev['block'].X
genes = [g for g in raw['block'].var_names if g in set(rev['block'].var_names)]
gr = raw['block'].var_names.get_indexer(genes)
gv = rev['block'].var_names.get_indexer(genes)
rows_top = np.flatnonzero(in_top)
ia = rows_top[sub == a_name]
ib = rows_top[sub == b_name]
ia = rng.choice(ia, min(len(ia), 15000), replace=False)
ib = rng.choice(ib, min(len(ib), 15000), replace=False)


def dense(X, rows, cols):
    M = X[rows][:, cols]
    return np.asarray(M.toarray() if hasattr(M, 'toarray') else M, dtype=np.float32)


def auroc(A, B):
    M = np.vstack([A, B])
    rk = rankdata(M, axis=0)
    u = rk[:len(A)].sum(0) - len(A) * (len(A) + 1) / 2
    return u / (len(A) * len(B))


rows_rev = ir
rows_raw = iw
Ar, Br = dense(Xr, rows_raw[ia], gr), dense(Xr, rows_raw[ib], gr)
Av, Bv = dense(Xv, rows_rev[ia], gv), dense(Xv, rows_rev[ib], gv)
au_raw, au_rev = auroc(Ar, Br), auroc(Av, Bv)
# measured, spatially smoothed (mean over 10 nearest top-type neighbours) to remove per-cell sparsity
Xtop_raw = dense(Xr, rows_raw[rows_top], gr)
pos = {r: i for i, r in enumerate(rows_top)}
nn_a = nn[[pos[r] for r in ia]]
nn_b = nn[[pos[r] for r in ib]]
As = Xtop_raw[nn_a].mean(1)
Bs = Xtop_raw[nn_b].mean(1)
au_smooth = auroc(As, Bs)
g = pd.DataFrame(dict(gene=genes, auroc_Raw=au_raw, auroc_Raw_smoothed10=au_smooth, auroc_REVISE=au_rev,
                      mean_Raw_a=Ar.mean(0), mean_Raw_b=Br.mean(0), mean_REVISE_a=Av.mean(0), mean_REVISE_b=Bv.mean(0)))
g['sep_Raw'] = (g.auroc_Raw - 0.5).abs()
g['sep_REVISE'] = (g.auroc_REVISE - 0.5).abs()
g['sep_Raw_smoothed'] = (g.auroc_Raw_smoothed10 - 0.5).abs()
g.sort_values('sep_REVISE', ascending=False).to_csv(out / 'top_split_genes.csv', index=False)
top20 = g.sort_values('sep_REVISE', ascending=False).head(20)
report['top_split_a_b'] = [a_name, b_name]
report['top_split_genes_top20_by_REVISE'] = top20[['gene', 'auroc_REVISE', 'auroc_Raw', 'auroc_Raw_smoothed10']].round(3).to_dict('records')
report['top_split_genes_top20_by_Raw_smoothed'] = g.sort_values('sep_Raw_smoothed', ascending=False).head(20)[
    ['gene', 'auroc_REVISE', 'auroc_Raw', 'auroc_Raw_smoothed10']].round(3).to_dict('records')
report['top_split_n_genes_sep>0.25'] = dict(REVISE=int((g.sep_REVISE > 0.25).sum()), Raw=int((g.sep_Raw > 0.25).sum()),
                                            Raw_smoothed=int((g.sep_Raw_smoothed > 0.25).sum()), genes=len(genes))
report['top_split_corr_direction'] = float(np.corrcoef(g.auroc_REVISE - 0.5, g.auroc_Raw_smoothed10 - 0.5)[0, 1])
# subcluster centroids in space
report['top_split_centroids'] = {n: [float(v) for v in xy[sub == n].mean(0)] for n in (a_name, b_name)}

# 4. what REVISE says about the split: obs columns of SVC.h5ad (Level2, effective donors) and the reference
import anndata as ad  # noqa: E402
svc_path = rev_argv[rev_argv.index('--revise-h5ad') + 1]
svc = ad.read_h5ad(svc_path, backed='r')
obs = svc.obs.copy()
svc.file.close()
report['svc_obs_columns'] = list(obs.columns)
o = obs.reindex(common)
for col in obs.columns:
    s = o[col]
    if s.dtype.kind in 'OUSb' or str(s.dtype) == 'category':
        if 2 <= s.nunique() <= 60:
            ctab = pd.crosstab(pd.Series(c_rev[in_top], name='REVISE_sub'), pd.Series(s.to_numpy()[in_top], name=col))
            ctab.to_csv(out / f'top_split_vs_{col}.csv')
    elif s.dtype.kind in 'fi' and col.startswith('revise'):
        report.setdefault('top_split_numeric', {})[col] = {n: float(np.nanmedian(s.to_numpy()[in_top][sub == n]))
                                                          for n in (a_name, b_name)}
ref_path = rev_argv[rev_argv.index('--reference') + 1]
ref = ad.read_h5ad(ref_path, backed='r')
robs = ref.obs.copy()
ref.file.close()
report['reference'] = ref_path
report['reference_obs_columns'] = list(robs.columns)
lc = rev_argv[rev_argv.index('--reference-label-col') + 1]
rt = robs[robs[lc].astype(str) == top]
report['reference_top_type_cells'] = int(len(rt))
report['reference_level1_counts'] = {k: int(v) for k, v in robs[lc].astype(str).value_counts().items()}
for col in robs.columns:
    if col == lc:
        continue
    s = rt[col]
    if (s.dtype.kind in 'OUSb' or str(s.dtype) == 'category') and 1 <= s.astype(str).nunique() <= 40:
        report.setdefault('reference_top_type_by', {})[col] = {k: int(v) for k, v in s.astype(str).value_counts().items()}

(out / 'report.json').write_text(json.dumps(report, indent=1, default=float))
print('DIAG-ONE-DONE', sid, json.dumps({k: report[k] for k in ('ARI_REVISE', 'ARI_Raw', 'top_type', 'top_type_fraction',
                                                              'REVISE_ARI_top_type_merged')}), flush=True)
