"""Fig. 3 panels b-d and f source tables from the fetched long tables (docs/development/reconstruction-analysis/).

Every platform is scored on single units of the reconstruction: iST cells, hST 8 um units, sST virtual cells.
sST (user request 2026-12-14: every sST metric at single-cell level, Raw included):

* REVISE, TESLA, iStar, Spotiphy: the cell-level rows of tier1-sst-cell-baselines-20261213/long.csv;
* Raw: the 'Raw-cell' rows of the cell-level Raw track (the REVISE virtual cells, each with the Raw profile of its
  parent spot, REVISE's Level1 per cell), shown as 'Raw';
* C1, C2: the 'sST-cell' rows of the subtype-resolution pass (resolution selected on cell-level REVISE).
* Gap fill 2026-12-14 (tier1-sst-image-gapfill-20261214/): TESLA, iStar and Spotiphy rows of the 12 slices whose images
  arrived that day (8 E-MTAB-13530, 4 zenodo.4739739), core metrics and C1/C2. Their REVISE and Raw rows stay the ones
  above; the gap-fill subtype pass recomputed them and they must agree.

iST and hST are unchanged: fig3-20261214/ist_hst_cell_long_20261209.csv, hST C1/C2 from
tier1-subtype-resolution-20261214/long.csv. Normalisation and layer scores are tier1_fig3.normalize / summarize.

A1 resolution (user decisions 2026-12-14): the rows of the clustering overlay (A1_ARI, A1_NMI, B3_CHAOS, B4_PAS,
B5_local_entropy; source 'cluster', Leiden resolution selected on REVISE from 25 values) are replaced by the rows of
tier1-a1-raw-resolution-20261214/long.csv: resolution selected on Raw (sST: Raw-cell) from 0.3 / 0.5 / 0.8, every
method of the slice clustered at it. --a1-protocol revise rebuilds the earlier tables under a _revise_resolution suffix.
A further version of the A1 rows (another grid) is written next to them with --a1-raw-resolution <its long.csv>
--tag <name>: every output file gets _<name> before .csv and the default tables stay as they are.

iST refinement v2 (2026-12-16, tier1-ist-refinement-v2-20261216/): --ist-v2 <its scores_long.csv> --tag ist_v2 replaces
the iST rows of REVISE on the 15 sc-SVC slices (posterior estimator) and of every method on the six SPATCH slices moved to
sp-SVC (new gene axis, so Raw and the baselines were scored again on the new shared genes and Raw-selected resolution).
Every metric of those cases comes from that scoring (same scorer, A1 protocol, full metric set). The four sp-SVC slices
delivered before and the Raw / baseline rows of the sc-SVC slices are kept; the v2 scoring reproduced them.

sST nucleus route (2026-12-17, sst-placement-bench-20261216/): --sst-route <route_long.csv> --tag <name> replaces the
sST REVISE rows of the slices the route ran on (48 slices with a Spotiphy H&E registration, 2026-12-17, plus 7 whose
image was found on 2026-12-18: the 10x-CRC microscope H&E of the same Visium v2 sections and the GSE225690 hires H&E;
in-spot cells, every metric incl. C1 / C2 at the slice's Fig. 3 subtype resolution) and keeps the delivered REVISE rows
of the 8 slices without a public image in which nuclei can be found (GSE189487, GSE276841). It also writes the all-cells variant (in spot + out of spot, supplementary) and a
panel restricted to the route's slices: fig3_panels_bcd_source_<tag>_sst_all_cells.csv, ..._<tag>_sst_route_slices.csv.

Writes <out>/fig3_long_bcd.csv, fig3_panels_bcd_source.csv, fig3_panel_f_source.csv, fig3_a1_protocol_comparison.csv.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_fig3 as F  # noqa: E402

D = Path(__file__).resolve().parents[1] / 'docs/development/reconstruction-analysis'
METHODS = {'iST': ['Raw', 'Tangram', 'moscot', 'uniPort', 'REVISE'],
           'hST': ['Raw', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg', 'REVISE'],
           'sST': ['Raw', 'TESLA', 'iStar', 'Spotiphy', 'REVISE']}
SUB = ('C1_region_subtypes', 'C2_nhood_enrichment')
COLS = ['modality', 'sample_id', 'method', 'metric', 'status', 'value', 'n_units', 'note', 'level', 'source']
RAW_CELL = 'Raw-cell'
KEY = ['modality', 'sample_id', 'method', 'metric']
CLUSTER_METRICS = ('A1_ARI', 'A1_NMI', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy')
OLD_SUFFIX = '_revise_resolution'


def read(path):
    return pd.read_csv(path, keep_default_na=False)


def assemble(args):
    a = read(args.ist_hst)
    ist = a[(a.modality == 'iST') & a.method.isin(['Raw', 'Tangram', 'moscot-strict', 'uniPort', 'REVISE'])].copy()
    ist['method'] = ist.method.replace({'moscot-strict': 'moscot'})
    hst = a[(a.modality == 'hST') & a.method.isin(METHODS['hST']) & ~a.metric.isin(SUB)].copy()

    cell = read(args.sst_cell)
    cell = cell[cell.method.isin(['REVISE', 'TESLA', 'iStar', 'Spotiphy'])]
    if args.sst_cell_gapfill.is_file():
        gap = read(args.sst_cell_gapfill)
        gap = gap[gap.method.isin(['TESLA', 'iStar', 'Spotiphy']) & gap.track.str.contains('gap fill')]
        both = set(map(tuple, gap[['sample_id', 'method']].to_numpy())) & set(map(tuple, cell[['sample_id', 'method']].to_numpy()))
        assert not both, sorted(both)[:5]
        cell = pd.concat([cell, gap], ignore_index=True)
    raw = read(args.sst_raw_cell)
    raw = raw[raw.method == RAW_CELL].assign(method='Raw')
    sst = pd.concat([cell, raw], ignore_index=True)
    assert set(sst.level) == {'cell'}, set(sst.level)
    sst = sst[~sst.metric.isin(SUB)].assign(modality='sST')
    revise_slices = set(sst[sst.method == 'REVISE'].sample_id)
    assert set(sst[sst.method == 'Raw'].sample_id) == revise_slices, 'cell-level Raw must cover every REVISE slice'

    sub_h = read(args.hst_subtypes)
    sub_h = sub_h[sub_h.modality == 'hST'].assign(level='cell', source='subtype_resolution_20261214')
    sub_s = read(args.sst_subtypes)
    sub_s = sub_s[sub_s.modality == 'sST-cell'].assign(modality='sST', level='cell',
                                                       source='subtype_resolution_cell_20261214')
    if args.sst_subtypes_gapfill.is_file():
        gap = read(args.sst_subtypes_gapfill)
        gap = gap[gap.modality == 'sST-cell'].assign(modality='sST', level='cell',
                                                     source='subtype_resolution_cell_gapfill_20261214')
        key = ['sample_id', 'method', 'metric']
        again = gap[gap.method.isin(['REVISE', RAW_CELL])].merge(sub_s, on=key, suffixes=('', '_first'))
        assert len(again) == gap.method.isin(['REVISE', RAW_CELL]).sum(), 'gap-fill REVISE / Raw rows without a first pass'
        same = (again.status == again.status_first) & np.isclose(
            pd.to_numeric(again.value, errors='coerce'), pd.to_numeric(again.value_first, errors='coerce'), equal_nan=True)
        assert same.all(), again[~same][key].head().to_string()
        new_rows = gap[gap.method.isin(['TESLA', 'iStar', 'Spotiphy'])]
        replaced = sub_s[key].apply(tuple, axis=1).isin(set(map(tuple, new_rows[key].to_numpy())))
        assert (sub_s[replaced].status != 'ok').all(), 'a gap-fill row would replace a computed one'
        sub_s = sub_s[~replaced]                       # the first pass has them as n/a "no cell-level case"
        sub_s = pd.concat([sub_s, new_rows], ignore_index=True)
    sub_s['method'] = sub_s.method.replace({RAW_CELL: 'Raw'})
    new = pd.concat([sub_h, sub_s], ignore_index=True)
    new = new[new.method.isin(sum(METHODS.values(), []))]
    # every hST / sST case of the core tables must have its two subtype rows
    for mod, core in (('hST', hst), ('sST', sst)):
        keys = set(map(tuple, core[['sample_id', 'method']].drop_duplicates().to_numpy()))
        got = set(map(tuple, new[new.modality == mod][['sample_id', 'method']].drop_duplicates().to_numpy()))
        assert keys <= got, (mod, sorted(keys - got)[:5])
        new = new[(new.modality != mod) | new[['sample_id', 'method']].apply(tuple, axis=1).isin(keys)]
    long = pd.concat([ist, hst, sst, new], ignore_index=True)
    long['status'] = long.status.replace({'': 'n/a'})
    long = long.reindex(columns=COLS)
    assert not long.duplicated(['modality', 'sample_id', 'method', 'metric']).any()
    return long


def replace_cluster_rows(long, new):
    """Swap the clustering-overlay rows of `long` (source 'cluster') for the rows of the Raw-selected resolution.
    Returns the new long table and the old-against-new comparison. Every overlay row must have exactly one new row
    with the same status and number of units; nothing else changes."""
    new = new.assign(method=new.method.replace({'moscot-strict': 'moscot', RAW_CELL: 'Raw'}))
    assert not new.duplicated(KEY).any(), 'duplicate rows in the Raw-selected A1 table'
    old = long[long.source == 'cluster']
    assert set(old.metric) == set(CLUSTER_METRICS), sorted(set(old.metric))
    assert (long[long.metric.isin(CLUSTER_METRICS)].source == 'cluster').all(), 'a cluster metric from another source'
    merged = old.reset_index().merge(new[KEY + ['status', 'value', 'n_units', 'note', 'source']], on=KEY, how='left',
                                     suffixes=('', '_new'), validate='one_to_one').set_index('index')
    missing = merged[merged.source_new.isna()]
    assert missing.empty, f'{len(missing)} overlay rows without a Raw-selected row, e.g. {missing[KEY].head(3).to_numpy().tolist()}'
    extra = len(new) - len(merged)
    assert extra == 0, f'{extra} Raw-selected rows that Fig. 3 does not read'
    status_new = merged.status_new.replace({'': 'n/a'})
    changed = merged[(merged.status != status_new) | (merged.n_units.astype(str) != merged.n_units_new.astype(str))]
    assert changed.empty, f'status or n_units changed, e.g. {changed[KEY].head(3).to_numpy().tolist()}'
    out = long.copy()
    for column in ('value', 'note', 'source'):
        out.loc[merged.index, column] = merged[f'{column}_new'].to_numpy()
    comparison = merged[KEY + ['status', 'n_units']].assign(
        value_revise_resolution=merged.value.to_numpy(), value_raw_resolution=merged.value_new.to_numpy(),
        note_revise_resolution=merged.note.to_numpy(), note_raw_resolution=merged.note_new.to_numpy())
    return out, comparison.reset_index(drop=True)


V2_SOURCE = 'ist_refinement_v2_20261216'


def replace_ist_v2(long, v2):
    """iST rows of the refinement v2 scoring in place of the delivered ones (see the module docstring)."""
    v2 = v2.assign(method=v2.method.replace({'moscot-strict': 'moscot'}))
    take = ((v2.method == 'REVISE') & v2.set.isin(['development', 'confirmation'])) | (v2.set == 'sp_new')
    new = v2[take].rename(columns={'n': 'n_units'}).assign(modality='iST', level='cell', source=V2_SOURCE)
    new['status'] = new.status.replace({'': 'n/a'})
    sp_new = set(v2[v2.set == 'sp_new'].sample_id)
    for sid in sp_new:                                  # all five methods, or the slice would mix gene axes
        got = set(new[new.sample_id == sid].method)
        assert got == set(METHODS['iST']), (sid, sorted(got))
    assert not new.duplicated(KEY).any()
    old = long[long.modality == 'iST']
    keys_new = set(map(tuple, new[['sample_id', 'method']].drop_duplicates().to_numpy()))
    keys_old = set(map(tuple, old[['sample_id', 'method']].drop_duplicates().to_numpy()))
    assert keys_new <= keys_old, sorted(keys_new - keys_old)[:5]
    metrics = set(old.metric)
    new = new[new.metric.isin(metrics)]
    for key, part in new.groupby(['sample_id', 'method']):
        assert set(part.metric) == set(old[(old.sample_id == key[0]) & (old.method == key[1])].metric), key
    drop = long.modality.eq('iST') & long[['sample_id', 'method']].apply(tuple, axis=1).isin(keys_new)
    out = pd.concat([long[~drop], new.reindex(columns=COLS)], ignore_index=True)
    assert not out.duplicated(KEY).any() and len(out) == len(long)
    return out


ROUTE_SOURCE = 'sst_nucleus_route_20261217'
ROUTE_METHODS = {'REVISE-nuclei': 'in_spot', 'REVISE-nuclei-all': 'all'}


def replace_sst_route(long, route, variant='in_spot'):
    """sST REVISE rows of the nucleus route (variant in_spot or all) in place of the delivered ones on the route's
    slices. Every replaced (slice, REVISE) case must get the same metric set."""
    route = route[route.method.map(ROUTE_METHODS) == variant].assign(
        method='REVISE', modality='sST', level='cell', source=ROUTE_SOURCE)
    route['status'] = route.status.replace({'': 'n/a'})
    assert not route.duplicated(KEY).any()
    old = long[(long.modality == 'sST') & (long.method == 'REVISE')]
    slices = set(route.sample_id)
    assert slices <= set(old.sample_id), sorted(slices - set(old.sample_id))[:5]
    metrics = set(old.metric)
    route = route[route.metric.isin(metrics)]
    for sid, part in route.groupby('sample_id'):
        want = set(old[old.sample_id == sid].metric)
        assert set(part.metric) == want, (sid, sorted(want ^ set(part.metric)))
    drop = long.modality.eq('sST') & long.method.eq('REVISE') & long.sample_id.isin(slices)
    out = pd.concat([long[~drop], route.reindex(columns=COLS)], ignore_index=True)
    assert not out.duplicated(KEY).any() and len(out) == len(long)
    return out


def tables(long):
    wide = long.pivot_table(index=['modality', 'sample_id', 'method'], columns='metric', values='value', aggfunc='first')
    st = long.pivot_table(index=['modality', 'sample_id', 'method'], columns='metric', values='status', aggfunc='first')
    t = pd.DataFrame(index=wide.index)
    for m in F.METRICS:
        t[m] = pd.to_numeric(wide[m], errors='coerce') if m in wide else np.nan
        t[f'{m}_status'] = st[m] if m in st else 'missing'
    norm = F.normalize(t.reset_index())
    panel_rows, f_rows = [], []
    for mod, methods in METHODS.items():
        F.ROWS[mod] = methods
        cells, scores, complete, slices, _, n = F.summarize(norm, mod)
        rows = cells.copy()
        rows.insert(0, 'slices', slices)
        for m in F.METRICS:
            rows[f'n_{m}'] = n[m]
        for c in scores:
            rows[f'score_{c}'] = scores[c]
        for c in complete:
            rows[f'complete_{c}'] = complete[c]
        rows = rows.rename_axis('method').reset_index()
        rows.insert(0, 'modality', mod)
        panel_rows.append(rows)
        part = norm[norm.modality == mod]
        for meth in methods:
            p = part[part.method == meth]
            r = {'modality': mod, 'method': meth, 'slices': p.sample_id.nunique()}
            cm = p[F.METRICS].mean()
            for layer, items in F.LAYERS.items():
                cols = [m for m, _ in items]
                r[layer] = cm[cols].mean()
                ps = p[cols].mean(axis=1)
                r[f'{layer}_sd'], r[f'{layer}_n'] = ps.std(ddof=1), ps.notna().sum()
                assert abs(r[layer] - scores.loc[meth, layer]) < 1e-12
            f_rows.append(r)
    return pd.concat(panel_rows, ignore_index=True), pd.DataFrame(f_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ist-hst', type=Path, default=D / 'fig3-20261214/ist_hst_cell_long_20261209.csv')
    parser.add_argument('--sst-cell', type=Path, default=D / 'tier1-sst-cell-baselines-20261213/long.csv')
    parser.add_argument('--sst-raw-cell', type=Path, default=D / 'tier1-sst-cell-raw-20261214/long.csv')
    parser.add_argument('--hst-subtypes', type=Path, default=D / 'tier1-subtype-resolution-20261214/long.csv')
    parser.add_argument('--sst-subtypes', type=Path, default=D / 'tier1-sst-cell-raw-20261214/subtype_long.csv')
    parser.add_argument('--sst-cell-gapfill', type=Path, default=D / 'tier1-sst-image-gapfill-20261214/long.csv')
    parser.add_argument('--sst-subtypes-gapfill', type=Path, default=D / 'tier1-sst-image-gapfill-20261214/subtype_long.csv')
    parser.add_argument('--a1-raw-resolution', type=Path, default=D / 'tier1-a1-raw-resolution-20261214/long.csv',
                        help='clustering-overlay rows at the resolution selected on Raw from 0.3 / 0.5 / 0.8')
    parser.add_argument('--a1-protocol', choices=['raw', 'revise'], default='raw',
                        help=f'revise: the earlier tables (resolution selected on REVISE), written with {OLD_SUFFIX}')
    parser.add_argument('--ist-v2', type=Path, help='scores_long.csv of the iST refinement v2 (needs --tag)')
    parser.add_argument('--sst-route', type=Path, help='route_long.csv of the sST nucleus route (needs --tag)')
    parser.add_argument('--tag', help='write a further version: _<tag> is added to every output file name')
    parser.add_argument('--out', type=Path, default=D / 'fig3-20261214')
    args = parser.parse_args()
    if args.tag and args.a1_protocol != 'raw':
        parser.error('--tag names a version of the Raw-selected rows')
    long = assemble(args)
    args.out.mkdir(parents=True, exist_ok=True)
    suffix = OLD_SUFFIX
    if args.a1_protocol == 'raw':
        if not args.a1_raw_resolution.is_file():
            raise SystemExit(f'{args.a1_raw_resolution}: the Raw-selected A1 rows are required (or --a1-protocol revise)')
        long, comparison = replace_cluster_rows(long, read(args.a1_raw_resolution))
        suffix = f'_{args.tag}' if args.tag else ''
        comparison.to_csv(args.out / f'fig3_a1_protocol_comparison{suffix}.csv', index=False)
    if args.ist_v2:
        if not args.tag or args.a1_protocol != 'raw':
            parser.error('--ist-v2 writes a tagged version of the Raw-selected tables')
        long = replace_ist_v2(long, read(args.ist_v2))
    if args.sst_route:
        if not args.tag or args.a1_protocol != 'raw':
            parser.error('--sst-route writes a tagged version of the Raw-selected tables')
        route = read(args.sst_route)
        delivered = long
        long = replace_sst_route(delivered, route, 'in_spot')
        extra = {'sst_all_cells': replace_sst_route(delivered, route, 'all')}
        slices = set(route.sample_id)
        extra['sst_route_slices'] = long[(long.modality != 'sST') | long.sample_id.isin(slices)]
        for name, table in extra.items():
            panel, _ = tables(table)
            panel[panel.modality == 'sST'].to_csv(args.out / f'fig3_panels_bcd_source{suffix}_{name}.csv', index=False)
            print(name, panel[panel.modality == 'sST'][['method', 'slices', 'score_Cellular', 'score_Spatial',
                                                         'score_Utility', 'score_Overall']].round(3).to_string(), sep='\n')
    panels, points = tables(long)
    long.to_csv(args.out / f'fig3_long_bcd{suffix}.csv', index=False)
    panels.to_csv(args.out / f'fig3_panels_bcd_source{suffix}.csv', index=False)
    points.to_csv(args.out / f'fig3_panel_f_source{suffix}.csv', index=False)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 40)
    print(panels[panels.modality == 'sST'][['method', 'slices'] + F.METRICS].round(3).to_string())
    print(panels[['modality', 'method', 'score_Cellular', 'score_Spatial', 'score_Utility', 'score_Overall',
                  'complete_Utility']].round(3).to_string())


if __name__ == '__main__':
    main()
