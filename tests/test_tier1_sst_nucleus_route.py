"""Synthetic checks of scripts/tier1_sst_nucleus_route.py: score-row precedence and the Fig. 3 comparison."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
spec = importlib.util.spec_from_file_location('route', ROOT / 'scripts' / 'tier1_sst_nucleus_route.py')
route = importlib.util.module_from_spec(spec)
spec.loader.exec_module(route)
import tier1_fig3 as F  # noqa: E402


def _rows(metrics, value, source):
    return pd.DataFrame({'metric': metrics, 'status': 'ok', 'value': value, 'n_units': 10, 'note': '', 'source': source})


def test_scored_rows_prefers_cluster_then_c4(tmp_path):
    case = tmp_path / 'S1' / 'M'
    (case / 'c4').mkdir(parents=True)
    (case / 'cluster').mkdir()
    core = _rows(['A1_ARI', 'C4_ligand_receptor', 'B1_MISC'], 0.1, 'x')
    core.loc[1, 'status'] = 'deferred'
    core.to_csv(case / 'metrics.csv', index=False)
    _rows(['C4_ligand_receptor'], 0.4, 'x').to_csv(case / 'c4' / 'metrics.csv', index=False)
    _rows(['A1_ARI'], 0.7, 'x').to_csv(case / 'cluster' / 'scoring.csv', index=False)
    rows = route.scored_rows(case, 'S1', 'M').set_index('metric')
    assert rows.loc['A1_ARI', 'value'] == 0.7 and rows.loc['A1_ARI', 'source'] == 'cluster'
    assert rows.loc['C4_ligand_receptor', 'value'] == 0.4
    assert rows.loc['B1_MISC', 'value'] == 0.1
    assert len(rows) == 3


def test_compare_copy_of_revise_matches_revise(tmp_path):
    rng = np.random.default_rng(0)
    long = []
    for sid in ('S1', 'S2', 'S3'):
        for method in route.FIG3_SST:
            for metric in F.METRICS:
                long.append(dict(modality='sST', sample_id=sid, method=method, metric=metric, status='ok',
                                 value=rng.uniform(0.05, 0.95), n_units=100, note='', level='cell',
                                 source='cluster' if metric == 'A1_ARI' else 'core'))
    long = pd.DataFrame(long)
    long.to_csv(tmp_path / 'long.csv', index=False)
    for sid in ('S1', 'S2'):
        case = tmp_path / 'scores' / sid / 'REVISE-copy'
        (case / 'cluster').mkdir(parents=True)
        mine = long[(long.sample_id == sid) & (long.method == 'REVISE')]
        mine[mine.source == 'core'].to_csv(case / 'metrics.csv', index=False)
        mine[mine.source == 'cluster'].to_csv(case / 'cluster' / 'scoring.csv', index=False)
    route.main(['compare', '--fig3-long', str(tmp_path / 'long.csv'), '--scores', str(tmp_path / 'scores'),
                '--out', str(tmp_path / 'out')])
    summary = pd.read_csv(tmp_path / 'out' / 'pilot_summary.csv').set_index(['scope', 'method'])
    for scope in ('shared', 'own'):
        a, b = summary.loc[(scope, 'REVISE')], summary.loc[(scope, 'REVISE-copy')]
        assert a['slices'] == b['slices'] == 2
        for column in ('Cellular', 'Spatial', 'Utility', 'Overall'):
            assert np.isclose(a[column], b[column])
    assert 'C1_region_subtypes' not in summary.columns
