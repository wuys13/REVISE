"""Fig. 3 tables: swapping the clustering-overlay rows for the Raw-selected A1 resolution."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import tier1_fig3_tables as T  # noqa: E402


def row(modality, sid, method, metric, value, source, status='ok', n_units=10, note='n'):
    return dict(modality=modality, sample_id=sid, method=method, metric=metric, status=status, value=value,
                n_units=n_units, note=note, level='cell', source=source)


@pytest.fixture
def long():
    rows = []
    for modality, sid, method in (('iST', 'I1', 'Raw'), ('iST', 'I1', 'moscot'), ('sST', 'S1', 'Raw'), ('sST', 'S1', 'REVISE')):
        rows += [row(modality, sid, method, metric, 0.9, 'cluster', note='resolution=0.01 selected on REVISE')
                 for metric in T.CLUSTER_METRICS]
        rows.append(row(modality, sid, method, 'A2_ASW', 0.4, 'core'))
    rows[1]['status'], rows[1]['value'] = 'n/a', ''                      # a label-free row stays n/a
    return pd.DataFrame(rows, columns=T.COLS)


def raw_selected(long, value=0.2):
    """The new track's table: its own method names, source and notes."""
    new = long[long.source == 'cluster'].copy()
    new['method'] = [{'moscot': 'moscot-strict'}.get(m, 'Raw-cell' if (m, mod) == ('Raw', 'sST') else m)
                     for m, mod in zip(new.method, new.modality)]
    ok = new.status == 'ok'
    new.loc[ok, 'value'] = value
    new['note'] = 'resolution=0.5 selected on Raw'
    new['source'] = 'cluster_raw_resolution_20261214'
    new.loc[~ok, 'status'] = ''                                           # as the scorer writes n/a rows
    return new


def test_cluster_rows_are_swapped_and_everything_else_is_kept(long):
    out, comparison = T.replace_cluster_rows(long, raw_selected(long))
    assert out[T.KEY].equals(long[T.KEY]) and len(out) == len(long)
    swapped = out[out.metric.isin(T.CLUSTER_METRICS)]
    assert set(swapped.source) == {'cluster_raw_resolution_20261214'}
    assert set(swapped.note) == {'resolution=0.5 selected on Raw'}
    assert set(swapped[swapped.status == 'ok'].value) == {0.2}
    assert out[out.status == 'n/a'].value.tolist() == ['']
    pd.testing.assert_frame_equal(out[out.source == 'core'], long[long.source == 'core'])
    assert len(comparison) == 4 * len(T.CLUSTER_METRICS)
    done = comparison[comparison.status == 'ok']
    assert set(done.value_revise_resolution) == {0.9} and set(done.value_raw_resolution) == {0.2}


def test_feeding_the_old_rows_back_changes_only_the_source(long):
    old = raw_selected(long, value=0.9).assign(note='resolution=0.01 selected on REVISE')
    out, _ = T.replace_cluster_rows(long, old)
    pd.testing.assert_frame_equal(out.drop(columns='source'), long.drop(columns='source'))


def test_missing_extra_or_changed_rows_are_refused(long):
    new = raw_selected(long)
    with pytest.raises(AssertionError, match='without a Raw-selected row'):
        T.replace_cluster_rows(long, new.iloc[1:])
    with pytest.raises(AssertionError, match='does not read'):
        T.replace_cluster_rows(long, pd.concat([new, new.iloc[:1].assign(sample_id='other')]))
    with pytest.raises(AssertionError, match='status or n_units changed'):
        T.replace_cluster_rows(long, new.assign(n_units=11))
    failed = new.copy()
    failed.iloc[3, failed.columns.get_loc('status')] = 'n/a'
    with pytest.raises(AssertionError, match='status or n_units changed'):
        T.replace_cluster_rows(long, failed)


def test_sst_route_replaces_only_the_route_slices(long):
    """--sst-route: sST REVISE rows of the route's slices come from the route (in spot or all cells); a slice without
    the route keeps its REVISE rows; a metric set that differs from the delivered one is refused."""
    two = pd.concat([long, long[long.sample_id == 'S1'].assign(sample_id='S2')], ignore_index=True)
    metrics = sorted(set(two[(two.sample_id == 'S1') & (two.method == 'REVISE')].metric))
    route = pd.DataFrame([row('sST', 'S1', method, m, value, 'core')
                          for method, value in (('REVISE-nuclei', 0.7), ('REVISE-nuclei-all', 0.6)) for m in metrics])
    out = T.replace_sst_route(two, route, 'in_spot')
    assert len(out) == len(two)
    s1 = out[(out.sample_id == 'S1') & (out.method == 'REVISE')]
    assert (s1.source == T.ROUTE_SOURCE).all() and (s1.value == 0.7).all()
    keep = out[(out.sample_id == 'S2') & (out.method == 'REVISE')]
    assert (keep.source != T.ROUTE_SOURCE).all()
    assert (out[out.method == 'Raw'].value.to_numpy() == two[two.method == 'Raw'].value.to_numpy()).all()
    assert (T.replace_sst_route(two, route, 'all').query("sample_id == 'S1' and method == 'REVISE'").value == 0.6).all()
    with pytest.raises(AssertionError):
        T.replace_sst_route(two, route[route.metric != metrics[0]], 'in_spot')
