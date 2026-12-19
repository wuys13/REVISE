"""Driver of the Raw-selected A1 resolution (scripts/tier1_a1_raw_resolution.py) on a synthetic tree of the three
stored overlay layouts. The scorer itself is covered by tests/test_tier1_metrics.py."""
import csv
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import tier1_a1_raw_resolution as a1  # noqa: E402

METRICS = ('A1_ARI', 'A1_NMI', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tree_state(root):
    return {str(p.relative_to(root)): digest(p) for p in sorted(root.rglob('*')) if p.is_file()}


def overlay(folder, sid, modality, method, resolution_file, n_units=100, value=0.5):
    """A stored --cluster-only overlay: metrics.csv, receipt.json with its command."""
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / 'metrics.csv', 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['sample_id', 'modality', 'platform', 'method', 'metric', 'value', 'n_units', 'status', 'note'])
        for metric in METRICS:
            writer.writerow([sid, modality, 'P', method, metric, value, n_units, 'ok',
                             'clustering=leiden; resolution=0.01 selected on REVISE; clusters=3'])
    argv = ['/old/python', '/old/scripts_cluster/tier1_metrics.py', 'compute', '--sample-id', sid, '--modality', modality,
            '--platform', 'P', '--method', method, '--raw', f'/data/{sid}/raw.h5ad', '--common-with', '/data/a.h5ad',
            '/data/b.h5ad', '--full-slice', '--detail', str(folder), '--resolution-file', str(resolution_file),
            '--out', str(folder / 'scoring.csv'), '--cluster-only']
    (folder / 'receipt.json').write_text(json.dumps(dict(
        status='ok', argv=argv, metric_file_sha256=digest(folder / 'metrics.csv'), elapsed_seconds=10.0, host='h',
        scorer_sha256='s')))
    return folder


def resolution_record(folder, sid, resolution=0.01):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'resolution.json').write_text(json.dumps(dict(sample_id=sid, method='REVISE', resolution=resolution)))
    with open(folder / 'resolution_grid.csv', 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['resolution', 'clusters', 'ARI', 'NMI'])
        for r, ari in ((0.01, 0.9), (0.3, 0.6), (0.5, 0.5), (0.8, 0.4)):
            writer.writerow([r, 3, ari, ari])
    return folder / 'resolution.json'


@pytest.fixture
def tree(tmp_path):
    """One iST slice (Raw, REVISE, Tangram), one sST slice (REVISE in the cell-level root, Raw-cell, TESLA in the
    first baseline root, iStar in the gap-fill root, Spotiphy never scored)."""
    cell, first, gap, raw_root = (tmp_path / n for n in ('cell', 'first', 'gap', 'rawcell'))
    sources = dict(cell=cell, baseline_roots=(first, gap), raw_root=raw_root)
    for sid, modality, methods, n in (('I1', 'iST', ('Raw', 'REVISE', 'Tangram'), 300), ('S1', 'sST', ('REVISE',), 50)):
        base = cell / 'work' / sid / 'detail' / sid
        chosen = resolution_record(base / 'REVISE' / 'cluster' / 'sig-REVISE', sid)   # REVISE's overlay holds it
        for method in methods:
            overlay(base / method / 'cluster' / f'sig-{method}', sid, modality, method, chosen, n_units=n)
            (base / method / 'receipt.json').write_text(json.dumps(dict(signature=f'sig-{method}')))
    chosen = cell / 'work' / 'S1' / 'detail' / 'S1' / 'REVISE' / 'cluster' / 'sig-REVISE' / 'resolution.json'
    for root, method in ((raw_root, 'Raw-cell'), (first, 'TESLA'), (gap, 'iStar')):
        folder = root / 'work' / 'S1' / method
        overlay(folder / 'score' / 'cluster', 'S1', 'sST', method, chosen, n_units=50)
        (folder / 'done.json').write_text('{}')
    return tmp_path, sources


def enumerate_tree(tree, **kwargs):
    tmp, sources = tree
    return a1.enumerate_cases(root=tmp / 'new', scratch=tmp / 'scratch', python='/local/python',
                              slices={'I1': 'iST', 'S1': 'sST'}, expected=None, **sources, **kwargs)


def test_cases_come_from_the_three_stored_layouts_and_sources_stay_untouched(tree):
    tmp, _ = tree
    before = tree_state(tmp)
    found, counts, problems = enumerate_tree(tree)
    assert problems == []
    assert counts == {'iST': 3, 'hST': 0, 'sST': 4}
    assert [(c['sample_id'], c['method'], c['selector']) for c in found] == [
        ('I1', 'Raw', True), ('I1', 'REVISE', False), ('I1', 'Tangram', False),
        ('S1', 'Raw-cell', True), ('S1', 'REVISE', False), ('S1', 'TESLA', False), ('S1', 'iStar', False)]
    assert {c['old_resolution'] for c in found} == {0.01}
    assert found[0]['n_units'] == 300 and found[0]['old_elapsed_seconds'] == 10.0
    assert tree_state(tmp) == before


def test_command_keeps_the_stored_inputs_and_adds_the_raw_selected_grid(tree):
    tmp, _ = tree
    found, _, _ = enumerate_tree(tree)
    by = {(c['sample_id'], c['method']): c['argv'] for c in found}
    argv = by[('I1', 'Tangram')]
    assert argv[:2] == ['/local/python', str(tmp / 'new' / 'scripts' / 'tier1_metrics.py')]
    assert a1.cells.option(argv, '--out') == str(tmp / 'new' / 'work' / 'I1' / 'Tangram' / 'scoring.csv')
    assert a1.cells.option(argv, '--detail') == str(tmp / 'scratch' / 'I1' / 'Tangram')
    assert a1.cells.option(argv, '--resolution-file') == str(tmp / 'new' / 'work' / 'I1' / 'resolution.json')
    assert a1.cells.option(argv, '--common-with', many=True) == ['/data/a.h5ad', '/data/b.h5ad']
    assert a1.cells.option(argv, '--raw') == '/data/I1/raw.h5ad'
    assert '--cluster-only' in argv
    assert argv[-6:] == ['--resolution-selector', 'Raw', '--resolution-grid', '0.3', '0.5', '0.8']
    assert by[('S1', 'iStar')][-6:-4] == ['--resolution-selector', 'Raw-cell']
    # every command of a slice names the same selecting method and resolution file
    for sid in ('I1', 'S1'):
        commands = [argv for (s, _), argv in by.items() if s == sid]
        assert len({a1.cells.option(c, '--resolution-file') for c in commands}) == 1
        assert len({a1.cells.option(c, '--resolution-selector') for c in commands}) == 1


def test_changed_or_failed_stored_overlays_and_wrong_counts_are_reported(tree):
    tmp, sources = tree
    metrics = sources['baseline_roots'][0] / 'work' / 'S1' / 'TESLA' / 'score' / 'cluster' / 'metrics.csv'
    metrics.write_text(metrics.read_text() + '\n')
    found, _, problems = a1.enumerate_cases(root=tmp / 'new', scratch=tmp / 'scratch', python='/local/python',
                                            slices={'I1': 'iST', 'S1': 'sST'}, **sources)
    assert ('S1', 'TESLA') not in {(c['sample_id'], c['method']) for c in found}
    assert any('S1 TESLA' in line for line in problems)
    assert any('differ from the Fig. 3 scope' in line for line in problems)


def test_a_slice_without_its_selecting_method_is_a_problem(tree):
    tmp, sources = tree
    (sources['raw_root'] / 'work' / 'S1' / 'Raw-cell' / 'done.json').unlink()
    _, _, problems = enumerate_tree(tree)
    assert problems == ['S1: no Raw-cell case to select the resolution on']


def test_command_of_another_case_is_refused(tree):
    tmp, _ = tree
    found, _, _ = enumerate_tree(tree)
    with pytest.raises(ValueError, match='not its cluster overlay'):
        a1.new_argv(found[0]['argv'], 'I1', 'iST', 'REVISE', '/p', '/s', tmp / 'new', tmp / 'scratch')


def fake_run(root, case, status='ok', resolution=0.5):
    """What the scorer and run_scorer leave behind for one case."""
    folder = a1.case_dir(root, case)
    folder.mkdir(parents=True, exist_ok=True)
    detail = Path(a1.cells.option(case['argv'], '--detail'))
    detail.mkdir(parents=True, exist_ok=True)
    (detail / 'units.csv').write_text('unit_id,cluster\n')
    if status == 'ok':
        with open(folder / 'metrics.csv', 'w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['sample_id', 'modality', 'platform', 'method', 'metric', 'value', 'n_units', 'status', 'note'])
            for metric in METRICS:
                writer.writerow([case['sample_id'], case['modality'], 'P', case['method'], metric, 0.25, case['n_units'],
                                 'ok', f'clustering=leiden; resolution={resolution:g} selected on Raw'])
        if case['selector']:
            with open(detail / 'resolution_grid.csv', 'w', newline='') as handle:
                writer = csv.writer(handle)
                writer.writerow(['resolution', 'clusters', 'ARI', 'NMI'])
                for r, ari, nmi in ((0.3, 0.50, 0.30), (0.5, 0.45, 0.40), (0.8, 0.30, 0.35)):
                    writer.writerow([r, 5, ari, nmi])
            (root / 'work' / case['sample_id'] / 'resolution.json').write_text(json.dumps(dict(
                sample_id=case['sample_id'], method=case['method'], resolution=resolution, clusters=5, level1_types=4,
                n_units=case['n_units'], grid=[0.3, 0.5, 0.8], selection=f"max ARI+NMI on {case['method']}")))
    (folder / 'receipt.json').write_text(json.dumps(dict(
        status=status, argv=case['argv'], elapsed_seconds=1.0, host='h', utc='t', scorer_sha256='s',
        metric_file_sha256=digest(folder / 'metrics.csv') if status == 'ok' else None)))
    return a1.finish(root, case, status)


def test_selecting_methods_run_first_and_release_their_slice(tree):
    tmp, _ = tree
    root = tmp / 'new'
    found, _, _ = enumerate_tree(tree)
    selectors = {c['sample_id']: c for c in found if c['selector']}

    def names(retry=False, dead=()):
        cases, waiting = a1.ready(root, found, selectors, set(), retry, dead)
        return [(c['sample_id'], c['method']) for c in cases], waiting

    assert names() == ([('S1', 'Raw-cell'), ('I1', 'Raw')], True)                 # small slice first; the rest wait
    fake_run(root, selectors['S1'])
    assert names() == ([('I1', 'Raw'), ('S1', 'REVISE'), ('S1', 'TESLA'), ('S1', 'iStar')], True)
    fake_run(root, selectors['I1'], status='error (exit 1)')
    assert names() == ([('S1', 'REVISE'), ('S1', 'TESLA'), ('S1', 'iStar')], False)   # I1 has no resolution: not queued
    assert names(retry=True)[0][0] == ('I1', 'Raw')
    assert names(retry=True, dead={'I1'})[1] is False
    # a receipt of another command does not count
    record = json.loads((a1.case_dir(root, selectors['S1']) / 'receipt.json').read_text())
    (a1.case_dir(root, selectors['S1']) / 'receipt.json').write_text(json.dumps(dict(record, argv=['other'])))
    assert a1.state(root, selectors['S1']) == 'todo'


def test_finish_keeps_the_scan_drops_the_unit_table_and_collect_writes_the_tables(tree):
    tmp, _ = tree
    root = tmp / 'new'
    found, counts, _ = enumerate_tree(tree)
    root.mkdir()
    (root / 'manifest.json').write_text(json.dumps(dict(cases=found)))
    (root / 'setup.json').write_text('{}')
    for case in found:
        if case['sample_id'] == 'S1' or case['selector']:
            fake_run(root, case)
    raw = next(c for c in found if c['sample_id'] == 'I1' and c['selector'])
    assert (a1.case_dir(root, raw) / 'resolution_grid.csv').is_file()
    assert not Path(a1.cells.option(raw['argv'], '--detail')).exists()
    receipt = json.loads((a1.case_dir(root, raw) / 'receipt.json').read_text())
    assert receipt['resolution'] == 0.5 and receipt['old_resolution'] == 0.01 and receipt['selector'] is True

    out = tmp / 'out'
    a1.collect(type('Args', (), dict(root=root, out=out))())

    def table(name):
        with open(out / name, newline='') as handle:
            return list(csv.DictReader(handle))

    long = table('long.csv')
    assert len(long) == 5 * 5 and {r['source'] for r in long} == {a1.SOURCE} and {r['level'] for r in long} == {'cell'}
    assert len(table('old_long.csv')) == 7 * 5 and {r['source'] for r in table('old_long.csv')} == {'cluster'}
    runs = {(r['sample_id'], r['method']): r['state'] for r in table('runs.csv')}
    assert runs[('I1', 'Tangram')] == 'todo' and runs[('S1', 'iStar')] == 'ok'
    chosen = {r['sample_id']: r for r in table('resolution.csv')}
    assert chosen['S1']['selector'] == 'Raw-cell' and float(chosen['S1']['resolution']) == 0.5
    assert float(chosen['S1']['ARI_0.3']) == 0.5 and float(chosen['S1']['ari_only_resolution']) == 0.3
    assert len(table('raw_resolution_grid.csv')) == 6
    old_grid = table('revise_resolution_grid_old.csv')
    assert len(old_grid) == 8 and {r['sample_id'] for r in old_grid} == {'I1', 'S1'}


def test_stored_rows_are_taken_over_only_when_the_slice_keeps_its_resolution_and_raw_reproduces(tree):
    tmp, sources = tree
    root = tmp / 'new'
    found, _, _ = enumerate_tree(tree)
    selectors = {c['sample_id']: c for c in found if c['selector']}
    tangram = next(c for c in found if c['method'] == 'Tangram')
    before = tree_state(sources['cell'])

    fake_run(root, selectors['I1'], resolution=0.5)                       # another resolution than the stored 0.01
    assert not a1.reusable(root, tangram, selectors)

    fake_run(root, selectors['I1'], resolution=0.01)                      # stored resolution, but Raw's rows differ (0.25)
    assert json.loads((a1.case_dir(root, selectors['I1']) / 'receipt.json').read_text())['same_as_stored'] is False
    assert not a1.reusable(root, tangram, selectors)

    stored = Path(selectors['I1']['source_receipt']).with_name('metrics.csv')
    (a1.case_dir(root, selectors['I1']) / 'metrics.csv').write_text(stored.read_text().replace('on REVISE', 'on Raw'))
    a1.finish(root, selectors['I1'], 'ok')
    assert json.loads((a1.case_dir(root, selectors['I1']) / 'receipt.json').read_text())['same_as_stored'] is True
    assert a1.reusable(root, tangram, selectors) and not a1.reusable(root, selectors['I1'], selectors)

    assert a1.finish(root, tangram, a1.reuse(root, tangram)) == 'ok'
    assert a1.state(root, tangram) == 'ok'
    receipt = json.loads((a1.case_dir(root, tangram) / 'receipt.json').read_text())
    assert receipt['reused_from'] == tangram['source_receipt'] and receipt['resolution'] == 0.01
    new_rows = a1.metric_rows(a1.case_dir(root, tangram) / 'metrics.csv')
    old_rows = a1.metric_rows(Path(tangram['source_receipt']).with_name('metrics.csv'))
    assert [r['value'] for r in new_rows] == [r['value'] for r in old_rows]
    assert all('selected on Raw;' in r['note'] and 'REVISE' not in r['note'] for r in new_rows)
    assert a1.same_rows(a1.case_dir(root, tangram) / 'metrics.csv', Path(tangram['source_receipt']).with_name('metrics.csv'))
    assert tree_state(sources['cell']) == before


def test_a_further_version_is_planned_from_an_earlier_root_with_its_own_grid(tree):
    tmp, _ = tree
    first = tmp / 'new'
    found, _, _ = enumerate_tree(tree)
    for case in found:
        fake_run(first, case, resolution=0.5)
    before = tree_state(first)
    second = tmp / 'second'
    plan = dict(root=second, python='/local/python', slices={'I1': 'iST', 'S1': 'sST'}, expected=None,
                grid=(0.1, 0.3, 0.5, 0.8), previous=first)
    default_scratch = {(c['sample_id'], c['method']): c['argv'] for c in a1.enumerate_cases(**plan)[0]}
    assert a1.cells.option(default_scratch[('S1', 'TESLA')], '--detail') == str(a1.SCRATCH / 'second' / 'S1' / 'TESLA')
    again, counts, problems = a1.enumerate_cases(scratch=tmp / 'scratch2', **plan)
    assert problems == [] and counts == {'iST': 3, 'hST': 0, 'sST': 4}
    assert [(c['sample_id'], c['method']) for c in again] == [(c['sample_id'], c['method']) for c in found]
    by = {(c['sample_id'], c['method']): c for c in again}
    case = by[('S1', 'TESLA')]
    assert case['old_resolution'] == 0.5 and case['source_receipt'] == str(first / 'work' / 'S1' / 'TESLA' / 'receipt.json')
    argv = case['argv']
    assert argv.count('--resolution-grid') == 1 and argv.count('--resolution-selector') == 1 and argv.count('--cluster-only') == 1
    assert a1.cells.option(argv, '--resolution-grid', many=True) == ['0.1', '0.3', '0.5', '0.8']
    assert a1.cells.option(argv, '--resolution-selector') == 'Raw-cell'
    assert a1.cells.option(argv, '--out') == str(second / 'work' / 'S1' / 'TESLA' / 'scoring.csv')
    assert a1.cells.option(argv, '--detail') == str(tmp / 'scratch2' / 'S1' / 'TESLA')
    assert a1.cells.option(argv, '--resolution-file') == str(second / 'work' / 'S1' / 'resolution.json')
    assert a1.cells.option(argv, '--raw') == '/data/S1/raw.h5ad'
    # the earlier version's rows stand in where the slice keeps its resolution and Raw-cell reproduces them
    selectors = {c['sample_id']: c for c in again if c['selector']}
    fake_run(second, selectors['S1'], resolution=0.5)
    assert a1.reusable(second, case, selectors)
    fake_run(second, selectors['I1'], resolution=0.1)
    assert not a1.reusable(second, by[('I1', 'Tangram')], selectors)
    assert tree_state(first) == before
