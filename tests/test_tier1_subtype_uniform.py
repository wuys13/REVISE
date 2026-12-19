"""Synthetic checks for scripts/tier1_subtype_uniform.py (uniform subtype rule for hST/sST C1 and C2)."""

import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
pytest.importorskip('leidenalg')
import tier1_subtype_uniform as uni  # noqa: E402


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _slice(tmp_path, *, reference_level2=True):
    rng = np.random.default_rng(0)
    n, g = 400, 60
    x = rng.uniform(0, 100, n)
    y = rng.uniform(0, 100, n)
    level1 = np.where(np.arange(n) < 300, 'A', 'B')
    left = x < 50
    counts = rng.poisson(2.0, size=(n, g)).astype(np.float32)
    counts[(level1 == 'A') & left, :20] += rng.poisson(15, size=(((level1 == 'A') & left).sum(), 20))
    counts[(level1 == 'A') & ~left, 20:40] += rng.poisson(15, size=(((level1 == 'A') & ~left).sum(), 20))
    counts[level1 == 'B', 40:] += rng.poisson(15, size=((level1 == 'B').sum(), 20))
    names = [f'u{i}' for i in range(n)]
    obs = pd.DataFrame({'revise_Level1': level1}, index=names)
    raw = ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=[f'g{i}' for i in range(g)]))
    raw.obsm['spatial'] = np.c_[x, y]
    raw_path = tmp_path / 'raw.h5ad'
    raw.write_h5ad(raw_path)
    revise_path = tmp_path / 'SVC.h5ad'
    raw.write_h5ad(revise_path)
    ref_obs = pd.DataFrame({'Level1': ['A'] * 60 + ['B'] * 30})
    if reference_level2:
        ref_obs['Level2'] = ['A1'] * 30 + ['A2'] * 30 + ['B1'] * 30
    ref = ad.AnnData(rng.poisson(2, size=(90, g)).astype(np.float32), obs=ref_obs)
    ref_path = tmp_path / 'ref.h5ad'
    ref.write_h5ad(ref_path)

    sid = 'Slide-seqV2__synthetic__s1'
    uni.CELL = tmp_path / 'cell'
    uni.SPOT = tmp_path / 'spot'
    units = pd.DataFrame({'unit_id': names, 'Level1': level1, 'included': True, 'spatial_eligible': True,
                          'x': x, 'y': y, 'region': np.where(y < 50, 'tumor', 'normal')})
    for method, path in (('REVISE', revise_path), ('Raw', raw_path)):
        case = uni.cell_receipt(sid, method).parent
        case.mkdir(parents=True)
        units.to_csv(case / 'units.csv', index=False)
        (case / 'metrics.csv').write_text('metric,value\nA1_ARI,0.5\n')
        argv = ['python', 'tier1_metrics.py', 'compute', '--modality', 'hST', '--method', method,
                '--raw', str(raw_path), '--reference', str(ref_path), '--reference-label-col', 'Level1',
                '--seed', '0']
        (case / 'receipt.json').write_text(json.dumps({
            'argv': argv, 'input_path': str(path), 'metric_file_sha256': _sha(case / 'metrics.csv')}))
    return sid


def test_reference_counts_and_scores(tmp_path, monkeypatch):
    sid = _slice(tmp_path)
    monkeypatch.setitem(uni.METHODS, 'hST', ('Raw', 'Gaussian', 'REVISE'))
    root = tmp_path / 'out'
    assert uni.slices('hST') == [sid]
    assert uni.run_slice(root, sid, 'hST') == (sid, 'ok')
    targets = pd.read_csv(root / 'work' / sid / 'targets.csv')
    assert dict(zip(targets.level1, targets.k)) == {'A': 2, 'B': 1}
    for method in ('Raw', 'REVISE'):
        table = pd.read_csv(root / 'work' / sid / method / 'metrics.csv').set_index('metric')
        assert table.loc['C2_nhood_enrichment', 'status'] == 'ok'
        assert table.loc['C1_region_subtypes', 'status'] == 'ok'
        subtypes = pd.read_csv(root / 'work' / sid / method / 'subtypes.csv')
        assert set(subtypes.subtype) == {'A|0', 'A|1', 'B|0'}
        # the two A subtypes follow the left / right expression programmes
        receipt = json.loads((root / 'work' / sid / method / 'receipt.json').read_text())
        assert receipt['subtyped_level1'] == ['A']
    missing = pd.read_csv(root / 'work' / sid / 'Gaussian' / 'metrics.csv', keep_default_na=False)
    assert set(missing.status) == {'n/a'} and missing.note.str.contains('no core case').all()
    # a second pass reuses the finished cases
    assert uni.score_case(root, sid, 'hST', 'Raw', root / 'work' / sid / 'targets.csv') == ('Raw', 'cached')


def test_reference_without_level2_is_na(tmp_path):
    sid = _slice(tmp_path, reference_level2=False)
    root = tmp_path / 'out'
    uni.run_slice(root, sid, 'hST')
    table = pd.read_csv(root / 'work' / sid / 'REVISE' / 'metrics.csv', keep_default_na=False)
    assert set(table.status) == {'n/a'}
    assert table.note.str.contains('no Level2').all()


def test_sst_cell_cases_come_from_the_cell_level_roots(tmp_path, monkeypatch):
    """'sST-cell': REVISE from the cell-level core root, Raw-cell from its own root, the baselines from theirs."""
    for name in ('CELL', 'SPOT', 'CELL_BASELINES', 'CELL_BASELINES_GAPFILL', 'CELL_RAW'):
        monkeypatch.setattr(uni, name, tmp_path / name.lower())
    sid = 'Visium__synthetic__s1'
    argv = ['python', 'tier1_metrics.py', 'compute', '--modality', 'sST', '--raw', 'raw.h5ad']

    def case(folder, adata, *, core=False, status='ok'):
        folder.mkdir(parents=True)
        (folder / 'metrics.csv').write_text('metric,value\nA1_ARI,0.5\n')
        receipt = {'argv': argv + ['--adata', adata], 'metric_file_sha256': _sha(folder / 'metrics.csv')}
        receipt.update({'input_path': adata} if core else {'status': status})
        (folder / 'receipt.json').write_text(json.dumps(receipt))
        return folder

    revise = case(uni.cell_receipt(sid, 'REVISE').parent, 'SVC.h5ad', core=True)
    raw = case(uni.CELL_RAW / 'work' / sid / 'Raw-cell' / 'score', 'raw_cells.h5ad')
    tesla = case(uni.CELL_BASELINES / 'work' / sid / 'TESLA' / 'score', 'tesla_cells.h5ad')
    case(uni.CELL_BASELINES / 'work' / sid / 'iStar' / 'score', 'istar_cells.h5ad', status='error (exit 1)')
    case(uni.SPOT / 'work' / sid / 'detail' / 'Spotiphy', 'spot.h5ad')                # spot level: not a cell case
    assert uni.slices('sST-cell') == uni.slices('sST') == [sid] and uni.slices('hST') == []
    assert uni.METHODS['sST-cell'] == ('Raw-cell', 'TESLA', 'iStar', 'Spotiphy', 'REVISE')
    for method, folder, adata in (('REVISE', revise, 'SVC.h5ad'), ('Raw-cell', raw, 'raw_cells.h5ad'),
                                  ('TESLA', tesla, 'tesla_cells.h5ad')):
        found, reason = uni.core_case(sid, 'sST-cell', method)
        assert reason is None and found[0] == folder and found[2] == adata, method
    assert uni.core_case(sid, 'sST-cell', 'iStar') == (None, 'cell-level case not ok (error (exit 1))')
    assert uni.core_case(sid, 'sST-cell', 'Spotiphy') == (None, 'no cell-level case')
    assert uni.core_case(sid, 'sST', 'Spotiphy')[1] is None
    # a baseline the 2026-12-13 root never scored is read from the 2026-12-14 gap-fill root
    gap = case(uni.CELL_BASELINES_GAPFILL / 'work' / sid / 'Spotiphy' / 'score', 'spotiphy_nuclei.h5ad')
    found, reason = uni.core_case(sid, 'sST-cell', 'Spotiphy')
    assert reason is None and found[0] == gap and found[2] == 'spotiphy_nuclei.h5ad'
    assert uni.core_case(sid, 'sST-cell', 'TESLA')[0][0] == tesla                    # the 2026-12-13 case stays first
