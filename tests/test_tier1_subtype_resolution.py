"""Synthetic checks for scripts/tier1_subtype_resolution.py (subtype resolution selected on REVISE)."""

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
pytest.importorskip('leidenalg')
import tier1_subtype_resolution as res  # noqa: E402
from test_tier1_subtype_uniform import _slice  # noqa: E402


def test_resolution_selected_on_revise_and_shared(tmp_path, monkeypatch):
    sid = _slice(tmp_path)
    monkeypatch.setitem(res.METHODS, 'hST', ('Raw', 'Gaussian', 'REVISE'))
    monkeypatch.setattr(res, 'GRID', (0.05, 0.3, 1.0))
    root = tmp_path / 'out'
    assert res.run_slice(root, sid, 'hST') == (sid, 'ok')
    work = root / 'work' / sid
    grid = pd.read_csv(work / 'resolution_grid.csv')
    assert list(grid.resolution) == [0.05, 0.3, 1.0] and grid.selected.sum() == 1
    chosen = json.loads((work / 'resolution.json').read_text())
    best = grid.loc[grid.selection_score.idxmax()]
    assert chosen['resolution'] == best.resolution == grid.loc[grid.selected, 'resolution'].iloc[0]
    revise = pd.read_csv(work / 'REVISE' / 'metrics.csv', keep_default_na=False).set_index('metric')
    assert set(revise.status) == {'ok'}
    # the reported REVISE scores are the grid row that was selected
    total = revise.value.astype(float).sum()
    assert abs(total - best.selection_score) < 1e-12
    raw = json.loads((work / 'Raw' / 'receipt.json').read_text())
    assert raw['resolution'] == chosen['resolution']
    assert f"resolution {chosen['resolution']:g}" in pd.read_csv(work / 'Raw' / 'metrics.csv').note.iloc[-1]
    missing = pd.read_csv(work / 'Gaussian' / 'metrics.csv', keep_default_na=False)
    assert set(missing.status) == {'n/a'}
    # second pass: everything cached
    assert res.run_slice(root, sid, 'hST') == (sid, 'ok')
    assert set(json.loads((work / 'done.json').read_text())['statuses'].values()) == {'cached'}
