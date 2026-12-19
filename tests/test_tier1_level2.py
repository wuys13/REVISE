"""Regression checks for the Tier 1 whole-slice subtype backfill."""

from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from tier1_level2 import expression, spatial_coherence, transfer_assignments


def test_dense_backed_expression_preserves_requested_axes(tmp_path):
    cells = pd.DataFrame(index=['a', 'b', 'c', 'd'])
    genes = pd.DataFrame(index=['x', 'y', 'z'])
    matrix = np.arange(12).reshape(4, 3)
    file = tmp_path / 'dense.h5ad'
    ad.AnnData(matrix, obs=cells, var=genes).write(file)
    source = ad.read_h5ad(file, backed='r')
    try:
        actual = expression(source, np.array([3, 1, 3]), pd.Index(['z', 'x']))
        np.testing.assert_array_equal(actual.X, matrix[[3, 1, 3]][:, [2, 0]])
        assert list(actual.obs_names) == ['d', 'b', 'd']
        assert list(actual.var_names) == ['z', 'x']
    finally:
        source.file.close()


def test_transfer_thresholds_and_invalid_weights():
    data = pd.DataFrame([[7, 3], [.54, .46], [0, 0], [np.nan, 1]],
                        index=['a', 'b', 'c', 'd'], columns=['alpha', 'beta'])
    result, normalized = transfer_assignments(data, data.index)
    assert result.reference_level2.tolist() == ['alpha', None, None, None]
    assert result.candidate_1.tolist() == ['alpha', 'alpha', None, None]
    np.testing.assert_allclose(normalized.to_numpy(), [[.7, .3], [.54, .46], [0, 0], [0, 0]])


def test_parent_spot_coherence_weights_neighbors_equally():
    graph = sparse.csr_matrix([[0.0, 1.0], [1.0, 0.0]])
    labels = np.array(['A', 'A', 'B', 'A'])
    parents = np.array([0, 0, 0, 1])
    # Spot 0's two A units each agree with spot 1. Spot 1 agrees with 2/3 of spot 0.
    assert np.isclose(spatial_coherence(labels, graph, parents), (2 + 2 / 3) / 4)
