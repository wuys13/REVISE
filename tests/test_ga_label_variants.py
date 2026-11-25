import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'scripts'), str(ROOT)]
import ga_label_variants as lv  # noqa: E402


def test_reference_labels_follow_label_set():
    obs = pd.DataFrame({'Level 1': pd.Categorical(['T', '', None, 'B']),
                        'author_broad_raw': ['T/NK', 'Malignant', 'Endothelial', 'B/Plasma'],
                        'annotation_level1': ['T', 'Epithelial', '', 'Plasma']})
    assert lv.reference_labels(obs, 'level1').tolist() == ['T', '', '', 'B']
    assert lv.reference_labels(obs, 'author_broad').tolist() == ['T/NK', 'Malignant', 'Endothelial', 'B/Plasma']
    assert lv.reference_labels(obs, 'level1_filled').tolist() == ['T', 'Epithelial', '', 'B']
    with pytest.raises(ValueError):
        lv.reference_labels(obs, 'other')


def test_collapse_sums_weights_inside_compartments():
    w = np.array([[0.5, 0.2, 0.2, 0.1], [0.1, 0.1, 0.4, 0.4]])
    merged, names = lv.collapse(w, ['T', 'NK', 'Epithelial', 'Macro'])
    assert names == ['T/NK', 'myeloid', 'parenchyma']
    assert np.allclose(merged, [[0.7, 0.1, 0.2], [0.2, 0.4, 0.4]])
    with pytest.raises(ValueError):
        lv.collapse(w, ['T', 'NK', 'Epithelial', 'Mystery'])
    rewritten, names = lv.collapse(w, ['T_NK', 'B_Plasma', 'Epithelial_cell', 'Vascular_EC'])   # separators as rewritten by the pipeline
    assert names == ['B/Plasma', 'T/NK', 'endothelial', 'parenchyma']
    assert np.allclose(rewritten, w[:, [1, 0, 3, 2]])


def test_concentration_equals_package_metrics():
    from revise.utils.confidence import entropy_certainty, max_confidence, top2_margin
    a = np.random.default_rng(0).dirichlet(np.ones(5), size=50)
    c = lv.concentration(a)
    assert np.allclose(c.confidence, max_confidence(a))
    assert np.allclose(c.certainty, entropy_certainty(a))
    assert np.allclose(c.margin, top2_margin(a))


def test_every_delivered_label_has_a_compartment():
    delivered = {'B', 'DC', 'Macro', 'Mast', 'NK', 'Plasma', 'T', 'Microglia', 'Epithelial', 'Fibroblast', 'Vascular EC', 'Pericyte',
                 'Lymphatic EC', 'SMC', 'Gliacyte', 'Oligodendrocyte', 'Astrocyte'}
    upstream = {'B/Plasma', 'Endothelial', 'Endothlial', 'Epithelial cell', 'Fibroblast', 'Malignant', 'Malignant cell', 'Mast', 'Mural',
                'Myeloid', 'Oligodendrocyte', 'Prolif', 'T/NK'}
    assert not (delivered | upstream) - set(lv.COMPARTMENT)
    assert len({lv._key(k) for k in lv.COMPARTMENT}) == len(lv.COMPARTMENT)   # keys stay distinct after separators are rewritten


def test_parse_setting_names_the_output_and_validates():
    assert lv.parse_setting('level1') == ('level1', None, 'level1')
    assert lv.parse_setting('author_broad@0.001') == ('author_broad', 0.001, 'author_broad_lamb0.001')
    for bad in ['other', 'level1@0', 'level1@-1']:
        with pytest.raises(ValueError):
            lv.parse_setting(bad)
