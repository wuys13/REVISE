"""Atlas references with blank broad labels are reconstructed from a labelled copy."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from revise.batch.reference_labels import broad_labels, rules_path, write_reference_copy
from revise.batch.sample import file_identity

# Stand-in with the atlas module's interface; the rules themselves belong to the atlas.
RULES = '''
def level1(obs, policy="strict"):
    signed = ["" if v != v else str(v) for v in obs["Level 1"]]
    if policy == "strict":
        return signed
    return [s or ("" if p != p else str(p)) for s, p in zip(signed, obs["annotation_level1"])]
'''


def make_record(tmp_path, policy):
    (tmp_path / 'atlas/tools').mkdir(parents=True)
    (tmp_path / 'atlas/tools/level1_policy.py').write_text(RULES)
    obs = pd.DataFrame({
        'Level 1': ['T', '', '', 'B'],
        'annotation_level1': ['T', 'Mast', np.nan, 'B'],
        'Level 2': ['t1', np.nan, np.nan, np.nan],
    }, index=['c1', 'c2', 'c3', 'c4'])
    source = tmp_path / 'reference.h5ad'
    ad.AnnData(np.ones((4, 2)), obs=obs).write_h5ad(source)
    rules = rules_path(tmp_path / 'atlas', 'Level 1', policy)
    return {'label_policy': policy, 'broad_column': 'Level 1', 'rules': file_identity(rules),
            'source': file_identity(source), 'n_obs': 4,
            'n_removed': int((broad_labels(obs, rules=rules, policy=policy, broad_column='Level 1') == '').sum()),
            'copy_path': str(tmp_path / 'out/.revise/reference_labelled.h5ad')}


@pytest.mark.parametrize('policy, kept, labels', [
    ('strict', ['c1', 'c4'], ['T', 'B']),
    ('pipeline_first', ['c1', 'c2', 'c4'], ['T', 'Mast', 'B']),
])
def test_copy_drops_blank_broad_cells_and_keeps_blank_subtypes(tmp_path, policy, kept, labels):
    record = make_record(tmp_path, policy)
    completed = write_reference_copy(record)
    copy = ad.read_h5ad(completed['copy']['path'])
    assert list(copy.obs_names) == kept
    assert list(copy.obs['Level 1']) == labels
    assert int(copy.obs['Level 2'].isna().sum()) == len(kept) - 1
    assert record['n_obs'] - record['n_removed'] == len(kept)
    assert file_identity(Path(record['source']['path'])) == record['source']
    assert write_reference_copy(record) == completed
    assert not (tmp_path / 'atlas/tools/__pycache__').exists()


def test_requested_broad_type_without_labelled_cells_fails(tmp_path):
    with pytest.raises(ValueError, match='no labelled reference cells'):
        write_reference_copy(make_record(tmp_path, 'strict'), cell_type='Mast')


def test_reference_without_any_label_fails():
    obs = pd.DataFrame({'broad': ['', np.nan]})
    with pytest.raises(ValueError, match='No reference cells'):
        broad_labels(obs, rules=None, policy='strict', broad_column='broad')
