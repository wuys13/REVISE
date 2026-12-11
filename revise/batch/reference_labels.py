"""Prepare a labelled copy of a signed atlas reference; the signed H5AD is never changed.

Atlas releases leave some cells without a broad label. The rule that fills or
keeps those blanks belongs to the atlas (``<project_root>/tools/level1_policy.py``);
this module only loads it, drops the cells that stay blank and writes the copy.
"""
from __future__ import annotations

from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd

from revise.utils.labels import normalize_cell_type_label


POLICY_COLUMN = 'Level 1'
COPY_NAME = 'reference_labelled.h5ad'


def _load_rules(path: Path):
    spec = spec_from_file_location('revise_atlas_level1_policy', path)
    if spec is None or not path.is_file():
        raise ValueError(f'Atlas label rules are missing: {path}')
    module = module_from_spec(spec)
    # Importing must not leave bytecode inside the atlas project.
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = previous
    return module


def rules_path(project_root: str | Path, broad_column: str, policy: str) -> Path | None:
    """The atlas rules apply to its signed broad column; other columns are used as signed."""
    if broad_column == POLICY_COLUMN:
        return Path(project_root) / 'tools/level1_policy.py'
    if policy != 'strict':
        raise ValueError(f'label_policy {policy!r} only applies to broad_column {POLICY_COLUMN!r}')
    return None


def broad_labels(obs: pd.DataFrame, *, rules: Path | None, policy: str, broad_column: str) -> np.ndarray:
    """Return one broad label per reference row; an empty string means unlabelled."""
    if rules is None:
        values = obs[broad_column].astype(object).where(obs[broad_column].notna(), '')
    else:
        values = _load_rules(rules).level1(obs, policy)
    labels = np.asarray([str(value).strip() for value in values], dtype=object)
    if not (labels != '').any():
        raise ValueError(f'No reference cells have a {broad_column!r} label under label_policy {policy!r}')
    return labels


def write_reference_copy(record: dict, *, cell_type: str | None = None) -> dict:
    """Write (or reuse) the copy described by ``record`` and return the completed record."""
    from .sample import file_identity

    source = Path(record['source']['path'])
    rules = None if record['rules'] is None else Path(record['rules']['path'])
    destination = Path(record['copy_path'])
    receipt = destination.with_suffix('.json')
    if destination.parent.is_symlink() or destination.is_symlink() or receipt.is_symlink():
        raise ValueError(f'Reference copy must not be a symlink: {destination}')
    try:
        previous = json.loads(receipt.read_text())
        reusable = (previous['record'] == record and previous['copy'] == file_identity(destination))
    except (OSError, ValueError, KeyError, TypeError):
        reusable = False
    if reusable:
        completed, counts = previous['copy'], previous['broad_counts']
    else:
        if (file_identity(source) != record['source']
                or (rules is not None and file_identity(rules) != record['rules'])):
            raise ValueError('Reference or label rules changed before the copy was written; retry')
        data = ad.read_h5ad(source)
        labels = broad_labels(data.obs, rules=rules, policy=record['label_policy'],
                              broad_column=record['broad_column'])
        keep = labels != ''
        data = data[keep].copy()
        data.obs[record['broad_column']] = pd.Categorical(labels[keep])
        counts = {str(key): int(value) for key, value in data.obs[record['broad_column']].value_counts().items()}
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_name(f'.{destination.name}.{os.getpid()}.tmp')
        try:
            data.write_h5ad(temporary)
            os.replace(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)
        completed = file_identity(destination)
        receipt.write_text(json.dumps({'record': record, 'copy': completed, 'broad_counts': counts}, indent=2) + '\n')
    if cell_type is not None:
        present = {normalize_cell_type_label(name).casefold() for name in counts}
        if normalize_cell_type_label(cell_type).casefold() not in present:
            raise ValueError(f'Broad type {cell_type!r} has no labelled reference cells '
                             f'under label_policy {record["label_policy"]!r}')
    return dict(record, copy=completed, broad_counts=counts)
