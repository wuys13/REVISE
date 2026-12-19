"""Evaluate only the three subtype-dependent metrics on verified whole-slice inputs."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from tier1_full_slice import metrics, read_method_details, sha256, write_csv, write_json


METRIC_NAMES = ('A2_ASW_Level2', 'C1_region_subtypes', 'C2_nhood_enrichment')
VARIANTS = ('reference', 'spatial')


def read(path):
    return json.loads(path.read_text())


def switch(argv, name, default=None):
    return argv[argv.index(name) + 1] if name in argv else default


def matrix_for_embedding(receipt, units, eligible):
    argv = receipt['argv']
    method = switch(argv, '--method')
    source = ad.read_h5ad(receipt['input_path'], backed='r')
    raw = source if receipt['input_path'] == switch(argv, '--raw') else ad.read_h5ad(switch(argv, '--raw'), backed='r')
    try:
        if not source.obs_names.equals(units.index):
            raise ValueError('Frozen whole-slice unit export disagrees with the method input axis')
        core = units['included'].map(lambda x: str(x).lower() == 'true').to_numpy()
        positions = np.flatnonzero(core)
        exact = eligible.to_numpy()[core]
        embedding_key = switch(argv, '--embedding-key')
        if embedding_key:
            return np.asarray(source.obsm[embedding_key], dtype=np.float32)[eligible.to_numpy(), :metrics.N_PCS]
        modality = switch(argv, '--modality')
        raw_scale = metrics.resolve_scale(switch(argv, '--raw-scale', 'auto'), modality, 'Raw', raw)
        axes = []
        if '--common-with' in argv:
            for value in argv[argv.index('--common-with') + 1:]:
                if value.startswith('--'):
                    break
                with_axes = ad.read_h5ad(value, backed='r')
                try:
                    axes.append(with_axes.var_names.copy())
                finally:
                    with_axes.file.close()
        raw_features = None
        if modality != 'iST':
            raw_ln = metrics._normalized_raw(raw.to_memory(), raw_scale, raw.obs_names)
            raw_features = metrics.raw_feature_genes(raw_ln, modality)
        genes = metrics.shared_genes(raw, source.var_names, axes, modality, raw_features=raw_features)
        if len(genes) < 2:
            return None
        # For parity with the core scorer, normalize on all method genes before slicing the shared genes.
        block = source[positions, :].to_memory()
        block.obs['_label'] = units.loc[core, 'Level1'].to_numpy()
        scale = metrics.resolve_scale(switch(argv, '--scale', 'auto'), modality, method, source)
        if method == 'type-mean':
            block = metrics.make_cell_type_mean_baseline(block, '_label')
        block = metrics.lognorm(block, scale if method not in ('Raw', 'type-mean') else raw_scale)
        block.var_names_make_unique()
        return metrics.pca_embedding(block[:, genes].X, int(switch(argv, '--seed', 0)))[exact]
    finally:
        source.file.close()
        if raw is not source:
            raw.file.close()


def selected_labels(sidecar, variant):
    field = 'reference_level2' if variant == 'reference' else 'spatial_cluster'
    table = sidecar.rename(columns={'level1': 'l1', field: 'l2'}).copy()
    valid = table.l1.ne('') & table.l2.ne('')
    counts = table[valid].groupby('l1').l2.nunique()
    return table.loc[valid & table.l1.isin(counts[counts >= 2].index), ['l1', 'l2', 'label_source']]


def score(case, level2, dest, variant):
    source = case / 'metrics.csv'
    receipt_path = case / 'receipt.json'
    inputs = read(receipt_path)
    if inputs['metric_file_sha256'] != sha256(source):
        raise ValueError('Core scoring receipt differs from its metric file')
    path = Path(inputs['input_path'])
    stamp = path.stat()
    if (stamp.st_size, stamp.st_mtime_ns) != (inputs['input_size'], inputs['input_mtime_ns']):
        raise ValueError('Core matrix changed after its scoring receipt was written')
    origin = read(level2 / 'receipt.json')
    if origin['input_fingerprints'] != inputs['source_inputs'] or origin['units_csv_sha256'] != sha256(level2 / 'units.csv'):
        raise ValueError('Subtype sidecar belongs to different registered input files')
    signature = {'core_metric_sha256': sha256(source), 'levels_sha256': origin['units_csv_sha256'], 'variant': variant}
    dest.mkdir(parents=True, exist_ok=True)
    if (dest / 'receipt.json').is_file():
        saved = read(dest / 'receipt.json')
        if saved['signature'] == signature and saved['metrics_sha256'] == sha256(dest / 'metrics.csv'):
            return
    table = read_method_details(source)
    result = table.loc[table.metric.isin(METRIC_NAMES)].copy()
    units = pd.read_csv(case / 'units.csv', dtype={'unit_id': str}, keep_default_na=False).set_index('unit_id')
    source_details = sha256(case / 'units.csv')
    method = result.method.iloc[0]
    seed = int(switch(inputs['argv'], '--seed', 0))
    labels = selected_labels(pd.read_csv(level2 / 'units.csv', dtype=str, keep_default_na=False).set_index('unit_id'), variant)
    eligible = units['included'].map(lambda x: str(x).lower() == 'true') & units.Level1.isin(labels.l1)
    if method == 'REVISE':
        eligible &= units.index.isin(labels.index)
        matched = labels.l1.reindex(units.index)
        if units.loc[eligible, 'Level1'].ne(matched[eligible]).any():
            raise ValueError('Level1 identity changed between the core score and the subtype sidecar')
    details = pd.DataFrame({'included': eligible, 'subtype': '', 'silhouette_subtype': np.nan}, index=units.index)
    scores = {name: metrics.na('fewer than ten units with a usable Level2 type', int(eligible.sum()))
              for name in METRIC_NAMES}
    if eligible.sum() >= 10:
        embedding = matrix_for_embedding(inputs, units, eligible)
        broad = units.loc[eligible, 'Level1'].to_numpy()
        if method == 'REVISE':
            fine = [f'{a}|{b}' for a, b in labels.reindex(units.index[eligible])[['l1', 'l2']].to_numpy()]
            fine = np.asarray(fine, dtype=str)
        elif embedding is not None:
            target = labels.groupby('l1').l2.nunique().to_dict()
            fine = metrics.subcluster_within_types(embedding, broad, target, seed)
        else:
            fine = None
        if fine is None or len(np.unique(fine)) < 2:
            scores = {name: metrics.na('fewer than two Level2 subtypes or no comparator embedding', len(broad))
                      for name in METRIC_NAMES}
        else:
            details.loc[eligible, 'subtype'] = fine
            if embedding is not None and len(np.unique(fine)) < len(fine):
                values, = metrics.exact_silhouettes(embedding, fine)
                details.loc[eligible, 'silhouette_subtype'] = values
                scores[METRIC_NAMES[0]] = metrics.ok(values.mean(), len(fine), 'whole-slice Level2 silhouette')
            else:
                scores[METRIC_NAMES[0]] = metrics.na('no valid embedding silhouette', len(fine))
            spatial = units.loc[eligible, 'spatial_eligible'].map(lambda x: str(x).lower() == 'true').to_numpy()
            xy = units.loc[eligible, ['x', 'y']].apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
            spatial &= np.isfinite(xy).all(axis=1)
            region = units.loc[eligible, 'region'].replace('', None).to_numpy()
            if spatial.sum() >= 2 and not switch(inputs['argv'], '--embedding-key'):
                scores[METRIC_NAMES[1]], regional = metrics.c1_region_specific_subtypes(
                    broad[spatial], fine[spatial], region[spatial], seed)
                if regional is not None:
                    write_csv(dest / 'region_enrichment.csv', regional)
            else:
                scores[METRIC_NAMES[1]] = metrics.na('needs finite spatial coordinates and expression', int(spatial.sum()))
            categories = pd.Categorical(fine[spatial])
            if len(categories.categories) >= 2:
                graph = metrics.knn_graph(xy[spatial])
                z, contacts = metrics.full_slice_neighborhood_enrichment(graph, categories, metrics.N_PERMS_NHOOD, seed)
                i, j = np.triu_indices(len(z), k=1)
                write_csv(dest / 'neighborhood_pairs.csv', pd.DataFrame({
                    'subtype_a': categories.categories[i], 'subtype_b': categories.categories[j],
                    'z_score': z[i, j], 'contacts': contacts[i, j]}))
                ratio = np.mean(np.abs(np.nan_to_num(z[i, j])) > 2)
                scores[METRIC_NAMES[2]] = metrics.ok(ratio, len(categories), '1,000 seeded spatial permutations')
            else:
                scores[METRIC_NAMES[2]] = metrics.na('fewer than two spatially eligible subtypes', len(categories))
    exploratory = variant == 'spatial' or labels.label_source.isin(['reference_leiden', 'reference_prepared']).any()
    for index, row in result.iterrows():
        value = scores[row.metric]
        result.loc[index, ['value', 'n_units', 'status', 'note']] = (
            value.value, value.n_units, value.status,
            f'{variant} Level2; {"exploratory; " if exploratory else ""}{value.note}')
    write_csv(dest / 'metrics.csv', result)
    write_csv(dest / 'units.csv', details.rename_axis('unit_id').reset_index())
    if source_details != sha256(case / 'units.csv') or signature['core_metric_sha256'] != sha256(source):
        raise ValueError('Core outputs changed during subtype scoring')
    write_json(dest / 'receipt.json', {'signature': signature, 'exploratory': bool(exploratory),
                                      'metrics_sha256': sha256(dest / 'metrics.csv'),
                                      'units_sha256': sha256(dest / 'units.csv'), 'units': len(units),
                                      'core_case': str(case)})
