"""Backfill subtype evidence on the frozen whole-slice delivery axis."""

from __future__ import annotations

import argparse
from contextlib import ExitStack
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc

from tier1_full_slice import inventory, metrics, sha256, write_csv, write_json
from tier1_prepare import EMPTY, fine_decision, reference_leiden_labels
from revise.backend.kernels.ot import OTKernel
from revise.utils.labels import normalize_cell_type_label


SEED = 42
SPATIAL_RESOLUTIONS = (0.6, 0.7, 0.8)
CONFIDENCE = 0.50
MARGIN = 0.15
LABEL = 'tier1_level2'
FINE_COLUMNS = ('Level2', 'Level 2', 'revise_Level2', 'revise_fine', 'subclass_label')
SWEEP_COLUMNS = ('sample_id', 'level1', 'resolution', 'cluster_count', 'cluster_sizes',
                 'mean_spatial_weight', 'balanced_score', 'transfer_alignment', 'selected')


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(path.read_text())


def opened(path, stack):
    value = ad.read_h5ad(path, backed='r')
    stack.callback(value.file.close)
    if not value.obs_names.is_unique:
        raise ValueError(f'Duplicate unit IDs in {path}')
    return value


def clean(values):
    return metrics._clean_labels(values).replace(list(EMPTY), None).map(
        lambda value: normalize_cell_type_label(value) if value is not None else None)


def expression(source, rows, genes):
    order = source.var_names.get_indexer(genes)
    if (order < 0).any() or not pd.Index(order).is_unique:
        raise ValueError('Expression genes are outside the registered axis')
    rows = np.asarray(rows)
    sorted_rows, inverse = np.unique(rows, return_inverse=True)
    if source.isbacked and isinstance(source.X, h5py.Dataset):
        # HDF5 allows one fancy index at a time. Slice the sampled columns after each row read.
        storage = source.X
        matrix = np.empty((len(sorted_rows), len(order)), dtype=storage.dtype)
        for start in range(0, len(sorted_rows), 2048):
            subset = sorted_rows[start:start + 2048]
            matrix[start:start + len(subset)] = storage[subset, :][:, order]
        block = ad.AnnData(matrix, obs=source.obs.iloc[sorted_rows].copy(), var=source.var.iloc[order].copy())
    else:
        value = source[sorted_rows, order]
        block = value.to_memory(copy=True) if source.isbacked else value.copy()
    return block if np.array_equal(inverse, np.arange(len(rows))) else block[inverse].copy()


def stat(path):
    item = Path(path).stat()
    return [item.st_size, item.st_mtime_ns]


def reference_partition(reference, group, rows, columns, cache, identity):
    signature = hashlib.sha256(json.dumps([identity, group, columns], sort_keys=True).encode()).hexdigest()
    directory = cache / signature
    directory.mkdir(parents=True, exist_ok=True)
    labels_path = directory / 'labels.csv'
    receipt_path = directory / 'receipt.json'
    ids = reference.obs_names[rows]
    with (directory / '.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if receipt_path.is_file():
            receipt = read(receipt_path)
            saved = pd.read_csv(labels_path, dtype=str, keep_default_na=False)
            if sha256(labels_path) != receipt['labels_sha256'] or not pd.Index(saved['unit_id']).equals(ids):
                raise ValueError('Cached reference subtype partition disagrees with registered cells')
            return saved['level2'].replace('', None).to_numpy(), receipt
        source, values = None, None
        for name in columns:
            if name not in reference.obs:
                continue
            candidate = clean(reference.obs[name].iloc[rows])
            decision = fine_decision({'cells': len(rows), 'fine_filled': candidate.notna().mean(),
                                      'fine_types': candidate.nunique()})
            if decision == 'author':
                source, values = name, candidate.to_numpy()
                break
        resolution = None
        origin = 'reference_annotation'
        if source is None and len(rows) >= 40 and reference.n_vars >= 2:
            origin = 'reference_leiden'
            sub = expression(reference, rows, reference.var_names)
            values, resolution, count = reference_leiden_labels(sub, group)
            if count < 2:
                values = None
        if values is None:
            origin = 'insufficient_reference_subtypes'
            values = np.full(len(rows), None, dtype=object)
        elif source == 'revise_fine':
            previous = reference.uns.get('tier1_reference_preparation', {})
            if isinstance(previous, str):
                previous = json.loads(previous)
            existing = previous.get('types', {}).get(group, {})
            if existing.get('source') in ('leiden', 'leiden_single'):
                origin, resolution = 'reference_leiden', existing.get('resolution')
            elif existing.get('source') != 'author':
                origin = 'reference_prepared'
        write_csv(labels_path, pd.DataFrame({'unit_id': ids, 'level2': values}))
        receipt = {'reference': identity, 'level1': group, 'origin': origin, 'source_column': source,
                   'resolution': resolution, 'reference_cells': len(rows),
                   'subtypes': int(pd.Series(values).nunique()), 'labels_sha256': sha256(labels_path)}
        write_json(receipt_path, receipt)
        return values, receipt


def transfer_assignments(weights, ids):
    if not weights.index.equals(ids) or weights.shape[1] < 2:
        raise ValueError('Subtype transfer returned a different axis or fewer than two subtypes')
    values = weights.to_numpy(dtype=float)
    good = np.isfinite(values).all(axis=1) & (values >= 0).all(axis=1)
    total = values.sum(axis=1)
    good &= np.isfinite(total) & (total > 0)
    normalized = np.divide(values, total[:, None], out=np.zeros_like(values), where=good[:, None])
    order = np.argsort(-normalized, axis=1, kind='stable')[:, :2]
    first, second = np.take_along_axis(normalized, order, axis=1).T
    leading = np.asarray(weights.columns, dtype=object)[order]
    accepted = good & (first >= CONFIDENCE) & (first - second >= MARGIN)
    return pd.DataFrame({
        'reference_level2': np.where(accepted, leading[:, 0], None),
        'candidate_1': np.where(good, leading[:, 0], None),
        'candidate_2': np.where(good, leading[:, 1], None),
        'weight_1': np.where(good, first, np.nan), 'weight_2': np.where(good, second, np.nan),
        'status': np.where(accepted, 'assigned', 'ambiguous_transfer'),
    }, index=ids), pd.DataFrame(normalized, index=ids, columns=weights.columns)


def group_profiles(matrix, labels):
    categories = pd.Categorical(labels)
    result = np.vstack([np.asarray(matrix[categories.codes == j].mean(axis=0)).ravel()
                        for j in range(len(categories.categories))])
    return result, categories.categories


def marker_panel(reference, labels):
    """Hold out up to five detected subtype-enriched shared genes per subtype."""
    profiles, categories = group_profiles(reference.X, labels)
    opposing = (profiles.sum(axis=0) - profiles) / (len(profiles) - 1)
    panel = {}
    for label, signal in zip(categories, profiles - opposing):
        order = np.argsort(-signal, kind='stable')
        panel[str(label)] = list(reference.var_names[order[signal[order] > 0][:5]])
    return panel


def measure_holdout(table, measured, rows, panel):
    genes = sorted({gene for group in panel.values() for gene in group if gene in measured.var_names})
    if not genes or (np.asarray(rows) < 0).any():
        return pd.Series(np.nan, index=table.index)
    unique, inverse = np.unique(rows, return_inverse=True)
    block = expression(measured, unique, genes)
    # Normalize against the measured library, not only the marker genes selected for validation.
    scale = metrics.resolve_scale('auto', 'iST', 'Raw', measured)
    if scale == 'counts':
        totals = np.concatenate([
            np.asarray(measured[unique[i:i + 4096], :].X.sum(axis=1)).ravel()
            for i in range(0, len(unique), 4096)
        ])
        block.X = block.X.astype(np.float32, copy=False)
        factors = np.divide(1e4, totals, out=np.zeros_like(totals, dtype=float), where=totals > 0)
        from scipy import sparse
        block.X = sparse.diags(factors) @ block.X
        scale = 'normalized'
    block = metrics.lognorm(block, scale)
    scores = {}
    for label, group in panel.items():
        keep = block.var_names.isin(group)
        if keep.any():
            scores[label] = np.asarray(block.X[:, keep].mean(axis=1)).ravel()[inverse]
    values = pd.DataFrame(scores, index=table.index)
    margin = pd.Series(np.nan, index=table.index)
    if len(values.columns) >= 2:
        for label in values.columns:
            assigned = table['reference_level2'] == label
            margin.loc[assigned] = (values[label] - values.drop(columns=label).max(axis=1)).loc[assigned]
    return margin


def spatial_coherence(labels, graph, parents=None):
    if graph.nnz == 0:
        return np.nan
    edges = graph.tocoo()
    if parents is None:
        return float(np.sum(edges.data * (labels[edges.row] == labels[edges.col])) / len(labels))
    codes = pd.Categorical(labels).codes
    size = int(codes.max()) + 1
    counts = np.bincount(parents * size + codes, minlength=graph.shape[0] * size).reshape(-1, size)
    fractions = counts / counts.sum(axis=1, keepdims=True)
    # Each neighboring measured spot contributes one equally weighted set of virtual cells.
    return float(np.sum(counts * (graph @ fractions)) / len(labels))


def sweep(matrix, coords, resolutions, parents=None, weights=None, assignments=None, scale='counts'):
    if matrix.n_obs < 3 or matrix.n_vars < 2:
        return [], None, None
    if parents is None:
        graph = metrics.knn_graph(coords) if np.isfinite(coords).all() else None
        parent_codes = None
    else:
        _, first, parent_codes = np.unique(parents, return_index=True, return_inverse=True)
        xy = coords[first]
        graph = metrics.knn_graph(xy) if len(xy) >= 2 and np.isfinite(xy).all() else None
    if graph is None or not graph.nnz:
        return [], None, None
    work = metrics.lognorm(matrix, scale)
    if work.n_vars > 100:
        sc.pp.highly_variable_genes(work, n_top_genes=100)
        keep = work.var.highly_variable.to_numpy()
        if keep.sum() >= 2:
            work = work[:, keep].copy()
    components = min(30, work.n_obs - 1, work.n_vars - 1)
    sc.pp.pca(work, n_comps=components, random_state=SEED)
    sc.pp.neighbors(work, n_pcs=components, random_state=SEED, n_neighbors=min(15, work.n_obs - 1))
    results, partitions = [], {}
    for res in sorted(set(resolutions)):
        sc.tl.leiden(work, resolution=res, random_state=SEED, flavor='igraph', n_iterations=2,
                     directed=False, key_added='tier1_cluster')
        labels = work.obs['tier1_cluster'].astype(str).to_numpy()
        partitions[res] = labels
        sizes = pd.Series(labels).value_counts()
        coherence = spatial_coherence(labels, graph, parent_codes)
        alignment = np.nan if weights is None else sum(
            weights.loc[labels == label].sum(axis=0).max() for label in sizes.index) / len(labels)
        results.append({'resolution': res, 'cluster_count': len(sizes), 'cluster_sizes': sizes.to_json(),
                        'mean_spatial_weight': coherence, 'balanced_score': coherence * np.log(len(sizes)),
                        'transfer_alignment': alignment, 'selected': False})
    eligible = [row for row in results if row['cluster_count'] >= 2 and np.isfinite(row['balanced_score'])]
    if not eligible:
        return results, None, None
    best = max(eligible, key=lambda row: (row['balanced_score'], -row['resolution']))
    best['selected'] = True
    selected = partitions[best['resolution']]
    matched = np.full(len(selected), None, dtype=object)
    if assignments is not None:
        for cluster in np.unique(selected):
            mask = selected == cluster
            counts = assignments.loc[mask, 'reference_level2'].value_counts()
            if len(counts) and counts.iloc[0] > mask.sum() / 2:
                matched[mask] = counts.index[0]
    return results, selected, matched


def route_parameters(document):
    from revise.config.authority import ENGINE_DEFAULTS, ROUTES

    alg = document.get('algorithm', {})
    method = alg.get('ot_method') or ('pot' if alg.get('svc_type') == 'sp-SVC' else 'tacco')
    if method == 'pot':
        defaults = ENGINE_DEFAULTS['ot']['lr']['pot']
        options = {f'pot_{k}': defaults[k] for k in ('reg', 'reg_m', 'reg_type')}
    elif method == 'tacco':
        options = ROUTES['application']['sc-SVC:cluster'].overrides['sc']['tacco_annotate'].copy()
    else:
        raise ValueError(f'Unsupported registered solver {method!r}')
    return method, options


def integral_nonnegative_expression(matrix):
    from scipy import sparse

    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix).ravel()
    for start in range(0, len(values), 2**20):
        block = values[start:start + 2**20]
        if not np.isfinite(block).all() or (block < 0).any():
            raise ValueError('Subtype transfer requires finite nonnegative expression')
        if not np.equal(block, np.floor(block)).all():
            return False
    return True


def run_slice(row, archived, staged, manifest, work):
    import yaml

    sample = row['sample_id']
    destination = work / 'level2' / sample
    destination.mkdir(parents=True, exist_ok=True)
    config = yaml.safe_load(Path(archived['config']).read_text())
    solver, options = route_parameters(config)
    resolutions = config.get('local_refinement', {}).get('resolutions') or SPATIAL_RESOLUTIONS
    raw_path, svc_path, ref_path = (Path(row[key]) for key in ('raw_path', 'svc_path', 'reference'))
    inputs = {str(p): stat(p) for p in (raw_path, svc_path, ref_path, Path(archived['config']), Path(row['receipt_path']))}
    with (destination / '.lock').open('a') as lock, ExitStack() as stack:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (destination / 'receipt.json').is_file():
            receipt = read(destination / 'receipt.json')
            if receipt['files'] != inputs or receipt['units_csv_sha256'] != sha256(destination / 'units.csv'):
                raise ValueError('Existing Level2 result differs from current inputs or has changed')
            return receipt
        raw, svc, reference = (opened(p, stack) for p in (raw_path, svc_path, ref_path))
        if raw.n_obs != row['before_observations'] or svc.n_obs != row['after_cells']:
            raise ValueError('Delivered unit counts differ from the registered inventory')
        ids = svc.obs_names
        label_col = metrics._first_filled(svc.obs, metrics.LABEL_CANDIDATES)
        if label_col is None:
            raise ValueError('No delivered SVC Level1 labels')
        broad = clean(svc.obs[label_col])
        ref_broad = row['broad'] or staged.get('broad') or manifest['broad']
        if ref_broad not in reference.obs and manifest['broad'] in reference.obs:
            ref_broad = manifest['broad']
        if ref_broad not in reference.obs:
            raise ValueError(f'Registered reference is missing {ref_broad}')
        reference_labels = clean(reference.obs[ref_broad])
        prior = metrics._first_filled(svc.obs, metrics.SUBTYPE_CANDIDATES)
        table = pd.DataFrame(index=ids)
        table['level1'] = broad
        table[['reference_level2', 'label_source', 'spatial_cluster', 'spatial_cluster_level2',
               'candidate_1', 'candidate_2', 'parent_spot', 'reason']] = None
        table[['weight_1', 'weight_2', 'heldout_marker_margin']] = np.nan
        table['status'] = 'unresolved'
        table.loc[broad.isna(), 'reason'] = 'missing anchored Level1'
        parent = svc.obs['spot_name'].astype(str) if row['modality'] == 'sST' and 'spot_name' in svc.obs else None
        if row['modality'] == 'sST' and parent is None:
            raise ValueError('sST virtual cells are missing measured parent spot IDs')
        measured_rows = raw.obs_names.get_indexer(parent if parent is not None else ids)
        if parent is not None:
            table['parent_spot'] = parent
        coords = np.full((len(ids), 2), np.nan)
        if 'spatial' in raw.obsm:
            present = measured_rows >= 0
            coords[present] = np.asarray(raw.obsm['spatial'])[measured_rows[present], :2]
        target = svc if parent is not None else raw
        shared = (reference.var_names.intersection(target.var_names, sort=False)
                  .intersection(raw.var_names, sort=False).unique())
        scale = metrics.resolve_scale('auto', row['modality'], 'REVISE' if parent is not None else 'Raw', target)
        fine = list(dict.fromkeys(c for c in (manifest.get('fine'), *FINE_COLUMNS, staged.get('fine')) if c))
        identity = {'path': str(ref_path), 'fingerprint': row['input_fingerprints']['reference'],
                    'file_state': inputs[str(ref_path)], 'broad_column': ref_broad}
        sweeps, groups = [], []
        for group in sorted(broad.dropna().unique()):
            positions = np.flatnonzero(broad.eq(group).to_numpy() & (measured_rows >= 0))
            if not len(positions):
                table.loc[broad.eq(group), 'reason'] = 'no measured unit or parent spot'
                continue
            names = ids[positions]
            print(f'LEVEL2 {sample} {group}: {len(names)} spatial units', flush=True)
            grp = {'level1': group, 'target_units': len(names)}
            groups.append(grp)
            curr, weights = None, None
            features = shared
            try:
                if prior:
                    values = metrics._clean_labels(svc.obs[prior].iloc[positions])
                    table.loc[names, 'reference_level2'] = values.to_numpy()
                    table.loc[names, 'label_source'] = 'delivered'
                    table.loc[names[values.notna()], 'status'] = 'assigned'
                    table.loc[names[values.isna()], 'reason'] = 'missing delivered subtype'
                    curr = table.loc[names, ['reference_level2']]
                else:
                    ref_rows = np.flatnonzero(reference_labels.eq(group).to_numpy())
                    if len(ref_rows) == 0 or len(shared) < 2:
                        grp['reason'] = 'absent reference Level1 or fewer than two measured shared genes'
                    else:
                        labels, reference_receipt = reference_partition(reference, group, ref_rows, fine,
                                                                        work / 'reference_cache', identity)
                        grp['reference'] = reference_receipt
                        valid_ref = pd.notna(labels)
                        if reference_receipt['subtypes'] < 2:
                            grp['reason'] = 'reference has no usable subtype partition'
                        else:
                            ref = expression(reference, ref_rows[valid_ref], shared)
                            ref.obs[LABEL] = pd.Categorical(labels[valid_ref])
                            panel = marker_panel(ref, labels[valid_ref])
                            withheld = {g for genes in panel.values() for g in genes}
                            features = shared[~shared.isin(withheld)]
                            if len(features) > 2000:
                                profiles, _ = group_profiles(ref[:, features].X, labels[valid_ref])
                                keep = np.argsort(-profiles.var(axis=0), kind='stable')[:2000]
                                features = features[np.sort(keep)]
                            if len(features) < 2:
                                grp['reason'] = 'fewer than two measured shared genes after marker holdout'
                            else:
                                target_rows = positions if parent is not None else measured_rows[positions]
                                spatial = expression(target, target_rows, features)
                                # Preserve the delivered ID order after an exact Raw lookup.
                                spatial.obs_names = names
                                nonzero = np.asarray(spatial.X.sum(axis=1)).ravel() > 0
                                if not nonzero.any():
                                    grp['reason'] = 'no expression on held-in measured genes'
                                else:
                                    reduced = spatial[nonzero].copy()
                                    ref_transfer = ref[:, features].copy()
                                    method, parameters = solver, options
                                    if method == 'tacco' and (
                                        scale == 'normalized' or not integral_nonnegative_expression(reduced.X)
                                        or not integral_nonnegative_expression(ref_transfer.X)
                                    ):
                                        # POT accepts nonnegative continuous profiles. Keep the virtual-cell
                                        # expression intact instead of rounding it into synthetic counts.
                                        method, parameters = route_parameters({'algorithm': {'ot_method': 'pot'}})
                                        grp['solver_fallback'] = 'TACCO requires integer counts; used POT on continuous profiles'
                                    grp['transfer_solver'] = method
                                    grp['transfer_solver_options'] = parameters
                                    annotated = OTKernel.annotate(
                                        reduced, ref_transfer, method=method, annotation_key=LABEL,
                                        confidence_key='tier1_transfer_weight', **parameters)
                                    curr, weights = transfer_assignments(annotated.obsm[LABEL], reduced.obs_names)
                                    table.loc[curr.index, curr.columns] = curr
                                    table.loc[names, 'label_source'] = reference_receipt['origin']
                                    table.loc[names[~nonzero], 'reason'] = 'no expression on held-in measured genes'
                                    table.loc[curr.index[curr.status == 'ambiguous_transfer'], 'reason'] = 'low transfer weight or margin'
                                    grp['heldout_markers'] = panel
                                    grp['transfer_genes'] = len(features)
                                    weight_dir = destination / 'transfer'
                                    weight_dir.mkdir(exist_ok=True)
                                    weight_file = weight_dir / f'{hashlib.sha256(group.encode()).hexdigest()[:16]}.csv'
                                    write_csv(weight_file, weights.rename_axis('unit_id').reset_index())
                                    grp['weights_csv'] = str(weight_file.relative_to(destination))
                                    grp['weights_sha256'] = sha256(weight_file)
                                    marker_margin = measure_holdout(table.loc[names], raw, measured_rows[positions], panel)
                                    table.loc[names, 'heldout_marker_margin'] = marker_margin
                                    grp['positive_marker_margin'] = int((marker_margin > 0).sum())
                                    grp['marker_margin_tested'] = int(marker_margin.notna().sum())
                if 'reason' in grp:
                    table.loc[names, 'reason'] = grp['reason']
                spatial_ids = positions[np.isfinite(coords[positions]).all(axis=1)]
                if len(spatial_ids) >= 3 and len(features) >= 2:
                    names_for_sweep = ids[spatial_ids]
                    subset = expression(target, spatial_ids if parent is not None else measured_rows[spatial_ids], features)
                    subset.obs_names = names_for_sweep
                    scores, clustering, match = sweep(
                        subset, coords[spatial_ids], resolutions,
                        parents=None if parent is None else parent.iloc[spatial_ids].to_numpy(),
                        weights=None if weights is None else weights.reindex(names_for_sweep, fill_value=0),
                        assignments=None if curr is None else curr.reindex(names_for_sweep), scale=scale)
                    for score in scores:
                        sweeps.append({'sample_id': sample, 'level1': group, **score})
                    if clustering is not None:
                        table.loc[names_for_sweep, 'spatial_cluster'] = [f'{group}__spatial_{x}' for x in clustering]
                        table.loc[names_for_sweep, 'spatial_cluster_level2'] = match
            except (ValueError, RuntimeError, KeyError, OSError) as exc:
                grp['failure'] = f'{type(exc).__name__}: {exc}'
                lacking = table.index.isin(names) & table['reference_level2'].isna()
                table.loc[lacking, 'reason'] = grp['failure']
                print(f'LEVEL2 GROUP ERROR {sample} {group}: {grp["failure"]}', flush=True)
        table.loc[table['status'].eq('unresolved') & table['reason'].isna(), 'reason'] = 'no eligible measured unit'
        table.insert(0, 'sample_id', sample)
        if {p: stat(p) for p in inputs} != inputs:
            raise ValueError('A registered input changed during the Level2 analysis')
        write_csv(destination / 'units.csv', table.rename_axis('unit_id').reset_index())
        write_csv(destination / 'resolution_sweep.csv', pd.DataFrame(sweeps, columns=SWEEP_COLUMNS))
        receipt = {'sample_id': sample, 'modality': row['modality'], 'input_fingerprints': row['input_fingerprints'],
                   'reconstruction_receipt_sha256': sha256(Path(row['receipt_path'])), 'files': inputs,
                   'solver': solver, 'solver_options': options, 'seed': SEED, 'spatial_resolutions': list(resolutions),
                   'groups': groups, 'unit_rows': len(table),
                   'level2_assigned': int(table['reference_level2'].notna().sum()),
                   'spatial_clustered': int(table['spatial_cluster'].notna().sum()),
                   'units_csv_sha256': sha256(destination / 'units.csv'),
                   'resolution_sweep_sha256': sha256(destination / 'resolution_sweep.csv'),
                   'interpreter': sys.executable, 'host': os.uname().nodename, 'finished_utc': now()}
        write_json(destination / 'receipt.json', receipt)
        print(f'LEVEL2 DONE {sample}: {receipt["level2_assigned"]}/{len(table)} assigned', flush=True)
        return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--cohort', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--sample-id', required=True)
    args = parser.parse_args()
    prep = args.project / 'tier1_runs_20261117' / 'prep'
    archived = {row['sample_id']: row for row in read(args.cohort / 'reconstructed-receipt.json')['rows']}
    staged = {row['sample_id']: row for row in read(prep / 'staged.json')}
    manifest = {row['sample_id']: row for row in read(prep / 'tier1_manifest.json')}
    row = next(r for r in inventory(args.cohort, args.project) if r['sample_id'] == args.sample_id)
    run_slice(row, archived[args.sample_id], staged[args.sample_id], manifest[args.sample_id], args.work)


if __name__ == '__main__':
    main()
