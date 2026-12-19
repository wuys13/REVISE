#!/usr/bin/env python
"""Pilot of the Local Refinement repairs on Tier 1 iST slices (QZ, isolated root).

Every run uses the inputs, reference and batch configuration of the delivered reconstruction of that slice; only
the settings of the variant differ, and outputs go to <root>/pilot/<variant>/<kind>/<sample>. Two kinds of run:

  full      the whole panel, for the delivery itself (cells kept, donors per cluster) and for scoring
  holdout   one fifth of the shared genes removed from the spatial input before anything runs, and still present
            in the reference: the reconstruction has to predict them, and the measurement is the truth

Commands: stage (engine snapshot), run (resumable queue, one process per task), regress (v0 against the
delivered SVC.h5ad), receipts (scorer commands for a variant), holdout-eval, collect.
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
ROOT = R / 'tier1_ist_refine_fix_20261215'
A1 = R / 'tier1_a1_raw_resolution_20261214'
PRODUCTION = (R / 'tier1_ist_soft_20261120', R / 'tier1_ist_xenium_crc_alltypes_20261126T061053Z')
ENGINE_BASE = R / 'tier1_ist_soft_20261120' / 'code'
GRID = [0.1, 0.3, 0.5, 0.8]
EVERYTHING = 10 ** 9                      # min_donors no cluster reaches: one cluster per type

# name -> changes to the delivered batch configuration. Every variant but v0 lets a group larger than
# max_cost_entries be solved in blocks: with the delivered engine such a sample fails as a whole.
SPLIT = {'oversize_groups': 'split'}
SUPPORT = {'min_donors': 20, 'unrefined_types': 'single_cluster'}
COVER = {'min_donors': 1, 'unrefined_types': 'single_cluster'}
VARIANTS = {
    'v0': {},
    'grid': {'local_refinement': {'resolutions': GRID}, 'output.ist_ot': SPLIT},
    'gain': {'local_refinement': {'resolutions': GRID, 'selection': 'align_gain'}, 'output.ist_ot': SPLIT},
    'support': {'local_refinement': SUPPORT, 'output.ist_ot': {'soft_rescue': False, **SPLIT}},
    'gain_support': {'local_refinement': {'resolutions': GRID, 'selection': 'align_gain', **SUPPORT},
                     'output.ist_ot': {'soft_rescue': False, **SPLIT}},
    'type_level': {'local_refinement': {'min_donors': EVERYTHING, 'unrefined_types': 'single_cluster'},
                   'output.ist_ot': {'soft_rescue': False, **SPLIT}},
    # Added after the first six slices were read (2026-12-15), not part of the declared set: only clusters with
    # no donor at all are merged, so no cell is dropped and a cluster with a few donors stays as delivered.
    'cover': {'local_refinement': COVER, 'output.ist_ot': {'soft_rescue': False, **SPLIT}},
    'gain_cover': {'local_refinement': {'resolutions': GRID, 'selection': 'align_gain', **COVER},
                   'output.ist_ot': {'soft_rescue': False, **SPLIT}},
    # Refinement v2 (2026-12-16): per type, reference cells weighted by how well they explain the cell's panel
    # counts (temperature from held-out panel genes), then the panel genes updated with the cell's own molecules
    # (strength from held-out molecules).  The local-refinement clusters are kept as delivered; the estimator
    # does not use them.  depth harmonic: chosen on the development slices by the within-type correlation of
    # held-out genes (query, the first choice, was stopped before any of its runs was scored).
    'posterior': {'output.ist_ot': {'soft_rescue': False, 'estimator': 'posterior', 'temperature': 'auto',
                                    'strength': 'auto', 'efficiency': 'type', 'depth': 'harmonic'}},
}
SLICES = ('BaristaSeq__BaristaSeq__slice1', 'STARmap__STARmap__BY3-1kgenes', 'MERFISH__MERFISH-Allen-VISp__MERFISH',
          'osmFISH__osmFISH__TonT-segmented-cells', 'CosMx-SMI__CosMx-AD__fov01-08',
          'MERSCOPE__Vizgen-MERSCOPE-CRC__HumanColonCancerPatient2', 'Xenium__10x-CRC__P2CRC')
# Slices of the refinement v2 confirmation, untouched while the estimator was developed on SLICES.
CONFIRMATION = ('BaristaSeq__BaristaSeq__slice2', 'BaristaSeq__BaristaSeq__slice3', 'CosMx-SMI__CosMx-AD__fov09-20',
                'Xenium__Xenium-AD__FAD-1', 'Xenium__10x-FFPE__Rep1', 'Xenium__10x-FFPE__Rep2', 'Xenium__10x-CRC__P1CRC',
                'Xenium__10x-CRC__P5CRC')
HOLDOUT_SEED = 42


# ---------------------------------------------------------------- small helpers
def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for piece in iter(lambda: stream.read(1 << 20), b''):
            digest.update(piece)
    return digest.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, data) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    stage = path.with_name(path.name + '.next')
    stage.write_text(json.dumps(data, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)))
    stage.replace(path)


def option(argv, flag):
    return argv[argv.index(flag) + 1] if flag in argv else None


def variant_document(document: dict, variant: str) -> dict:
    """The delivered batch configuration with the settings of `variant`."""
    out = json.loads(json.dumps(document))
    for section, changes in VARIANTS[variant].items():
        target = out
        for key in section.split('.'):
            target = target.setdefault(key, {})
        target.update(changes)
    return out


def held_out_genes(spatial_genes, reference_genes, seed: int = HOLDOUT_SEED) -> list[str]:
    import numpy as np
    shared = sorted(set(map(str, spatial_genes)) & set(map(str, reference_genes)))
    rng = np.random.default_rng(seed)
    return sorted(rng.choice(shared, size=max(2, len(shared) // 5), replace=False).tolist())


def production(sid: str, a1_root: Path = A1, roots=PRODUCTION) -> dict:
    """Where the delivered reconstruction of a slice is, and the configuration that produced it."""
    receipt = read(a1_root / 'work' / sid / 'REVISE' / 'receipt.json')
    svc = Path(option(receipt['argv'], '--adata'))
    for root in roots:
        if root in svc.parents:
            break
    else:
        raise SystemExit(f'{sid}: {svc} is not under a known production root')
    entry = read(root / 'status.json')
    entry = entry.get(sid) or next((v for v in entry.values() if isinstance(v, dict) and v.get('output') == str(svc.parent)),
                                   None) if isinstance(entry, dict) else None
    candidates = [entry.get('config')] if entry and entry.get('config') else []
    candidates += [root / 'configs' / sid / 'batch.yaml', root / 'configs' / f'{sid}.yaml']
    config = next((Path(c) for c in candidates if c and Path(c).is_file()), None)
    if config is None:
        raise SystemExit(f'{sid}: no batch configuration found under {root}')
    if entry and entry.get('config_sha256') and entry['config_sha256'] != sha256(config):
        raise SystemExit(f'{sid}: {config} no longer has the recorded hash')
    return dict(root=str(root), output=str(svc.parent), config=str(config), config_sha256=sha256(config),
                interpreter=(entry or {}).get('interpreter'), status=(entry or {}).get('status'))


# ---------------------------------------------------------------- engine snapshot
def stage(args) -> None:
    code = args.root / 'code'
    overlay = sorted(p for p in args.overlay.rglob('*.py'))
    manifest_path = args.root / 'code_manifest.json'
    if code.exists():
        if not manifest_path.is_file():
            raise SystemExit(f'{code} exists without a manifest; refusing to touch it')
    else:
        shutil.copytree(args.base, code, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
    changed = {}
    for source in overlay:
        relative = source.relative_to(args.overlay)
        target = code / relative
        base = args.base / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.is_file() or sha256(target) != sha256(source):
            shutil.copyfile(source, target)
        changed[str(relative)] = dict(sha256=sha256(target), base_sha256=sha256(base) if base.is_file() else None)
    files = {str(p.relative_to(code)): sha256(p) for p in sorted((code / 'revise').rglob('*.py'))}
    write(manifest_path, dict(base=str(args.base), overlay=changed, files=files,
                              utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())))
    untouched = [name for name, digest in files.items()
                 if name not in changed and (args.base / name).is_file() and sha256(args.base / name) != digest]
    print(f'{len(files)} engine files, {len(changed)} from the overlay, {len(untouched)} unexpected differences')
    for name, record in changed.items():
        print('  overlay', name, record['sha256'][:12], 'new file' if record['base_sha256'] is None else
              'same as base' if record['base_sha256'] == record['sha256'] else 'changed')
    if untouched:
        raise SystemExit(f'files differ from the base without being in the overlay: {untouched}')


# ---------------------------------------------------------------- one reconstruction
def holdout_input(args, sid: str, document: dict, source_root: Path) -> Path:
    """Batch input folder of the slice with the held-out genes removed from spatial.h5ad."""
    folder = args.root / 'holdout_inputs' / sid
    record = folder / 'held_genes.json'
    folder.mkdir(parents=True, exist_ok=True)
    with folder.with_name(sid + '.lock').open('a') as lock:         # several variants of a slice may start together
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not record.is_file():
            _write_holdout_input(folder, record, sid, document, source_root)
    return folder


def _write_holdout_input(folder: Path, record: Path, sid: str, document: dict, source_root: Path) -> None:
    import anndata as ad
    original = source_root / sid
    spatial = ad.read_h5ad(original / 'spatial.h5ad')
    reference = ad.read_h5ad(document['inputs']['reference']['path'], backed='r')
    held = held_out_genes(spatial.var_names, reference.var_names)
    (folder / sid).mkdir(parents=True, exist_ok=True)
    for item in original.iterdir():
        if item.name != 'spatial.h5ad' and not (folder / sid / item.name).exists():
            (folder / sid / item.name).symlink_to(item)
    spatial[:, ~spatial.var_names.isin(held)].copy().write_h5ad(folder / sid / 'spatial.h5ad')
    write(record, dict(sample_id=sid, seed=HOLDOUT_SEED, held=held, panel_genes=int(spatial.n_vars),
                       source=str(original / 'spatial.h5ad'), source_sha256=sha256(original / 'spatial.h5ad')))


def summarize(out: Path) -> dict:
    """What a finished delivery holds: cells, support, donors per OT group, refinement records."""
    import anndata as ad
    import numpy as np
    svc = ad.read_h5ad(out / 'SVC.h5ad', backed='r')
    raw = ad.read_h5ad(out / 'raw.h5ad', backed='r')
    meta = svc.uns.get('revise_reconstruction', {})
    result = dict(svc_shape=list(svc.shape), raw_shape=list(raw.shape),
                  clusters=int(svc.obs['SVC_cluster'].nunique()) if 'SVC_cluster' in svc.obs else None)
    if 'ot_group_candidate_sizes' in meta:
        donors = np.asarray(meta['ot_group_candidate_sizes'])
        cells = np.asarray(meta['ot_group_spatial_sizes'])
        result.update(ot_groups=int(len(donors)), median_donors=float(np.median(donors)),
                      groups_with_fewer_than_20_donors=int((donors < 20).sum()),
                      cells_in_groups_with_fewer_than_20_donors=int(cells[donors < 20].sum()),
                      largest_cost_matrix=int((donors * cells).max()))
    if 'revise_ist_support' in raw.obs:
        result['support'] = {str(k): int(v) for k, v in raw.obs['revise_ist_support'].astype(str).value_counts().items()}
    skipped = meta.get('skipped_cell_types', {})
    result['skipped_cell_types'] = [dict(v) for v in skipped.values()] if isinstance(skipped, dict) else list(skipped)
    records = meta.get('local_refinement_records')
    if records:
        records = json.loads(records)
        result['refinement'] = {name: {k: r[k] for k in ('selection', 'resolution', 'clusters_selected', 'clusters')}
                                | {'merged': len(r['merged'])} for name, r in records.items()}
    svc.file.close()
    raw.file.close()
    return result


def task(args) -> None:
    import yaml
    sid, variant, kind = args.sample_id, args.variant, args.kind
    source = production(sid, args.a1_root, tuple(args.production_root))
    folder = args.root / 'pilot' / variant / kind / sid
    document = yaml.safe_load(Path(source['config']).read_text())
    project = Path(source['config']).parent
    input_root = (project / document['input_root']).resolve()
    document = variant_document(document, variant)
    if kind == 'holdout':
        input_root = holdout_input(args, sid, document, input_root)
    document['input_root'] = str(input_root)
    document['output_root'] = str(folder / 'output')
    config = folder / 'batch.yaml'
    folder.mkdir(parents=True, exist_ok=True)
    config.write_text(json.dumps(document, indent=2))
    code = args.root / 'code'
    manifest = read(args.root / 'code_manifest.json')
    record = dict(sample_id=sid, variant=variant, kind=kind, status='running', config=str(config),
                  config_sha256=sha256(config), source=source, interpreter=sys.executable, code=str(code),
                  code_overlay=manifest['overlay'], settings=VARIANTS[variant], host=os.uname().nodename,
                  utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    write(folder / 'status.json', record)
    started = time.time()
    command = [sys.executable, '-m', 'revise.batch.cli', '--config', str(config)]
    env = dict(os.environ, PYTHONPATH=str(code), NUMPY_MADVISE_HUGEPAGE='0', MPLBACKEND='agg')
    with (folder / 'log.txt').open('w') as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, cwd=code, env=env)
        _, status, usage = os.wait4(process.pid, 0)
        code_exit = os.waitstatus_to_exitcode(status)
    record.update(seconds=round(time.time() - started), exit=code_exit, peak_rss_kib=usage.ru_maxrss)
    out = folder / 'output' / sid
    try:
        if code_exit:
            raise RuntimeError(f'reconstruction exited {code_exit}')
        receipt = read(out / 'reconstruction.json')
        if receipt.get('status') != 'succeeded':
            raise RuntimeError(f'reconstruction receipt says {receipt.get("status")}')
        record.update(summarize(out), output=str(out), status='ok',
                      hashes={name: sha256(out / name) for name in ('sample.yaml', 'raw.h5ad', 'SVC.h5ad')})
    except Exception as error:
        record.update(status='failed', error=repr(error))
    write(folder / 'status.json', record)
    print(sid, variant, kind, record['status'], record.get('error', ''), f'{record["seconds"]} s', flush=True)


def run(args) -> None:
    todo = [(variant, kind, sid) for sid in args.sample_id for variant in args.variant for kind in args.kind]
    print(f'{len(todo)} tasks', flush=True)
    for variant, kind, sid in todo:
        folder = args.root / 'pilot' / variant / kind / sid
        folder.mkdir(parents=True, exist_ok=True)
        done = folder / 'status.json'
        if done.is_file() and read(done).get('status') == 'ok' and not args.force:
            continue
        if done.is_file() and read(done).get('status') == 'failed' and not (args.force or args.retry):
            continue
        with (folder / 'lock').open('a') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                continue
            if done.is_file() and read(done).get('status') == 'ok' and not args.force:
                continue
            shutil.rmtree(folder / 'output', ignore_errors=True)
            command = [sys.executable, __file__, 'task', '--root', str(args.root), '--a1-root', str(args.a1_root),
                       '--sample-id', sid, '--variant', variant, '--kind', kind, '--production-root',
                       *map(str, args.production_root)]
            code = subprocess.run(command).returncode
            if code:
                print(sid, variant, kind, 'driver exit', code, flush=True)
            if done.is_file() and read(done).get('status') == 'failed':
                print((folder / 'log.txt').read_text()[-2500:], flush=True)


# ---------------------------------------------------------------- checks and tables
def regress(args) -> None:
    """v0 full output against the delivered reconstruction of the same slice."""
    import anndata as ad
    import numpy as np
    for sid in args.sample_id:
        status = args.root / 'pilot' / 'v0' / 'full' / sid / 'status.json'
        if not status.is_file() or read(status).get('status') != 'ok':
            print('no finished v0 run of', sid, flush=True)
            continue
        new = args.root / 'pilot' / 'v0' / 'full' / sid / 'output' / sid / 'SVC.h5ad'
        old = Path(production(sid, args.a1_root, tuple(args.production_root))['output']) / 'SVC.h5ad'
        a, b = ad.read_h5ad(new), ad.read_h5ad(old)
        same_axes = a.obs_names.equals(b.obs_names) and a.var_names.equals(b.var_names)
        result = dict(sample_id=sid, new=str(new), delivered=str(old), same_axes=bool(same_axes), shape=list(a.shape),
                      delivered_shape=list(b.shape))
        if same_axes:
            x, y = np.asarray(a.X, dtype=np.float64), np.asarray(b.X, dtype=np.float64)
            result.update(max_abs_difference=float(np.abs(x - y).max()), identical=bool(np.array_equal(x, y)),
                          max_relative_difference=float((np.abs(x - y) / np.maximum(np.abs(y), 1e-12)).max()),
                          same_clusters=bool((a.obs['SVC_cluster'].astype(str) == b.obs['SVC_cluster'].astype(str)).all()),
                          same_level1=bool((broad_labels(a) == broad_labels(b)).all()))
        write(args.root / 'pilot' / 'v0' / 'full' / sid / 'regression.json', result)
        print(json.dumps(result), flush=True)


def broad_labels(adata):
    """Broad type of every delivered cell: the delivery's own column, whatever the input called it."""
    column = next(name for name in ('revise_Level1', 'Level1') if name in adata.obs)
    return adata.obs[column].astype(str).to_numpy()


def drop_option(argv: list, flag: str) -> list:
    """argv without `flag` and its single value."""
    if flag not in argv:
        return list(argv)
    at = argv.index(flag)
    return list(argv[:at]) + list(argv[at + 2:])


def variant_argv(argv: list, old_svc: str, old_raw: str, out: Path, units: str, units_file: Path | None) -> list:
    """The stored REVISE scorer command of a slice, pointed at the delivery in `out`.

    units: `old` keeps the stored unit file; `common` uses `units_file` (stored units every variant delivered);
    `own` scores every cell this variant delivered.
    """
    result = [str(out / 'SVC.h5ad') if value == old_svc else str(out / 'raw.h5ad') if value == old_raw else value
              for value in argv]
    if units == 'own':
        result = drop_option(result, '--units-file')
    elif units == 'common':
        result[result.index('--units-file') + 1] = str(units_file)
    return result


def receipts(args) -> None:
    """Scorer commands of the variants: <root>/score/<units>/<variant>/work/<sample>/REVISE/receipt.json."""
    import anndata as ad
    import pandas as pd
    for sid in args.sample_id:
        finished = {}
        for variant in args.variant:
            status = args.root / 'pilot' / variant / 'full' / sid / 'status.json'
            if status.is_file() and read(status).get('status') == 'ok':
                finished[variant] = Path(read(status)['output'])
        if not finished:
            continue
        source = args.a1_root / 'work' / sid / 'REVISE' / 'receipt.json'
        record = read(source)
        old_svc, old_raw = option(record['argv'], '--adata'), option(record['argv'], '--raw')
        units_file = None
        if args.units == 'common':
            stored = pd.read_csv(option(record['argv'], '--units-file'), dtype=str, keep_default_na=False)['unit_id']
            keep = pd.Index(stored)
            for out in finished.values():
                delivered = ad.read_h5ad(out / 'SVC.h5ad', backed='r')
                keep = keep.intersection(delivered.obs_names.astype(str))
                delivered.file.close()
            units_file = args.root / 'score' / 'common' / 'units' / f'{sid}.csv'
            units_file.parent.mkdir(parents=True, exist_ok=True)
            if units_file.is_file():
                before = pd.read_csv(units_file, dtype=str, keep_default_na=False)['unit_id']
                if set(before) != set(keep):
                    # Scores already made on the earlier set would no longer be comparable with new ones.
                    raise SystemExit(f'{sid}: the common units changed from {len(before)} to {len(keep)}; '
                                     f'score the variants again under a new root')
            pd.DataFrame({'unit_id': keep}).to_csv(units_file, index=False)
            write(units_file.with_suffix('.json'), dict(sample_id=sid, stored_units=int(len(stored)), units=int(len(keep)),
                                                        variants=sorted(finished), sha256=sha256(units_file)))
            print('units', sid, len(stored), '->', len(keep), flush=True)
        for variant, out in finished.items():
            argv = variant_argv(record['argv'], old_svc, old_raw, out, args.units, units_file)
            write(args.root / 'score' / args.units / variant / 'work' / sid / 'REVISE' / 'receipt.json',
                  dict(status='ok', modality='iST', method='REVISE', sample_id=sid, argv=argv, variant=variant,
                       units=args.units, source_receipt=str(source)))
            print('receipt', args.units, variant, sid, flush=True)


def holdout_metrics(prediction, truth, train_prediction, train_truth, labels, per_gene: bool = False):
    """Held-out genes of the same cells. Values are counts over the cell's total on the training panel, times
    1e4, log1p. `within_type`: per gene, the correlation across cells after removing the type means.
    With `per_gene`, also the per-gene arrays behind the summary (the pooled RMSE is the root of their mean MSE)."""
    import numpy as np

    def scale(values, total):
        return np.log1p(np.divide(values, total[:, None], out=np.zeros(values.shape), where=total[:, None] > 0) * 1e4)

    keep = (train_prediction > 0) & (train_truth > 0)
    p, t, labels = scale(prediction[keep], train_prediction[keep]), scale(truth[keep], train_truth[keep]), labels[keep]

    def columns(a, b):
        a, b = a - a.mean(0), b - b.mean(0)
        den = np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0))
        return np.divide((a * b).sum(0), den, out=np.full(a.shape[1], np.nan), where=den > 0)

    centred_p, centred_t = p.copy(), t.copy()
    for name in np.unique(labels):
        rows = labels == name
        centred_p[rows] -= p[rows].mean(0)
        centred_t[rows] -= t[rows].mean(0)
    fraction_p = np.divide(prediction[keep], prediction[keep].sum(1, keepdims=True), out=np.zeros(p.shape),
                           where=prediction[keep].sum(1, keepdims=True) > 0)
    fraction_t = np.divide(truth[keep], truth[keep].sum(1, keepdims=True), out=np.zeros(t.shape),
                           where=truth[keep].sum(1, keepdims=True) > 0)
    positive = truth[keep].sum(1) > 0
    genes = dict(mse=((p - t) ** 2).mean(0), pearson=columns(p, t), pearson_within_type=columns(centred_p, centred_t))
    summary = dict(cells=int(keep.sum()), genes=int(p.shape[1]),
                   gene_pearson=float(np.nanmedian(genes['pearson'])),
                   gene_pearson_within_type=float(np.nanmedian(genes['pearson_within_type'])),
                   gene_pearson_within_type_mean=float(np.nanmean(genes['pearson_within_type'])),
                   cell_pearson=float(np.nanmedian(columns(p.T, t.T))),
                   rmse=float(np.sqrt(genes['mse'].mean())),
                   mae_fraction=float(np.abs(fraction_p[positive] - fraction_t[positive]).mean()))
    return (summary, genes) if per_gene else summary


def load_genes(path, genes, rows_per_block: int = 20_000):
    """In-memory copy of a delivery restricted to `genes` (those it has), read in row blocks."""
    import anndata as ad
    import numpy as np
    backed = ad.read_h5ad(path, backed='r')
    names = [g for g in genes if g in set(backed.var_names)]
    columns = backed.var_names.get_indexer(names)
    parts = []
    for start in range(0, backed.n_obs, rows_per_block):
        block = backed.X[start:start + rows_per_block]
        block = block.toarray() if hasattr(block, 'toarray') else np.asarray(block)
        parts.append(np.asarray(block[:, columns], dtype=np.float64))
    result = ad.AnnData(np.vstack(parts), obs=backed.obs.copy(), var=backed.var.iloc[columns].copy())
    backed.file.close()
    return result


def holdout_eval(args) -> None:
    import anndata as ad
    import numpy as np
    rows, gene_rows = [], []
    for sid in args.sample_id:
        record = args.root / 'holdout_inputs' / sid / 'held_genes.json'
        if not record.is_file():
            continue
        held = read(record)['held']
        truth_all = ad.read_h5ad(read(record)['source'])
        outputs = {}
        for variant in args.variant:
            status = args.root / 'pilot' / variant / 'holdout' / sid / 'status.json'
            fallback = getattr(args, 'fallback_root', None)
            if not status.is_file() and fallback is not None:
                # a variant run in another root counts only with the same held-out genes
                other = fallback / 'holdout_inputs' / sid / 'held_genes.json'
                if other.is_file() and read(other)['held'] == held:
                    status = fallback / 'pilot' / variant / 'holdout' / sid / 'status.json'
            if status.is_file() and read(status).get('status') == 'ok':
                outputs[variant] = load_genes(Path(read(status)['output']) / 'SVC.h5ad', list(truth_all.var_names))
        if not outputs:
            continue
        genes = [g for g in held if all(g in o.var_names for o in outputs.values())]
        train = [g for g in truth_all.var_names if g not in set(held) and all(g in o.var_names for o in outputs.values())]
        common = truth_all.obs_names
        for o in outputs.values():
            common = common.intersection(o.obs_names)
        dense = lambda x: np.asarray(x.toarray() if hasattr(x, 'toarray') else x, dtype=np.float64)  # noqa: E731
        # common: cells every variant delivered. own: all cells of the variant. With v0 present, two more:
        # v0_starved = common cells whose v0 group had fewer than 20 donors; v0_missing = cells v0 did not deliver.
        scopes = {'common': common, 'own': None}
        if 'v0' in outputs:
            v0 = outputs['v0']
            if 'revise_ist_donor_count' in v0.obs:
                donors = v0.obs['revise_ist_donor_count'].astype(float)
                scopes['v0_starved'] = common.intersection(v0.obs_names[(donors < 20).to_numpy()])
            scopes['v0_missing'] = truth_all.obs_names.difference(v0.obs_names)
        for variant, o in outputs.items():
            for scope, wanted in scopes.items():
                cells = truth_all.obs_names.intersection(o.obs_names)
                if wanted is not None:
                    cells = cells.intersection(wanted)
                if len(cells) < 20:
                    continue
                part = o[cells]
                metrics, by_gene = holdout_metrics(
                    dense(part[:, genes].X), dense(truth_all[cells, genes].X), dense(part[:, train].X).sum(1),
                    dense(truth_all[cells, train].X).sum(1), broad_labels(part), per_gene=True)
                rows.append(dict(sample_id=sid, variant=variant, scope=scope, delivered_cells=int(o.n_obs),
                                 spatial_cells=int(truth_all.n_obs), held_genes=len(genes), **metrics))
                gene_rows.extend(dict(sample_id=sid, variant=variant, scope=scope, gene=gene,
                                      **{key: float(values[i]) for key, values in by_gene.items()})
                                 for i, gene in enumerate(genes))
                print(json.dumps(rows[-1]), flush=True)
    import pandas as pd
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out / 'holdout.csv', index=False)
    pd.DataFrame(gene_rows).to_csv(args.out / 'holdout_genes.csv', index=False)


def refinement_tables(root: Path):
    """Per type of every finished run with a repair option: what was selected, and the score of each resolution."""
    import anndata as ad
    import pandas as pd
    types, scores = [], []
    for status in sorted((root / 'pilot').glob('*/*/*/status.json')):
        record = read(status)
        if record.get('status') != 'ok':
            continue
        delivery = ad.read_h5ad(Path(record['output']) / 'SVC.h5ad', backed='r')
        stored = delivery.uns.get('revise_reconstruction', {}).get('local_refinement_records')
        delivery.file.close()
        if not stored:
            continue
        key = dict(sample_id=record['sample_id'], variant=record['variant'], kind=record['kind'])
        for cell_type, entry in json.loads(stored).items():
            donors = list(entry.get('donors', {}).values())
            cells = list(entry.get('cells', {}).values())
            types.append(dict(key, cell_type=cell_type, selection=entry['selection'], resolution=entry['resolution'],
                              clusters_selected=entry['clusters_selected'], clusters=entry['clusters'],
                              merged=len(entry.get('merged', {})), cells=sum(cells), donors=sum(donors),
                              fewest_donors=min(donors) if donors else None))
            table = pd.DataFrame(entry.get('scores') or {})
            for row in table.to_dict('records'):
                scores.append(dict(key, cell_type=cell_type, selected=entry['resolution'], **row))
    return pd.DataFrame(types), pd.DataFrame(scores)


def collect(args) -> None:
    import pandas as pd
    rows = []
    for status in sorted((args.root / 'pilot').glob('*/*/*/status.json')):
        record = read(status)
        row = {k: record.get(k) for k in ('sample_id', 'variant', 'kind', 'status', 'seconds', 'peak_rss_kib', 'clusters',
                                         'ot_groups', 'median_donors', 'groups_with_fewer_than_20_donors',
                                         'cells_in_groups_with_fewer_than_20_donors', 'largest_cost_matrix', 'error',
                                         'config_sha256', 'host')}
        row.update(svc_cells=(record.get('svc_shape') or [None])[0], raw_cells=(record.get('raw_shape') or [None])[0],
                   svc_genes=(record.get('svc_shape') or [None, None])[1])
        for key, value in (record.get('support') or {}).items():
            row[f'support_{key}'] = value
        row['skipped_cell_types'] = json.dumps(record.get('skipped_cell_types', []), ensure_ascii=False)
        row['refinement'] = json.dumps(record.get('refinement', {}), ensure_ascii=False)
        for name, digest in (record.get('hashes') or {}).items():
            row[f'sha256_{name}'] = digest
        rows.append(row)
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out / 'pilot_runs.csv', index=False)
    types, scores = refinement_tables(args.root)
    types.to_csv(args.out / 'pilot_refinement_types.csv', index=False)
    scores.to_csv(args.out / 'pilot_refinement_scores.csv', index=False)
    regressions = [read(p) for p in sorted((args.root / 'pilot' / 'v0' / 'full').glob('*/regression.json'))]
    if regressions:
        pd.DataFrame(regressions).to_csv(args.out / 'regression.csv', index=False)
    shutil.copyfile(args.root / 'code_manifest.json', args.out / 'code_manifest.json')
    print(f'{len(rows)} runs -> {args.out}')


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ('stage', 'run', 'task', 'regress', 'receipts', 'holdout-eval', 'collect'):
        p = sub.add_parser(name)
        p.add_argument('--root', type=Path, default=ROOT)
        p.add_argument('--a1-root', type=Path, default=A1)
        p.add_argument('--production-root', type=Path, nargs='+', default=list(PRODUCTION))
        if name == 'stage':
            p.add_argument('--base', type=Path, default=ENGINE_BASE)
            p.add_argument('--overlay', type=Path, required=True)
        if name in ('run', 'regress', 'receipts', 'holdout-eval'):
            p.add_argument('--sample-id', nargs='+', default=list(SLICES))
        if name in ('run', 'receipts', 'holdout-eval'):
            p.add_argument('--variant', nargs='+', default=list(VARIANTS), choices=list(VARIANTS))
        if name == 'run':
            p.add_argument('--kind', nargs='+', default=['full', 'holdout'], choices=['full', 'holdout'])
            p.add_argument('--force', action='store_true')
            p.add_argument('--retry', action='store_true')
        if name == 'task':
            p.add_argument('--sample-id', required=True)
            p.add_argument('--variant', required=True, choices=list(VARIANTS))
            p.add_argument('--kind', required=True, choices=['full', 'holdout'])
        if name == 'receipts':
            p.add_argument('--units', default='common', choices=['common', 'old', 'own'])
        if name in ('holdout-eval', 'collect'):
            p.add_argument('--out', type=Path, required=True)
        if name == 'holdout-eval':
            p.add_argument('--fallback-root', type=Path, help='root of variants that this root did not run')
    args = parser.parse_args(argv)
    {'stage': stage, 'run': run, 'task': task, 'regress': regress, 'receipts': receipts,
     'holdout-eval': holdout_eval, 'collect': collect}[args.command](args)


if __name__ == '__main__':
    main()
