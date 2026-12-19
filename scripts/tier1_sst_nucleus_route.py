#!/usr/bin/env python3
"""Tier 1 sST nucleus route: a real Visium slice through the sST placement-bench route (decision 2026-12-16).

The bench (scripts/sst_placement_bench.py) chose, on simulated Visium spots with Xenium truth, an image route for the
two sST problems: nuclei from the H&E become the cells; an image model (route 3, HEDeST-type) scores each nucleus;
the engine's quota LAP places in-spot types (`inputs.pm_on_cell`) and `algorithm.sst_out_of_spot` publishes the nuclei
between spots. This script stages a real Tier 1 slice so that the bench subcommands run on it unchanged:

  stage : from the slice's Tier 1 Spotiphy run record (spot registration onto the H&E, the image, um/px from the 100 um
          spot pitch) and its Tier 1 reconstruction receipt (engine input, reference, broad column), write
            <root>/sim/<sid>/off0/spots.h5ad   the Tier 1 engine input spots, obsm['spatial'] in um
            <root>/sim/<sid>/off0/grid.json    bounds = spot extent +- --margin-um (gap nuclei kept inside)
            <root>/sim/<sid>/off0/truth_cells.csv  empty (no truth on a real slice)
            <root>/image/<sid>/he-crop.png + image_transform.json   crop resampled to --target-mpp um/px (the scale the
                 bench features / HIPT were built at; hires images are upsampled, i.e. the bench seg_d* conditions)
            <root>/coords/<sid>.json           delivered coordinates <-> um (affine, exact up to the registration)
            <root>/stage/<sid>.json            inputs, hashes, image tier
  cells : after the bench run, write the scoring inputs of the slice in delivered coordinates:
            in-spot cells.h5ad (engine SVC.h5ad, obsm['spatial'] = nucleus centroid) + positions.csv, and the all-cells
            variant (in-spot + out-of-spot) with its own positions.csv.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

POSITION_COLUMNS = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres']


def sha256(path, block=1 << 22):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(block), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, default=str))


def register(st, positions_path):
    """Delivered spot coordinates -> Space Ranger full-resolution pixels (affine least squares, two-pixel test), as
    the Tier 1 Spotiphy / image-baseline wrappers do. Returns (full_px, fit 3x2, residual max)."""
    codes = pd.Index(st.obs_names.astype(str)).str.extract(r'([ACGT]{16}-[0-9]+)$', expand=False)
    if codes.isna().any() or not codes.is_unique:
        raise ValueError('observation IDs do not map uniquely to Visium barcodes')
    head = pd.read_csv(positions_path, nrows=1, header=None).iloc[0].astype(str).tolist()
    table = (pd.read_csv(positions_path, dtype={'barcode': str}) if 'barcode' in head else
             pd.read_csv(positions_path, header=None, names=POSITION_COLUMNS, dtype={'barcode': str})).set_index('barcode')
    sel = table.loc[codes.to_numpy()]
    xy = np.asarray(st.obsm['spatial'], dtype=float)[:, :2]
    full = sel[['pxl_col_in_fullres', 'pxl_row_in_fullres']].to_numpy(float)
    design = np.column_stack((xy, np.ones(len(xy))))
    fit, _, rank, _ = np.linalg.lstsq(design, full, rcond=None)
    residual = float(np.linalg.norm(design @ fit - full, axis=1).max())
    if rank != 3 or residual > 2:
        raise ValueError(f'registration fails the two-pixel test: {residual:.3f}')
    return full, fit, residual


def cmd_stage(args):
    import anndata as ad
    from PIL import Image
    from scipy.spatial import cKDTree

    sid = args.sid
    root = Path(args.root)
    record = json.loads(Path(args.spotiphy_record).read_text())
    config = record['config']
    receipt = json.loads(Path(args.reconstruction).read_text())
    effective = receipt['inputs']['configuration']['effective']
    engine_input = Path(receipt['inputs']['configuration']['sample_dir']) / 'spatial.h5ad'
    st = ad.read_h5ad(engine_input)
    st.var_names_make_unique()
    full, fit, residual = register(st, config['positions'])
    full_mpp = 100.0 / float(np.median(cKDTree(full).query(full, k=2)[0][:, 1]))
    um = full * full_mpp
    # delivered -> um and back (affine; the delivered frame is an affine image of the full-resolution pixels)
    design = np.column_stack((np.asarray(st.obsm['spatial'], float)[:, :2], np.ones(st.n_obs)))
    to_um = np.linalg.lstsq(design, um, rcond=None)[0]
    to_delivered = np.linalg.lstsq(np.column_stack((um, np.ones(st.n_obs))), design[:, :2], rcond=None)[0]

    spots = st.copy()
    spots.obsm['spatial_delivered'] = np.asarray(st.obsm['spatial'], float)[:, :2]
    spots.obsm['spatial'] = um
    sim = root / 'sim' / sid / 'off0'
    sim.mkdir(parents=True, exist_ok=True)
    spots.write_h5ad(sim / 'spots.h5ad')
    pd.DataFrame(columns=['cell_id', 'x', 'y', 'label']).to_csv(sim / 'truth_cells.csv', index=False)
    bounds = [float(um[:, 0].min() - args.margin_um), float(um[:, 0].max() + args.margin_um),
              float(um[:, 1].min() - args.margin_um), float(um[:, 1].max() + args.margin_um)]
    write_json(sim / 'grid.json', dict(bounds=bounds, real_slice=True, n_spots=int(st.n_obs),
                                       spot_diameter_um=55.0, pitch_um=100.0))

    sf = json.loads(Path(config['scalefactors']).read_text())
    key = config.get('image_scale_key')
    scale = float(sf[key]) if key else 1.0
    image_mpp = full_mpp / scale
    Image.MAX_IMAGE_PIXELS = None
    image = Image.open(config['image'])
    spots_img = full * scale
    margin_px = (args.margin_um + args.crop_extra_um) / image_mpp
    origin = np.maximum(np.floor(spots_img.min(0) - margin_px).astype(int), 0)
    end = np.minimum(np.ceil(spots_img.max(0) + margin_px).astype(int), np.array(image.size))
    crop = image.crop((int(origin[0]), int(origin[1]), int(end[0]), int(end[1]))).convert('RGB')
    image.close()
    factor = image_mpp / args.target_mpp
    resized = crop.resize((int(round(crop.width * factor)), int(round(crop.height * factor))),
                          Image.LANCZOS if factor < 1 else Image.BICUBIC)
    image_dir = root / 'image' / sid
    image_dir.mkdir(parents=True, exist_ok=True)
    resized.save(image_dir / 'he-crop.png')
    meta = dict(xenium_mpp=full_mpp, linear=[[scale, 0.0], [0.0, scale]], shift=[0.0, 0.0],
                crop_origin=[int(origin[0]), int(origin[1])], resize_scale=factor, target_mpp=args.target_mpp,
                image_size=[resized.width, resized.height],
                note='bench meta: um / xenium_mpp = full-res px; @ linear = image px; - crop_origin; * resize_scale')
    write_json(image_dir / 'image_transform.json', meta)
    write_json(root / 'coords' / f'{sid}.json', dict(delivered_to_um=to_um.tolist(), um_to_delivered=to_delivered.tolist(),
                                                     full_mpp=full_mpp, registration_residual_px=residual))
    tier = 'native' if image_mpp <= args.native_mpp_max else 'degraded'
    write_json(root / 'stage' / f'{sid}.json', dict(
        sid=sid, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), engine_input=str(engine_input),
        engine_input_sha256=sha256(engine_input), reference=effective['inputs']['reference']['path'],
        broad_column=effective['global_anchoring']['broad_column'], tier1_svc=receipt['outputs']['svc']['path'],
        tier1_raw=receipt['outputs']['raw']['path'], image=config['image'], image_um_per_px=image_mpp, image_tier=tier,
        full_um_per_px=full_mpp, crop_um_per_px=args.target_mpp, crop_size=[resized.width, resized.height],
        spotiphy_record=str(args.spotiphy_record), reconstruction=str(args.reconstruction),
        microns_per_coordinate=receipt['coordinates'].get('microns_per_coordinate')))
    print('STAGED', sid, tier, round(image_mpp, 3), 'um/px ->', resized.size, flush=True)


def cmd_cells(args):
    """Scoring inputs in delivered coordinates: in-spot (engine SVC.h5ad of the nucleus route) and all cells."""
    import anndata as ad

    root = Path(args.root)
    coords = json.loads((root / 'coords' / f'{args.sid}.json').read_text())
    back = np.asarray(coords['um_to_delivered'])
    run = Path(args.run)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    def delivered(xy):
        xy = np.asarray(xy, float)[:, :2]
        return np.column_stack((xy, np.ones(len(xy)))) @ back

    svc = ad.read_h5ad(run / 'SVC.h5ad')
    svc.obsm['spatial_um'] = np.asarray(svc.obsm['spatial'], float)[:, :2]
    svc.obsm['spatial'] = delivered(svc.obsm['spatial_um'])
    svc.obs['in_spot'] = True
    svc.write_h5ad(out / 'cells_in_spot.h5ad')
    pd.DataFrame({'cell_id': svc.obs_names, 'x': svc.obsm['spatial'][:, 0], 'y': svc.obsm['spatial'][:, 1]}).to_csv(
        out / 'positions_in_spot.csv', index=False)
    record = dict(sid=args.sid, run=str(run), n_in_spot=int(svc.n_obs))
    gap_path = run / 'SVC_out_of_spot.h5ad'
    if gap_path.exists():
        gap = ad.read_h5ad(gap_path)
        gap.obsm['spatial_um'] = np.asarray(gap.obsm['spatial'], float)[:, :2]
        gap.obsm['spatial'] = delivered(gap.obsm['spatial_um'])
        label_col = next(c for c in ('revise_Level1', 'cell_type') if c in svc.obs.columns)
        gap.obs[label_col] = gap.obs['cell_type'].astype(str)
        # The all-cells score needs a parent for every cell: a gap cell takes its nearest spot (recorded as such).
        gap.obs['spot_name'] = gap.obs['nearest_spot'].astype(str)
        common = svc.var_names.intersection(gap.var_names)
        both = ad.concat([svc[:, common], gap[:, common]], join='inner', merge='first')
        both.obs['in_spot'] = np.r_[np.ones(svc.n_obs, bool), np.zeros(gap.n_obs, bool)]
        both.write_h5ad(out / 'cells_all.h5ad')
        pd.DataFrame({'cell_id': both.obs_names, 'x': both.obsm['spatial'][:, 0], 'y': both.obsm['spatial'][:, 1]}).to_csv(
            out / 'positions_all.csv', index=False)
        record.update(n_gap=int(gap.n_obs), n_all=int(both.n_obs), label_col=label_col)
    write_json(out / 'cells.json', record)
    print('CELLS', json.dumps(record), flush=True)


A1_ROOT_NAME = 'tier1_a1_raw_resolution_20261214'


def score_steps(sid, method, adata, positions, case, *, label_col, python, a1_root, c4_threads, scale='normalized'):
    """The three scorer commands of one slice x method, built from the commands Fig. 3 scored REVISE with:
    core (+C3) and C4 from the cell-level REVISE receipt, A1 / B3-B5 from the REVISE overlay of the Raw-cell
    resolution root (same resolution.json, so the slice is clustered at the resolution Raw-cell selected).
    Only method name, matrix, positions, label column, scale and the output folders change."""
    import tier1_protocol_rescore as rescore
    import tier1_sst_cell_baselines as cells
    case = Path(case)
    template = cells.receipt_argv(sid, 'REVISE')
    scorer = cells.CELL / 'scripts' / 'tier1_metrics.py'
    core = cells.core_argv(template, python=python, scorer=scorer, method=method, adata=adata, case=case,
                           label_col=label_col, scale=scale, positions=positions)
    c4 = cells.c4_argv(core) + ['--c4-only', '--c4-threads', str(c4_threads)]
    overlay = rescore.read(Path(a1_root) / 'work' / sid / 'REVISE' / 'receipt.json')
    if overlay.get('status') != 'ok':
        raise SystemExit(f'{sid}: the Raw-cell resolution overlay of REVISE is not ok')
    cluster = list(overlay['argv'])
    cluster[0] = str(python)
    for flag, value in (('--method', method), ('--adata', adata), ('--positions', positions), ('--label-col', label_col),
                        ('--scale', scale), ('--out', case / 'cluster' / 'computing.csv'),
                        ('--detail', case / 'cluster')):
        cluster = cells._set(cluster, flag, value)
    resolution = Path(cells.option(cluster, '--resolution-file'))
    if not resolution.is_file():
        raise SystemExit(f'{sid}: {resolution} missing')
    return (('core', core, case), ('c4', c4, case / 'c4'), ('cluster', cluster, case / 'cluster')), resolution


def cmd_score(args):
    """Score the in-spot (main) and all-cells (supplementary) outputs of a slice with the Fig. 3 cell-level protocol."""
    import tier1_protocol_rescore as rescore
    import tier1_sst_spot as spot
    root = Path(args.root)
    cells_dir = Path(args.cells)
    record = json.loads((cells_dir / 'cells.json').read_text())
    python, env = spot.local_env()
    # The A1 value depends on the BLAS / numba thread count (CID4465 in spot: 0.220 at 12 BLAS threads with numba
    # unset, 0.280 at 8 everywhere, 0.212 at 1), so every step runs with the A1 root's setting (--threads, default 8).
    env.update({name: str(args.threads) for name in SCORER_THREAD_VARS})
    a1_root = Path(args.a1_root) if args.a1_root else rescore.R / A1_ROOT_NAME
    variants = [('in_spot', args.method)]
    if (cells_dir / 'cells_all.h5ad').is_file():
        variants.append(('all', f'{args.method}-all'))
    out = {}
    for variant, method in variants:
        case = root / args.score_dir / args.sid / method
        steps, resolution = score_steps(
            args.sid, method, cells_dir / f'cells_{variant}.h5ad', cells_dir / f'positions_{variant}.csv', case,
            label_col=record.get('label_col', args.label_col), python=python, a1_root=a1_root,
            c4_threads=args.c4_threads)
        statuses = {}
        for name, argv, folder in steps:
            argv = [str(a) for a in argv]
            done = folder / 'receipt.json'
            if done.is_file() and rescore.read(done).get('status') == 'ok' and rescore.read(done).get('argv') == argv:
                statuses[name] = 'ok'
                continue
            out_name = 'scoring.csv' if name == 'cluster' else 'metrics.csv'
            statuses[name] = spot.run_scorer(argv, folder, env, out_name=out_name)
            print(time.strftime('%H:%M:%S'), 'SCORED', args.sid, method, name, statuses[name], flush=True)
        out[method] = dict(variant=variant, statuses=statuses, resolution_file=str(resolution),
                           resolution=json.loads(resolution.read_text()))
    write_json(root / args.score_dir / args.sid / 'score.json',
               dict(sid=args.sid, cells=str(cells_dir), threads=args.threads, methods=out))
    print('SCORE', args.sid, json.dumps({m: v['statuses'] for m, v in out.items()}), flush=True)


SUBTYPE_ROOTS = ('tier1_subtype_resolution_cell_20261214', 'tier1_subtype_resolution_cell_gapfill_20261214')


def cmd_subtypes(args):
    """C1 / C2 of the route's scored cases (in spot and all cells), with the Fig. 3 sST-cell subtype rule (Leiden inside
    each Level1 on the case's own PCA embedding, protocol graph) at the resolution the Fig. 3 subtype pass selected for
    the slice. The resolution is read, not selected again: the 2026-12-14 pass chose it on cell-level REVISE, and every
    other method's C1 / C2 was scored at it, so they stay valid. Run with the thread variables pinned (the caller sets
    them, 8 as everywhere in the route)."""
    import sys
    sys.path.insert(0, str(Path(args.subtype_scripts)))
    import tier1_subtype_resolution as S                       # the pinned scripts of the Fig. 3 subtype pass
    from tier1_subtype_uniform import switch
    R = Path(args.subtype_scripts).resolve().parents[1]
    chosen = next((R / name / 'work' / args.sid / 'resolution.json' for name in SUBTYPE_ROOTS
                   if (R / name / 'work' / args.sid / 'resolution.json').is_file()), None)
    if chosen is None:
        raise SystemExit(f'{args.sid}: no Fig. 3 subtype resolution')
    resolution = json.loads(chosen.read_text())['resolution']
    out = {}
    for folder in sorted((Path(args.root) / args.score_dir / args.sid).iterdir()):
        receipt_path = folder / 'receipt.json'
        if not folder.is_dir() or not receipt_path.is_file():
            continue
        receipt = json.loads(receipt_path.read_text())
        if receipt.get('status') != 'ok' or receipt.get('metric_file_sha256') != sha256(folder / 'metrics.csv'):
            raise SystemExit(f'{folder}: core case not ok')
        case = S.Case.__new__(S.Case)
        case.sid, case.modality, case.method = args.sid, 'sST-cell', folder.name
        case.argv = receipt['argv']
        case.case, case.input_path = folder, switch(case.argv, '--adata')
        case.found, case.reason, case.ready = (folder, case.argv, case.input_path), None, False
        case.seed = int(switch(case.argv, '--seed', 0))
        dest = folder / 'subtype'
        dest.mkdir(exist_ok=True)
        start = time.monotonic()
        if resolution is None:
            rows, fine = {m: S.metrics.na('no resolution selected on REVISE') for m in S.METRIC_NAMES}, None
            split = 0
        else:
            case.load()
            rows, fine, split = case.score(float(resolution), detail=dest)
        table = pd.DataFrame([{'sample_id': args.sid, 'modality': 'sST-cell', 'method': folder.name, 'metric': m,
                               'value': r.value, 'n_units': r.n_units, 'status': r.status, 'note': r.note}
                              for m, r in rows.items()])
        table.to_csv(dest / 'metrics.csv', index=False)
        if fine is not None:
            pd.DataFrame({'unit_id': case.unit_ids, 'subtype': fine}).to_csv(dest / 'subtypes.csv', index=False)
        write_json(dest / 'receipt.json', dict(
            status='ok', resolution=resolution, resolution_file=str(chosen), resolution_sha256=sha256(chosen),
            split_level1=split, core_metrics_sha256=sha256(folder / 'metrics.csv'),
            metrics_sha256=sha256(dest / 'metrics.csv'), script_sha256=sha256(Path(S.__file__)),
            metrics_module_sha256=sha256(Path(S.metrics.__file__)), elapsed_seconds=round(time.monotonic() - start, 1),
            host=__import__('os').uname().nodename, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())))
        out[folder.name] = {m: (r.status, None if r.status != 'ok' else round(float(r.value), 4)) for m, r in rows.items()}
    print('SUBTYPES', args.sid, resolution, json.dumps(out), flush=True)


SCORER_THREAD_VARS = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')
FIG3_SST = ('Raw', 'TESLA', 'iStar', 'Spotiphy', 'REVISE')
SUBTYPE_METRICS = ('C1_region_subtypes', 'C2_nhood_enrichment')


def scored_rows(folder, sid, method):
    """Long rows of one scored case: core, with C4 from the c4 pass, A1 / B3-B5 from the Raw-cell resolution
    overlay and C1 / C2 from the subtype pass (the Fig. 3 sources: core, c4, cluster, subtype)."""
    folder = Path(folder)
    parts = []
    for source, path in (('core', folder / 'metrics.csv'), ('c4', folder / 'c4' / 'metrics.csv'),
                         ('cluster', folder / 'cluster' / 'scoring.csv'),
                         ('subtype', folder / 'subtype' / 'metrics.csv')):
        if path.is_file():
            parts.append(pd.read_csv(path, keep_default_na=False).assign(source=source))
    if not parts:
        return pd.DataFrame()
    rows = pd.concat(parts, ignore_index=True)
    rows = rows[rows['status'].astype(str) != 'deferred'] if 'status' in rows else rows
    rank = rows['source'].map({'subtype': 0, 'cluster': 0, 'c4': 1, 'core': 2})
    rows = rows.assign(_rank=rank).sort_values('_rank').drop_duplicates('metric').drop(columns='_rank')
    return rows.assign(modality='sST', sample_id=sid, method=method, level='cell')


def cmd_compare(args):
    """Fig. 3 sST layer scores of the nucleus route next to the Fig. 3 methods, on the slices the route has.
    Normalisation is the Fig. 3 one over all sST rows (the Fig. 3 rows plus the new ones); C1 / C2 are left out for
    every method (the route has no subtype pass yet)."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import tier1_fig3 as F
    long = pd.read_csv(args.fig3_long, keep_default_na=False)
    long = long[(long['modality'] == 'sST') & long['method'].isin(FIG3_SST)]
    new = []
    for case in sorted(Path(args.scores).glob('*/*')):
        if case.is_dir():
            new.append(scored_rows(case, case.parent.name, case.name))
    new = pd.concat([n for n in new if len(n)], ignore_index=True)
    columns = ['modality', 'sample_id', 'method', 'metric', 'status', 'value', 'n_units', 'note', 'level', 'source']
    both = pd.concat([long, new.reindex(columns=columns)], ignore_index=True)
    both = both[~both['metric'].isin(SUBTYPE_METRICS)]
    wide = both.pivot_table(index=['modality', 'sample_id', 'method'], columns='metric', values='value', aggfunc='first')
    status = both.pivot_table(index=['modality', 'sample_id', 'method'], columns='metric', values='status', aggfunc='first')
    table = pd.DataFrame(index=wide.index)
    for metric in F.METRICS:
        table[metric] = pd.to_numeric(wide[metric], errors='coerce') if metric in wide else np.nan
        table[f'{metric}_status'] = status[metric] if metric in status else 'missing'
    norm = F.normalize(table.reset_index())
    metrics = [m for m in F.METRICS if m not in SUBTYPE_METRICS]
    layers = {layer: [m for m, _ in items if m not in SUBTYPE_METRICS] for layer, items in F.LAYERS.items()}
    for layer, cols in layers.items():                 # per slice (for the by-slice table only)
        norm[layer] = norm[cols].mean(axis=1)
    norm['Overall'] = norm[list(layers)].mean(axis=1, skipna=False)
    pilot = sorted(new['sample_id'].unique())
    part = norm[norm['sample_id'].isin(pilot)]
    order = list(FIG3_SST) + sorted(set(new['method']))
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    raw_values = table.reset_index()
    raw_values[raw_values['sample_id'].isin(pilot)].to_csv(out / 'pilot_values.csv', index=False)
    part.to_csv(out / 'pilot_normalized.csv', index=False)
    # mean over the slices every listed method has (shared slices), then per method over its own slices
    have = part.groupby('method')['sample_id'].apply(set)
    shared = sorted(set.intersection(*[have[m] for m in order if m in have]))
    summary = []
    for scope, rows in (('shared', part[part['sample_id'].isin(shared)]), ('own', part)):
        # as Fig. 3: metric means over the slices, layer = mean of its metric means, Overall = mean of the layers
        means = rows.groupby('method')[metrics].mean().reindex(order)
        for layer, cols in layers.items():
            means[layer] = means[cols].mean(axis=1)
        means['Overall'] = means[list(layers)].mean(axis=1, skipna=False)
        means.insert(0, 'slices', rows.groupby('method')['sample_id'].nunique().reindex(order))
        summary.append(means.rename_axis('method').reset_index().assign(scope=scope))
    summary = pd.concat(summary, ignore_index=True)
    summary.to_csv(out / 'pilot_summary.csv', index=False)
    per_slice = part.pivot_table(index='sample_id', columns='method', values=list(layers) + ['Overall'])
    per_slice.to_csv(out / 'pilot_layers_by_slice.csv')
    write_json(out / 'compare.json', dict(fig3_long=str(args.fig3_long), scores=str(args.scores), pilot=pilot,
                                          shared=shared, left_out=list(SUBTYPE_METRICS)))
    with pd.option_context('display.width', 200, 'display.max_columns', 30, 'display.precision', 3):
        print(summary[['scope', 'method', 'slices', 'Cellular', 'Spatial', 'Utility', 'Overall']].to_string(index=False))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('stage')
    p.add_argument('--sid', required=True)
    p.add_argument('--root', required=True)
    p.add_argument('--spotiphy-record', required=True)
    p.add_argument('--reconstruction', required=True, help='Tier 1 reconstruction.json of the slice')
    p.add_argument('--target-mpp', type=float, default=0.5)
    p.add_argument('--margin-um', type=float, default=50.0, help='bounds = spot extent +- this (half the pitch)')
    p.add_argument('--crop-extra-um', type=float, default=50.0)
    p.add_argument('--native-mpp-max', type=float, default=1.0)
    p.set_defaults(func=cmd_stage)
    p = sub.add_parser('cells')
    p.add_argument('--sid', required=True)
    p.add_argument('--root', required=True)
    p.add_argument('--run', required=True, help='engine output folder with SVC.h5ad (+ SVC_out_of_spot.h5ad)')
    p.add_argument('--out', required=True)
    p.set_defaults(func=cmd_cells)
    p = sub.add_parser('score', help='Fig. 3 cell-level scoring (core + C4 + A1 overlay at the Raw-cell resolution)')
    p.add_argument('--sid', required=True)
    p.add_argument('--root', required=True)
    p.add_argument('--cells', required=True, help='folder written by `cells`')
    p.add_argument('--method', default='REVISE-nuclei')
    p.add_argument('--label-col', default='revise_Level1')
    p.add_argument('--a1-root', default=None, help=f'default <R>/{A1_ROOT_NAME}')
    p.add_argument('--c4-threads', type=int, default=8)
    p.add_argument('--threads', type=int, default=8, help='BLAS / OpenMP / numba threads of every scorer step (A1 root: 8)')
    p.add_argument('--score-dir', default='score', help='folder under --root for the scores')
    p.set_defaults(func=cmd_score)
    p = sub.add_parser('subtypes', help='C1 / C2 of the scored cases at the Fig. 3 subtype resolution of the slice')
    p.add_argument('--sid', required=True)
    p.add_argument('--root', required=True)
    p.add_argument('--score-dir', default='score')
    p.add_argument('--subtype-scripts', required=True,
                   help='<R>/tier1_subtype_resolution_cell_20261214/scripts_v1 (pinned scripts of the Fig. 3 pass)')
    p.set_defaults(func=cmd_subtypes)
    p = sub.add_parser('compare', help='local: Fig. 3 sST layer scores of the route next to the Fig. 3 methods')
    p.add_argument('--fig3-long', required=True, help='fig3_long_bcd.csv')
    p.add_argument('--scores', required=True, help='<score root>/<sid>/<method>/ (metrics.csv, c4/, cluster/)')
    p.add_argument('--out', required=True)
    p.set_defaults(func=cmd_compare)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == '__main__':
    main()
