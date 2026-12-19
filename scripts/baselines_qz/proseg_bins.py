#!/usr/bin/env python3
"""Proseg on binned hST data (Visium HD 8 um bins, Slide-seq beads, Stereo-seq bins): bin-input adaptation.

Proseg segments cells from transcript positions and normally starts from nucleus masks. These slices have neither
transcript coordinates nor a usable H&E, so this adaptation
  * expands every bin's counts into pseudo-transcripts placed uniformly at random inside the bin (seeded),
  * initialises every bin as its own cell (`--use-cell-initialization`), after which Proseg re-segments on 1 um voxels,
  * labels each output cell with the majority Raw Level1 of the bins its transcripts came from (the same delivered Raw
    labels every other method of the slice is scored against; no REVISE output is used).
Bins are first filtered with the tier-1 hST rule (min_counts 20) so the input bins equal REVISE's.
The result is labelled 'Proseg (bin-input)'; it is not the native 2 um / H&E-nucleus Proseg run.
"""
import argparse, gzip, json, os, subprocess, sys, time, traceback
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')
p = argparse.ArgumentParser()
p.add_argument('--sample', required=True)
p.add_argument('--st', required=True, help='spatial input h5ad (bins x genes counts, obsm["spatial"])')
p.add_argument('--raw', required=True, help='delivered raw.h5ad of the slice (Level1 labels of the bins)')
p.add_argument('--out', required=True)
p.add_argument('--proseg', required=True, help='proseg binary')
p.add_argument('--microns-per-coordinate', type=float, required=True)
p.add_argument('--bin-um', type=float, default=0.0, help='bin side in microns (0: median nearest-neighbour spacing)')
p.add_argument('--tier1-min-counts', type=int, default=20)
p.add_argument('--threads', type=int, default=16)
p.add_argument('--seed', type=int, default=42)
p.add_argument('--crop', type=int, default=0, help='test only: keep the N bins nearest the slice centre')
p.add_argument('--samples', type=int, default=0, help='test only: override proseg burn-in/sample counts')
p.add_argument('--reuse-native', action='store_true',
               help='native/ already holds a finished Proseg run of this input: only redo labels and packaging')
a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
native = out / 'native'; native.mkdir(exist_ok=True)
record = dict(method='proseg_bin_input', sample=a.sample, st=a.st, raw=a.raw, config=vars(a),
              started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))


def finish(status, **extra):
    record.update(status=status, finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), **extra)
    (out / 'run_record.json').write_text(json.dumps(record, indent=2, default=str))


try:
    import anndata as ad, numpy as np, pandas as pd
    from scipy import io, sparse
    from scipy.spatial import cKDTree
    t0 = time.time()
    st = ad.read_h5ad(a.st)
    st.var_names_make_unique()
    X = st.X.tocsr() if sparse.issparse(st.X) else sparse.csr_matrix(st.X)
    counts = np.asarray(X.sum(axis=1)).ravel()
    keep = counts >= a.tier1_min_counts
    st, X = st[keep], X[keep]
    xy = np.asarray(st.obsm['spatial'], dtype=float)[:, :2] * a.microns_per_coordinate
    if a.crop:
        centre = np.median(xy, axis=0)
        order = np.argsort(((xy - centre) ** 2).sum(axis=1))[:a.crop]
        order.sort()
        st, X, xy = st[order], X[order], xy[order]
    bin_um = a.bin_um or float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
    record.update(n_bins=int(st.n_obs), n_genes=int(st.n_vars), bin_um=bin_um)
    print(f'bins {st.n_obs}, genes {st.n_vars}, bin {bin_um:.2f} um', flush=True)

    # labels of the bins, from the delivered Raw
    raw = ad.read_h5ad(a.raw, backed='r')
    field = next((c for c in ('revise_Level1', 'Level1', 'cell_type') if c in raw.obs), None)
    bin_label = (raw.obs[field].astype(str).reindex(st.obs_names.astype(str)) if field else
                 pd.Series(np.nan, index=st.obs_names))
    raw.file.close()
    record['raw_label_field'] = field
    record['bins_with_raw_label'] = int(bin_label.notna().sum())

    # pseudo-transcripts
    rng = np.random.default_rng(a.seed)
    coo = X.tocoo()
    reps = coo.data.astype(np.int64)
    rows = np.repeat(coo.row, reps)
    genes = np.repeat(coo.col, reps)
    n_tx = len(rows)
    record['n_transcripts'] = int(n_tx)
    print(f'pseudo-transcripts {n_tx}', flush=True)
    csv = out / 'input' / 'transcripts.csv.gz'
    reuse = a.reuse_native and all((native / f).is_file() for f in (
        'cell_metadata.parquet', 'gene_metadata.parquet', 'counts.mtx.gz', 'transcript_metadata.parquet'))
    record['reused_native'] = bool(reuse)
    csv.parent.mkdir(exist_ok=True)
    gene_names = np.asarray(st.var_names.astype(str))
    chunk = 5_000_000
    if not reuse:
        tx_xy = xy[rows] + rng.uniform(-bin_um / 2, bin_um / 2, size=(n_tx, 2))
    with (open(os.devnull, 'w') if reuse else gzip.open(csv, 'wt', compresslevel=1)) as handle:
        if reuse:
            chunk = n_tx + 1      # nothing to write
        for start in (range(0, n_tx, chunk) if not reuse else ()):
            if start == 0:
                handle.write('transcript_id,gene,x,y,z,cell_id\n')
            s = slice(start, min(n_tx, start + chunk))
            frame = pd.DataFrame({'transcript_id': np.arange(s.start, s.stop), 'gene': gene_names[genes[s]],
                                  'x': np.round(tx_xy[s, 0], 3), 'y': np.round(tx_xy[s, 1], 3), 'z': 0.0,
                                  'cell_id': rows[s]})
            frame.to_csv(handle, header=False, index=False)
    record['input_seconds'] = round(time.time() - t0, 1)

    command = [a.proseg, str(csv), '--gene-column', 'gene', '--transcript-id-column', 'transcript_id',
               '--x-column', 'x', '--y-column', 'y', '--z-column', 'z', '--cell-id-column', 'cell_id',
               '--cell-id-unassigned', '-1', '--use-cell-initialization', '--ignore-z-coord',
               '--nthreads', str(a.threads), '--output-path', str(native),
               '--output-spatialdata', 'proseg-output.zarr', '--exclude-spatialdata-transcripts', '--overwrite',
               '--output-counts', 'counts.mtx.gz', '--output-cell-metadata', 'cell_metadata.parquet',
               '--output-gene-metadata', 'gene_metadata.parquet',
               '--output-transcript-metadata', 'transcript_metadata.parquet']
    if a.samples:
        command += ['--burnin-samples', str(a.samples), '--samples', str(a.samples),
                    '--recorded-samples', str(max(1, a.samples // 2)), '--hillclimb', str(max(1, a.samples // 4))]
    record['command'] = command
    if reuse:
        previous = json.loads((out / 'run_record.json').read_text()) if (out / 'run_record.json').is_file() else {}
        record['proseg_seconds'] = previous.get('proseg_seconds')
        print('reusing the finished native Proseg output', flush=True)
    else:
        print(' '.join(command), flush=True)
        t = time.time()
        with open(out / 'proseg.log', 'w') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        record['proseg_seconds'] = round(time.time() - t, 1)

    cells = pd.read_parquet(native / 'cell_metadata.parquet')
    gmeta = pd.read_parquet(native / 'gene_metadata.parquet')
    with gzip.open(native / 'counts.mtx.gz', 'rb') as handle:
        matrix = io.mmread(handle).tocsr()
    assert matrix.shape == (len(cells), len(gmeta)), (matrix.shape, len(cells), len(gmeta))
    cell_ids = cells['cell'].astype(str).to_numpy()
    # majority Raw label of each cell's transcripts
    tmeta = pd.read_parquet(native / 'transcript_metadata.parquet')
    record['transcript_metadata_columns'] = list(tmeta.columns)
    tid_col = 'transcript_id' if 'transcript_id' in tmeta else tmeta.columns[0]
    assign_col = next(c for c in ('assignment', 'cell', 'cell_id') if c in tmeta.columns)
    assigned = tmeta[[tid_col, assign_col]].copy()
    assigned = assigned[assigned[assign_col].notna()]
    # Proseg writes the assignment as float64 (51.0); compare as integer ids, like cells['cell'] (uint32)
    assigned[assign_col] = assigned[assign_col].astype(np.int64).astype(str)
    assigned = assigned[assigned[assign_col].isin(set(cell_ids))]
    src_bin = rows[assigned[tid_col].astype(np.int64).to_numpy()]
    assigned['label'] = bin_label.to_numpy()[src_bin]
    votes = assigned.dropna(subset=['label']).groupby([assign_col, 'label']).size().rename('n').reset_index()
    votes = votes.sort_values(['n', 'label'], ascending=[False, True]).drop_duplicates(assign_col)
    total = assigned.groupby(assign_col).size()
    label = votes.set_index(assign_col)['label'].reindex(cell_ids)
    share = (votes.set_index(assign_col)['n'] / total.reindex(votes[assign_col]).to_numpy()).reindex(cell_ids)
    cells.index = pd.Index(cell_ids)
    cells['Level1'] = pd.Categorical(label.to_numpy())          # NaN where no source bin had a label
    cells['Level1_majority_share'] = share.to_numpy()
    gmeta.index = pd.Index(gmeta['gene'].astype(str).to_numpy())
    xcol, ycol = ('centroid_x', 'centroid_y') if 'centroid_x' in cells else ('x', 'y')
    result = ad.AnnData(X=matrix.astype(np.float32), obs=cells.drop(columns=['cell']),
                        var=gmeta.drop(columns=['gene']) if 'gene' in gmeta else gmeta,
                        obsm={'spatial': cells[[xcol, ycol]].to_numpy(float)})
    result.var_names_make_unique()
    result.uns['baseline_reconstruction'] = dict(
        method='Proseg (bin-input)', expression_scale='native_integer_counts', output_unit='proseg_segmented_cell',
        coordinate_unit='micron', bin_um=bin_um, initialisation='one initial cell per input bin',
        labels='majority Raw Level1 of the source bins of each cell', seed=a.seed, config_json=json.dumps(vars(a)))
    path = out / 'reconstructed.h5ad'
    result.write_h5ad(path, compression='gzip')
    for name in ('proseg-output.zarr',):
        f = native / name
        if f.exists():
            import shutil
            shutil.rmtree(f) if f.is_dir() else f.unlink()
    if not (pd.notna(label).sum() > 0):
        raise RuntimeError('no output cell received a Raw label')
    finish('ok', labels_version=2, n_cells=int(result.n_obs), cells_with_label=int(pd.notna(label).sum()),
           median_label_share=float(np.nanmedian(share)), output=str(path))
    print('PROSEG OK', result.shape, flush=True)
except BaseException as exc:
    traceback.print_exc()
    finish('failed', error=repr(exc)[:2000], traceback=traceback.format_exc()[-4000:])
    sys.exit(1)
