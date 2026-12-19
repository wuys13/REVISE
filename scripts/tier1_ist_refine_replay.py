"""Replay the iST mapping step on captured carriers (runs on QZ).

The sc-SVC cluster route ends with one call, ``assemble_ist(spatial carrier, expression carrier)``.
Everything this study varies happens inside that call, so the two carriers are captured once per
slice and every mapping variant is then computed from them in one process.

  capture  one engine run per slice and kind (full, holdout) up to the assembly call; the carriers,
           the donor posterior over spatial clusters and the subtype posterior of the spatial
           cells are written and the run stops there
  replay   mapping variants on captured carriers: panel-gene output, held-out genes, scores

The engine run of ``capture`` uses the delivered configuration with one change,
``local_refinement.unrefined_types: single_cluster``, so that types the delivered run skipped have
carriers too; the clusters of every other type are unaffected.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tier1_ist_refine_pilot as P                                                    # noqa: E402

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
ROOT = R / 'tier1_ist_refine_v2_20261216'
PILOT = R / 'tier1_ist_refine_fix_20261215'            # read only: engine snapshot and held-out inputs of the first pilot
KINDS = ('full', 'holdout')

# Imported by the interpreter of the reconstruction subprocess (a sitecustomize module on PYTHONPATH).
HOOK = r'''
import os
_target = os.environ.get("REVISE_CAPTURE_DIR")
if _target:
    def _install():
        import json, time
        from pathlib import Path
        import numpy as np
        import pandas as pd
        import anndata as ad
        from scipy import sparse
        import revise.application.ist_assembly as assembly
        import revise.backend.runners.sc_svc_application as runner
        target = Path(_target)
        posterior = {}

        def table(frame):
            return dict(rows=np.asarray(frame.index, dtype=str), columns=np.asarray(frame.columns, dtype=str),
                        values=np.asarray(frame.to_numpy(), dtype=np.float32))

        def keep(name, spatial, expression):
            record = {}
            donors = expression.obsm.get("SVC_cluster")
            if isinstance(donors, pd.DataFrame):
                record["donor_cluster"] = table(donors)
            for key, value in spatial.obsm.items():
                if isinstance(value, pd.DataFrame) and key != "SVC_cluster":
                    record["cell_" + str(key)] = table(value)
            posterior[str(name)] = record

        refine = runner.ScSVC.local_refinement
        single = runner.ScSVC.single_cluster

        def local_refinement(self, select_ct, *args, **kwargs):
            spatial, expression = refine(self, select_ct, *args, **kwargs)
            keep(select_ct, spatial, expression)
            return spatial, expression

        def single_cluster(self, select_ct, *args, **kwargs):
            spatial, expression = single(self, select_ct, *args, **kwargs)
            keep(select_ct, spatial, expression)
            return spatial, expression

        runner.ScSVC.local_refinement = local_refinement
        runner.ScSVC.single_cluster = single_cluster

        def carrier(adata):
            obs = pd.DataFrame({column: adata.obs[column].astype(str).to_numpy() for column in adata.obs.columns
                                if adata.obs[column].dtype.kind not in "fiu"}, index=adata.obs_names.astype(str))
            for column in adata.obs.columns:
                if adata.obs[column].dtype.kind in "fiu":
                    obs[column] = adata.obs[column].to_numpy()
            out = ad.AnnData(X=sparse.csr_matrix(adata.X), obs=obs, var=pd.DataFrame(index=adata.var_names.astype(str)))
            if "spatial" in adata.obsm:
                out.obsm["spatial"] = np.asarray(adata.obsm["spatial"], dtype=np.float64)
            return out

        def assemble_ist(spatial, expression, **kwargs):
            target.mkdir(parents=True, exist_ok=True)
            carrier(spatial).write_h5ad(target / "spatial.h5ad")
            carrier(expression).write_h5ad(target / "expression.h5ad")
            flat = {}
            for name, record in posterior.items():
                for part, item in record.items():
                    for field, value in item.items():
                        flat[json.dumps([name, part, field])] = value
            np.savez_compressed(target / "posterior.npz", **flat)
            soft = expression.uns.get("revise_soft_candidates")
            record = dict(arguments={k: v for k, v in kwargs.items()}, types=list(posterior),
                          spatial=list(spatial.shape), expression=list(expression.shape),
                          soft_candidates=None if soft is None else {str(k): list(map(str, v)) for k, v in soft.items()},
                          utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
            (target / "captured.json").write_text(json.dumps(record, indent=1, default=str))
            print("carriers captured in", target, flush=True)
            os._exit(0)

        assembly.assemble_ist = assemble_ist

    import sys
    if any("reconstruct" in str(argument) for argument in getattr(sys, "orig_argv", [])):
        _install()
'''


def capture(args) -> None:
    import yaml
    sid, kind = args.sample_id, args.kind
    folder = args.root / 'carriers' / kind / sid
    if (folder / 'captured.json').is_file() and not args.force:
        print(sid, kind, 'already captured', flush=True)
        return
    source = P.production(sid, args.a1_root, tuple(args.production_root))
    document = yaml.safe_load(Path(source['config']).read_text())
    input_root = (Path(source['config']).parent / document['input_root']).resolve()
    if kind == 'holdout':
        input_root = args.pilot / 'holdout_inputs' / sid
        if not (input_root / 'held_genes.json').is_file():
            raise SystemExit(f'{sid}: no held-out input under {input_root}')
    document['input_root'] = str(input_root)
    document['output_root'] = str(folder / 'output')
    document.setdefault('local_refinement', {})['unrefined_types'] = 'single_cluster'
    folder.mkdir(parents=True, exist_ok=True)
    config = folder / 'batch.yaml'
    config.write_text(json.dumps(document, indent=2))
    hook = args.root / 'capture_hook'
    hook.mkdir(parents=True, exist_ok=True)
    if not (hook / 'sitecustomize.py').is_file() or (hook / 'sitecustomize.py').read_text() != HOOK:
        (hook / 'sitecustomize.py').write_text(HOOK)
    code = args.pilot / 'code'
    env = dict(os.environ, PYTHONPATH=os.pathsep.join((str(code), str(hook))), NUMPY_MADVISE_HUGEPAGE='0',
               MPLBACKEND='agg', REVISE_CAPTURE_DIR=str(folder))
    started = time.time()
    with (folder / 'log.txt').open('w') as log:
        process = subprocess.Popen([sys.executable, '-m', 'revise.batch.cli', '--config', str(config)],
                                   stdout=log, stderr=subprocess.STDOUT, cwd=code, env=env)
        _, status, usage = os.wait4(process.pid, 0)
    done = (folder / 'captured.json').is_file()
    record = dict(sample_id=sid, kind=kind, status='ok' if done else 'failed', seconds=round(time.time() - started),
                  exit=os.waitstatus_to_exitcode(status), peak_rss_kib=usage.ru_maxrss, source=source, code=str(code),
                  config=str(config), config_sha256=P.sha256(config), interpreter=sys.executable,
                  host=os.uname().nodename, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    if kind == 'holdout':
        record['held'] = P.read(input_root / 'held_genes.json')['held']
    P.write(folder / 'status.json', record)
    print(sid, kind, record['status'], f'{record["seconds"]} s', flush=True)


def capture_all(args) -> None:
    """Capture several slices and kinds, a few at a time."""
    pending = [(sid, kind) for sid in args.sample_id for kind in args.kind]
    running: dict[tuple[str, str], subprocess.Popen] = {}
    base = [sys.executable, str(Path(__file__).resolve()), 'capture', '--root', str(args.root), '--pilot', str(args.pilot),
            '--a1-root', str(args.a1_root), '--production-root', *map(str, args.production_root)]
    failed = 0
    while pending or running:
        while pending and len(running) < args.workers:
            sid, kind = pending.pop(0)
            running[(sid, kind)] = subprocess.Popen([*base, '--sample-id', sid, '--kind', kind] + (['--force'] if args.force else []))
        for key, process in list(running.items()):
            if process.poll() is not None:
                failed += process.returncode != 0
                del running[key]
        time.sleep(5)
    print('capture finished,', failed, 'driver failures', flush=True)


# ---------------------------------------------------------------- replay
def load_module(path, name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def var_names(path) -> list[str]:
    import anndata as ad
    backed = ad.read_h5ad(path, backed='r')
    names = list(map(str, backed.var_names))
    backed.file.close()
    return names


class Slice:
    """Carriers of one slice and kind, and what the scorer needs for it."""

    def __init__(self, args, sid: str, kind: str):
        import anndata as ad
        import numpy as np
        self.sid, self.kind = sid, kind
        folder = args.root / 'carriers' / kind / sid
        self.status = P.read(folder / 'status.json')
        captured = P.read(folder / 'captured.json')
        self.broad = captured['arguments']['broad_column']
        spatial = ad.read_h5ad(folder / 'spatial.h5ad')
        expression = ad.read_h5ad(folder / 'expression.h5ad')
        lookup = {g: i for i, g in enumerate(expression.var_names)}
        keep = [i for i, g in enumerate(spatial.var_names) if g in lookup]
        self.genes = [str(spatial.var_names[i]) for i in keep]
        self.cells = np.asarray(spatial.obs_names, dtype=str)
        self.counts = spatial.X[:, keep].tocsr().astype(np.float32)
        self.coordinates = np.asarray(spatial.obsm['spatial'], dtype=np.float64)[:, :2]
        self.types = spatial.obs[self.broad].astype(str).to_numpy()
        self.clusters = spatial.obs['SVC_cluster'].astype(str).to_numpy()
        self.spatial_obs = spatial.obs
        self.donor_types = expression.obs[self.broad].astype(str).to_numpy()
        self.donor_clusters = expression.obs['SVC_cluster'].astype(str).to_numpy()
        self.donor_obs = expression.obs
        self.donor_ids = np.asarray(expression.obs_names, dtype=str)
        self.expression = expression.X.tocsc()
        self.lookup = lookup
        self.donor_panel = expression.X[:, [lookup[g] for g in self.genes]].tocsr().astype(np.float32)
        self.set_output_genes(self.genes)
        self.donor_total = np.asarray(expression.X.sum(axis=1), dtype=np.float64).ravel()
        self.held = [g for g in self.status.get('held', []) if g in lookup]
        self.donor_held = expression.X[:, [lookup[g] for g in self.held]].toarray().astype(np.float32) if self.held else None
        self.reference_genes = list(map(str, expression.var_names))
        self.posterior = np.load(folder / 'posterior.npz', allow_pickle=False)
        from scipy.spatial import cKDTree
        k = min(7, len(self.cells))
        self.spacing = float(np.median(cKDTree(self.coordinates).query(self.coordinates, k=k)[0][:, -1]))
        self._graphs: dict = {}

    def set_output_genes(self, genes) -> None:
        """Genes whose reconstruction is returned: the matching genes by default, the scorer's genes when scoring."""
        import numpy as np
        self.output_genes = [str(g) for g in genes]
        self.donor_output = self.expression[:, [self.lookup[g] for g in self.output_genes]].tocsr().astype(np.float32)

    def set_measured(self, source: str, exclude=()) -> None:
        """Measured counts of the carrier cells for every gene of the platform that the reference has."""
        import anndata as ad
        import numpy as np
        from scipy import sparse
        raw = ad.read_h5ad(source)
        position = {c: i for i, c in enumerate(raw.obs_names.astype(str))}
        missing = [c for c in self.cells if c not in position]
        if missing:
            raise SystemExit(f'{self.sid}: {len(missing)} carrier cells are not in {source}')
        excluded = set(exclude)
        names = list(map(str, raw.var_names))
        columns = [i for i, g in enumerate(names) if g in self.lookup and g not in excluded]
        self.measured_genes = [names[i] for i in columns]
        matrix = raw.X if sparse.issparse(raw.X) else sparse.csr_matrix(raw.X)
        self.measured = matrix.tocsr()[np.array([position[c] for c in self.cells])][:, columns].tocsr().astype(np.float32)
        self.donor_measured = self.expression[:, [self.lookup[g] for g in self.measured_genes]].tocsr().astype(np.float32)
        index = {g: i for i, g in enumerate(self.measured_genes)}
        absent = [g for g in self.genes if g not in index]
        if absent:
            raise SystemExit(f'{self.sid}: {len(absent)} matching genes are not in {source}')
        self.cost_measured = np.array([index[g] for g in self.genes])
        self.measured_difference = float(abs(self.measured[:, self.cost_measured] - self.counts).max())

    def graph(self, rows, k: int, radius_factor: float | None):
        key = (rows[0], len(rows), k, radius_factor)
        if key not in self._graphs:
            radius = None if radius_factor is None else radius_factor * self.spacing
            self._graphs[key] = SOFT.type_neighbours(self.coordinates[rows], k, radius)
        return self._graphs[key]

    def donor_cluster_table(self, name: str):
        """(donor ids, cluster names, posterior) of one type from the captured TACCO result."""
        import numpy as np
        part = {field: self.posterior[json.dumps([name, 'donor_cluster', field])] for field in ('rows', 'columns', 'values')
                if json.dumps([name, 'donor_cluster', field]) in self.posterior.files}
        if len(part) != 3:
            return None
        return np.asarray(part['rows'], dtype=str), np.asarray(part['columns'], dtype=str), part['values']


SOFT = POST = None
DEFAULT = dict(pool='type', depth='query', temperature='auto', smoothing=None, gene_scaling=False, cluster_prior=0.0,
               delivered=None, shrink=None, special=None, efficiency='type', measured='carrier', check=None)


def variant_settings(spec: dict) -> dict:
    unknown = set(spec) - set(DEFAULT) - {'name'}
    if unknown:
        raise SystemExit(f'variant {spec.get("name")}: unknown settings {sorted(unknown)}')
    return {**DEFAULT, **spec}


def delivered(args, data: Slice, variant: str, root: Path | None = None) -> dict:
    """A reconstruction of a pilot (default: the first) in the layout of `map_variant`; cells it did not deliver
    are marked."""
    import anndata as ad
    import numpy as np
    status = P.read((root or args.pilot) / 'pilot' / variant / data.kind / data.sid / 'status.json')
    backed = ad.read_h5ad(Path(status['output']) / 'SVC.h5ad', backed='r')
    names = list(map(str, backed.var_names))
    lookup = {g: i for i, g in enumerate(names)}
    wanted = data.output_genes + data.held
    columns = np.array([lookup[g] for g in wanted])
    order = np.argsort(columns)
    position = {c: i for i, c in enumerate(data.cells)}
    target = np.array([position.get(c, -1) for c in backed.obs_names.astype(str)])
    n = len(data.cells)
    values = np.zeros((n, len(wanted)), dtype=np.float32)
    total = np.zeros(n, dtype=np.float64)
    present = np.zeros(n, dtype=bool)
    for start in range(0, backed.n_obs, 20_000):
        block = backed.X[start:start + 20_000]
        block = block.toarray() if hasattr(block, 'toarray') else np.asarray(block)
        rows = target[start:start + 20_000]
        keep = rows >= 0
        values[rows[keep]] = block[keep][:, columns[order]][:, np.argsort(order)]
        total[rows[keep]] = block[keep].sum(axis=1)
        present[rows[keep]] = True
    labels = np.full(n, '', dtype=object)
    if data.broad in backed.obs:
        keep = target >= 0
        labels[target[keep]] = backed.obs[data.broad].astype(str).to_numpy()[keep]
    backed.file.close()
    g = len(data.output_genes)
    return dict(panel=values[:, :g], held=values[:, g:] if data.held else None, total=total, present=present,
                effective=np.full(n, np.nan, dtype=np.float32), top=np.full(n, np.nan, dtype=np.float32),
                types={}, labels=labels, source=str(Path(status['output']) / 'SVC.h5ad'))


def neighbour_variant(data: Slice, spec: dict) -> dict:
    """No reference: the measured counts mixed with the mean of the same-type spatial neighbours."""
    import numpy as np
    index = {g: i for i, g in enumerate(data.measured_genes)}
    columns = np.array([index.get(g, -1) for g in data.output_genes])
    n = len(data.cells)
    panel = np.zeros((n, len(columns)), dtype=np.float32)
    total = np.zeros(n, dtype=np.float64)
    smoothing = spec['smoothing']
    for name in sorted(set(data.types)):
        rows = np.flatnonzero(data.types == name)
        graph = data.graph(rows, int(smoothing['k']), smoothing.get('radius', 3.0))
        values = SOFT.smooth(data.measured[rows].toarray(), graph, float(smoothing['weight']))
        total[rows] = values.sum(axis=1)
        block = np.zeros((len(rows), len(columns)), dtype=np.float32)
        block[:, columns >= 0] = values[:, columns[columns >= 0]]
        panel[rows] = block
    return dict(panel=panel, held=np.zeros((n, len(data.held)), dtype=np.float32) if data.held else None, total=total,
                effective=np.full(n, np.nan, dtype=np.float32), top=np.full(n, np.nan, dtype=np.float32), types={})


def engine_variant(data: Slice, spec: dict, seed: int) -> dict:
    """The engine's estimator (`revise.application.ist_posterior`) on the carriers.

    The reference axis is reduced to the matching genes, the other genes that are scored, the held-out genes and
    one column with the sum of all remaining genes; the estimator is linear in the reference, so these columns and
    the row total are the engine's values.  Held-out genes test the mapping alone: the holdout kind runs without
    the update by the cells' own counts.
    """
    import numpy as np
    from scipy import sparse
    cost = set(data.genes)
    extra = [g for g in data.output_genes if g not in cost]
    named = list(data.genes) + extra + list(data.held)
    block = data.expression[:, [data.lookup[g] for g in named]].tocsr().astype(np.float32)
    rest = np.maximum(data.donor_total - np.asarray(block.sum(axis=1), dtype=np.float64).ravel(), 0.0)
    full = sparse.hstack([block, sparse.csr_matrix(rest[:, None].astype(np.float32))]).tocsr()
    strength = None if data.kind == 'holdout' else spec['shrink']
    output, records, cells = POST.posterior_expression(
        data.counts, data.types, data.donor_panel, data.donor_types, full, np.arange(len(data.genes)),
        temperature=spec['temperature'], strength=strength, efficiency=spec['efficiency'], depth=spec['depth'], seed=seed)
    position = {g: i for i, g in enumerate(named)}
    first_held = len(data.genes) + len(extra)
    for record in records.values():
        record.pop('strengths', None)
    return dict(panel=output[:, [position[g] for g in data.output_genes]],
                held=output[:, first_held:first_held + len(data.held)] if data.held else None,
                total=output.sum(axis=1, dtype=np.float64), effective=cells['effective_donors'],
                top=np.full(len(data.cells), np.nan, dtype=np.float32), types=records)


def engine_check(args, data: Slice, mapped: dict, variant: str) -> dict:
    """The in-process estimator against the SVC.h5ad that the engine delivered for `variant` in this root."""
    import numpy as np
    run = delivered(args, data, variant, root=args.root)
    rows = np.flatnonzero(run['present'])
    # the carriers were captured in another engine run: the broad type of a cell must be the same in both
    same_type = float(np.mean(run['labels'][rows] == data.types[rows])) if len(rows) else float('nan')
    if data.kind == 'holdout':                 # the replay leaves the panel genes unrefined there: held-out genes only
        h1, h2 = mapped['held'][rows].astype(np.float64), run['held'][rows].astype(np.float64)
        return dict(cells=int(len(rows)), carrier_cells=int(len(data.cells)), same_type=same_type, held_genes=int(h1.shape[1]),
                    held_max_abs=float(np.abs(h1 - h2).max()),
                    held_max_rel=float((np.abs(h1 - h2) / np.maximum(np.abs(h2), 1e-6))[np.abs(h2) > 1e-3].max()),
                    source=run['source'])
    a, b = mapped['panel'][rows].astype(np.float64), run['panel'][rows].astype(np.float64)
    scale = np.maximum(np.abs(b), 1e-6)
    total_a, total_b = mapped['total'][rows], run['total'][rows]
    out = dict(cells=int(len(rows)), carrier_cells=int(len(data.cells)), same_type=same_type, genes=int(a.shape[1]),
               max_abs=float(np.abs(a - b).max()), max_rel=float((np.abs(a - b) / scale)[np.abs(b) > 1e-3].max()),
               total_max_rel=float((np.abs(total_a - total_b) / np.maximum(total_b, 1e-6)).max()),
               source=run['source'])
    return out


def map_variant(data: Slice, spec: dict, calibrations: dict) -> dict:
    """Outputs of one variant for every carrier cell: panel genes, held-out genes, total over all reference genes."""
    import numpy as np
    n, g = len(data.cells), len(data.output_genes)
    panel = np.zeros((n, g), dtype=np.float32)
    held = np.zeros((n, len(data.held)), dtype=np.float32) if data.held else None
    total = np.zeros(n, dtype=np.float64)
    train_total = np.zeros(n, dtype=np.float64)
    effective = np.zeros(n, dtype=np.float32)
    top = np.zeros(n, dtype=np.float32)
    types = {}
    parts: dict = {}
    for name in sorted(set(data.types)):
        rows = np.flatnonzero(data.types == name)
        donors = np.flatnonzero(data.donor_types == name)
        if not len(donors):
            raise SystemExit(f'{data.sid}: type {name} has no donors in the expression carrier')
        own = data.counts[rows].toarray()
        donor_panel = data.donor_panel[donors].toarray()
        query = own
        smoothing = spec['smoothing']
        if smoothing:
            graph = data.graph(rows, int(smoothing['k']), smoothing.get('radius', 3.0))
            query = SOFT.smooth(own, graph, float(smoothing['weight']))
        scaled = donor_panel * SOFT.gene_factors(own, donor_panel)[None, :] if spec['gene_scaling'] else donor_panel
        prior_table = prior_rows = None
        cluster_names = sorted(set(data.clusters[rows]))
        if spec['pool'] == 'cluster' or spec['cluster_prior'] > 0:
            code = {c: i for i, c in enumerate(cluster_names)}
            prior_rows = np.array([code[c] for c in data.clusters[rows]])
            prior_table = np.zeros((len(cluster_names), len(donors)), dtype=np.float32)
            if spec['pool'] == 'cluster':
                member = np.array([code.get(c, -1) for c in data.donor_clusters[donors]])
                for index in range(len(cluster_names)):
                    if (member == index).any():                      # a cluster without donors keeps the whole type
                        prior_table[index, member != index] = -np.inf
            else:
                table = data.donor_cluster_table(name)
                if table is not None:
                    ids, columns, values = table
                    position = {d: i for i, d in enumerate(ids)}
                    take = np.array([position.get(d, -1) for d in data.donor_ids[donors]])
                    column = {json.dumps([name, c], ensure_ascii=False, separators=(',', ':')): i for i, c in enumerate(columns)}
                    for index, cluster in enumerate(cluster_names):
                        if cluster in column and (take >= 0).all():
                            share = np.maximum(values[take, column[cluster]].astype(np.float64), 0)
                            share = share / share.sum() if share.sum() > 0 else np.full(len(donors), 1 / len(donors))
                            prior_table[index] = spec['cluster_prior'] * np.log(np.maximum(share, 1e-12))
        temperature = spec['temperature']
        record = dict(cells=int(len(rows)), donors=int(len(donors)))
        if temperature in ('auto', 'auto_error'):
            key = json.dumps([name, spec['pool'], spec['depth'], spec['smoothing'], spec['gene_scaling'], spec['cluster_prior']],
                             sort_keys=True)
            if key not in calibrations:
                calibrations[key] = SOFT.calibrate_temperature(own, query, scaled, depth=spec['depth'], seed=0,
                                                               prior_table=prior_table, prior_rows=prior_rows)
            calibration = calibrations[key]
            temperature = calibration['temperature'] if spec['temperature'] == 'auto' else calibration['error_temperature']
            record.update(calibrated=calibration['calibrated'], error_temperature=calibration['error_temperature'],
                          curve=calibration['curve'])
        projections = [data.donor_output[donors].toarray(), data.donor_total[donors][:, None].astype(np.float32)]
        if held is not None:
            projections.append(data.donor_held[donors])
        if spec['shrink'] is not None:
            # `carrier`: the genes the engine matched on (they passed its filters); `panel`: every measured gene.
            carrier = spec['measured'] == 'carrier'
            donor_measured = donor_panel if carrier else data.donor_measured[donors].toarray()
            projections.append(donor_measured)
        outputs, stats = SOFT.soft_map(query, scaled, projections, temperature=float(temperature), depth=spec['depth'],
                                       query_depth=np.asarray(own.sum(axis=1), dtype=np.float64),
                                       prior_table=prior_table, prior_rows=prior_rows)
        panel[rows], total[rows] = outputs[0], outputs[1][:, 0]
        train_total[rows] = outputs[0].sum(axis=1, dtype=np.float64)
        if held is not None:
            held[rows] = outputs[2]
        effective[rows], top[rows] = stats['effective_donors'], stats['top_weight']
        if spec['shrink'] is not None:
            measured = own if carrier else data.measured[rows].toarray()
            cost_index = np.arange(len(data.genes)) if carrier else data.cost_measured
            part = dict(rows=rows, measured=measured, mapped=outputs[-1].astype(np.float64), record=record,
                        genes=data.genes if carrier else data.measured_genes)
            if spec['shrink'] in ('auto', 'auto_type'):
                key = json.dumps([name, 'thinned', spec['pool'], spec['depth'], spec['smoothing'], spec['gene_scaling'],
                                  spec['cluster_prior'], float(temperature), spec['measured']], sort_keys=True)
                if key not in calibrations:
                    rng = np.random.default_rng(0)
                    halves = SOFT.thin(measured, rng)
                    calibrations[key] = None
                    if halves is not None:
                        first, second = halves
                        pick = np.sort(rng.choice(len(rows), 20000, replace=False)) if len(rows) > 20000 else np.arange(len(rows))
                        cost = first[:, cost_index]
                        query_first = SOFT.smooth(cost, graph, float(smoothing['weight'])) if smoothing else cost
                        donors_first = donor_panel * SOFT.gene_factors(cost, donor_panel)[None, :] if spec['gene_scaling'] else donor_panel
                        thinned, _ = SOFT.soft_map(query_first[pick], donors_first, [donor_measured],
                                                   temperature=float(temperature), depth=spec['depth'],
                                                   query_depth=np.asarray(cost[pick].sum(axis=1), dtype=np.float64),
                                                   prior_table=prior_table,
                                                   prior_rows=None if prior_rows is None else prior_rows[pick])
                        calibrations[key] = dict(first=first[pick], second=second[pick], weight=len(rows) / len(pick),
                                                 shares=SOFT.depth_shares(first[pick], thinned[0]))
                part['thinned'] = calibrations[key]
            parts[name] = part
        usage = stats['donor_usage'] / max(stats['donor_usage'].sum(), 1e-12)
        with np.errstate(divide='ignore', invalid='ignore'):
            used = float(np.exp(-(usage * np.log(usage, out=np.zeros_like(usage), where=usage > 0)).sum()))
        record.update(temperature=float(temperature), effective_donors_median=float(np.median(stats['effective_donors'])),
                      effective_donors_p10=float(np.percentile(stats['effective_donors'], 10)),
                      effective_donors_p90=float(np.percentile(stats['effective_donors'], 90)),
                      donors_used_effective=used, top_weight_median=float(np.median(stats['top_weight'])))
        types[name] = record
    if parts:
        shrink_parts(data, spec, parts, panel, total)
    return dict(panel=panel, held=held, total=total, train_total=train_total, effective=effective, top=top, types=types)


def shrink_parts(data: Slice, spec: dict, parts: dict, panel, total) -> None:
    """Update the mapped values of the measured genes with the cells' own counts, in place.

    `efficiency` says where the per-gene detection efficiency comes from: `global` (one value per gene for the
    slice), `type` (one per gene and type, which sets every type mean to the reference's) or `measured` (the prior
    uses the type's value and the output the global one, which keeps the measured type means).
    """
    import numpy as np
    mode = spec['efficiency']
    index = {g: i for i, g in enumerate(next(iter(parts.values()))['genes'])}
    columns = np.array([index.get(g, -1) for g in data.output_genes])

    def factors(own_sums: dict, share_sums: dict):
        overall = SOFT.efficiency(sum(own_sums.values()), sum(share_sums.values()))
        by_type = {name: SOFT.efficiency(own_sums[name], share_sums[name]) for name in own_sums}
        prior = {name: overall if mode == 'global' else by_type[name] for name in own_sums}
        output = {name: by_type[name] if mode == 'type' else overall for name in own_sums}
        return prior, output

    shares = {name: SOFT.depth_shares(part['measured'], part['mapped']) for name, part in parts.items()}
    prior, output = factors({name: part['measured'].sum(axis=0, dtype=np.float64) for name, part in parts.items()},
                            {name: shares[name].sum(axis=0) for name in parts})
    thinned = {name: part['thinned'] for name, part in parts.items() if part.get('thinned') is not None}
    if thinned:
        thinned_prior, _ = factors({name: t['first'].sum(axis=0, dtype=np.float64) * t['weight'] for name, t in thinned.items()},
                                   {name: t['shares'].sum(axis=0) * t['weight'] for name, t in thinned.items()})
    for name, part in parts.items():
        record, measured, mapped = part['record'], part['measured'], part['mapped']
        strength = spec['shrink']
        if strength in ('auto', 'auto_type'):
            if name not in thinned:
                strength = float('inf')
                record.update(strength_calibrated=False)
            else:
                t = thinned[name]
                calibration = SOFT.calibrate_strength(t['first'], t['second'], t['shares'] * thinned_prior[name][None, :])
                strength = calibration['strength'] if spec['shrink'] == 'auto' else calibration['pooled']
                record.update(strength_calibrated=True, strength_pooled=calibration['pooled'],
                              strength_per_gene=calibration['per_gene'], strength_curve=calibration['curve'])
        expected = shares[name] * prior[name][None, :]
        factor = SOFT.shrinkage(measured, expected, strength)
        factor *= np.divide(prior[name], output[name], out=np.ones_like(prior[name]), where=output[name] > 0)[None, :]
        rows = part['rows']
        total[rows] += (mapped * (factor - 1.0)).sum(axis=1)
        block = panel[rows]
        block[:, columns >= 0] *= factor[:, columns[columns >= 0]].astype(np.float32)
        panel[rows] = block
        k = np.broadcast_to(np.asarray(strength, dtype=np.float64), (measured.shape[1],))
        with np.errstate(invalid='ignore', divide='ignore'):
            own_weight = np.where(np.isfinite(k)[None, :], expected / (expected + k[None, :]), 0.0)
        own_weight = np.nan_to_num(own_weight)
        record.update(strength_median=float(np.median(k)), strength_infinite=float(np.isinf(k).mean()),
                      strengths=[None if np.isinf(v) else float(v) for v in k],
                      own_weight=float((own_weight * expected).sum() / max(expected.sum(), 1e-12)),
                      own_weight_counts=float((own_weight * measured).sum() / max(measured.sum(), 1e-12)),
                      genes_measured=int(measured.shape[1]), genes_output_measured=int((columns >= 0).sum()))


class Scoring:
    """A1 and A5 of the Tier 1 scorer, computed in this process on the units and genes the scorer uses."""

    def __init__(self, args, data: Slice):
        import anndata as ad
        import numpy as np
        import pandas as pd
        receipt = P.read(args.a1_root / 'work' / data.sid / 'REVISE' / 'receipt.json')
        argv = receipt['argv']
        self.M = M = load_module(argv[1], 'tier1_metrics_replay')
        self.seed = int(P.option(argv, '--seed') or 0)
        self.resolution = float(P.read(args.resolutions)[data.sid])
        raw = ad.read_h5ad(P.option(argv, '--raw'))
        units = pd.read_csv(args.pilot / 'score' / 'common' / 'units' / f'{data.sid}.csv', dtype=str,
                            keep_default_na=False)['unit_id']
        position = {c: i for i, c in enumerate(data.cells)}
        label_col = P.option(argv, '--label-col') or next(c for c in M.LABEL_CANDIDATES if c in raw.obs)
        labels = M._clean_labels(raw.obs[label_col])
        keep = [u for u in units if u in position and u in raw.obs_names and pd.notna(labels.get(u))]
        self.units = np.asarray(keep, dtype=str)
        self.rows = np.array([position[u] for u in keep])
        raw = raw[keep].copy()
        self.labels = labels.loc[keep].astype(str).to_numpy()
        # Annotations that neither REVISE nor the scorer used (the authors' labels, anatomical layers): reported
        # beside the scores, never used to choose anything.
        self.independent = {}
        wanted = P.read(args.annotations).get(data.sid, []) if args.annotations else []
        for column in wanted:
            if column in raw.obs:
                values = raw.obs[column].astype('string')
                valid = (values.notna() & ~values.str.strip().str.lower().isin(['', 'nan', 'none', 'unknown', 'na'])).to_numpy()
                if valid.sum() >= 50 and values[valid].nunique() >= 2:
                    self.independent[column] = (values.fillna('').to_numpy(dtype=str), valid)
        carrier = data.types[self.rows]
        self.label_agreement = float((carrier == self.labels).mean())
        raw_ln = M.lognorm(raw, M.resolve_scale(P.option(argv, '--raw-scale') or 'auto', 'iST', 'Raw', raw))
        others = []
        if '--common-with' in argv:
            start = argv.index('--common-with') + 1
            stop = next((i for i in range(start, len(argv)) if argv[i].startswith('--')), len(argv))
            others = [var_names(path) for path in argv[start:stop]]
        self.genes = M.shared_genes(raw_ln, data.reference_genes, others, 'iST')
        missing = [g for g in self.genes if g not in data.lookup]
        if missing:
            raise SystemExit(f'{data.sid}: {len(missing)} shared genes are not in the expression carrier')
        data.set_output_genes(self.genes)
        self.matched_genes = int(len(set(self.genes) & set(data.genes)))
        self.coordinates = data.coordinates[self.rows]
        cache = args.root / 'replay' / 'markers' / f'{data.sid}.json'
        if cache.is_file():
            self.markers = P.read(cache)
        else:
            reference = ad.read_h5ad(P.option(argv, '--reference'))
            ref_col = P.option(argv, '--reference-label-col') or M._first_filled(reference.obs, M.REFERENCE_LABEL_CANDIDATES)
            self.markers = M.reference_markers(reference, ref_col, self.genes,
                                               scale=P.option(argv, '--reference-scale') or 'counts', seed=self.seed)
            P.write(cache, self.markers)
        self.raw = self.block(raw_ln[:, self.genes].copy())

    def block(self, ab) -> dict:
        import numpy as np
        from sklearn.metrics import adjusted_rand_score, homogeneity_completeness_v_measure, normalized_mutual_info_score
        M = self.M
        emb = M.pca_embedding(ab.X, self.seed)
        graph = M._protocol_graph(emb, self.seed)
        clusters = np.asarray(M._protocol_leiden(graph, self.resolution, self.seed)).astype(str)
        h, c, _ = homogeneity_completeness_v_measure(self.labels, clusters)
        out = dict(A1_ARI=float(adjusted_rand_score(self.labels, clusters)),
                   A1_NMI=float(normalized_mutual_info_score(self.labels, clusters)),
                   homogeneity=float(h), completeness=float(c), clusters=int(len(set(clusters))),
                   distinct=int(graph[2]['distinct_embeddings']))
        ab.obs['_label'] = self.labels
        if self.markers:
            per_type, _ = M.compute_tmp_mer(ab, '_label', marker_map=self.markers)
            usable = per_type[(per_type['metric_status'] == 'ok') & (per_type['n_on_markers_used'] >= M.MARKER_MIN_PRESENT)]
            if not usable.empty:
                summary = M.summarize_tmp_mer(usable).iloc[0]
                out.update(A5_TMP=float(summary['TMP_macro']), A5_MER=float(summary['MER_macro']),
                           A5_types=int(len(usable)))
        codes = D.codes(self.labels)[0]
        out['between_type_variance'] = D.explained(emb, codes)
        out['within_type_variance_by_cluster'] = D.explained(emb, codes, D.codes(clusters)[0])
        spatial = M.knn_graph(self.coordinates)
        out['spatial_same_cluster_within_type'] = D.same_group_edges(spatial, codes, D.codes(clusters)[0])[0]
        out['per_type_clusters'] = {str(t): float(D.effective_number(clusters[self.labels == t])) for t in np.unique(self.labels)}
        largest = max(np.unique(self.labels), key=lambda t: int((self.labels == t).sum()))
        for column, (values, valid) in self.independent.items():
            inside = valid & (self.labels == largest)
            entry = dict(cells=int(valid.sum()), classes=int(len(set(values[valid]))),
                         ARI=float(adjusted_rand_score(values[valid], clusters[valid])),
                         NMI=float(normalized_mutual_info_score(values[valid], clusters[valid])),
                         type=str(largest), type_cells=int(inside.sum()))
            if inside.sum() >= 50 and len(set(values[inside])) >= 2:
                entry.update(type_classes=int(len(set(values[inside]))),
                             type_ARI=float(adjusted_rand_score(values[inside], clusters[inside])),
                             type_NMI=float(normalized_mutual_info_score(values[inside], clusters[inside])))
            out.setdefault('independent', {})[column] = entry
        self.last_clusters = clusters
        return out

    def variant(self, mapped: dict) -> dict:
        import anndata as ad
        import numpy as np
        import pandas as pd
        panel = mapped['panel'][self.rows].astype(np.float64)
        rest = np.maximum(mapped['total'][self.rows] - panel.sum(axis=1), 0.0)
        adata = ad.AnnData(np.hstack([panel, rest[:, None]]), obs=pd.DataFrame(index=self.units),
                           var=pd.DataFrame(index=list(self.genes) + ['__other_genes__']))
        ab = self.M.lognorm(adata, 'counts')[:, self.genes].copy()
        return self.block(ab)


def holdout_truth(data: Slice, source: str) -> tuple:
    import anndata as ad
    import numpy as np
    truth = ad.read_h5ad(source)
    position = {c: i for i, c in enumerate(truth.obs_names.astype(str))}
    rows = np.array([position[c] for c in data.cells])
    dense = lambda x: np.asarray(x.toarray() if hasattr(x, 'toarray') else x, dtype=np.float64)        # noqa: E731
    held = set(data.held)
    data.set_output_genes([g for g in map(str, truth.var_names) if g not in held and g in data.lookup])
    return dense(truth[rows, data.held].X), dense(truth[rows, data.output_genes].X).sum(axis=1)


def holdout_scores(data: Slice, mapped: dict, truth: tuple, scopes: dict) -> dict:
    """Held-out genes on every carrier cell (`all`) and on the cells of each scope the variant covers."""
    import numpy as np
    held_truth, train_truth = truth
    present = mapped.get('present', np.ones(len(data.cells), dtype=bool))
    result = {}
    for scope, mask in {'all': np.ones(len(data.cells), dtype=bool), **scopes}.items():
        rows = np.flatnonzero(mask & present)
        if len(rows) < 20 or (scope == 'all' and not present.all()):
            continue
        # Held-out genes have no own counts: they test the mapping, so the mapped training total normalises them.
        train = mapped['train_total'] if 'train_total' in mapped else mapped['panel'].astype(np.float64).sum(axis=1)
        summary, genes = P.holdout_metrics(mapped['held'][rows].astype(np.float64), held_truth[rows],
                                           train[rows], train_truth[rows],
                                           data.types[rows], per_gene=True)
        summary['gene_values'] = {name: [None if not np.isfinite(v) else float(v) for v in values]
                                  for name, values in genes.items()}
        result[scope] = summary
    result['held_genes'] = list(data.held)
    return result


def replay(args) -> None:
    global SOFT, POST, D
    import importlib
    import types
    package = types.ModuleType('revise_application_replay')          # the two engine modules, without the engine
    package.__path__ = [str(Path(args.soft).resolve().parent)]
    sys.modules['revise_application_replay'] = package
    SOFT = importlib.import_module('revise_application_replay.ist_soft')
    POST = importlib.import_module('revise_application_replay.ist_posterior')
    D = load_module(Path(__file__).resolve().parent / 'tier1_ist_refine_diag.py', 'tier1_ist_refine_diag_replay')
    variants = [variant_settings(v) for v in json.loads(Path(args.variants).read_text())]
    for sid in args.sample_id:
        for kind in args.kind:
            out = args.root / 'replay' / args.tag / kind
            pending = [v for v in variants if (args.force or not (out / v['name'] / f'{sid}.json').is_file())
                       and not (kind == 'holdout' and v['special'] == 'neighbours')]
            if not pending:
                continue
            started = time.time()
            data = Slice(args, sid, kind)
            scoring = Scoring(args, data) if kind == 'full' else None
            truth, scopes = None, {}
            if kind == 'holdout':
                truth = holdout_truth(data, P.read(args.pilot / 'holdout_inputs' / sid / 'held_genes.json')['source'])
                v0 = delivered(args, data, 'v0')
                scopes = {'v0_cells': v0['present']}
            print(sid, kind, len(data.cells), 'cells', len(data.donor_ids), 'donors', len(data.genes), 'genes',
                  f'loaded in {time.time() - started:.0f} s', flush=True)
            if scoring is not None:
                P.write(out / 'Raw' / f'{sid}.json', dict(sample_id=sid, kind=kind, variant='Raw', units=int(len(scoring.units)),
                                                          genes=len(scoring.genes), resolution=scoring.resolution,
                                                          matched_genes=scoring.matched_genes, label_agreement=scoring.label_agreement, scores=scoring.raw))
            if kind == 'full':
                data.set_measured(P.option(P.read(args.a1_root / 'work' / sid / 'REVISE' / 'receipt.json')['argv'], '--raw'))
            else:
                data.set_measured(P.read(args.pilot / 'holdout_inputs' / sid / 'held_genes.json')['source'], exclude=data.held)
            print(sid, kind, len(data.measured_genes), 'measured genes in the reference; largest difference to the carrier',
                  data.measured_difference, flush=True)
            calibrations: dict = {}
            for spec in pending:
                began = time.time()
                if spec['delivered']:
                    mapped = delivered(args, data, spec['delivered'])
                elif spec['special'] == 'neighbours':
                    mapped = neighbour_variant(data, spec)
                elif spec['special'] == 'engine':
                    mapped = engine_variant(data, spec, args.seed)
                    if spec['check']:
                        mapped['check'] = engine_check(args, data, mapped, spec['check'])
                else:
                    mapped = map_variant(data, spec, calibrations)
                record = dict(sample_id=sid, kind=kind, variant=spec['name'], settings=spec, types=mapped['types'],
                              cells=int(len(data.cells)), source=mapped.get('source'),
                              effective_donors_median=float(__import__('numpy').nanmedian(mapped['effective']))
                              if not (spec['delivered'] or spec['special']) else None)
                if scoring is not None:
                    record.update(units=int(len(scoring.units)), genes=len(scoring.genes), resolution=scoring.resolution,
                                  scores=scoring.variant(mapped))
                else:
                    record['holdout'] = holdout_scores(data, mapped, truth, scopes)
                if 'check' in mapped:
                    record['engine_check'] = mapped['check']
                    print(sid, kind, spec['name'], 'engine check', json.dumps(mapped['check']), flush=True)
                record['seconds'] = round(time.time() - began, 1)
                P.write(out / spec['name'] / f'{sid}.json', record)
                scope = record['holdout'].get('v0_cells') or record['holdout'].get('all') if kind == 'holdout' else None
                brief = record.get('scores') or {k: scope[k] for k in ('rmse', 'gene_pearson_within_type', 'gene_pearson', 'cells')}
                print(sid, kind, spec['name'], {k: round(v, 4) for k, v in brief.items() if isinstance(v, float)},
                      f'{record["seconds"]} s', flush=True)


D = None


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command', required=True)

    def common(p):
        p.add_argument('--root', type=Path, default=ROOT)
        p.add_argument('--pilot', type=Path, default=PILOT)
        p.add_argument('--a1-root', type=Path, default=P.A1)
        p.add_argument('--production-root', type=Path, nargs='+', default=list(P.PRODUCTION))
        p.add_argument('--force', action='store_true')

    one = commands.add_parser('capture')
    common(one)
    one.add_argument('--sample-id', required=True)
    one.add_argument('--kind', choices=KINDS, required=True)
    one.set_defaults(run=capture)
    many = commands.add_parser('capture-all')
    common(many)
    many.add_argument('--sample-id', nargs='+', default=list(P.SLICES))
    many.add_argument('--kind', nargs='+', choices=KINDS, default=list(KINDS))
    many.add_argument('--workers', type=int, default=3)
    many.set_defaults(run=capture_all)
    run = commands.add_parser('replay')
    common(run)
    run.add_argument('--sample-id', nargs='+', default=list(P.SLICES))
    run.add_argument('--kind', nargs='+', choices=KINDS, default=list(KINDS))
    run.add_argument('--variants', required=True, help='JSON list of variant settings, each with a name')
    run.add_argument('--tag', required=True, help='folder under <root>/replay for this set of variants')
    run.add_argument('--soft', required=True, help='path of revise/application/ist_soft.py to use')
    run.add_argument('--resolutions', type=Path, required=True, help='JSON of sample id -> A1 resolution')
    run.add_argument('--seed', type=int, default=0, help='seed of the engine-estimator variants')
    run.add_argument('--annotations', type=Path, help='JSON of sample id -> obs columns of Raw with independent labels')
    run.set_defaults(run=replay)
    args = parser.parse_args(argv)
    args.run(args)


if __name__ == '__main__':
    main()
