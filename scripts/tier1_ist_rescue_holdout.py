"""Evaluate simulated zero-donor clusters on genes excluded before GA, LR and OT."""
from collections import defaultdict
from dataclasses import replace
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy import sparse

import reconstruct as app
from revise.application.ist_ot import compile_ot_options, smooth_spatial_overlap, solve_group, typed_labels
from revise.application.ist_rescue import soft_candidates
from revise.backend.runners.sc_svc_application import ScSVC as ScAppRunner


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def evaluate(config_path, destination):
    source, document = app.load_application_yaml(config_path)
    config = app.compile_application_config(document, source=source)
    sandbox = Path(destination).resolve().parent / "holdout_work"
    config = replace(config, output_root=sandbox, output_dir=sandbox / "sample")

    spatial, reference = app.load_data(config)
    config = app.bind_expression_sources(config, spatial, reference)
    shared = sorted(set(spatial.var_names) & set(reference.var_names))
    rng = np.random.default_rng(42)
    held = sorted(rng.choice(shared, size=max(2, len(shared)//5), replace=False))
    truth = spatial[:, held].copy()
    ref_truth = reference[:, held].copy()
    spatial = spatial[:, ~spatial.var_names.isin(held)].copy()
    reference = reference[:, ~reference.var_names.isin(held)].copy()
    spatial, reference = app.preprocess_data(spatial, reference, config)
    assert not set(held).intersection(spatial.var_names) and not set(held).intersection(reference.var_names)
    original = ScAppRunner.local_refinement
    options = compile_ot_options({k:v for k,v in config.ist_ot.items() if k != 'soft_rescue'})
    stats = defaultdict(lambda: dict(rows=0, errors=0., paired_rows=0, paired_errors=0.))
    records = []
    def capture(runner, broad, *args, **kwargs):
        sp, ex = original(runner, broad, *args, **kwargs)
        labels = sp.obs["SVC_cluster"].astype(object).to_numpy()
        winners = ex.obs["SVC_cluster"].astype(object).to_numpy()
        genes = list(sp.var_names.intersection(ex.var_names))
        positions = ex.var_names.get_indexer(genes)
        source_values, _ = smooth_spatial_overlap(sp, sp.var_names.get_indexer(genes),
                    typed_labels(sp,"SVC_cluster","spatial"), spatial_weight=options.spatial_weight)
        # Evaluate at most the two largest clusters per broad type, with deterministic caps.
        clusters = sorted(set(labels)&set(winners),key=lambda k:(-sum(labels==k),str(k)))[:2]
        for cluster in clusters:
            rows = np.flatnonzero(labels==cluster)
            other = np.flatnonzero(winners!=cluster)
            if not len(other): continue
            donors = ex[np.sort(rng.choice(other,min(512,len(other)),replace=False))].copy()
            rows = np.sort(rng.choice(rows,min(128,len(rows)),replace=False))
            soft = soft_candidates(sp[rows],donors,broad,namespace=False)[str(cluster)]
            x = source_values[rows]
            y = dense(truth[sp.obs_names[rows]].X)
            positive = (x.sum(axis=1)>0)&(y.sum(axis=1)>0)
            x, y = x[positive],y[positive]
            if not len(y): continue
            y = y/y.sum(axis=1,keepdims=True)
            train = dense(donors.X[:,positions])
            target = dense(ref_truth[donors.obs_names].X)
            supported = (train.sum(axis=1)>0)
            ids = donors.obs_names
            donor_labels = donors.obs["SVC_cluster"].astype(object).to_numpy()
            errors = {}
            for method in ('soft_rescue','same_broad_donors','outside_cluster'):
                use = supported & ids.isin(soft) if method=='soft_rescue' else supported
                a, b = train[use],target[use]
                if not len(a): continue
                mass = a.sum(axis=1)
                if method=='outside_cluster':
                    group = donor_labels[use]
                    order = list(dict.fromkeys(group))
                    mass = np.array([mass[group==g].sum() for g in order])
                    a = np.stack([a[group==g].mean(axis=0) for g in order])
                    b = np.stack([b[group==g].mean(axis=0) for g in order])
                result = np.empty(y.shape)
                solve_group(x,a,b,mass,options=options,group_label=str(cluster),output=result,output_rows=np.arange(len(y)))
                scale=result.sum(axis=1,keepdims=True)
                pred = np.divide(result,scale,out=np.zeros_like(result),where=scale>0)
                errors[method]=np.abs(pred-y).mean(axis=1)
            for method, err in errors.items():
                stats[method]["rows"]+=len(err)
                stats[method]["errors"]+=float(err.sum())
                if len(errors)==3:
                    stats[method]["paired_rows"]+=len(err)
                    stats[method]["paired_errors"]+=float(err.sum())
            records.append(dict(broad=broad,cluster=str(cluster),eligible_rows=len(y),remaining_donors=len(donors),
                                soft_candidates=len(soft),mae={k:float(v.mean()) for k,v in errors.items()}))
        return sp,ex
    # Exercise the unmodified GA/LR pipeline on training genes, intercept publication for this diagnostic only.
    with patch.object(ScAppRunner,'local_refinement',capture), patch.object(app,'publish_outputs',return_value=spatial):
        app.reconstruct(spatial,reference,config,raw_source_identity=app.source_identity(config))
    total = sum(x["eligible_rows"] for x in records)
    assert total>0, "holdout has no evaluated spatial rows"
    summary = {k:dict(coverage=v['rows']/total, mae=v['errors']/v['rows'] if v['rows'] else None,
                      paired_mae=v['paired_errors']/v['paired_rows'] if v['paired_rows'] else None,
                      paired_rows=v['paired_rows']) for k in ('soft_rescue','same_broad_donors','outside_cluster') for v in [stats[k]]}
    Path(destination).write_text(json.dumps(dict(heldout_genes=held, eligible_cells=total, results=summary,groups=records,
       metric="Mean absolute error of held-out gene fractions per cell; zero predicted mass maps to zero fractions. Capped candidates and query rows for all three methods; outside-cluster uses broad-type cluster means within each simulated cluster query."),indent=2))


if __name__=='__main__':
    evaluate(Path(sys.argv[1]),sys.argv[2])
