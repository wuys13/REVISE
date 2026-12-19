#!/usr/bin/env python3
"""Strict moscot: one global mapping; the ST cell-type labels are never read."""

from __future__ import annotations

import argparse
import json
import os
from importlib.metadata import version
from pathlib import Path

# Set before importing numerical libraries. Do not change the user's GPU visibility.
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[variable] = "1"

import anndata as ad
import numpy as np
import scanpy as sc
import yaml


def load_data(config):
    root = Path(config["paths"]["root_dir"]).resolve()  # relative to launch cwd
    spatial = ad.read_h5ad(root / config["inputs"]["st"]["path"])
    reference = ad.read_h5ad(root / config["inputs"]["reference"]["path"])
    return spatial, reference


def preprocess_data(spatial, reference, config):
    """Visible common QC; method-specific transformations follow in reconstruct()."""
    ref_input = config["inputs"]["reference"]
    if ref_input.get("filter_column") is not None:
        reference = reference[
            reference.obs[ref_input["filter_column"]] == ref_input["filter_value"]
        ].copy()

    # Match current REVISE imputation benchmark's observation identity.
    if "cell_id" in spatial.obs:
        spatial.obs_names = spatial.obs["cell_id"].astype(str).to_numpy()
    sp_qc = config["preprocessing"]["spatial"]
    ref_qc = config["preprocessing"]["reference"]
    if sp_qc.get("min_counts") is not None:
        sc.pp.filter_cells(spatial, min_counts=sp_qc["min_counts"])
    if sp_qc.get("min_transcript_counts") is not None:
        spatial = spatial[
            spatial.obs["transcript_counts"] >= sp_qc["min_transcript_counts"]
        ].copy()
    sc.pp.filter_genes(spatial, min_cells=sp_qc["min_cell_counts"])

    # This optional input-QC extension reproduces the current benchmark's
    # reference singleton-type filter, not REVISE cell-type assignment.
    if ref_qc.get("cell_type_column") is not None:
        labels = reference.obs[ref_qc["cell_type_column"]]
        keep = labels.value_counts()
        reference = reference[
            labels.isin(keep[keep >= ref_qc["min_cells_per_type"]].index)
        ].copy()
    if ref_qc.get("min_genes") is not None:
        sc.pp.filter_cells(reference, min_genes=ref_qc["min_genes"])
    if ref_qc.get("min_transcript_counts") is not None:
        reference = reference[
            reference.obs["transcript_counts"] >= ref_qc["min_transcript_counts"]
        ].copy()
    sc.pp.filter_genes(reference, min_cells=ref_qc["min_cell_counts"])
    print(f"After QC: ST={spatial.shape}, reference={reference.shape}", flush=True)
    return spatial, reference


def reconstruct(spatial, reference, config):
    """One global moscot mapping of every ST observation onto every reference cell.

    Strict variant: the ST observations' cell-type labels are never read (they are dropped before the mapping), so
    the imputed expression cannot encode the labels the scorer evaluates against. The reference labels are used
    only by the input QC in preprocess_data(), exactly as in the Level1-assisted variant.
    """
    import jax
    from moscot.problems.space import MappingProblem

    settings = config["method"]
    jax.config.update("jax_platforms", "cuda")
    print(f"GPU: {jax.devices()}", flush=True)
    label_columns = [c for c in spatial.obs.columns
                     if c in ("Level1", "Level2", "revise_Level1", "revise_Level2", "cell_type", "celltype")]
    spatial = spatial.copy()
    spatial.obs = spatial.obs.drop(columns=label_columns)
    shared = reference.var_names.intersection(spatial.var_names).tolist()
    genes = shared + [g for g in reference.var_names if g not in spatial.var_names]
    ref = reference.copy()
    st = spatial
    print(f"global mapping: ST={st.shape}, reference={ref.shape}, dropped ST columns={label_columns}", flush=True)
    sc.pp.normalize_total(ref, target_sum=settings["norm_target_sum"])
    sc.pp.log1p(ref)
    sc.pp.normalize_total(st, target_sum=settings["norm_target_sum"])
    sc.pp.log1p(st)
    train = ref[:, shared].copy()
    n_pcs = min(settings["n_pcs"], train.n_obs - 1, train.n_vars - 1)
    sc.pp.pca(train, n_comps=n_pcs)
    ref.obsm["X_pca"] = train.obsm["X_pca"].copy()
    spatial_train = ad.AnnData(
        X=st[:, shared].X.copy(), obs=st.obs.copy(),
        var=st.var.loc[shared].copy(),
        obsm={"spatial": st.obsm["spatial"].copy()},
    )
    problem = MappingProblem(adata_sc=ref, adata_sp=spatial_train)
    problem.prepare(sc_attr={"attr": "obsm", "key": "X_pca"},
                    xy_callback="local-pca")
    problem.solve(**settings["solve"])
    matrix = np.empty((st.n_obs, len(genes)), dtype=settings["output_dtype"])
    batch_size = settings["target_gene_batch_size"]
    for start in range(0, len(genes), batch_size):
        batch_genes = genes[start:start + batch_size]
        pred = problem.impute(var_names=batch_genes)
        pred = pred[st.obs_names, batch_genes]
        values = pred.X.toarray() if hasattr(pred.X, "toarray") else pred.X
        matrix[:, start:start + len(batch_genes)] = values
    result = ad.AnnData(X=matrix, obs=st.obs.copy(), var=reference.var.loc[genes].copy(),
                        obsm={"spatial": st.obsm["spatial"].copy()})
    return result


def run_application(config_path):
    with open(config_path, encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    spatial, reference = load_data(config)
    spatial, reference = preprocess_data(spatial, reference, config)
    result = reconstruct(spatial, reference, config)
    root = Path(config["paths"]["root_dir"]).resolve()
    result.uns["baseline_reconstruction"] = {
        "method": "moscot_strict",
        "version": version("moscot"),
        "expression_scale": "log1p_normalized_reference_projection",
        "uses_ST_celltype_labels": False,
        "output_unit": "input_ST_observation",
        "st_path": str(root / config["inputs"]["st"]["path"]),
        "reference_path": str(root / config["inputs"]["reference"]["path"]),
        "config_json": json.dumps(config),
    }
    output = root / config["output"]["dir"] / (config["output"]["name"] + ".h5ad")
    output.parent.mkdir(parents=True, exist_ok=True)
    result.write_h5ad(output)
    print(f"Saved {output}: {result.shape}", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    run_application(args.config)


if __name__ == "__main__":
    main()
