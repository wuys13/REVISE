#!/usr/bin/env python3
"""Raw ST/reference H5AD -> native tangram prediction on the input ST axis.

Marker-gene variant for slices whose full shared gene set does not fit one 80 GB GPU: Tangram is trained on the
reference marker genes of its tutorial recipe (top method.markers_per_group genes per method.marker_groupby,
scanpy rank_genes_groups on a normalized, log1p copy of the reference) and still projects every reference gene.
Everything else is the archived adapter."""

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
import pandas as pd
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
    import tangram as tg
    import torch

    settings = config["method"]
    seed = config["execution"]["seed"]
    torch.set_num_threads(1)
    torch.cuda.set_device(settings["gpu"])
    print(f"GPU: {torch.cuda.get_device_name()}", flush=True)
    original_obs = spatial.obs.copy()
    original_var = reference.var.copy()
    coordinates = spatial.obsm["spatial"].copy()
    shared = reference.var_names.intersection(spatial.var_names, sort=False).tolist()
    spatial_train = spatial[:, shared].copy()

    # The historical wrapper used clusters; clustering must not mutate the
    # reference expression that Tangram subsequently projects.
    annotation = settings["cluster_label"]
    if settings["mode"] == "clusters" and annotation is None:
        labels = reference.copy()
        sc.pp.normalize_total(labels)
        sc.pp.log1p(labels)
        sc.pp.highly_variable_genes(labels)
        labels = labels[:, labels.var["highly_variable"]].copy()
        sc.pp.scale(labels, max_value=10)
        sc.tl.pca(labels, random_state=seed)
        sc.pp.neighbors(labels, random_state=seed)
        sc.tl.leiden(labels, resolution=settings["resolution"], random_state=seed)
        annotation = "tangram_cluster"
        reference.obs[annotation] = labels.obs["leiden"]
        del labels

    # Exact gene identifiers are shared by these H5ADs; do not lowercase or
    # rename the public gene axis as the old CSV/CV wrapper did. project_genes
    # itself lowercases names in 1.0.4, so carry original IDs through its var.
    reference.var["_baseline_gene_id"] = reference.var_names.to_numpy()
    training = shared
    if settings.get("training_genes") == "markers":
        ranked = reference.copy()
        sc.pp.normalize_total(ranked)
        sc.pp.log1p(ranked)
        sc.tl.rank_genes_groups(ranked, groupby=settings["marker_groupby"], use_raw=False)
        names = pd.DataFrame(ranked.uns["rank_genes_groups"]["names"]).iloc[0:settings["markers_per_group"], :]
        markers = set(names.melt().value.astype(str))
        training = [gene for gene in shared if gene in markers]
        del ranked
        print(f"Training on {len(training)} marker genes of {len(shared)} shared genes", flush=True)
    tg.pp_adatas(reference, spatial_train, genes=training, gene_to_lowercase=False)
    mapping = tg.map_cells_to_space(
        reference, spatial_train,
        mode=settings["mode"],
        cluster_label=annotation if settings["mode"] == "clusters" else None,
        density_prior=settings["density_prior"],
        num_epochs=settings["num_epochs"],
        learning_rate=settings["learning_rate"],
        random_state=seed,
        device=f"cuda:{settings['gpu']}",
    )
    prediction = tg.project_genes(
        mapping, reference,
        cluster_label=annotation if settings["mode"] == "clusters" else None,
    )
    prediction.var_names = prediction.var["_baseline_gene_id"].to_numpy()
    genes = original_var.index.intersection(prediction.var_names, sort=False)
    prediction = prediction[original_obs.index, genes]
    return ad.AnnData(
        X=prediction.X.copy(), obs=original_obs, var=original_var.loc[genes].copy(),
        obsm={"spatial": coordinates},
    )


def run_application(config_path):
    with open(config_path, encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    spatial, reference = load_data(config)
    spatial, reference = preprocess_data(spatial, reference, config)
    result = reconstruct(spatial, reference, config)
    root = Path(config["paths"]["root_dir"]).resolve()
    result.uns["baseline_reconstruction"] = {
        "method": "tangram",
        "version": version("tangram-sc"),
        "expression_scale": "projected_reference_counts",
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
