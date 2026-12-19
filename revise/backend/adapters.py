from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import concat as concat_anndata
from scipy import sparse

from revise.application.preprocess import valid_label_mask
from revise.backend.contracts import LocalRefinementStrategy
from revise.config.runner_conf import (
    ApplicationScConf,
    ApplicationScSuperResolutionConf,
    ApplicationSpConf,
    BenchmarkImputeConf,
    BenchmarkSegConf,
    BenchmarkSrConf,
    resolved_input_path,
)
from revise.io import REVISEInputService
from revise.svc import SVC
from revise.utils import benchmark_case_leaf
from revise.utils.labels import normalize_cell_type_label
from revise.utils.spot_sr_input import ensure_all_cells_in_spot


def _ot_runner_kwargs(cfg: Dict[str, Any], *, impute: bool = False) -> Dict[str, Any]:
    """Translate the public GA/LR OT config into legacy runner field names."""
    ga = cfg["ot"]["ga"]
    lr = cfg["ot"]["lr"]
    kwargs = {
        "annotate_mode": str(ga["solver"]),
        "annotate_pot_reg": float(ga["pot"]["reg"]),
        "annotate_pot_reg_m": float(ga["pot"]["reg_m"]),
        "annotate_pot_reg_type": str(ga["pot"]["reg_type"]),
        "rec_ot_method": str(lr["solver"]),
    }
    if impute:
        numerics = cfg["ot"]["impute"]
        kwargs.update(
            rec_impute_pot_reg=float(numerics["reg"]),
            rec_impute_pot_reg_m=float(numerics["reg_m"]),
            rec_impute_pot_reg_type=str(numerics["reg_type"]),
        )
    else:
        numerics = lr["pot"]
        kwargs.update(
            rec_pot_reg=float(numerics["reg"]),
            rec_pot_reg_m=float(numerics["reg_m"]),
            rec_pot_reg_type=str(numerics["reg_type"]),
        )
    return kwargs


def _resolve_runtime_seed(ctx) -> int:
    return int(ctx.runtime["seed"])


def _resolve_sample_seed(ctx) -> int:
    """Use parity-compatible seed when compatibility mode is requested."""
    if ctx.compatibility_mode:
        return 0
    return _resolve_runtime_seed(ctx)


def _subsample_obs(adata, n_obs: int, seed: int):
    """Deterministic obs-level subsampling helper.

    We avoid scanpy's in-place helper here so we can reuse the sampled index
    for paired objects (e.g. benchmark prediction/ground-truth adatas).
    """
    if n_obs <= 0 or n_obs >= adata.n_obs:
        return adata.copy(), adata.obs_names.to_numpy()
    rng = np.random.RandomState(seed)
    keep = rng.choice(adata.obs_names.to_numpy(), size=n_obs, replace=False)
    return adata[keep, :].copy(), keep


def preprocess_data(
    route: str,
    st_adata,
    sc_ref_adata,
    real_st_adata,
    conf,
    *,
    sample_size: int | None,
    sample_seed: int,
    logger,
):
    """Dispatch the existing Benchmark input preparation by route family."""
    if route in {"segmentation", "bin2cell"}:
        if sample_size is not None:
            sampled_st, keep = _subsample_obs(st_adata, int(sample_size), sample_seed)
            common = pd.Index(keep).intersection(real_st_adata.obs_names)
            st_adata = sampled_st[common, :].copy()
            real_st_adata = real_st_adata[common, :].copy()

    elif route in {"batch_effect", "spot_size"}:
        ensure_all_cells_in_spot(
            st_adata,
            logger=logger,
            real_adata=real_st_adata,
        )
        if sample_size is not None:
            st_adata, _ = _subsample_obs(st_adata, int(sample_size), sample_seed)
            mapping = st_adata.uns.get("all_cells_in_spot", {})
            keep_cells: List[str] = []
            for spot in st_adata.obs_names:
                keep_cells.extend(mapping.get(str(spot), []))
            if keep_cells:
                keep_index = pd.Index(np.asarray(keep_cells, dtype=str))
                if "cell_id" in real_st_adata.obs:
                    keep_mask = real_st_adata.obs["cell_id"].astype(str).isin(keep_index)
                    real_st_adata = real_st_adata[keep_mask.to_numpy(), :].copy()
                else:
                    real_index = keep_index.intersection(real_st_adata.obs_names)
                    real_st_adata = real_st_adata[real_index, :].copy()
                if isinstance(conf.pm_on_cell, pd.DataFrame):
                    conf.pm_on_cell = conf.pm_on_cell.loc[
                        keep_index.intersection(conf.pm_on_cell.index)
                    ].copy()

    elif route in {"gene_panel", "gene_dropout"}:
        if sample_size is not None:
            sampled_st, keep = _subsample_obs(st_adata, int(sample_size), sample_seed)
            common = pd.Index(keep).intersection(real_st_adata.obs_names)
            st_adata = sampled_st[common, :].copy()
            real_st_adata = real_st_adata[common, :].copy()
            if sc_ref_adata.n_obs > int(sample_size):
                sc_ref_adata, _ = _subsample_obs(
                    sc_ref_adata,
                    int(sample_size),
                    sample_seed,
                )

        if conf.cell_type_col in sc_ref_adata.obs:
            counts = sc_ref_adata.obs[conf.cell_type_col].value_counts()
            valid_ct = counts[counts >= 2].index
            sc_ref_adata = sc_ref_adata[
                sc_ref_adata.obs[conf.cell_type_col].isin(valid_ct), :
            ].copy()

        if conf.cell_type_col in sc_ref_adata.obs:
            ct_sizes = sc_ref_adata.obs[conf.cell_type_col].value_counts()
            min_ct_size = int(ct_sizes.min()) if not ct_sizes.empty else int(sc_ref_adata.n_obs)
        else:
            min_ct_size = int(sc_ref_adata.n_obs)
        conf.rec_graph_n_pcs = min(
            int(conf.rec_graph_n_pcs),
            max(1, min_ct_size - 1),
            max(1, sc_ref_adata.n_vars - 1),
        )
        logger.info(
            "[adapter] impute rec_graph_n_pcs adjusted to %s",
            conf.rec_graph_n_pcs,
        )

    else:
        raise ValueError(f"Unsupported benchmark route: {route}")

    return st_adata, sc_ref_adata, real_st_adata


def _input_service(ctx) -> REVISEInputService:
    return REVISEInputService.from_context(ctx)


def _input_path(ctx, role: str) -> str:
    return resolved_input_path(
        ctx.input_specs,
        role,
    )


def _extract_probs(adata, key: str) -> pd.DataFrame | None:
    if adata is None or key not in adata.obsm:
        return None
    values = adata.obsm[key]
    if isinstance(values, pd.DataFrame):
        return values.copy()
    if isinstance(values, np.ndarray):
        cols = [f"{key}_{i}" for i in range(values.shape[1])]
        return pd.DataFrame(values, index=adata.obs_names, columns=cols)
    return None


def _require_concrete_cell_type(value: Any) -> str:
    select_ct = value.strip() if isinstance(value, str) else ""
    if select_ct.lower() in {"", "all", "*", "__all__", "all_cell_types"}:
        raise ValueError(
            "route.select_cell_type must name one concrete broad cell type"
        )
    return normalize_cell_type_label(select_ct)


def _optional_concrete_cell_type(value: Any) -> str | None:
    if value is None:
        return None
    return _require_concrete_cell_type(value)


def _namespace_clusters(adata, cell_type: str):
    result = adata.copy()
    if "SVC_cluster" not in result.obs:
        raise ValueError("Local refinement output is missing SVC_cluster")
    labels = result.obs["SVC_cluster"]
    if labels.isna().any():
        raise ValueError("Local refinement output contains null SVC_cluster labels")
    result.obs["SVC_cluster"] = pd.Categorical(
        [
            json.dumps(
                [cell_type, str(value)],
                ensure_ascii=False,
                separators=(",", ":"),
            )
            for value in labels.astype(object)
        ]
    )
    return result


def _concat_strict(adatas: list, *, role: str):
    if not adatas:
        raise ValueError(f"No successful {role} carriers were produced")
    expected = adatas[0].var_names
    if not expected.is_unique:
        raise ValueError(f"{role} carrier var_names must be unique")
    for index, adata in enumerate(adatas[1:], start=1):
        if not adata.var_names.is_unique or not adata.var_names.equals(expected):
            raise ValueError(
                f"{role} carrier {index} gene axis does not exactly match the first carrier"
            )
    combined = concat_anndata(
        adatas,
        axis=0,
        join="inner",
        merge="same",
        uns_merge="same",
        index_unique=None,
    )
    if not combined.obs_names.is_unique:
        raise ValueError(f"Merged {role} carrier observation IDs must be unique")
    return combined


def _build_svc(
    ctx,
    outputs: Dict[str, Any],
    default_key: str | None,
    expr=None,
    spatial=None,
    extra_provenance: Dict[str, Any] | None = None,
) -> SVC:
    primary_key = None
    if default_key and default_key in outputs:
        primary_key = default_key
    elif default_key:
        raise RuntimeError(
            f"{ctx.runtime.get('application_route') or ctx.runtime.get('confounding')} "
            f"strategy did not return required output {default_key!r}; "
            f"available={sorted(outputs)}"
        )
    primary = outputs.get(primary_key) if primary_key is not None else None
    expr = primary if expr is None else expr
    spatial = primary if spatial is None else spatial

    cell_type_col = ctx.columns["cell_type_col"]
    confidence_col = ctx.columns["confidence_col"]

    labels = None
    confidence = None
    probs = None
    if expr is not None:
        if cell_type_col in expr.obs:
            labels = expr.obs[cell_type_col].copy()
        if confidence_col in expr.obs:
            confidence = expr.obs[confidence_col].copy()
        elif "max_score" in expr.obs:
            confidence = expr.obs["max_score"].copy()
    if spatial is not None:
        probs = _extract_probs(spatial, cell_type_col)

    provenance = {
        "strategy": ctx.runtime.get("strategy"),
        "route": ctx.route,
        "output_keys": sorted(outputs.keys()),
        "primary_output_key": primary_key,
    }
    if extra_provenance:
        provenance.update(extra_provenance)

    return SVC(
        expr=expr,
        spatial=spatial,
        svc_kind=str(ctx.runtime["svc_kind"]),
        cell_type_probs=probs,
        cell_type_label=labels,
        confidence=confidence,
        provenance=provenance,
        quality_metrics=dict(ctx.quality_metrics),
        artifacts={"outputs": outputs},
    )


def _install_safe_topology_patch() -> None:
    """Patch topology helper with dynamic PCA dims for tiny cohorts.

    The original helper hardcodes n_comps=50 (sc) / 30 (sp), which can crash on
    small sampled subsets. We patch the function reference used by
    `revise.backend.ops.meta.get_subcluster` to cap PCs to valid bounds.
    """
    import revise.backend.ops.meta as meta_mod
    import revise.backend.ops.topology as topo_mod

    if getattr(topo_mod, "_revise_unified_safe_patch", False):
        return

    original_fn = topo_mod.get_adjacency_graph

    def safe_get_adjacency_graph(
        adata,
        data_type,
        neighbors_method="pca",
        alpha=0.2,
        gene_neighbor_num=30,
        spatial_neighbor_num=30,
    ):
        if neighbors_method != "pca":
            return original_fn(
                adata,
                data_type=data_type,
                neighbors_method=neighbors_method,
                alpha=alpha,
                gene_neighbor_num=gene_neighbor_num,
                spatial_neighbor_num=spatial_neighbor_num,
            )

        if data_type == "sp":
            n_top_genes = 200
            base_n_comps = 30
        elif data_type == "sc":
            n_top_genes = 2000
            base_n_comps = 50
        elif data_type == "sc_app":
            n_top_genes = 100
            base_n_comps = 30
        else:
            return original_fn(
                adata,
                data_type=data_type,
                neighbors_method=neighbors_method,
                alpha=alpha,
                gene_neighbor_num=gene_neighbor_num,
                spatial_neighbor_num=spatial_neighbor_num,
            )

        ad = adata.copy()
        sc.pp.normalize_total(ad)
        sc.pp.log1p(ad)

        if ad.var.shape[0] > n_top_genes:
            sc.pp.highly_variable_genes(ad, n_top_genes=n_top_genes)
            ad = ad[:, ad.var["highly_variable"]]
        print(f"{data_type} Finial gene number: {ad.shape[1]}")

        if data_type == "sc":
            sc.pp.scale(ad, max_value=10)

        if ad.n_obs < 2 or ad.n_vars < 2:
            return sparse.eye(ad.n_obs, format="csr")

        max_pcs = min(base_n_comps, ad.n_obs - 1, ad.n_vars - 1)
        max_pcs = max(1, int(max_pcs))
        sc.pp.pca(ad, n_comps=max_pcs)
        sc.pp.neighbors(ad, n_pcs=max_pcs, use_rep="X_pca", n_neighbors=gene_neighbor_num)
        return ad.obsp["connectivities"]

    topo_mod.get_adjacency_graph = safe_get_adjacency_graph
    meta_mod.get_adjacency_graph = safe_get_adjacency_graph
    topo_mod._revise_unified_safe_patch = True


class RunnerBackedStrategy(LocalRefinementStrategy):
    strategy_id: str = "RunnerBackedStrategy"

    def global_anchoring(self, ctx) -> None:
        # Use backend kernel registry so all algorithm implementations are
        # centrally managed under revise.backend.kernels.
        from revise.backend.kernels import build_kernel

        if ctx.runtime.get("task") in {
            "sp_svc",
            "sc_svc_super_resolution",
            "sc_svc_sr",
        }:
            ctx.runner_config.local_refinement_applied_callback = (
                lambda: ctx.record_local_refinement(True)
            )
        kernel = build_kernel("global_anchoring", config=ctx.runner_config, logger=ctx.logger)
        # For sp-SVC, the GA result carries the soft cell-type posterior Q in
        # st_adata.obsm. Q preserves inferred mixture evidence from mixed or
        # mis-segmented spatial units for the downstream Local Refinement stage.
        ctx.runner.st_adata = kernel.run(
            ctx.runner.st_adata,
            ctx.runner.sc_ref_adata,
            **ctx.runner_config.__dict__,
        )

    def solve_ot(self, ctx) -> None:
        ctx.runner.local_refinement()


class SpSvcApplicationStrategy(RunnerBackedStrategy):
    strategy_id = "SpSvcApplicationStrategy"

    def prepare_context(self, ctx) -> None:
        # Import lazily to keep route validation lightweight when a strategy
        # is not selected by current router resolution.
        from revise.backend.runners.sp_svc_application import SpSVC as SpAppRunner

        cfg = ctx.merged_config
        io_cfg = ctx.io
        columns = ctx.columns
        conf = ApplicationSpConf(
            sample_name=io_cfg["sample_name"],
            raw_data_path=io_cfg["data_root"],
            result_root_path=str(ctx.run_dir),
            cell_type_col=columns["cell_type_col"],
            confidence_col=columns["confidence_col"],
            unknown_key=columns["unknown_key"],
            st_file=io_cfg["st_file"],
            sc_ref_file=io_cfg["sc_ref_file"],
            plot_flag=bool(cfg["plot"]["enabled"]),
            plot_cluster_resolution=list(cfg["plot"]["cluster_resolutions"]),
            plot_min_genes=int(cfg["plot"]["min_genes"]),
            plot_min_cells=int(cfg["plot"]["min_cells"]),
            plot_sample_size=int(cfg["plot"]["sample_size"]),
            rec_graph_n_neighbors=int(cfg["graph"]["n_neighbors"]),
            rec_graph_exp_neighbor_num=int(cfg["graph"]["exp_neighbors"]),
            rec_graph_spatial_neighbor_num=int(cfg["graph"]["spatial_neighbors"]),
            rec_graph_method=str(cfg["graph"]["method"]),
            rec_graph_alpha=float(cfg["graph"]["alpha"]),
            rec_alpha=float(cfg["reconstruct"]["alpha"]),
            local_refinement_strength=float(
                cfg["local_refinement"]["strength"]
            ),
            **_ot_runner_kwargs(cfg),
        )

        adata_st = ctx.st_adata
        adata_sc = ctx.sc_ref_adata
        if adata_st is None or adata_sc is None:
            raise RuntimeError("Application requires preloaded AnnData inputs")
        sample_size = io_cfg.get("sample_size")
        if sample_size is not None:
            # Match original script behavior when compatibility_mode=true.
            sample_seed = _resolve_sample_seed(ctx)
            sc.pp.subsample(adata_st, n_obs=int(sample_size), random_state=sample_seed)

        ctx.runner_config = conf
        ctx.st_adata = adata_st
        ctx.sc_ref_adata = adata_sc
        ctx.runner = SpAppRunner(adata_st, adata_sc, conf, ctx.logger)

    def finalize_svc(self, ctx) -> SVC:
        outputs = dict(getattr(ctx.runner, "svc", {}))
        return _build_svc(ctx, outputs, default_key="sp_svc")


class ScSvcApplicationStrategy(RunnerBackedStrategy):
    strategy_id = "ScSvcApplicationStrategy"

    def prepare_context(self, ctx) -> None:
        from revise.backend.runners.sc_svc_application import ScSVC as ScAppRunner

        cfg = ctx.merged_config
        io_cfg = ctx.io
        columns = ctx.columns
        tacco_annotate_cfg = cfg["sc"]["tacco_annotate"]

        conf = ApplicationScConf(
            sample_name=io_cfg["sample_name"],
            raw_data_path=io_cfg["data_root"],
            result_root_path=str(ctx.run_dir),
            cell_type_col=columns["cell_type_col"],
            confidence_col=columns["confidence_col"],
            unknown_key=columns["unknown_key"],
            st_file=io_cfg["st_file"],
            sc_ref_file=io_cfg["sc_ref_file"],
            rec_graph_n_neighbors=int(cfg["graph"]["n_neighbors"]),
            rec_graph_exp_neighbor_num=int(cfg["graph"]["exp_neighbors"]),
            rec_graph_spatial_neighbor_num=int(cfg["graph"]["spatial_neighbors"]),
            rec_graph_method=str(cfg["graph"]["method"]),
            rec_graph_alpha=float(cfg["graph"]["alpha"]),
            rec_random_state=int(cfg["graph"]["random_state"]),
            rec_alpha=float(cfg["reconstruct"]["alpha"]),
            tacco_annotate_multi_center=tacco_annotate_cfg["multi_center"],
            tacco_annotate_lamb=tacco_annotate_cfg["lamb"],
            **_ot_runner_kwargs(cfg),
        )

        adata_sp = ctx.st_adata
        adata_sc = ctx.sc_ref_adata
        if adata_sp is None or adata_sc is None:
            raise RuntimeError("Application requires preloaded AnnData inputs")

        ctx.runner_config = conf
        ctx.st_adata = adata_sp
        ctx.sc_ref_adata = adata_sc
        ctx.runner = ScAppRunner(adata_sp, adata_sc, conf, ctx.logger)

    def global_anchoring(self, ctx) -> None:
        super().global_anchoring(ctx)
        # Keep the one GA result directly reachable for complete-Raw label
        # backfill. LR operates on subsets but must never re-run GA.
        ctx.st_adata = ctx.runner.st_adata
        ctx.artifacts["ga_spatial"] = ctx.runner.st_adata

    def solve_ot(self, ctx) -> None:
        sc_cfg = ctx.merged_config["sc"]
        cell_type_col = ctx.columns["cell_type_col"]
        sub_cell_type_col = ctx.columns["sub_cell_type_col"]
        resolutions = list(sc_cfg["resolutions"])
        select_res = sc_cfg.get("select_resolution")
        # Optional repairs of Local Refinement; the defaults keep the original behaviour and call signature.
        selection = str(sc_cfg.get("selection") or "align")
        min_donors = int(sc_cfg.get("min_donors") or 0)
        unrefined_types = str(sc_cfg.get("unrefined_types") or "skip")
        refinement_kwargs = {}
        if selection != "align":
            refinement_kwargs["selection"] = selection
        if min_donors > 0:
            refinement_kwargs["min_donors"] = min_donors

        selected = _optional_concrete_cell_type(sc_cfg.get("select_ct"))
        if selected is None:
            broad = ctx.runner.st_adata.obs[cell_type_col]
            actual_types = sorted(
                {
                    normalize_cell_type_label(str(value))
                    for value in broad.loc[valid_label_mask(broad)]
                }
            )
        else:
            actual_types = [selected]

        request = getattr(ctx, "application_config_metadata", {}).get("effective_request", {})
        rescue = request.get("output", {}).get("ist_ot", {}).get("soft_rescue", False)
        rescue_donors = {}
        spatial_outputs = []
        expression_outputs = []
        processed: list[str] = []
        skipped: list[dict[str, Any]] = []
        confidence_sources = {
            "global_anchoring": dict(ctx.runner.st_adata.uns.get("revise_confidence", {})),
            "local_refinement": {},
        }
        ctx.artifacts["confidence_sources"] = confidence_sources
        # Publish progress immediately so a failed eligible type or an
        # all-skipped sample still leaves inspectable reasons in the context.
        ctx.artifacts["processed_cell_types"] = processed
        ctx.artifacts["skipped_cell_types"] = skipped
        for cell_type in actual_types:
            reference_mask = (
                ctx.runner.sc_ref_adata.obs[cell_type_col] == cell_type
            )
            subtype_values = ctx.runner.sc_ref_adata.obs.loc[
                reference_mask, sub_cell_type_col
            ]
            valid_subtypes = subtype_values.loc[valid_label_mask(subtype_values)]
            subtype_count = int(valid_subtypes.nunique())
            spatial_count = int((ctx.runner.st_adata.obs[cell_type_col] == cell_type).sum())
            # The runner states how many spatial cells its refinement needs (the spatial graph takes six
            # neighbours per cell); a runner that states nothing has no minimum.
            minimum_cells = int(getattr(ctx.runner, "min_refinable_cells", 0) or 0)
            if (
                selected is None
                and unrefined_types == "single_cluster"
                and (subtype_count <= 1 or spatial_count < minimum_cells)
                and spatial_count > 0
                and int(reference_mask.sum()) > 0
            ):
                # The type cannot be refined, but it has donors: rebuild it as one cluster instead of leaving
                # its cells out of the reconstruction.
                sc_svc_spatial, sc_svc_expr = ctx.runner.single_cluster(cell_type, sub_cell_type_col)
                confidence_sources["local_refinement"][str(len(processed))] = {
                    "cell_type": cell_type,
                    "spatial": dict(sc_svc_spatial.uns.get("revise_confidence", {})),
                    "reference": {},
                }
                spatial_outputs.append(_namespace_clusters(sc_svc_spatial, cell_type))
                expression_outputs.append(_namespace_clusters(sc_svc_expr, cell_type))
                processed.append(cell_type)
                continue
            if selected is None and subtype_count <= 1:
                detail = {
                    "cell_type": cell_type,
                    "reason": "insufficient_valid_reference_subtypes",
                    "valid_subtype_count": subtype_count,
                }
                skipped.append(detail)
                ctx.logger.warning(
                    "[sc-SVC] skip broad type %r: Local Refinement requires "
                    "more than one valid %r label; got %s",
                    cell_type,
                    sub_cell_type_col,
                    subtype_count,
                )
                continue

            # The spatial graph of Local Refinement needs more than six cells of the type (squidpy
            # spatial_neighbors, n_neighs=6); a smaller type is skipped and recorded instead of failing the sample.
            if selected is None:
                if spatial_count < minimum_cells:
                    skipped.append({
                        "cell_type": cell_type,
                        "reason": "insufficient_spatial_cells",
                        "spatial_cell_count": spatial_count,
                        "valid_subtype_count": subtype_count,
                    })
                    ctx.logger.warning(
                        "[sc-SVC] skip broad type %r: only %s spatial cells", cell_type, spatial_count
                    )
                    continue

            sc_svc_spatial, sc_svc_expr = ctx.runner.local_refinement(
                cell_type,
                sub_cell_type_col,
                resolutions,
                select_res=select_res,
                **refinement_kwargs,
            )
            confidence_sources["local_refinement"][str(len(processed))] = {
                "cell_type": cell_type,
                "spatial": dict(sc_svc_spatial.uns.get("revise_confidence", {})),
                "reference": dict(sc_svc_expr.uns.get("revise_confidence", {})),
            }
            if rescue:
                from revise.application.ist_rescue import soft_candidates
                rescue_donors.update(soft_candidates(
                    sc_svc_spatial, sc_svc_expr, cell_type, namespace=selected is None
                ))
            if selected is None:
                sc_svc_spatial = _namespace_clusters(
                    sc_svc_spatial, cell_type
                )
                sc_svc_expr = _namespace_clusters(sc_svc_expr, cell_type)
            spatial_outputs.append(sc_svc_spatial)
            expression_outputs.append(sc_svc_expr)
            processed.append(cell_type)

        if skipped:
            ctx.logger.warning(
                "[sc-SVC] incomplete reconstruction: %s. Complete reference Level2 "
                "subgroups on the SC side, then rerun reconstruction.",
                "; ".join(f"{item['cell_type']} ({item['valid_subtype_count']} valid subtypes)"
                          for item in skipped),
            )
        if not processed:
            raise ValueError(
                "sc-SVC produced no eligible broad cell types for Local Refinement"
            )
        if selected is None:
            sc_svc_spatial = _concat_strict(
                spatial_outputs, role="spatial"
            )
            sc_svc_expr = _concat_strict(
                expression_outputs, role="expression"
            )
        else:
            sc_svc_spatial = spatial_outputs[0]
            sc_svc_expr = expression_outputs[0]

        if rescue:
            sc_svc_expr.uns["revise_soft_candidates"] = rescue_donors
        label_assignments = ctx.runner.st_adata.obs[[cell_type_col]].copy()
        label_assignments[sub_cell_type_col] = pd.Series(
            pd.NA, index=label_assignments.index, dtype="object"
        )
        label_assignments.loc[
            sc_svc_spatial.obs_names, sub_cell_type_col
        ] = sc_svc_spatial.obs[sub_cell_type_col].astype(object).to_numpy()

        ctx.record_local_refinement(True)
        ctx.artifacts["outputs"] = {
            "sc_svc_spatial": sc_svc_spatial,
            "sc_svc_expr": sc_svc_expr,
        }
        ctx.artifacts["selected_cell_type"] = selected
        ctx.artifacts["label_assignments"] = label_assignments
        records = getattr(ctx.runner, "refinement_records", None)
        if records:
            ctx.artifacts["local_refinement_records"] = dict(records)

    def finalize_svc(self, ctx) -> SVC:
        outputs = dict(ctx.artifacts.get("outputs", {}))
        return _build_svc(
            ctx,
            outputs,
            default_key="sc_svc_expr",
            expr=outputs.get("sc_svc_expr"),
            spatial=outputs.get("sc_svc_spatial"),
            extra_provenance={
                "selected_cell_type": ctx.artifacts.get("selected_cell_type"),
                "processed_cell_types": list(
                    ctx.artifacts.get("processed_cell_types", ())
                ),
                "skipped_cell_types": list(
                    ctx.artifacts.get("skipped_cell_types", ())
                ),
                **(
                    {"local_refinement_records": ctx.artifacts["local_refinement_records"]}
                    if "local_refinement_records" in ctx.artifacts else {}
                ),
            },
        )


class ScSvcSuperResolutionApplicationStrategy(RunnerBackedStrategy):
    strategy_id = "ScSvcSuperResolutionApplicationStrategy"

    def prepare_context(self, ctx) -> None:
        from revise.backend.runners.sc_svc_super_resolution_application import (
            ScSVCSuperResolution as ScSrAppRunner,
        )

        cfg = ctx.merged_config
        io_cfg = ctx.io
        columns = ctx.columns

        conf = ApplicationScSuperResolutionConf(
            sample_name=io_cfg["sample_name"],
            raw_data_path=io_cfg["data_root"],
            result_root_path=str(ctx.run_dir),
            cell_type_col=columns["cell_type_col"],
            confidence_col=columns["confidence_col"],
            unknown_key=columns["unknown_key"],
            st_file=io_cfg["st_file"],
            sc_ref_file=io_cfg["sc_ref_file"],
            rec_graph_n_neighbors=int(cfg["graph"]["n_neighbors"]),
            rec_graph_method=str(cfg["graph"]["method"]),
            rec_graph_alpha=float(cfg["graph"]["alpha"]),
            rec_graph_exp_neighbor_num=int(cfg["graph"]["exp_neighbors"]),
            rec_graph_spatial_neighbor_num=int(cfg["graph"]["spatial_neighbors"]),
            rec_alpha=float(cfg["reconstruct"]["alpha"]),
            rec_graph_agg_enabled=bool(cfg["sc"]["sr_graph_agg_enabled"]),
            svc_completeness=cfg["sc"]["svc_completeness"],
            sr_assignment_seed=_resolve_runtime_seed(ctx),
            local_refinement_strength=float(
                cfg["local_refinement"]["strength"]
            ),
            sst_out_of_spot=bool(cfg["sc"].get("sst_out_of_spot", False)),
            **_ot_runner_kwargs(cfg),
        )
        conf.pm_on_cell = getattr(ctx, "pm_on_cell", None)

        adata_st = ctx.st_adata
        adata_sc = ctx.sc_ref_adata
        if adata_st is None or adata_sc is None:
            raise RuntimeError("Application requires preloaded AnnData inputs")
        ctx.runner_config = conf
        ctx.st_adata = adata_st
        ctx.sc_ref_adata = adata_sc
        ctx.runner = ScSrAppRunner(adata_st, adata_sc, conf, ctx.logger)

    def solve_ot(self, ctx) -> None:
        cell_count = ctx.application_config_metadata.get("cell_count")

        def record_sr_allocation(evidence) -> None:
            record = dict(evidence)
            if cell_count is not None:
                record["cell_count"] = dict(cell_count)
            ctx.record_sr_allocation(record)

        ctx.runner_config.sr_allocation_callback = record_sr_allocation
        super().solve_ot(ctx)

    def finalize_svc(self, ctx) -> SVC:
        outputs = dict(getattr(ctx.runner, "svc", {}))
        default_key = "sc_svc_dec"
        if ctx.runner_config.rec_graph_agg_enabled and "sc_svc_dec_graphagg" in outputs:
            default_key = "sc_svc_dec_graphagg"
        return _build_svc(ctx, outputs, default_key=default_key)


class SpSvcBenchmarkSegStrategy(RunnerBackedStrategy):
    strategy_id = "SpSvcBenchmarkSegStrategy"

    def prepare_context(self, ctx) -> None:
        # Benchmark segmentation/bin2cell adapter:
        # route-level config is translated into runner dataclass contract.
        from revise.backend.runners.sp_svc_benchmark import SpSVC as SpBenchmarkRunner

        cfg = ctx.merged_config
        io_cfg = ctx.io
        columns = ctx.columns
        case_subdir = benchmark_case_leaf(ctx.runtime.get("confounding"), io_cfg)

        conf = BenchmarkSegConf(
            sample_name=io_cfg["sample_name"],
            raw_data_path=io_cfg["data_root"],
            result_root_path=str(io_cfg["output_root"]),
            cell_type_col=columns["cell_type_col"],
            confidence_col=columns["confidence_col"],
            unknown_key=columns["unknown_key"],
            st_file=io_cfg["st_file"],
            gt_svc_file=io_cfg["gt_svc_file"],
            sc_ref_file=io_cfg["sc_ref_file"],
            seg_method=io_cfg["seg_method"],
            case_subdir=case_subdir,
            rec_graph_n_neighbors=int(cfg["graph"]["n_neighbors"]),
            rec_graph_exp_neighbor_num=int(cfg["graph"]["exp_neighbors"]),
            rec_graph_spatial_neighbor_num=int(cfg["graph"]["spatial_neighbors"]),
            rec_graph_method=str(cfg["graph"]["method"]),
            rec_graph_alpha=float(cfg["graph"]["alpha"]),
            rec_alpha=float(cfg["reconstruct"]["alpha"]),
            dropout_total_counts=int(cfg["benchmark"]["dropout_total_counts"]),
            swapping_total_counts=int(cfg["benchmark"]["swapping_total_counts"]),
            lower_ts=float(cfg["benchmark"]["lower_ts"]),
            upper_ts=float(cfg["benchmark"]["upper_ts"]),
            local_refinement_strength=float(
                cfg["local_refinement"]["strength"]
            ),
            **_ot_runner_kwargs(cfg),
        )
        os.makedirs(conf.result_dir, exist_ok=True)

        input_service = _input_service(ctx)
        adata_st = input_service.read_st_adata(
            _input_path(ctx, "st")
        )
        adata_real = input_service.read_real_adata(
            _input_path(ctx, "gt")
        )
        adata_sc = input_service.read_sc_ref_adata(
            _input_path(ctx, "sc_ref")
        )
        adata_st, adata_sc, adata_real = preprocess_data(
            str(ctx.runtime["confounding"]),
            adata_st,
            adata_sc,
            adata_real,
            conf,
            sample_size=io_cfg.get("sample_size"),
            sample_seed=_resolve_sample_seed(ctx),
            logger=ctx.logger,
        )

        ctx.runner_config = conf
        ctx.st_adata = adata_st
        ctx.real_st_adata = adata_real
        ctx.sc_ref_adata = adata_sc
        ctx.runner = SpBenchmarkRunner(adata_st, adata_sc, conf, adata_real, ctx.logger)

    def finalize_svc(self, ctx) -> SVC:
        outputs = dict(getattr(ctx.runner, "svc", {}))
        return _build_svc(ctx, outputs, default_key="sp_svc")


class ScSvcSrBenchmarkStrategy(RunnerBackedStrategy):
    strategy_id = "ScSvcSrBenchmarkStrategy"

    def prepare_context(self, ctx) -> None:
        from revise.backend.runners.sc_svc_sr_benchmark import ScSVCSr as ScSrBenchmarkRunner

        cfg = ctx.merged_config
        io_cfg = ctx.io
        columns = ctx.columns
        case_subdir = benchmark_case_leaf(ctx.runtime.get("confounding"), io_cfg)

        conf = BenchmarkSrConf(
            sample_name=io_cfg["sample_name"],
            raw_data_path=io_cfg["data_root"],
            result_root_path=str(io_cfg["output_root"]),
            cell_type_col=columns["cell_type_col"],
            confidence_col=columns["confidence_col"],
            unknown_key=columns["unknown_key"],
            st_file=io_cfg["st_file"],
            gt_svc_file=io_cfg["gt_svc_file"],
            sc_ref_file=io_cfg["sc_ref_file"],
            spot_size=int(io_cfg["spot_size"]),
            case_subdir=case_subdir,
            svc_completeness=cfg["sc"]["svc_completeness"],
            sr_assignment_seed=_resolve_runtime_seed(ctx),
            rec_graph_n_neighbors=int(cfg["graph"]["n_neighbors"]),
            rec_graph_exp_neighbor_num=int(cfg["graph"]["exp_neighbors"]),
            rec_graph_spatial_neighbor_num=int(cfg["graph"]["spatial_neighbors"]),
            rec_graph_method=str(cfg["graph"]["method"]),
            rec_graph_alpha=float(cfg["graph"]["alpha"]),
            rec_alpha=float(cfg["reconstruct"]["alpha"]),
            rec_graph_agg_enabled=bool(cfg["sc"]["sr_graph_agg_enabled"]),
            rec_graph_agg_low_conf_only=bool(cfg["sc"]["sr_graph_agg_low_conf_only"]),
            rec_graph_agg_low_conf_quantile=float(cfg["sc"]["sr_graph_agg_low_conf_quantile"]),
            rec_graph_agg_anchor_only=bool(cfg["sc"]["sr_graph_agg_anchor_only"]),
            rec_graph_agg_anchor_high_conf_quantile=float(cfg["sc"]["sr_graph_agg_anchor_high_conf_quantile"]),
            rec_graph_agg_confidence_mode=str(cfg["sc"]["sr_graph_agg_confidence_mode"]),
            rec_graph_agg_conf_weighted_alpha=bool(cfg["sc"]["sr_graph_agg_conf_weighted_alpha"]),
            rec_graph_agg_conf_alpha_min=float(cfg["sc"]["sr_graph_agg_conf_alpha_min"]),
            rec_graph_agg_conf_alpha_max=float(cfg["sc"]["sr_graph_agg_conf_alpha_max"]),
            rec_graph_agg_conf_alpha_power=float(cfg["sc"]["sr_graph_agg_conf_alpha_power"]),
            local_refinement_strength=float(
                cfg["local_refinement"]["strength"]
            ),
            **_ot_runner_kwargs(cfg),
        )
        conf.pm_on_cell = getattr(ctx, "pm_on_cell", None)
        os.makedirs(conf.result_dir, exist_ok=True)

        input_service = _input_service(ctx)
        adata_st = input_service.read_st_adata(
            _input_path(ctx, "st")
        )
        adata_real = input_service.read_real_adata(
            _input_path(ctx, "gt")
        )
        adata_sc = input_service.read_sc_ref_adata(
            _input_path(ctx, "sc_ref")
        )
        adata_st, adata_sc, adata_real = preprocess_data(
            str(ctx.runtime["confounding"]),
            adata_st,
            adata_sc,
            adata_real,
            conf,
            sample_size=io_cfg.get("sample_size"),
            sample_seed=_resolve_sample_seed(ctx),
            logger=ctx.logger,
        )

        ctx.runner_config = conf
        ctx.st_adata = adata_st
        ctx.real_st_adata = adata_real
        ctx.sc_ref_adata = adata_sc
        ctx.runner = ScSrBenchmarkRunner(adata_st, adata_sc, conf, adata_real, ctx.logger)

    def solve_ot(self, ctx) -> None:
        ctx.runner_config.sr_allocation_callback = ctx.record_sr_allocation
        super().solve_ot(ctx)

    def finalize_svc(self, ctx) -> SVC:
        outputs = dict(getattr(ctx.runner, "svc", {}))
        default_key = "sc_svc_dec"
        if ctx.runner_config.rec_graph_agg_enabled and "sc_svc_dec_graphagg" in outputs:
            default_key = "sc_svc_dec_graphagg"
        return _build_svc(ctx, outputs, default_key=default_key)


class ScSvcImputeBenchmarkStrategy(RunnerBackedStrategy):
    strategy_id = "ScSvcImputeBenchmarkStrategy"

    def prepare_context(self, ctx) -> None:
        from revise.backend.runners.sc_svc_impute_benchmark import ScSVCImpute as ScImputeBenchmarkRunner

        _install_safe_topology_patch()

        cfg = ctx.merged_config
        io_cfg = ctx.io
        columns = ctx.columns
        case_subdir = benchmark_case_leaf(ctx.runtime.get("confounding"), io_cfg)

        conf = BenchmarkImputeConf(
            sample_name=io_cfg["sample_name"],
            raw_data_path=io_cfg["data_root"],
            result_root_path=str(io_cfg["output_root"]),
            cell_type_col=columns["cell_type_col"],
            confidence_col=columns["confidence_col"],
            unknown_key=columns["unknown_key"],
            st_file=io_cfg["st_file"],
            gt_svc_file=io_cfg["gt_svc_file"],
            sc_ref_file=io_cfg["sc_ref_file"],
            case_subdir=case_subdir,
            prep_min_cells=int(cfg["preprocess"]["st_min_cells"]),
            prep_min_counts=int(cfg["preprocess"]["st_min_transcripts"]),
            rec_graph_preprocess=bool(cfg["impute"]["graph_preprocess"]),
            rec_graph_n_pcs=int(cfg["impute"]["graph_n_pcs"]),
            rec_graph_n_neighbors=int(cfg["graph"]["n_neighbors"]),
            rec_merge_subcluster_method=str(cfg["impute"]["merge_subcluster_method"]),
            rec_subcluster_resolution=int(cfg["impute"]["subcluster_resolution"]),
            rec_in_panel_subcluster_resolution=(
                None
                if cfg["impute"]["in_panel_subcluster_resolution"] is None
                else int(cfg["impute"]["in_panel_subcluster_resolution"])
            ),
            rec_impute_prune_flag=bool(cfg["impute"]["prune"]),
            rec_impute_n_neighbors=int(cfg["impute"]["n_neighbors"]),
            rec_impute_method=str(cfg["impute"]["method"]),
            **_ot_runner_kwargs(cfg, impute=True),
        )
        os.makedirs(conf.result_dir, exist_ok=True)

        input_service = _input_service(ctx)
        adata_st = input_service.read_st_adata(
            _input_path(ctx, "st")
        )
        adata_real = input_service.read_real_adata(
            _input_path(ctx, "gt")
        )
        adata_sc = input_service.read_sc_ref_adata(
            _input_path(ctx, "sc_ref")
        )
        adata_st, adata_sc, adata_real = preprocess_data(
            str(ctx.runtime["confounding"]),
            adata_st,
            adata_sc,
            adata_real,
            conf,
            sample_size=io_cfg.get("sample_size"),
            sample_seed=_resolve_sample_seed(ctx),
            logger=ctx.logger,
        )

        ctx.runner_config = conf
        ctx.st_adata = adata_st
        ctx.real_st_adata = adata_real
        ctx.sc_ref_adata = adata_sc
        ctx.runner = ScImputeBenchmarkRunner(adata_st, adata_sc, conf, adata_real, ctx.logger)

    def finalize_svc(self, ctx) -> SVC:
        outputs = dict(getattr(ctx.runner, "svc", {}))
        preferred = "sc_svc_impute_in_panel" if "sc_svc_impute_in_panel" in outputs else None
        return _build_svc(ctx, outputs, default_key=preferred)
