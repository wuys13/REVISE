import numpy as np
import pandas as pd
import scanpy as sc

from revise.application.preprocess import valid_label_mask

from revise.backend.runners.application_svc import ApplicationSVC
from revise.backend.kernels import GraphClusterKernel as GraphCluster
from revise.backend.kernels import LocalAnchoringKernel as LocalAnchoring
from revise.analysis.bio import get_degs
from revise.analysis.bio import conclusions_write
from revise.analysis.bio import plot_volcano


"""
The sc-SVC application is organized into two classes:
1. ScSVC: reconstructs sc-SVC. `local_refinement` returns a cell-type-specific sc-SVC,
   including `sc_SVC_adata_spatial` and `sc_SVC_adata_expr` for that cell type (h5ad format).
2. ScSVCAnalysis: performs downstream bioinformatics analyses based on
   `sc_SVC_adata_spatial` and `sc_SVC_adata_expr`.
"""


class ScSVC(ApplicationSVC):
    """
    sc-SVC class for application usage.
    
    This class handles single-cell resolution spatial transcriptomics data,
    filtering cells and genes based on transcript counts and preparing
    data for downstream annotation and reconstruction.
    """
    @property
    def min_refinable_cells(self):
        """Spatial cells a type needs for refinement, as stated by the clustering function in use."""
        return int(getattr(self.graph_cluster.run, "min_cells", 0) or 0)

    def __init__(self, st_adata, sc_ref_adata, config, logger):
        super().__init__(st_adata, sc_ref_adata, config, None, logger)
        self._adata_validate()
        self.sc_ref_adata_raw = self.sc_ref_adata.copy()
        self.graph_cluster = GraphCluster(self.config, self.logger)
        self.local_annotate_method = LocalAnchoring(self.config, self.logger)
        self.cluster_col = "SVC_cluster"
        # One record per refined type: how the clusters were chosen and what was merged.
        self.refinement_records = {}

    def local_refinement(self, select_ct, sub_cell_type_col, resolutions, select_res=None,
                         selection="align", min_donors=0):

        cell_type_col = self.config.cell_type_col
        ct_adata_sp = self.st_adata[
            self.st_adata.obs[cell_type_col] == select_ct
        ].copy()
        ct_adata_sc = self.sc_ref_adata[
            self.sc_ref_adata.obs[cell_type_col] == select_ct
        ].copy()
        if ct_adata_sc.n_obs == 0:
            raise ValueError(
                f"Selected cell type {select_ct!r} has no reference cells"
            )
        if sub_cell_type_col not in ct_adata_sc.obs:
            raise KeyError(
                f"Missing required subtype column {sub_cell_type_col!r} in reference"
            )
        ct_adata_sc = ct_adata_sc[
            valid_label_mask(ct_adata_sc.obs[sub_cell_type_col]), :
        ].copy()
        subtype_count = int(ct_adata_sc.obs[sub_cell_type_col].nunique())
        if subtype_count == 0:
            raise ValueError(
                f"Selected cell type {select_ct!r} has no valid "
                f"{sub_cell_type_col!r} labels for local refinement"
            )
        if ct_adata_sp.n_obs < 2:
            raise ValueError(
                "Graph clustering requires at least two spatial cells"
            )
        annotate_kwargs = dict(self.config.__dict__)
        annotate_kwargs["cell_type_col"] = sub_cell_type_col
        ct_adata_sp = self.local_annotate_method.run(ct_adata_sp, ct_adata_sc, **annotate_kwargs)
        from revise.backend.ops.refinement_support import (
            RESOLUTION_SELECTIONS, merge_unsupported_clusters, select_by_align_gain,
        )
        if selection not in RESOLUTION_SELECTIONS:
            raise ValueError(f"selection must be one of {RESOLUTION_SELECTIONS}, not {selection!r}")
        sc_SVC_adata, _merge_df, best_res = self.graph_cluster.run(
            ct_adata_sp,
            resolutions,
            sub_cell_type_col,
        )
        if selection == "align_gain":
            best_res, _merge_df = select_by_align_gain(
                sc_SVC_adata, sub_cell_type_col, resolutions, seed=int(self.config.rec_random_state)
            )
        if select_res is None:
            self.logger.info(f"User does not input select_res, use best_res {best_res} based on spatial alignment score")
            select_res = best_res
        else:
            self.logger.info(f"Use resolution {select_res} from user input")

        if select_res is None:
            # align_gain found no resolution that beats a random split: the type stays one cluster.
            sc_SVC_adata.obs[self.cluster_col] = pd.Categorical(["0"] * sc_SVC_adata.n_obs)
            sp_cluster_num = 1
            self.logger.info("no resolution gains over a random split; the type stays one cluster")
        else:
            sc_SVC_adata.obs[self.cluster_col] = sc_SVC_adata.obs[f'leiden_{select_res}'].astype('category')
            sp_cluster_num = int(
                sc_SVC_adata.obs[f"leiden_{select_res}"].nunique()
            )
            self.logger.info(f"resolution {select_res} got cluster number {sp_cluster_num}")

        annotate_kwargs = dict(self.config.__dict__)
        annotate_kwargs["cell_type_col"] = self.cluster_col
        ct_adata_sc = self.local_annotate_method.run(ct_adata_sc, sc_SVC_adata, **annotate_kwargs)
        merged = {}
        if min_donors > 0:
            sc_SVC_adata, ct_adata_sc, merged = merge_unsupported_clusters(
                sc_SVC_adata, ct_adata_sc, self.cluster_col, int(min_donors)
            )
            if merged:
                self.logger.info(
                    f"merged {len(merged)} of {sp_cluster_num} clusters with fewer than {min_donors} donors"
                )
        if selection != "align" or min_donors > 0:
            donors = ct_adata_sc.obs[self.cluster_col].astype(str).value_counts()
            cells = sc_SVC_adata.obs[self.cluster_col].astype(str).value_counts()
            self.refinement_records[str(select_ct)] = {
                "selection": selection,
                "resolution": None if select_res is None else float(select_res),
                "clusters_selected": sp_cluster_num,
                "clusters": int(cells.size),
                "min_donors": int(min_donors),
                "merged": {str(key): str(value) for key, value in merged.items()},
                "cells": {str(key): int(value) for key, value in cells.items()},
                "donors": {str(key): int(donors.get(key, 0)) for key in cells.index},
                "scores": {
                    str(column): [None if pd.isna(v) else float(v) for v in _merge_df[column]]
                    for column in _merge_df.columns
                } if hasattr(_merge_df, "columns") else {},
            }
        return sc_SVC_adata, ct_adata_sc

    def single_cluster(self, select_ct, sub_cell_type_col):
        """Carriers of a type that cannot be refined: one cluster, every reference cell of the type a donor."""
        cell_type_col = self.config.cell_type_col
        spatial = self.st_adata[self.st_adata.obs[cell_type_col] == select_ct].copy()
        reference = self.sc_ref_adata[self.sc_ref_adata.obs[cell_type_col] == select_ct].copy()
        if spatial.n_obs == 0 or reference.n_obs == 0:
            raise ValueError(f"Cell type {select_ct!r} needs spatial and reference cells")
        subtypes = (
            reference.obs.loc[valid_label_mask(reference.obs[sub_cell_type_col]), sub_cell_type_col]
            if sub_cell_type_col in reference.obs else pd.Series(dtype=object)
        )
        # The one valid subtype of the reference, when there is exactly one; otherwise the type has none.
        subtype = subtypes.iloc[0] if subtypes.nunique() == 1 else None
        spatial.obs[sub_cell_type_col] = pd.Categorical([subtype] * spatial.n_obs)
        for adata in (spatial, reference):
            adata.obs[self.cluster_col] = pd.Categorical(["0"] * adata.n_obs)
        reference.obsm[self.cluster_col] = pd.DataFrame({"0": np.ones(reference.n_obs)}, index=reference.obs_names)
        self.refinement_records[str(select_ct)] = {
            "selection": "single_cluster", "resolution": None, "clusters_selected": 1, "clusters": 1,
            "min_donors": 0, "merged": {}, "cells": {"0": int(spatial.n_obs)}, "donors": {"0": int(reference.n_obs)},
            "scores": {},
        }
        return spatial, reference


class ScSVCAnalysis:
    def __init__(self, sc_SVC_adata_spatial, sc_SVC_adata_expr, cluster_col):
        self.sc_SVC_adata_spatial = sc_SVC_adata_spatial
        self.sc_SVC_adata_expr = sc_SVC_adata_expr
        self.cluster_col = cluster_col
        self.sc_SVC_degs = get_degs(self.sc_SVC_adata_expr, groupby=self.cluster_col, method='t-test', fc_threshold=None)
        # self.sc_SVC_degs.to_csv(f"{self.config.result_root_path}/degs_all.csv")

    def get_cm_df(self, sub_cell_type_col):
        grouped = self.sc_SVC_adata_expr.obs.groupby([self.cluster_col, sub_cell_type_col]).size()
        cm_df = grouped.unstack(fill_value=0)
        return cm_df

    def get_svc_degs(self, target_cluster=None, fc_threshold=None):
        if not target_cluster:
            return get_degs(self.sc_SVC_adata_expr, groupby=self.cluster_col, method='t-test', fc_threshold=fc_threshold)
        else:
            assert isinstance(target_cluster, (list, tuple, set)), f"target_cluster {target_cluster} should be a list, tuple, or set"
            assert len(target_cluster) > 0, "target_cluster should not be empty"
            select_adata = self.sc_SVC_adata_expr[self.sc_SVC_adata_expr.obs[self.cluster_col].isin(target_cluster)]
            return get_degs(select_adata, groupby=self.cluster_col, method='t-test', fc_threshold=fc_threshold)

    def get_dot_plot(self, cluster_nums, marker_dict, normalize=False):
        if cluster_nums is None:
            print("Using all clusters")
            cluster_nums = self.sc_SVC_adata_expr.obs['SVC_cluster'].cat.categories.tolist()
        assert isinstance(cluster_nums, (list, tuple, set)), f"target_cluster {cluster_nums} should be a list, tuple, or set"
        assert len(cluster_nums) > 0, "target_cluster should not be empty"
        select_adata = self.sc_SVC_adata_expr[self.sc_SVC_adata_expr.obs[self.cluster_col].isin(cluster_nums)]
        select_adata = select_adata.copy()
        if normalize:
            sc.pp.normalize_total(select_adata, target_sum=1e4)
            sc.pp.log1p(select_adata)
        sc.pl.dotplot(select_adata, marker_dict, groupby=self.cluster_col, dendrogram=False)

    def get_violin_plot(self, cluster_nums, normalize=False):
        if cluster_nums is None:
            print("Using all clusters")
            cluster_nums = self.sc_SVC_adata_expr.obs['SVC_cluster'].cat.categories.tolist()
        assert isinstance(cluster_nums, (list, tuple, set)), f"target_cluster {cluster_nums} should be a list, tuple, or set"
        assert len(cluster_nums) > 0, "target_cluster should not be empty"
        select_adata = self.sc_SVC_adata_expr[self.sc_SVC_adata_expr.obs[self.cluster_col].isin(cluster_nums)]
        if normalize:
            sc.pp.normalize_total(select_adata, target_sum=1e4)
            sc.pp.log1p(select_adata)
        sc.pl.violin(select_adata, "LPL", groupby=self.cluster_col)
    
    def get_pathway_conclusion(
        self,
        cluster_nums,
        fc_threshold,
        pathway_num,
        gene_num,
        geneset_file=["MSigDB_Hallmark_2020", "KEGG_2021_Human", "GO_Biological_Process_2025"],
        normalize=False
    ):
        if cluster_nums is None:
            print("Using all clusters")
            cluster_nums = self.sc_SVC_adata_expr.obs['SVC_cluster'].cat.categories.tolist()
        if len(geneset_file) == 0:
            raise NotImplementedError("Got empty geneset_file!")
        select_adata = self.sc_SVC_adata_expr[self.sc_SVC_adata_expr.obs['SVC_cluster'].isin(cluster_nums)]
        if normalize:
            sc.pp.normalize_total(select_adata, target_sum=1e4)
            sc.pp.log1p(select_adata)
        deg_df = self.get_svc_degs(cluster_nums, fc_threshold)
        all_pathway = conclusions_write(
            deg_df, geneset_file, gene_num=gene_num, pathway_num=pathway_num,
            print_flag=True, conclusion_file_name=None
        )
        return all_pathway

    def get_volcano_plot(self, cluster_nums, target_group, replace_cols=None, fc_threshold=None, log_fold_changes=10, logfc_threshold=1, padj_threshold=1e-6, top_k=10):
        indices = self.sc_SVC_adata_expr.obs['SVC_cluster'].isin(cluster_nums)
        select_adata = self.sc_SVC_adata_expr[indices, :]
        if replace_cols is not None:
            select_adata.obs['SVC_cluster'].replace(replace_cols, inplace=True)

        select_deg_df = get_degs(select_adata, groupby='SVC_cluster', method='t-test', fc_threshold=fc_threshold)
        select_deg_df = select_deg_df[select_deg_df['group'] == target_group]
        select_deg_df.reset_index(drop = True, inplace = True)
        select_deg_df = select_deg_df[select_deg_df['logfoldchanges'].abs() <= log_fold_changes]

        plot_volcano(select_deg_df, logfc_threshold=logfc_threshold, padj_threshold=padj_threshold, top_k=top_k, save_file_name=None)
        return select_deg_df
