"""Local Refinement repairs: chance-corrected resolution choice, donor support, types that cannot be refined."""
import logging
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from revise.backend.ops.refinement_support import (
    MIN_ALIGN_GAIN,
    align_gain,
    merge_unsupported_clusters,
    select_by_align_gain,
)


def _scored(n=600, seed=0):
    """Two real subtypes; `leiden_0.3` finds them, `leiden_0.8` also cuts each into six at random."""
    rng = np.random.default_rng(seed)
    truth = np.repeat([0, 1], n // 2)
    soft = pd.DataFrame(np.where(truth[:, None] == np.arange(2)[None, :], 0.9, 0.1), columns=["s0", "s1"],
                        index=[f"c{i}" for i in range(n)])
    adata = AnnData(np.ones((n, 2)), obs=pd.DataFrame(index=soft.index))
    adata.obsm["Level2"] = soft
    adata.obs["leiden_0.3"] = pd.Categorical(truth.astype(str))
    adata.obs["leiden_0.8"] = pd.Categorical(np.char.add(truth.astype(str), rng.integers(0, 6, n).astype(str)))
    adata.obs["leiden_0.1"] = pd.Categorical(["0"] * n)
    adata.obs["noise_0.8"] = rng.integers(0, 12, n).astype(str)
    return adata


def test_align_score_cannot_fall_with_finer_clusters_but_its_gain_can():
    adata = _scored()
    coarse = align_gain(adata.obsm["Level2"], adata.obs["leiden_0.3"])
    fine = align_gain(adata.obsm["Level2"], adata.obs["leiden_0.8"])
    assert fine[0] >= coarse[0] - 1e-12                      # the plain score would keep the finer partition
    assert coarse[0] - coarse[1] > fine[0] - fine[1]         # the gain prefers the two real groups
    assert coarse[0] > coarse[2]                             # and the real split beats every permutation
    noise = align_gain(adata.obsm["Level2"], adata.obs["noise_0.8"])
    assert noise[0] - noise[1] < 0.03                        # a random split scores about what its permutations do
    assert align_gain(adata.obsm["Level2"], adata.obs["leiden_0.1"]) == pytest.approx((0.5, 0.5, 0.5))


def test_selection_by_gain_takes_the_real_split_ties_low_and_can_refuse_to_split():
    adata = _scored()
    best, table = select_by_align_gain(adata, "Level2", [0.1, 0.3, 0.8])
    assert best == 0.3 and table["cluster_num"].tolist() == [1, 2, 12]
    adata.obs["leiden_0.5"] = adata.obs["leiden_0.3"]
    assert select_by_align_gain(adata, "Level2", [0.5, 0.3])[0] == 0.3
    adata.obs["leiden_0.6"] = adata.obs["noise_0.8"]
    adata.obs["leiden_0.7"] = adata.obs["noise_0.8"]
    best, table = select_by_align_gain(adata, "Level2", [0.6, 0.7])
    assert best is None and not table["supported"].any()
    assert MIN_ALIGN_GAIN > 0


def _carriers():
    """Spatial clusters a, b, c, d. Reference cells went to a (30) and b (25); c got 2 and d none."""
    genes = [f"g{i}" for i in range(4)]
    profile = {"a": [9, 1, 0, 0], "b": [0, 0, 9, 1], "c": [8, 2, 0, 0], "d": [0, 0, 8, 2]}
    labels = ["a"] * 6 + ["b"] * 6 + ["c"] * 5 + ["d"] * 4
    spatial = AnnData(np.array([profile[k] for k in labels], dtype=float),
                      obs=pd.DataFrame({"SVC_cluster": pd.Categorical(labels)}, index=[f"s{i}" for i in range(21)]),
                      var=pd.DataFrame(index=genes))
    donors = ["a"] * 30 + ["b"] * 25 + ["c"] * 2
    reference = AnnData(np.ones((57, 4)), obs=pd.DataFrame({"SVC_cluster": pd.Categorical(donors)},
                                                            index=[f"r{i}" for i in range(57)]),
                        var=pd.DataFrame(index=genes))
    posterior = pd.DataFrame(0.05, index=reference.obs_names, columns=["a", "b", "c", "d"])
    for i, k in enumerate(donors):
        posterior.iloc[i, posterior.columns.get_loc(k)] = 0.85
    reference.obsm["SVC_cluster"] = posterior
    return spatial, reference


def test_clusters_without_enough_donors_join_the_closest_supported_cluster():
    spatial, reference = _carriers()
    merged_spatial, merged_reference, mapping = merge_unsupported_clusters(spatial, reference, "SVC_cluster", 10)
    assert mapping == {"c": "a", "d": "b"}                  # by the mean spatial profile, not by size
    assert merged_spatial.obs["SVC_cluster"].value_counts().to_dict() == {"a": 11, "b": 10}
    assert merged_reference.obs["SVC_cluster"].value_counts().to_dict() == {"a": 32, "b": 25}
    assert merged_spatial.obs_names.equals(spatial.obs_names) and merged_reference.n_obs == reference.n_obs
    posterior = merged_reference.obsm["SVC_cluster"]
    assert list(posterior.columns) == ["a", "b"]
    assert np.allclose(posterior.sum(axis=1), reference.obsm["SVC_cluster"].sum(axis=1))
    # the inputs are left as they were
    assert spatial.obs["SVC_cluster"].nunique() == 4 and list(reference.obsm["SVC_cluster"].columns) == list("abcd")


def test_support_threshold_edges():
    spatial, reference = _carriers()
    same_spatial, same_reference, mapping = merge_unsupported_clusters(spatial, reference, "SVC_cluster", 0)
    assert mapping == {} and same_spatial is spatial and same_reference is reference
    assert merge_unsupported_clusters(spatial, reference, "SVC_cluster", 1)[2] == {"d": "b"}
    # no cluster reaches the threshold: one cluster, named after the one with the most donors
    one_spatial, one_reference, mapping = merge_unsupported_clusters(spatial, reference, "SVC_cluster", 1000)
    assert set(mapping) == {"b", "c", "d"} and set(mapping.values()) == {"a"}
    assert one_spatial.obs["SVC_cluster"].unique().tolist() == ["a"] and one_reference.obs["SVC_cluster"].nunique() == 1


def _runner(st, reference, graph, annotate):
    from revise.backend.runners.sc_svc_application import ScSVC

    runner = object.__new__(ScSVC)
    runner.config = SimpleNamespace(cell_type_col="Level1", rec_random_state=0)
    runner.st_adata, runner.sc_ref_adata = st, reference
    runner.graph_cluster = SimpleNamespace(run=graph)
    runner.local_annotate_method = SimpleNamespace(run=annotate)
    runner.cluster_col = "SVC_cluster"
    runner.logger = logging.getLogger("test-refinement-support")
    runner.refinement_records = {}
    return runner


def _type_inputs():
    scored = _scored(60)
    st = AnnData(np.ones((60, 3)), obs=pd.DataFrame({"Level1": "T"}, index=scored.obs_names),
                 var=pd.DataFrame(index=["g0", "g1", "g2"]))
    reference = AnnData(np.ones((40, 3)), obs=pd.DataFrame(
        {"Level1": "T", "Level2": ["s0", "s1"] * 20}, index=[f"r{i}" for i in range(40)]),
        var=pd.DataFrame(index=["g0", "g1", "g2"]))

    def graph(adata, resolutions, label):
        out = adata.copy()
        for res in resolutions:
            out.obs[f"leiden_{res}"] = scored.obs["noise_0.8" if res > 0.5 else "leiden_0.3"].to_numpy()
        return out, pd.DataFrame({"resolution": resolutions, "align_score": [0.9] * len(resolutions)}), resolutions[-1]

    def annotate(target, source, **kwargs):
        target = target.copy()
        column = kwargs["cell_type_col"]
        if column == "Level2":                              # spatial cells against the reference subtypes
            target.obsm["Level2"] = scored.obsm["Level2"].copy()
            target.obs["Level2"] = scored.obsm["Level2"].idxmax(axis=1).to_numpy()
        else:                                               # reference cells against the spatial clusters
            clusters = sorted(source.obs[column].astype(str).unique())
            target.obs[column] = pd.Categorical([clusters[0]] * target.n_obs, categories=clusters)
            target.obsm[column] = pd.DataFrame(1.0 / len(clusters), index=target.obs_names, columns=clusters)
        return target

    return st, reference, graph, annotate


def test_runner_default_call_is_unchanged_and_records_nothing():
    st, reference, graph, annotate = _type_inputs()
    runner = _runner(st, reference, graph, annotate)
    spatial, expression = runner.local_refinement("T", "Level2", [0.3, 0.8])
    assert spatial.obs["SVC_cluster"].nunique() == 12        # the kernel's own choice (its last resolution)
    assert runner.refinement_records == {}


def test_runner_gain_selection_and_donor_support():
    st, reference, graph, annotate = _type_inputs()
    runner = _runner(st, reference, graph, annotate)
    spatial, expression = runner.local_refinement("T", "Level2", [0.3, 0.8], selection="align_gain", min_donors=5)
    record = runner.refinement_records["T"]
    assert record["resolution"] == 0.3 and record["clusters_selected"] == 2
    # every donor was assigned to the first cluster, so the second one has none and is merged into it
    assert record["merged"] == {"1": "0"} and record["clusters"] == 1
    assert spatial.obs["SVC_cluster"].unique().tolist() == ["0"] and spatial.n_obs == 60
    assert expression.obs["SVC_cluster"].unique().tolist() == ["0"] and expression.n_obs == 40
    assert record["cells"] == {"0": 60} and record["donors"] == {"0": 40}

    runner = _runner(st, reference, graph, annotate)
    spatial, _ = runner.local_refinement("T", "Level2", [0.6, 0.8], selection="align_gain")
    assert runner.refinement_records["T"]["resolution"] is None          # only random splits on offer
    assert spatial.obs["SVC_cluster"].unique().tolist() == ["0"]
    with pytest.raises(ValueError, match="selection"):
        runner.local_refinement("T", "Level2", [0.3], selection="best")


def test_single_cluster_carriers_for_a_type_that_cannot_be_refined():
    st, reference, graph, annotate = _type_inputs()
    reference.obs["Level2"] = "only"
    runner = _runner(st, reference, graph, annotate)
    spatial, expression = runner.single_cluster("T", "Level2")
    assert spatial.n_obs == 60 and expression.n_obs == 40
    assert spatial.obs["SVC_cluster"].unique().tolist() == ["0"] and spatial.obs["Level2"].unique().tolist() == ["only"]
    assert list(expression.obsm["SVC_cluster"].columns) == ["0"]
    assert runner.refinement_records["T"]["selection"] == "single_cluster"
    reference.obs["Level2"] = None
    spatial, _ = _runner(st, reference, graph, annotate).single_cluster("T", "Level2")
    assert spatial.obs["Level2"].isna().all()


def test_adapter_rebuilds_unrefinable_types_as_one_cluster_only_when_asked():
    from revise.backend import adapters

    genes = ["g0", "g1"]
    st = AnnData(np.ones((5, 2)), obs=pd.DataFrame({"Level1": ["A", "A", "C", "C", "U"]},
                                                    index=["a1", "a2", "c1", "c2", "u1"]), var=pd.DataFrame(index=genes))
    reference = AnnData(np.ones((5, 2)), obs=pd.DataFrame(
        {"Level1": ["A", "A", "C", "C", "C"], "Level2": ["A1", "A2", "C1", "C1", "C1"]},
        index=["ar1", "ar2", "cr1", "cr2", "cr3"]), var=pd.DataFrame(index=genes))
    real = _runner(st, reference, None, None)
    calls = []

    def local_refinement(cell_type, sub, resolutions, select_res=None, **kwargs):
        calls.append((cell_type, kwargs))
        spatial = st[st.obs["Level1"] == cell_type].copy()
        spatial.obs["Level2"] = pd.Categorical(["A1", "A2"])
        spatial.obs["SVC_cluster"] = pd.Categorical(["0", "1"])
        expression = reference[reference.obs["Level1"] == cell_type].copy()
        expression.obs["SVC_cluster"] = pd.Categorical(["0", "1"])
        expression.obsm["SVC_cluster"] = pd.DataFrame(np.eye(2), index=expression.obs_names, columns=["0", "1"])
        return spatial, expression

    def solve(sc):
        ctx = SimpleNamespace(
            merged_config={"sc": {"select_ct": None, "resolutions": [0.5], "select_resolution": None, **sc}},
            columns={"cell_type_col": "Level1", "sub_cell_type_col": "Level2"},
            runner=SimpleNamespace(st_adata=st, sc_ref_adata=reference, local_refinement=local_refinement,
                                   single_cluster=real.single_cluster, refinement_records=real.refinement_records),
            logger=logging.getLogger("test-unrefined-types"), artifacts={},
            record_local_refinement=lambda applied: None)
        adapters.ScSvcApplicationStrategy().solve_ot(ctx)
        return ctx

    ctx = solve({})
    assert ctx.artifacts["processed_cell_types"] == ["A"] and calls[-1] == ("A", {})
    assert [item["cell_type"] for item in ctx.artifacts["skipped_cell_types"]] == ["C", "U"]
    assert "local_refinement_records" not in ctx.artifacts

    ctx = solve({"unrefined_types": "single_cluster", "selection": "align_gain", "min_donors": 3})
    assert calls[-1] == ("A", {"selection": "align_gain", "min_donors": 3})
    assert ctx.artifacts["processed_cell_types"] == ["A", "C"]
    # U has no reference cell at all: nothing to rebuild it from, so it is still left out and recorded
    assert [item["cell_type"] for item in ctx.artifacts["skipped_cell_types"]] == ["U"]
    spatial = ctx.artifacts["outputs"]["sc_svc_spatial"]
    assert spatial.obs_names.tolist() == ["a1", "a2", "c1", "c2"]
    assert spatial.obs["SVC_cluster"].tolist() == ['["A","0"]', '["A","1"]', '["C","0"]', '["C","0"]']
    assert ctx.artifacts["outputs"]["sc_svc_expr"].obs_names.tolist() == ["ar1", "ar2", "cr1", "cr2", "cr3"]
    assert ctx.artifacts["local_refinement_records"]["C"]["donors"] == {"0": 3}
    assert ctx.artifacts["label_assignments"].loc["c1", "Level2"] == "C1"


def test_merging_keeps_reference_labels_that_are_no_spatial_cluster():
    """The annotation can leave a reference cell "Unknown": it is no donor, and its label must survive a merge."""
    from revise.backend.ops.refinement_support import merge_unsupported_clusters
    rng = np.random.default_rng(0)
    spatial = AnnData(rng.poisson(3, (7, 5)).astype(float),
                      obs=pd.DataFrame({'SVC_cluster': pd.Categorical(['0'] * 4 + ['1'] * 3)},
                                       index=[f's{i}' for i in range(7)]))
    labels = ['1'] * 6 + ['0'] * 5 + ['Unknown']
    reference = AnnData(rng.poisson(3, (12, 5)).astype(float),
                        obs=pd.DataFrame({'SVC_cluster': labels}, index=[f'r{i}' for i in range(12)]))
    for min_donors in (6, 10 ** 9):
        merged_spatial, merged_reference, mapping = merge_unsupported_clusters(spatial, reference, 'SVC_cluster', min_donors)
        assert mapping == {'0': '1'}
        assert not merged_reference.obs['SVC_cluster'].isna().any()
        assert merged_reference.obs['SVC_cluster'].astype(str).value_counts().to_dict() == {'1': 11, 'Unknown': 1}
        assert merged_spatial.obs['SVC_cluster'].astype(str).unique().tolist() == ['1']
