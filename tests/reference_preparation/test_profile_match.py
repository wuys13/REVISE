from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from revise.reference_preparation import (
    MatchParameters,
    ReferenceProfile,
    match_reference,
    profile_score,
    pseudobulk,
    rank_references,
    reference_profile_from_adata,
)
from revise.reference_preparation.profile_match import (
    identity_conflicts,
    sample_identity,
    scored_gene_mask,
)


def ident(total=1e7, **reads):
    return sample_identity(pd.Series({"OTHER": total - sum(reads.values()), **reads}))


def test_sex_call_and_onoff_conflicts_are_decided_inside_the_pair():
    female, male, mixed, shallow_y = ident(XIST=4000, RPS4Y1=100), ident(XIST=80, RPS4Y1=6000), ident(XIST=300, RPS4Y1=200), ident(RPS4Y1=10)
    assert [s.sex for s in (female, male, mixed, shallow_y)] == ["female", "male", "unclear", "unclear"]
    assert identity_conflicts(female, male) == ("opposite_sex",)
    assert identity_conflicts(female, mixed) == ()
    has, deep, shallow = ident(GSTM1=40), ident(GSTM1=0), ident(total=1e6, GSTM1=0)   # 40 reads in 1e7 predict 40 in deep, 4 in shallow
    assert identity_conflicts(has, deep) == identity_conflicts(deep, has) == ("GSTM1",)
    assert identity_conflicts(has, shallow) == ()
    assert identity_conflicts(has, ident(GSTM1=2)) == ()
    assert identity_conflicts(has, ident()) == ()                                       # gene not in one sample: not compared


def test_male_call_needs_cpm_as_well_as_reads():
    assert ident(total=1e7, RPS4Y1=30).sex == "unclear"                                 # 3 CPM < 5
    assert ident(total=1e6, RPS4Y1=30).sex == "male"


def test_profile_score_uses_shared_genes_expressed_on_either_side():
    st = pd.Series({"A": 400000.0, "B": 300000, "C": 10, "D": 5, "XIST": 99985, "MT-CO1": 200000})
    ref = pd.Series({"E": 1000.0, "MT-CO1": 49997, "XIST": 50000, "D": 3, "C": 500000, "B": 100000, "A": 300000})
    expected = np.corrcoef(np.log1p([400000, 300000, 10]), np.log1p([300000, 100000, 500000]))[0, 1]
    assert profile_score(st, ref) == pytest.approx(expected)                            # E not shared, D low on both, XIST/MT dropped
    assert profile_score(st, ref) == pytest.approx(profile_score(st * 7, ref * 3))      # depth does not matter


def test_scored_gene_mask_drops_person_mitochondrial_and_ribosomal_genes():
    genes = ["EPCAM", "HLA-A", "IGHG1", "TRBC2", "MT-ND1", "RPL13", "RPS4Y1", "XIST", "GSTM1", "KRT8"]
    assert list(np.asarray(genes)[scored_gene_mask(genes)]) == ["EPCAM", "KRT8"]


@pytest.mark.parametrize("bad", [
    pd.Series({"A": -1.0, "B": 2, "C": 3}),
    pd.Series({"A": np.nan, "B": 2, "C": 3}),
    pd.Series({"A": 0.0, "B": 0.0}),
    pd.Series([1.0, 2.0], index=["A", "A"]),
])
def test_invalid_counts_are_rejected(bad):
    with pytest.raises(ValueError):
        profile_score(bad, pd.Series({"A": 1.0, "B": 2, "C": 3}))


def test_too_few_scored_genes_is_an_error():
    with pytest.raises(ValueError, match="genes left"):
        profile_score(pd.Series({"A": 10.0, "B": 20}), pd.Series({"A": 5.0, "B": 7}))
    with pytest.raises(TypeError):
        profile_score({"A": 1.0}, pd.Series({"A": 1.0}))


# ---- end-to-end on synthetic profiles -------------------------------------------------------

rng = np.random.default_rng(0)
GENES = [f"G{i}" for i in range(300)]
BASE = rng.gamma(0.6, 200, len(GENES))


def person(sex, gstm1):
    """Whole-sample reads with a sex signal and a GSTM1 genotype."""
    extra = {"XIST": 5000.0, "RPS4Y1": 0.0} if sex == "female" else {"XIST": 0.0, "RPS4Y1": 3000.0}
    return {**extra, "GSTM1": 400.0 if gstm1 else 0.0}


def profile(tumour, depth, **extra):
    reads = rng.poisson(tumour / tumour.sum() * depth).astype(float)
    return pd.concat([pd.Series(reads, index=GENES), pd.Series(extra, dtype=float)])


TUMOUR = BASE * rng.lognormal(0, 1.2, len(GENES))                       # the patient's own tumour programme
OTHER = BASE * rng.lognormal(0, 1.2, len(GENES))


def ref(sc_id, tumour, cells=200, **who):
    reads = profile(tumour, 2e6, **person(**who))
    return ReferenceProfile(sc_id, whole_counts=reads, malignant_counts=reads, malignant_cells=cells)


def test_same_person_reference_is_picked_and_identity_conflicts_are_excluded():
    st = profile(TUMOUR * 0.7 + BASE * 0.3, 5e6, **person("male", True))
    refs = [
        ref("other_male", OTHER, sex="male", gstm1=True),
        ref("same_patient", TUMOUR, sex="male", gstm1=True),
        ref("twin_female", TUMOUR, sex="female", gstm1=True),               # same tumour programme, opposite sex
        ref("twin_gstm1_null", TUMOUR, sex="male", gstm1=False),            # same tumour programme, GSTM1 deleted
        ref("too_few_cells", TUMOUR, cells=10, sex="male", gstm1=True),
    ]
    result = match_reference(st, refs)
    assert result.pick == "same_patient"
    table = result.table.set_index("sc_id")
    assert table.loc["twin_female", "conflicts"] == "opposite_sex"
    assert table.loc["twin_gstm1_null", "conflicts"] == "GSTM1"
    assert not table.loc["too_few_cells", "eligible"] and np.isnan(table.loc["too_few_cells", "score"])
    assert table.loc["same_patient", "rank"] == 1 and table.loc["other_male", "rank"] == 2
    assert pd.isna(table.loc["twin_female", "rank"]) and table.loc["twin_female", "rank_unfiltered"] <= 3
    assert list(result.table.sc_id[:2]) == ["same_patient", "other_male"]                # passed first, then excluded, then ineligible
    assert result.table.sc_id.iloc[-1] == "too_few_cells"
    assert result.score == pytest.approx(table.loc["same_patient", "score"])


def test_ties_take_the_minimum_rank_and_order_by_id():
    st = profile(TUMOUR, 5e6, **person("male", True))
    same = ref("b", TUMOUR, sex="male", gstm1=True)
    twin = ReferenceProfile("a", same.whole_counts, same.malignant_counts, same.malignant_cells)
    result = match_reference(st, [same, twin])
    assert result.pick == "a" and list(result.table["rank"]) == [1, 1]


def test_no_passing_candidate_gives_no_pick():
    st = profile(TUMOUR, 5e6, **person("male", True))
    result = match_reference(st, [ref("f", TUMOUR, sex="female", gstm1=True), ref("small", TUMOUR, cells=1, sex="male", gstm1=True)])
    assert result.pick is None and result.score is None and len(result.table) == 2
    empty = match_reference(st, [])
    assert empty.pick is None and empty.table.empty and "rank" in empty.table


def test_duplicate_reference_ids_are_rejected():
    st = profile(TUMOUR, 5e6, **person("male", True))
    with pytest.raises(ValueError, match="duplicate"):
        rank_references(st, [ref("x", TUMOUR, sex="male", gstm1=True)] * 2)


def test_parameters_change_the_candidate_pool():
    st = profile(TUMOUR, 5e6, **person("male", True))
    small = ref("small", TUMOUR, cells=10, sex="male", gstm1=True)
    assert match_reference(st, [small]).pick is None
    assert match_reference(st, [small], MatchParameters(min_malignant_cells=5)).pick == "small"


# ---- AnnData helpers ------------------------------------------------------------------------

def sc_adata(as_sparse):
    x = np.array([[1, 0, 3], [2, 5, 0], [0, 1, 1], [4, 0, 0]], dtype=np.float32)
    obs = pd.DataFrame({"author_label": ["Malignant", "T cell", "Malignant cell", np.nan]}, index=[f"c{i}" for i in range(4)])
    adata = ad.AnnData(sparse.csr_matrix(x) if as_sparse else x, obs=obs, var=pd.DataFrame(index=["A", "B", "C"]))
    adata.layers["counts"] = adata.X.copy()
    return adata


@pytest.mark.parametrize("as_sparse", [False, True])
def test_pseudobulk_and_reference_profile_from_adata(as_sparse):
    adata = sc_adata(as_sparse)
    assert pseudobulk(adata).to_dict() == {"A": 7.0, "B": 6.0, "C": 4.0}
    assert pseudobulk(adata, layer="counts", obs_mask=[True, False, False, False]).to_dict() == {"A": 1.0, "B": 0.0, "C": 3.0}
    profile_ = reference_profile_from_adata(adata, "P1_T1", "author_label")
    assert profile_.malignant_cells == 2
    assert profile_.malignant_counts.to_dict() == {"A": 1.0, "B": 1.0, "C": 4.0}
    assert profile_.whole_counts.to_dict() == {"A": 7.0, "B": 6.0, "C": 4.0}


def test_pseudobulk_refuses_normalised_data_and_bad_inputs():
    adata = sc_adata(False)
    adata.X = np.log1p(adata.X)
    with pytest.raises(ValueError, match="raw counts"):
        pseudobulk(adata)
    with pytest.raises(ValueError, match="obs_mask"):
        pseudobulk(sc_adata(True), obs_mask=[True])
    with pytest.raises(KeyError):
        reference_profile_from_adata(sc_adata(True), "x", "missing")
    dup = sc_adata(False)
    dup.var_names = ["A", "A", "C"]
    with pytest.raises(ValueError, match="unique"):
        pseudobulk(dup)
