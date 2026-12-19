import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

from revise.application import ist_posterior as P
from revise.application import ist_soft as S
from revise.application.ist_assembly import assemble_ist


def slice_(seed=0, cells=(60, 40), donors=(30, 25), panel=12, extra=5, depth=80):
    """Two types with their own panel profile; the reference has `extra` genes the platform lacks."""
    rng = np.random.default_rng(seed)
    genes = panel + extra
    profiles = rng.gamma(2.0, 1.0, size=(2, genes))
    profiles /= profiles.sum(axis=1, keepdims=True)
    types = np.repeat(["A", "B"], cells)
    donor_types = np.repeat(["A", "B"], donors)
    full = np.stack([rng.multinomial(3 * depth, profiles[int(t == "B")]) for t in donor_types]).astype(np.float32)
    columns = rng.permutation(genes)[:panel]                # panel genes sit anywhere on the reference axis
    measured = profiles[:, columns] / profiles[:, columns].sum(axis=1, keepdims=True)
    counts = np.stack([rng.multinomial(depth, measured[int(t == "B")]) for t in types]).astype(np.float32)
    return counts, types, full[:, columns], donor_types, full, columns


def test_without_own_counts_the_output_is_the_weighted_reference():
    counts, types, donor_panel, donor_types, full, columns = slice_()
    for depth in S.DEPTH_MODES:
        output, records, cells = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns,
                                                        temperature=2.0, strength=None, depth=depth)
        for name in ("A", "B"):
            rows, donors = types == name, donor_types == name
            expected, stats = S.soft_map(counts[rows], donor_panel[donors], [full[donors]], temperature=2.0, depth=depth)
            np.testing.assert_allclose(output[rows], expected[0], rtol=1e-5, atol=1e-6)
    output, records, cells = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns,
                                                    temperature=2.0, strength=None)
    for name in ("A", "B"):
        rows, donors = types == name, donor_types == name
        expected, stats = S.soft_map(counts[rows], donor_panel[donors], [full[donors]], temperature=2.0, depth="harmonic")
        np.testing.assert_allclose(output[rows], expected[0], rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(cells["effective_donors"][rows], stats["effective_donors"], rtol=1e-5)
        assert records[name]["temperature"] == 2.0 and records[name]["cells"] == rows.sum()
    assert np.isnan(cells["own_share"]).all()


def test_fixed_strength_updates_only_the_panel_genes():
    counts, types, donor_panel, donor_types, full, columns = slice_(1)
    plain, _, _ = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns,
                                         temperature=4.0, strength=None)
    output, records, cells = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns,
                                                    temperature=4.0, strength=3.0, efficiency="type")
    others = np.setdiff1d(np.arange(full.shape[1]), columns)
    np.testing.assert_array_equal(output[:, others], plain[:, others])
    for name in ("A", "B"):
        rows = types == name
        mapped = plain[rows][:, columns].astype(np.float64)
        expected = S.expected_counts(counts[rows], mapped)
        np.testing.assert_allclose(output[rows][:, columns], mapped * S.shrinkage(counts[rows], expected, 3.0), rtol=2e-5)
        # with the type's own efficiency the update leaves the type total of every gene in place
        np.testing.assert_allclose((expected * S.shrinkage(counts[rows], expected, 3.0)).sum(axis=0), counts[rows].sum(axis=0),
                                   rtol=0.25)
        assert records[name]["strength_median"] == 3.0
    assert ((cells["own_share"] > 0) & (cells["own_share"] < 1)).all()


def test_zero_strength_returns_the_own_counts_on_the_reference_scale():
    counts, types, donor_panel, donor_types, full, columns = slice_(2)
    plain, _, _ = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns,
                                         temperature=4.0, strength=None)
    output, _, cells = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns,
                                              temperature=4.0, strength=0.0, efficiency="global")
    mapped = plain[:, columns].astype(np.float64)
    shares = S.depth_shares(counts, mapped)                     # one efficiency per gene for the slice
    expected = shares * S.efficiency(counts.sum(axis=0), shares.sum(axis=0))[None, :]
    ratio = np.divide(counts, expected, out=np.ones_like(expected), where=expected > 0)
    np.testing.assert_allclose(output[:, columns], mapped * ratio, rtol=2e-5, atol=1e-6)
    np.testing.assert_allclose(cells["own_share"], 1.0, rtol=1e-6)


def test_efficiency_modes_differ_only_in_the_type_level():
    counts, types, donor_panel, donor_types, full, columns = slice_(3)
    outputs = {mode: P.posterior_expression(counts, types, donor_panel, donor_types, full, columns, temperature=4.0,
                                            strength=2.0, efficiency=mode)[0][:, columns] for mode in P.EFFICIENCY_MODES}
    for name in ("A", "B"):
        rows = types == name
        ratio = outputs["measured"][rows] / outputs["type"][rows]
        np.testing.assert_allclose(ratio, np.broadcast_to(ratio[0], ratio.shape), rtol=1e-4)   # one factor per gene and type
    assert not np.allclose(outputs["global"], outputs["type"])


def test_calibrated_run_is_reproducible_and_reports_its_choices():
    counts, types, donor_panel, donor_types, full, columns = slice_(4, cells=(700, 80), donors=(60, 40))
    first = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns, seed=7)
    second = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns, seed=7, block_entries=2000)
    np.testing.assert_allclose(first[0], second[0], rtol=2e-4, atol=1e-5)
    record = first[1]["A"]
    assert record["strength_calibrated"] and record["strength_per_gene"] and len(record["strengths"]) == len(columns)
    assert not first[1]["B"]["strength_per_gene"] and len(set(first[1]["B"]["strengths"])) == 1
    assert set(record["temperature_curve"]) >= {"temperature", "slope", "error"}
    assert np.isfinite(first[0]).all() and (first[0] >= 0).all()


def test_inputs_are_checked():
    counts, types, donor_panel, donor_types, full, columns = slice_()
    with pytest.raises(ValueError, match="no reference cells"):
        P.posterior_expression(counts, types, donor_panel, np.full(len(donor_types), "A"), full, columns, temperature=1.0)
    with pytest.raises(ValueError, match="same panel genes"):
        P.posterior_expression(counts, types, donor_panel[:, :-1], donor_types, full, columns, temperature=1.0)
    for options in ({"temperature": 0}, {"strength": -1}, {"strength": "half"}, {"efficiency": "cell"}, {"pool": "type"},
                    {"depth": "cell"}):
        with pytest.raises(ValueError):
            P.compile_posterior_options(options)
    assert P.compile_posterior_options(None) == P.DEFAULTS


def test_assembly_uses_the_estimator_and_round_trips(tmp_path):
    counts, types, donor_panel, donor_types, full, columns = slice_(5)
    names = np.array([f"g{i}" for i in range(full.shape[1])])
    spatial = AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame({"parent": types, "SVC_cluster": "c"},
                                                                 index=[f"s{i}" for i in range(len(types))]),
                      var=pd.DataFrame(index=names[columns]))
    spatial.obsm["spatial"] = np.random.default_rng(0).normal(size=(len(types), 2))
    expression = AnnData(sparse.csr_matrix(full), obs=pd.DataFrame({"parent": donor_types, "SVC_cluster": "c"},
                                                                   index=[f"d{i}" for i in range(len(donor_types))]),
                         var=pd.DataFrame(index=names))
    out = assemble_ist(spatial, expression, mapping="within_cluster", seed=3, broad_column="parent",
                       ot_options={"spatial_weight": 0.2, "max_cost_entries": 2_000_000, "gene_block_size": 256,
                                   "estimator": "posterior", "temperature": 4.0, "strength": 2.0, "efficiency": "type",
                                   "depth": "harmonic"})
    direct, _, cells = P.posterior_expression(counts, types, donor_panel, donor_types, full, columns, temperature=4.0,
                                              strength=2.0, seed=3)
    np.testing.assert_allclose(out.X, direct, rtol=1e-6)
    assert out.obs_names.equals(spatial.obs_names) and out.var_names.equals(expression.var_names)
    np.testing.assert_allclose(out.obs["revise_ist_own_share"], cells["own_share"])
    meta = out.uns["revise_reconstruction"]
    assert meta["estimator"] == "posterior" and meta["ist_mapping"] == "within_cluster"
    assert {meta["posterior_types"][key]["type"] for key in meta["posterior_types"]} == {"A", "B"}
    out.write_h5ad(tmp_path / "svc.h5ad")
    back = read_h5ad(tmp_path / "svc.h5ad")
    assert back.uns["revise_reconstruction"]["posterior_options"]["efficiency"] == "type"
    np.testing.assert_allclose(back.X, out.X)
