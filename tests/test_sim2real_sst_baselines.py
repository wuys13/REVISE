"""Sim2Real-ST sST baselines: coordinate frames, the staged H&E crop mapping, the spot-cell correspondence used for
Raw and for the archived Spotiphy pairing, and the notebook export layout."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import sim2real_he_crop as crop  # noqa: E402
import sim2real_sst_baselines as sb  # noqa: E402


def make_case(seed=0, n_cells=60, n_genes=7, grid=4):
    rng = np.random.default_rng(seed)
    truth = AnnData(X=sparse.csr_matrix(rng.poisson(2.0, (n_cells, n_genes)).astype(np.float32)),
                    obs=pd.DataFrame(index=[f'cell{i}' for i in range(n_cells)]),
                    var=pd.DataFrame(index=[f'g{j}' for j in range(n_genes)]))
    truth.obsm['spatial'] = rng.uniform(0, grid, (n_cells, 2))
    cell_bin = np.floor(truth.obsm['spatial']).astype(int)
    names, members, rows = [], {}, []
    for i in range(grid):
        for j in range(grid):
            inside = np.flatnonzero((cell_bin[:, 0] == i) & (cell_bin[:, 1] == j))
            if len(inside):
                name = f'SPOT_{i}_{j}'
                names.append(name)
                members[name] = np.array(truth.obs_names[inside])
                rows.append(np.asarray(truth.X[inside].sum(0)).ravel())
    spot = AnnData(X=sparse.csr_matrix(np.array(rows, dtype=np.float32)), obs=pd.DataFrame(index=names), var=truth.var.copy())
    spot.uns['all_cells_in_spot'] = members
    return truth, spot


def test_affine_recovers_the_p2crc_frame_change_exactly():
    rng = np.random.default_rng(1)
    original = rng.uniform(40000, 52000, (200, 2))
    matrix = np.array([[0.00329, -0.27371], [0.27371, 0.00329]])
    microns = original @ matrix + np.array([-150.0, 900.0])
    fit, residual = sb.fit_affine(original, microns)
    assert residual < 1e-6            # microns; the staging step stops above 0.01
    assert np.allclose(sb.apply_affine(original[:5], fit), microns[:5])
    assert np.sqrt(abs(np.linalg.det(fit[:2]))) == pytest.approx(0.27373, abs=1e-5)


def test_affine_rejects_collinear_points():
    line = np.column_stack([np.arange(10.0), 2 * np.arange(10.0)])
    with pytest.raises(ValueError):
        sb.fit_affine(line, line)


def test_landmark_similarity_and_crop_mapping_match_the_archived_arithmetic():
    rng = np.random.default_rng(2)
    angle, scale = 0.3, 0.7764
    rotation = scale * np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
    fixed = rng.uniform(0, 30000, (8, 2))
    aligned = fixed @ rotation + np.array([4000.0, -700.0])
    linear, shift = sb.landmark_similarity(fixed, aligned)
    assert np.allclose(linear, rotation) and np.allclose(shift, [4000.0, -700.0])
    region_um = rng.uniform(2300, 3700, (500, 2))
    request = sb.crop_request(region_um, linear, shift)
    he_px = region_um / 0.2125 @ linear + shift
    assert request['he_mpp'] == pytest.approx(0.2125 / scale)
    assert request['resize_scale'] == pytest.approx(0.2125 / scale / 0.5)
    margin = 250 / request['he_mpp']
    assert request['origin_unclamped'] == np.floor(he_px.min(0) - margin).astype(int).tolist()
    assert request['end_unclamped'] == np.ceil(he_px.max(0) + margin).astype(int).tolist()
    origin, end = crop.clamp_box(request, 10 ** 6, 10 ** 6)
    meta = dict(linear=request['linear'], shift=request['shift'], crop_origin=origin, resize_scale=request['resize_scale'],
                xenium_mpp=0.2125)
    image_xy = sb.to_image(region_um, meta)
    assert np.allclose(image_xy, (he_px - origin) * request['resize_scale'])
    width, height = crop.resized_size(end[0] - origin[0], end[1] - origin[1], request['resize_scale'])
    assert (image_xy >= 0).all() and (image_xy < [width, height]).all()


def test_crop_box_is_clamped_to_the_image_like_the_archived_code():
    request = dict(origin_unclamped=[-30, 12], end_unclamped=[500, 900])
    assert crop.clamp_box(request, 400, 2000) == ([0, 12], [400, 900])
    with pytest.raises(ValueError):
        crop.clamp_box(dict(origin_unclamped=[500, 0], end_unclamped=[600, 10]), 400, 400)


def test_raw_gives_every_truth_cell_the_counts_of_its_spot():
    truth, spot = make_case()
    raw = sb.raw_cell_prediction(spot, truth)
    assert list(raw.obs_names) == list(truth.obs_names)
    assert np.array_equal(raw.obsm['spatial'], truth.obsm['spatial'])
    dense = raw.X.toarray()
    for name, members in spot.uns['all_cells_in_spot'].items():
        expected = spot[name].X.toarray().ravel()
        for cell in members:
            assert np.array_equal(dense[raw.obs_names.get_loc(cell)], expected)
            assert raw.obs.at[cell, 'spot_name'] == name
    gap, orphan, n_genes = sb.aggregation_gap(spot, truth)
    assert gap == 0 and orphan == 0 and n_genes == truth.n_vars


def test_raw_leaves_out_truth_cells_that_no_spot_lists():
    truth, spot = make_case(seed=3)
    name = spot.obs_names[0]
    dropped = spot.uns['all_cells_in_spot'][name][0]
    spot.uns['all_cells_in_spot'][name] = spot.uns['all_cells_in_spot'][name][1:]
    if len(spot.uns['all_cells_in_spot'][name]) == 0:
        pytest.skip('single-cell spot')
    raw = sb.raw_cell_prediction(spot, truth)
    assert dropped not in raw.obs_names and raw.n_obs == truth.n_obs - 1
    assert raw.uns['baseline_reconstruction']['n_cells_without_spot'] == 1
    assert sb.aggregation_gap(spot, truth)[0] > 0


def test_a_cell_in_two_spots_or_an_unknown_cell_is_an_error():
    truth, spot = make_case(seed=4)
    first, second = spot.obs_names[:2]
    members = dict(spot.uns['all_cells_in_spot'])
    members[second] = np.append(members[second], members[first][0])
    with pytest.raises(ValueError, match='another spot'):
        sb.cell_spot_index(spot.obs_names, members, truth.obs_names)
    members = dict(spot.uns['all_cells_in_spot'])
    members[first] = np.append(members[first], 'not-a-cell')
    with pytest.raises(ValueError, match='not in the truth'):
        sb.cell_spot_index(spot.obs_names, members, truth.obs_names)


def test_spotiphy_pairing_is_the_first_truth_cell_of_the_spot():
    truth, spot = make_case(seed=5)
    members = spot.uns['all_cells_in_spot']
    decomposed = [spot.obs_names[0]] * 3 + [spot.obs_names[2]] * 2
    pairs = sb.spotiphy_pairs(decomposed, members)
    assert list(pairs) == [members[spot.obs_names[0]][0]] * 3 + [members[spot.obs_names[2]][0]] * 2


def test_notebook_export_is_readable_the_way_spot_ipynb_reads_it(tmp_path):
    per_gene = pd.DataFrame(dict(Gene=['g0', 'g1'], PCC=[0.5, 0.25], SSIM=[0.4, 0.1], MSE=[0.01, 0.02]))
    path = sb.export_notebook(per_gene, tmp_path / 'part1' / f'100_{sb.NOTEBOOK_ID["Spotiphy"]}' / 'metrics_normalized.csv')
    back = pd.read_csv(path, index_col=0)
    assert path.parent.name == '100_2' and list(back.index) == ['g0', 'g1']
    assert back.loc[['g1'], ['PCC', 'SSIM', 'MSE']].to_numpy().tolist() == [[0.25, 0.1, 0.02]]
    assert {sb.NOTEBOOK_ID[m] for m in ('TESLA', 'iStar', 'Spotiphy')} == {1, 3, 2}


def test_commands_use_the_archived_runners_and_the_original_spot_file_for_spotiphy(tmp_path):
    tesla = sb.command(tmp_path, '/data', 'part2', 150, 'TESLA')
    assert tesla[3:6] == ['wrapper', '--archive', str(sb.ARCHIVE['TESLA'])]
    assert tesla[tesla.index('--config') + 1].endswith('configs/part2_spot_150_TESLA.yaml')
    assert tesla[tesla.index('--staged-image') + 1] == str(tmp_path / 'staged' / 'part2')
    spotiphy = sb.command(tmp_path, '/data', 'part2', 150, 'Spotiphy')
    assert spotiphy[2].endswith('baselines_qz/spotiphy_sim2real.py')
    assert spotiphy[spotiphy.index('--st') + 1] == '/data/cut_part2/spot_150/xenium_spot.h5ad'
    assert spotiphy[spotiphy.index('--ref') + 1] == '/data/cut_part2/real_sc_ref_all.h5ad'
    assert len(sb.cases()) == 12


def test_tile_reader_returns_the_same_pixels_as_reading_the_whole_page(tmp_path):
    tifffile = pytest.importorskip('tifffile')
    rng = np.random.default_rng(6)
    image = rng.integers(0, 256, (300, 420, 3), dtype=np.uint8)
    path = tmp_path / 'slide.tif'
    tifffile.imwrite(path, image, tile=(64, 128), compression='zlib', photometric='rgb')
    with open(path, 'rb') as handle, tifffile.TiffFile(handle) as tif:
        page = tif.pages[0]
        for x0, y0, x1, y1 in ((0, 0, 420, 300), (70, 33, 301, 290), (128, 64, 256, 128), (400, 280, 420, 300)):
            assert np.array_equal(crop.read_region(page, handle, x0, y0, x1, y1), image[y0:y1, x0:x1])


def test_published_comparison_uses_each_tables_genes_and_the_shared_genes():
    new = pd.DataFrame(dict(part='part1', spot_size=100, method='TESLA', Gene=['a', 'b', 'c'],
                            PCC=[0.2, 0.4, 0.9], SSIM=[0.1, 0.1, 0.1], MSE=[1.0, 1.0, 1.0]))
    old = pd.DataFrame(dict(part='part1', spot_size=100, method='TESLA', Gene=['b', 'c', 'd'],
                            PCC=[0.5, 0.7, 0.0], SSIM=[0.2, 0.2, 0.2], MSE=[2.0, 2.0, 2.0]))
    extra = new.assign(method='Raw')
    row = sb.compare_published(pd.concat([new, extra]), old).set_index('method')
    assert row.at['TESLA', 'n_genes_common'] == 2
    assert row.at['TESLA', 'PCC_new'] == pytest.approx(0.5) and row.at['TESLA', 'PCC_published'] == pytest.approx(0.4)
    assert row.at['TESLA', 'PCC_new_common'] == pytest.approx(0.65) and row.at['TESLA', 'PCC_published_common'] == pytest.approx(0.6)
    assert row.at['Raw', 'n_genes_published'] == 0 and np.isnan(row.at['Raw', 'PCC_published'])


# ---------------------------------------------------------------- interface pilot
META = dict(linear=[[0.0093, 0.7763], [-0.7763, 0.0093]], shift=[65689.3, -682.9], crop_origin=[41765, 7765],
            resize_scale=1.0, xenium_mpp=0.2125, target_mpp=0.27373, image_size=[10470, 5470])


def test_from_image_inverts_to_image():
    xy = np.random.default_rng(0).uniform([4200, 500], [6900, 1800], size=(50, 2))
    assert np.allclose(sb.from_image(sb.to_image(xy, META), META), xy, atol=1e-9)


def test_istar_offset_makes_the_trained_patch_the_one_that_contains_the_spot_centre():
    centres = np.random.default_rng(1).uniform(600, 5000, size=(4000, 2))          # he-raw.jpg pixels
    for raw_mpp, pixel in ((0.5, 0.5), (0.27373, 0.25), (0.27373, 0.125)):
        plain = sb.istar_variant_inputs(centres, raw_mpp, pixel, 0.0, 13.69)
        fixed = sb.istar_variant_inputs(centres, raw_mpp, pixel, -8.0, 13.69)
        assert plain['scale'] == pytest.approx(raw_mpp / pixel) and plain['radius_raw'] == pytest.approx(13.69 / (2 * raw_mpp))
        contains = np.floor(centres[:, ::-1] * plain['scale'] / 16).astype(int)
        upstream = (sb.istar_grid_index(plain['locs_raw'], plain['scale']) == contains).all(1).mean()
        shifted = sb.istar_grid_index(fixed['locs_raw'], fixed['scale'])
        assert upstream < 0.35                         # round(loc / 16): the centre patch is the containing one a quarter of the time
        assert (shifted == contains).all(1).mean() > 0.9 and np.abs(shifted - contains).max() <= 1
        # upstream multiplies radius-raw by the same scale: the disk keeps its size in microns
        assert plain['radius_raw'] * plain['scale'] * pixel == pytest.approx(13.69 / 2)


def test_pilot_commands_keep_the_main_runs_apart(tmp_path):
    (tmp_path / 'provenance.json').write_text(
        '{"parts": {"part1": {"spots": {"50": {"spot_width_microns": 13.69}, "100": {"spot_width_microns": 27.37}, '
        '"200": {"spot_width_microns": 54.75}}}}}')
    for name, spec in sb.PILOT.items():
        argv = sb.pilot_command(tmp_path, 'part1', name)
        out = str(sb.pilot_dir(tmp_path, 'part1', name))
        assert out in argv and '/runs/' not in ' '.join(argv) and f'spot_{spec["spot"]}' in ' '.join(argv)
        if spec['method'] == 'iStar':
            assert argv[3] == 'istar-variant' and argv[argv.index('--pixel-size') + 1] == str(spec['pixel'])
            assert ('--no-smoothen' in argv) == (not spec['smooth'])
            assert argv[argv.index('--staged-image') + 1].endswith(f'{spec["image"]}/part1')
        else:
            assert argv[3] == 'wrapper' and argv[argv.index('--tesla-s') + 1] == str(spec['s'])
    # the reference variant is the main protocol: 0.5 um/px, no shift, smoothing on
    assert sb.PILOT['iStar_ref_spot100'] == dict(method='iStar', spot=100, pixel=0.5, offset=0.0, smooth=True, image='staged')


def test_crop_request_with_a_smaller_margin_and_native_pixels():
    request = dict(origin_unclamped=[41086, 7086], end_unclamped=[52914, 13914], margin_microns=250, he_mpp=0.27373,
                   resize_scale=0.5475, target_mpp=0.5)
    out = crop.adjust_request(request, margin_um=64, native=True)
    shrink = (250 - 64) / 0.27373
    assert out['origin_unclamped'] == [int(np.floor(41086 + shrink)), int(np.floor(7086 + shrink))]
    assert out['end_unclamped'] == [int(np.ceil(52914 - shrink)), int(np.ceil(13914 - shrink))]
    assert out['resize_scale'] == 1.0 and out['target_mpp'] == 0.27373 and request['resize_scale'] == 0.5475
    assert crop.adjust_request(request) == request


def test_control_fractions_are_functions_of_the_image_at_the_cell():
    rng = np.random.default_rng(7)
    grey = rng.uniform(0, 255, size=(320, 480))
    cells = rng.uniform(40, 280, size=(500, 2)) * [1.5, 1.0]            # x up to 420, y up to 280
    f = sb.control_fractions(grey, cells)
    assert f.shape == (500, 3) and f.min() == 0 and f.max() == 1
    i = 17
    r, c = int(cells[i, 1] // 16) * 16, int(cells[i, 0] // 16) * 16
    y, x = int(round(cells[i, 1])), int(round(cells[i, 0]))
    dark = np.array([1 - grey[r:r + 16, c:c + 16].mean() / 255, 1 - grey[r - 32:r + 48, c - 32:c + 48].mean() / 255,
                     1 - grey[y - 10:y + 11, x - 10:x + 11].mean() / 255])
    everyone = 1 - np.column_stack([
        [grey[int(b // 16) * 16:int(b // 16) * 16 + 16, int(a // 16) * 16:int(a // 16) * 16 + 16].mean() for a, b in cells],
        [grey[int(b // 16) * 16 - 32:int(b // 16) * 16 + 48, int(a // 16) * 16 - 32:int(a // 16) * 16 + 48].mean() for a, b in cells],
        [grey[int(round(b)) - 10:int(round(b)) + 11, int(round(a)) - 10:int(round(a)) + 11].mean() for a, b in cells]]) / 255
    low, high = np.percentile(everyone, [1, 99], axis=0)
    assert np.allclose(f[i], np.clip((dark - low) / (high - low), 0, 1))
    # two cells in the same 16 px patch share the patch value
    same = sb.control_fractions(grey, np.array([[100.0, 100.0], [110.0, 108.0], [300.0, 200.0]]))
    assert same[0, 0] == same[1, 0] and same[0, 2] != same[1, 2]


def test_control_variants_run_the_main_protocol_on_the_control_files(tmp_path):
    (tmp_path / 'provenance.json').write_text('{"parts": {"part1": {"spots": {"50": {"spot_width_microns": 13.69}}}}}')
    istar = sb.pilot_command(tmp_path, 'part1', 'iStar_ctrl_spot50')
    tesla = sb.pilot_command(tmp_path, 'part1', 'TESLA_ctrl_spot50')
    st = str(tmp_path / 'staged_control' / 'part1' / 'spot_50' / 'xenium_spot_um.h5ad')
    assert istar[istar.index('--st') + 1] == st and tesla[tesla.index('--st') + 1] == st
    assert istar[istar.index('--pixel-size') + 1] == '0.5' and istar[istar.index('--loc-offset-px') + 1] == '0.0'
    assert '--no-smoothen' not in istar
    assert tesla[tesla.index('--tesla-s') + 1] == '1.0' and tesla[tesla.index('--neighbors') + 1] == '10'


def test_fixed_rerun_covers_every_case_in_its_own_tree(tmp_path):
    spots = {str(n): dict(spot_width_microns=n * 0.27373) for n in sb.SPOTS}
    (tmp_path / 'provenance.json').write_text(__import__('json').dumps(dict(parts={p: dict(spots=spots) for p in sb.PARTS})))
    tasks = sb.fixed_tasks(tmp_path, sb.PARTS, sb.SPOTS, list(sb.FIXED))
    assert len(tasks) == 12 * len(sb.FIXED) and len({str(t[2]) for t in tasks}) == len(tasks)
    for label, spec, out, argv in tasks:
        assert str(tmp_path / 'fixed_v1' / 'runs') in str(out) and str(out) in argv
        assert str(tmp_path / 'runs') not in ' '.join(argv)
        assert f'spot_{spec["spot"]}' in argv[argv.index('--st') + 1] and '/staged/' in argv[argv.index('--st') + 1]
    aligned = next(t for t in tasks if t[0] == 'P2CRC_part2_spot_150/iStar_aligned')[3]
    assert aligned[aligned.index('--loc-offset-px') + 1] == '-8.0' and aligned[aligned.index('--pixel-size') + 1] == '0.5'
    assert float(aligned[aligned.index('--spot-width-microns') + 1]) == pytest.approx(150 * 0.27373)
    tesla = next(t for t in tasks if t[0] == 'P2CRC_part3_spot_50/TESLA_s0_n2')[3]
    assert tesla[tesla.index('--tesla-s') + 1] == '0.0' and tesla[tesla.index('--neighbors') + 1] == '2'
    assert 'part3_spot_50_TESLA.yaml' in tesla[tesla.index('--config') + 1]


def test_main_v2_takes_istar_and_tesla_from_the_rerun_tree(tmp_path, monkeypatch):
    import pandas as pd
    monkeypatch.setattr(sb, 'notebook_hvgs', lambda spot_path, genes, n_top=50: genes[:2])
    value = {'Raw': 0.8, 'Spotiphy': 0.7, 'iStar': 0.1, 'TESLA': 0.2, 'iStar_aligned': 0.35, 'TESLA_s0.03_n10': 0.5, 'TESLA_s0_n2': 0.9}

    def put(tree, name):
        d = sb.run_dir(tree, 'part1', 50, name) / 'metrics'
        d.mkdir(parents=True)
        pd.DataFrame(dict(Gene=['a', 'b', 'c'], PCC=value[name], SSIM=value[name], MSE=value[name])).to_csv(d / 'per_gene_metrics.csv', index=False)
        pd.DataFrame([dict(n_evaluated_cells=5, n_gt_cells=5, sampling='x')]).to_csv(d / 'summary.csv', index=False)

    for name in sb.METHODS:
        put(tmp_path, name)
    for name in sb.FIXED:
        put(tmp_path / sb.FIXED_DIR, name)
    sb.main([ 'main-v2', '--root', str(tmp_path), '--data', str(tmp_path), '--parts', 'part1', '--spots', '50'])
    case = pd.read_csv(tmp_path / 'export_v2' / 'case_summary.csv').set_index('method')
    assert case['PCC_all_genes'].to_dict() == pytest.approx({'Raw': 0.8, 'TESLA': 0.5, 'iStar': 0.35, 'Spotiphy': 0.7})
    assert case.loc['iStar', 'run'].endswith('fixed_v1/runs/part1/spot_50/iStar_aligned')
    assert case.loc['TESLA', 'run'].endswith('fixed_v1/runs/part1/spot_50/TESLA_s0.03_n10') and case.loc['Raw', 'run'] == 'runs/part1/spot_50/Raw'
    exported = pd.read_csv(tmp_path / 'export_v2' / 'spot_sr_baseline' / 'part1' / '50_1' / 'metrics_normalized.csv')
    assert exported['PCC'].eq(0.5).all()
    assert not (tmp_path / 'export').exists()


def test_published_revise_joins_the_main_table_on_stated_gene_sets():
    import pandas as pd

    def table(method, genes, pcc):
        return pd.DataFrame(dict(Gene=genes, PCC=pcc, SSIM=pcc, MSE=pcc, patient='P2CRC', part='part1', spot_size=50, method=method))

    new = pd.concat([table('Raw', list('abcd'), [1.0, 0.8, 0.6, 0.4]), table('Spotiphy', list('ab'), [0.5, 0.3])])
    old = pd.concat([table('REVISE', list('abc'), [0.9, 0.7, float('nan')]), table('TESLA', list('abc'), [0.0, 0.0, 0.0])])
    out = sb.with_published_revise(new, old, hvgs={'part1_50': ['b', 'c']}).set_index(['method', 'gene_set'])
    assert set(out.index.get_level_values(0)) == {'Raw', 'Spotiphy', 'REVISE (published)'}      # published baselines stay out
    assert out.loc[('Raw', 'own'), 'PCC'] == pytest.approx(0.7) and out.loc[('Raw', 'own'), 'n_genes'] == 4
    assert out.loc[('Raw', 'revise_genes'), 'PCC'] == pytest.approx(0.8) and out.loc[('Raw', 'revise_genes'), 'n_genes'] == 3
    assert out.loc[('Raw', 'common'), 'PCC'] == pytest.approx(0.9) and out.loc[('Spotiphy', 'common'), 'n_genes'] == 2
    revise = out.loc[('REVISE (published)', 'own')]
    assert revise['PCC'] == pytest.approx(0.8) and revise['n_genes'] == 3 and revise['n_finite_PCC'] == 2   # NaN skipped
    assert out.loc[('REVISE (published)', 'hvg50_revise_genes'), 'PCC'] == pytest.approx(0.7)
    assert out.loc[('Raw', 'hvg50_revise_genes'), 'PCC'] == pytest.approx(0.7)


def test_revise_output_is_put_on_the_truth_cells_in_truth_order():
    import anndata as ad
    import pandas as pd
    truth = ad.AnnData(X=np.zeros((4, 2)), obs=pd.DataFrame(index=['c1', 'c2', 'c3', 'c4']), var=pd.DataFrame(index=['g1', 'g2']),
                       obsm={'spatial': np.arange(8.0).reshape(4, 2)})
    svc = ad.AnnData(X=np.array([[3.0, 30.0], [1.0, 10.0], [9.0, 90.0], [4.0, 40.0]]),
                     obs=pd.DataFrame({'cell_type': list('abcd')}, index=['c3', 'c1', 'zz', 'c4']), var=pd.DataFrame(index=['g1', 'g2']))
    out = sb.revise_cell_prediction(svc, truth)
    assert list(out.obs_names) == ['c1', 'c3', 'c4'] and list(out.obs['cell_type']) == ['b', 'a', 'd']
    assert np.array_equal(out.X, [[1.0, 10.0], [3.0, 30.0], [4.0, 40.0]])
    assert np.array_equal(out.obsm['spatial'], truth.obsm['spatial'][[0, 2, 3]])
    note = out.uns['baseline_reconstruction']
    assert note['n_cells_not_in_output'] == 1 and note['n_output_cells_not_in_truth'] == 1 and note['n_input_cells'] == 4
    with pytest.raises(ValueError):
        sb.revise_cell_prediction(ad.concat([svc, svc]), truth)
    assert sb.revise_case_dir('/r', 'part2', 150) == Path('/r/revise_v2/output/spot_size/P2CRC/cut_part2/150')
