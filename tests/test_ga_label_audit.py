import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / 'results/ga_pairing/20261104_metadata_label_audit'
METHODS = ROOT / 'results/ga_pairing/20261104_top1_methods'
VARIANTS = ROOT / 'results/ga_pairing/20261104_label_variants'


def load(path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_compartment_calls_need_support_and_a_unique_best_lineage():
    probe = load(AUDIT / 'label_probe.py')
    panel = {p: np.zeros(4) for p in probe.PANELS}
    panel['T'] = np.array([0.5, 0.2, 0.5, 0.0])
    panel['Macro'] = np.array([0.1, 0.1, 0.5, 0.0])
    panel['NK'] = np.array([0.9, 0.0, 0.0, 0.0])          # same compartment as T: the larger sub-panel counts
    assert probe.compartment_calls(panel).tolist() == ['T/NK', 'low', 'tie', 'low']


def test_identity_compare_counts_only_clear_calls():
    fp = load(AUDIT / 'identity_fingerprint.py')
    base = {g: 'present' for g in fp.ONOFF}
    a = pd.Series({**base, 'GSTM1': 'absent', 'ERAP2': 'unclear', 'sex': 'male'})
    b = pd.Series({**base, 'GSTM1': 'present', 'ERAP2': 'absent', 'sex': 'male+XIST'})
    informative, conflicts, detail, sex = fp.compare(a, b)
    assert (informative, conflicts, detail, sex) == (len(fp.ONOFF) - 1, 1, 'GSTM1:absent/present', 'same')
    assert fp.compare(a, pd.Series({**base, 'sex': 'female'}))[3] == 'conflict'
    assert fp.compare(a, pd.Series({**base, 'sex': 'unclear'}))[3] == 'unclear'


def test_strict_gene_set_drops_person_and_housekeeping_genes():
    dm = load(METHODS / 'deviation_matching.py')
    genes = ['EPCAM', 'XIST', 'HLA-DRB1', 'IGKC', 'TRBV7-2', 'MT-CO1', 'RPL3', 'GSTM1', 'KRT5', 'TRAF1', 'IGFBP3']
    assert np.array(genes)[dm.strict(genes)].tolist() == ['EPCAM', 'KRT5', 'TRAF1', 'IGFBP3']


def test_deviation_matching_recovers_planted_pairs():
    sens = load(METHODS / 'deviation_matching_sensitivity.py')
    rng = np.random.default_rng(0)
    genes = [f'G{i}' for i in range(400)]
    common = rng.normal(5, 1.5, 400)
    patient = rng.normal(0, 0.6, (6, 400))                 # what makes each patient differ
    st_bias, sc_bias = rng.normal(0, 1.0, 400), rng.normal(0, 1.0, 400)   # platform effects shared inside a technology
    S = pd.DataFrame({f'st{i}': common + st_bias + patient[i] + rng.normal(0, 0.2, 400) for i in range(6)}, index=genes).clip(lower=0)
    R = pd.DataFrame({f'sc{i}': common + sc_bias + patient[i] + rng.normal(0, 0.2, 400) for i in range(6)}, index=genes).clip(lower=0)
    table, n = sens.score(S, R, min_cpm=0, strict=False, top=0)
    assert n == 400
    assert (table.to_numpy().argmax(axis=1) == np.arange(6)).all()


def test_selection_checks_mix_profiles_by_read_share():
    checks = load(METHODS / 'selection_checks.py')
    tumour, other = np.array([90.0, 10.0, 0.0]), np.array([0.0, 100.0, 100.0])
    assert np.allclose(checks.mixed_logcpm(tumour, other, 0), np.log1p(tumour / 100 * 1e6))
    assert np.allclose(checks.mixed_logcpm(tumour, other, 1), np.log1p(other / 200 * 1e6))
    assert np.allclose(np.expm1(checks.mixed_logcpm(tumour, other, 0.5)), [450000, 300000, 250000])   # half of the reads from each profile
    scores = pd.Series({'a': 0.5, 'b': 0.5, 'c': 0.1})
    assert checks.rank_of(scores, 'b') == 1 and checks.rank_of(scores, 'c') == 3                       # ties take the best rank
    fit = pd.Series({'a': 2.0, 'b': 1.0, 'c': 3.0})
    assert [checks.percentile(fit, k, True) for k in 'abc'] == [0.5, 0.0, 1.0]
    assert [checks.percentile(fit, k, False) for k in 'abc'] == [0.5, 1.0, 0.0]


def test_standard_checks_sex_call_pick_and_acceptance():
    checks = load(METHODS / 'standard_checks.py')
    y = {g: 0.0 for g in checks.fp.MALE}
    t = pd.DataFrame([dict(y, XIST=4000.0, RPS4Y1=100.0, total=1e7),        # female sample with a trace of Y reads
                      dict(y, XIST=80.0, RPS4Y1=6000.0, total=1e7),         # male sample with weak XIST
                      dict(y, XIST=300.0, RPS4Y1=200.0, total=1e7),         # both signals, neither ten times the other
                      dict(y, XIST=0.0, RPS4Y1=10.0, total=1e7)])           # too few reads
    assert checks.sex_calls(t).tolist() == ['female', 'male', 'unclear', 'unclear']
    scores = pd.Series({'a': 0.9, 'b': 0.6, 'c': 0.5})
    d = checks.decide(scores, pd.Series({'a': True, 'b': False, 'c': False}))   # the best candidate is another person
    assert (d['pick'], d['kept'], d['runner_up']) == ('b', 2, 'c') and np.isclose(d['lead_kept'], 0.1) and np.isclose(d['lead_all'], -0.3)
    assert checks.decide(scores, pd.Series(True, index=scores.index))['pick'] == ''
    pos = pd.DataFrame({'lead_all': [0.3, 0.2, 0.05], 'pick_is_positive': [True, False, True]})
    neg = pd.DataFrame({'lead_all': [0.1, 0.25, np.nan]})
    assert checks.accept(pos, neg, 'lead_all', 0.15) == dict(accepted_same_patient=1, accepted_wrong_reference=1, accepted_without_same_patient=1)


def test_spot_scores_use_one_tumour_spot_set_for_all_settings(tmp_path):
    spots = load(VARIANTS / 'spot_scores.py')
    pairs = ['st1--a', 'st1--b', 'st1--c']
    (tmp_path / 'pairs.txt').write_text('\n'.join(pairs))
    n = 200                                                # 80 tumour and 120 other spots, both above the minimum of 50
    for setting, shift in [('author_broad', 0.0), ('level1', 1.0)]:
        d = tmp_path / 'run' / setting / 'spots'
        d.mkdir(parents=True)
        for k, p in enumerate(pairs):
            top = np.where(np.arange(n) < (80 if k < 2 else 10), 'parenchyma', 'myeloid')   # two of three candidates call 80 tumour spots
            value = np.where(np.arange(n) < 80, 1.0, 5.0) + shift
            pd.DataFrame({'st_unit_id': [f'u{i}' for i in range(n)], 'n_reads': 10.0, 'deviance': value * 10, 'deviance_per_read': value,
                          'confidence': value, 'certainty': value, 'margin': value, 'c_confidence': value, 'c_certainty': value, 'c_margin': value,
                          'top_compartment': top}).to_csv(d / (p + '.csv.gz'), index=False)
    sys.argv = ['spot_scores.py', '--run', str(tmp_path / 'run'), '--pairs', str(tmp_path / 'pairs.txt'), '--settings', 'author_broad', 'level1']
    spots.main()
    info = pd.read_csv(tmp_path / 'run/spot_scores/tumour_spots.csv')
    assert info.tumour_spots.tolist() == [80]
    level1 = pd.read_csv(tmp_path / 'run/spot_scores/level1.csv').set_index('pair_id')
    assert level1.n_tumour.eq(80).all()
    assert np.allclose(level1.certainty_tumour, 2.0) and np.allclose(level1.certainty_other, 6.0)
    assert np.allclose(level1.deviance_pooled_tumour, 2.0)


def test_pairing_note_statements_are_read_in_the_public_vocabulary():
    st = load(AUDIT / 'st_label_audit.py')
    assert st.note_facts('GSE189487', '同一肺腺癌患者活体切片精准1对1配对 - 病理阶段: TD1 (AIS 原位腺癌)') == 'AIS'
    assert st.note_facts('GSE210041', '严格1对1配对 (Nivolumab+Ipilimumab 免疫治疗后，ISUP 3级，Stage IV；注意SC为hg19)') == 'Stage IV ISUP3 Nivolumab+Ipilimumab'
    assert st.note_facts('GSE210041', '严格1对1配对 (初治 Naive，ISUP 2级，Stage III；注意SC为hg19)') == 'Stage III ISUP2 Naive'
    assert st.note_facts('GSE276841', '同一胶质母细胞瘤患者(WHO Grade IV, IDH-WT)原发手术切片') == 'Glioblastoma, IDH-WT IV'
    assert st.note_facts('zenodo.4739739', '同一患者原发肿瘤切片严格1对1配对 (Patient 4290)') == ''


def test_subtype_check_compares_a_label_with_its_siblings_on_its_own_markers():
    sub = load(AUDIT / 'subtype_check.py')
    genes = {g: 0.0 for s in sub.SETS.values() for g in s}
    group = lambda n, **high: {'n': n, 'gene_frac': {**genes, **high}}
    by_label = {'T': group(100, CD3D=0.8, CD3E=0.8), 'NK': group(100, KLRF1=0.6, NKG7=0.9, CD3D=0.9, CD3E=0.9),   # the NK group detects the T markers more often
                'B': group(100, MS4A1=0.9), 'Plasma': group(10, MZB1=0.9), 'Gliacyte': group(100, GFAP=0.9), 'Astrocyte': group(100, GFAP=0.5)}
    rows = {r['level1']: r for r in sub.check(by_label)}
    assert set(rows) == {'T', 'NK'}                       # B has no sibling with enough cells; Gliacyte and Astrocyte share one marker set
    assert not rows['T']['passes'] and rows['T']['best_sibling'] == 'NK'
    assert rows['NK']['passes']
    note = sub.follow_up(by_label)
    assert note['nk_cd3d'] == 0.9 and note['nk_klrf1'] == 0.6 and 'macro_over_microglia' not in note
