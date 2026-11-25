import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import ga_reference_selection as sel  # noqa: E402

BASE = ROOT / 'results/ga_pairing/20261110_master_chain'
PROBE = ROOT / 'results/ga_pairing/20261104_metadata_label_audit'
present = pytest.mark.skipif(not ((BASE / 'report_data.json').exists() and (PROBE / 'source/sc').exists()), reason='local inputs not present')


def sample(total=1e7, **reads):
    return sel.identity(pd.Series({'OTHER': total - sum(reads.values()), **reads}))


def test_identity_is_decided_inside_the_pair():
    sexes = [sample(XIST=4000, RPS4Y1=100), sample(XIST=80, RPS4Y1=6000), sample(XIST=300, RPS4Y1=200), sample(RPS4Y1=10)]
    assert [s['sex'] for s in sexes] == ['female', 'male', 'unclear', 'unclear']   # trace of Y, weak XIST, neither ten times the other, too few reads
    assert sel.conflict(sexes[0], sexes[1]) == '性别相反' and sel.conflict(sexes[0], sexes[2]) == ''
    has, deep, shallow = sample(GSTM1=40), sample(GSTM1=0), sample(total=1e6, GSTM1=0)   # 40 reads in 1e7 predict 40 reads in deep, 4 in shallow
    assert sel.conflict(has, deep) == sel.conflict(deep, has) == 'GSTM1'
    assert sel.conflict(has, shallow) == '' and sel.conflict(has, sample(GSTM1=2)) == ''
    assert sel.conflict(has, sample()) == ''                                             # gene not in the file


def test_score_uses_genes_expressed_on_either_side_and_the_pick_is_the_best_kept_candidate():
    st = pd.Series({'A': 400000.0, 'B': 300000, 'C': 10, 'D': 5, 'XIST': 99985, 'MT-CO1': 200000})
    ref = pd.Series({'E': 1000.0, 'MT-CO1': 49997, 'XIST': 50000, 'D': 3, 'C': 500000, 'B': 100000, 'A': 300000})   # E is not shared; shared reads sum to 1e6
    expected = np.corrcoef(np.log1p([400000, 300000, 10]), np.log1p([300000, 100000, 500000]))[0, 1]            # D is low on both sides, XIST and MT-CO1 are dropped
    assert np.isclose(sel.score(st, ref), expected)
    pairs = pd.DataFrame(dict(st_id='s', sc_id=['a', 'b', 'c'], score=[0.9, 0.6, 0.5], excluded=['性别相反', '', ''], same_patient=[False, False, True]))
    d = sel.select(pairs).iloc[0]
    assert (d.pick, d.candidates, d.kept, d['rank'], d.rank_unfiltered) == ('b', 3, 2, 2, 3)


@present
def test_same_patient_reference_is_picked_for_16_of_19_sections():   # 24 tumor_delivery ST, 19 with a same-patient candidate
    data = json.loads((BASE / 'report_data.json').read_text())
    sts = pd.DataFrame(data['sts']).query("benchmark_track == 'tumor_delivery'")
    pairs = sel.pair_table(sts, pd.DataFrame(data['scs']), PROBE)
    by_st = sel.select(pairs[pairs.same_cohort & ~pairs.immune_only])
    ev = by_st[by_st.same_patient.notna()]
    assert (len(by_st), len(ev), int((ev.pick == ev.same_patient).sum())) == (24, 19, 16)
    assert ev['rank'].notna().all()                                                      # the identity filter never removed the same-patient reference
