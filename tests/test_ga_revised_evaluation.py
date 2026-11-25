import json
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import ga_pairing_chain as chain  # noqa: E402
import ga_revised_evaluation as rv  # noqa: E402

FULL = ROOT / 'results/ga_pairing/20261026_reference_v2'
MASTER = ROOT / 'results/ga_pairing/20261110_master_chain/master_source'
PROBE = ROOT / 'results/ga_pairing/20261104_metadata_label_audit/probe/sc'
EVIDENCE = ROOT / 'results/cnwtb_pairing_audit/20261018/public_evidence.json'
present = pytest.mark.skipif(not (FULL.exists() and MASTER.exists() and PROBE.exists() and EVIDENCE.exists()), reason='local inputs not present')


def test_revise_pairs_excludes_immune_only_and_marks_revised_target():
    pairs = pd.DataFrame(dict(st_id=['s', 's', 's'], sc_id=['a', 'b', 'c'], status='success', reason='', relation='other_patient',
                              confidence_rank_all=1.0))
    targets = pd.DataFrame(dict(st_id=['s'], meta_evaluation_sc_id=['a'], evaluation_sc_id=['b'], target_rule=['same_patient_cd235a_library']))
    out = rv.revise_pairs(pairs, targets, {'a'})
    assert out.set_index('sc_id').status.to_dict() == {'a': 'excluded', 'b': 'success', 'c': 'success'}
    assert out.set_index('sc_id').relation['b'] == 'revised_target'
    assert 'confidence_rank_all' not in out


@present
def test_chain_derives_the_tables_from_the_fetched_master():
    frozen = pd.read_csv(FULL / 'A/sc_meta.csv')
    sdrf = json.loads(EVIDENCE.read_text())['emt_selected_sdrf']
    sts, refs, targets = chain.derive(chain.load_master(MASTER), frozen.sc_id, PROBE, sdrf)
    t = targets.set_index('st_id')
    assert t.evaluation_sc_id['0037__E-MTAB-13530__P17_T1'] == 'E-MTAB-13526_P17_T2'
    assert t.evaluation_sc_id['0046__E-MTAB-13530__P24_T2'] == 'E-MTAB-13526_P24_T1'
    assert t.target_rule['0029__E-MTAB-13530__P15_T1'].endswith('_immune_only')
    assert t.target_rule['0017__E-MTAB-13530__P10_T1'] == 'no_same_patient_cd235a_library'
    assert t.evaluation_sc_id['0071__zenodo.4739739__CID4290'] == 'GSE176078_CID4290A'
    assert int(refs.immune_only.sum()) == 20 and list(refs.sc_id) == list(frozen.sc_id)
    assert int(sts.benchmark_track.eq('tumor_delivery').sum()) == 24 and len(sts) == 39
    old = pd.read_csv(FULL / 'A/st_meta.csv').set_index('st_id')                      # the master still names the frozen run's targets
    assert sts.set_index('st_id').meta_evaluation_sc_id.eq(old.registered_sc_id).all()
    assert sts.set_index('st_id').sc_cohort.eq(old.sc_cohort).all()
