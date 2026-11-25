from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import ga_pairing as ga
import ga_reference_update as update


def test_unknown_is_removed_before_ga_without_changing_source_labels():
    labels=pd.Series(['T','Unknown',' unknown ','UNASSIGNED','unclassified','',None,'B'])
    original=labels.copy()
    assert update.true('True')
    assert ga.evaluated_label_mask(labels,True).tolist()==[True,False,False,False,False,False,False,True]
    assert ga.evaluated_label_mask(labels,False).iloc[1]
    assert ga.evaluated_label_mask(pd.Series(pd.Categorical(['T',None])),True).tolist()==[True,False]
    pd.testing.assert_series_equal(labels,original)


def test_topk_uses_registered_target_and_excludes_incomplete_pools():
    sts=pd.DataFrame([dict(st_id=s,registered_sc_id='gold',sc_cohort='study',matched_patient=s,cancer='LUNG') for s in ['s1','s2','s3']])
    rows=[]
    for sid in sts.st_id:
        for sc,value in [('other_same_patient',.9),('gold',.8),('other',.1)]:
            if sid=='s3' and sc=='gold':continue
            row=dict(st_id=sid,sc_id=sc,pair_id=sid+'--'+sc,phase=1,status='failed' if sid=='s2' and sc=='other' else 'success',matched=True)
            for m in ga.METRICS:row[m]=value;row[m+'_mean']=value
            rows.append(row)
    ranked,sample,summary=update.evaluate(pd.DataFrame(rows),sts)
    assert ranked[ranked.sc_id=='other_same_patient'].matched.eq(False).all()
    eligible=sample[sample.eligible]
    assert set(eligible.st_id)=={'s1'}
    assert eligible.registered_rank.eq(2).all()
    assert eligible.top1.eq(False).all() and eligible.top3.eq(True).all()
    assert summary.n_st.eq(1).all() and summary.top1_hits.eq(0).all() and summary.top3_hits.eq(1).all()


def test_saved_units_drive_both_aggregations_and_topk(tmp_path):
    out=tmp_path/'A';out.mkdir()
    sts=pd.DataFrame([dict(st_id='s',registered_sc_id='a',sc_cohort='study',matched_patient='p',patient='p',cancer='LUNG',cohort='ST',tissue='Tumor')])
    refs=pd.DataFrame([dict(sc_id=x,cohort='study',patient=x,cancer='LUNG') for x in ['a','b']])
    pairs=pd.DataFrame([dict(st_id='s',sc_id=x,pair_id='s--'+x,phase=1,matched=x=='a',status='success',reason='',relation='registered_pair' if x=='a' else 'other_patient') for x in ['a','b']])
    for name,frame in [('st_meta',sts),('sc_meta',refs),('pair_results',pairs)]:ga.write_csv(frame,out/(name+'.csv'))
    ga.write_json(dict(artifact_type='audited_reference_v2',variant='A',status='test',planned=2),out/'run.json')
    for sc,values in [('a',[.1,.8,.9]),('b',[.7,.7,.7])]:
        ga.write_csv(pd.DataFrame({'st_unit_id':['x','y','z'],**{m:values for m in ga.METRICS}}),out/'unit_metrics'/('s--'+sc+'.csv.gz'))
    result=ga.aggregate(out).set_index('sc_id')
    assert result.loc['a','confidence']==.8
    assert np.isclose(result.loc['a','confidence_mean'],.6)
    sample=pd.read_csv(out/'topk_by_st.csv')
    assert sample[(sample.metric=='confidence')&(sample.method=='median')].top1.eq(True).all()
    assert sample[(sample.metric=='confidence')&(sample.method=='mean')].top1.eq(False).all()
    matrix=pd.read_csv(out/'matrices/mean/confidence.csv',index_col=0)
    assert np.isclose(matrix.loc['s','a'],.6)
    assert '__DATA__' not in (tmp_path/'report.html').read_text()
    data=json.loads((tmp_path/'report_data.json').read_text())
    assert data['runs']['A']['summary']
