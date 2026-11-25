from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

spec = importlib.util.spec_from_file_location('ga_pairing', Path(__file__).resolve().parents[1] / 'scripts/ga_pairing.py')
ga = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ga)


def test_platform_off_changes_only_one_argument_and_restores():
    from types import SimpleNamespace
    import pytest
    from ga_platform_off import platform_off, EXPERIMENT
    calls = []
    def original(*args, **kwargs):
        calls.append((args, kwargs))
        return 'result'
    module = SimpleNamespace(annotate=original)
    with platform_off(EXPERIMENT, module) as observed:
        assert module.annotate('st', 'sc', multi_center=1, lamb=.001) == 'result'
    assert calls == [(('st', 'sc'), dict(multi_center=1, lamb=.001, platform_iterations=-1))]
    assert observed['calls'] == 1 and module.annotate is original
    with pytest.raises(RuntimeError, match='interrupted'):
        with platform_off(EXPERIMENT, module):
            raise RuntimeError('interrupted')
    assert module.annotate is original


def test_uniform_prior_changes_only_prior_with_platform_still_off():
    from types import SimpleNamespace
    from ga_platform_off import platform_off, UNIFORM_EXPERIMENT
    calls = []
    ref = SimpleNamespace(obs=pd.DataFrame({'Level 1': ['Macro','Macro','T']}))
    module = SimpleNamespace(annotate=lambda *args, **kwargs: calls.append(kwargs))
    with platform_off(UNIFORM_EXPERIMENT, module) as observed:
        module.annotate('st', ref, 'Level 1', result_key='result')
    assert set(calls[0]) == {'result_key','platform_iterations','annotation_prior'}
    assert calls[0]['platform_iterations'] == -1
    assert calls[0]['annotation_prior'].to_dict() == {'Macro': .5, 'T': .5}
    assert observed['annotation_prior'] == {'Macro': .5, 'T': .5}


def test_platform_comparison_keeps_full_candidate_sets_and_half_ties():
    from ga_platform_off import compare
    rows = []
    for st, status in [('s1', 'success'), ('s2', 'pending')]:
        for sc, relation in [('a', 'same_patient_same_state'), ('b', 'other_patient')]:
            rows.append(dict(st_id=st, sc_id=sc, pair_id=st+sc, phase=1, relation=relation,
                             status=status if sc=='b' else 'success', confidence=.5, certainty=.5, margin=.5))
    baseline = pd.DataFrame(rows)
    current = baseline[baseline.status=='success'].copy()
    current.loc[current.sc_id=='a', 'confidence'] = .8
    sts = pd.DataFrame([dict(st_id=s, sc_cohort='cohort', matched_patient=s) for s in ['s1','s2']])
    samples, summary, coverage = compare(baseline, current, sts)
    assert set(samples.st_id) == {'s1'}
    assert samples[(samples.metric=='confidence')&(samples.version=='original')].concordance.eq(.5).all()
    assert samples[(samples.metric=='confidence')&(samples.version=='platform_off')].concordance.eq(1).all()
    assert summary.patients.eq(1).all()
    current.loc[current.pair_id=='s1b', 'status'] = 'failed'
    assert compare(baseline, current, sts)[0].empty


def test_platform_baseline_check_with_indexed_pair(tmp_path):
    from ga_platform_off import check_baseline, axis_hash
    units = pd.DataFrame({'st_unit_id': ['a', 'b']})
    result = dict(n_units=2, n_classes=2, scoring_n_genes=5, reference_n_cells=10,
                  missing_labels_removed=0, class_labels='["T", "B"]', effective_algorithm_hash='base')
    ga.write_csv(pd.DataFrame([dict(pair_id='s--r', st_id='s', **result)]), tmp_path/'baseline_pairs.csv')
    pair = ga.read_csv(tmp_path/'baseline_pairs.csv').set_index('pair_id', drop=False).loc['s--r']
    check_baseline(tmp_path, pair, units, result, {'baseline_spot_axes': {'s': axis_hash(['a', 'b'])}})
    baseline = ga.read_csv(tmp_path/'baseline_pairs.csv')
    baseline['base_algorithm_hash'] = 'base'
    baseline['effective_algorithm_hash'] = 'platform_off'
    ga.write_csv(baseline, tmp_path/'baseline_pairs.csv')
    check_baseline(tmp_path, pair, units, result, {'baseline_spot_axes': {'s': axis_hash(['a', 'b'])}})


def test_native_config_uses_shared_root_for_external_inputs(tmp_path):
    import yaml
    template=yaml.safe_load((ga.ROOT/'configs/application/Visium.yaml').read_text())
    template['inputs'].pop('pm_on_cell')
    template['global_anchoring']['broad_column']='Level 1'
    st=Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/ST.h5ad')
    sc=Path('/inspire/hdd/project/sais-phenotype-fm/public/wuyushuai/data/REVISE_ref/LUNG/SC.h5ad')
    config=ga.compile_pair_config(template,st,sc,tmp_path,'test')
    assert config.st_path==st and config.reference_path==sc
    assert config.mode=='sr' and config.broad_column=='Level 1'
    assert template['paths']['root_dir']=='.'


def test_saved_units_drive_matrices_and_ties(tmp_path):
    a = ga.unit_metrics(np.array([[1., 0.], [.5, .5], [.8, .2]]), ['a','b','c'], ['T','B'])
    np.testing.assert_allclose(a.confidence, [1,.5,.8])
    np.testing.assert_allclose(a.margin, [1,0,.6])
    np.testing.assert_allclose(a.certainty[:2], [1,0])
    sts = pd.DataFrame([dict(st_id='s',sc_cohort='study',matched_patient='p',cancer='LUNG',patient='p',cohort='ST',tissue='Tumor')])
    scs = pd.DataFrame([dict(sc_id=x,patient=x,cancer='LUNG',cohort='study',tissue='Tumor') for x in ['b','a','missing']])
    pairs = pd.DataFrame([dict(pair_id=x,st_id='s',sc_id=x,phase=1,matched=x=='a',relation='test',status='success' if x!='missing' else 'excluded',reason='missing_SC' if x=='missing' else '') for x in ['b','a','missing']])
    for name, frame in [('st_meta',sts),('sc_meta',scs),('pair_results',pairs)]:
        ga.write_csv(frame,tmp_path/(name+'.csv'))
    ga.write_json(dict(status='test',created='test'),tmp_path/'run.json')
    for key in ['a','b']:
        ga.write_csv(a,tmp_path/'unit_metrics'/f'{key}.csv.gz')
    ranked = ga.aggregate(tmp_path)
    matrix = pd.read_csv(tmp_path/'summary/confidence.csv',index_col=0)
    assert list(matrix.columns)==['b','a','missing']
    assert matrix.loc['s','a']==.8 and pd.isna(matrix.loc['s','missing'])
    assert list(ranked.loc[ranked.status=='success','confidence_rank_all'])==[1,1]
    _, summary = ga.rank_scores(ranked,sts)
    assert summary[0]['exclusive_top1']==0 and summary[0]['tied_top1']==1
    alternate=tmp_path/'mean'
    ga.aggregate(tmp_path,alternate,'mean')
    new=pd.read_csv(alternate/'summary/confidence.csv',index_col=0)
    assert np.isclose(new.loc['s','a'],2.3/3)
    assert pd.read_csv(tmp_path/'summary/confidence.csv',index_col=0).loc['s','a']==.8
    assert '__DATA__' not in (tmp_path/'report.html').read_text()


def test_pair_scope_patient_namespace_and_state():
    refs=pd.DataFrame([dict(sc_sample_id=x,sc_patient_id='p',sc_cohort_id=cohort,sc_tcga_cancer_group=cancer,
                            sc_specimen_type=tissue,sc_revise_ref_path='/missing/'+x+'.h5ad')
                       for x,cohort,cancer,tissue in [('a','A','LUNG','normal'),('b','A','LUNG','in_vivo_tumor'),('c','B','LUNG','adjacent_normal'),('d','D','BRCA','normal')]])
    paired=pd.DataFrame([dict(sc_sample_id='a',sc_patient_id='p',sc_cohort_id='A',sc_tcga_cancer_group='LUNG',
                             st_sample_id='s',st_cohort_id='S',st_patient_id='p',st_platform='Visium',st_tissue_type='Normal',
                             st_h5ad_full_path='/missing/s.h5ad',is_direct_slice_match='True',pairing_relation='direct_same_slice'),
                         dict(sc_sample_id='d',sc_patient_id='p',sc_cohort_id='D',sc_tcga_cancer_group='BRCA',
                             st_sample_id='t',st_cohort_id='T',st_patient_id='p',st_platform='Visium',st_tissue_type='Normal',
                             st_h5ad_full_path='/missing/t.h5ad',is_direct_slice_match='True',pairing_relation='direct_same_slice')])
    _,_,pairs=ga.make_tables(paired,refs)
    s=pairs[pairs.st_id=='s'].set_index('sc_id')
    assert s.loc['a','relation']=='same_patient_same_sample'
    assert s.loc['b','relation']=='same_patient_cross_state'
    assert s.loc['c','relation']=='other_patient'
    assert s.loc['b','reason']=='cross_tissue_state'
    assert s.loc['d','reason']=='cross_cancer_or_organ'


def test_parallel_out_of_order_isolated_files(tmp_path):
    from concurrent.futures import ThreadPoolExecutor
    import threading
    gate = threading.Event()
    def task(key):
        work = tmp_path / '.work' / key
        work.mkdir(parents=True)
        if key == 'slow':
            assert gate.wait(3)
        ga.write_json({'pair':key}, work / 'result.json')
        return key
    with ThreadPoolExecutor(max_workers=2) as pool:
        stream = ga.bounded_results(pool, [(k,(k,)) for k in ['slow','fast','next']], 2, task)
        first = next(stream)
        assert first == ('fast', 'fast')
        gate.set()
        results = [first, *stream]
    assert sorted(v for _,v in results) == ['fast','next','slow']
    for key in ['slow','fast','next']:
        assert json.loads((tmp_path/'.work'/key/'result.json').read_text()) == {'pair':key}


def test_parallel_registration_failure_resume_and_axis(tmp_path):
    import pytest
    pairs = pd.DataFrame([dict(pair_id=k,st_id='s',status='pending',reason='') for k in ['first','bad','later','interrupted']])
    axes = {}
    units = ga.unit_metrics(np.array([[.8,.2],[.6,.4]]), ['a','b'], ['T','B'])
    def saved(key, frame=units):
        ga.write_csv(frame, tmp_path/'unit_metrics'/f'{key}.csv.gz')
        return dict(result={'n_units':len(frame)},error=None,fatal=False)
    ga.register_result(tmp_path,pairs,0,saved('first'),axes)
    mismatch=units.copy();mismatch['st_unit_id']=['b','a']
    ga.register_result(tmp_path,pairs,1,saved('bad',mismatch),axes)
    assert pairs.loc[1,'status']=='failed'
    assert 'axis differs' in pairs.loc[1,'reason']
    ga.register_result(tmp_path,pairs,2,saved('later'),axes)
    saved('interrupted')  # A file without a successful master record is still pending.
    resumed=ga.read_csv(tmp_path/'pair_results.csv')
    assert resumed.status.tolist()==['success','failed','success','pending']
    restored={}
    for _,pair in resumed[resumed.status=='success'].iterrows():
        ga.validate_units(tmp_path,pair,restored,pair)
    assert restored==axes
    with pytest.raises(RuntimeError,match='System failure'):
        ga.register_result(tmp_path,pairs,3,dict(result=None,error={'type':'OSError','message':'storage unavailable'},fatal=True),axes)
