#!/usr/bin/env python3
"""Exploratory K-effect adjustment learned from other patients, without match labels."""
from pathlib import Path
from datetime import datetime, timezone
import json, hashlib, subprocess, sys, os
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
import calibrate_ga_metrics as previous

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'results/ga_pairing/20261017_cnwtb_k_calibrated'
RAW=ROOT/'results/ga_pairing/20261017_cnwtb_metadata_updated'
OUT=ROOT/'results/ga_pairing/20261017_empirical_k_calibrated'
METRICS=('confidence','certainty','margin')
VERSIONS=('raw','baseline','percentile','empirical')


def fit_group(train, metric):
    """One intercept per ST, patient-equal weighted least squares on inverse K."""
    contributions=[]
    for sid,g in train.groupby('st_id'):
        x=1/g.n_classes.to_numpy(dtype=float);y=g[f'raw_{metric}'].to_numpy(dtype=float)
        xc=x-x.mean();yc=y-y.mean()
        contributions.append(dict(patient=g.patient_key.iloc[0],cov=float(np.mean(xc*yc)),var=float(np.mean(xc*xc))))
    patients=pd.DataFrame(contributions).groupby('patient')[['cov','var']].mean()
    if len(patients)<3:raise ValueError('fewer_than_3_other_patients')
    if patients['var'].mean()<=1e-15:raise ValueError('insufficient_K_variation')
    return float(patients['cov'].mean()/patients['var'].mean()),len(patients)


def smoke_check():
    # With arbitrary ST intercepts, recover a known K coefficient.
    rows=[]
    for patient in range(3):
        for k in [3,6,9]:rows.append(dict(st_id=str(patient),patient_key=str(patient),n_classes=k,raw_confidence=.2+.05*patient+.7/k))
    beta,n=fit_group(pd.DataFrame(rows),'confidence');assert abs(beta-.7)<1e-12 and n==3


def main():
    if OUT.exists():raise FileExistsError(OUT)
    OUT.mkdir();(OUT/'unit_metrics').mkdir();smoke_check()
    hashes={str(p):previous.digest(p) for root in [RAW,SOURCE] for p in [root/'report.html',root/'pair_results.csv',root/'run.json']}
    p=pd.read_csv(SOURCE/'pair_results.csv',keep_default_na=False)
    sts=pd.read_csv(RAW/'st_meta.csv',keep_default_na=False).set_index('st_id')
    refs=pd.read_csv(RAW/'sc_meta.csv',keep_default_na=False).set_index('sc_id')
    train=p[(p.status=='success')&(p.phase==1)].copy()
    train['patient_key']=train.st_id.map(sts.sc_cohort+'::'+sts.matched_patient)
    train['cohort']=train.st_id.map(sts.sc_cohort);train['tissue_state']=train.st_id.map(sts.state)
    p['calibration_status']='not_computed';p['calibration_reason']='source_not_successful'
    p.loc[p.status=='success','calibration_reason']='cross_cohort_not_calibrated'
    for metric in METRICS:p[f'empirical_{metric}']=np.nan
    models=[];errors=[];unit_hash={};n_units=0
    for sid,g in train.groupby('st_id',sort=False):
        patient=g.patient_key.iloc[0];cohort=g.cohort.iloc[0];state=g.tissue_state.iloc[0]
        background=train[(train.patient_key!=patient)&(train.cohort==cohort)&(train.tissue_state==state)]
        x0=float((1/g.n_classes.astype(float)).mean())
        try:
            fits={metric:fit_group(background,metric) for metric in METRICS}
        except ValueError as e:
            p.loc[g.index,'calibration_reason']=str(e)
            models.append(dict(st_id=sid,patient=patient,cohort=cohort,state=state,status='unavailable',reason=str(e),training_patients=background.patient_key.nunique()))
            continue
        record=dict(st_id=sid,patient=patient,cohort=cohort,state=state,status='success',reason='',training_patients=fits['confidence'][1],training_st=background.st_id.nunique(),x_center=x0,
            training_k_min=int(background.n_classes.astype(float).min()),training_k_max=int(background.n_classes.astype(float).max()))
        record.update({f'beta_{m}':v[0] for m,v in fits.items()});models.append(record)
        for i,row in g.iterrows():
            try:
                source=RAW/'unit_metrics'/(row.pair_id+'.csv.gz');unit_hash[str(source)]=previous.digest(source)
                u=pd.read_csv(source,dtype={'st_unit_id':str},float_precision='round_trip')
                assert not u.empty and not u.st_unit_id.duplicated().any()
                k=int(row.n_classes);assert record['training_k_min']<=k<=record['training_k_max'],'K outside background range'
                z=pd.DataFrame({'st_unit_id':u.st_unit_id})
                for metric,(beta,_) in fits.items():
                    offset=beta*(1/k-x0)
                    z[f'{metric}_adjusted']=u[metric]-offset
                    assert np.isfinite(z[f'{metric}_adjusted']).all()
                    assert np.isclose(u[metric].median(),float(row[f'raw_{metric}']),rtol=0,atol=1e-14)
                    assert np.isclose(z[f'{metric}_adjusted'].median(),float(row[f'raw_{metric}'])-offset,rtol=0,atol=1e-14)
                target=OUT/'unit_metrics'/source.name;tmp=target.with_suffix('.tmp');z.to_csv(tmp,index=False,compression='gzip');os.replace(tmp,target)
                saved=pd.read_csv(target,dtype={'st_unit_id':str},float_precision='round_trip');assert saved.st_unit_id.tolist()==u.st_unit_id.tolist()
                for metric in METRICS:
                    assert np.allclose(saved[f'{metric}_adjusted'],z[f'{metric}_adjusted'],rtol=0,atol=0)
                    p.loc[i,f'empirical_{metric}']=float(saved[f'{metric}_adjusted'].median())
                p.loc[i,['calibration_status','calibration_reason']]=['success',''];n_units+=len(u)
            except Exception as e:
                p.loc[i,['calibration_status','calibration_reason']]=['failed',str(e)];errors.append(dict(pair_id=row.pair_id,error=str(e)))
        print('CALIBRATED',sid,'background patients',record['training_patients'],'betas',fits,flush=True)
    samples=[]
    for sid,g in p[(p.status=='success')&(p.phase==1)&(p.calibration_status=='success')].groupby('st_id',sort=False):
        plan=p[(p.st_id==sid)&(p.phase==1)]
        complete=not plan.status.isin(['pending','failed']).any() and not ((plan.status=='success')&(plan.calibration_status!='success')).any()
        positive=g.relation.isin(['same_patient_same_sample','same_patient_same_state']).to_numpy();st=sts.loc[sid]
        for version in VERSIONS:
            for metric in METRICS:
                values=(-g[f'{metric}_tail'].astype(float) if version=='percentile' else g[f'{version}_{metric}'].astype(float)).to_numpy()
                rank=rankdata(-values,method='min');p.loc[g.index,f'{version}_{metric}_rank_within']=rank
                d=values[positive,None]-values[None,~positive];winners=values==values.max();ks=g.n_classes.astype(float).to_numpy()
                samples.append(dict(st_id=sid,patient=st.sc_cohort+'::'+st.matched_patient,version=version,metric=metric,complete=bool(complete),
                    concordance=float(((d>0)+.5*(d==0)).mean()),matched_rank=float(rank[positive].mean()),top1_any=bool((winners&positive).any()),
                    top1_credit=float(positive[winners].mean()),k_spearman=float(spearmanr(ks,values).statistic)))
    samples=pd.DataFrame(samples);summary=[]
    for metric in METRICS:
        b=samples[(samples.metric==metric)&samples.complete];raw=b[b.version=='raw'].groupby('patient').concordance.mean().sort_index()
        rng=np.random.default_rng(42);draws=rng.integers(len(raw),size=(5000,len(raw)))
        for version in VERSIONS:
            g=b[b.version==version];patient=g.groupby('patient').concordance.mean().reindex(raw.index);x=patient.to_numpy();boot=x[draws].mean(axis=1);delta=x-raw.to_numpy();db=delta[draws].mean(axis=1)
            summary.append(dict(metric=metric,version=version,st_count=len(g),patients=len(patient),concordance=float(x.mean()),ci_low=float(np.quantile(boot,.025)),ci_high=float(np.quantile(boot,.975)),
                delta_vs_raw=float(delta.mean()),delta_ci_low=float(np.quantile(db,.025)),delta_ci_high=float(np.quantile(db,.975)),top1_st_count=int(g.top1_any.sum()),median_k_spearman=float(g.k_spearman.median())))
    summary=pd.DataFrame(summary);models=pd.DataFrame(models)
    for name,df in [('pair_results.csv',p),('sample_comparison.csv',samples),('comparison.csv',summary),('models.csv',models)]:df.to_csv(OUT/name,index=False)
    for path,h in {**hashes,**unit_hash}.items():assert previous.digest(path)==h
    run=dict(status='complete' if not errors else 'complete_with_errors',created=datetime.now(timezone.utc).isoformat(),source=str(SOURCE),raw_source=str(RAW),output=str(OUT),
        interpreter=sys.executable,commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),script_sha256=previous.digest(__file__),
        method='Per-ST centered weighted least squares: sample median metric ~ ST intercept + beta/K; each background patient equal, slices and candidates equal within patient/ST. Exclude target patient; same cohort and tumor state.',
        prediction='metric_adjusted_spot = metric_spot - beta*(1/K - mean_candidate_inverse_K_in_target_ST); median aggregation; no clipping or positivity constraint',
        scope='within cohort only; at least 3 other patients and nonzero K variation; unsupported scores left missing',
        fitted_without_match_labels=True,scientific_limit='Exploratory association adjustment, not causal K-effect estimation or validated accuracy. Method developed after inspecting these data. Shared fitting data make bootstrap intervals descriptive, not independent validation.',
        calibrated_pairs=int((p.calibration_status=='success').sum()),calibrated_st=int((models.status=='success').sum()),unit_records=n_units,errors=errors,
        input_sha256=hashes,unit_source_sha256=unit_hash,source_unchanged=True,checks='Known linear coefficient recovered; raw medians reproduced; derived file readback and median identity passed',no_ga_rerun=True)
    previous.write_json(OUT/'run.json',run)
    build_report(p,sts,refs,samples,summary,models,{k:v for k,v in run.items() if k!='unit_source_sha256'})
    print(summary.to_string(index=False),flush=True)


def build_report(p,sts,refs,samples,summary,models,run):
    import re
    cols=['st_id','sc_id','phase','relation','status','n_classes','calibration_status','calibration_reason']
    cols += [f'{v}_{m}' for v in VERSIONS for m in METRICS]+[f'{v}_{m}_rank_within' for v in VERSIONS for m in METRICS]
    data=dict(pairs=previous.records(p[(p.phase==1)&(p.status=='success')][cols]),sts=previous.records(sts.reset_index()),models=previous.records(models),summary=previous.records(summary),samples=previous.records(samples),run=run)
    text='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>经验 K 校正</title><style>body{font:15px/1.7 system-ui,sans-serif;color:#203347;background:#f5f7fa;margin:0}main{max-width:1450px;margin:auto;padding:28px}section{background:white;border:1px solid #dde5ec;border-radius:10px;padding:22px;margin:20px 0}table{border-collapse:collapse;font-size:13px;width:100%}th,td{padding:9px;text-align:left;border-bottom:1px solid #ddd;white-space:nowrap}th{background:#f2f6fa}.scroll{overflow:auto;max-height:600px}.note{border-left:4px solid #d55e00;padding:12px;background:#fff8ef}select{padding:8px;max-width:95%;margin:6px}pre{white-space:pre-wrap;word-break:break-word;font-size:12px}a{color:#0072b2}</style><main><h1>从实际 GA 数据估计 K 的影响</h1><p id="coverage"></p><section><h2>更新方法</h2><p>不再用Dirichlet分布决定应该扣除多少。用同队列、同组织状态的其他患者数据，拟合一个系数 β，描述sample中位数与1/K的关系；拟合前扣除每份ST自己的平均分，患者等权。目标患者的所有切片都不参与拟合，是否为匹配参考也不参与拟合。</p><p><code>校正后spot分数 = 原始spot指标 − β × (1/K − 当前ST候选的平均1/K)</code></p><p>再对spot取中位数；每项指标单独估计β。保留原始、基线校正、Dirichlet百分位作为对照。新分数不是概率，可超出0–1，不截断。</p><p class="note">该方法只估计当前数据中K与分数的关联，不能证明K的因果影响。先分析同队列，不向跨队列外推。至少需要3位其他患者且K有变化；不足时留空，不偷偷回退为另一种校正。</p></section>
<section><h2>公平比较：相同ST与患者集合</h2><label>指标<select id="metric"><option value="confidence">Confidence</option><option value="certainty">Certainty</option><option value="margin">Margin</option></select></label><div class="scroll"><table id="summary"></table></div><p>所有版本使用同一批支持经验校正且候选完整的ST。先ST内比较匹配与其他参考，再患者等权；并列计0.5。区间为5000次患者重采样，但没有重新拟合共享背景，所以仅作探索性描述，不能视为新方法的独立验证。</p></section>
<section><h2>逐ST参考排名</h2><select id="st"></select><p id="info"></p><div class="scroll"><table id="ranking"></table></div></section>
<section><h2>匹配参考排名变化</h2><div class="scroll"><table id="sample"></table></div></section>
<section><h2>模型与复用</h2><p>逐spot新分数保存在unit_metrics；K中心与β保存在models.csv，可直接复算。原GA结果、两个历史报告和配对标签未改变。</p><p><a href="comparison.csv">汇总</a> · <a href="pair_results.csv">配对结果</a> · <a href="models.csv">各ST的背景与系数</a> · <a href="sample_comparison.csv">逐ST比较</a></p><details><summary>执行记录</summary><pre id="run"></pre></details></section></main><script id="data" type="application/json">__DATA__</script><script>
const D=JSON.parse(document.getElementById('data').textContent),$=x=>document.getElementById(x),vs=['raw','baseline','percentile','empirical'],names={raw:'原始',baseline:'均匀基线校正',percentile:'Dirichlet百分位',empirical:'经验K校正'},rel={same_patient_same_sample:'同患者同样本',same_patient_same_state:'同患者同状态',other_patient:'其他患者'};
const fmt=x=>x==null||x===''?'—':Number(x).toFixed(4),pct=x=>x==null?'—':(100*x).toFixed(1)+'%';function el(t,s){let e=document.createElement(t);if(s!=null)e.textContent=s;return e}function table(id,h,rows){let t=$(id);t.replaceChildren();let tr=el('tr');h.forEach(x=>tr.append(el('th',x)));t.append(tr);rows.forEach(r=>{let tr=el('tr');r.forEach(x=>tr.append(el('td',x)));t.append(tr)})}
for(let s of D.sts){let o=el('option',s.cancer+' / '+s.patient+' / '+s.st_id);o.value=s.st_id;$('st').append(o)}
function ranking(){let m=$('metric').value,sid=$('st').value,model=D.models.find(x=>x.st_id===sid);$('info').textContent=model?.status==='success'?'背景患者数：'+model.training_patients+'；β='+fmt(model['beta_'+m])+'；不含目标患者。':'暂无经验校正：'+(model?.reason||'无GA结果');let p=D.pairs.filter(x=>x.st_id===sid);p.sort((a,b)=>(Number(a['raw_'+m+'_rank_within'])||Infinity)-(Number(b['raw_'+m+'_rank_within'])||Infinity));table('ranking',['SC','关系','K',...vs.map(v=>names[v]+' 值 / 排名')],p.map(x=>[x.sc_id,rel[x.relation]||x.relation,x.n_classes,...vs.map(v=>fmt(x[v+'_'+m])+' / '+(x[v+'_'+m+'_rank_within']||'—'))]))}
function render(){let m=$('metric').value;table('summary',['方法','ST / 患者','匹配胜出比例','95%区间','相对原始变化','差值区间','第一名ST','与K相关'],D.summary.filter(x=>x.metric===m).map(x=>[names[x.version],x.st_count+' / '+x.patients,pct(x.concordance),pct(x.ci_low)+'–'+pct(x.ci_high),pct(x.delta_vs_raw),pct(x.delta_ci_low)+'–'+pct(x.delta_ci_high),x.top1_st_count,fmt(x.median_k_spearman)]));table('sample',['ST',...vs.map(v=>names[v]+'匹配平均排名')],D.sts.map(s=>{let a=D.samples.filter(x=>x.st_id===s.st_id&&x.metric===m);return[s.st_id,...vs.map(v=>fmt(a.find(x=>x.version===v)?.matched_rank))]}));ranking()}
$('coverage').textContent='已计算 '+D.run.calibrated_st+' 份ST、'+D.run.calibrated_pairs+' 个配对的经验校正；未重跑GA。';$('run').textContent=JSON.stringify(D.run,null,2);$('metric').addEventListener('change',render);$('st').addEventListener('change',ranking);render();</script></html>'''
    encoded=json.dumps(data,ensure_ascii=False,allow_nan=False).replace('</','<\\/');text=text.replace('__DATA__',encoded);(OUT/'report.html').write_text(text)
    assert json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>',text,re.S).group(1))==data


if __name__=='__main__':main()
