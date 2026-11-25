#!/usr/bin/env python3
"""One-run K calibration of saved GA metrics. No GA calls or source mutations."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import math
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'results/ga_pairing/20261017_cnwtb_metadata_updated'
OUT = ROOT / 'results/ga_pairing/20261017_cnwtb_k_calibrated'
METRICS = ('confidence', 'certainty', 'margin')
VERSIONS = ('raw', 'baseline', 'percentile')
N_NULL = 200_000
SEED = 42


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + '\n')


def records(frame):
    return frame.astype(object).where(pd.notna(frame), None).to_dict('records')


def confidence_tail(c, k):
    c = np.asarray(c, dtype=float)
    q = np.zeros_like(c)
    for j in range(1, k + 1):
        q += (-1)**(j+1) * math.comb(k, j) * np.maximum(1-j*c, 0)**(k-1)
    if np.any(q < -1e-10) or np.any(q > 1+1e-10):
        raise ValueError('Invalid analytic confidence tail')
    return np.clip(q, 0, 1)


def certainty_tail(e, null):
    # Left search includes ties in the upper tail. Finite-MC correction is conservative.
    count = len(null) - np.searchsorted(null, e, side='left')
    return (count + 1) / (len(null) + 1), count == 0


def make_nulls(ks):
    result = {}
    for k in ks:
        rng = np.random.default_rng(np.random.SeedSequence([SEED, k]))
        values = []
        for start in range(0, N_NULL, 20_000):
            p = rng.dirichlet(np.ones(k), size=min(20_000, N_NULL-start))
            values.append(1 + (p*np.log(p)).sum(axis=1)/np.log(k))
        result[k] = np.sort(np.concatenate(values))
    return result


def formula_checks(nulls):
    assert np.isclose((.8-.5)/.5, .6)
    for k in nulls:
        grid = np.linspace(1/k, 1, 1001)
        q = confidence_tail(grid, k)
        assert np.isclose(q[0], 1) and q[-1] == 0
        assert np.all(np.diff(q) <= 1e-10)
        q_e, capped = certainty_tail(np.array([0., 1.]), nulls[k])
        assert q_e[0] == 1 and not capped[0]
        assert q_e[1] == 1/(N_NULL+1) and capped[1]
    assert np.allclose(confidence_tail(np.array([.5,.75,1.]), 2), [1,.5,0])
    assert np.allclose((1-np.array([0.,.5,1.]))**(2-1), [1,.5,0])
    # An independent numerical check of both closed forms, not a scientific outcome gate.
    rng = np.random.default_rng(43)
    for k in [3,12]:
        p = rng.dirichlet(np.ones(k), size=20_000)
        ordered = np.sort(p, axis=1)
        for q in [confidence_tail(ordered[:,-1],k), (1-(ordered[:,-1]-ordered[:,-2]))**(k-1)]:
            assert abs(q.mean()-.5)<.015
    return 'endpoints, K=2 known values, monotonicity, independent analytic-null check, MC upper-limit flag passed'


def direction(frame, version, metric):
    return (-frame[f'{metric}_tail'] if version=='percentile' else frame[f'{version}_{metric}']).to_numpy(dtype=float)


def compare(pairs, sts):
    sample = []
    for view in ['within','all']:
        selected = pairs[(pairs.status=='success') & ((pairs.phase==1) if view=='within' else True)]
        for sid,g in selected.groupby('st_id', sort=False):
            positive = g.relation.isin(['same_patient_same_sample','same_patient_same_state']).to_numpy()
            scope = pairs[(pairs.st_id==sid)&((pairs.phase==1) if view=='within' else True)]
            complete = not scope.status.isin(['pending','failed']).any()
            st = sts.loc[sid]
            for version in VERSIONS:
                for metric in METRICS:
                    v=direction(g,version,metric)
                    ranks=rankdata(-v,method='min')
                    pairs.loc[g.index,f'{version}_{metric}_rank_{view}']=ranks
                    if not positive.any() or positive.all():
                        continue
                    delta=v[positive,None]-v[None,~positive]
                    winners=v==v.max()
                    display=g[f'{version}_{metric}'].to_numpy(dtype=float)
                    kval=g.n_classes.astype(float).to_numpy()
                    rho=float(spearmanr(kval,v).statistic) if np.ptp(kval)>0 and len(v)>=3 and np.ptp(v)>0 else np.nan
                    sample.append(dict(st_id=sid,patient=st.sc_cohort+'::'+st.matched_patient,cancer=st.cancer,
                        view=view,version=version,metric=metric,complete=bool(complete),n_candidates=len(g),n_positive=int(positive.sum()),
                        concordance=float(((delta>0)+.5*(delta==0)).mean()),matched_rank=float(ranks[positive].mean()),
                        top1_any=bool((winners&positive).any()),top1_credit=float(positive[winners].mean()),
                        chance_top1=float(positive.mean()),score_gap=float(display[positive].mean()-display[~positive].mean()),
                        k_spearman=rho))
    S=pd.DataFrame(sample);summary=[]
    for view in ['within','all']:
        for metric in METRICS:
            b=S[(S.view==view)&(S.metric==metric)&S.complete]
            raw=b[b.version=='raw'].groupby('patient').concordance.mean().sort_index()
            rng=np.random.default_rng(SEED)
            draws=rng.integers(len(raw),size=(5000,len(raw)))
            for version in VERSIONS:
                g=b[b.version==version]
                patient=g.groupby('patient')[['concordance','top1_credit','chance_top1']].mean().reindex(raw.index)
                x=patient.concordance.to_numpy();boot=x[draws].mean(axis=1)
                diff=x-raw.to_numpy();db=diff[draws].mean(axis=1)
                summary.append(dict(view=view,metric=metric,version=version,st_count=len(g),patients=len(patient),
                    concordance=float(x.mean()),ci_low=float(np.quantile(boot,.025)),ci_high=float(np.quantile(boot,.975)),
                    delta_vs_raw=float(diff.mean()),delta_ci_low=float(np.quantile(db,.025)),delta_ci_high=float(np.quantile(db,.975)),
                    top1_st_count=int(g.top1_any.sum()),top1_patient_mean=float(patient.top1_credit.mean()),
                    chance_patient_mean=float(patient.chance_top1.mean()),median_k_spearman=float(g.k_spearman.median())))
    return pairs,S,pd.DataFrame(summary)


def build_report(pairs,sts,refs,samples,summary,focus,run):
    # Only content needed for the standalone report is embedded, not bulky historical identity strings.
    cols=['pair_id','st_id','sc_id','phase','relation','status','reason','n_classes','certainty_capped_fraction']
    cols += [f'{v}_{m}' for v in VERSIONS for m in METRICS]+[f'{m}_tail' for m in METRICS]
    cols += [f'{v}_{m}_rank_{scope}' for v in VERSIONS for m in METRICS for scope in ['within','all']]
    payload=dict(pairs=records(pairs[cols]),sts=records(sts.reset_index()),scs=records(refs.reset_index()),
                 samples=records(samples),summary=records(summary),focus=records(focus),run=run)
    encoded=json.dumps(payload,ensure_ascii=False,allow_nan=False).replace('</','<\\/')
    html='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>REVISE · K 校正比较</title>
<style>body{margin:0;font:15px/1.65 system-ui,-apple-system,"PingFang SC",sans-serif;background:#f4f7fa;color:#203347}main{max-width:1450px;margin:auto;padding:28px}h1{font-size:30px}h2{font-size:21px}section{background:white;padding:22px;border:1px solid #dbe4eb;border-radius:10px;margin:20px 0}.controls{display:flex;gap:20px;flex-wrap:wrap}select{display:block;padding:8px;max-width:650px}table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:9px;text-align:left;border-bottom:1px solid #e1e7ec;white-space:nowrap}th{background:#f1f5f8}.scroll{overflow:auto;max-height:650px}.note{border-left:4px solid #d55e00;padding:12px;background:#fff8ed}.rel-same_patient_same_sample{border-left:4px solid #d55e00}.rel-same_patient_same_state{border-left:4px solid #0072b2}.rel-same_patient_cross_state{border-left:4px dashed #cc79a7}.muted{color:#607585}a{color:#0072b2}pre{white-space:pre-wrap;word-break:break-word;font-size:12px}@media(max-width:800px){main{padding:12px}section{padding:14px}}</style>
<main><h1>GA 指标的类型数 K 校正</h1><p id="coverage"></p><p class="note">这里只校正指定数学参照下的类别数效应。Dirichlet 百分位表示分配集中程度，不是配对正确概率，也不是生物学显著性检验。</p>
<section><h2>方法</h2><p>原始：现有 Confidence、Certainty、Margin。基线校正：仅 Confidence 使用 (C−1/K)/(1−1/K)，其他两项不变。K条件百分位：以 Dirichlet(1,…,1) 为参照，三项均转换为 1−尾概率；Confidence、Margin使用精确公式，Certainty每个K模拟20万次、seed 42。</p><p>逐spot等权取中位数。百分位版根据未舍入尾概率排名，以免显示为1.0000的分数产生假并列；达到Certainty模拟上限的数值保留并列。原始指标排在最前，三种结果并列展示。</p></section>
<section><div class="controls"><label>指标<select id="metric"><option value="confidence">Confidence</option><option value="certainty">Certainty</option><option value="margin">Margin</option></select></label><label>候选范围<select id="scope"><option value="within">同队列（主要比较）</option><option value="all">全部同癌种／器官候选</option></select></label></div><h2>患者等权汇总</h2><p>匹配＝同患者同样本或同患者同状态。仅纳入候选完整且同时有匹配与其他参考的ST。ST内比较所有匹配—其他组合，并列计0.5；患者内合并切片，最后患者等权。区间为5000次患者重采样；差值使用同一批重采样患者。</p><div class="scroll"><table id="summary"></table></div><p id="finding"></p><p class="muted">分数与K的相关系数为各ST内Spearman相关的中位数；相关接近零不是验收条件。</p></section>
<section><h2>逐 ST 配对比较</h2><label>ST<select id="st"></select></label><p id="stinfo"></p><div class="scroll"><table id="ranking"></table></div><p class="muted">橙框：同患者同样本；蓝框：同患者同状态；紫色虚线：同患者跨状态。其他患者无框。按原始排名排列，三版本排名同时显示。</p></section>
<section><h2>全部 ST 的匹配参考排名变化</h2><div class="scroll"><table id="samples"></table></div></section>
<section><h2>重点参考是否仍普遍高分</h2><p>统计当前有结果的ST，包括候选未齐者；第一名含并列。</p><div class="scroll"><table id="focus"></table></div></section>
<section><h2>精度与来源</h2><p id="precision"></p><p>原始指标和主报告未修改，没有重新运行GA。26个待计算配对保持空缺。Certainty上限受限表示尾概率无法在当前模拟分辨率内继续区分，不表示配对一定正确。</p><p><a href="pair_results.csv">配对长表</a> · <a href="comparison.csv">患者汇总</a> · <a href="sample_comparison.csv">逐ST比较</a> · <a href="focus_references.csv">重点参考</a> · <a href="run.json">运行记录</a></p><p>逐spot校正文件位于unit_metrics。HTML内容已内嵌，可独立离线打开；下载CSV需要保留目录。此页未另存矩阵。</p><details><summary>公式、设置与验证记录</summary><pre id="run"></pre></details></section></main>
<script id="data" type="application/json">__DATA__</script><script>
const D=JSON.parse(document.getElementById('data').textContent),$=id=>document.getElementById(id),versions=['raw','baseline','percentile'];
const vn={raw:'原始',baseline:'基线校正',percentile:'K条件百分位'},rn={same_patient_same_sample:'同患者同样本',same_patient_same_state:'同患者同状态',same_patient_cross_state:'同患者跨状态',other_patient:'其他患者'};
const status={success:'成功',pending:'待计算',excluded:'排除',failed:'校正失败'},reason={cross_tissue_state:'跨肿瘤状态',missing_SC:'SC文件缺失',cross_cancer_or_organ:'跨癌种／器官',not_computed_in_source_run:'历史运行未计算'};
const fmt=x=>x==null?'—':Number(x).toFixed(4),pct=x=>x==null?'—':(100*x).toFixed(1)+'%',scs=new Map(D.scs.map(s=>[s.sc_id,s]));
function el(tag,text){let e=document.createElement(tag);if(text!=null)e.textContent=text;return e}function table(id,heads,rows,classes=[]){let t=$(id);t.replaceChildren();let tr=el('tr');heads.forEach(x=>tr.append(el('th',x)));t.append(tr);rows.forEach((r,i)=>{let tr=el('tr');if(classes[i])tr.className=classes[i];r.forEach(x=>tr.append(el('td',x)));t.append(tr)})}
for(let s of D.sts){let o=el('option',s.cancer+' / '+s.patient+' / '+s.st_id);o.value=s.st_id;$('st').append(o)}
function render(){let m=$('metric').value,v=$('scope').value;
let sums=D.summary.filter(s=>s.metric===m&&s.view===v);table('summary',['版本','ST / 患者','匹配胜出比例','95%区间','相对原始变化','差值95%区间','第一名ST数','分数与K相关'],sums.map(s=>[vn[s.version],s.st_count+' / '+s.patients,pct(s.concordance),pct(s.ci_low)+'–'+pct(s.ci_high),pct(s.delta_vs_raw),pct(s.delta_ci_low)+'–'+pct(s.delta_ci_high),s.top1_st_count+'/'+s.st_count,fmt(s.median_k_spearman)]));
$('finding').textContent='50%表示没有总体排序优势；差值区间跨0表示当前患者重采样结果不足以支持稳定改善。';
let rows=D.sts.map(st=>{let b=D.samples.filter(x=>x.st_id===st.st_id&&x.metric===m&&x.view===v);return[st.cancer+' / '+st.patient,st.st_id,b.length?(b[0].complete?'候选完整':'候选未齐'):'暂无可比较结果',...versions.map(z=>fmt(b.find(x=>x.version===z)?.matched_rank))]});table('samples',['样本','ST','覆盖','原始匹配平均排名','基线校正排名','百分位校正排名'],rows);
let f=D.focus.filter(s=>s.metric===m&&s.view===v);table('focus',['参考','K','版本','可比较ST','第一名ST','非匹配第一名ST','平均排名'],f.map(s=>[s.sc_id,s.k,vn[s.version],s.st_count,s.top1_st_count,s.other_top1_st_count,fmt(s.mean_rank)]));renderRanking()}
function renderRanking(){let m=$('metric').value,v=$('scope').value,s=D.sts.find(s=>s.st_id===$('st').value);if(!s)return;
let p=D.pairs.filter(p=>p.st_id===s.st_id&&scs.get(p.sc_id).cancer===s.cancer&&(v==='all'||Number(p.phase)===1));p.sort((a,b)=>(a['raw_'+m+'_rank_'+v]??Infinity)-(b['raw_'+m+'_rank_'+v]??Infinity)||a.sc_id.localeCompare(b.sc_id));
$('stinfo').textContent=s.cohort+' · '+s.tissue+' · '+p.filter(x=>x.status==='success').length+'个已有结果候选；校正不改变配对定义。';
table('ranking',['SC','配对关系','K','原始值 / 排名','基线值 / 排名','百分位 / 排名','百分位尾概率','Certainty受限spot','状态'],p.map(x=>[x.sc_id,rn[x.relation],x.n_classes??'—',...versions.map(z=>fmt(x[z+'_'+m])+' / '+(x[z+'_'+m+'_rank_'+v]??'—')),x[m+'_tail']==null?'—':Number(x[m+'_tail']).toExponential(5),pct(x.certainty_capped_fraction),status[x.status]+' '+(reason[x.reason]||x.reason||'')]),p.map(x=>'rel-'+x.relation))}
$('coverage').textContent=D.sts.length+' ST × '+D.scs.length+' SC；成功校正 '+D.run.counts.success+' 对，待计算 '+D.run.counts.pending+' 对，排除 '+D.run.counts.excluded+' 对。';
$('precision').textContent='Certainty模拟尾概率下限：1/200001；受限spot记录 '+D.run.certainty_capped_units+' / '+D.run.unit_records+'（跨配对计数）；sample中位数达到上限的配对 '+D.run.certainty_capped_samples+' 个。';
$('run').textContent=JSON.stringify(D.run,null,2);['metric','scope'].forEach(id=>$(id).addEventListener('change',render));$('st').addEventListener('change',renderRanking);render();
</script></html>'''.replace('__DATA__',encoded)
    (OUT/'report.html').write_text(html)
    # Read back the actual embedded data, not just the in-memory input.
    import re
    actual=json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>',html,re.S).group(1))
    assert actual==payload
    return 'embedded report values, ranks and denominators exactly match exported data frames'


def main():
    if OUT.exists():
        raise FileExistsError(f'Refusing to overwrite {OUT}')
    OUT.mkdir();(OUT/'unit_metrics').mkdir()
    initial_paths=[SOURCE/n for n in ['pair_results.csv','st_meta.csv','sc_meta.csv','run.json','report.html']]
    initial_hash={str(p):digest(p) for p in initial_paths}
    run=dict(status='running',created=datetime.now(timezone.utc).isoformat(),source=str(SOURCE),output=str(OUT),
        commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),interpreter=sys.executable,
        script_sha256=digest(__file__),input_sha256=initial_hash,seed=SEED,certainty_simulations_per_k=N_NULL,
        numpy_version=np.__version__,pandas_version=pd.__version__,null_model='Dirichlet(1,...,1); mathematical reference, not validated TACCO null',
        aggregation='equal-spot median; percentile = 1-median(tail); percentile ranks use ascending unrounded tail',
        formulas={'baseline_confidence':'(C-1/K)/(1-1/K)','confidence_tail':'sum j=1..K (-1)^(j+1) binom(K,j) max(1-j*C,0)^(K-1)',
        'margin_tail':'(1-M)^(K-1)','certainty_tail':'(1 + count(null_certainty >= observed))/(200000+1)'},
        no_ga_rerun=True)
    write_json(OUT/'run.json',run)
    pairs=pd.read_csv(SOURCE/'pair_results.csv',keep_default_na=False)
    sts=pd.read_csv(SOURCE/'st_meta.csv',keep_default_na=False).set_index('st_id')
    refs=pd.read_csv(SOURCE/'sc_meta.csv',keep_default_na=False).set_index('sc_id')
    good=pairs.status=='success';kvals=pd.to_numeric(pairs.loc[good,'n_classes'])
    assert np.isfinite(kvals).all() and (kvals>=2).all() and (kvals==np.floor(kvals)).all()
    nulls=make_nulls(sorted(set(kvals.astype(int))))
    run['formula_checks']=formula_checks(nulls)
    run['ks']=sorted(nulls)
    unit_hash={};axes={};errors=[];n_units=0;capped_units=0;capped_samples=0
    pairs['source_status']=pairs.status
    for version in VERSIONS:
        for metric in METRICS:pairs[f'{version}_{metric}']=np.nan
    for metric in METRICS:pairs[f'{metric}_tail']=np.nan
    pairs['certainty_capped_fraction']=np.nan
    for count,(i,p) in enumerate(pairs.loc[good].iterrows(),1):
        try:
            path=SOURCE/'unit_metrics'/(p.pair_id+'.csv.gz');unit_hash[str(path)]=digest(path)
            u=pd.read_csv(path,dtype={'st_unit_id':str},float_precision='round_trip',keep_default_na=False)
            if u.empty or u.st_unit_id.duplicated().any():raise ValueError('Invalid spot IDs')
            axis=u.st_unit_id.tolist()
            if p.st_id in axes and axis!=axes[p.st_id]:raise ValueError('Spot axis mismatch')
            axes[p.st_id]=axis
            k=int(p.n_classes);values=u[list(METRICS)].to_numpy(dtype=float)
            if not np.isfinite(values).all() or (values < -1e-10).any() or (values>1+1e-10).any():raise ValueError('Invalid metrics')
            if (u.confidence<1/k-1e-10).any():raise ValueError('Confidence below uniform lower bound')
            c=np.clip(u.confidence.to_numpy(),1/k,1);e=np.clip(u.certainty.to_numpy(),0,1);m=np.clip(u.margin.to_numpy(),0,1)
            tails={'confidence':confidence_tail(c,k),'margin':(1-m)**(k-1)}
            tails['certainty'],limited=certainty_tail(e,nulls[k])
            z=pd.DataFrame({'st_unit_id':axis,'confidence_baseline':(c-1/k)/(1-1/k)})
            for metric,q in tails.items():
                z[f'{metric}_tail']=q;z[f'{metric}_percentile']=1-q
            z['certainty_tail_limited']=limited
            if not np.isfinite(z.select_dtypes(include='number').to_numpy()).all():raise ValueError('Nonfinite calibration')
            target=OUT/'unit_metrics'/path.name;tmp=target.with_suffix('.tmp')
            z.to_csv(tmp,index=False,compression='gzip');os.replace(tmp,target)
            # Readback is also the aggregation source, so files remain sufficient to reproduce scores.
            saved=pd.read_csv(target,float_precision='round_trip',dtype={'st_unit_id':str})
            assert saved.st_unit_id.tolist()==axis
            assert np.allclose(saved.select_dtypes(include='number'),z.select_dtypes(include='number'),rtol=0,atol=0)
            for metric in METRICS:
                raw=float(u[metric].median())
                if not np.isclose(raw,float(p[metric]),rtol=0,atol=1e-14):raise ValueError('Raw median differs from source')
                pairs.loc[i,f'raw_{metric}']=raw
                pairs.loc[i,f'baseline_{metric}']=float(saved.confidence_baseline.median()) if metric=='confidence' else raw
                tail=float(saved[f'{metric}_tail'].median());pairs.loc[i,f'{metric}_tail']=tail
                pairs.loc[i,f'percentile_{metric}']=1-tail
            pairs.loc[i,'certainty_capped_fraction']=float(limited.mean())
            n_units+=len(u);capped_units+=int(limited.sum());capped_samples+=int(pairs.loc[i,'certainty_tail']==1/(N_NULL+1))
        except Exception as exc:
            pairs.loc[i,['status','reason']]=['failed','calibration_error: '+str(exc)]
            errors.append({'pair_id':p.pair_id,'error':str(exc)})
        if count%100==0:print('CALIBRATED',count,'/',int(good.sum()),'errors',len(errors),flush=True)
    pairs,samples,summary=compare(pairs,sts)
    focus=[]
    for sc in ['E-MTAB-13526_P21_B1','E-MTAB-13526_P23_T2','GSE210038_T3','GSE176078_CID4290A']:
        for view in ['within','all']:
            g=pairs[(pairs.sc_id==sc)&(pairs.status=='success')&((pairs.phase==1) if view=='within' else True)]
            for version in VERSIONS:
                for metric in METRICS:
                    r=g[f'{version}_{metric}_rank_{view}']
                    focus.append(dict(sc_id=sc,k=int(float(g.n_classes.iloc[0])),view=view,version=version,metric=metric,
                        st_count=len(g),top1_st_count=int((r==1).sum()),other_top1_st_count=int(((r==1)&(g.relation=='other_patient')).sum()),mean_rank=float(r.mean())))
    focus=pd.DataFrame(focus)
    for name,df in [('pair_results.csv',pairs),('sample_comparison.csv',samples),('comparison.csv',summary),('focus_references.csv',focus)]:
        df.to_csv(OUT/name,index=False)
        check=pd.read_csv(OUT/name,float_precision='round_trip')
        assert len(check)==len(df)
        for col in df.select_dtypes(include='number'):
            assert np.allclose(check[col],df[col],equal_nan=True,rtol=0,atol=0),col
    changed=[p for p,h in {**initial_hash,**unit_hash}.items() if digest(p)!=h]
    assert not changed,changed
    run.update(status='complete' if not errors else 'complete_with_errors',finished=datetime.now(timezone.utc).isoformat(),
        counts=pairs.status.value_counts().to_dict(),unit_records=n_units,certainty_capped_units=capped_units,
        certainty_capped_samples=capped_samples,errors=errors,source_unchanged=True,source_unit_sha256=unit_hash,
        raw_medians_reproduced=int((pairs.status=='success').sum()),derived_unit_readback=True,csv_numeric_readback=True,
        main_denominator=records(summary[['view','st_count','patients']].drop_duplicates()),
        visual_check='Not performed; existing browser file-access restriction respected')
    # Keep verbose input hashes in the receipt, not in every copy of HTML provenance.
    display_run={k:v for k,v in run.items() if k!='source_unit_sha256'}
    run['html_check']=build_report(pairs,sts,refs,samples,summary,focus,display_run)
    write_json(OUT/'run.json',run)
    print(summary[(summary.view=='within')&(summary.metric=='confidence')].to_string(index=False),flush=True)
    print('REPORT',OUT/'report.html',flush=True)


if __name__=='__main__':
    main()
