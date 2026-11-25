#!/usr/bin/env python3
"""Choose the same-patient reference of each tumour ST: identity filter, then tumour-profile matching.

Every number comes from the two samples of a pair; no cohort statistic is used, so the candidate pool can change freely.
1. Identity (whole-sample read sums): a candidate is removed when its sex is the opposite of the ST's, or when a
   germline on/off gene has reads on one side and none on the other although that side is deep enough to show it.
2. Tumour profile: Pearson correlation of log CPM between the whole ST and the reference's malignant cells
   (upstream authors' label), on genes that either sample expresses, without genes that identify a person.
The pick is the best-scoring candidate that passed the identity filter.  GA is not used; its Top1 / Top3 / Top5
and the range of its certainty score are read from the revised evaluation for the comparison row and the formula
card of the report.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ga_reference_update import records  # noqa: E402

ONOFF = ['GSTM1', 'GSTT2B', 'UGT2B17', 'HLA-DRB5', 'ERAP2', 'HLA-DQA2', 'CHI3L2']
MALE = ['DDX3Y', 'EIF1AY', 'KDM5D', 'ZFY', 'USP9Y', 'UTY', 'RPS4Y1']
RATIO = 10                              # one sex signal must be this many times the other
PRESENT, ABSENT, EXPECTED = 10, 1, 30   # reads on one side, reads on the other, reads the other side should have shown
MALIGNANT = ['Malignant', 'Malignant cell']
MIN_CELLS, MIN_CPM = 50, 20
PERSON_GENES = {'XIST', 'TSIX', 'JPX', 'RPS4Y1', 'DDX3Y', 'EIF1AY', 'KDM5D', 'UTY', 'ZFY', 'USP9Y', 'NLGN4Y', 'TXLNGY', 'PRKY', 'TMSB4Y', 'TTTY14', 'TTTY15',
                'GSTM1', 'GSTT1', 'GSTT2', 'GSTT2B', 'UGT2B17', 'ERAP2', 'CHI3L2', 'RPS26', 'PSPHP1', 'KANSL1-AS1'}
PERSON_PREFIX = ('HLA-', 'IGH', 'IGK', 'IGL', 'TRAV', 'TRAJ', 'TRBV', 'TRBJ', 'TRBD', 'TRGV', 'TRGJ', 'TRDV', 'TRDJ', 'TRAC', 'TRBC', 'TRGC', 'TRDC', 'JCHAIN', 'IGJ',
                 'MT-', 'RPL', 'RPS', 'MTRNR', 'KIR2', 'KIR3')
RULES = [
    '候选：与 ST 同队列、不是纯免疫库（非免疫细胞占比 ≥ 1%，见 GA 报告的“评测口径修订”）、且恶性细胞不少于 50 个的 reference。恶性细胞指上游作者标注为 Malignant 的细胞；Level 1 没有恶性这一类，在 KIRC 也没有肿瘤上皮标签，所以不用 Level 1。',
    '方法 2 · 身份筛选 · 性别：把整份样本的读数合计。7 个 Y 染色体基因（DDX3Y、EIF1AY、KDM5D、ZFY、USP9Y、UTY、RPS4Y1）合计不少于 20 条读数、不低于 5 CPM，且是 XIST 的 10 倍以上，判为男；XIST 不少于 20 条读数且是 Y 基因的 10 倍以上，判为女；其余不判断。ST 与候选一男一女时排除该候选。',
    '方法 2 · 身份筛选 · 有或无的基因：GSTM1、GSTT2B、UGT2B17、HLA-DRB5、ERAP2、HLA-DQA2、CHI3L2 在一部分人里因胚系缺失或遗传变异而基本不表达。一侧不少于 10 条读数、另一侧不多于 1 条，并且按前者的表达水平另一侧本应测到不少于 30 条时，排除该候选。只比较这一对样本，不用队列里其他样本的水平。',
    '方法 3 · 肿瘤表达谱匹配：reference 一侧取恶性细胞的读数合计，ST 一侧取整张切片的读数合计；两侧在共有基因上各自换算成 CPM，保留这一对里至少一侧不低于 20 CPM 的基因，去掉能直接识别个人的基因（性染色体基因、HLA、免疫球蛋白与 T 细胞受体片段、上面 7 个基因）和线粒体、核糖体基因，对 log(1 + CPM) 求 Pearson 相关系数。不扣除任何队列均值。',
    '选择：通过身份筛选的候选中相关系数最高的一份；名次采用并列最小名次。',
    '每个数字只由这一对样本决定，候选池可以任意增减。方法 2 + 3 不使用 GA 的输出。',
]
FORMULAS = [                            # items are [formula, explanation] in HTML; an empty formula is a plain remark
    dict(title='方法 2 · 身份筛选', items=[
        ['', 'ST 和 reference 各自把整份样本的读数相加。<i>N</i> 是样本的总读数，<i>n<sub>g</sub></i> 是基因 <i>g</i> 的读数，<i>Y</i> 是 7 个 Y 染色体基因的读数之和，<i>X</i> 是 XIST 的读数。'],
        [f'男：<i>Y</i> ≥ 20 且 10<sup>6</sup> · <i>Y</i> / <i>N</i> ≥ 5 且 <i>Y</i> &gt; {RATIO} · <i>X</i><br>女：<i>X</i> ≥ 20 且 <i>X</i> &gt; {RATIO} · <i>Y</i>',
         '其余不判断。ST 与候选一男一女时排除该候选。'],
        [f'<i>n<sub>a,g</sub></i> ≥ {PRESENT} 且 <i>n<sub>b,g</sub></i> ≤ {ABSENT} 且 <i>n<sub>a,g</sub></i> / <i>N<sub>a</sub></i> · <i>N<sub>b</sub></i> ≥ {EXPECTED}',
         '<i>a</i>、<i>b</i> 是一对样本的两侧，两个方向都检查；<i>g</i> 取 7 个有或无的基因。第三项是 <i>b</i> 侧按 <i>a</i> 侧的表达水平本应测到的读数。'
         '任一基因满足就排除该候选；基因不在某一侧的基因表里时不比较。'],
    ]),
    dict(title='方法 3 · 相关系数 r（本页 heatmap 和排名用的分数）', items=[
        ['', '<i>x<sub>g</sub></i> 是 ST 全部 spot 上基因 <i>g</i> 的读数之和，<i>y<sub>g</sub></i> 是 reference 的恶性细胞上基因 <i>g</i> 的读数之和，<i>G</i> 是两份文件共有的基因。'],
        ['<i>a<sub>g</sub></i> = 10<sup>6</sup> · <i>x<sub>g</sub></i> / Σ<sub><i>h</i>∈<i>G</i></sub> <i>x<sub>h</sub></i>，　<i>b<sub>g</sub></i> = 10<sup>6</sup> · <i>y<sub>g</sub></i> / Σ<sub><i>h</i>∈<i>G</i></sub> <i>y<sub>h</sub></i>',
         '两侧各自在共有基因上换算成 CPM。'],
        [f'<i>S</i> = {{ <i>g</i> ∈ <i>G</i> : <i>a<sub>g</sub></i> ≥ {MIN_CPM} 或 <i>b<sub>g</sub></i> ≥ {MIN_CPM} }}',
         '参与计算的基因；再去掉能直接识别个人的基因和线粒体、核糖体基因（规则第 4 条）。'],
        ['<i>u<sub>g</sub></i> = ln(1 + <i>a<sub>g</sub></i>)，　<i>v<sub>g</sub></i> = ln(1 + <i>b<sub>g</sub></i>)', '取自然对数。'],
        ['<i>r</i> = Σ<sub><i>g</i>∈<i>S</i></sub> (<i>u<sub>g</sub></i> − <i class="bar">u</i>)(<i>v<sub>g</sub></i> − <i class="bar">v</i>) / √[ Σ<sub><i>g</i>∈<i>S</i></sub> (<i>u<sub>g</sub></i> − <i class="bar">u</i>)<sup>2</sup>'
         ' · Σ<sub><i>g</i>∈<i>S</i></sub> (<i>v<sub>g</sub></i> − <i class="bar">v</i>)<sup>2</sup> ]',
         '<i class="bar">u</i>、<i class="bar">v</i> 是 <i>S</i> 上的平均值；<i>r</i> 是 Pearson 相关系数，越高越像。选通过身份筛选的候选里 <i>r</i> 最高的一份；名次 = 1 + 通过筛选且 <i>r</i> 更高的候选数。'],
    ]),
    dict(title='GA 对比行 · uncertainty 与 Certainty', items=[
        ['', 'GA 给 ST 的每个 spot <i>i</i> 一组细胞类型权重 <i>p<sub>i1</sub></i>, …, <i>p<sub>iK</sub></i>，合计为 1；<i>K</i> 是这份 reference 参与计算的细胞类型数。'],
        ['<i>H<sub>i</sub></i> = − Σ<sub><i>k</i>=1…<i>K</i></sub> <i>p<sub>ik</sub></i> · ln <i>p<sub>ik</sub></i>', 'spot 的熵；<i>p<sub>ik</sub></i> = 0 的项记为 0。'],
        ['uncertainty：<i>U<sub>i</sub></i> = <i>H<sub>i</sub></i> / ln <i>K</i>', '取值 0–1：0 表示权重全部落在一种细胞类型上，1 表示在 <i>K</i> 种类型上平均分配。'],
        ['Certainty：<i>C<sub>i</sub></i> = 1 − <i>U<sub>i</sub></i> = 1 − <i>H<sub>i</sub></i> / ln <i>K</i>', '报告里的 Certainty 就是 1 − uncertainty。'],
        ['分数(ST, reference) = median<sub><i>i</i></sub> <i>C<sub>i</sub></i> = 1 − median<sub><i>i</i></sub> <i>U<sub>i</sub></i>',
         '一对样本的分数是全部 spot 的中位数，每个 spot 等权。同一个 ST 的候选按分数从高到低排名，也就是按 uncertainty 从低到高；相同分数采用并列最小名次。'],
    ]),
]
PROBLEMS = [
    dict(problem='KIRC 基因名过旧', fact='SC 用 hg19 注释，缺 PECAM1、TRAC、JCHAIN 等；与 ST 只共享 14,811 个基因，ST 有 12.8% 的读数落在对不上的基因名上。所有文件都只存基因名、没有 Ensembl ID',
         effect='有。共有基因在各队列里最少；SC 的基因表里没有 GSTT2B，7 个有或无的基因少 1 个可用'),
    dict(problem='交付缺口', fact='BRCA CID4465 的 SC 没有交付，主表把它的 ST 记为 evaluation_control；P17 的另一个全组织文库 P17_T3 也未交付',
         effect='有。CID4465 的 ST 不在 tumor_delivery 评测集里，本页不再列出它'),
    dict(problem='ST 平台', fact='39 个都记为 Visium，其中 KIRC 2 个和胶质瘤 2 个是 FFPE 探针法',
         effect='有。这 4 个 ST 的探针集里没有 XIST，女性 ST 判不出性别，性别筛选只在 ST 为男性时起作用；KIRC 的探针集还缺 UGT2B17，胶质瘤的缺 HLA-DRB5、HLA-DQA2'),
    dict(problem='KIRC 细胞标签缺失', fact='7 个参考 62.9% 的细胞无标签；T、肿瘤上皮、血管内皮三类完全没有 Level 1 标签。这些空白细胞按标志基因确实属于对应谱系（T/NK 99.5%、恶性 98.3%、内皮 92.7%）。合作方自己的状态列写的是“证据不完整”',
         effect='无：方法 3 用上游的恶性细胞标注，不用 Level 1。标签缺失本身仍在，会影响后续重建'),
    dict(problem='其他队列空白', fact='全部 1,049,602 个细胞中 11.0% 无标签：E-MTAB 13.0%（上游“上皮细胞”38% 空白）、GSE189357 10.0%、胶质瘤 5.6%、BRCA 3.6%',
         effect='无：方法 2 用整份样本，方法 3 用上游的恶性细胞标注。会影响后续重建'),
    dict(problem='NK 标签不纯', fact='92 个 NK 标签组中有 25 组（约 39% 的 NK 标签细胞）CD3D 检出率 ≥30%，即混有 CD3+ 细胞毒性 T 细胞',
         effect='无：选择不用免疫细胞的标签。会影响后续重建'),
    dict(problem='胶质瘤癌种', fact='33 个参考全记为 LGG；公共记录是 21 个胶质母细胞瘤（含两个 ST 患者）、6 个少突胶质细胞瘤、6 个 IDH 突变星形细胞瘤',
         effect='无：选择不读癌种。记录有误，按癌种划候选池时会用到'),
    dict(problem='肺癌亚型', fact='41 个参考全记为 NSCLC_NOS，公共记录可区分腺癌和鳞癌', effect='无。记录不完整'),
    dict(problem='肺 ST 备注', fact='GSE189487 的 6 个 ST，备注里的病理阶段全部与 GEO 不符；引用的 PMID 35082377 是一篇高血压论文，正确的是 36434043', effect='无。记录有误'),
    dict(problem='cell_count 字段', fact='93/103 与文件实际细胞数不符，多数只差几个；P20_T1 记 30,766，实际 26,541', effect='无。记录有误'),
]


def whole(path):
    """Read sum of a whole sample from its pseudobulk probe (ST: one vector; SC: one row per label group)."""
    z = np.load(path, allow_pickle=False)
    counts = z['counts'] if z['counts'].ndim == 1 else z['counts'].sum(axis=0)
    return pd.Series(counts.astype(float), index=z['genes'])


def malignant(path):
    """Read sum over the cells the upstream authors labelled malignant, and how many there are."""
    z = np.load(path, allow_pickle=False)
    rows = np.isin(z['source_groups'], MALIGNANT)
    return pd.Series(z['source_counts'][rows].sum(axis=0).astype(float), index=z['genes']), int(z['source_cells'][rows].sum())


def identity(counts):
    """What the identity filter needs from one sample: total reads, sex call, reads of the on/off genes (NaN when not in the file)."""
    y, x = counts.reindex(MALE).sum(), counts.get('XIST', 0.0)
    sex = 'male' if y >= 20 and y / counts.sum() * 1e6 >= 5 and y > RATIO * x else 'female' if x >= 20 and x > RATIO * y else 'unclear'
    return dict(total=counts.sum(), sex=sex, **counts.reindex(ONOFF).to_dict())


def conflict(a, b):
    """Why two samples cannot be one person, from their identity() records; '' when nothing says so."""
    why = ['性别相反'] if {a['sex'], b['sex']} == {'male', 'female'} else []
    why += [g for g in ONOFF if any(x[g] >= PRESENT and y[g] <= ABSENT and x[g] / x['total'] * y['total'] >= EXPECTED for x, y in [(a, b), (b, a)])]
    return '；'.join(why)


def strict(genes):
    """Genes that do not identify a person (sex-linked, HLA, IG / TCR segments, germline on/off) and are not mitochondrial or ribosomal."""
    genes = pd.Index(genes)
    return ~(genes.isin(PERSON_GENES) | genes.str.startswith(PERSON_PREFIX))


def score(st, ref):
    """Pearson correlation of log CPM on the shared genes that either sample expresses at MIN_CPM."""
    genes = st.index.intersection(ref.index)
    a, b = st[genes].to_numpy(), ref[genes].to_numpy()
    a, b = a / a.sum() * 1e6, b / b.sum() * 1e6
    keep = strict(genes) & ((a >= MIN_CPM) | (b >= MIN_CPM))
    return float(np.corrcoef(np.log1p(a[keep]), np.log1p(b[keep]))[0, 1])


def pair_table(sts, refs, probe):
    """One row per ST and reference with enough malignant cells: identity conflict and tumour-profile score."""
    st = {s: whole(probe / 'probe/st' / f'{s}.npz') for s in sts.st_id}
    ref = {r: malignant(probe / 'source/sc' / f'{r}.npz') for r in refs.sc_id}
    who = {**{s: identity(v) for s, v in st.items()}, **{r: identity(whole(probe / 'probe/sc' / f'{r}.npz')) for r in refs.sc_id}}
    return pd.DataFrame([dict(st_id=s.st_id, sc_id=r.sc_id, same_cohort=r.cohort == s.sc_cohort, immune_only=r.immune_only, same_patient=r.sc_id == s.evaluation_sc_id,
                              st_sex=who[s.st_id]['sex'], sc_sex=who[r.sc_id]['sex'], malignant_cells=ref[r.sc_id][1], excluded=conflict(who[s.st_id], who[r.sc_id]),
                              score=score(st[s.st_id], ref[r.sc_id][0]))
                         for s in sts.itertuples() for r in refs.itertuples() if ref[r.sc_id][1] >= MIN_CELLS])


def select(pairs):
    """Per ST: the best-scoring candidate that passed the identity filter, and where the same-patient reference stands."""
    rows = []
    for st_id, g in pairs.sort_values(['score', 'sc_id'], ascending=[False, True]).groupby('st_id', sort=False):
        kept, same = g[g.excluded.eq('')], g[g.same_patient]
        t = same.score.iloc[0] if len(same) else np.nan
        rows.append(dict(st_id=st_id, candidates=len(g), kept=len(kept), pick=kept.sc_id.iloc[0] if len(kept) else None, score=kept.score.iloc[0] if len(kept) else None,
                         same_patient=same.sc_id.iloc[0] if len(same) else None,
                         rank=int((kept.score > t).sum()) + 1 if len(same) and same.excluded.iloc[0] == '' else None,
                         rank_unfiltered=int((g.score > t).sum()) + 1 if len(same) else None))
    return pd.DataFrame(rows)


def topk(rank):
    """Sections whose same-patient reference is within the first 1, 3 and 5 places (a reference removed by the filter has no place)."""
    return {f'top{k}': int((rank <= k).sum()) for k in (1, 3, 5)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--base', type=Path, required=True, help='chain evaluation directory: report_data.json (tables sts, scs, runs.C)')
    ap.add_argument('--probe', type=Path, required=True, help='label audit directory: probe/st, probe/sc, source/sc')
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True)                          # fails when the directory exists: earlier results are never overwritten
    data = json.loads((args.base / 'report_data.json').read_text())    # the chain's in-memory tables; no derived meta file exists
    sts, refs = pd.DataFrame(data['sts']), pd.DataFrame(data['scs'])
    sts = sts[sts.benchmark_track.eq('tumor_delivery')]
    pairs = pair_table(sts, refs, args.probe)
    keep = pairs.same_cohort & ~pairs.immune_only
    pairs['rank'] = pairs[keep & pairs.excluded.eq('')].groupby('st_id').score.rank(ascending=False, method='min')   # place among the candidates that passed the filter
    pool = pairs[keep]
    by_st = sts[['st_id', 'cohort', 'sc_cohort', 'patient']].merge(select(pool), on='st_id').sort_values(['sc_cohort', 'st_id'])
    by_st['hit'] = by_st.pick.eq(by_st.same_patient)
    ev, none = by_st[by_st.same_patient.notna()], by_st[by_st.same_patient.isna()]
    wide = select(pairs).set_index('st_id').loc[ev.st_id]  # every reference with enough malignant cells as a candidate
    immune = refs.set_index('sc_id').immune_only
    short = sorted(set(immune.index[~immune]) - set(pairs.sc_id))
    run = data['runs']['C']
    ga = next(s for s in run['summary'] if (s['method'], s['metric'], s['view'], s['cancer']) == ('median', 'certainty', 'within', 'all'))
    scored = {s['st_id'] for s in run['samples'] if (s['method'], s['metric'], s['view'], s['eligible']) == ('median', 'certainty', 'within', True)}
    ga_pairs = pd.DataFrame([p for p in run['pairs'] if p['st_id'] in scored and p['certainty_rank_within'] is not None])   # the pairs GA ranked for the comparison row
    classes, certainty = pd.to_numeric(ga_pairs.n_classes), ga_pairs.certainty.astype(float)
    formula_note = (f'GA 对比行：设置 C（关闭平台校正，各细胞类型的先验相同），{len(scored)} 个 ST 的 {len(ga_pairs)} 个同队列配对；K 为 {classes.min():.0f}–{classes.max():.0f}，'
                    f'分数（Certainty 的 spot 中位数）为 {certainty.min():.3f}–{certainty.max():.3f}，即 uncertainty 的 spot 中位数为 {1 - certainty.max():.3f}–{1 - certainty.min():.3f}。'
                    'uncertainty 只用于这一行：方法 2 + 3 的分数是相关系数 r，不计算 uncertainty。'
                    '代码：revise/utils/confidence.py 的 entropy_certainty；scripts/ga_reference_selection.py 的 identity、conflict、score。')
    compare = [dict(name='方法 2 + 3：身份筛选 + 肿瘤表达谱匹配（本页）', pool=f'同队列，平均 {ev.candidates.mean():.1f} 份', n_st=len(ev), **topk(ev['rank'])),
               dict(name='仅方法 3：不做身份筛选', pool=f'同队列，平均 {ev.candidates.mean():.1f} 份', n_st=len(ev), **topk(ev.rank_unfiltered)),
               dict(name='方法 2 + 3，扩大候选', pool=f'全部 {wide.candidates.max()} 份恶性细胞足够的 reference', n_st=len(ev), **topk(wide['rank'])),
               dict(name='GA（C · Certainty · Median）', pool='同队列', n_st=ga['n_st'], top1=ga['top1_hits'], top3=ga['top3_hits'], top5=ga['top5_hits'])]
    result = (f'{len(ev)} 个有同患者候选的肿瘤 ST 中，选中同患者 reference 的有 {ev.hit.sum()} 个（{ev.patient.nunique()} 位患者里 {ev.groupby("patient").hit.all().sum()} 位的 ST 全部选对）。'
              f'不做身份筛选、只按相关系数排是 {(ev.rank_unfiltered == 1).sum()} 个；GA（C · Certainty · Median，同队列）是 {ga["top1_hits"]} 个。'
              f'身份筛选把每个 ST 平均 {ev.candidates.mean():.1f} 份候选减到 {ev.kept.mean():.1f} 份，同患者 reference 被排除 {ev["rank"].isna().sum()} 次。'
              f'把候选扩大到全部 {wide.candidates.max()} 份恶性细胞足够的 reference（不限队列和癌种），选中 {(wide.pick.to_numpy() == ev.same_patient.to_numpy()).sum()} 个，'
              f'其中 {(wide.pick.to_numpy() == ev.pick.to_numpy()).sum()} 个 ST 选的仍是同一份。')
    limits = [
        f'只用于肿瘤 ST，且 reference 要有不少于 {MIN_CELLS} 个恶性细胞：{len(short)} 份非纯免疫的 reference 不够（{"、".join(short)}），不能作候选。',
        f'候选里没有同患者 reference 时仍会给出一份：表中 {len(none)} 个这样的 ST 照样有“选中的 reference”，相关系数 {none.score.min():.2f}–{none.score.max():.2f}。'
        f'选错的 {(~ev.hit).sum()} 个 ST 是 {ev[~ev.hit].score.min():.2f}–{ev[~ev.hit].score.max():.2f}，选对的是 {ev[ev.hit].score.min():.2f}–{ev[ev.hit].score.max():.2f}：只看相关系数的高低，分不出选得对不对。',
        '结果是在同一批 ST 上事后得到的，不是新数据上的验证。规划时在同队列候选下还试过其他写法（挑基因的办法、肿瘤细胞标签、身份筛选的宽严不同），选中 11–18 个'
        '（用 Level 1 标签的写法只有 17 个 ST 可评）；高于 16 个的写法都要用候选池的平均表达。明细见回执。',
    ]
    note = (f'原 12 项中有 2 项已由方法 2 + 3 解决，不再列入。E-MTAB 分选信息未记录：纯免疫库没有恶性细胞，方法 3 选不到它（{immune.sum()} 份纯免疫库里 {(immune & ~immune.index.isin(pairs.sc_id)).sum()} 份'
            f'恶性细胞不足 {MIN_CELLS} 个；全部 reference 都作候选时，纯免疫库被选中 {immune[wide.pick].sum()} 次）。GBM030 / GBM037 的性别记录与表达相反：方法 2 的性别从表达量判断，不读记录。'
            '问题来源：docs/development/ga-metadata-label-audit-receipt-20261104.json。')
    pairs.to_csv(args.out / 'selection_pairs.csv', index=False)
    by_st.to_csv(args.out / 'selection_by_st.csv', index=False)
    columns = refs[refs.sc_id.isin(pool.sc_id)].sort_values(['cohort', 'sc_id'])[['sc_id', 'cohort', 'patient']]
    payload = dict(date=time.strftime('%Y-%m-%d'), result=result, rules=RULES, formulas=FORMULAS, formula_note=formula_note, limits=limits, compare=compare, sts=records(by_st), refs=records(columns),
                   pairs=records(pool[['st_id', 'sc_id', 'score', 'rank', 'excluded', 'same_patient', 'malignant_cells']]), problems=PROBLEMS, note=note,
                   ga_report=os.path.relpath(args.base / 'report.html', args.out))
    encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False).replace('</', '<\\/')
    template = (Path(__file__).resolve().parent / 'ga_reference_selection_report.html').read_text()
    (args.out / 'report.html').write_text(template.replace('__DATA__', encoded))
    print(json.dumps({'evaluated_st': len(ev), 'same_patient_picked': int(ev.hit.sum()), 'tumour_st': len(by_st), 'pairs': len(pairs)}))


if __name__ == '__main__':
    main()
