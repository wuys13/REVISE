#!/usr/bin/env python3
"""Fig. 3 example sections: Raw vs REVISE panels in the style of the old Fig. 5 (reproduce/case/VisiumHD_sp_SVC.ipynb).

For each example section (panel b of the Fig. 3 sketch without the colorectal cancer P2 sections, which a later figure
uses; user requests 2026-12-15; ovary, hippocampus and cerebellum tiles replaced after the biological review):
  1. UMAP of Raw and of REVISE, coloured by Level1 (of the distinct profiles: identical embeddings collapsed, as in the
     A1 protocol graph; each takes the majority Level1 of its units). On sST a Raw point is a spot profile; the most
     abundant type is drawn underneath the others (user decision 2026-12-16, CID4465);
  2. spatial plot of Raw and of REVISE, each coloured by its own Leiden clusters at the section's A1 resolution
     (selected on Raw, or Raw-cell on sST, from 0.3 / 0.5 / 0.8: the Fig. 3 default); a REVISE cluster matched to a
     Raw cluster (Hungarian assignment on the units both share) takes that cluster's colour;
  3. bars of A1_ARI, A1_NMI, A5_TMP, A5_MER, Raw vs REVISE, read from the Fig. 3 long table;
  4. marker dot plot of Raw and of REVISE grouped by Level1. Markers are chosen in the single-cell reference only
     (canonical markers of each type first, else the A5 reference genes; a gene must be specific to its type in the
     reference), then tested in each method: on-target units vs the rest (one-sided Wilcoxon, BH over the section's
     tests, log2 fold change, AUROC). A marker is significant in a method when q < 0.05, log2FC >= 1 and AUROC >= 0.7.
     Caveat: the groups are REVISE's Level1 labels for both methods, and REVISE's expression is built from the
     reference profile of each cell's label, so REVISE's on-target significance is largely by construction.

The clusters and embeddings are not stored by the A1 run (its per-unit tables went to notebook-local scratch), so
`extract` reruns the stored --cluster-only command of Raw (Raw-cell on sST) and REVISE of each section, unchanged
except for its output paths, inside a process that records what the scorer computes: the block it scores (log-
normalised expression, Level1, coordinates), the PCA embedding and the Leiden clusters. ARI and NMI recomputed from
those must equal the stored rows; the resolution Raw selects again must equal the stored one.

  extract        : QZ, all sections (one subprocess each, in parallel); writes <out>/<sid>/{Raw,REVISE}.npz + json,
                   markers.csv (reference / Raw / REVISE statistics of the candidate markers) and match.json.
  extract-sample : QZ, one section (called by extract).
  plot           : QZ (next to the data), from the extracted files and fig3_long_bcd.csv; one PNG + PDF per section,
                   all_sections.pdf, summary.csv, marker_audit.csv.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import textwrap
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

R = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
A1_ROOT = R / 'tier1_a1_raw_resolution_20261214'
OUT_ROOT = R / 'fig3_examples_20261215'
SCRATCH = Path('/root/revise_scratch/fig3_examples_20261215')
LOCAL_ENV = Path('/root/revise_envs/rescore_20261209')

# panel b tiles of docs/development/fig3-layout-sketch.html (panel_b_data/index.json), in page order: all 12 (user,
# 2026-12-17: the PDF holds every section the html shows). Earlier lists left out the three colorectal cancer P2
# sections and replaced three tiles (2026-12-15); those replacements are tumor_ovary_cosmx, model_zebrafish and
# model_mouse_brain, kept among CANDIDATES below.
TILES = [
    ('ist_breast', 'Xenium__10x-FFPE__Rep1', 'iST'),
    ('ist_colon', 'CosMx-SMI__SPATCH__COAD-cosmx-6k', 'iST'),
    ('hst_colon', 'Visium-HD__SPATCH__COAD-visium-hd-ff', 'hST'),
    ('hst_crc_p5', 'Visium-HD__10x-CRC__P5CRC', 'hST'),
    ('sst_lung', 'Visium__E-MTAB-13530__P24-T1', 'sST'),
    ('sst_breast', 'Visium__zenodo.4739739__CID4465', 'sST'),
    ('tumor_liver', 'CosMx-SMI__SPATCH__HCC-cosmx-6k', 'iST'),
    ('tumor_ovary', 'Visium-HD__SPATCH__OV-visium-hd-ff', 'hST'),
    ('normal_colon', 'Visium__10x-CRC__P5NAT', 'sST'),
    ('normal_colon_p3', 'Visium__10x-CRC__P3NAT', 'sST'),
    ('model_hippocampus', 'Xenium__Xenium-AD__FAD-1', 'iST'),
    ('model_cerebellum', 'Slide-seqV2__Slide-seqV2__cerebellum', 'hST'),
]
# 2026-12-18 (user: no P2CRC section in Fig. 3): ist_crc_p2 -> ist_breast (Xenium FFPE breast Rep1), hst_crc_p2 ->
# hst_colon (Visium HD fresh-frozen colon cancer, SPATCH), sst_crc_p2 -> sst_lung (Visium lung cancer P24-T1).
# Replaced by user decision 2026-12-15 after the biological review: Visium HD FF ovarian cancer (too sparse, 3/19 REVISE
# markers) -> CosMx 6K ovarian cancer; Xenium FAD_1 hippocampus (dense REVISE output, brain "T/B cells" with vascular
# profiles) and Slide-seqV2 cerebellum (17% "Fibroblast", 1-cell types) -> zebrafish 5 hpf and Visium mouse brain.
# replacement candidates (user, 2026-12-15: replace the ovary tile and the hippocampus / cerebellum tiles with doubtful
# labels); screened with the same extraction and review before any is adopted
CANDIDATES = [
    ('cand_ovary_hd_ffpe', 'Visium-HD__SPATCH__OV-visium-hd-ffpe', 'hST'),
    ('cand_ovary_cosmx', 'CosMx-SMI__SPATCH__OV-cosmx-6k', 'iST'),
    ('cand_zebrafish', 'Stereo-seq__Stereo-seq-zebrafish-5-hpf__zf5', 'hST'),
    ('cand_mouse_ad_cosmx', 'CosMx-SMI__CosMx-AD__fov01-08', 'iST'),
    ('cand_mouse_brain_visium', 'Visium__Visium-mouse-brain__ST-mouse-brain', 'sST'),
]
SELECTOR = {'iST': 'Raw', 'hST': 'Raw', 'sST': 'Raw-cell'}
N_SPATIAL, N_UMAP, MARKER_TOP = 60_000, 30_000, 10

# Canonical markers per Level1 name (keys compared lower-case, letters and digits only). Candidates only: a gene is drawn
# when it is among the section's shared genes and specific to its type in the single-cell reference (MARKER_ACCEPT).
_HUMAN = {
    'T': 'CD3D CD3E CD2 TRAC CD3G IL7R', 'CD4T': 'CD4 IL7R CD40LG CD3D CD3E', 'CD8T': 'CD8A CD8B GZMK CD3D CD3E',
    'Tprolif': 'MKI67 TOP2A CD3D', 'NK': 'NKG7 GNLY KLRD1 KLRF1 PRF1',
    'B': 'MS4A1 CD79A CD79B CD19 BANK1', 'Plasma': 'JCHAIN MZB1 IGKC IGHG1 XBP1 SDC1',
    'Monocyte': 'CD14 FCN1 S100A8 S100A9 LYZ VCAN CD300E', 'Mono_Macro': 'CD68 C1QA C1QB CD163 CD14 LYZ',
    'Macrophage': 'CD68 C1QA C1QB CD163 APOE MRC1', 'Macro': 'CD68 C1QA C1QB CD163 APOE MRC1',
    'Kupffer': 'MARCO CD5L VSIG4 C1QA', 'DC': 'LAMP3 CLEC9A CD1C FCER1A ITGAX',
    'cDC1': 'CLEC9A XCR1 IRF8', 'cDC2': 'CD1C FCER1A CLEC10A HLA-DQA1', 'mregDC': 'LAMP3 CCR7 FSCN1',
    'pDC': 'LILRA4 CLEC4C IL3RA IRF7', 'Neutrophil': 'CSF3R FCGR3B CXCR2 S100A8 G0S2',
    'Mast': 'TPSAB1 TPSB2 CPA3 KIT MS4A2', 'Fibroblast': 'COL1A1 COL1A2 DCN LUM PDGFRA COL3A1',
    'Pericyte': 'RGS5 PDGFRB NOTCH3 KCNJ8 CSPG4', 'SMC': 'MYH11 ACTA2 DES CNN1 TAGLN',
    'Vascular EC': 'PECAM1 VWF CDH5 CLDN5 PLVAP', 'Endothelial': 'PECAM1 VWF CDH5 CLDN5 PLVAP STAB2 CLEC4G',
    'Lymphatic EC': 'PROX1 LYVE1 CCL21 FLT4 MMRN1 PDPN', 'Gliacyte': 'PLP1 S100B SOX10 GFAP CDH19 NRXN1 PMP22',
    'Intestinal Epithelial': 'CA1 CA2 FABP1 AQP8 SLC26A3 GUCA2A KRT20 MUC2',
    'Tumor': 'CEACAM6 OLFM4 LGR5 CEACAM5 MKI67 EPCAM',
    'Epithelial': 'EPCAM KRT8 KRT18 KRT19 KRT7 CDH1 PAX8 WFDC2 GATA3 KRT20 CDH17',
    'Hepatocyte': 'ALB APOA1 APOA2 APOC3 TF HP SERPINA1',
}
_MOUSE = {
    'Astro': 'Gfap Aqp4 Aldh1l1 Gja1 Slc1a3', 'Astrocytes': 'Gfap Aqp4 Aldh1l1 Gja1 Slc39a12',
    'Bergmann': 'Gdf10 Hopx Slc1a3 Aqp4', 'Oligo': 'Mbp Plp1 Mobp Mog Opalin Gjc3',
    'Oligodendrocytes': 'Mbp Plp1 Mobp Mog Opalin', 'Polydendrocytes': 'Pdgfra Cspg4 Olig2',
    'Microglia': 'P2ry12 Tmem119 Cx3cr1 Hexb Siglech Csf1r', 'Macrophage': 'Mrc1 Lyve1 F13a1 Cd163 Pf4 Lyz2 C1qb',
    'Macrophages': 'Mrc1 Lyve1 F13a1 Cd163 Pf4 Lyz2 C1qb', 'Endo': 'Cldn5 Flt1 Ly6c1 Pecam1',
    'Endothelial': 'Cldn5 Flt1 Ly6c1 Pecam1', 'Fibroblast': 'Dcn Col1a1 Col1a2 Slc6a13',
    'Choroid': 'Ttr Kl Folr1', 'Ependymal': 'Foxj1 Ccdc153 Rarres2',
    'Granule': 'Gabra6 Cbln3 Neurod1 Pax6 Zic1 Cbln1 Grik2', 'Purkinje': 'Pcp2 Car8 Calb1', 'Golgi': 'Lgi2 Grm2',
    'MLI1': 'Sorcs3 Lypd6 Pvalb', 'MLI2': 'Nxph1 Cdh22 Pvalb', 'UBCs': 'Eomes Grm1',
    'Candelabrum': 'Klhl14', 'Lugaro': 'Htr2a', 'Globular': 'Htr2a',
    'CA': 'Neurod6 Wfs1 Fibcd1', 'DG': 'Prox1 C1ql2 Dsp', 'SUB': 'Nts Fn1',
    'L4 IT CTX': 'Rorb Rspo1', 'L5 IT CTX': 'Deptor Rorb', 'L5 PT CTX': 'Fezf2 Bcl11b Pou3f1',
    'L6 CT CTX': 'Foxp2 Syt6', 'L6 IT CTX': 'Osr1 Sulf1', 'L6b CTX': 'Nxph4 Cplx3 Ccn2',
    'Lamp5': 'Lamp5 Ndnf', 'Pvalb': 'Pvalb', 'Sst': 'Sst', 'Sst Chodl': 'Chodl Nos1', 'Sncg': 'Sncg', 'Vip': 'Vip',
    'TCell': 'Cd3e Cd3g Trbc2', 'BCell': 'Cd79a Cd79b Ms4a1 Cd19',
    'L2_3 IT CTX': 'Cux2 Otof Lamp5 Calb1', 'L4_5 IT CTX': 'Rorb Rspo1 Whrn', 'L5_6 IT CTX': 'Osr1 Tshz2 Sulf1',
}
_ZEBRAFISH = {                                  # 5 hpf embryo (ZESTA labels)
    'EVL_krt97': 'krt97 krt4 krt8 krt18a.1 cldne', 'Presumptive Ectoderm': 'sox3 sox19a sox2 her3',
    'Dorsal Margin': 'gsc chd noto dkk1b', 'Presumptive Mesoderm': 'tbxta tbx16 eve1 wnt8a',
    'Presumptive Endoderm, Presumptive Mesoderm': 'sox32 sox17 mixl1 gata5 ndr1',
}
# reference specificity a marker must reach (single-cell reference, on-target cells vs the rest)
MARKER_ACCEPT = dict(log2fc=1.0, auroc=0.65, frac_in=0.1)
# a reference-derived (non-canonical) marker must also be rare outside its type in the reference, and not a
# ubiquitous, MHC or immediate-early/stress gene (v4 picked MYL6, HLA-E, HLA-DRA, BTG1, FOSB, CXCR4 this way)
FALLBACK_MAX_FRAC_OUT = 0.35
HOUSEKEEPING = ('RPL', 'RPS', 'MT-', 'MRPL', 'MRPS', 'Rpl', 'Rps', 'mt-', 'Mrpl', 'Mrps', 'HLA-', 'H2-', 'rpl', 'rps',
                'mrpl', 'mrps')
NONSPECIFIC = {g for g in '''FOS FOSB JUN JUNB JUND EGR1 EGR2 EGR3 IER2 IER3 IER5 ATF3 BTG1 BTG2 DUSP1 DUSP6 ZFP36 KLF2 KLF4
    KLF6 NR4A1 NR4A2 HSPA1A HSPA1B HSPA8 HSP90AA1 DNAJB1 CXCR4 MYL6 MYL12A MYL12B TMSB4X TMSB10 ACTB ACTG1 B2M
    MALAT1 NEAT1 EEF1A1 TPT1 FTL FTH1 UBC'''.split()}
NONSPECIFIC |= {g[0] + g[1:].lower() for g in NONSPECIFIC} | {g.lower() for g in NONSPECIFIC}
# reference-derived genes reviewed by hand (v5) and not accepted as markers of the type they were picked for: no
# literature support for that type (SCT plasma, S100B cDC2, AP1S3 mast, Tmem163 B cell, Mctp1 macrophage) or an lncRNA
# (Airn granule, Rmst candelabrum). A type left without a marker is omitted from the dot plot (footnote).
NONSPECIFIC |= {'SCT', 'S100B', 'AP1S3', 'Airn', 'Rmst', 'Mctp1', 'Tmem163'}
LOG2FC_PSEUDOCOUNT = 0.01                                   # on the unlogged (per-10k) means; 1e-9 gave log2FC ~30
SIGNIFICANT = dict(q=0.05, log2fc=1.0, auroc=0.7)           # marker significant in a method
MIN_TYPE_UNITS = 20          # a Level1 type with fewer REVISE units gets no dot-plot row (cerebellum: 1 macrophage)
# sST Raw UMAP: a point is a spot profile and takes the majority Level1 of its REVISE cells, so the most abundant type
# covers most points (CID4465: 73% Epithelial cells, 93% Epithelial points). Its points are drawn first, underneath the
# other types (user decision 2026-12-16; a grey "mixed" class for spots without a >= 80% type was rejected).


def _canonical(types, genes):
    """{type: [canonical genes that are in `genes`]} for the Level1 names `types` (human and mouse tables)."""
    table = {}
    for source in (_HUMAN, _MOUSE, _ZEBRAFISH):
        for name, listed in source.items():
            table.setdefault(_key(name), []).extend(listed.split())
    have = set(genes)
    return {t: [g for g in dict.fromkeys(table.get(_key(t), [])) if g in have] for t in types}


def _marker_stats(x, genes, labels):
    """Rows (type, gene) of on-target vs rest statistics: fraction and mean (log-normalised) in and out, mean clipped
    at 1, log2 fold change of the unlogged means, AUROC and one-sided Mann-Whitney p (normal approximation with tie
    correction), and the type's rank among all types by mean expression (1 = highest)."""
    import numpy as np
    from scipy import sparse
    from scipy.stats import norm, rankdata
    x = x.toarray() if sparse.issparse(x) else np.asarray(x)
    x = x.astype(np.float64, copy=False)
    labels = np.asarray(labels)
    types = sorted(set(labels))
    masks = {t: labels == t for t in types}
    n = len(labels)
    rows = []
    for j, gene in enumerate(genes):
        v = x[:, j]
        ranks = rankdata(v)
        _, counts = np.unique(v, return_counts=True)
        tie = float((counts.astype(np.float64) ** 3 - counts).sum())
        means = {t: v[m].mean() for t, m in masks.items()}
        order = sorted(types, key=lambda t: -means[t])
        for t, m in masks.items():
            n1 = int(m.sum()); n0 = n - n1
            if n1 == 0 or n0 == 0:
                continue
            u = ranks[m].sum() - n1 * (n1 + 1) / 2
            sigma = np.sqrt(n1 * n0 / 12 * ((n + 1) - tie / (n * (n - 1))))
            z = (u - n1 * n0 / 2 - 0.5) / sigma if sigma > 0 else 0.0
            mean_in, mean_out = means[t], v[~m].mean()
            rows.append(dict(type=t, gene=gene, n_in=n1, frac_in=float((v[m] > 0).mean()),
                             frac_out=float((v[~m] > 0).mean()), mean_in=float(mean_in), mean_out=float(mean_out),
                             clip_in=float(np.minimum(v[m], 1).mean()),
                             log2fc=float(np.log2(np.expm1(mean_in) + 1e-9) - np.log2(np.expm1(mean_out) + 1e-9)),
                             auroc=float(u / (n1 * n0)), p=float(norm.sf(z)), type_rank=order.index(t) + 1))
    return rows


def _bh(p):
    import numpy as np
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1)
    return out


def _set(argv, flag, value):
    argv = list(argv)
    i = argv.index(flag)
    argv[i + 1] = str(value)
    return argv


# ------------------------------------------------------------------------------------------------ QZ: extraction
def _capture_case(tm, argv):
    """Run one scorer command in this process; return what the scorer computed for its (single, full-slice) block."""
    seen = {}
    block_metrics, leiden_at = tm._block_metrics, tm.leiden_at

    def block_hook(block, raw_block, paired, ctx):
        seen['block'], seen['ctx'] = block, ctx
        return block_metrics(block, raw_block, paired, ctx)

    def leiden_hook(emb, resolution, seed=0):
        clusters, info = leiden_at(emb, resolution, seed)
        seen.update(emb=emb, clusters=clusters, resolution=float(resolution), graph=info)
        return clusters, info

    tm._block_metrics, tm.leiden_at = block_hook, leiden_hook
    try:
        tm.main(argv[2:])
    finally:
        tm._block_metrics, tm.leiden_at = block_metrics, leiden_at
    return seen


def extract_sample(args):
    import numpy as np
    import pandas as pd
    import scanpy as sc
    from anndata import AnnData
    from scipy.optimize import linear_sum_assignment
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
    sys.path.insert(0, str(A1_ROOT / 'scripts'))
    import tier1_metrics as tm

    sid, modality = args.sample_id, args.modality
    out = Path(args.out) / sid
    out.mkdir(parents=True, exist_ok=True)
    stored_resolution = A1_ROOT / 'work' / sid / 'resolution.json'
    resolution_copy = out / 'resolution.json'
    shutil.copyfile(stored_resolution, resolution_copy)
    stored = json.loads(stored_resolution.read_text())
    selector = SELECTOR[modality]
    a5_markers, reference_args, kept, stats = None, None, {}, []
    # REVISE first: it reads the stored resolution; extra methods (name=receipt of their --cluster-only command, e.g.
    # the sST nucleus route) next; the selector last, which selects the resolution again
    extra = [tuple(item.split('=', 1)) for item in (getattr(args, 'method', None) or [])]
    # --revise-receipt: REVISE from another --cluster-only receipt (the sST nucleus route, 2026-12-17: in-spot nuclei)
    revise_receipt = getattr(args, 'revise_receipt', None)
    cases = ([('REVISE', Path(revise_receipt) if revise_receipt else A1_ROOT / 'work' / sid / 'REVISE' / 'receipt.json')]
             + [(name, Path(path)) for name, path in extra]
             + [(selector, A1_ROOT / 'work' / sid / selector / 'receipt.json')])
    for method, receipt_path in cases:
        receipt = json.loads(Path(receipt_path).read_text())
        argv = receipt['argv']
        argv = _set(argv, '--out', out / method / 'scoring.csv')
        argv = _set(argv, '--detail', SCRATCH / sid / method)
        argv = _set(argv, '--resolution-file', resolution_copy)
        (out / method).mkdir(exist_ok=True)
        (out / method / 'scoring.csv').unlink(missing_ok=True)
        start = time.monotonic()
        seen = _capture_case(tm, argv)
        block, ctx, emb, clusters = seen['block'], seen['ctx'], seen['emb'], seen['clusters']
        labels = block.obs['_label'].astype(str).to_numpy()
        if a5_markers is None:                            # the A5 markers (reference top Wilcoxon, shared genes)
            def option(flag, default=None):
                return argv[argv.index(flag) + 1] if flag in argv else default
            reference_args = (option('--reference'), option('--reference-label-col'),
                              option('--reference-scale', 'counts'))
            reference = sc.read_h5ad(reference_args[0], backed='r')
            a5_markers = tm.reference_markers(reference, reference_args[1], ctx.ab_genes, scale=reference_args[2], seed=0)
            reference.file.close()
            shared = [g for g in ctx.ab_genes if g in block.var_names]
            canonical = _canonical(sorted(set(labels)), shared)
            candidates = list(dict.fromkeys([g for v in canonical.values() for g in v] +
                                            [g for v in a5_markers.values() for g in v[:MARKER_TOP]]))
        present = [g for g in candidates if g in block.var_names]
        candidates = [g for g in candidates if g in present]
        for row in _marker_stats(block[:, present].X, present, labels):
            stats.append(dict(source=method, **row))
        rng = np.random.default_rng(0)
        n = block.n_obs
        spatial_rows = np.sort(rng.choice(n, N_SPATIAL, replace=False)) if n > N_SPATIAL else np.arange(n)
        label_names, label_codes = np.unique(labels, return_inverse=True)
        cluster_names, cluster_codes = np.unique(clusters.astype(str), return_inverse=True)
        kept[method] = (pd.Index(block.obs_names.astype(str)), cluster_names, cluster_codes,
                        np.asarray(block.obsm['spatial'], dtype=np.float64)[:, :2])
        # UMAP of the distinct profiles, as the A1 protocol graph collapses identical embeddings (sST: every cell of a
        # spot carries the spot profile in Raw-cell; REVISE cells of one type in one spot are identical). A distinct
        # profile takes the majority Level1 of its units (ties: the first type) and the cluster of its units.
        emb32 = np.asarray(emb, dtype=np.float32)
        _, first, inverse = np.unique(emb32, axis=0, return_index=True, return_inverse=True)
        inverse = np.asarray(inverse).ravel()
        tally = np.zeros((len(first), len(label_names)), dtype=np.int64)
        np.add.at(tally, (inverse, label_codes), 1)
        distinct_label = tally.argmax(1)
        distinct_size = tally.sum(1)
        rng = np.random.default_rng(1)
        m = len(first)
        picked = np.sort(rng.choice(m, N_UMAP, replace=False)) if m > N_UMAP else np.arange(m)
        tmp = AnnData(obs={'i': picked.astype(str)})
        tmp.obsm['X_pca'] = emb32[first[picked]]
        sc.pp.neighbors(tmp, n_neighbors=15, use_rep='X_pca', random_state=0)
        sc.tl.umap(tmp, random_state=0)
        umap_rows = first[picked]
        coords = np.asarray(block.obsm['spatial'], dtype=np.float32)[:, :2]
        np.savez_compressed(out / f'{method}.npz', x=coords[spatial_rows, 0], y=coords[spatial_rows, 1],
                            label=label_codes[spatial_rows].astype(np.int16),
                            cluster=cluster_codes[spatial_rows].astype(np.int16),
                            umap=tmp.obsm['X_umap'].astype(np.float32),
                            umap_label=distinct_label[picked].astype(np.int16),
                            umap_cluster=cluster_codes[umap_rows].astype(np.int16),
                            umap_units=distinct_size[picked].astype(np.int32),
                            umap_purity=(tally.max(1) / distinct_size)[picked].astype(np.float32))
        info = dict(sample_id=sid, modality=modality, method=method, n_units=int(n), n_genes=int(block.n_vars),
                    resolution=seen['resolution'], stored_resolution=stored['resolution'],
                    clusters=int(len(cluster_names)), graph=seen['graph'],
                    ARI=float(adjusted_rand_score(labels, clusters)),
                    NMI=float(normalized_mutual_info_score(labels, clusters)),
                    label_names=label_names.tolist(), cluster_names=cluster_names.tolist(),
                    label_counts=np.bincount(label_codes).tolist(),
                    cluster_counts=np.bincount(cluster_codes).tolist(),
                    spatial_rows=int(len(spatial_rows)), umap_rows=int(len(umap_rows)), distinct_profiles=int(m),
                    distinct_label_pure=float((tally.max(1) == distinct_size).mean()),
                    a5_markers=a5_markers, canonical=canonical,
                    elapsed_seconds=round(time.monotonic() - start, 1), host=os.uname().nodename,
                    source_receipt=str(receipt_path))
        if method == 'REVISE' and revise_receipt:
            info['revise_source'] = getattr(args, 'revise_source', None) or 'sST nucleus route (in-spot nuclei)'
        if method == selector:
            info['reselected'] = json.loads(resolution_copy.read_text())
        (out / f'{method}.json').write_text(json.dumps(info))
        print(f'{sid} {method}: n={n} res={seen["resolution"]} clusters={len(cluster_names)} '
              f'ARI={info["ARI"]:.4f} NMI={info["NMI"]:.4f} {info["elapsed_seconds"]}s', flush=True)
        del seen, block, ctx, emb, tmp

    # reference statistics of the candidates (the cells A5 derives its markers from: <= 2,000 per type, seed 0)
    from revise.utils.labels import normalize_cell_type_label
    reference = sc.read_h5ad(reference_args[0], backed='r')
    ref_labels = tm._clean_labels(reference.obs[reference_args[1]]).to_numpy()
    rng = np.random.default_rng(0)
    picked = []
    for label in pd.unique(ref_labels[pd.notna(ref_labels)]):
        rows = np.where(ref_labels == label)[0]
        if len(rows) >= 3:
            picked.append(rows if len(rows) <= tm.MARKER_MAX_CELLS else rng.choice(rows, tm.MARKER_MAX_CELLS, replace=False))
    rows = np.sort(np.concatenate(picked))
    ref = tm.lognorm(tm._take(reference, rows), reference_args[2])
    ref.var_names_make_unique()
    present = [g for g in candidates if g in ref.var_names]
    ref_types = np.array([normalize_cell_type_label(v) for v in ref_labels[rows]])
    for row in _marker_stats(ref[:, present].X, present, ref_types):
        stats.append(dict(source='reference', **row))
    reference.file.close()
    table = pd.DataFrame(stats)
    table['q'] = np.nan
    for source in table['source'].unique():
        sel = table['source'] == source
        table.loc[sel, 'q'] = _bh(table.loc[sel, 'p'])
    canon = {(_key(t), g) for t, genes in canonical.items() for g in genes}
    a5 = {(_key(t), g) for t, genes in a5_markers.items() for g in genes[:MARKER_TOP]}
    table['canonical'] = [(_key(t), g) in canon for t, g in zip(table['type'], table['gene'])]
    table['a5_marker'] = [(_key(t), g) in a5 for t, g in zip(table['type'], table['gene'])]
    table.to_csv(out / 'markers.csv', index=False)

    # colour matching: each REVISE cluster to at most one Raw cluster, maximising shared units (Hungarian)
    # (methods without shared units, e.g. nuclei: each unit takes the Raw cluster of its nearest Raw unit in space)
    from scipy.spatial import cKDTree
    raw_ids, raw_names, raw_codes, raw_xy = kept[selector]
    matches, notes = {}, {}
    for method in kept:
        if method == selector:
            continue
        rev_ids, rev_names, rev_codes, rev_xy = kept[method]
        common = raw_ids.intersection(rev_ids)
        if len(common) >= 0.5 * len(rev_ids):
            a = raw_codes[raw_ids.get_indexer(common)]
            b = rev_codes[rev_ids.get_indexer(common)]
            how = f'shared units ({len(common)})'
        else:
            _, nearest = cKDTree(raw_xy).query(rev_xy)
            a, b = raw_codes[nearest], rev_codes
            how = 'nearest Raw unit in space'
        table = np.zeros((len(raw_names), len(rev_names)), dtype=np.int64)
        np.add.at(table, (a, b), 1)
        r, c = linear_sum_assignment(-table)
        matches[method] = {str(rev_names[j]): str(raw_names[i]) for i, j in zip(r, c) if table[i, j] > 0}
        notes[method] = how
    rev_ids = kept['REVISE'][0]
    common = raw_ids.intersection(rev_ids)
    (out / 'match.json').write_text(json.dumps(dict(common_units=int(len(common)), raw_units=int(len(raw_ids)),
                                                    revise_units=int(len(rev_ids)), revise_to_raw=matches['REVISE'],
                                                    to_raw=matches, how=notes)))
    print(f'{sid}: markers {len(candidates)} candidates; {len(common)} shared units, '
          + '; '.join(f'{m}: {len(v)} clusters matched by {notes[m]}' for m, v in matches.items()), flush=True)
    shutil.rmtree(SCRATCH / sid, ignore_errors=True)
    (out / 'done.json').write_text(json.dumps(dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))))


def extract(args):
    env = dict(os.environ, PYTHONPATH=str(LOCAL_ENV / 'optional'),
               REVISE_TIER1_PACKAGE_ROOT=str(LOCAL_ENV / 'package'), MPLBACKEND='Agg', NUMPY_MADVISE_HUGEPAGE='0',
               OMP_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads), NUMBA_NUM_THREADS=str(args.threads))
    python = str(LOCAL_ENV / 'venv' / 'bin' / 'python')
    todo = list(dict.fromkeys((sid, m) for _, sid, m in TILES + CANDIDATES if (args.only is None or sid in args.only)
                              and not (Path(args.out) / sid / 'done.json').is_file()))

    receipts = dict(item.split('=', 1) for item in (args.revise_receipt or []))

    def one(case):
        sid, modality = case
        log = Path(args.out) / sid / 'extract.log'
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open('w') as handle:
            extra = ['--revise-receipt', receipts[sid]] if sid in receipts else []
            code = subprocess.run([python, '-u', __file__, 'extract-sample', '--sample-id', sid, '--modality', modality,
                                   '--out', args.out] + extra, env=env, stdout=handle, stderr=subprocess.STDOUT, check=False).returncode
        print(time.strftime('%H:%M:%S'), sid, 'exit', code, flush=True)
        return code

    with ThreadPoolExecutor(args.workers) as pool:
        codes = list(pool.map(one, todo))
    print('DONE', {sid: code for (sid, _), code in zip(todo, codes)}, flush=True)


# ------------------------------------------------------------------------------------------------ local: figures
TITLE = {
    'ist_breast': 'Xenium · breast cancer Rep1', 'hst_colon': 'Visium HD FF · colon cancer (SPATCH)',
    'sst_lung': 'Visium · lung cancer P24-T1',
    'ist_crc_p2': 'Xenium · colorectal cancer P2', 'hst_crc_p2': 'Visium HD · colorectal cancer P2',
    'sst_crc_p2': 'Visium · colorectal cancer P2',
    'ist_colon': 'CosMx 6K · colon cancer (SPATCH)', 'hst_crc_p5': 'Visium HD · colorectal cancer P5',
    'sst_breast': 'Visium · breast cancer CID4465',
    'tumor_liver': 'CosMx 6K · liver cancer (SPATCH)', 'tumor_ovary': 'Visium HD FF · ovarian cancer (SPATCH)',
    'normal_colon': 'Visium · normal colon P5NAT', 'normal_colon_p3': 'Visium · normal colon P3NAT',
    'model_hippocampus': 'Xenium · mouse brain FAD_1', 'model_cerebellum': 'Slide-seqV2 · mouse cerebellum',
    'tumor_ovary_cosmx': 'CosMx 6K · ovarian cancer (SPATCH)', 'model_zebrafish': 'Stereo-seq · zebrafish embryo 5 hpf',
    'model_mouse_brain': 'Visium · mouse brain',
    'cand_ovary_hd_ffpe': 'Visium HD FFPE · ovarian cancer (SPATCH)', 'cand_ovary_cosmx': 'CosMx 6K · ovarian cancer (SPATCH)',
    'cand_zebrafish': 'Stereo-seq · zebrafish embryo 5 hpf', 'cand_mouse_ad_cosmx': 'CosMx · mouse brain AD fov01-08',
    'cand_mouse_brain_visium': 'Visium · mouse brain',
}
RAW_NAME = {'iST': 'Raw', 'hST': 'Raw', 'sST': 'Raw (spot profile per cell)'}
BLUE, PINK = '#6fa3d0', '#ef8f8b'          # the two bar colours of the old Fig. 5d
PALETTE = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22',
           '#17becf', '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#c5b0d5', '#c49c94', '#f7b6d2', '#c7c7c7',
           '#dbdb8d', '#9edae5', '#393b79', '#637939', '#8c6d31', '#843c39', '#7b4173', '#3182bd', '#e6550d',
           '#31a354', '#756bb1', '#636363']


def _short(name, width=22):
    """Type names for axis labels and legends: long ones (zebrafish 'Presumptive Endoderm, Presumptive Mesoderm') are
    wrapped onto two lines."""
    import textwrap
    return '\n'.join(textwrap.wrap(str(name), width)) if len(str(name)) > width else str(name)


def _key(name):
    return ''.join(ch for ch in str(name).lower() if ch.isalnum())


def _cluster_colors(n):
    """Leiden clusters get their own palette (tab20, tab20b, tab20c), so they are not read as Level1 colours."""
    import matplotlib
    import matplotlib.colors as mcolors
    pool = [mcolors.to_hex(matplotlib.colormaps[name](i)) for name in ('tab20', 'tab20b', 'tab20c') for i in range(20)]
    pool = pool[0::2] + pool[1::2]                 # saturated shades first
    # beyond 60 clusters (Raw on Visium HD OV: 110) the smallest ones are light grey; an hsv ramp gave the largest
    # clusters near-identical reds (v6)
    return pool[:n] + ['#d9d9d9'] * max(0, n - len(pool))


def _metric_values(long, sid):
    out = {}
    for method in ('Raw', 'REVISE'):
        rows = long[(long.sample_id == sid) & (long.method == method)].set_index('metric')['value']
        out[method] = {m: float(rows[m]) for m in ('A1_ARI', 'A1_NMI', 'A5_TMP', 'A5_MER') if m in rows}
    return out


def select_markers(markers, types, per_type=None):
    """Markers per Level1 type, chosen in the single-cell reference only (so the choice does not favour either method):
    canonical genes of the type first, then the A5 reference genes (housekeeping prefixes excluded, and the type must
    be the reference's top type for the gene, at most 35% of other cells may express it, and ubiquitous / MHC /
    immediate-early genes are excluded). A gene qualifies when, in the reference, log2FC >= 1, AUROC >= 0.65 and
    at least 10% of the type's cells express it; candidates are ranked by reference AUROC. Two per type (one when there
    are more than 12 types), each gene used once. Returns (types in order, {type: [genes]}, {type: [source per gene]})."""
    ref = markers[markers['source'] == 'reference']
    ref = ref.assign(k=ref['type'].map(_key))
    per_type = per_type or (2 if len(types) <= 12 else 1)
    order, groups, kinds, used = [], {}, {}, set()
    for t in types:
        rows = ref[ref['k'] == _key(t)]
        ok = rows[(rows['log2fc'] >= MARKER_ACCEPT['log2fc']) & (rows['auroc'] >= MARKER_ACCEPT['auroc'])
                  & (rows['frac_in'] >= MARKER_ACCEPT['frac_in']) & ~rows['gene'].isin(used)]
        canonical = ok[ok['canonical']].sort_values('auroc', ascending=False)
        fallback = ok[ok['a5_marker'] & ~ok['canonical'] & (ok['type_rank'] == 1)
                      & (ok['frac_out'] <= FALLBACK_MAX_FRAC_OUT) & ~ok['gene'].isin(NONSPECIFIC)
                      & ~ok['gene'].str.startswith(HOUSEKEEPING)].sort_values('auroc', ascending=False)
        picked = (list(canonical['gene']) + list(fallback['gene']))[:per_type]
        if picked:
            order.append(t)
            groups[t] = picked
            kinds[t] = ['canonical' if g in set(canonical['gene']) else 'reference' for g in picked]
            used.update(picked)
    return order, groups, kinds


def marker_audit(markers, order, groups, kinds, methods):
    """One row per drawn marker: reference and per-method on-target statistics and the significance call."""
    import pandas as pd
    rows = []
    for t in order:
        for g, kind in zip(groups[t], kinds[t]):
            row = dict(type=t, gene=g, chosen_from=kind)
            for source, name in [('reference', 'reference')] + [(m, n) for m, n in methods]:
                hit = markers[(markers['source'] == source) & (markers['type'].map(_key) == _key(t))
                              & (markers['gene'] == g)]
                if hit.empty:
                    continue
                h = hit.iloc[0]
                for col in ('frac_in', 'frac_out', 'log2fc', 'auroc', 'q', 'type_rank'):
                    row[f'{name}_{col}'] = h[col]
                if source != 'reference':
                    row[f'{name}_significant'] = bool(h['q'] < SIGNIFICANT['q'] and h['log2fc'] >= SIGNIFICANT['log2fc']
                                                      and h['auroc'] >= SIGNIFICANT['auroc'])
            rows.append(row)
    return pd.DataFrame(rows)


def _dot_matrix(markers, method, types, genes):
    import numpy as np
    sub = markers[markers['source'] == method].assign(k=lambda d: d['type'].map(_key)).set_index(['k', 'gene'])
    frac = np.full((len(types), len(genes)), np.nan)
    col = np.full_like(frac, np.nan)
    for a, t in enumerate(types):
        for b, g in enumerate(genes):
            if (_key(t), g) in sub.index:
                r = sub.loc[(_key(t), g)]
                frac[a, b], col[a, b] = r['frac_in'], r['clip_in']
    return frac, col


def plot_section(tile, sid, modality, folder, long, out_dir, pages=None):
    import matplotlib
    import pandas as pd
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.gridspec import GridSpec
    from matplotlib.lines import Line2D

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.linewidth': 0.6,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    raw_method = SELECTOR[modality]
    data = {m: np.load(folder / f'{m}.npz') for m in (raw_method, 'REVISE')}
    info = {m: json.loads((folder / f'{m}.json').read_text()) for m in (raw_method, 'REVISE')}
    metrics = _metric_values(long, sid)
    raw_label = RAW_NAME[modality]
    markers = pd.read_csv(folder / 'markers.csv')
    markers['log2fc'] = (np.log2(np.expm1(markers['mean_in']) + LOG2FC_PSEUDOCOUNT)
                         - np.log2(np.expm1(markers['mean_out']) + LOG2FC_PSEUDOCOUNT))
    canon = _canonical(sorted(set(markers['type'])), sorted(set(markers['gene'])))   # current tables, not extract's
    markers['canonical'] = [g in canon.get(t, ()) for t, g in zip(markers['type'], markers['gene'])]
    match = json.loads((folder / 'match.json').read_text())['revise_to_raw']

    # one Level1 palette for both methods, in order of REVISE abundance
    counts = {}
    for m in info:
        for name, c in zip(info[m]['label_names'], info[m]['label_counts']):
            counts[name] = counts.get(name, 0) + c
    types = sorted(counts, key=lambda t: -counts[t])
    hues = [c for c in PALETTE if c not in ('#7f7f7f', '#c7c7c7', '#636363')]   # no grey types (user, 2026-12-16)
    type_color = {t: hues[i % len(hues)] for i, t in enumerate(types)}

    fig = plt.figure(figsize=(7.2, 10.6))
    gs = GridSpec(5, 4, figure=fig, height_ratios=[1, 0.16, 1.15, 0.85, 1.5], hspace=0.45, wspace=0.25,
                  left=0.13, right=0.98, top=0.93, bottom=0.125)
    source = info['REVISE'].get('revise_source')
    fig.suptitle(f'{TITLE[tile]}  ({modality}; {sid})' + (f'\nREVISE = {source}' if source else ''), fontsize=9,
                 fontweight='bold', x=0.06, y=0.995, ha='left')

    def scatter(ax, x, y, colors, size, title, bottom=None):
        order = np.random.default_rng(0).permutation(len(x))
        if bottom is not None:                                 # these points first, under all others
            order = order[np.argsort(~np.asarray(bottom)[order], kind='stable')]
        ax.scatter(x[order], y[order], c=np.asarray(colors)[order], s=size, linewidths=0, rasterized=True)
        ax.set_title(title, fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
        for side in ax.spines.values():
            side.set_visible(False)

    # row 1: UMAP by Level1
    for j, m in enumerate((raw_method, 'REVISE')):
        ax = fig.add_subplot(gs[0, 2 * j:2 * j + 2])
        names = info[m]['label_names']
        colors = [type_color[names[c]] for c in data[m]['umap_label']]
        u = data[m]['umap']
        note = f'\n({len(u):,} distinct profiles)' if modality == 'sST' else ''
        bottom = None
        if modality == 'sST' and m == raw_method:              # majority Level1 per spot: the largest type underneath
            bottom = np.asarray([names[c] == types[0] for c in data[m]['umap_label']])
            note = f'\n({len(u):,} spot profiles, majority Level1; {_short(types[0], 40)} drawn underneath)'
        scatter(ax, u[:, 0], u[:, 1], colors, 0.6 if len(u) > 10_000 else 2,
                f'{raw_label if m == raw_method else "REVISE"} · UMAP, Level1' + note, bottom)
        ax.set_aspect('equal', adjustable='datalim')
    handles = [Line2D([], [], marker='o', ls='', ms=4, mec='none', mfc=type_color[t], label=_short(t)) for t in types]
    lax = fig.add_subplot(gs[1, :])
    lax.axis('off')
    lax.legend(handles=handles, loc='center', ncol=min(len(types), 6 if max(len(t) for t in types) <= 16 else 4), frameon=False, fontsize=6,
               handletextpad=0.1, columnspacing=0.9, title='Level1', title_fontsize=6)

    # row 2: spatial, each method by its own Leiden clusters at the A1 resolution. Raw clusters are coloured largest
    # first; a REVISE cluster matched to a Raw cluster (Hungarian assignment on shared units) takes its colour, the
    # others take the next free colours.
    rev = info['REVISE']
    raw_names = info[raw_method]['cluster_names']
    raw_size = np.asarray(info[raw_method]['cluster_counts'])
    rev_names = rev['cluster_names']
    rev_size = np.asarray(rev['cluster_counts'])
    pool = _cluster_colors(10 ** 4)
    distinct = sum(c != pool[-1] for c in pool)
    unmatched = sum(name not in match for name in rev_names)
    n_raw = min(len(raw_names), distinct - unmatched)           # the rest of Raw (smallest clusters) is grey
    raw_colors = {raw_names[i]: pool[k] if k < n_raw else pool[-1]
                  for k, i in enumerate(np.argsort(-raw_size, kind='stable'))}
    free = iter(pool[n_raw:])
    rev_colors = {}
    for i in np.argsort(-rev_size, kind='stable'):
        name = rev_names[i]
        rev_colors[name] = raw_colors[match[name]] if name in match else next(free)
    for j, m in enumerate((raw_method, 'REVISE')):
        ax = fig.add_subplot(gs[2, 2 * j:2 * j + 2])
        d = data[m]
        names = info[m]['cluster_names']
        lookup = raw_colors if m == raw_method else rev_colors
        colors = [lookup[names[c]] for c in d['cluster']]
        title = (f'{raw_label if m == raw_method else "REVISE"} · Leiden, resolution {info[m]["resolution"]:g} '
                 f'({info[m]["clusters"]} clusters)')
        n = len(d['x'])
        scatter(ax, d['x'], -d['y'], colors, 0.25 if n > 30_000 else 0.8 if n > 8_000 else 3, title)
        ax.set_aspect('equal', adjustable='datalim')

    # row 3: metric bars
    ax = fig.add_subplot(gs[3, 0:3])
    names = [('A1_ARI', 'ARI'), ('A1_NMI', 'NMI'), ('A5_TMP', 'TMP')]
    xs = np.arange(len(names))
    for k, (m, colour, label) in enumerate(((raw_method, BLUE, raw_label), ('REVISE', PINK, 'REVISE'))):
        key = 'Raw' if m == raw_method else 'REVISE'
        vals = [metrics[key].get(n, np.nan) for n, _ in names]
        bars = ax.bar(xs + (k - 0.5) * 0.36, vals, 0.34, color=colour, edgecolor='0.5', linewidth=0.4, label=label)
        ax.bar_label(bars, fmt='%.2f', padding=1.5, fontsize=6)
    ax.set_xticks(xs, [n for _, n in names])
    ax.set_ylim(0, 1.28); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel('Metric value')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False, fontsize=6, loc='upper left', ncol=2, bbox_to_anchor=(0, 1.02), borderaxespad=0)
    ax.set_title(f'A1 at resolution {rev["resolution"]:g} (selected on {"Raw-cell" if modality == "sST" else "Raw"}); '
                 f'TMP / MER: A5 markers (reference top 10)', fontsize=7)
    ax = fig.add_subplot(gs[3, 3])
    for k, (key, colour) in enumerate((('Raw', BLUE), ('REVISE', PINK))):
        v = metrics[key].get('A5_MER', np.nan)
        bar = ax.bar([k], [v - 1], 0.6, bottom=1, color=colour, edgecolor='0.5', linewidth=0.4)
        ax.bar_label(bar, labels=[f'{v:.1f}' if v < 1000 else f'{v:.1e}'], padding=1.5, fontsize=6)
    # MER (on/off mean-expression ratio) is unbounded: one section reaches millions when off-target expression is
    # nearly zero, so the axis is logarithmic (Fig. 3 normalises log MER); bars start at 1 (no enrichment)
    ax.set_yscale('log')
    ax.set_xticks([0.5], ['MER (log)'])
    ax.set_xlim(-0.6, 1.6)
    top = max(metrics['Raw'].get('A5_MER', 1), metrics['REVISE'].get('A5_MER', 1), 10)
    ax.set_ylim(1, top ** 1.15)
    ax.spines[['top', 'right']].set_visible(False)

    # row 4: marker dot plots, grouped by Level1; markers chosen in the reference (select_markers). A black ring marks
    # an on-target dot whose marker is significant in that method (q < 0.05, log2FC >= 1, type vs the rest).
    rev_counts = dict(zip(info['REVISE']['label_names'], info['REVISE']['label_counts']))
    few = [t for t in types if 0 < rev_counts.get(t, 0) < MIN_TYPE_UNITS]
    drawn_types = [t for t in types if rev_counts.get(t, 0) >= MIN_TYPE_UNITS]
    order, groups, kinds = select_markers(markers, drawn_types)
    omitted = [t for t in drawn_types if t not in groups]
    genes = [g for t in order for g in groups[t]]
    audit = marker_audit(markers, order, groups, kinds, [(raw_method, 'Raw'), ('REVISE', 'REVISE')])
    for j, m in enumerate((raw_method, 'REVISE')):
        ax = fig.add_subplot(gs[4, 2 * j:2 * j + 2])
        frac, col = _dot_matrix(markers, m, order, genes)
        yy, xx = np.meshgrid(np.arange(len(order)), np.arange(len(genes)), indexing='ij')
        ok = np.isfinite(frac)
        sc_ = ax.scatter(xx[ok], yy[ok], s=frac[ok] * 40, c=col[ok], cmap='YlOrRd', vmin=0, vmax=1,
                         edgecolors='0.3', linewidths=0.3)
        name = 'Raw' if m == raw_method else 'REVISE'
        sig = audit[f'{name}_significant'].fillna(False).to_numpy(bool) if f'{name}_significant' in audit else \
            np.zeros(len(audit), bool)
        on_x = [genes.index(g) for g in audit['gene']]
        on_y = [order.index(t) for t in audit['type']]
        ax.scatter(np.asarray(on_x)[sig], np.asarray(on_y)[sig], s=70, facecolors='none', edgecolors='k',
                   linewidths=0.8)
        labels = [g + ('' if k == 'canonical' else '†') for t in order for g, k in zip(groups[t], kinds[t])]
        ax.set_xticks(range(len(genes)), labels, rotation=90, fontsize=5.5)
        ax.set_yticks(range(len(order)), [_short(t, 16) if len(t) > 19 else t for t in order] if j == 0 else [], fontsize=6)
        ax.set_xlim(-0.7, len(genes) - 0.3); ax.set_ylim(len(order) - 0.5, -0.5)
        ax.set_title(f'{raw_label if m == raw_method else "REVISE"} · markers by Level1\n'
                     f'significant on target: {int(sig.sum())} / {len(audit)}', fontsize=7.5)
        x0 = 0
        for t in order:
            x0 += len(groups[t])
            ax.axvline(x0 - 0.5, color='0.85', lw=0.4, zorder=0)
        ax.tick_params(length=1.5)
    fig.text(0.13, 0.052, 'Ring: marker significant in that method (one-sided Wilcoxon of the type vs the rest, BH q < 0.05, '
             'log2FC ≥ 1, AUROC ≥ 0.7; types = REVISE Level1 in both).\nMarkers chosen in the single-cell reference only: canonical genes, † = reference gene '
             '(no canonical marker passed).'
             + ('\nRows omitted: ' + '; '.join(([f'no defensible marker: {", ".join(omitted)}'] if omitted else [])
                                                + ([f'< {MIN_TYPE_UNITS} cells: {", ".join(few)}'] if few else []))
                if omitted or few else ''), fontsize=5, color='0.3', va='center', linespacing=1.4)
    cax = fig.add_axes([0.66, 0.018, 0.14, 0.007])
    fig.colorbar(sc_, cax=cax, orientation='horizontal')
    cax.set_title('Mean expression (log-normalised, clipped at 1)', fontsize=5.5, pad=2)
    cax.tick_params(labelsize=5.5)
    for f in (0.2, 0.5, 1.0):
        fig.add_artist(Line2D([0.30 + f * 0.12], [0.024], marker='o', ls='', ms=np.sqrt(f * 40), mfc='0.6',
                              mec='0.3', mew=0.3, transform=fig.transFigure))
        fig.text(0.30 + f * 0.12, 0.008, f'{int(f * 100)}%', ha='center', fontsize=5.5)
    fig.text(0.29, 0.024, 'Fraction of units', ha='right', va='center', fontsize=5.5)

    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(out_dir / f'{tile}.{ext}', dpi=200)
    if pages is not None:
        pages.savefig(fig, dpi=200)
    plt.close(fig)
    audit.insert(0, 'tile', tile)
    summary = dict(tile=tile, sample_id=sid, modality=modality, resolution=rev['resolution'],
                   revise_clusters=rev['clusters'], raw_clusters=info[raw_method]['clusters'],
                   level1_types=len(types), markers=len(genes), types_omitted=";".join(omitted), types_too_few=";".join(few),
                   markers_significant_Raw=int(audit.get('Raw_significant', pd.Series(dtype=bool)).fillna(False).sum()),
                   markers_significant_REVISE=int(audit.get('REVISE_significant', pd.Series(dtype=bool)).fillna(False).sum()),
                   **{f'{k}_{m}': v for k in metrics for m, v in metrics[k].items()})
    return summary, audit


ROUTE_METHODS = [('Raw-cell', 'Raw (spot profile per cell)', 'Raw'), ('REVISE', 'REVISE today', 'REVISE'),
                 ('REVISE-nuclei', 'REVISE nuclei · in spot', 'REVISE-nuclei'),
                 ('REVISE-nuclei-all', 'REVISE nuclei · all cells', 'REVISE-nuclei-all'),
                 # pilot v2 (2026-12-17): the gap cells' expression in two modes, one column each
                 ('REVISE-nuclei-all-weighted', 'REVISE nuclei · all cells\n(gap: weighted)', 'REVISE-nuclei-all-weighted'),
                 ('REVISE-nuclei-all-nearest', 'REVISE nuclei · all cells\n(gap: nearest donor)', 'REVISE-nuclei-all-nearest')]
ROUTE_BAR_COLORS = [BLUE, PINK, '#d95f02', '#7570b3', '#1b9e77']
ROUTE_GAP_NOTE = 'gap cells typed by HEDeST and given same-type profiles of nearby spots.'
ROUTE_PILOT = 'pilot 2026-12-16'
ROUTE_SECTIONS = [
    ('GSE243280 Sample-1 · breast cancer (Visium, native H&E 0.55 µm/px)', 'Visium__GSE243280__Sample-1'),
    ('Visium mouse brain (native H&E 0.89 µm/px)', 'Visium__Visium-mouse-brain__ST-mouse-brain'),
    ('E-MTAB-13530 P11-T1 (Visium, hires H&E)', 'Visium__E-MTAB-13530__P11-T1'),
    ('E-MTAB-13530 P17-B2 (Visium, hires H&E)', 'Visium__E-MTAB-13530__P17-B2'),
    ('GSE210041 GSM6415705 (Visium, hires H&E)', 'Visium__GSE210041__GSM6415705'),
    ('zenodo CID4465 · breast cancer (Visium, hires H&E)', 'Visium__zenodo.4739739__CID4465'),
]


def plot_route_section(title, sid, folder, long, out_dir, pages=None, methods=ROUTE_METHODS, gap_note=ROUTE_GAP_NOTE,
                       pilot=ROUTE_PILOT):
    """The example-section page (rows: UMAP by Level1, spatial by Leiden, ARI / NMI / TMP / MER bars, marker dot plots)
    for more than two methods: Raw-cell, REVISE today and the sST nucleus route (in-spot cells and all cells). Same
    rules as plot_section; each method's dot plot is grouped by its own Level1; a cluster of a method is coloured as
    the Raw cluster it is matched to (match.json: shared units, or the nearest Raw unit for the nuclei)."""
    import matplotlib
    import pandas as pd
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.gridspec import GridSpec
    from matplotlib.lines import Line2D

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.linewidth': 0.6,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    methods = [m for m in methods if (folder / f'{m[0]}.json').is_file()]
    keys = [m for m, _, _ in methods]
    label = {m: name for m, name, _ in methods}
    long_key = {m: k for m, _, k in methods}
    raw_method = keys[0]
    data = {m: np.load(folder / f'{m}.npz') for m in keys}
    info = {m: json.loads((folder / f'{m}.json').read_text()) for m in keys}
    rows = long[long.sample_id == sid]
    metrics = {m: rows[rows.method == long_key[m]].set_index('metric')['value'].to_dict() for m in keys}
    markers = pd.read_csv(folder / 'markers.csv')
    markers['log2fc'] = (np.log2(np.expm1(markers['mean_in']) + LOG2FC_PSEUDOCOUNT)
                         - np.log2(np.expm1(markers['mean_out']) + LOG2FC_PSEUDOCOUNT))
    canon = _canonical(sorted(set(markers['type'])), sorted(set(markers['gene'])))
    markers['canonical'] = [g in canon.get(t, ()) for t, g in zip(markers['type'], markers['gene'])]
    match_all = json.loads((folder / 'match.json').read_text())
    to_raw = match_all.get('to_raw', {'REVISE': match_all['revise_to_raw']})

    counts = {}
    for m in keys:
        for name, c in zip(info[m]['label_names'], info[m]['label_counts']):
            counts[name] = counts.get(name, 0) + c
    types = sorted(counts, key=lambda t: -counts[t])
    hues = [c for c in PALETTE if c not in ('#7f7f7f', '#c7c7c7', '#636363')]
    type_color = {t: hues[i % len(hues)] for i, t in enumerate(types)}

    n = len(keys)
    fig = plt.figure(figsize=(3.6 * n, 10.6))
    gs = GridSpec(5, 2 * n, figure=fig, height_ratios=[1, 0.16, 1.15, 0.85, 1.5], hspace=0.45, wspace=0.3,
                  left=0.07, right=0.99, top=0.93, bottom=0.125)
    fig.suptitle(f'{title}  (sST; {sid}) · sST nucleus route, {pilot}', fontsize=9, fontweight='bold',
                 x=0.03, y=0.995, ha='left')

    def scatter(ax, x, y, colors, size, ttl, bottom=None):
        order = np.random.default_rng(0).permutation(len(x))
        if bottom is not None:
            order = order[np.argsort(~np.asarray(bottom)[order], kind='stable')]
        ax.scatter(x[order], y[order], c=np.asarray(colors)[order], s=size, linewidths=0, rasterized=True)
        ax.set_title(ttl, fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
        for side in ax.spines.values():
            side.set_visible(False)

    # row 1: UMAP by Level1 (distinct profiles)
    for j, m in enumerate(keys):
        ax = fig.add_subplot(gs[0, 2 * j:2 * j + 2])
        names = info[m]['label_names']
        colors = [type_color[names[c]] for c in data[m]['umap_label']]
        u = data[m]['umap']
        note = f'\n({info[m]["distinct_profiles"]:,} distinct profiles of {info[m]["n_units"]:,} cells)'
        bottom = None
        if m == raw_method:
            bottom = np.asarray([names[c] == types[0] for c in data[m]['umap_label']])
            note = f'\n({len(u):,} spot profiles, majority Level1;\n{_short(types[0], 40)} drawn underneath)'
        scatter(ax, u[:, 0], u[:, 1], colors, 0.6 if len(u) > 10_000 else 2, f'{label[m]} · UMAP, Level1' + note, bottom)
        ax.set_aspect('equal', adjustable='datalim')
    handles = [Line2D([], [], marker='o', ls='', ms=4, mec='none', mfc=type_color[t], label=_short(t)) for t in types]
    lax = fig.add_subplot(gs[1, :])
    lax.axis('off')
    lax.legend(handles=handles, loc='center', ncol=min(len(types), 10), frameon=False, fontsize=6,
               handletextpad=0.1, columnspacing=0.9, title='Level1', title_fontsize=6)

    # row 2: spatial by Leiden; Raw clusters coloured largest first, other methods' clusters take the colour of the
    # matched Raw cluster, unmatched ones take further colours (one pool for all methods, so no two unmatched
    # clusters of different methods share a colour)
    raw_names = info[raw_method]['cluster_names']
    raw_size = np.asarray(info[raw_method]['cluster_counts'])
    pool = _cluster_colors(10 ** 4)
    distinct = sum(c != pool[-1] for c in pool)
    unmatched = sum(name not in to_raw.get(m, {}) for m in keys[1:] for name in info[m]['cluster_names'])
    n_raw = min(len(raw_names), max(distinct - unmatched, 10))
    raw_colors = {raw_names[i]: pool[k] if k < n_raw else pool[-1]
                  for k, i in enumerate(np.argsort(-raw_size, kind='stable'))}
    free = iter(pool[n_raw:] + [pool[-1]] * 10 ** 4)
    colors_of = {raw_method: raw_colors}
    for m in keys[1:]:
        mapping, sizes, names = to_raw.get(m, {}), np.asarray(info[m]['cluster_counts']), info[m]['cluster_names']
        colors_of[m] = {}
        for i in np.argsort(-sizes, kind='stable'):
            colors_of[m][names[i]] = raw_colors[mapping[names[i]]] if names[i] in mapping else next(free)
    for j, m in enumerate(keys):
        ax = fig.add_subplot(gs[2, 2 * j:2 * j + 2])
        d = data[m]
        names = info[m]['cluster_names']
        colors = [colors_of[m][names[c]] for c in d['cluster']]
        npts = len(d['x'])
        scatter(ax, d['x'], -d['y'], colors, 0.2 if npts > 30_000 else 0.6 if npts > 8_000 else 2.5,
                f'{label[m]} · Leiden, res. {info[m]["resolution"]:g}\n({info[m]["clusters"]} clusters, '
                f'{info[m]["n_units"]:,} cells)')
        ax.set_aspect('equal', adjustable='datalim')

    # row 3: bars
    ax = fig.add_subplot(gs[3, 0:2 * n - 2])
    names = [('A1_ARI', 'ARI'), ('A1_NMI', 'NMI'), ('A5_TMP', 'TMP')]
    xs = np.arange(len(names))
    width = 0.8 / n
    for k, m in enumerate(keys):
        vals = [metrics[m].get(key, np.nan) for key, _ in names]
        bars = ax.bar(xs + (k - (n - 1) / 2) * width, vals, width * 0.94, color=ROUTE_BAR_COLORS[k], edgecolor='0.5',
                      linewidth=0.4, label=label[m].replace('\n', ' '))
        ax.bar_label(bars, fmt='%.2f', padding=1.5, fontsize=6)
    ax.set_xticks(xs, [nm for _, nm in names])
    ax.set_ylim(0, 1.28); ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel('Metric value')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False, fontsize=6, loc='upper left', ncol=n, bbox_to_anchor=(0, 1.02), borderaxespad=0)
    ax.set_title(f'A1 at resolution {info["REVISE"]["resolution"]:g} (selected on Raw-cell); TMP / MER: A5 markers '
                 f'(reference top 10)', fontsize=7)
    ax = fig.add_subplot(gs[3, 2 * n - 2:])
    mer = [metrics[m].get('A5_MER', np.nan) for m in keys]
    for k, v in enumerate(mer):
        bar = ax.bar([k], [v - 1], 0.7, bottom=1, color=ROUTE_BAR_COLORS[k], edgecolor='0.5', linewidth=0.4)
        ax.bar_label(bar, labels=[f'{v:.1f}' if v < 1000 else f'{v:.1e}'], padding=1.5, fontsize=6)
    ax.set_yscale('log')
    ax.set_xticks([(n - 1) / 2], ['MER (log)'])
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(1, max(np.nanmax(mer), 10) ** 1.15)
    ax.spines[['top', 'right']].set_visible(False)

    # row 4: marker dot plots, each method grouped by its own Level1 (Raw-cell: REVISE today's labels)
    revise_like = [m for m in keys if m != raw_method]
    rev_counts = {}
    for m in revise_like:
        for t, c in zip(info[m]['label_names'], info[m]['label_counts']):
            rev_counts[t] = max(rev_counts.get(t, 0), c)
    few = [t for t in types if 0 < rev_counts.get(t, 0) < MIN_TYPE_UNITS]
    drawn_types = [t for t in types if rev_counts.get(t, 0) >= MIN_TYPE_UNITS]
    order, groups, kinds = select_markers(markers, drawn_types)
    omitted = [t for t in drawn_types if t not in groups]
    genes = [g for t in order for g in groups[t]]
    audit = marker_audit(markers, order, groups, kinds, [(m, m) for m in keys])
    sig_counts = {}
    for j, m in enumerate(keys):
        ax = fig.add_subplot(gs[4, 2 * j:2 * j + 2])
        frac, col = _dot_matrix(markers, m, order, genes)
        yy, xx = np.meshgrid(np.arange(len(order)), np.arange(len(genes)), indexing='ij')
        ok = np.isfinite(frac)
        sc_ = ax.scatter(xx[ok], yy[ok], s=frac[ok] * 30, c=col[ok], cmap='YlOrRd', vmin=0, vmax=1,
                         edgecolors='0.3', linewidths=0.3)
        sig = audit[f'{m}_significant'].fillna(False).to_numpy(bool) if f'{m}_significant' in audit else \
            np.zeros(len(audit), bool)
        sig_counts[m] = int(sig.sum())
        on_x = [genes.index(g) for g in audit['gene']]
        on_y = [order.index(t) for t in audit['type']]
        ax.scatter(np.asarray(on_x)[sig], np.asarray(on_y)[sig], s=55, facecolors='none', edgecolors='k',
                   linewidths=0.8)
        ticks = [g + ('' if k == 'canonical' else '†') for t in order for g, k in zip(groups[t], kinds[t])]
        ax.set_xticks(range(len(genes)), ticks, rotation=90, fontsize=5)
        ax.set_yticks(range(len(order)), [_short(t, 16) if len(t) > 19 else t for t in order] if j == 0 else [],
                      fontsize=6)
        ax.set_xlim(-0.7, len(genes) - 0.3); ax.set_ylim(len(order) - 0.5, -0.5)
        one_line = label[m].replace('\n', ' ')
        ax.set_title(f'{one_line}\nmarkers by Level1 · significant on target: {sig_counts[m]} / {len(audit)}'
                     if '\n' in label[m] else
                     f'{label[m]} · markers by Level1\nsignificant on target: {sig_counts[m]} / {len(audit)}', fontsize=7.5)
        x0 = 0
        for t in order:
            x0 += len(groups[t])
            ax.axvline(x0 - 0.5, color='0.85', lw=0.4, zorder=0)
        ax.tick_params(length=1.5)
    fig.text(0.07, 0.062, 'Ring: marker significant in that method (one-sided Wilcoxon of the type vs the rest, BH q < 0.05, '
             'log2FC ≥ 1, AUROC ≥ 0.7). Groups: each REVISE column by its own Level1; Raw by REVISE today\'s Level1.\n'
             'Markers chosen in the single-cell reference only: canonical genes, † = reference gene (no canonical marker '
             'passed).\n' + textwrap.fill('Nucleus route: H&E nuclei (StarDist) as cells; in-spot types by the quota LAP on the '
                                          'image model (mhast_hand+hipt); ' + gap_note, 230)
             + ('\nRows omitted: ' + '; '.join(([f'no defensible marker: {", ".join(omitted)}'] if omitted else [])
                                                + ([f'< {MIN_TYPE_UNITS} cells: {", ".join(few)}'] if few else []))
                if omitted or few else ''), fontsize=5, color='0.3', va='center', linespacing=1.4)
    cax = fig.add_axes([0.66, 0.018, 0.12, 0.007])
    fig.colorbar(sc_, cax=cax, orientation='horizontal')
    cax.set_title('Mean expression (log-normalised, clipped at 1)', fontsize=5.5, pad=2)
    cax.tick_params(labelsize=5.5)
    for f in (0.2, 0.5, 1.0):
        fig.add_artist(Line2D([0.30 + f * 0.08], [0.024], marker='o', ls='', ms=np.sqrt(f * 30), mfc='0.6',
                              mec='0.3', mew=0.3, transform=fig.transFigure))
        fig.text(0.30 + f * 0.08, 0.008, f'{int(f * 100)}%', ha='center', fontsize=5.5)
    fig.text(0.29, 0.024, 'Fraction of units', ha='right', va='center', fontsize=5.5)

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = sid
    for ext in ('png', 'pdf'):
        fig.savefig(out_dir / f'{stem}.{ext}', dpi=200)
    if pages is not None:
        pages.savefig(fig, dpi=200)
    plt.close(fig)
    audit.insert(0, 'sample_id', sid)
    summary = dict(sample_id=sid, resolution=info['REVISE']['resolution'], level1_types=len(types), markers=len(genes),
                   types_omitted=';'.join(omitted), types_too_few=';'.join(few),
                   **{f'clusters_{m}': info[m]['clusters'] for m in keys},
                   **{f'cells_{m}': info[m]['n_units'] for m in keys},
                   **{f'markers_significant_{m}': sig_counts[m] for m in keys},
                   **{f'{k}_{m}': metrics[m].get(k, np.nan) for m in keys
                      for k in ('A1_ARI', 'A1_NMI', 'A5_TMP', 'A5_MER')},
                   match_how=json.dumps(match_all.get('how', {})))
    return summary, audit


def plot_route(args):
    import pandas as pd
    from matplotlib.backends.backend_pdf import PdfPages
    long = pd.read_csv(args.long, keep_default_na=False)
    long = long[long.metric.isin(['A1_ARI', 'A1_NMI', 'A5_TMP', 'A5_MER'])].copy()
    long['value'] = pd.to_numeric(long['value'], errors='coerce')
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows, audits = [], []
    with PdfPages(out / 'all_sections.pdf') as pages:
        for title, sid in ROUTE_SECTIONS:
            folder = Path(args.data) / sid
            if not (folder / 'done.json').is_file():
                print('missing', sid, flush=True)
                continue
            kw = {k: v for k, v in (('gap_note', args.gap_note), ('pilot', args.pilot)) if v}
            summary, audit = plot_route_section(title, sid, folder, long, out, pages, **kw)
            rows.append(summary)
            audits.append(audit)
            print('plotted', sid, flush=True)
    pd.DataFrame(rows).to_csv(out / 'summary.csv', index=False)
    pd.concat(audits, ignore_index=True).to_csv(out / 'marker_audit.csv', index=False)


def plot(args):
    import pandas as pd
    long = pd.read_csv(args.long, keep_default_na=False)
    long = long[long.metric.isin(['A1_ARI', 'A1_NMI', 'A5_TMP', 'A5_MER'])].copy()
    long['value'] = pd.to_numeric(long['value'], errors='coerce')
    from matplotlib.backends.backend_pdf import PdfPages
    rows, audits = [], []
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with PdfPages(out / 'all_sections.pdf') as pages:
        for tile, sid, modality in (CANDIDATES if args.candidates else TILES):
            folder = Path(args.data) / sid
            if not (folder / 'REVISE.json').is_file():
                print('missing', sid)
                continue
            summary, audit = plot_section(tile, sid, modality, folder, long, out, pages)
            rows.append(summary)
            audits.append(audit)
            print('plotted', tile, summary['markers_significant_Raw'], summary['markers_significant_REVISE'],
                  '/', summary['markers'], flush=True)
    pd.DataFrame(rows).to_csv(out / 'summary.csv', index=False)
    pd.concat(audits, ignore_index=True).to_csv(out / 'marker_audit.csv', index=False)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    e = sub.add_parser('extract')
    e.add_argument('--out', default=str(OUT_ROOT / 'extract_v3'))
    e.add_argument('--workers', type=int, default=6)
    e.add_argument('--threads', type=int, default=8)
    e.add_argument('--only', nargs='*')
    e.add_argument('--revise-receipt', action='append', help='SID=<receipt.json>: REVISE of that section from this '
                   '--cluster-only receipt (sST nucleus route) instead of the A1 root')
    e.set_defaults(run=extract)
    s = sub.add_parser('extract-sample')
    s.add_argument('--sample-id', required=True)
    s.add_argument('--modality', required=True)
    s.add_argument('--out', required=True)
    s.add_argument('--method', action='append', help='extra method: NAME=<receipt.json of its --cluster-only command>')
    s.add_argument('--revise-receipt', help='REVISE from this --cluster-only receipt instead of the A1 root')
    s.add_argument('--revise-source', help='label of that REVISE in the page title (default: the sST nucleus route)')
    s.set_defaults(run=extract_sample)
    q = sub.add_parser('plot')
    q.add_argument('--data', required=True, help='folder with <sid>/{Raw,Raw-cell,REVISE}.{npz,json}')
    q.add_argument('--long', default='docs/development/reconstruction-analysis/fig3-20261214/fig3_long_bcd.csv')
    q.add_argument('--out', default='docs/development/reconstruction-analysis/fig3-20261214/examples')
    q.add_argument('--candidates', action='store_true', help='plot the replacement candidates instead of the tiles')
    q.set_defaults(run=plot)
    r = sub.add_parser('plot-route', help='sST nucleus route pilot: Raw-cell / REVISE / REVISE-nuclei (in spot, all cells)')
    r.add_argument('--data', required=True, help='folder with <sid>/{Raw-cell,REVISE,REVISE-nuclei,...}.{npz,json}')
    r.add_argument('--long', required=True, help='long table with rows Raw, REVISE, REVISE-nuclei, REVISE-nuclei-all')
    r.add_argument('--out', required=True)
    r.add_argument('--gap-note', help='footnote text on how the gap cells were typed and given expression')
    r.add_argument('--pilot', help='run label in the page title, e.g. "pilot v2 2026-12-17"')
    r.set_defaults(run=plot_route)
    args = p.parse_args(argv)
    args.run(args)


if __name__ == '__main__':
    main()
