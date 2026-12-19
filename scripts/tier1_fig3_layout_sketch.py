"""Fig. 3 layout sketch page (breadth first, then Raw vs REVISE): docs/development/fig3-layout-sketch.html.

Every panel is drawn from files in docs/development/reconstruction-analysis/. Panel b shows real sections: the
windows cut by scripts/tier1_fig3_panel_b.py (scored REVISE units, their Level1 labels, the image of the same window).

  a  sections per platform (iST / hST / sST) and per tissue (Human tumor / Human normal / Model organism)
  b  twelve example sections, REVISE on H&E, coloured by cell type     (fig3-20261214/panel_b_data/)
  c  Raw vs REVISE, four metrics, by platform class      (fig3-20261214/fig3_long_bcd_<tag>.csv, paired Wilcoxon)
  d  the same by tissue class
  e  method x metric normalised means against baselines  (fig3-20261214/fig3_panels_bcd_source_<tag>.csv)

The tables are the tagged copies written by scripts/tier1_fig3_tables.py --tag <tag>; the default tag ist_v2 has the
iST refinement v2 results (tier1-ist-refinement-v2-20261216/). --tables-tag '' reads the untagged default tables.

Usage: .venv/bin/python scripts/tier1_fig3_layout_sketch.py [--out PATH] [--tables-tag TAG]
"""
import argparse
import base64
import hashlib
import io
import json
import math
import random
from html import escape
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import wilcoxon

REPO = Path(__file__).resolve().parents[1]
ROOT = str(REPO / "docs/development/reconstruction-analysis") + "/"
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=str(REPO / "docs/development/fig3-layout-sketch.html"))
ap.add_argument("--tables-tag", default="ist_v2",
                help="read fig3-20261214/*_<tag>.csv (written by tier1_fig3_tables.py --tag); '' for the default tables")
_args = ap.parse_args()
OUT, TAG = _args.out, _args.tables_tag
SFX = f"_{TAG}" if TAG else ""
LONG = ROOT + f"fig3-20261214/fig3_long_bcd{SFX}.csv"          # panels b (captions), c, d
SRC = ROOT + f"fig3-20261214/fig3_panels_bcd_source{SFX}.csv"  # panel e
LONG0 = ROOT + "fig3-20261214/fig3_long_bcd.csv"                # default tables (iST v0), for the change notes
IST_V2 = ROOT + "tier1-ist-refinement-v2-20261216/scores_long.csv"
W = 1200
out = []


def add(s):
    out.append(s)


def text(x, y, s, cls="t", anchor=None, rot=None):
    a = f' text-anchor="{anchor}"' if anchor else ""
    r = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot is not None else ""
    add(f'<text x="{x:.1f}" y="{y:.1f}" class="{cls}"{a}{r}>{escape(s)}</text>')


# ------------------------------------------------------------------ data
prio = pd.read_csv(ROOT + "tier1-priority-datasets-20261204.csv")
GEO = {"GSE189487": "Lung", "E-MTAB-13530": "Lung", "GSE210041": "Kidney", "GSE225690": "Endometrium",
       "GSE276841": "Brain", "GSE243280": "Breast", "zenodo.4739739": "Breast"}


def tissue(ds, sample):
    s = f"{ds} {sample}"
    if "zebrafish" in s:
        return "Zebrafish embryo"
    if "mouse colon" in s:
        return "Mouse colon"
    if any(k in s for k in ["小鼠", "mouse", "MERFISH", "osmFISH", "STARmap", "BaristaSeq"]):
        return "Mouse brain"
    if "HCC" in sample:
        return "Liver"
    if sample.startswith("OV_"):
        return "Ovary"
    if "CRC" in s or "COAD" in sample:
        return "Colorectum"
    if "乳腺" in s or "HTAPP" in s:
        return "Breast"
    for k, v in GEO.items():
        if k in s:
            return v
    raise ValueError(s)


def status(ds, sample, tis):
    """Tissue class: species first, then pathology. Human sections are tumor or normal (adjacent tissue, healthy
    donors); mouse and zebrafish sections are model organisms."""
    if tis in ("Mouse brain", "Mouse colon", "Zebrafish embryo"):
        return "Model organism"
    if "NAT" in sample or ("E-MTAB-13530" in ds and (sample.startswith("D") or "_B" in sample or "-B" in sample)):
        return "Human normal"
    return "Human tumor"


prio["tissue"] = [tissue(d, s) for d, s in zip(prio.dataset, prio["sample"])]
prio["cls"] = [status(d, s_, t) for d, s_, t in zip(prio.dataset, prio["sample"], prio.tissue)]
assert len(prio) == 116 and prio.tissue.nunique() == 11
MODC = {"iST": 0, "hST": 1, "sST": 2}
CLS = ["Human tumor", "Human normal", "Model organism"]
assert prio.cls.value_counts().reindex(CLS).tolist() == [79, 22, 15]
QC = {c: i for i, c in enumerate(CLS)}

# ------------------------------------------------------------------ panel a
add('<text x="14" y="24" class="pl">a</text>')
text(36, 24, "Benchmark datasets (116 sections)", "pt")
PLAT = prio.groupby(["modality", "platform"]).size()
PORDER = [("iST", p) for p in ["Xenium", "CosMx SMI", "BaristaSeq", "Stereo-seq", "MERSCOPE", "MERFISH", "STARmap", "osmFISH"]]
PORDER += [("hST", p) for p in ["Slide-seqV2", "Visium HD", "Slide-seq", "Stereo-seq"]] + [("sST", "Visium")]
assert sum(int(PLAT[k]) for k in PORDER) == 116
TISC = prio.groupby(["cls", "tissue"]).size()
TORDER = [(c, t) for c in CLS for t in TISC[c].sort_values(ascending=False).index]
assert sum(int(TISC[k]) for k in TORDER) == 116
AY, SCALE, GG, PITCH = 78, 7.2, 9, 21.4


def block(x0, lw, order, cnt, cls_of, tot, head, flat=False):
    text(x0 + lw, 52, head, "hd")
    y, prev, span = AY, None, {}
    for g, lab in order:
        if prev and prev != g:
            y += GG
        prev = g
        n = int(cnt[(g, lab)])
        text(x0 + lw - 8, y + 4, lab, "ts", "end")
        add(f'<rect x="{x0 + lw}" y="{y - 6.4:.1f}" width="{n * SCALE:.1f}" height="12.8" rx="2.5" class="nb {cls_of(g)}"><title>{g} · {escape(lab)}: {n} sections</title></rect>')
        text(x0 + lw + n * SCALE + 5, y + 3.8, str(n), "tn")
        span.setdefault(g, [y, y])[1] = y
        y += PITCH
    for g, (ya, yb) in span.items():
        add(f'<line x1="{x0 - 12}" y1="{ya - 8:.1f}" x2="{x0 - 12}" y2="{yb + 8:.1f}" class="mline {cls_of(g)}s"/>')
        if yb - ya > 50 and not flat:
            text(x0 - 22, (ya + yb) / 2, f"{g} ({tot[g]})", "th", "middle", -90)
        else:
            text(x0 - 20, (ya + yb) / 2 + 4, f"{g} ({tot[g]})", "th", "end")
    return y


e1 = block(100, 84, PORDER, PLAT, lambda g: f"m{MODC[g]}", prio.modality.value_counts().to_dict(),
           f"Platforms (n = {prio.platform.nunique()})")
e2 = block(840, 108, TORDER, TISC, lambda g: f"q{QC[g]}", prio.cls.value_counts().to_dict(),
           f"Tissues (n = {prio.tissue.nunique()})", flat=True)
AEND = max(e1, e2)

# ------------------------------------------------------------------ panel b
# Real sections: scripts/tier1_fig3_panel_b.py cut one window per section (scored REVISE units, their Level1 labels,
# the image of the same window) into fig3-20261214/panel_b_data/. Nothing here is simulated.
BDATA = Path(ROOT) / "fig3-20261214/panel_b_data"
# sST nucleus route (tag *_sst_route*): tiles redrawn from the route's cells (in spot + out of spot) replace the delivered
# ones where this folder has them (written by scripts/tier1_fig3_panel_b_route.py)
BDATA_ROUTE = Path(ROOT) / "fig3-20261214/panel_b_data_sst_route"
SST_ROUTE = "sst_route" in (TAG or "")
B_HE_BRIGHTNESS = 0.76   # mean brightness (0..1) each image tile is lightened to
BY = AEND + 26
add(f'<text x="14" y="{BY}" class="pl">b</text>')
text(36, BY, "REVISE on H&E, colored by cell type", "pt")

B_SLOTS = [0, 1, 2, 3, 5, 6, 7]          # k4 (magenta) is left out: it disappears on eosin
B_NAMES = {"Mono_Macro": "Mono / Macro", "L2_3 IT CTX": "L2/3 IT CTX", "L4_5 IT CTX": "L4/5 IT CTX", "L5_6 IT CTX": "L5/6 IT CTX",
           "Intestinal Epithelial": "Intestinal epithelial", "Macro": "Macrophage", "Macrophages_1": "Macrophages 1",
           "Prolif_Invasive_Tumor": "Prolif. invasive tumor", "Invasive_Tumor": "Invasive tumor", "B_Cells": "B cells",
           "Myoepi_KRT15+": "Myoepi KRT15+", "Myoepi_ACTA2+": "Myoepi ACTA2+", "DCIS_1": "DCIS 1", "DCIS_2": "DCIS 2"}
B_PLURAL = {"cell": "cells", "8 µm bin": "8 µm bins", "virtual cell": "virtual cells", "bead": "beads", "nucleus": "nuclei"}
B_ROWC = {"iST": "m0", "hST": "m1", "sST": "m2", "Human tumor": "q0", "Human normal": "q1", "Model organism": "q2"}


def b_name(lab):
    return B_NAMES.get(lab, lab.replace("_", " "))


# whole-section ARI of the scored units (the values behind panels c and d), written under each tile
B_ARI = pd.read_csv(LONG)
B_ARI = B_ARI[(B_ARI.metric == "A1_ARI") & (B_ARI.status == "ok")].pivot_table(index="sample_id", columns="method", values="value")

b_tiles = []
for key in json.loads((BDATA / "index.json").read_text()):
    bdir = BDATA_ROUTE / key if SST_ROUTE and (BDATA_ROUTE / key / "meta.json").is_file() else BDATA / key
    meta = json.loads((bdir / "meta.json").read_text())
    table = (bdir / "units_REVISE.csv").read_bytes()
    assert hashlib.sha256(table).hexdigest() == meta["units"]["sha256"], key
    U = pd.read_csv(io.BytesIO(table), dtype={"unit_id": str})
    assert len(U) == meta["units"]["n_in_window"], key
    he = alpha = None
    if meta["image"]:
        jpg = (bdir / "he.jpg").read_bytes()
        assert hashlib.sha256(jpg).hexdigest() == meta["image"]["output_sha256"], key
        he = "data:image/jpeg;base64," + base64.b64encode(jpg).decode()
        # the image is drawn over white at an opacity that brings every tile to the same mean brightness
        lum = float(np.asarray(Image.open(io.BytesIO(jpg)).convert("L"), float).mean()) / 255
        alpha = min(0.9, max(0.4, (1 - B_HE_BRIGHTNESS) / max(1 - lum, 1e-6)))
    b_tiles.append(dict(meta=meta, U=U, he=he, alpha=alpha, route=bdir.parent == BDATA_ROUTE))
assert len(b_tiles) == 12

# colours: tiles that share a palette key (same annotation reference) share one assignment, so a type keeps its colour
# across them; the seven most common types hold a colour, the rest are "Other"
b_slot = {}
for pal in dict.fromkeys(t["meta"]["palette"] for t in b_tiles):
    grp = [t for t in b_tiles if t["meta"]["palette"] == pal]
    share = pd.concat([t["U"].label.value_counts(normalize=True) for t in grp], axis=1).fillna(0).mean(axis=1)
    order = sorted(share.index, key=lambda lab: (-share[lab], lab))
    b_slot[pal] = {lab: B_SLOTS[i] for i, lab in enumerate(order[:len(B_SLOTS)])}

TS, TG, RP = 240, 14, 380     # tile side, gap between the two tiles of a row, row pitch
LGW, LGP = 124, 14            # legend column width and row pitch (two columns under each tile)
B_CELL, B_BIN = 0.7, 0.62     # drawn size of a cell / a bin, as a fraction of the unit
B_MIN = {"cell": 1.5, "bead": 2.0, "virtual cell": 2.4, "nucleus": 1.5}     # smallest drawn width, px: wide windows would otherwise lose the marks
CX = {"platform": 58, "tissue": 652}
BT = BY + 50
b_defs, b_rows = [], {"platform": [], "tissue": []}
text(CX["platform"] - 24, BY + 30, "Across platforms", "hd")
text(CX["tissue"] - 24, BY + 30, "Across tissues", "hd")


def b_marks(t):
    """One path per cell type, largest class first, in window coordinates (0..TS). Units are zero-length strokes drawn
    smaller than the unit, so the image shows between them."""
    meta, u = t["meta"], t["U"]
    kind = meta["units"]["unit"]
    size = meta["units"]["mark"] / meta["window_um"] * TS
    slot = b_slot[meta["palette"]]
    width = size * B_BIN if "bin" in kind else max(size * B_CELL, B_MIN[kind])
    parts = []
    groups = {lab: d for lab, d in u.groupby("label", sort=False)}
    for lab in sorted(groups, key=lambda g: (-1 if g not in slot else slot[g], g)):
        d = groups[lab]
        cls = f"bc{slot[lab]}" if lab in slot else "bcx"
        pts = "".join(f"M{a * TS:.1f} {b * TS:.1f}h0" for a, b in zip(d.u, d.v))
        parts.append(f'<path class="bmk{" bsq" if "bin" in kind else ""} {cls}" stroke-width="{width:.2f}" d="{pts}">'
                     f'<title>{escape(b_name(lab))}: {len(d):,} {B_PLURAL[kind]}</title></path>')
    return "".join(parts)


for ti, t in enumerate(b_tiles):
    meta = t["meta"]
    grp, row = meta["group"], meta["row"]
    if row not in b_rows[grp]:
        b_rows[grp].append(row)
        y0 = BT + (len(b_rows[grp]) - 1) * RP
        add(f'<line x1="{CX[grp] - 12}" y1="{y0}" x2="{CX[grp] - 12}" y2="{y0 + TS}" class="mline {B_ROWC[row]}s"/>')
        text(CX[grp] - 22, y0 + TS / 2, row, "th", "middle", -90)
        col = 0
    else:
        col += 1
    y0 = BT + b_rows[grp].index(row) * RP
    x = CX[grp] + col * (TS + TG)
    b_defs.append(f'<clipPath id="bclip{ti}"><rect width="{TS}" height="{TS}" rx="4"/></clipPath>')
    add(f'<g transform="translate({x},{y0})"><g clip-path="url(#bclip{ti})">')
    if t["he"]:
        add(f'<rect width="{TS}" height="{TS}" class="hebg"/>'
            f'<image width="{TS}" height="{TS}" preserveAspectRatio="none" opacity="{t["alpha"]:.2f}" href="{t["he"]}"/>')
    else:
        add(f'<rect width="{TS}" height="{TS}" class="plot"/>')
    b_defs.append(f'<g id="bm{ti}">{b_marks(t)}</g>')
    add(f'<use href="#bm{ti}"/></g>')
    add(f'<rect width="{TS}" height="{TS}" rx="4" class="frame"/>')
    bar_um = 100 if meta["window_um"] <= 800 else 200 if meta["window_um"] <= 1500 else 500
    bl = bar_um / meta["window_um"] * TS
    add(f'<rect x="{TS - bl - 13:.1f}" y="{TS - 27}" width="{bl + 8:.1f}" height="22" rx="3" class="chip"/>')
    add(f'<line x1="{TS - bl - 9:.1f}" y1="{TS - 10}" x2="{TS - 9}" y2="{TS - 10}" class="sbar"/>')
    text(TS - 9 - bl / 2, TS - 14.5, f"{bar_um} µm", "tn", "middle")
    if not t["he"]:
        add(f'<rect x="5" y="{TS - 27}" width="132" height="22" rx="3" class="chip"/>')
        text(10, TS - 12, "no image for this section", "sim")
    add('</g>')
    text(x, y0 + TS + 16, f'{meta["platform"]} · {meta["tissue"]}', "tsb")
    n, kind = meta["units"]["n_in_window"], B_PLURAL[meta["units"]["unit"]]
    spots = meta["units"].get("n_parent_spots")
    gap = meta["units"].get("n_out_of_spot")
    text(x, y0 + TS + 30, f"{n:,} {kind}" + (f" from {spots:,} spots" if spots else "")
         + (f" ({gap:,} out of spot)" if gap is not None else ""), "tn")
    ari = B_ARI.loc[meta["sample_id"]]
    add(f'<text x="{x:.1f}" y="{y0 + TS + 45:.1f}" class="lg">Section ARI <tspan class="bv">{ari.REVISE:.3f}</tspan>'
        f'<tspan class="tn"> · Raw {ari.Raw:.3f}</tspan></text>')
    # legend under the tile: the types of this tile that hold a colour, then the remainder; filled column by column
    slot = b_slot[meta["palette"]]
    present = set(t["U"].label)
    rows = [(f"f{s}", b_name(lab)) for lab, s in sorted(slot.items(), key=lambda kv: B_SLOTS.index(kv[1])) if lab in present]
    rest = sorted(present - set(slot))
    if rest:
        rows.append(("fx", f"Other ({len(rest)} types)" if len(rest) > 1 else b_name(rest[0])))
    for li, (cls, nm) in enumerate(rows):
        lx, ly = x + (li // 4) * LGW, y0 + TS + 62 + (li % 4) * LGP
        add(f'<circle cx="{lx + 4}" cy="{ly}" r="4" class="{cls}"/>')
        text(lx + 13, ly + 3.6, nm, "lg")
add("<defs>" + "".join(b_defs) + "</defs>")
assert [len(v) for v in b_rows.values()] == [3, 3]
BEND = BT + 3 * RP - 28

# ------------------------------------------------------------------ panels c, d
MET = [("A1_ARI", "ARI"), ("A1_NMI", "NMI"), ("A5_TMP", "TMP"), ("A5_MER", "log2 MER")]
NM = len(MET)
L = pd.read_csv(LONG)
assert set(L[L.modality == "sST"].level) == {"cell"}
ALL = L[(L.status == "ok") & L.method.isin(["Raw", "REVISE"])][["modality", "sample_id", "method", "metric", "value"]].copy()
ALL["value"] = pd.to_numeric(ALL.value, errors="coerce")
meta = prio.set_index("sample_id")[["modality", "cls"]]
assert set(ALL.sample_id) <= set(meta.index)
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
PW, PPc, PX0, PH = 232, 288, 62, 124
jr = random.Random(7)
STATS = []


def boxrow(y_title, letter, title, col, groups, ccls):
    add(f'<text x="14" y="{y_title}" class="pl">{letter}</text>')
    text(36, y_title, title, "pt")
    py0 = y_title + 46
    two = any(" " in g for g in groups)        # long group names go on two lines
    for j, (k, lab) in enumerate(MET):
        x0 = PX0 + j * PPc
        w = ALL[ALL.metric == k].pivot_table(index="sample_id", columns="method", values="value").dropna()
        if k == "A5_MER":
            w = np.log2(w.clip(lower=1e-3))
            lo, hi = math.floor(np.percentile(w.values, 1)), math.ceil(np.percentile(w.values, 92))
        else:
            lo, hi = math.floor(float(w.min().min()) * 10) / 10, math.ceil(float(w.max().max()) * 10) / 10
        w = w.join(meta)
        wc = w.copy()
        wc[["Raw", "REVISE"]] = wc[["Raw", "REVISE"]].clip(lo, hi)

        def Y(v):
            return py0 + PH - (v - lo) / (hi - lo) * PH

        text(x0 + PW / 2, py0 - 24, lab, "th", "middle")
        add(f'<line x1="{x0 - 8}" y1="{py0}" x2="{x0 - 8}" y2="{py0 + PH}" class="grid"/>')
        for tv in (lo, (lo + hi) / 2, hi):
            add(f'<line x1="{x0 - 8}" y1="{Y(tv):.1f}" x2="{x0 + PW}" y2="{Y(tv):.1f}" class="grid"/>')
            text(x0 - 12, Y(tv) + 3.5, f"{round(tv, 2):g}", "tn", "end")
        for gi, gname in enumerate(groups):
            g, gc = w[w[col] == gname], wc[wc[col] == gname]
            gx = x0 + gi * 80 + 36
            for cname, dx, cls in (("Raw", -15, "raw"), ("REVISE", 15, "rev")):
                v = gc[cname].values
                cx = gx + dx
                pts = "".join(f"M{cx + jr.uniform(-7, 7):.1f} {Y(a):.1f}h0" for a in v)
                add(f'<path class="jp {cls}" d="{pts}"/>')
                if len(v) < 3:
                    continue
                q1, med, q3 = np.percentile(v, [25, 50, 75])
                iqr = q3 - q1
                wl, wh = v[v >= q1 - 1.5 * iqr].min(), v[v <= q3 + 1.5 * iqr].max()
                add(f'<path class="wh {cls}" d="M{cx} {Y(wl):.1f}V{Y(q1):.1f}M{cx} {Y(q3):.1f}V{Y(wh):.1f}"/>')
                add(f'<rect x="{cx - 10}" y="{Y(q3):.1f}" width="20" height="{max(Y(q1) - Y(q3), 1):.1f}" rx="2" class="bx {cls}"><title>{gname} {cname}: median {float(np.median(g[cname])):.3g} (n = {len(g)})</title></rect>')
                add(f'<line x1="{cx - 10}" y1="{Y(med):.1f}" x2="{cx + 10}" y2="{Y(med):.1f}" class="md {cls}"/>')
            if len(g) >= 3:
                p = float(wilcoxon(g.REVISE, g.Raw).pvalue)
                if p < 1e-4:
                    mant, e = f"{p:.0e}".split("e")                  # rounds first, so 9.6e-10 reads 1×10⁻⁹
                    ps = f"P = {mant}×10" + str(int(e)).translate(SUP)
                else:
                    ps = f"P = {p:.2g}"
                add(f'<path class="rule" d="M{gx - 15} {py0 - 5}v-3h30v3" fill="none"/>')
                text(gx, py0 - 11, ps, "tn", "middle")
            else:
                ps = "n<3"
            add(f'<line x1="{gx - 28}" y1="{py0 + PH + 5}" x2="{gx + 28}" y2="{py0 + PH + 5}" class="mline {ccls[gname]}s"/>')
            for li, part in enumerate(gname.split(" ") if two else [gname]):
                text(gx, py0 + PH + 20 + li * 13, part, "ts", "middle")
            text(gx, py0 + PH + (46 if two else 33), f"n = {len(g)}", "tn", "middle")
            STATS.append((letter, lab, gname, len(g), ps, round(float(g.Raw.median()), 3), round(float(g.REVISE.median()), 3),
                          f"{int((g.REVISE > g.Raw).sum())}/{len(g)}"))
    return py0 + PH + (53 if two else 40)


CY = BEND + 40
add(f'<rect x="1060" y="{CY - 9}" width="14" height="10" rx="2" class="bx raw"/>')
text(1080, CY, "Raw", "tn")
add(f'<rect x="1116" y="{CY - 9}" width="14" height="10" rx="2" class="bx rev"/>')
text(1136, CY, "REVISE", "tn")
cend = boxrow(CY, "c", "Raw and REVISE by platform class", "modality", ["iST", "hST", "sST"], {m: f"m{i}" for m, i in MODC.items()})
dend = boxrow(cend + 30, "d", "Raw and REVISE by tissue class", "cls", CLS, {c: f"q{i}" for c, i in QC.items()})

# ------------------------------------------------------------------ panel e
DY = dend + 30
add(f'<text x="14" y="{DY}" class="pl">e</text>')
text(36, DY, "Comparison with baselines", "pt")
src = pd.read_csv(SRC)
KEYS = [k for k, _ in MET]
tab = {m: {r.method: ([float(r[k]) for k in KEYS], int(r.slices)) for _, r in src[src.modality == m].iterrows()} for m in MODC}
ORDER = {"iST": ["REVISE", "Raw", "Tangram", "moscot", "uniPort"],
         "hST": ["REVISE", "Raw", "kNN", "Gaussian", "ResolVI", "SPLIT", "Proseg"],
         "sST": ["REVISE", "Raw", "TESLA", "iStar", "Spotiphy"]}
DXP = {"iST": 60, "hST": 440, "sST": 820}
HY = DY + 74
CWd, RHd = 36, 19
for m in ["iST", "hST", "sST"]:
    x0 = DXP[m]
    text(x0, DY + 26, f"{m} (n = {tab[m]['REVISE'][1]})", "th")
    cx0 = x0 + 84
    for j, lab in enumerate(["ARI", "NMI", "TMP", "MER"]):
        text(cx0 + j * CWd + 3, HY - 13, lab, "tn", None, -48)
    bx = cx0 + NM * CWd + 4
    text(bx, HY - 13, "Mean", "tn")
    best = [max(tab[m][me][0][j] for me in ORDER[m] if not math.isnan(tab[m][me][0][j])) for j in range(NM)]
    for i, me in enumerate(ORDER[m]):
        vals, n = tab[m][me]
        y = HY + i * RHd
        isrev = me == "REVISE"
        if isrev:
            add(f'<rect x="{x0 - 4}" y="{y - RHd / 2}" width="{bx + 70 - x0 + 4}" height="{RHd}" rx="3" class="band"/>')
        text(x0 + 64, y + 4, me, "tsb" if isrev else "ts", "end")
        for j, v in enumerate(vals):
            x = cx0 + j * CWd
            if math.isnan(v):
                add(f'<line x1="{x - 4}" y1="{y}" x2="{x + 4}" y2="{y}" class="na"/>')
                continue
            rad = 1.6 + 7.2 * math.sqrt(max(0, min(1, v)))
            if v >= best[j] - 1e-9:
                add(f'<circle cx="{x}" cy="{y}" r="{rad + 2.2:.1f}" class="bestring"/>')
            add(f'<circle cx="{x}" cy="{y}" r="{rad:.1f}" class="dm" fill-opacity="{0.22 + 0.68 * v:.2f}"><title>{m} · {me} · {MET[j][1]}: {v:.2f}</title></circle>')
        sc = float(np.nanmean(vals))
        add(f'<rect x="{bx}" y="{y - 4.5}" width="{sc * 44:.1f}" height="9" rx="2" class="bar{" rev" if isrev else ""}"/>')
        text(bx + sc * 44 + 4, y + 3.5, f"{sc:.2f}", "tn")
add(f'<circle cx="1080" cy="{DY - 4}" r="6.5" class="bestring"/>')
add(f'<circle cx="1080" cy="{DY - 4}" r="4.3" class="dm" fill-opacity=".8"/>')
text(1092, DY, "Best per metric", "tn")
H = HY + 7 * RHd


svg = "".join(out)

# ------------------------------------------------------------------ page
CSS = """
:root{--bg:#f5f6f5;--surface:#fcfcfb;--ink:#121413;--ink2:#4e5350;--ink3:#7a7f7c;--rule:#d8dbd8;--band:#eef0ee;--link:#1c5cab;
--note-bg:#fbf3dc;--note-ink:#4d3a00;
--k0:#257de0;--k1:#f47230;--k2:#00b894;--k3:#f2a600;--k4:#ee7fac;--k5:#008a17;--k6:#6a4ce2;--k7:#ec4647;--kx:#8a8f8c;--up:#1b64be;
--f-body:"IBM Plex Sans","Helvetica Neue",Arial,"PingFang SC","Hiragino Sans GB","Noto Sans SC","Microsoft YaHei",sans-serif;
--f-mono:"IBM Plex Mono","SFMono-Regular",Menlo,Consolas,monospace}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#111312;--surface:#1a1a19;--ink:#eef0ee;--ink2:#c3c6c2;--ink3:#8f948f;--rule:#383b39;--band:#222423;--link:#86b6ef;
--note-bg:#3a2f10;--note-ink:#f3e3b0;
--k0:#338ced;--k1:#e76624;--k2:#00a888;--k3:#d28e05;--k4:#e24d8b;--k5:#0aac23;--k6:#9887ef;--k7:#eb6263;--kx:#8f948f;--up:#519ced;color-scheme:dark}}
:root[data-theme="dark"]{--bg:#111312;--surface:#1a1a19;--ink:#eef0ee;--ink2:#c3c6c2;--ink3:#8f948f;--rule:#383b39;--band:#222423;--link:#86b6ef;
--note-bg:#3a2f10;--note-ink:#f3e3b0;
--k0:#338ced;--k1:#e76624;--k2:#00a888;--k3:#d28e05;--k4:#e24d8b;--k5:#0aac23;--k6:#9887ef;--k7:#eb6263;--kx:#8f948f;--up:#519ced;color-scheme:dark}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.7 var(--f-body)}
.wrap{max-width:1180px;margin:0 auto;padding:32px 16px 72px}
h1{font-size:26px;line-height:1.25;margin:0 0 8px;text-wrap:balance}
.eyebrow{font:500 12px/1 var(--f-mono);letter-spacing:.08em;text-transform:uppercase;color:var(--ink3);margin:0 0 10px}
.lede{color:var(--ink2);max-width:72ch;margin:0 0 14px}
.note{background:var(--note-bg);color:var(--note-ink);border-radius:6px;padding:9px 13px;max-width:80ch;margin:0 0 22px;font-size:14px}
.figure{background:var(--surface);border:1px solid var(--rule);border-radius:8px;padding:10px;overflow-x:auto}
.figure svg{display:block;width:100%;min-width:1040px;height:auto}
.doc{max-width:900px;margin-top:36px}
.doc h2{font-size:19px;margin:36px 0 10px;padding-top:8px;border-top:1px solid var(--rule)}
.doc h3{font-size:15.5px;margin:22px 0 6px}
.doc p,.doc li{max-width:78ch}
.doc ul{padding-left:1.3em}
.doc a{color:var(--link)}
.doc code{font:12.5px var(--f-mono);background:var(--band);padding:1px 4px;border-radius:3px}
.tw{overflow-x:auto;margin:10px 0 18px;border:1px solid var(--rule);border-radius:6px;background:var(--surface)}
.tw table{border-collapse:collapse;width:100%;font-size:13px;line-height:1.55}
.tw th,.tw td{text-align:left;vertical-align:top;padding:6px 10px;border-bottom:1px solid var(--rule)}
.tw th{background:var(--band);color:var(--ink2);font-weight:600;white-space:nowrap}
.tw tr:last-child td{border-bottom:0}
.tw td.num,.tw th.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.tw tr.rev td{font-weight:600}
svg text{font-family:var(--f-body);fill:var(--ink)}
svg .pl{font-size:17px;font-weight:700}
svg .pt{font-size:14px;font-weight:600}
svg .hd{font-size:13px;font-weight:650}
svg .th{font-size:12px;font-weight:600}
svg .ts{font-size:11.5px}
svg .tsb{font-size:11.5px;font-weight:600}
svg .tn,svg .sim,svg .zl{font-size:10.5px;fill:var(--ink2)}
svg .sim{font-style:italic}
svg .lg{font-size:10.5px}
svg .bv{font-weight:650}
svg .zl{font-weight:600}
svg .rule{stroke:var(--ink3);stroke-width:1}
svg .grid{stroke:var(--rule);stroke-width:1}
svg .plot{fill:var(--surface);stroke:var(--rule)}
svg .m0{fill:var(--k0)}svg .m1{fill:var(--k1)}svg .m2{fill:var(--k2)}
svg .q0{fill:var(--k6)}svg .q1{fill:var(--k5)}svg .q2{fill:var(--k3)}
svg .mline{stroke-width:3;stroke-linecap:round}
svg .m0s{stroke:var(--k0)}svg .m1s{stroke:var(--k1)}svg .m2s{stroke:var(--k2)}
svg .q0s{stroke:var(--k6)}svg .q1s{stroke:var(--k5)}svg .q2s{stroke:var(--k3)}
svg .fx{fill:var(--kx)}
/* panel b marks sit in <defs> and are drawn through <use>; Firefox matches only simple selectors inside a use tree */
.bmk{fill:none;stroke-linecap:round;stroke-opacity:.95}.bmk.bsq{stroke-linecap:square}
.bc0{stroke:var(--k0);fill:var(--k0)}.bc1{stroke:var(--k1);fill:var(--k1)}.bc2{stroke:var(--k2);fill:var(--k2)}.bc3{stroke:var(--k3);fill:var(--k3)}.bc5{stroke:var(--k5);fill:var(--k5)}.bc6{stroke:var(--k6);fill:var(--k6)}.bc7{stroke:var(--k7);fill:var(--k7)}.bcx{stroke:var(--kx);fill:var(--kx)}
svg .hebg{fill:#fff}svg .frame{fill:none;stroke:var(--rule)}
svg .chip{fill:var(--surface);fill-opacity:.86}svg .sbar{stroke:var(--ink);stroke-width:2}
svg .c0{stroke:var(--k0)}svg .c1{stroke:var(--k1)}svg .c2{stroke:var(--k2)}svg .c3{stroke:var(--k3)}svg .c4{stroke:var(--k4)}svg .c5{stroke:var(--k5)}svg .c6{stroke:var(--k6)}svg .c7{stroke:var(--k7)}
svg .f0{fill:var(--k0)}svg .f1{fill:var(--k1)}svg .f2{fill:var(--k2)}svg .f3{fill:var(--k3)}svg .f4{fill:var(--k4)}svg .f5{fill:var(--k5)}svg .f6{fill:var(--k6)}svg .f7{fill:var(--k7)}
svg .jp{fill:none;stroke-linecap:round;stroke-width:2.6;stroke-opacity:.45}
svg .jp.raw{stroke:var(--ink3)}svg .jp.rev{stroke:var(--up)}
svg .wh{fill:none;stroke-width:1.2}svg .wh.raw,svg .md.raw{stroke:var(--ink3)}svg .wh.rev,svg .md.rev{stroke:var(--up)}
svg .bx{fill-opacity:.16;stroke-width:1.4}
svg .bx.raw{fill:var(--ink3);stroke:var(--ink3)}
svg .bx.rev{fill:var(--up);stroke:var(--up)}
svg .md{stroke-width:2.4}
svg .band{fill:var(--band)}
svg .dm{fill:var(--ink)}
svg .bestring{fill:none;stroke:var(--up);stroke-width:1.6}
svg .na{stroke:var(--ink3);stroke-width:1.2}
svg .bar{fill:var(--ink3);fill-opacity:.55}
svg .bar.rev{fill:var(--ink);fill-opacity:.85}
"""


def table(headers, rows, num=(), rev_rows=()):
    """HTML table; `num` lists the right-aligned (numeric) column indices."""
    h = "".join(f'<th{" class=num" if i in num else ""}>{c}</th>' for i, c in enumerate(headers))
    b = ""
    for ri, r in enumerate(rows):
        tds = "".join(f'<td{" class=num" if i in num else ""}>{c}</td>' for i, c in enumerate(r))
        b += f'<tr{" class=rev" if ri in rev_rows else ""}>{tds}</tr>'
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


ZH = {"Human tumor": "人肿瘤", "Human normal": "人正常组织", "Model organism": "模式动物"}
cls_rows = []
for c in CLS:
    t = TISC[c].sort_values(ascending=False)
    cls_rows.append((f"{c}（{ZH[c]}）", int(t.sum()), "，".join(f"{k} {int(v)}" for k, v in t.items())))
plat_rows = [(m, int(prio.modality.eq(m).sum()), "，".join(f"{p} {int(PLAT[(mm, p)])}" for mm, p in PORDER if mm == m)) for m in MODC]


def stat_rows(letter):
    return [(lab, g, n, f"{a:.3f}", f"{b:.3f}", k, p.replace("P = ", "") if p != "n<3" else "—")
            for (le, lab, g, n, p, a, b, k) in STATS if le == letter]


e_tabs = ""
for m in MODC:
    rows = [(me, tab[m][me][1], *[f"{v:.2f}" for v in tab[m][me][0]], f"{float(np.nanmean(tab[m][me][0])):.2f}") for me in ORDER[m]]
    e_tabs += f"<h3>{m}</h3>" + table(["方法", "切片数", "ARI", "NMI", "TMP", "MER", "4 项均值"], rows, range(1, 7), rev_rows=(0,))

GEO_ROWS = [
    ("E-MTAB-13530", "Lung", 40, "20 张 NSCLC 肿瘤、16 张癌旁、4 张健康供体", "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13530"),
    ("GSE189487", "Lung", 6, "肺腺癌（AIS 到浸润癌）", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189487"),
    ("GSE210041", "Kidney", 2, "肾透明细胞癌", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210041"),
    ("GSE225690", "Endometrium", 4, "子宫内膜腺癌的转移灶活检", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225690"),
    ("GSE276841", "Brain", 2, "胶质母细胞瘤", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276841"),
]
geo_tab = table(["数据集", "组织", "切片数", "记录中的描述"],
                [(f'<a href="{u}">{a}</a>', t, n, d) for a, t, n, d, u in GEO_ROWS], (2,))

B_IMG_ZH = {
    "ist_breast": "10x 公开的 Xenium 后 H&E（同一切片），用 10x 发布的 <code>he_imagealignment.csv</code> 配准，0.36 µm/px",
    "ist_colon": "SPATCH 公开的 H&E（同一切片，BioImage Archive S-BIAD1900），0.22 µm/px；该窗口内图像相对细胞偏 (0, 20) µm，已校正",
    "hst_colon": "SPATCH 公开的 H&E（同一切片，BioImage Archive S-BIAD1900），0.38 µm/px（按 8 µm bin 间距标定）",
    "hst_crc_p5": "10x 公开的显微镜 H&E（同一切片），0.27 µm/px",
    "sst_lung": "Space Ranger hires 图像，4.0 µm/px（没有公开的全分辨率图像）",
    "sst_breast": "Space Ranger hires 图像，4.4 µm/px（没有公开的全分辨率图像）",
    "tumor_liver": "SPATCH 公开的 H&E（同一切片，BioImage Archive S-BIAD1900），0.22 µm/px；该窗口内图像相对细胞偏 (15, 19) µm，已校正",
    "tumor_ovary": "SPATCH 公开的 H&E（同一切片，BioImage Archive S-BIAD1900），0.38 µm/px（按 8 µm bin 间距标定）",
    "normal_colon": "CytAssist 图像，4.7 µm/px（该切片的显微镜 H&E 未公开）",
    "normal_colon_p3": "CytAssist 图像，4.6 µm/px（该切片的显微镜 H&E 未公开）",
    "model_hippocampus": "无图像（公开数据只有细胞表，没有该切片的形态图像）",
    "model_cerebellum": "无图像（Slide-seqV2 的流程不给组织成像）",
}
B_UNIT_ZH = {"cell": "细胞", "8 µm bin": "8 µm bin", "virtual cell": "虚拟细胞", "bead": "bead", "nucleus": "细胞核"}
assert set(B_IMG_ZH) == {t["meta"]["key"] for t in b_tiles}
b_tab = table(["行", "切片", "窗口", "底图", "REVISE 单元"], [
    (t["meta"]["row"], f'<code>{t["meta"]["sample_id"]}</code>', f'{t["meta"]["window_um"]:,} µm', B_IMG_ZH[t["meta"]["key"]],
     f'{t["meta"]["units"]["n_in_window"]:,} 个{B_UNIT_ZH[t["meta"]["units"]["unit"]]}'
     + (f'（来自 {t["meta"]["units"]["n_parent_spots"]:,} 个 spot）' if t["meta"]["units"].get("n_parent_spots") else "")
     + (f'（其中 {t["meta"]["units"]["n_out_of_spot"]:,} 个在 spot 之外；核路线，见第 3 节）' if t["meta"]["units"].get("n_out_of_spot") is not None else ""))
    for t in b_tiles], (2,))
b_with_image = sum(bool(t["he"]) for t in b_tiles)
b_ari = [float(B_ARI.loc[t["meta"]["sample_id"], "REVISE"]) for t in b_tiles]
b_n90, b_min = sum(v >= 0.90 for v in b_ari), min(b_ari)
_all_ari = pd.read_csv(LONG)
_all_ari = _all_ari[(_all_ari.metric == "A1_ARI") & (_all_ari.status == "ok") & (_all_ari.method == "REVISE")]
b_med = _all_ari.groupby("modality").value.median().to_dict()
_sst = _all_ari[_all_ari.modality == "sST"].set_index("sample_id").value
b_sst_rank = sorted(int((_sst > _sst[t["meta"]["sample_id"]]).sum()) + 1 for t in b_tiles if t["meta"]["sample_id"] in _sst.index)
# A1 resolution: selected on Raw from 0.3 / 0.5 / 0.8 (2026-12-14); the earlier tables are the *_revise_resolution files
A1DIR = ROOT + "tier1-a1-raw-resolution-20261214/"
_res = pd.read_csv(A1DIR + "resolution.csv")
assert len(_res) == 116 and set(_res.resolution) <= {0.3, 0.5, 0.8}
res_n = {m: [int((g.resolution == r).sum()) for r in (0.3, 0.5, 0.8)] for m, g in _res.groupby("modality")}
res_ari_only = int((_res.resolution != _res.ari_only_resolution).sum())
_old = pd.read_csv(ROOT + "fig3-20261214/fig3_long_bcd_revise_resolution.csv")
_old = _old[(_old.metric == "A1_ARI") & (_old.status == "ok")].pivot_table(index="sample_id", columns="method", values="value")
_mod = prio.set_index("sample_id").modality


def ari_table(path):
    t = pd.read_csv(path)
    return t[(t.metric == "A1_ARI") & (t.status == "ok")].pivot_table(index="sample_id", columns="method", values="value")


# the resolution change alone is read off the default tables (iST v0 on both sides); the rest describes the page tables
B_ARI0 = ari_table(LONG0)
a1_med = {(tag, m, meth): float(tab_[meth][_mod.reindex(tab_.index) == m].median())
          for tag, tab_ in (("old", _old), ("new", B_ARI0)) for m in ("iST", "hST", "sST") for meth in ("Raw", "REVISE")}
a1_wins = {m: (int((B_ARI.REVISE > B_ARI.Raw)[_mod.reindex(B_ARI.index) == m].sum()), int((_mod.reindex(B_ARI.index) == m).sum()))
           for m in ("iST", "hST", "sST")}
_ist0 = B_ARI0[_mod.reindex(B_ARI0.index) == "iST"]
v0_ari = dict(w=int((_ist0.REVISE > _ist0.Raw).sum()), n=len(_ist0), rev=float(_ist0.REVISE.median()), raw=float(_ist0.Raw.median()))

# iST refinement v2 (2026-12-16): route of each iST section, and Raw vs REVISE per route on the page tables
_v2 = pd.read_csv(IST_V2)
ROUTE = {sid: ("sc" if st in ("development", "confirmation") else "sp") for sid, st in _v2.groupby("sample_id")["set"].first().items()}
assert len(ROUTE) == 25 and sorted(pd.Series(ROUTE).value_counts().tolist()) == [10, 15], pd.Series(ROUTE).value_counts()
V2_ON = bool(TAG)       # the page tables carry the v2 iST rows only when tagged
SP_NEW = sorted(set(_v2[_v2["set"] == "sp_new"].sample_id))


def pstr(p):
    if p < 1e-4:
        mant, e = f"{p:.0e}".split("e")
        return f"{mant}×10" + str(int(e)).translate(SUP)
    return f"{p:.2g}"


route_stats = {}
for k, lab in MET:
    w = ALL[(ALL.metric == k) & (ALL.modality == "iST")].pivot_table(index="sample_id", columns="method", values="value").dropna()
    for r in ("sc", "sp"):
        g = w[[ROUTE[i] == r for i in w.index]]
        route_stats[(r, lab)] = (int((g.REVISE > g.Raw).sum()), len(g), pstr(float(wilcoxon(g.REVISE, g.Raw).pvalue)))
_isti = B_ARI[[_mod.get(i) == "iST" for i in B_ARI.index]]
ari_lost = sorted(i for i in _isti.index if ROUTE[i] == "sc" and _isti.loc[i, "REVISE"] <= _isti.loc[i, "Raw"])
_short = {i: i.split("__", 1)[1].replace("__", " ") for i in ari_lost}

# panel e, iST MER: how much one section sets the min-max range of log MER (same normalisation as tier1_fig3.py)
_mer = L[(L.modality == "iST") & (L.metric == "A5_MER") & (L.status == "ok")].copy()
_mer["x"] = np.log(pd.to_numeric(_mer.value, errors="coerce").where(lambda v: v > 0))
_mer = _mer.dropna(subset=["x"])
_top = _mer.sort_values("x").iloc[-1]
_lo, _hi, _hi2 = _mer.x.min(), _mer.x.max(), _mer.x.drop(_top.name).max()
_mer["n1"], _mer["n2"] = (_mer.x - _lo) / (_hi - _lo), ((_mer.x - _lo) / (_hi2 - _lo)).clip(0, 1)
_mm = _mer.assign(method=_mer.method.replace({"moscot-strict": "moscot"})).groupby("method")[["n1", "n2"]].mean()
_srcm = src[src.modality == "iST"].set_index("method").A5_MER
mer_check = all(abs(_mm.n1[m] - _srcm[m]) < 1e-9 for m in ("REVISE", "Raw") if m in _mm.index)
mer_e = dict(sid=_top.sample_id, meth=_top.method, val=float(_top.value), hi=float(np.exp(_hi2)),
             rev=(float(_mm.n1["REVISE"]), float(_mm.n2["REVISE"])), raw=(float(_mm.n1["Raw"]), float(_mm.n2["Raw"])),
             base={m: (float(_mm.n1[m]), float(_mm.n2[m])) for m in ("Tangram", "moscot", "uniPort") if m in _mm.index})
b_old = [float(_old.loc[t["meta"]["sample_id"], "REVISE"]) for t in b_tiles]
b_low = sorted(((v, t["meta"]["sample_id"], float(B_ARI.loc[t["meta"]["sample_id"], "Raw"])) for v, t in zip(b_ari, b_tiles)))[:2]
_cls = prio.set_index("sample_id")
_lung_normal = B_ARI.REVISE[(_cls.cls.reindex(B_ARI.index) == "Human normal") & (_cls.tissue.reindex(B_ARI.index) == "Lung")]
assert len(_lung_normal) == 20


def b_candidates(samples):
    return "、".join(f"{name}（{B_ARI.loc[sid, 'REVISE']:.3f}，{img}）" for name, sid, img in samples)


def rs(r, lab):
    w, n, p = route_stats[(r, lab)]
    return f"{lab} {w} / {n}（P = {p}）"


ist_v2_li = ""
if V2_ON:
    ist_v2_li = (
        "<li>iST（v8 起，表 <code>fig3-20261214/*_ist_v2.csv</code>，由 <code>scripts/tier1_fig3_tables.py --ist-v2</code> 写出）："
        "15 张 sc-SVC 切片的 REVISE 改用后验估计器（<code>output.ist_ot.estimator: posterior</code>：每个细胞在自己的 Level1 类型内"
        "按实测 panel 证据给参考细胞加权平均，温度与 panel 基因的更新强度都由留出 panel 基因自校准，不看标签和评价指标）；"
        f"SPATCH 的 Xenium 5K 与 Stereo-seq 各 3 张改走 sp-SVC（与 CosMx 6K 的配置相同），这 {len(SP_NEW)} 张的 Raw、Tangram、moscot、uniPort "
        "在新的基因轴和同一 Raw 选定的分辨率上重新打分；其余 4 张 sp-SVC 切片与 hST、sST 不变。"
        "设计、开发过程和核对见 <code>tier1-ist-refinement-v2-20261216/README.md</code>。"
        f"按路线看 REVISE 高于 Raw 的切片数：sc-SVC {'，'.join(rs('sc', l) for _, l in MET)}；"
        f"sp-SVC {'，'.join(rs('sp', l) for _, l in MET)}（log2 MER 与 MER 同序）。</li>")
mer_li = (
    f"<li>e 的 iST MER：log MER 在全部方法与切片上做 min-max，最大值来自 <code>{mer_e['sid']}</code> 的 {mer_e['meth']}"
    f"（MER {mer_e['val']:.2g}，分母（类型外表达）接近 0；其余所有值不超过 {mer_e['hi']:.3g}），它决定了这一列的上端。"
    f"去掉这一个点再归一化（只为说明，口径没有改）：REVISE {mer_e['rev'][0]:.2f} → {mer_e['rev'][1]:.2f}，Raw {mer_e['raw'][0]:.2f} → {mer_e['raw'][1]:.2f}"
    + "".join(f"，{m} {a:.2f} → {b:.2f}" for m, (a, b) in mer_e["base"].items())
    + ("" if mer_check else "（注意：这里的复算与 e 表里的数不一致，口径待核对）") + "。</li>")
ist_pending_li = (
    "<li><strong>iST 改用 v2 是否进入正式表。</strong>"
    + (f"页面已用 v2：iST 的 ARI 在 {a1_wins['iST'][0]} / {a1_wins['iST'][1]} 张切片上高于 Raw（现行交付 v0 只有 {v0_ari['w']} / {v0_ari['n']}，中位数 {v0_ari['rev']:.2f} 对 {v0_ari['raw']:.2f}），NMI、TMP、MER 的结果见第 4 节。"
       f"需要在图注或正文说明的几点：sc-SVC 15 张上 ARI 只赢 {route_stats[('sc', 'ARI')][0]} / {route_stats[('sc', 'ARI')][1]}（P = {route_stats[('sc', 'ARI')][2]}，不显著），"
       f"ARI 不高于 Raw 的是 {'、'.join(_short[i] for i in ari_lost)}；"
       "B3 CHAOS、B4 PAS、B5 局部熵在 sc-SVC 上仍差于 Raw；真值 <code>revise_Level1</code> 由 REVISE 自己转移，后验估计器又在这一类型内平均，"
       "A1 的提升有一部分来自这一构造（类型间方差占比 0.84–0.99，Raw 0.07–0.24）；独立注释上的结果有好有坏（见 v2 README 第 3 节）。"
       f"sc-SVC 上 TMP、MER 比 v0 低（仍高于 Raw 的切片：TMP {route_stats[('sc', 'TMP')][0]} / {route_stats[('sc', 'TMP')][1]}，MER {route_stats[('sc', 'log2 MER')][0]} / {route_stats[('sc', 'log2 MER')][1]}）。默认结果表、交付物和 b 的单元都没有切换（b 的 Level1 标签在 v2 中不变，只有图下的 ARI 换成了 v2 的值）。"
       if V2_ON else "页面用的是默认表（iST v0）；v2 的表用 <code>--tables-tag ist_v2</code> 生成。")
    + "</li>")

# sST nucleus route (2026-12-17): tag *_sst_route* = tier1_fig3_tables.py --sst-route on top of ist_v2
sst_route_li = ""
if SST_ROUTE:
    _p0 = pd.read_csv(ROOT + "fig3-20261214/fig3_panels_bcd_source_ist_v2.csv")
    _p_all = pd.read_csv(ROOT + f"fig3-20261214/fig3_panels_bcd_source{SFX}_sst_all_cells.csv")
    _p_rs = pd.read_csv(ROOT + f"fig3-20261214/fig3_panels_bcd_source{SFX}_sst_route_slices.csv")
    _lr = L[(L.modality == "sST") & (L.method == "REVISE")]
    n_route, n_sst = _lr[_lr.source == "sst_nucleus_route_20261217"].sample_id.nunique(), _lr.sample_id.nunique()

    def _lay(t, m, layers=("Cellular", "Spatial", "Utility", "Overall")):
        r = t[(t.modality == "sST") & (t.method == m)].iloc[0]
        return " / ".join(f"{r['score_' + k]:.3f}" for k in layers)

    _route_ids = set(_lr[_lr.source == "sst_nucleus_route_20261217"].sample_id)
    _no_route = sorted(set(_lr.sample_id) - _route_ids)
    _no_route_ds = "、".join(f"{d} ×{n}" for d, n in pd.Series([x.split("__")[1] for x in _no_route]).value_counts().items())
    _n_crc = sum("10x-CRC" in x for x in _route_ids)
    _n_225690 = sum("GSE225690" in x for x in _route_ids)
    _extra_img = ("（2026-12-18 补齐图像后加跑：10x-CRC " + str(_n_crc) + " 张用 10x Genomics 数据页上同一切片的显微镜 H&amp;E"
                  "（GEO 只有 CytAssist 拍照图，看不清细胞核），GSE225690 " + str(_n_225690)
                  + " 张用 GEO 样本压缩包里的 hires H&amp;E）") if _n_crc or _n_225690 else ""
    _b_redrawn = [t for t in b_tiles if t["route"]]
    _b_old = [t["meta"]["sample_id"] for t in b_tiles if t["meta"]["platform"] == "Visium" and not t["route"]]
    _rs_rank = _p_rs[_p_rs.modality == "sST"].sort_values("score_Overall", ascending=False)
    # C1 (2026-12-18): defined on few sST slices (needs a tumour / normal region map); say which and what changed there
    _L0 = pd.read_csv(ROOT + "fig3-20261214/fig3_long_bcd_ist_v2.csv", keep_default_na=False)
    _RL = pd.read_csv(ROOT + "sst-placement-bench-20261216/tier1_fill_v1/route_long.csv", keep_default_na=False)

    def _c1(t, m):
        r = t[(t.modality == "sST") & (t.method == m) & (t.metric == "C1_region_subtypes") & (t.status == "ok")]
        return {s: float(v) for s, v in zip(r.sample_id, r.value)}

    _c1_new, _c1_old = _c1(L, "REVISE"), _c1(_L0, "REVISE")
    _c1_all = {s: float(v) for s, v in _RL[(_RL.method == "REVISE-nuclei-all") & (_RL.metric == "C1_region_subtypes")
                                           & (_RL.status == "ok")][["sample_id", "value"]].itertuples(index=False)}
    _c1_ids = sorted(_c1_new)

    def _nc(t, m):
        return float(t[(t.modality == "sST") & (t.method == m)].iloc[0]["C1_region_subtypes"])

    _c1_li = ""
    if _c1_ids and set(_c1_ids) <= _route_ids:
        _c1_li = (f"注意 C1：sST 只有 {len(_c1_ids)} 张切片能算 C1（{'、'.join(s.split('__')[-1] for s in _c1_ids)}；"
                  "要有 Raw 的肿瘤 / 正常区域图），而它们都是这次补齐图像的核路线切片。核路线 spot 内在这几张上为 "
                  + " / ".join(f"{_c1_new[s]:.2f}" for s in _c1_ids) + "（原 REVISE "
                  + " / ".join(f"{_c1_old.get(s, float('nan')):.2f}" for s in _c1_ids) + "，核路线全部细胞 "
                  + " / ".join(f"{_c1_all.get(s, float('nan')):.2f}" for s in _c1_ids) + "），"
                  f"归一化后的 C1 从 {_nc(_p0, 'REVISE'):.3f} 降到 {_nc(src, 'REVISE'):.3f}（Raw {_nc(_p0, 'Raw'):.3f} → {_nc(src, 'Raw'):.3f}），"
                  "这是 sST REVISE 的 Utility 和 Overall 低于 48 张版本的主要原因。P2CRC 在分辨率 0.01 下只有一个 Level1 分成 2 个亚型，"
                  "C1 的值只取决于这一次检验。")
    sst_route_li = (
        "<li>sST（v9 起，表 <code>fig3-20261214/*_ist_v2_sst_route.csv</code>，由 <code>scripts/tier1_fig3_tables.py --sst-route</code> 写出）："
        f"有 H&amp;E 图像的 {n_route} 张切片{_extra_img}，REVISE 换成核路线：从 H&amp;E 分割细胞核作为细胞，spot 内的类型由形态特征（手工特征 + HIPT）"
        "在 spot 的配额内分配（不再随机落位），spot 之间的核用 spot 内已定型的核做类型中心、乘以周边 spot 的组成先验来定型（不训练模型），"
        "表达取最近的同类型 spot 内表达谱（nearest donor），引擎与评分器都固定 8 线程。主表只用 spot 内的细胞；"
        f"其余 {n_sst - n_route} 张（{_no_route_ds}）找不到能识别细胞核的公开图像（GSE189487 没有图像；GSE276841 只有 CytAssist 图像和 10–12 µm/px 的 hires 图），沿用原 REVISE。"
        f"sST 的 REVISE 四层分（Cellular / Spatial / Utility / Overall）：原 {_lay(_p0, 'REVISE')} → 现 {_lay(src, 'REVISE')}；"
        f"补充的全部细胞（spot 内 + spot 外）{_lay(_p_all, 'REVISE')}。"
        f"只看这 {n_route} 张：" + "，".join(f"{r.method} {r.score_Overall:.3f}" for r in _rs_rank.itertuples()) + "（Overall）。"
        "C1、C2 用 Fig. 3 原来为每张切片选定的亚型分辨率（不在新 REVISE 上重选，其他方法的值不变）。"
        + _c1_li +
        "sST 的 Raw 仍是父 spot 表达放到原 REVISE 虚拟细胞上。"
        + "".join(f"b 的 <code>{t['meta']['sample_id']}</code> 窗口改画核路线的全部细胞核（spot 内 + spot 外，按 Level1 着色；"
                  f"{t['meta']['units']['n_in_window']:,} 个，其中 {t['meta']['units']['n_out_of_spot']:,} 个在 spot 之外），"
                  f"图下的 Section ARI 仍是主表（spot 内）的值，全部细胞的 ARI 为 {t['meta']['units']['all_cells_ari']:.3f}。"
                  for t in _b_redrawn)
        + (f"b 里其余 Visium 窗口（{'、'.join(_b_old)}）还没有核路线的图块，仍是原 REVISE 的虚拟细胞。" if _b_old else "")
        + "路线比较与核对见 "
        "<code>sst-placement-bench-20261216/README.md</code>。</li>")


page = f"""<!doctype html>
<html lang="zh"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Fig. 3 新版版式草图</title>
<style>{CSS}</style></head><body>
<div class="wrap">
<header>
<p class="eyebrow">REVISE · Figure 3 · 版式草图 {('v12 · 2026-12-18' if any(t["route"] for t in b_tiles) else 'v9 · 2026-12-17') if SST_ROUTE else 'v8 · 2026-12-16'}</p>
<h1>Fig. 3 新版版式：先讲应用广度，再讲 Raw 与 REVISE 的对比</h1>
<p class="lede">这一版把 Fig. 3 的主线改成两步：先用平台和组织两个维度展示评估数据集的覆盖面，再按平台、按组织比较 Raw 与 REVISE，最后与各平台的 baseline 比较。三层 BioFidelity 的完整设计仍在 <a href="fig3-biofidelity-metrics.html">fig3-biofidelity-metrics.html</a>。</p>
<p class="note">五个 panel 都是数据。b 在 {len(b_tiles)} 张样例切片上各取一个窗口，画 REVISE 的评分单元和 Level1 标签，{b_with_image} 张以同一窗口的图像为底图（模式动物的两张没有公开图像）。a、c、d、e 由 <code>reconstruction-analysis/</code> 下的结果表计算{'；iST 已换成 2026-12-16 的 refinement v2 结果（15 张 sc-SVC 用后验估计器，SPATCH 的 6 张大 panel 切片改走 sp-SVC，见第 3 节），这是草图用的副本，默认结果表和交付物没有切换' if V2_ON else '（默认结果表，iST 为现行交付 v0）'}。</p>
</header>
<section>
<div class="figure"><svg viewBox="0 0 {W} {H:.0f}" role="img" aria-label="Fig. 3 layout sketch. a, sections per platform and per tissue. b, twelve example sections, REVISE over H&amp;E, colored by cell type. c and d, Raw versus REVISE box plots for four metrics by platform class and by tissue class. e, method by metric dot matrix against baselines.">{svg}</svg></div>
</section>
<article class="doc">
<h2>1. 各 panel 的内容</h2>
{table(["Panel", "内容", "分组", "数据"], [
    ("a", "评估数据集的切片数，左按平台、右按组织", "平台分 iST / hST / sST；组织分 Human tumor / Human normal / Model organism", "<code>tier1-priority-datasets-20261204.csv</code>"),
    ("b", "样例切片一个窗口内的 REVISE 空间图，按细胞类型着色，底图是同一窗口的图像，每张带自己的图例和该切片的全片 ARI", "左列三类平台各两张；右列三类组织各两张", "<code>fig3-20261214/panel_b_data/</code>"),
    ("c", "四项指标的 Raw 与 REVISE 箱线图，每点一张切片", "iST / hST / sST", f"<code>{Path(LONG).relative_to(ROOT)}</code>"),
    ("d", "同 c", "Human tumor / Human normal / Model organism", "同 c"),
    ("e", "REVISE、Raw 与各平台 baseline 的归一化均值，外圈标出每列最高", "每类平台一张表", f"<code>{Path(SRC).relative_to(ROOT)}</code>"),
])}
<h2>2. 分组规则</h2>
<h3>平台三类</h3>
{table(["类别", "切片数", "平台与切片数"], plat_rows, (1,))}
<h3>组织三类</h3>
<p>先按物种、再按病理状态归类：人的切片分肿瘤和正常组织（癌旁、健康供体），小鼠和斑马鱼的切片归为模式动物。Lung 和 Colorectum 因此各出现在人的两类里。人胶质母细胞瘤记为 Brain，与 Mouse brain 分开，共 11 种组织。</p>
{table(["类别", "切片数", "组织与切片数"], cls_rows, (1,))}
<ul>
<li>Human normal：E-MTAB-13530 的癌旁与健康供体肺 20 张，10x CRC 的癌旁结肠 2 张。</li>
<li>Model organism：小鼠脑 13 张（其中 3 张是 AD 模型：Xenium 1 张、CosMx 2 张），小鼠结肠 1 张，斑马鱼胚胎 1 张（5 hpf，没有图像）。这一类不再按病理状态细分。</li>
</ul>
<h3>Visium 数据集的组织来源</h3>
<p>仓库的清单里没有组织字段，下面 5 个数据集的组织取自公开记录（2026-12-14 查询）。</p>
{geo_tab}
<h2>3. 指标口径</h2>
<ul>
<li>主图只放 ARI、NMI、TMP、MER 四项。定义见 <code>reconstruction-analysis/tier1-results-20261206/metric-definitions.csv</code> 的 A1 与 A5。</li>
<li>ARI、NMI 的聚类分辨率（v7 起）：每张切片在 0.3、0.5、0.8 三档里取 Raw 的 ARI + NMI 最高的一档（并列取较低的一档；sST 用单细胞级的 Raw），该切片的所有方法都在这一档上聚类，做法取自原 Visium HD 分析 notebook。此前是在 REVISE 上从 25 档（0.01 到 2.0）里选。其余口径不变：全片、共有基因、50 个主成分、同一张连通图、种子 0。选中 0.3 / 0.5 / 0.8 的切片数：iST {' / '.join(map(str, res_n['iST']))}，hST {' / '.join(map(str, res_n['hST']))}，sST {' / '.join(map(str, res_n['sST']))}；只看 ARI 的话有 {res_ari_only} 张会换一档。数据与校验见 <code>tier1-a1-raw-resolution-20261214/README.md</code>，旧口径的表保留为 <code>fig3-20261214/*_revise_resolution.csv</code>。</li>
<li>改口径后（iST 仍是 v0，取自默认表 <code>fig3_long_bcd.csv</code>）REVISE 的 ARI 中位数：iST {a1_med[('old', 'iST', 'REVISE')]:.2f} → {a1_med[('new', 'iST', 'REVISE')]:.2f}，hST {a1_med[('old', 'hST', 'REVISE')]:.2f} → {a1_med[('new', 'hST', 'REVISE')]:.2f}，sST {a1_med[('old', 'sST', 'REVISE')]:.2f} → {a1_med[('new', 'sST', 'REVISE')]:.2f}；Raw：iST {a1_med[('old', 'iST', 'Raw')]:.2f} → {a1_med[('new', 'iST', 'Raw')]:.2f}，hST {a1_med[('old', 'hST', 'Raw')]:.2f} → {a1_med[('new', 'hST', 'Raw')]:.2f}，sST {a1_med[('old', 'sST', 'Raw')]:.2f} → {a1_med[('new', 'sST', 'Raw')]:.2f}。</li>
{ist_v2_li}
{sst_route_li}
<li>三类平台都在单细胞单元上打分。sST 的 Raw 是把父 spot 的 Raw 表达放到 REVISE 的虚拟细胞上，标签用 REVISE 的 Level1（见 <code>tier1-sst-cell-raw-20261214/README.md</code>）。</li>
<li>c、d：MER 取 log2，纵轴截到第 92 百分位；P 为逐切片配对的双侧 Wilcoxon 检验。</li>
<li>e：归一化沿用 <code>scripts/tier1_fig3.py</code>，每格是该方法在自己有结果的切片上的均值；“Mean”是四项的平均，不是 Cellular 层得分。</li>
{mer_li}
<li>e 的 sST：TESLA、iStar 有 {tab['sST']['TESLA'][1]} 张，Spotiphy {tab['sST']['Spotiphy'][1]} 张（共 {tab['sST']['REVISE'][1]} 张）。其中 12 张的图像在 2026-12-14 补齐后才运行这三个方法（见 <code>tier1-sst-image-gapfill-20261214/README.md</code>）；其余切片没有公开图像，或 Spotiphy 的核分割不可用。</li>
</ul>
<h3>b 的数据与画法</h3>
<ul>
<li>只画 REVISE。单元、坐标和标签取自评分器写出的 <code>units.csv</code>（QZ 上的 <code>tier1_protocol_rescore_20261209</code>），只画计入评分的单元，按其中的 Level1 标签着色。iST 是细胞，Visium HD 是 8 µm bin，Slide-seqV2 是 bead，sST 是 REVISE 生成的虚拟细胞。</li>
<li>共 {len(b_tiles)} 张，{b_with_image} 张有底图。底图有三种来源，分辨率差别很大：全分辨率显微镜 H&E（0.22 到 0.38 µm/px，6 张）；Space Ranger 的 hires 图像（4.0 到 4.4 µm/px，Visium 肺癌与乳腺癌 2 张）；CytAssist 图像（约 4.6 µm/px，10x 癌旁结肠 Visium 2 张）。全分辨率底图的 6 张取 700 µm；Visium 肺癌、乳腺癌、癌旁结肠 P5 和两张模式动物切片取 1,500 µm，癌旁结肠 P3 取 2,000 µm（让黏膜、黏膜下层和肌层同时入画）；每张图右下角有比例尺。</li>
<li>Visium 的坐标按条码对 <code>tissue_positions</code> 做最小二乘映射到图像像素，4 张切片的拟合残差都小于 1e-9 像素；CytAssist 图像再用对齐文件里的 <code>transformImages</code>。</li>
<li>每张图最常见的 7 种类型各占一色，其余并入 Other。用同一套参考注释的切片共用配色：10x 结直肠的 3 张、SPATCH 的结肠癌（CosMx、Visium HD）与卵巢癌 3 张，同一类型在这些图里颜色相同。底图按同一平均亮度调淡，单元画得比实际尺寸小，让底图露出来。</li>
<li>左列每行第一张于 2026-12-18 换成（用户要求，原来三张是同一病人结直肠癌的相邻切片）：iST 的 Xenium 乳腺癌 Rep1（10x FFPE）、hST 的 SPATCH Visium HD 新鲜冷冻结肠癌、sST 的 Visium 肺癌 P24-T1（E-MTAB-13530）。三张都有同一切片的底图，四项指标都高于 Raw，REVISE 的 ARI 在该切片所有方法中最高。</li>
<li>每张图下的 Section ARI 是该切片全片的 ARI（REVISE，后面是 Raw），即 c、d 里对应的那个点，不是窗口内的值。其中 9 张是按旧口径（分辨率在 REVISE 上选，iST 为 v0）的全片 ARI 挑的（2026-12-18 换上的 3 张按现行口径挑），12 张按旧口径 {sum(v >= 0.90 for v in b_old)} 张不低于 0.90。按现行口径（分辨率在 Raw 上选{'，iST 为 v2' if V2_ON else ''}）它们的 REVISE ARI 在 {b_min:.3f} 到 {max(b_ari):.3f} 之间，{b_n90} 张不低于 0.90；最低的两张是 <code>{b_low[0][1]}</code>（{b_low[0][0]:.3f}，Raw {b_low[0][2]:.3f}）和 <code>{b_low[1][1]}</code>（{b_low[1][0]:.3f}，Raw {b_low[1][2]:.3f}）。全部切片的 REVISE ARI 中位数是 iST {b_med['iST']:.2f}、hST {b_med['hST']:.2f}、sST {b_med['sST']:.2f}，b 里 {len(b_sst_rank)} 张 Visium 在 sST 的 {len(_sst)} 张中排第 {'、'.join(map(str, b_sst_rank))}。样例尚未按新口径重挑，见待定事项。</li>
<li>SPATCH 的四张（iST 的 CosMx 结肠癌、hST 的 Visium HD 结肠癌、Human tumor 的 CosMx 肝癌和 Visium HD 卵巢癌）用 BioImage Archive S-BIAD1900 的 H&E：图像像素 = 交付坐标 ÷ H&E 分辨率。两张 CosMx 的公开图像相对细胞有位移，图上已校正：肝癌窗口 (15, 19) µm（Hepatocyte 密度与组织深浅的相关 0.28，校正后 0.43），结肠癌窗口 (0, 20) µm（细胞密度与核染色的相关 0.25，校正后 0.46，窗口 3 × 3 分块的峰值都在 2 µm 以内）。两张 Visium HD 不需要校正：卵巢癌的 Epithelial bin 与核染色的相关在零位移处 0.69，峰值 0.71；结肠癌在零位移处 0.51，峰值 0.52（偏 (1.5, 4.5) µm），偏离都不超过一个 bin。这两张切片交付坐标的单位不是真实微米：8 µm bin 的间距是 7.453 个单位，比例尺按 bin 间距标定（0.379 µm/px），H&E 分辨率 0.3528 只用于坐标到像素的换算（结肠癌沿用卵巢癌的这个值，上面的相关说明它对得上）。</li>
<li>Xenium 乳腺癌 Rep1 用 10x 随数据发布的 H&E 与对齐矩阵（<code>he_imagealignment.csv</code>，H&E 像素到形态图像像素，0.2125 µm/px）；窗口内细胞落在细胞核上，没有再校正。</li>
<li>右列除 Human normal 外不用 Visium；Visium HD 属于 hST，与 Visium 是不同的平台。</li>
<li>Human normal 的 22 张切片全部是 Visium，这一行只能用 Visium。其中 20 张肺切片的 REVISE ARI 都不超过 {_lung_normal.max():.2f}，高于它的只有 10x CRC 的两张癌旁结肠，所以这一行现在是两张结肠（P5 与 P3）。</li>
<li>模式动物的两张（Xenium 小鼠脑 FAD_1 的海马、Slide-seqV2 小鼠小脑）没有底图。Slide-seq 把切片贴在 bead 阵列上后直接消化建库，流程里不给组织成像，公开数据只有计数和 bead 坐标；FAD_1 的公开数据（Zenodo 10520022）只有细胞表，手头的图像是相邻 Visium 切片的 H&E，与 Xenium 细胞不在同一坐标系。模式动物的 15 张切片里目前只确认 Visium 小鼠脑带图像（osmFISH 的原始图像需向作者索取；BaristaSeq、STARmap、MERFISH 的公开图像未核查）。</li>
</ul>
{b_tab}
<h2>4. 当前数值</h2>
<h3>c：按平台</h3>
{table(["指标", "分组", "切片数", "Raw 中位数", "REVISE 中位数", "REVISE 更高", "P"], stat_rows("c"), range(2, 7))}
<h3>d：按组织</h3>
{table(["指标", "分组", "切片数", "Raw 中位数", "REVISE 中位数", "REVISE 更高", "P"], stat_rows("d"), range(2, 7))}
<h3>e：与 baseline 比较</h3>
{e_tabs}
<h2>5. 待定事项</h2>
<ul>
<li><strong>b 的模式动物一行。</strong>现在是两张非 Visium 切片，都没有底图。唯一带图像的模式动物切片是 Visium 小鼠脑（H&E，0.89 µm/px，v4 用过），它的全片 ARI 是 {B_ARI.loc['Visium__Visium-mouse-brain__ST-mouse-brain', 'REVISE']:.3f}；如果这一行更需要底图，可以把其中一张换回它。</li>
<li><strong>b 的 Human normal 一行。</strong>116 张里的正常组织只有 Visium，b 里两张都是癌旁结肠。10x 的 Visium HD 正常结肠（P3NAT、P5NAT）有公开的全分辨率 H&E，原始数据已在 QZ 上，但没有跑过 REVISE，也不在 116 张内；要用它们需要先授权重建并决定是否纳入。</li>
{ist_pending_li}
<li><strong>b 里仍偏低的一张。</strong>sST 的 Visium 乳腺癌 CID4465 的 REVISE ARI 是 {B_ARI.loc['Visium__zenodo.4739739__CID4465', 'REVISE']:.3f}（Raw {B_ARI.loc['Visium__zenodo.4739739__CID4465', 'Raw']:.3f}），是 12 张里最低的。可替换的 sST 切片有 {b_candidates([('Visium 肾 GSM6415706', 'Visium__GSE210041__GSM6415706', 'hires 图像'), ('Visium 肺癌 P17-T1', 'Visium__E-MTAB-13530__P17-T1', 'hires 图像'), ('Visium 乳腺癌 GSE243280 Sample-1', 'Visium__GSE243280__Sample-1', '图像未核查')])}；换掉它 b 就没有乳腺 Visium 了（乳腺另有 iST 的 Xenium Rep1）。</li>
<li><strong>b 的选片口径。</strong>样例按全片 ARI 挑，高于各类的中位数。图注宜写“样例切片”而不是“代表性切片”；如果希望 b 反映典型水平，可改为每类取接近中位数的切片。</li>
<li><strong>b 的组织重复。</strong>12 张里有 5 张是结直肠（SPATCH 结肠癌 2 张、10x CRC 的 Visium HD P5 与两张癌旁结肠），乳腺 2 张（Xenium Rep1、Visium CID4465），肺 1 张（Visium P24-T1），肝、卵巢各 1 张。</li>
<li><strong>C1、C2 的分辨率。</strong>亚型指标的分辨率仍在 REVISE 上从 25 档里选（C1 + C2 最高），没有随 A1 一起改；是否也改成在 Raw 上从三档里选，需要确认。</li>
<li><strong>标签类指标的循环性。</strong>sST 在单细胞级用 REVISE 自己预测的类型打分，Spotiphy 同理；图注需要写明。</li>
</ul>
<h2>6. 重新生成</h2>
<p><code>.venv/bin/python scripts/tier1_fig3_layout_sketch.py</code>（默认 <code>--tables-tag ist_v2</code>，读 <code>fig3-20261214/*_ist_v2.csv</code>；<code>--tables-tag ''</code> 读默认表）读取上面的结果表和 <code>fig3-20261214/panel_b_data/</code> 并重写本页；结果表更新后重跑即可。b 的窗口由 <code>scripts/tier1_fig3_panel_b.py</code> 生成，换切片或换窗口的步骤见 <code>fig3-20261214/panel_b_data/README.md</code>。</p>
</article>
</div>
</body></html>"""
Path(OUT).write_text(page, encoding="utf-8")
print(f"wrote {OUT} ({len(page):,} bytes; figure height {H:.0f})")
