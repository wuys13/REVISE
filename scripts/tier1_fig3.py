"""Figure 3 panels b-d (per-metric tables for iST, hST, sST) from the per-dataset result tables.

Layout follows the Fig. 3 sketch in "Fig. 3 BioFidelity 指标梳理": one row per method, 16 scored metrics in three
layers (Cellular 7, Spatial 5, Utility 4), each cell the mean normalized value over the slices where the method has
that metric (circle area and shade), a dash where it has none; on the right the layer scores and Overall as bars.

Scoring (sketch section 7): bounded metrics are used as they are (ASW rescaled to (x+1)/2, PAS flipped to 1-x);
MER is log-transformed; unbounded metrics (MISC, MIDC, CHAOS, local entropy, MER, C-layer counts) are min-max
scaled to 0-1 over all methods x slices of the modality, lower-is-better ones flipped. A layer score is the mean of
the method's cell values in that layer; a hollow bar marks a method missing a metric that Raw has. Overall is the
mean of the three layer scores.
"""

import argparse
import glob
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

# 1. 关键两行：让文字以 TrueType 轮廓形式写进 PDF
mpl.rcParams['pdf.fonttype'] = 42      # 嵌入 TrueType
mpl.rcParams['ps.useafm'] = False      # 防止回退到 AFM

from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd

from matplotlib import font_manager

_AVAILABLE = {f.name for f in font_manager.fontManager.ttflist}
# Arial where installed, else its metric-compatible Liberation Sans; DejaVu Sans supplies missing glyphs
mpl.rcParams['font.family'] = [f for f in ('Arial', 'Liberation Sans', 'DejaVu Sans') if f in _AVAILABLE]
mpl.rcParams['svg.fonttype'] = 'none'

INK, INK2, INK3 = '#121413', '#4e5350', '#7a7f7c'
BAND, SURFACE = '#eef0ee', '#ffffff'
SQ = ['#e6eef8', '#b7d3f6', '#86b6ef', '#5598e7', '#2a78d6', '#184f95']
SQ_EDGES = [0.2, 0.4, 0.55, 0.7, 0.85]
HDR = ['#e3ecf6', '#e2f1ea', '#f3ece2', '#ecebef']
GROUP_COLOR = {'raw': '#2a78d6', 'bas': '#1baf7a', 'ctl': '#9a9d99', 'rev': '#eb6834'}

LAYERS = {
    'Cellular': [('A1_ARI', 'ARI'), ('A1_NMI', 'NMI'), ('A2_ASW', 'ASW'), ('A3_cLISI', 'cLISI'),
                 ('A4_isolated_labels', 'Iso. labels'), ('A5_TMP', 'TMP'), ('A5_MER', 'MER')],
    'Spatial': [('B1_MISC', 'MISC'), ('B2_MIDC', 'MIDC ↓'), ('B3_CHAOS', 'CHAOS ↓'), ('B4_PAS', 'PAS ↓'),
                ('B5_local_entropy', 'Local entropy ↓')],
    'Utility': [('C1_region_subtypes', 'Region subtypes'), ('C2_nhood_enrichment', 'Nhood enrichment'),
                ('C3_hallmark_programs', 'Hallmark programs'), ('C4_ligand_receptor', 'L–R pairs')],
}
METRICS = [m for items in LAYERS.values() for m, _ in items]
LAYER_OF = {m: layer for layer, items in LAYERS.items() for m, _ in items}
BOUNDED = {'A1_ARI', 'A1_NMI', 'A2_ASW', 'A3_cLISI', 'A4_isolated_labels', 'A5_TMP', 'B4_PAS'}
LOWER_IS_BETTER = {'B2_MIDC', 'B3_CHAOS', 'B4_PAS', 'B5_local_entropy'}

ROWS = {
    'iST': ['Raw', 'type-mean', 'Tangram', 'moscot', 'uniPort', 'REVISE'],
    'hST': ['Raw', 'kNN', 'Gaussian', 'ResolVI', 'SPLIT', 'Proseg', 'type-mean', 'REVISE'],
    'sST': ['Raw', 'TESLA', 'iStar', 'Spotiphy', 'type-mean', 'REVISE'],
}
TITLE = '{m}: per-metric scores (each cell = mean over slices; circle area and shade = normalized value)'


def group(method):
    return {'Raw': 'raw', 'REVISE': 'rev', 'type-mean': 'ctl'}.get(method, 'bas')


def load(root):
    files = sorted(glob.glob(str(Path(root) / '*' / '*.csv')))
    files = [f for f in files if Path(f).parent.name in ROWS]
    return pd.concat([pd.read_csv(f, dtype=str, keep_default_na=False, encoding='utf-8-sig') for f in files])


def normalize(table):
    """Per slice x method normalized values (NaN where the metric is not ok), modality by modality."""
    out = []
    for modality, part in table.groupby('modality'):
        values = pd.DataFrame(index=part.index)
        for metric in METRICS:
            x = pd.to_numeric(part[metric].where(part[f'{metric}_status'] == 'ok'), errors='coerce')
            if metric == 'A2_ASW':
                x = (x + 1) / 2
            elif metric == 'B4_PAS':
                x = 1 - x
            elif metric not in BOUNDED:
                if metric == 'A5_MER':
                    x = np.log(x.where(x > 0))
                lo, hi = x.min(), x.max()
                x = (x - lo) / (hi - lo) if hi > lo else x * np.nan
                if metric in LOWER_IS_BETTER:
                    x = 1 - x
            values[metric] = x.clip(0, 1)
        out.append(pd.concat([part[['modality', 'sample_id', 'method']], values], axis=1))
    return pd.concat(out)


def summarize(norm, modality):
    part = norm[norm['modality'] == modality]
    cells = part.groupby('method')[METRICS].mean().reindex(ROWS[modality])
    n_slices = part.groupby('method')[METRICS].count().reindex(ROWS[modality])
    raw_has = cells.loc['Raw'].notna()
    scores = pd.DataFrame(index=cells.index, columns=list(LAYERS) + ['Overall'], dtype=float)
    complete = pd.DataFrame(True, index=cells.index, columns=scores.columns)
    for layer, items in LAYERS.items():
        cols = [m for m, _ in items]
        scores[layer] = cells[cols].mean(axis=1)
        complete[layer] = ~(raw_has[cols] & cells[cols].isna()).any(axis=1)
    scores['Overall'] = scores[list(LAYERS)].mean(axis=1, skipna=False)
    complete['Overall'] = complete[list(LAYERS)].all(axis=1)
    slices = part.groupby('method')['sample_id'].nunique().reindex(ROWS[modality]).fillna(0).astype(int)
    with_any = part.dropna(subset=METRICS, how='all').groupby('method')['sample_id'].nunique()
    return cells, scores, complete, slices, with_any.reindex(ROWS[modality]).fillna(0).astype(int), n_slices


def shade(value):
    return SQ[int(np.searchsorted(SQ_EDGES, value, side='right'))]


# geometry in points (1 unit = 1 pt); y grows downwards
WIDTH = 518.0
X_LABEL = 4.0
X0 = 66.0           # first metric column centre
DX = 18.5           # metric column spacing
GAP = 6.0           # extra gap between layers
X_SCORE = 390.0     # first score column left edge
DS = 32.0           # score column spacing
BAR_MAX = 14.0
ROW_H = 11.5
R_MAX = 4.9


def metric_x():
    xs, x = {}, X0
    for i, (layer, items) in enumerate(LAYERS.items()):
        if i:
            x += GAP
        for metric, _ in items:
            xs[metric] = x
            x += DX
    return xs


def panel_height(modality):
    return 24 + 58 + ROW_H * len(ROWS[modality]) + 8


def draw_table(ax, top, label, modality, cells, scores, complete, slices, with_any):
    xs = metric_x()
    ax.text(X_LABEL, top + 9, label, fontsize=10, fontweight='bold', color=INK, va='baseline')
    ax.text(X_LABEL + 12, top + 9, TITLE.format(m=modality), fontsize=7, fontweight='bold', color=INK2,
            va='baseline')
    head = top + 16
    for i, (layer, items) in enumerate(LAYERS.items()):
        left = xs[items[0][0]] - DX / 2 + 1
        right = xs[items[-1][0]] + DX / 2 - 1
        ax.add_patch(FancyBboxPatch((left, head), right - left, 9, boxstyle='round,pad=0,rounding_size=1.8',
                                    fc=HDR[i], ec='none'))
        ax.text((left + right) / 2, head + 6.6, layer, fontsize=6.5, fontweight='bold', color=INK2, ha='center')
    for i, name in enumerate(list(LAYERS) + ['Overall']):
        left = X_SCORE + i * DS
        ax.add_patch(FancyBboxPatch((left, head), DS - 4, 9, boxstyle='round,pad=0,rounding_size=1.8',
                                    fc=HDR[i], ec='none'))
        ax.text(left + (DS - 4) / 2, head + 6.6, name, fontsize=6, fontweight='bold', color=INK2, ha='center')
    base = head + 50
    for layer, items in LAYERS.items():
        for metric, name in items:
            ax.text(xs[metric] - 2, base, name, fontsize=6, color=INK2, rotation=50, rotation_mode='anchor',
                    ha='left', va='baseline')
    ax.text(X_SCORE, base, 'Layer score (bar length = 0–1)', fontsize=6, color=INK2, va='baseline')
    y0 = base + 5
    total = slices.max()
    for r, method in enumerate(ROWS[modality]):
        yc = y0 + r * ROW_H + ROW_H / 2
        if r % 2 == 0:
            ax.add_patch(Rectangle((X_LABEL - 2, yc - ROW_H / 2), X_SCORE + 4 * DS - X_LABEL - 2, ROW_H,
                                   fc=BAND, ec='none', zorder=0))
        bold = method == 'REVISE'
        ax.text(X_LABEL, yc + 2.3, method, fontsize=6.5, fontweight='bold' if bold else 'normal', color=INK)
        n = with_any[method]
        if n < total:
            ax.text(X_LABEL + 36, yc + 2.2, f'n={n}', fontsize=5, color=INK3)
        for metric in METRICS:
            v = cells.at[method, metric]
            if pd.isna(v):
                ax.plot([xs[metric] - 2.6, xs[metric] + 2.6], [yc, yc], color=INK3, lw=0.9, solid_capstyle='butt')
            else:
                ax.add_patch(Circle((xs[metric], yc), R_MAX * np.sqrt(max(v, 0.02)), fc=shade(v), ec=SURFACE,
                                    lw=0.5, zorder=2))
        color = GROUP_COLOR[group(method)]
        for i, name in enumerate(list(LAYERS) + ['Overall']):
            left = X_SCORE + i * DS
            v = scores.at[method, name]
            if pd.isna(v):
                ax.plot([left, left + 5], [yc, yc], color=INK3, lw=0.9, solid_capstyle='butt')
                continue
            hollow = not complete.at[method, name]
            ax.add_patch(Rectangle((left, yc - 3.3), BAR_MAX * v, 6.6, fc='none' if hollow else color, ec=color,
                                   lw=0.7 if hollow else 0, zorder=2))
            ax.text(left + BAR_MAX * v + 1.5, yc + 2.1, f'{v:.2f}', fontsize=5.5, color=INK2,
                    family=['DejaVu Sans Mono', 'Liberation Mono'])
    return y0 + len(ROWS[modality]) * ROW_H


def draw_legend(ax, top):
    y = top + 9
    x = X_LABEL
    ax.text(x, y + 2, 'Normalized value', fontsize=6, color=INK2)
    x += 50
    for v in (0.1, 0.3, 0.5, 0.7, 0.9):
        ax.add_patch(Circle((x, y), R_MAX * np.sqrt(v), fc=shade(v), ec=SURFACE, lw=0.5))
        ax.text(x, y + 11, f'{v:.1f}', fontsize=5.5, color=INK2, ha='center')
        x += 15
    x += 6
    ax.plot([x, x + 6], [y, y], color=INK3, lw=0.9)
    ax.text(x + 9, y + 2, 'n/a (no output for the method)', fontsize=6, color=INK2)
    x += 100
    ax.text(x, y + 2, '↓ flipped, larger = better', fontsize=6, color=INK2)
    x += 74
    for key, name in (('raw', 'Raw'), ('bas', 'External baseline'), ('ctl', 'type-mean'), ('rev', 'REVISE')):
        ax.add_patch(Rectangle((x, y - 3), 8, 6, fc=GROUP_COLOR[key], ec='none'))
        ax.text(x + 10, y + 2, name, fontsize=6, color=INK2)
        x += 16 + 3.4 * len(name)
    y2 = y + 18
    ax.add_patch(Rectangle((X_LABEL, y2 - 3), 8, 6, fc='none', ec=INK3, lw=0.7))
    ax.text(X_LABEL + 11, y2 + 2, 'hollow bar: the method lacks a metric of this layer that Raw has '
            '(score averages the metrics it has); n = slices with at least one scored metric',
            fontsize=5.5, color=INK2)
    return y2 + 8


def new_figure(height):
    fig = plt.figure(figsize=(WIDTH / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(height, 0)
    ax.axis('off')
    return fig, ax


def render_bcd(table, out, pdf=None):
    norm = normalize(table)
    summaries = {m: summarize(norm, m) for m in ROWS}
    labels = {'iST': 'b', 'hST': 'c', 'sST': 'd'}
    height = sum(panel_height(m) for m in ROWS) + 40
    fig, ax = new_figure(height)
    top = 4
    for modality in ROWS:
        cells, scores, complete, slices, with_any, _ = summaries[modality]
        bottom = draw_table(ax, top, labels[modality], modality, cells, scores, complete, slices, with_any)
        top = bottom + 10
        if modality != 'sST':
            ax.plot([X_LABEL - 2, WIDTH - 4], [top - 4, top - 4], color='#d8dbd8', lw=0.6)
    draw_legend(ax, top - 4)
    if out is not None:
        fig.savefig(out, dpi=300)
    if pdf is not None:
        pdf.savefig(fig, dpi=300)
    plt.close(fig)
    return norm, summaries

# ---------------------------------------------------------------- panel e
E_CASES = [  # (sample_id, column title)
    ('Xenium__10x-CRC__P2CRC', 'iST · Xenium CRC P2'),
    ('Xenium__10x-FFPE__Rep1', 'iST · Xenium breast Rep1'),
    ('Visium-HD__10x-CRC__P2CRC', 'hST · Visium HD CRC P2'),
    ('Slide-seqV2__HTAPP__HTAPP-364-SMP-1321', 'hST · Slide-seqV2 HTAPP-364'),
    ('Visium__10x-CRC__P2CRC', 'sST · Visium CRC P2'),
    ('Visium__E-MTAB-13530__P24-T1', 'sST · Visium P24-T1'),
]
PALETTE = ['#2a78d6', '#1baf7a', '#6250d6', '#eb6834', '#d6a22a', '#c2417f', '#3fb6c9', '#8a5a2b']
OTHER = '#c9ccc9'
SEQ = mpl.colors.LinearSegmentedColormap.from_list('sq', SQ)
E_LEFT, E_COL, E_BOX, E_TOP = 58.0, 76.5, 70.0, 26.0


def _blend(color, amount):
    """amount > 0 mixes toward white, < 0 toward black."""
    rgb = np.array(mpl.colors.to_rgb(color))
    return tuple(rgb + (1 - rgb) * amount if amount >= 0 else rgb * (1 + amount))


def _radius(xy, factor):
    from scipy.spatial import cKDTree
    if len(xy) < 2:
        return 1.0
    d, _ = cKDTree(xy).query(xy, k=2)
    return float(np.median(d[:, 1])) * factor


def _type_colors(frames):
    counts = pd.concat([f['Level1'] for f in frames]).value_counts()
    return {label: PALETTE[i] if i < len(PALETTE) else OTHER for i, label in enumerate(counts.index)}


def _frame(ax, x, y, size):
    ax.add_patch(Rectangle((x, y), size, size, fc='white', ec='#d8dbd8', lw=0.5, zorder=0))


def _scatter_box(fig, ax_main, x, y, size, height):
    """An inset axes covering a square of the page coordinates (pt, y downwards)."""
    W, H = fig.get_size_inches() * 72
    return fig.add_axes([x / W, 1 - (y + size) / H, size / W, size / H])


def render_e(data, out, label='e', pdf=None):
    from matplotlib.collections import PatchCollection
    height = E_TOP + 6 * (E_BOX + 4) + 2 * 10 + 4 + 16 + 9 * 6.2 + 22
    fig, ax = new_figure(height)
    ax.text(X_LABEL, 11, label, fontsize=10, fontweight='bold', color=INK)
    ax.text(X_LABEL + 12, 11, 'Representative slices: three layers, Raw (top) and REVISE (bottom) of the same slice',
            fontsize=7, fontweight='bold', color=INK2)
    rows = [('e1', 'Cellular', 'UMAP', 'colour = Level1'), ('e2', 'Spatial', 'interface window', 'colour = subtype'),
            ('e3', 'Utility', 'same window', 'program score')]
    sources = []
    for c, (sample, title) in enumerate(E_CASES):
        folder = Path(data) / sample
        meta = json.loads((folder / 'meta.json').read_text())
        cx = E_LEFT + c * E_COL
        ax.text(cx + E_BOX / 2, E_TOP - 2, title, fontsize=5.6, fontweight='bold', color=INK2, ha='center')
        umaps = {m: pd.read_csv(folder / f'umap_{m}.csv', dtype={'unit_id': str}) for m in ('Raw', 'REVISE')}
        windows = {m: pd.read_csv(folder / f'window_{m}.csv', dtype={'unit_id': str}) for m in ('Raw', 'REVISE')}
        colors = _type_colors([umaps['Raw'], windows['Raw'], windows['REVISE']])
        for r, method in enumerate(('Raw', 'REVISE')):
            # e1
            y = E_TOP + 4 + r * (E_BOX + 4)
            sub = _scatter_box(fig, ax, cx, y, E_BOX, height)
            u = umaps[method]
            sub.scatter(u['umap1'], u['umap2'], s=0.15, lw=0, c=[colors.get(v, OTHER) for v in u['Level1']],
                        rasterized=True)
            sub.set_xticks([]); sub.set_yticks([])
            for side in sub.spines.values():
                side.set_color('#d8dbd8'); side.set_linewidth(0.5)
            # e2 and e3
            w = windows[method]
            win = meta['window']
            spots = (w['unit_type'] == 'spot').all() if len(w) else False
            xy = w[['x', 'y']].to_numpy()
            radius = _radius(xy, 0.275 if spots else 0.5)
            raw = windows['Raw']
            if not spots and len(raw) and (raw['unit_type'] == 'spot').all():
                # reconstructed cells cluster inside each spot; keep them visible next to the spots
                radius = max(radius, 0.3 * _radius(raw[['x', 'y']].to_numpy(), 0.275))
            for k, kind in enumerate(('sub', 'program')):
                yk = E_TOP + 4 + (k + 1) * (2 * (E_BOX + 4) + 10) + r * (E_BOX + 4)
                box = _scatter_box(fig, ax, cx, yk, E_BOX, height)
                if kind == 'sub':
                    shades = {}
                    for typ, part in w.groupby('Level1'):
                        order = part['sublabel'].value_counts().index
                        steps = [0, 0.45, -0.35, 0.7, -0.55, 0.25, -0.2]
                        for i, s in enumerate(order):
                            shades[s] = _blend(colors.get(typ, OTHER), steps[i % len(steps)])
                    face = [shades[s] for s in w['sublabel']]
                else:
                    score = w['program'].rank(pct=True).fillna(0).to_numpy()
                    face = SEQ(score)
                patches = [Circle((px, py), radius) for px, py in xy]
                box.add_collection(PatchCollection(patches, facecolors=face, edgecolors='none', rasterized=True))
                box.set_xlim(win['x0'], win['x0'] + win['side'])
                box.set_ylim(win['y0'] + win['side'], win['y0'])
                box.set_aspect('equal')
                box.set_xticks([]); box.set_yticks([])
                for side in box.spines.values():
                    side.set_color('#d8dbd8'); side.set_linewidth(0.5)
            sources.append({'sample_id': sample, 'method': method, 'umap_units': len(u), 'window_units': len(w),
                            'program': meta.get('program'), 'window_side': win['side'],
                            'umap_transform': meta['umap'][method]['transform'], 'umap_genes': meta['umap'][method]['genes']})
        # Level1 key under the column (types in the window and UMAP, most frequent first)
        bottom = E_TOP + 4 + 2 * (2 * (E_BOX + 4) + 10) + 2 * E_BOX + 4
        ky = bottom + 16
        for i, (typ, col) in enumerate(list(colors.items())[:8]):
            yy = ky + i * 6.2
            ax.add_patch(Rectangle((cx, yy - 3.6), 4, 4, fc=col, ec='none'))
            ax.text(cx + 6, yy, str(typ)[:22], fontsize=4.6, color=INK2)
        if len(colors) > 8:
            ax.text(cx + 6, ky + 8 * 6.2, f'+{len(colors) - 8} more (grey)', fontsize=4.6, color=INK3)
        program = (meta.get('program') or '').replace('HALLMARK_', '').replace('_', ' ').title()
        ax.text(cx + E_BOX / 2, bottom + 7, program, fontsize=4.8, color=INK3, ha='center')
    for k, (tag, layer, what, colour) in enumerate(rows):
        y = E_TOP + 4 + k * (2 * (E_BOX + 4) + 10)
        ax.text(X_LABEL, y + 9, f'{tag} {layer}', fontsize=6.5, fontweight='bold', color=INK)
        ax.text(X_LABEL, y + 17, what, fontsize=5.6, color=INK2)
        ax.text(X_LABEL, y + 24, colour, fontsize=5.6, color=INK2)
        ax.text(E_LEFT - 3, y + E_BOX / 2, 'Raw', fontsize=5.8, color=INK, ha='right')
        ax.text(E_LEFT - 3, y + E_BOX + 4 + E_BOX / 2, 'REVISE', fontsize=5.8, color=INK, ha='right',
                fontweight='bold')
    ax.text(X_LABEL, height - 12, 'e1: UMAP of a Level1-stratified subsample (the same units for Raw and REVISE where '
            'they share units). e2: subtypes (clusters within a Level1 type) are shades of the type colour.',
            fontsize=4.8, color=INK2)
    ax.text(X_LABEL, height - 5, 'e3: Hallmark program score, rank-scaled within each square (light to dark). '
            'sST: Raw shows spots, REVISE shows reconstructed cells. Square = one window chosen at a Level1 interface.',
            fontsize=4.8, color=INK2)
    if out is not None:
        fig.savefig(out, dpi=300)
    if pdf is not None:
        pdf.savefig(fig, dpi=300)
    plt.close(fig)
    return sources



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables', type=Path, required=True, help='per-dataset export root (iST/ hST/ sST/)')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--panel-e', type=Path, help='folder written by tier1_fig3_panel_e.py (data/)')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    table = load(args.tables)
    norm, summaries = render_bcd(table, args.out / 'Fig3_bcd.pdf')
    norm.to_csv(args.out / 'Fig3_bcd_normalized_by_slice.csv', index=False)
    rows = []
    for modality, (cells, scores, complete, slices, with_any, n_slices) in summaries.items():
        for method in ROWS[modality]:
            row = {'modality': modality, 'method': method, 'slices_with_scores': int(with_any[method])}
            row.update({m: cells.at[method, m] for m in METRICS})
            row.update({f'n_{m}': int(n_slices.at[method, m]) for m in METRICS})
            row.update({f'score_{k}': scores.at[method, k] for k in scores.columns})
            row.update({f'complete_{k}': bool(complete.at[method, k]) for k in scores.columns})
            rows.append(row)
    pd.DataFrame(rows).to_csv(args.out / 'Fig3_bcd_source_data.csv', index=False)
    if args.panel_e:
        sources = render_e(args.panel_e, args.out / 'Fig3_e.pdf')
        pd.DataFrame(sources).to_csv(args.out / 'Fig3_e_source_summary.csv', index=False)
        from matplotlib.backends.backend_pdf import PdfPages
        with PdfPages(args.out / 'Fig3_bcde.pdf') as pdf:       # both pages in one file
            render_bcd(table, None, pdf=pdf)
            render_e(args.panel_e, None, pdf=pdf)
    print(json.dumps({'pdf': str(args.out / 'Fig3_bcd.pdf'), 'rows': len(rows)}))


if __name__ == '__main__':
    main()
