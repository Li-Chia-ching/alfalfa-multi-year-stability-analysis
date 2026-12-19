# -*- coding: utf-8 -*-
"""
06_make_figures.py

Programmatic (matplotlib) redrawing of Figs. 1-7 and Figs. S1-S3 for the
Round-2 revision. Every panel reads a result table produced by scripts 03-05
or a Zenodo data file; no value is typed in by hand.

Style: Arial, TrueType embedding in PDF, 7-8 pt text, 10 pt bold panel letters,
top and right spines removed, outward ticks, 0.6-1.0 pt lines.

Usage
-----
    python 06_make_figures.py --data <zenodo_dir> --results <results_dir> --out <figures_dir>
"""

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text
from matplotlib.transforms import Bbox

MM = 1 / 25.4
SINGLE, ONE_HALF, DOUBLE = 85 * MM, 120 * MM, 174 * MM

COH_2001, COH_2002 = '2001-established', '2002-established'
C_COHORT = {COH_2001: '#1F4E79', COH_2002: '#B84A39'}
C_COHORT_SOFT = {COH_2001: '#3B75AF', COH_2002: '#D46F5E'}
C_VAR = {'V_G': '#1F4E79', 'V_GY': '#E69F00', 'V_plot': '#56B4E9', 'V_e': '#B8B8B8', 'V_replicate': '#009E73'}
# reference / highlighted genotypes: one colour per genotype, identical in every figure
C_GENO = {'Sitel': '#D55E00', 'Xinjiang_Daye': '#0072B2', 'ACA542': '#CC79A7',
          'L33': '#009E73', 'Algonquin': '#E69F00'}
C_GREY = '#CFCFCF'
DISPLAY = {'Xinjiang_Daye': 'Xinjiang Daye/ACA541'}
TRAITS = ['SummerPH', 'FW', 'DW']
TRAIT_LABEL = {'SummerPH': 'Summer plant height (cm)', 'FW': 'Fresh weight (kg 5 m$^{-2}$)', 'DW': 'Dry weight (kg 5 m$^{-2}$)'}
TRAIT_SHORT = {'SummerPH': 'Summer plant height', 'FW': 'Fresh weight', 'DW': 'Dry weight'}
MANIFEST = []


def style():
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial'], 'font.size': 7, 'mathtext.default': 'regular',
        'axes.titlesize': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
        'legend.fontsize': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42,
        'axes.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'lines.linewidth': 0.8, 'patch.linewidth': 0.6, 'legend.frameon': False,
        'xtick.color': '#000000', 'ytick.color': '#000000', 'axes.edgecolor': '#000000',
        'savefig.dpi': 600, 'figure.dpi': 150,
    })


def panel_label(ax, letter, x=-0.13, y=1.02):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', ha='left', va='bottom')


def save(fig, out, name, width_mm):
    fig.canvas.draw()
    for ext, dpi in (('pdf', 'figure'), ('png', 600), ('tiff', 300)):
        kw = {'bbox_inches': None, 'pad_inches': 0}
        if ext == 'tiff':
            kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
        fig.savefig(out / ('%s.%s' % (name, ext)), dpi=dpi, **kw)
    MANIFEST.append({'file': name, 'width_mm': round(fig.get_figwidth() / MM, 1),
                     'height_mm': round(fig.get_figheight() / MM, 1),
                     'pdf_dpi': 'vector', 'png_dpi': 600, 'tiff_dpi': 300})
    plt.close(fig)


def geno_color(g):
    return C_GENO.get(g, C_GREY)


def geno_label(g, short=False):
    return 'ACA541' if (short and g == 'Xinjiang_Daye') else DISPLAY.get(g, g)


def place_labels(ax, pts, texts, colors, fontsize=6, start=8, boxes=None, leader=True):
    """Greedy label placement: every label stays inside the axes, never overlaps
    an earlier label (or any box supplied in `boxes`) and, when `leader` is on,
    is joined to its point by a straight 0.4 pt grey line. Returns the boxes."""
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = list(boxes or [])
    frame = ax.get_window_extent(renderer)
    dirs = [(np.cos(a), np.sin(a)) for a in np.linspace(0, 2 * np.pi, 16, endpoint=False)]
    arrow = dict(arrowstyle='-', lw=0.4, color='#8C8C8C', shrinkA=1, shrinkB=3.5) if leader else None
    for (x, y), txt, col in zip(pts, texts, colors):
        placed = None
        for dist in (start, start + 4, start + 8, start + 13, start + 19, start + 26, start + 34, start + 43, start + 53, start + 64):
            for dx, dy in dirs:
                dx, dy = float(dx), float(dy)
                ha = 'left' if dx > 0.3 else ('right' if dx < -0.3 else 'center')
                va = 'bottom' if dy > 0.3 else ('top' if dy < -0.3 else 'center')
                obj = ax.annotate(txt, xy=(x, y), xycoords='data', xytext=(dx * dist, dy * dist), textcoords='offset points',
                                  ha=ha, va=va, fontsize=fontsize, color=col, arrowprops=arrow, zorder=6)
                # measure the text only: Annotation.get_window_extent would include the leader line,
                # which starts at the anchor point and would always "overlap" the anchor's own obstacle box.
                # update_positions() is what resolves the offset-points position into display coordinates.
                obj.update_positions(renderer)
                bb = Text.get_window_extent(obj).expanded(1.08, 1.2)
                inside = bb.x0 >= frame.x0 and bb.x1 <= frame.x1 and bb.y0 >= frame.y0 and bb.y1 <= frame.y1
                if inside and not any(bb.overlaps(b) for b in boxes):
                    placed = bb
                    break
                obj.remove()
            if placed is not None:
                break
        if placed is None:                      # no collision-free place: drop the label rather than overlap
            continue
        boxes.append(placed)
    return boxes


# ---------------------------------------------------------------------------
def fig1(res, out):
    s = pd.read_csv(res / 'same_stand_age_summary.csv')
    s = s[s['stand_age'].isin([1, 2, 3])]
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 58 * MM))
    fig.subplots_adjust(left=0.075, right=0.99, bottom=0.19, top=0.80, wspace=0.33)
    w = 0.36
    for k, (ax, trait) in enumerate(zip(axes, ['FW', 'DW', 'SummerPH'])):
        for i, coh in enumerate([COH_2001, COH_2002]):
            s_c = s[(s['cohort'] == coh) & (s['trait'] == trait)].sort_values('stand_age')
            x = s_c['stand_age'].to_numpy() + (i - 0.5) * w
            ax.bar(x, s_c['mean'], width=w, color=C_COHORT_SOFT[coh], edgecolor=C_COHORT[coh], linewidth=0.6,
                   yerr=s_c['SE'], capsize=1.6,
                   error_kw=dict(elinewidth=0.6, capthick=0.6, ecolor='#333333'))
        ax.set_xticks([1, 2, 3])
        ax.set_xticklabels(['1', '2', '3'])
        ax.set_xlabel('Stand age (years)')
        ax.set_ylabel(TRAIT_LABEL[trait])
        ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
        panel_label(ax, 'ABC'[k], x=-0.2 if k == 0 else -0.17)
    handles = [Patch(facecolor=C_COHORT_SOFT[c], edgecolor=C_COHORT[c], linewidth=0.6, label=c.replace('-', ' ') + ' cohort') for c in (COH_2001, COH_2002)]
    handles.append(Line2D([], [], color='#333333', lw=0.6, marker='_', markersize=5, label='Error bars: ±1 SE across genotypes'))
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=3, handlelength=1.4, columnspacing=1.6)
    save(fig, out, 'Fig1_same_stand_age', DOUBLE)


def fig2(res, out):
    vc = pd.read_csv(res / 'variance_components_by_cohort.csv')
    h2 = pd.read_csv(res / 'heritability_multi_method.csv')
    comps = ['V_G', 'V_GY', 'V_plot', 'V_e']
    fig = plt.figure(figsize=(DOUBLE, 112 * MM))
    gs = fig.add_gridspec(2, 3, left=0.07, right=0.99, top=0.86, bottom=0.09, hspace=0.62, wspace=0.33)
    w = 0.17
    for k, trait in enumerate(TRAITS):
        ax = fig.add_subplot(gs[0, k])
        for ci, comp in enumerate(comps):
            for i, coh in enumerate([COH_2001, COH_2002]):
                v = vc[(vc['cohort'] == coh) & (vc['trait'] == trait)][comp].iloc[0]
                ax.bar(ci + (i - 0.5) * w, v, width=w, color=C_VAR[comp], edgecolor=C_VAR[comp] if i == 0 else '#4D4D4D',
                       linewidth=0.4, hatch=None if i == 0 else '////')
        ax.set_xticks(range(4))
        ax.set_xticklabels(['V$_G$', 'V$_{GY}$', 'V$_{plot}$', 'V$_e$'])
        ax.set_ylim(0, ax.get_ylim()[1] * 1.08)
        ax.set_ylabel('Variance component (%s)' % ('cm²' if trait == 'SummerPH' else '(kg 5 m$^{-2}$)²'))
        ax.set_title(TRAIT_SHORT[trait], fontsize=8)
        panel_label(ax, 'A' if k == 0 else '', x=-0.24 if k == 0 else -0.2)
    ax = fig.add_axes([0.165, 0.10, 0.825, 0.25])
    methods = [('H2_classic', 'H² classic (V$_G$ / (V$_G$ + V$_{GY}$/y + V$_e$/(yr)))', '#1F4E79', 'o'),
               ('H2_with_Vplot', 'H² with V$_{plot}$ in the denominator', '#56B4E9', 's'),
               ('H2_Cullis', 'H² Cullis (PEV-based)', '#E69F00', '^')]
    ys = []
    for r, (coh, trait) in enumerate([(c, t) for c in (COH_2001, COH_2002) for t in TRAITS]):
        y = len(TRAITS) * 2 - 1 - r
        ys.append(y)
        row = h2[(h2['cohort'] == coh) & (h2['trait'] == trait)].iloc[0]
        for col, _, colour, marker in methods:
            v = row[col]
            if pd.isna(v):
                continue
            ax.plot(v, y, marker=marker, color=colour, markersize=4.2, markeredgewidth=0.5, markeredgecolor='white')
        if coh == COH_2002 and trait == 'FW':
            ax.annotate('V$_G$ at the boundary: all estimates ≈ 0', xy=(0.0, y), xytext=(24, 0), textcoords='offset points',
                        va='center', fontsize=6.5, color='#7F7F7F')
    ax.set_yticks(ys)
    ax.set_yticklabels(['%s  %s' % (c[:4], {'SummerPH': 'Plant height', 'FW': 'Fresh weight', 'DW': 'Dry weight'}[t])
                        for c in (COH_2001, COH_2002) for t in TRAITS])
    for lbl, (coh, _) in zip(ax.get_yticklabels(), [(c, t) for c in (COH_2001, COH_2002) for t in TRAITS]):
        lbl.set_color(C_COHORT[coh])
    ax.set_ylim(-0.7, 6.4)
    ax.set_xlim(-0.02, 1.02)
    ax.set_xlabel('Broad-sense heritability on a genotype-mean basis (H²)')
    panel_label(ax, 'B', x=-0.13, y=1.3)
    handles = [Line2D([], [], color=col, marker=m, linestyle='none', markersize=4.2, label=lab)
               for (_, _, col, m), lab in zip(methods, ['H² classic', 'H² with V$_{plot}$', 'H² Cullis (PEV)'])]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.19), ncol=3, handletextpad=0.3, columnspacing=1.2)
    var_handles = [Patch(facecolor=C_VAR[c], edgecolor=C_VAR[c], linewidth=0.4, label=l)
                   for c, l in zip(comps, ['V$_G$', 'V$_{GY}$', 'V$_{plot}$', 'V$_e$'])]
    coh_handles = [Patch(facecolor='#FFFFFF', edgecolor='#4D4D4D', linewidth=0.4, hatch='////', label='2002-established cohort'),
                   Patch(facecolor='#FFFFFF', edgecolor='#000000', linewidth=0.4, label='2001-established cohort')]
    fig.legend(handles=var_handles + coh_handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=6, handlelength=1.4, columnspacing=1.4)
    save(fig, out, 'Fig2_variance_heritability', DOUBLE)


def fig3(res, out):
    b = pd.read_csv(res / 'BLUP_final_by_cohort.csv')
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 128 * MM))
    fig.subplots_adjust(left=0.085, right=0.99, top=0.93, bottom=0.085, hspace=0.30, wspace=0.26)
    for r, coh in enumerate([COH_2001, COH_2002]):
        for c, trait in enumerate(TRAITS):
            ax = axes[r, c]
            s = b[(b['cohort'] == coh) & (b['trait'] == trait)].sort_values('BLUP').reset_index(drop=True)
            y = np.arange(1, len(s) + 1)
            half = 1.96 * s['SE'].to_numpy()
            boundary = s['SE'].max() < 1e-3
            if not boundary:
                ax.hlines(y, s['BLUP'] - half, s['BLUP'] + half, color='#8C8C8C', linewidth=0.6, zorder=1)
            ax.scatter(s['BLUP'], y, s=11, c=[geno_color(g) for g in s['genotype']], linewidths=0.3, edgecolors='white', zorder=2)
            lo, hi = (s['BLUP'] - half).min(), (s['BLUP'] + half).max()
            pad = max(hi - lo, 0.02 * abs(hi)) * 0.62
            ax.set_xlim(lo - pad, hi + pad)
            ax.set_ylim(-2.5, len(s) + 5.5)
            ax.set_yticks([1, len(s)])
            ax.spines['left'].set_bounds(1, len(s))
            ax.tick_params(axis='y', pad=2)
            if c == 0:
                ax.set_ylabel('%s cohort\nGenotype rank (low to high)' % coh[:4])
            if r == 1:
                ax.set_xlabel('BLUP (%s)' % TRAIT_LABEL[trait].split(' (')[1].rstrip(')'))
            ax.set_title(TRAIT_SHORT[trait], fontsize=8)
            hl = s[s['genotype'].isin(C_GENO)]
            place_labels(ax, list(zip(hl['BLUP'], np.arange(1, len(s) + 1)[hl.index])), [geno_label(g) for g in hl['genotype']], [C_GENO[g] for g in hl['genotype']], fontsize=6, start=6)
            if boundary:
                ax.text(0.5, 0.42, 'V$_G$ ≈ 0;\nuninformative ranking', transform=ax.transAxes, ha='center', va='center', fontsize=6.5, color='#7F7F7F')
            panel_label(ax, 'ABCDEF'[r * 3 + c], x=-0.2 if c == 0 else -0.17, y=1.0)
    handles = [Line2D([], [], color=C_GENO[g], marker='o', linestyle='none', markersize=4, label=geno_label(g)) for g in C_GENO]
    handles.append(Line2D([], [], color='#8C8C8C', lw=0.6, label='95% prediction interval (±1.96 SE)'))
    handles.append(Line2D([], [], color=C_GREY, marker='o', linestyle='none', markersize=4, label='Other genotypes'))
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=7, handletextpad=0.3, columnspacing=1.2)
    save(fig, out, 'Fig3_BLUP_caterpillar', DOUBLE)


# ---------------------------------------------------------------------------
def text_box(obj, renderer):
    """Bounding box of a drawn text object, slightly inflated for clearance."""
    return obj.get_window_extent(renderer).expanded(1.1, 1.25)


def _biplot_frame(fig, gs_row, coords, pct_file, model, xlab, ylab):
    pct = pd.read_csv(pct_file)
    axes, year_pts = [], {}
    for k, trait in enumerate(TRAITS):
        ax = fig.add_subplot(gs_row[k])
        c = coords[coords['trait'] == trait]
        p = pct[(pct['trait'] == trait) & (pct['model'] == model)]
        ax.axhline(0, color='#D9D9D9', lw=0.5, zorder=0)
        ax.axvline(0, color='#D9D9D9', lw=0.5, zorder=0)
        g_pts = c[c['type'] == 'genotype']
        hl = g_pts['label'].isin(C_GENO)
        ax.scatter(g_pts.loc[~hl, 'x'], g_pts.loc[~hl, 'y'], s=11, color=C_GREY, linewidths=0.3, edgecolors='white', zorder=2)
        ax.scatter(g_pts.loc[hl, 'x'], g_pts.loc[hl, 'y'], s=18, color=[C_GENO[g] for g in g_pts.loc[hl, 'label']],
                   linewidths=0.3, edgecolors='white', zorder=3)
        yrs = c[c['type'] == 'year'].sort_values('label')
        year_pts[trait] = []
        for j, (_, yr) in enumerate(yrs.iterrows()):
            filled = j % 2 == 0
            ax.plot(yr['x'], yr['y'], marker='^', markersize=5.5, linestyle='none', color='#333333',
                    markerfacecolor='#333333' if filled else 'white', markeredgewidth=0.7, zorder=3)
            year_pts[trait].append((float(yr['x']), float(yr['y']), str(yr['label'])))
        ax.set_xlabel(xlab % (p['percent_SS'].iloc[0],))
        ax.set_ylabel(ylab % (p['percent_SS'].iloc[1],))
        ax.set_title(TRAIT_SHORT[trait], fontsize=8)
        ax.margins(0.22)
        axes.append(ax)
    return axes, year_pts


def _label_genotypes(ax, trait, stab, coords, year_pts, boxes=()):
    """Year labels first, then genotype labels. All labels share one obstacle
    list, so no label can sit on another label, on a plotted point or on the
    fixed annotation boxes passed in `boxes`."""
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    c = coords[(coords['trait'] == trait) & (coords['type'] == 'genotype')]
    obstacles = list(boxes)
    for x, y in zip(c['x'], c['y']):              # keep labels off the grey dots
        px, py = ax.transData.transform((x, y))
        obstacles.append(Bbox.from_bounds(px - 4.5, py - 4.5, 9, 9))
    obstacles = place_labels(ax, [(x, y) for x, y, _ in year_pts], [t for _, _, t in year_pts],
                             ['#333333'] * len(year_pts), fontsize=6.5, start=4, boxes=obstacles, leader=False)
    s = stab[stab['trait'] == trait].set_index('genotype')
    keep = [g for g in c['label'] if g in C_GENO or bool(s.loc[g, 'top5_by_BLUP'])]
    pts = [(float(c.loc[c['label'] == g, 'x'].iloc[0]), float(c.loc[c['label'] == g, 'y'].iloc[0])) for g in keep]
    cols = [C_GENO.get(g, '#595959') for g in keep]
    place_labels(ax, pts, [geno_label(g, short=True) for g in keep], cols, fontsize=6, start=7, boxes=obstacles)


def _biplot_legend(fig, extra=()):
    handles = [Line2D([], [], color=C_GENO[g], marker='o', linestyle='none', markersize=4, label=geno_label(g, short=True))
               for g in C_GENO]
    handles += [Line2D([], [], color=C_GREY, marker='o', linestyle='none', markersize=4, label='Other genotypes (n = 43)'),
                Line2D([], [], color='#333333', marker='^', linestyle='none', markersize=5, markerfacecolor='#333333',
                       label='Year (filled marker)'),
                Line2D([], [], color='#333333', marker='^', linestyle='none', markersize=5, markerfacecolor='white',
                       label='Year (open marker)')]
    handles += list(extra)
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=len(handles),
               handletextpad=0.25, columnspacing=0.8, handlelength=0.9)


def fig4(res, out):
    coords = pd.read_csv(res / 'biplot_AMMI_coordinates.csv')
    stab = pd.read_csv(res / 'stability_indices_2001_cohort.csv')
    fig = plt.figure(figsize=(DOUBLE, 66 * MM))
    gs = fig.add_gridspec(1, 3, left=0.075, right=0.99, top=0.83, bottom=0.17, wspace=0.34)
    axes, year_pts = _biplot_frame(fig, [gs[0, k] for k in range(3)], coords, res / 'ammi_gge_variance_explained.csv', 'AMMI',
                                   'IPCA 1 (%.1f%%)', 'IPCA 2 (%.1f%%)')
    for k, ax in enumerate(axes):
        _label_genotypes(ax, TRAITS[k], stab, coords, year_pts[TRAITS[k]])
        panel_label(ax, 'ABC'[k], x=-0.22 if k == 0 else -0.18, y=1.0)
    _biplot_legend(fig)
    save(fig, out, 'Fig4_AMMI_biplot', DOUBLE)


def fig5(res, out):
    coords = pd.read_csv(res / 'biplot_GGE_coordinates.csv')
    stab = pd.read_csv(res / 'stability_indices_2001_cohort.csv')
    fig = plt.figure(figsize=(DOUBLE, 66 * MM))
    gs = fig.add_gridspec(1, 3, left=0.075, right=0.99, top=0.83, bottom=0.17, wspace=0.34)
    axes, year_pts = _biplot_frame(fig, [gs[0, k] for k in range(3)], coords, res / 'ammi_gge_variance_explained.csv', 'GGE',
                                   'GGE PC 1 (%.1f%%)', 'GGE PC 2 (%.1f%%)')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for k, (ax, trait) in enumerate(zip(axes, TRAITS)):
        ax.axhline(0, color='#7F7F7F', lw=0.5, ls=(0, (4, 3)), zorder=1)
        a_max = stab.loc[stab['trait'] == trait, 'GGE_PC1'].max()
        ax.plot(a_max, 0, marker='*', markersize=8, markerfacecolor='white', markeredgecolor='#333333', markeredgewidth=0.7, zorder=4)
        t1 = ax.annotate('Ideal genotype', xy=(a_max, 0), xytext=(0, -7), textcoords='offset points', fontsize=6, color='#333333',
                         ha='center', va='top')
        t2 = ax.annotate('Average-environment axis', xy=(0.985, 0.03), xycoords='axes fraction', fontsize=6, color='#7F7F7F',
                         ha='right', va='bottom')
        px, py = ax.transData.transform((a_max, 0))
        boxes = [text_box(t1, renderer), text_box(t2, renderer), Bbox.from_bounds(px - 6, py - 6, 12, 12)]
        _label_genotypes(ax, trait, stab, coords, year_pts[trait], boxes=boxes)
        panel_label(ax, 'ABC'[k], x=-0.22 if k == 0 else -0.18, y=1.0)
    _biplot_legend(fig, extra=[Line2D([], [], color='#333333', marker='*', linestyle='none', markersize=8,
                                      markerfacecolor='white', label='Ideal genotype')])
    save(fig, out, 'Fig5_GGE_biplot', DOUBLE)


def fig6(res, out):
    stab = pd.read_csv(res / 'stability_indices_2001_cohort.csv')
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 118 * MM))
    fig.subplots_adjust(left=0.085, right=0.99, top=0.90, bottom=0.09, hspace=0.42, wspace=0.34)
    for c, trait in enumerate(TRAITS):
        s = stab[stab['trait'] == trait].reset_index(drop=True)
        unit = TRAIT_LABEL[trait].split(' (')[1].rstrip(')')
        for r, (col, xlab) in enumerate([('ASV', 'AMMI stability value (ASV)'), ('GGE_dist_ideal', 'GGE distance to the ideal genotype')]):
            ax = axes[r, c]
            y_mean = s['Mean'].mean()
            x_med = s[col].median()
            ax.add_patch(Rectangle((0, y_mean), x_med, s['Mean'].max() * 1.25 - y_mean, facecolor='#009E73', alpha=0.07, edgecolor='none', zorder=0))
            ax.axhline(y_mean, color='#7F7F7F', lw=0.6, ls=(0, (4, 3)), zorder=1)
            ax.axvline(x_med, color='#7F7F7F', lw=0.6, ls=(0, (4, 3)), zorder=1)
            ax.scatter(s[col], s['Mean'], s=13, color=[geno_color(g) for g in s['genotype']], linewidths=0.3, edgecolors='white', zorder=3)
            ax.text(0.03, 0.97, 'High and stable', transform=ax.transAxes, fontsize=6, color='#009E73', ha='left', va='top')
            ax.set_xlim(0, s[col].max() * 1.28)
            ax.set_ylim(s['Mean'].min() - 0.08 * np.ptp(s['Mean']), s['Mean'].max() + 0.25 * np.ptp(s['Mean']))
            if r == 1:
                ax.set_xlabel(xlab)
            if c == 0:
                ax.set_ylabel('Mean across years\n(%s)' % unit)
            if r == 0:
                ax.set_title(TRAIT_SHORT[trait], fontsize=8)
            keep = s[s['genotype'].isin(C_GENO) | s['top5_by_BLUP']]
            fig.canvas.draw()
            boxes = [text_box(ax.texts[-1], fig.canvas.get_renderer())]
            for x, y in zip(s[col], s['Mean']):     # labels must not cover any plotted point
                px, py = ax.transData.transform((x, y))
                boxes.append(Bbox.from_bounds(px - 4.5, py - 4.5, 9, 9))
            place_labels(ax, list(zip(keep[col], keep['Mean'])), [geno_label(g, short=True) for g in keep['genotype']],
                         [C_GENO.get(g, '#595959') for g in keep['genotype']], fontsize=6, start=6, boxes=boxes)
            panel_label(ax, 'ABCDEF'[r * 3 + c], x=-0.24 if c == 0 else -0.19, y=1.0 if r == 0 else 1.02)
    handles = [Line2D([], [], color=C_GENO[g], marker='o', linestyle='none', markersize=4, label=geno_label(g, short=True))
               for g in C_GENO]
    handles += [Line2D([], [], color=C_GREY, marker='o', linestyle='none', markersize=4, label='Other genotypes (n = 43)'),
                Line2D([], [], color='#7F7F7F', lw=0.6, ls=(0, (4, 3)), label='Mean and median reference lines')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=len(handles), handletextpad=0.3, columnspacing=0.9)
    save(fig, out, 'Fig6_mean_stability', DOUBLE)


def fig7(res, out):
    cor = pd.read_csv(res / 'BLUP_correlation_by_cohort.csv')
    labels = TRAITS
    short = ['Summer\nplant\nheight', 'Fresh\nweight', 'Dry\nweight']   # three lines keep the 3 x 3 cells readable at 120 mm
    fig, axes = plt.subplots(1, 2, figsize=(ONE_HALF, 64 * MM))
    fig.subplots_adjust(left=0.17, right=0.86, bottom=0.2, top=0.84, wspace=0.6)
    for k, (ax, coh) in enumerate(zip(axes, [COH_2001, COH_2002])):
        M = np.eye(len(labels))
        S = np.full((len(labels), len(labels)), '', dtype=object)
        for _, rw in cor[cor['cohort'] == coh].iterrows():
            a, b = labels.index(rw['trait1']), labels.index(rw['trait2'])
            M[a, b] = M[b, a] = rw['r_blup']
            star = '***' if rw['p_blup'] < 0.001 else ('**' if rw['p_blup'] < 0.01 else ('*' if rw['p_blup'] < 0.05 else ''))
            S[a, b] = S[b, a] = star
        n = int(cor.loc[cor['cohort'] == coh, 'n'].iloc[0])
        im = ax.imshow(M, cmap='RdBu_r', vmin=-1, vmax=1)
        for i in range(len(labels)):
            for j in range(len(labels)):
                txt = '1' if i == j else '%.2f%s' % (M[i, j], S[i, j])
                ax.text(j, i, txt, ha='center', va='center', fontsize=7.5, color='white' if M[i, j] > 0.75 else '#000000')
        ax.set_xticks(range(len(labels)))
        ax.set_yticks(range(len(labels)))
        ax.set_xticklabels(short, fontsize=7)
        ax.set_yticklabels(short, fontsize=7)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title('%s cohort (n = %d)' % (coh[:4], n), fontsize=8, pad=6)
        panel_label(ax, 'AB'[k], x=-0.55, y=1.0)
    cax = fig.add_axes([0.885, 0.3, 0.015, 0.42])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label('Pearson r', fontsize=7.5)
    cb.ax.tick_params(labelsize=6.5, width=0.5, length=2)
    cb.outline.set_linewidth(0.4)
    save(fig, out, 'Fig7_BLUP_correlation', ONE_HALF)


# ----------------------------- supplementary -------------------------------
def figS1(res, data, out):
    meta = pd.read_csv(res / 'cutting_metadata_summary.csv')
    raw = pd.read_csv(data / '01_raw_cutting_level_data.csv')
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 56 * MM), gridspec_kw={'width_ratios': [1.15, 1, 1]})
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.2, top=0.80, wspace=0.38)
    ax = axes[0]
    w = 0.38
    for i, coh in enumerate([COH_2001, COH_2002]):
        m = meta[meta['cohort'] == coh].sort_values('calendar_year')
        x = m['calendar_year'].to_numpy() + (i - 0.5) * w
        # the 2002 cohort was established in 2002: one height record, no biomass harvest -> bar of height 0
        v = np.where(m['n_plots_with_FW'].to_numpy() > 0, m['cuttings_per_plot_mode'].to_numpy(), 0)
        ax.bar(x, v, width=w, color=C_COHORT_SOFT[coh], edgecolor=C_COHORT[coh], linewidth=0.6)
        for xi, vi, np_ in zip(x, v, m['n_plots_with_FW']):
            ax.text(xi, vi + 0.12, '%d' % vi, ha='center', va='bottom', fontsize=6.5,
                    color=C_COHORT[coh] if not vi else '#000000')
    ax.set_xticks([2002, 2003, 2004, 2005])
    ax.set_ylim(0, 5.9)
    ax.set_ylabel('Biomass harvests\nper plot and year')
    ax.set_xlabel('Calendar year')
    ax.set_title('Harvests per plot (modal value)', fontsize=7.5)
    ax.text(0.02, 0.98, '2002 cohort, 2002:\nheight recorded, no harvest', transform=ax.transAxes, fontsize=6,
            color=C_COHORT[COH_2002], ha='left', va='top', linespacing=1.15)
    panel_label(ax, 'A', x=-0.19)
    r02 = raw[(raw['calendar_year'] == 2002) & raw['fresh_weight_kg5m2'].notna() & raw['dry_weight_kg5m2'].notna()]
    swap = r02['dry_weight_kg5m2'] > r02['fresh_weight_kg5m2']
    lim = [0, max(r02['fresh_weight_kg5m2'].max(), r02['dry_weight_kg5m2'].max()) * 1.08]
    for k, (ax, corrected) in enumerate(zip(axes[1:], [False, True])):
        fw = r02['fresh_weight_kg5m2'].to_numpy().copy()
        dw = r02['dry_weight_kg5m2'].to_numpy().copy()
        if corrected:
            fw[swap.to_numpy()], dw[swap.to_numpy()] = dw[swap.to_numpy()], fw[swap.to_numpy()]
        ax.plot(lim, lim, color='#7F7F7F', lw=0.6, ls=(0, (4, 3)))
        ok = ~swap.to_numpy() if not corrected else np.ones(len(fw), dtype=bool)
        ax.scatter(fw[ok], dw[ok], s=9, color=C_GREY, edgecolors='white', linewidths=0.3, zorder=2)
        if not corrected:
            ax.scatter(fw[swap.to_numpy()], dw[swap.to_numpy()], s=9, color=C_COHORT[COH_2002], edgecolors='white', linewidths=0.3, zorder=3)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel('Fresh weight (kg 5 m$^{-2}$)')
        if k == 0:
            ax.set_ylabel('Dry weight (kg 5 m$^{-2}$)')
        ax.set_title('After correction' if corrected else 'Before: %d records with DW > FW' % int(swap.sum()), fontsize=7.5)
        panel_label(ax, 'BC'[k], x=-0.24)
    save(fig, out, 'FigS1_data_curation', DOUBLE)


def figS2(res, out):
    b = pd.read_csv(res / 'block_sensitivity_comparison.csv')
    groups = [(c, t) for c in (COH_2001, COH_2002) for t in TRAITS]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM))
    fig.subplots_adjust(left=0.21, right=0.99, bottom=0.2, top=0.82, wspace=0.42)
    w = 0.38
    for ax, col, lab in zip(axes, ['V_G', 'H2_classic'], ['Genotypic variance V$_G$', 'Broad-sense heritability H²']):
        for i, (coh, trait) in enumerate(groups):
            for j, model in enumerate(['primary', 'with_replicate']):
                v = b[(b['cohort'] == coh) & (b['trait'] == trait) & (b['model'] == model)][col].iloc[0]
                ax.bar(i + (j - 0.5) * w, v, width=w, color=C_COHORT[coh] if j else 'white', edgecolor=C_COHORT[coh], linewidth=0.7)
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(['%s\n%s' % (c[:4], {'SummerPH': 'PH', 'FW': 'FW', 'DW': 'DW'}[t]) for c, t in groups], fontsize=7)
        for lbl, (coh, _) in zip(ax.get_xticklabels(), groups):
            lbl.set_color(C_COHORT[coh])
        ax.axvline(2.5, color='#BFBFBF', lw=0.6)
        ax.set_ylabel(lab)
        panel_label(ax, 'AB'[list(axes).index(ax)], x=-0.13 if col == 'V_G' else -0.1)
    handles = [Patch(facecolor='#FFFFFF', edgecolor='#4D4D4D', linewidth=0.7, label='Primary model (no block term)'),
               Patch(facecolor='#BFBFBF', edgecolor='#4D4D4D', linewidth=0.7, label='With replicate (block) term')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.6, 1.0), ncol=2, handlelength=1.4)
    save(fig, out, 'FigS2_block_sensitivity', DOUBLE)


def figS3(res, out):
    h = pd.read_csv(res / 'heritability_multi_method.csv')
    cor = pd.read_csv(res / 'BLUP_correlation_by_cohort.csv')
    groups = [(c, t) for c in (COH_2001, COH_2002) for t in TRAITS]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 60 * MM), gridspec_kw={'width_ratios': [1, 1.25]})
    fig.subplots_adjust(left=0.2, right=0.99, bottom=0.24, top=0.80, wspace=0.5)
    ax = axes[0]
    methods = [('H2_classic', '#1F4E79', 'o', 'H² classic'), ('H2_with_Vplot', '#56B4E9', 's', 'H² with V$_{plot}$'),
               ('H2_Cullis', '#E69F00', '^', 'H² Cullis (PEV)'), ('H2_AR1', '#009E73', 'D', 'H² AR(1) residual')]
    ys = [len(groups) - 1 - i for i in range(len(groups))]
    for y, (coh, trait) in zip(ys, groups):
        row = h[(h['cohort'] == coh) & (h['trait'] == trait)].iloc[0]
        for col, colour, marker, _ in methods:
            if not pd.isna(row[col]):
                ax.plot(row[col], y, marker=marker, color=colour, markersize=3.8, markeredgewidth=0.5, markeredgecolor='white')
    ax.set_yticks(ys)
    ax.set_yticklabels(['%s · %s' % (c[:4], {'SummerPH': 'PH', 'FW': 'FW', 'DW': 'DW'}[t]) for c, t in groups], fontsize=7)
    for lbl, (coh, _) in zip(ax.get_yticklabels(), groups):
        lbl.set_color(C_COHORT[coh])
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.7, len(groups) - 0.3)
    ax.axhline(2.5, color='#BFBFBF', lw=0.6)
    ax.set_xlabel('Broad-sense heritability (genotype-mean basis)')
    # both legends sit in two rows above the panels; panel letters stay below them
    ax.legend(handles=[Line2D([], [], color=c, marker=m, linestyle='none', markersize=3.8, label=l) for _, c, m, l in methods],
              loc='upper left', bbox_to_anchor=(-0.42, 1.09), ncol=4, handletextpad=0.2, columnspacing=0.8, handlelength=0.8)
    panel_label(ax, 'A', x=-0.56, y=1.02)
    ax = axes[1]
    pairs = [('SummerPH', 'FW'), ('SummerPH', 'DW'), ('FW', 'DW')]
    xs = np.arange(len(pairs))
    z = 1.96
    for j, (coh, colour, off) in enumerate([(COH_2001, C_COHORT[COH_2001], -0.17), (COH_2002, C_COHORT[COH_2002], 0.17)]):
        for k, (t1, t2) in enumerate(pairs):
            row = cor[(cor['cohort'] == coh) & (cor['trait1'] == t1) & (cor['trait2'] == t2)].iloc[0]
            for m, (col, lo, hi, mk) in enumerate([('r_blup', 'r_blup_CI_low', 'r_blup_CI_high', 'o'), ('r_entry_mean', 'r_entry_mean_CI_low', 'r_entry_mean_CI_high', 's')]):
                xx = k + off + (m - 0.5) * 0.17
                ax.plot([row[lo], row[hi]], [xx, xx], color=colour, lw=0.7, alpha=0.5 if m else 1.0)
                ax.plot(row[col], xx, marker=mk, color=colour, markersize=4, markerfacecolor='white' if m else colour, markeredgewidth=0.7)
    ax.set_yticks(xs)
    ax.set_yticklabels(['%s × %s' % ({'SummerPH': 'Plant height', 'FW': 'Fresh weight', 'DW': 'Dry weight'}[a], {'SummerPH': 'plant height', 'FW': 'fresh weight', 'DW': 'dry weight'}[b]) for a, b in pairs], fontsize=7)
    ax.set_xlim(0, 1.02)
    ax.set_ylim(-0.6, len(pairs) - 0.4)
    ax.set_xlabel('Pearson correlation (95% confidence interval)')
    ax.legend(handles=[Line2D([], [], color='#4D4D4D', marker='o', linestyle='none', markersize=4, label='BLUP'),
                       Line2D([], [], color='#4D4D4D', marker='s', markerfacecolor='white', linestyle='none', markersize=4, label='Entry mean'),
                       Patch(facecolor=C_COHORT[COH_2001], label='2001 cohort'), Patch(facecolor=C_COHORT[COH_2002], label='2002 cohort')],
              loc='upper right', bbox_to_anchor=(1.0, 1.09), ncol=4, handletextpad=0.2, columnspacing=0.8, handlelength=0.8)
    panel_label(ax, 'B', x=-0.5, y=1.02)
    save(fig, out, 'FigS3_heritability_and_correlation', DOUBLE)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--data', required=True, help='Zenodo archive directory.')
    ap.add_argument('--results', required=True, help='Results directory.')
    ap.add_argument('--out', required=True, help='Figure output directory.')
    args = ap.parse_args()
    res, data, out = Path(args.results), Path(args.data), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    style()
    for fn in (fig1, fig2, fig3, fig4, fig5, fig6, fig7):
        fn(res, out)
        print('done', fn.__name__)
    figS1(res, data, out)
    figS2(res, out)
    figS3(res, out)
    pd.DataFrame(MANIFEST).to_csv(out / 'figure_manifest.csv', index=False)
    print('\n'.join('%(file)s  %(width_mm)s x %(height_mm)s mm' % m for m in MANIFEST))
    return 0


if __name__ == '__main__':
    sys.exit(main())
