"""Render English LongiPersist figures from stored scientific source tables."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from longipersist_runtime import DATA_DIR
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools'))
from public_support import output_directory, need
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--figure', choices=['1','2','3','4','S1','S2','S3'],required=True)
parser.add_argument('--output', type=Path, required=True)
args=parser.parse_args()
ROOT=output_directory(args.output)
need(not any(ROOT.iterdir()), 'Choose an empty output directory.')
INPUTS=DATA_DIR/'figures/source_data'
LANG='EN'; FAMILY=args.figure
from pathlib import Path
import os, sys, io, csv, json, zipfile, hashlib, ast, re, gc, types, shutil, time, resource
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
from matplotlib.colors import to_rgb, LinearSegmentedColormap
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator, FuncFormatter, LogLocator, NullFormatter
from matplotlib.text import Text
from PIL import Image
WIDTH_MM = 183
INK = '#25313E'
MUTED = '#65717D'
GRID = '#E6EBEF'
BLUE = '#3C5488'
CORAL = '#C85A68'
COORD = {'Z1': '#DB9C36', 'Z2': '#00A087', 'Z3': '#676AAF'}
CHAIN = {1: '#DDDFE3', 2: '#B9BFC8', 3: '#8E99A8', 4: '#5A687A'}
PATIENTS = ['P04', 'P05', 'P15', 'P16', 'P34']
QC = {'family': FAMILY, 'language': LANG, 'source_values': 'Stored values only', 'new_scientific_analysis': False, 'panels': [], 'geometry_assertions': []}
matplotlib.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Arial'], 'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7.2, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'mathtext.fontset': 'dejavusans', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.55, 'legend.frameon': False, 'savefig.facecolor': 'white', 'figure.facecolor': 'white', 'axes.facecolor': 'white', 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK})

def mix(c, a=0.8):
    return matplotlib.colors.to_hex(np.array(to_rgb(c)) * (1 - a) + a)

def foreground(c):
    rgb = np.array(to_rgb(c))
    lin = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    lum = float(lin @ [0.2126, 0.7152, 0.0722])
    return '#111111' if (lum + 0.05) / (0.005605 + 0.05) >= 1.05 / (lum + 0.05) else '#FFFFFF'

def rawtable(n):
    return list(csv.DictReader(io.StringIO((INPUTS/n).read_bytes().decode('utf-8-sig'))))

def table(n):
    out = []
    for r in rawtable(n):
        row = {}
        for k, v in r.items():
            try:
                row[k] = float(v)
            except (ValueError, TypeError):
                row[k] = v
        out.append(row)
    return out
P = {r['patient']: r for r in table('patient_summary16.csv')}
COMP = table('outer_components16.csv')
SEL = {int(r['outer']): r for r in table('outer_selection16.csv')}
SENS = table('outer_sensitivity16.csv')
assert len(COMP) == 240 and len(SENS) == 210 and (len(SEL) == 16)
QC['sensitivity_scope'] = {'source_rows': 210, 'display_rows': 165, 'selection': '80 individual + 80 leave-one-state + 5 full summaries, same scope as existing figures', 'other_summaries_preserved_in_input': 45}
BASE = {}
DOM = {}
for p in PATIENTS:
    per = [r for r in COMP if r['patient'] == p]
    b = {r['coordinate'] for r in per if r['baseline_limiting'] == 1}
    assert len(b) == 1
    BASE[p] = b.pop()
    for k in range(1, 17):
        rr = [r for r in per if r['outer'] == k]
        assert len(rr) == 3
        assert abs(sum((r['post_limiting_fraction'] for r in rr)) - 1) < 1e-12
        DOM[p, k] = max(rr, key=lambda r: r['post_limiting_fraction'])['coordinate']

def newfig(h):
    return plt.figure(figsize=(WIDTH_MM / 25.4, h / 25.4), facecolor='white')

def overlay(f):
    h = f.get_figheight() * 25.4
    a = f.add_axes([0, 0, 1, 1])
    a.set_xlim(0, WIDTH_MM)
    a.set_ylim(h, 0)
    a.axis('off')
    return a

def axes(f, x, y, w, h):
    H = f.get_figheight() * 25.4
    return f.add_axes([x / WIDTH_MM, (H - y - h) / H, w / WIDTH_MM, h / H])

def text(a, x, y, s, fs=7, bold=False, color=INK, **kw):
    return a.text(x, y, s, fontsize=fs, fontweight='bold' if bold else 'normal', color=color, va=kw.pop('va', 'center'), **kw)

def style_font(f):
    for t in f.findobj(match=Text):
        s = t.get_text()
        fs = max(t.get_fontsize(), 5.8)
        if '$' in t.get_text():
            fs = max(fs, 8.4)
        t.set_fontfamily(['DejaVu Sans', 'Arial'])
        t.set_fontsize(fs)
    f.canvas.draw()

def fmt(v):
    return format(v, '.3g').replace('-', '−')

def prop(v):
    s = f'{v:.3f}'
    assert (s == '1.000') == (v == 1), ('ROUND_TO_ONE', v)
    return s

def fig1():
    from figure1 import build
    f, texts, width_limits = build(INPUTS)
    ns = {'texts': texts, 'width_limits': width_limits}
    for t in ns['texts']:
        if t.get_text() == 'ΔM median and 95% equal-tailed interval':
            t.set_position((31, 108.5))
            t.set_fontsize(5.9)
        if t.get_text() == 'Proportion ΔM > 0':
            t.set_position((91, 108.5))
            t.set_fontsize(6.1)
        if t.get_text() == 'Limiting coordinates and state sensitivity':
            t.set_position((128, 108.5))
            t.set_fontsize(5.8)
        if t.get_text() == 'All 16 patients inform the baseline reference':
            t.set_position((178, 124.4))
            t.set_fontsize(5.8)
    style_font(f)
    renderer = f.canvas.get_renderer()
    px = f.dpi / 25.4
    for t, w in ns['width_limits']:
        if True and t.get_window_extent(renderer).width / px > w:
            t.set_fontsize(max(5.8, t.get_fontsize() * w / (t.get_window_extent(renderer).width / px)))
    style_font(f)
    overflow = [{'text': t.get_text(), 'mm': t.get_window_extent(f.canvas.get_renderer()).width / px, 'limit': w} for t, w in ns['width_limits'] if t.get_window_extent(f.canvas.get_renderer()).width / px > w + 0.5]
    QC['figure1_text_width'] = overflow
    QC['patient_counts'] = [5, 5, 6]
    QC['baseline_unit_counts'] = [5, 5, 9]
    QC['schematic_only'] = ['Cell icons', 'Coordinate bar heights', 'State tiles']
    return [f]

def fig2():
    f = newfig(168)
    o = overlay(f)
    order = sorted(PATIENTS, key=lambda p: P[p]['median'], reverse=True)
    text(o, 3, 6, 'a', 10, True)
    text(o, 10, 6, 'Patient-level score changes', 8.7, True)
    text(o, 180, 6, '5 fitted pairs · 16 baseline states', 6.5, ha='right', color=MUTED)
    a = axes(f, 21, 20, 90, 43)
    a.set_xlim(-0.14, 1.04)
    a.set_ylim(4.6, -0.6)
    for i, p in enumerate(order):
        q = P[p]
        c = CORAL if p == 'P16' else BLUE
        a.plot([q['q025'], q['q975']], [i, i], color=c, lw=1.2, zorder=3)
        a.plot([q['median']], [i], marker='o', ms=5, mec='white', mew=0.6, color=c, zorder=4)
        for endpoint in ['q025', 'q975']:
            a.plot([q[endpoint]] * 2, [i - 0.11, i + 0.11], color=c, lw=0.8)
        yy = 20 + 43 * (i + 0.6) / 5.2
        text(o, 121, yy, fmt(q['median']), 6.8, ha='center', bold=p == 'P16')
        text(o, 138, yy, prop(q['fraction_gt_zero']), 6.7, ha='center', bold=p == 'P16', color=c)
        o.add_patch(Rectangle((149, yy - 2), 9, 4, fc=COORD[BASE[p]], ec='none'))
        text(o, 153.5, yy, BASE[p], 6.2, ha='center', color=foreground(COORD[BASE[p]]), bold=True)
        for k in range(1, 17):
            o.add_patch(Rectangle((161 + (k - 1) * 1.2, yy - 2), 1.2, 4, fc=COORD[DOM[p, k]], ec='white', lw=0.1))
        QC['geometry_assertions'].append({'figure': '2a', 'patient': p, 'median': q['median'], 'q025': q['q025'], 'q975': q['q975'], 'proportion': q['fraction_gt_zero']})
    a.axvline(0, color='#9AA6B2', lw=0.7, ls=(0, (3, 2)))
    a.grid(axis='x', color=GRID, lw=0.5)
    a.set_yticks(range(5), order)
    a.tick_params(axis='y', length=0, pad=6)
    a.set_xticks([0, 0.25, 0.5, 0.75, 1])
    a.set_xlabel('ΔM')
    a.spines['left'].set_visible(False)
    for x, s in [(121, 'Median'), (138, 'ΔM > 0'), (153.5, 'Before'), (170.5, 'After')]:
        text(o, x, 14, s, 6.2, ha='center', bold=True)
    text(o, 180, 68, 'After: dominant limiting coordinate in states 1–16', 5.9, ha='right', color=MUTED)
    text(o, 21, 74, 'Dots: medians; lines: stored 95% equal-tailed intervals', 6.1, color=MUTED)
    for i, z in enumerate(['Z1', 'Z2', 'Z3']):
        x = 21 + i * 49
        o.add_patch(Rectangle((x, 78), 2.4, 2.4, fc=COORD[z], ec='none'))
        text(o, x + 3.8, 79.2, {'Z1': 'Z1 ligand logit', 'Z2': 'Z2 receptor logit', 'Z3': 'Z3 TNF-response footprint'}[z], 6.2)
    text(o, 21, 85, '262,144 retained draws per patient; equal weights across 16 states', 6, color=MUTED)
    text(o, 3, 95, 'b', 10, True)
    text(o, 10, 95, 'Agreement with direct counts', 7.8, True)
    b = axes(f, 19, 104, 50, 43)
    lim = (-0.14, 1.04)
    b.plot(lim, lim, color='#AAB3BF', lw=0.65, ls=(0, (3, 2)))
    offsets = {'P04': (6, -9, 'left'), 'P05': (5, 4, 'left'), 'P15': (-5, 6, 'right'), 'P16': (6, 8, 'left'), 'P34': (5, -7, 'left')}
    for p in PATIENTS:
        q = P[p]
        c = CORAL if p == 'P16' else BLUE
        b.plot([q['direct_count_delta']] * 2, [q['q025'], q['q975']], lw=0.8, color=c)
        b.plot(q['direct_count_delta'], q['median'], 'o', ms=4.5, mec='white', mew=0.4, color=c)
        dx, dy, ha = offsets[p]
        b.annotate(p, (q['direct_count_delta'], q['median']), xytext=(dx, dy), textcoords='offset points', fontsize=6.1, ha=ha)
    b.set_xlim(lim)
    b.set_ylim(lim)
    b.set_xticks([0, 0.5, 1])
    b.set_yticks([0, 0.5, 1])
    b.set_aspect('equal', adjustable='box')
    b.set_xlabel('Direct-count ΔM')
    b.set_ylabel('Model median ΔM')
    comp = table('comparison_checks.csv')[0]
    b.text(0.02, 0.98, f"n = 5\nr = {comp['pearson_r']:.3f}\nρ = {comp['spearman_rho']:.2f}", transform=b.transAxes, va='top', fontsize=6.2)
    text(o, 88, 95, 'c', 10, True)
    text(o, 95, 95, 'MultiNicheNet expression', 7.8, True)
    c = axes(f, 111, 104, 63, 43)
    mnn = table('mnn_component_comparison.csv')
    pre = next((r for r in mnn if r['group'] == 'Pre'))
    post = next((r for r in mnn if r['group'] == 'Post'))
    for j, (gene, kind, z) in enumerate([('TNF', 'ligand', 'Z1'), ('TNFRSF1A', 'receptor', 'Z2')]):
        vals = [pre['pb_' + kind + '_group'], post['pb_' + kind + '_group']]
        for off, value, col in [(-0.18, vals[0], mix(COORD[z], 0.68)), (0.18, vals[1], COORD[z])]:
            c.bar(j + off, value, width=0.3, color=col, edgecolor='none')
            c.text(j + off, value - 0.25, f'{value:.2f}', fontsize=6.1, ha='center', va='top')
        s = f"log₂FC {post['lfc_' + kind]:g}\n" + 'P' + f" = {post['p_val_' + kind]:g}\n" + 'adj. P' + f" = {post['p_adj_' + kind]:g}"
        c.text(j, max(vals) + 0.35, s, ha='center', va='bottom', fontsize=6.1, linespacing=1.25)
    c.set_xlim(-0.65, 1.65)
    c.set_ylim(0, 9.6)
    c.set_xticks([0, 1], ['TNF', 'TNFRSF1A'])
    c.set_yticks([0, 2, 4, 6, 8])
    c.set_ylabel('Mean pseudobulk expression\nlog₂(CPM + 1)', fontsize=6.4)
    for t in c.get_xticklabels():
        t.set_fontstyle('italic')
    c.grid(axis='y', color=GRID, lw=0.5)
    c.set_axisbelow(True)
    text(o, 128.8, 154, 'Macrophage', 6, ha='center', color=MUTED)
    text(o, 156.2, 154, 'Cancer cell', 6, ha='center', color=MUTED)
    text(o, 111, 160, 'Light: before; dark: after', 6.2, color=MUTED)
    text(o, 111, 164, 'QLF test; BH within cell type and contrast', 5.8, color=MUTED)
    text(o, 18, 158, 'Same five patients; descriptive comparison', 6.1, color=MUTED)
    QC['main_panels'] = 3
    QC['patient_order'] = order
    return [f]

def fig3():
    f = newfig(165)
    o = overlay(f)
    text(o, 3, 6, 'a', 10, True)
    text(o, 10, 6, 'Coordinate changes across baseline states', 8.7, True)
    a = axes(f, 19, 22, 158, 49)
    cpos = {p: i * 20 for i, p in enumerate(PATIENTS)}
    for i, p in enumerate(PATIENTS):
        left = cpos[p]
        if i % 2 == 0:
            a.axvspan(left - 0.8, left + 15.8, color='#F4F6F9', zorder=0)
        for z, marker in zip(['Z1', 'Z2', 'Z3'], ['o', 's', '^']):
            rr = sorted([r for r in COMP if r['patient'] == p and r['coordinate'] == z], key=lambda r: r['outer'])
            assert len(rr) == 16
            a.scatter([left + r['outer'] - 1 for r in rr], [r['median'] for r in rr], s=7, marker=marker, color=COORD[z], edgecolor='white', linewidth=0.15, zorder=3)
        a.text(left + 7.5, 1.38, p, ha='center', va='bottom', fontsize=7.3, fontweight='bold')
    a.axhline(0, color='#9AA5B2', lw=0.85, ls=(0, (3, 2)))
    a.set_xlim(-1.5, 96.5)
    a.set_ylim(-0.38, 1.38)
    a.set_xticks([cpos[p] + k for p in PATIENTS for k in [0, 7, 15]], ['1', '8', '16'] * 5)
    a.set_ylabel('Standardized coordinate change\nafter − before')
    a.tick_params(axis='x', length=2)
    a.spines['bottom'].set_color('#B7C0CB')
    text(o, 19, 80, 'Baseline state 1–16 within each patient; dots are stored medians', 6.2, color=MUTED)
    for i, z in enumerate(['Z1', 'Z2', 'Z3']):
        x = 19 + i * 52
        o.add_patch(Rectangle((x, 85), 2.4, 2.4, fc=COORD[z], ec='none'))
        text(o, x + 3.8, 86.2, {'Z1': 'Z1 ligand logit', 'Z2': 'Z2 receptor logit', 'Z3': 'Z3 TNF-response footprint'}[z], 6.5)
    text(o, 3, 95, 'b', 10, True)
    text(o, 10, 95, 'Limiting-coordinate composition after treatment', 8.7, True)
    b = axes(f, 19, 104, 158, 35)
    for i, p in enumerate(PATIENTS):
        for k in range(1, 17):
            xx = cpos[p] + k - 1
            bottom = 0
            for z in ['Z1', 'Z2', 'Z3']:
                r = next((r for r in COMP if r['patient'] == p and r['outer'] == k and (r['coordinate'] == z)))
                value = r['post_limiting_fraction'] * 100
                b.bar(xx, value, bottom=bottom, width=0.82, color=COORD[z], edgecolor='none')
                bottom += value
            assert abs(bottom - 100) < 1e-10
    b.set_xlim(-1.5, 96.5)
    b.set_ylim(0, 101)
    b.set_yticks([0, 50, 100])
    b.set_xticks([cpos[p] + 7.5 for p in PATIENTS], PATIENTS)
    b.tick_params(axis='x', length=0)
    b.set_ylabel('Draws with coordinate\nas minimum (%)')
    strip = axes(f, 19, 146, 158, 7.5)
    strip.axis('off')
    strip.set_xlim(-1.5, 96.5)
    strip.set_ylim(0, 2.3)
    for p in PATIENTS:
        for k in range(1, 17):
            strip.add_patch(Rectangle((cpos[p] + k - 1 - 0.41, 1.3), 0.82, 0.9, fc=CHAIN[int(SEL[k]['source_chain'])], ec='#7C8999', lw=0.15))
        strip.add_patch(Rectangle((cpos[p] - 0.41, 0), 15.82, 0.9, fc=COORD[BASE[p]], ec='none'))
        strip.text(cpos[p] + 7.5, 0.45, BASE[p], ha='center', va='center', fontsize=6.2, color=foreground(COORD[BASE[p]]), weight='bold')
    text(o, 17, 147.9, 'Chain', 5.8, ha='right')
    text(o, 17, 152, 'Before', 5.8, ha='right')
    text(o, 19, 158, '80 state–patient groups retained; each column sums to 100%', 6.2, color=MUTED)
    for k in range(1, 5):
        x = 123 + (k - 1) * 13
        o.add_patch(Rectangle((x, 156.8), 2.5, 2.3, fc=CHAIN[k], ec='#7C8999', lw=0.3))
        text(o, x + 3.5, 158, str(k), 6)
    QC['coordinate_medians'] = 240
    QC['composition_groups'] = 80
    QC['source_proportions'] = 240
    QC['main_panels'] = 2
    QC['component_source_values'] = COMP
    return [f]

def sensitivity(patient, letters):
    full = next((q for q in SENS if q['patient'] == patient and q['scope'] == 'all_16'))
    single = {int(q['outer_ids']): q for q in SENS if q['patient'] == patient and q['scope'] == 'individual_outer'}
    leave = {int(q['scope'].replace('leave_out_', '')): q for q in SENS if q['patient'] == patient and q['scope'].startswith('leave_out_')}
    assert len(single) == len(leave) == 16
    accent = CORAL if patient == 'P16' else BLUE
    cmap = LinearSegmentedColormap.from_list('prob', [mix(accent, 0.95), accent])
    f = newfig(122)
    o = overlay(f)
    text(o, 91.5, 5, 'Patient ' + patient, 9, True, ha='center')

    def y(k):
        return -(k - 1 + (int(SEL[k]['source_chain']) - 1) * 0.5)
    yf = y(16) - 1.8
    top = 0.7
    bottom = yf - 0.9
    values = list(single.values()) + list(leave.values()) + [full]
    lo = min([q['q025'] for q in values] + [0])
    hi = max([q['q975'] for q in values] + [0])
    margin = (hi - lo) * 0.035
    for side, (items, x) in enumerate([(single, 20), (leave, 113)]):
        text(o, x - 18, 11, letters[side], 10, True)
        text(o, x + 28.5, 11, 'Individual baseline state' if side == 0 else 'One baseline state omitted', 7.1, True, ha='center')
        a = axes(f, x, 21, 57, 74)
        rows = [(k, y(k), items[k]) for k in range(1, 17)] + [(0, yf, full)]
        for k, yy, q in rows:
            assert q['q025'] <= q['q25'] <= q['median'] <= q['q75'] <= q['q975']
            h = 0.62 if k else 0.8
            outer = Rectangle((q['q025'], yy - h / 2), q['q975'] - q['q025'], h, fc=mix(accent, 0.93 if k else 0.72), ec=mix(accent, 0.25), lw=0.45, zorder=3)
            a.add_patch(outer)
            inner = Rectangle((q['q25'], yy - h / 2), q['q75'] - q['q25'], h, fc=mix(accent, 0.6 if k else 0.22), ec='none', zorder=4)
            a.add_patch(inner)
            line = a.plot([q['median']] * 2, [yy - h / 2 - 0.08, yy + h / 2 + 0.08], color=INK, lw=0.9, zorder=5)[0]
            assert outer.get_x() == q['q025'] and inner.get_x() == q['q25'] and (line.get_xdata()[0] == q['median'])
        a.axvline(0, color='#9DA8B5', lw=0.6, ls=(0, (3, 2)))
        a.axvline(full['median'], color=accent, lw=0.65, ls=(0, (1.2, 1.2)))
        a.set_xlim(lo - margin, hi + margin)
        a.set_ylim(bottom, top)
        a.set_yticks([y(k) for k in range(1, 17)] + [yf], [str(k) for k in range(1, 17)] + ['All 16'])
        a.tick_params(axis='y', length=0, pad=8.5)
        a.get_yticklabels()[-1].set_fontweight('bold')
        a.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
        a.xaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt(v)))
        a.set_xlabel('ΔM for ' + patient)
        rh = 74 / (top - bottom) * 0.86

        def ymm(yy):
            return 21 + 74 * (top - yy) / (top - bottom)
        for k in range(1, 17):
            o.add_patch(Rectangle((x - 2.2, ymm(y(k)) - rh / 2), 1.7, rh, fc=CHAIN[int(SEL[k]['source_chain'])], ec='#7A8797', lw=0.3))
        for k, yy, q in rows:
            val = q['fraction_gt_zero']
            col = cmap(val)
            o.add_patch(Rectangle((x + 59, ymm(yy) - rh / 2), 8.4, rh, fc=col, ec='none'))
            text(o, x + 63.2, ymm(yy), prop(val), 6.4, bold=not k, ha='center', color=foreground(col))
        text(o, x + 63.2, 18, 'Proportion\nΔM > 0', 6.1, ha='center', va='bottom')
    text(o, 20, 111, 'Baseline chain', 6.4)
    for k in range(1, 5):
        x = 45 + (k - 1) * 12
        o.add_patch(Rectangle((x, 109.8), 2.4, 2.4, fc=CHAIN[k], ec='#7A8797', lw=0.3))
        text(o, x + 3.4, 111, str(k), 6.4)
    x = 101
    o.add_patch(Rectangle((x, 109.8), 9, 2.4, fc=mix(accent, 0.93), ec=mix(accent, 0.25), lw=0.45))
    o.add_patch(Rectangle((x + 2.6, 109.8), 3.8, 2.4, fc=mix(accent, 0.6), ec='none'))
    o.plot([x + 4.5] * 2, [109.5, 112.5], color=INK, lw=0.9)
    text(o, 112, 111, '95% interval, 50% interval, median', 6.3)
    text(o, 91.5, 117, 'Emphasized final row: equal-weight 16-state mixture (262,144 draws)', 6.2, ha='center', color=MUTED)
    QC['geometry_assertions'].extend([{k: q[k] for k in ['scope', 'outer_ids', 'patient', 'q025', 'q25', 'median', 'q75', 'q975', 'fraction_gt_zero']} for q in values])
    return f

def geom(f):
    records = []
    for a in f.axes:
        records.append({'lines': [(np.asarray(l.get_xdata()).tolist(), np.asarray(l.get_ydata()).tolist()) for l in a.lines], 'collections': [np.asarray(c.get_offsets()).tolist() for c in a.collections], 'rectangles': [(p.get_x(), p.get_y(), p.get_width(), p.get_height()) for p in a.patches if isinstance(p, Rectangle)], 'xscale': a.get_xscale(), 'yscale': a.get_yscale()})
    return hashlib.sha256(json.dumps(records, sort_keys=True, allow_nan=True).encode()).hexdigest()

def supp():
    import panels
    panels.read = rawtable
    ns = vars(panels)
    if FAMILY == 'S2':
        pages = [ns['s1']()]
    else:
        pages = [ns['ppc_group_page']('baseline'), ns['ppc_group_page']('post'), ns['ppc_other_page']('baseline'), ns['ppc_other_page']('post')]
    from labels import transform_text
    trans = transform_text
    colors = {'#303945': BLUE, '#AAC0CE': '#4DBBD5', '#3579A8': '#00A087', '#C86716': '#676AAF' if FAMILY == 'S3' else '#E64B35', '#9B4A13': '#7A4850', '#A22E36': '#C74F60', '#9099A0': '#A7B0BA'}
    rgbmap = {tuple(np.round(to_rgb(k), 7)): to_rgb(v) for k, v in colors.items()}

    def recol(c):
        try:
            return colors.get(matplotlib.colors.to_hex(c).upper(), colors.get(matplotlib.colors.to_hex(c), c))
        except (ValueError, TypeError):
            return c
    for index, f in enumerate(pages):
        before = geom(f)
        for a in f.axes:
            for l in a.lines:
                l.set_color(recol(l.get_color()))
            for collection in a.collections:
                for get, setter in [('get_facecolors', 'set_facecolors'), ('get_edgecolors', 'set_edgecolors')]:
                    arr = getattr(collection, get)().copy()
                    for row in arr:
                        key = tuple(np.round(row[:3], 7))
                        if key in rgbmap:
                            row[:3] = rgbmap[key]
                    getattr(collection, setter)(arr)
        from matplotlib.lines import Line2D
        from matplotlib.collections import Collection
        for line in f.findobj(match=Line2D):
            line.set_color(recol(line.get_color()))
            line.set_markerfacecolor(recol(line.get_markerfacecolor()))
            line.set_markeredgecolor(recol(line.get_markeredgecolor()))
        for collection in f.findobj(match=Collection):
            for get, setter in [('get_facecolors', 'set_facecolors'), ('get_edgecolors', 'set_edgecolors')]:
                arr = getattr(collection, get)().copy()
                for row in arr:
                    key = tuple(np.round(row[:3], 7))
                    if key in rgbmap:
                        row[:3] = rgbmap[key]
                getattr(collection, setter)(arr)
        for t in f.findobj(match=Text):
            t.set_color(recol(t.get_color()))
        trans(f)
        for t in f.findobj(match=Text):
            s = t.get_text()
            if FAMILY == 'S2':
                s = s.replace('Proportion of draws with ΔM > 0', 'Proportion of draws with target > 0')
            s = s.replace('Indigo: fresh residual.', 'Violet: fresh residual.').replace('Blue: conditional replication. Orange: fresh residual.', 'Teal: conditional replication. Violet: fresh residual.')
            s = s
            t.set_text(s)
        after = geom(f)
        assert before == after, ('GEOMETRY_CHANGED', FAMILY, index)
        QC['geometry_assertions'].append({'page': index + 1, 'all_artist_coordinates_unchanged': True, 'geometry_sha256': after})
    QC['diagnostic_records'] = len(rawtable('diagnostic_targets.csv'))
    QC['ppc_stored_intervals'] = len(rawtable('ppc_stored_intervals.csv'))
    return pages

def write(name, data):
    (ROOT / name).write_bytes(data)

def export(pages):
    name = 'FIGURE_' + FAMILY + '_' + LANG
    pdf = io.BytesIO()
    archive = io.BytesIO()
    with PdfPages(pdf, metadata={'Title': name, 'Creator': 'Matplotlib', 'CreationDate': None, 'ModDate': None}) as pp, zipfile.ZipFile(archive, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for i, f in enumerate(pages, 1):
            style_font(f)
            pp.savefig(f, dpi=300)
            suffix = '' if len(pages) == 1 else f'_p{i:02d}'
            b = io.BytesIO()
            f.savefig(b, format='svg', dpi=300, facecolor='white', metadata={'Date': None})
            info=zipfile.ZipInfo(name + suffix + '.svg',(1980,1,1,0,0,0));info.external_attr=0o100644<<16
            z.writestr(info,b.getvalue(),compress_type=zipfile.ZIP_DEFLATED)
            b = io.BytesIO()
            f.savefig(b, format='png', dpi=600, facecolor='white')
            info=zipfile.ZipInfo(name + suffix + '.png',(1980,1,1,0,0,0));info.external_attr=0o100644<<16
            z.writestr(info,b.getvalue(),compress_type=zipfile.ZIP_DEFLATED)
            if i == 1:
                preview = io.BytesIO()
                f.savefig(preview, format='png', dpi=300, facecolor='white')
                write(name + '_PREVIEW.png', preview.getvalue())
            QC['panels'].append({'page': i, 'physical_mm': [round(f.get_figwidth() * 25.4, 3), round(f.get_figheight() * 25.4, 3)], 'text_items': len(f.findobj(match=Text)), 'visual_review': 'PENDING'})
            f.clear()
            plt.close(f)
            gc.collect()
    write(name + '.pdf', pdf.getvalue())
    write(name + '_FORMATS.zip', archive.getvalue())
    qa_path = ROOT / 'DESIGN_QA.json'
    q = json.loads(qa_path.read_text()) if qa_path.exists() else {}
    q.setdefault('builds', {})[name] = QC
    q['matplotlib'] = matplotlib.__version__
    q['python'] = sys.version.split()[0]
    q['numpy'] = np.__version__
    q['backend'] = 'Python Matplotlib'
    q['status'] = 'BUILD_IN_PROGRESS'
    write('DESIGN_QA.json', (json.dumps(q, ensure_ascii=False, indent=2) + '\n').encode())
    print(json.dumps({'figure': name, 'pages': len(pages), 'pdf_bytes': len(pdf.getvalue()), 'formats_bytes': len(archive.getvalue()), 'root_bytes': sum(p.stat().st_size for p in ROOT.iterdir() if p.is_file()), 'figure1_width_issues': QC.get('figure1_text_width', [])}, ensure_ascii=False))
if __name__ == '__main__':
    if FAMILY == '1':
        pages = fig1()
    elif FAMILY == '2':
        pages = fig2()
    elif FAMILY == '3':
        pages = fig3()
    elif FAMILY == '4':
        pages = [sensitivity('P16', ['a', 'b'])]
    elif FAMILY == 'S1':
        pages = [sensitivity(p, [chr(97 + 2 * i), chr(98 + 2 * i)]) for i, p in enumerate(PATIENTS)]
    else:
        pages = supp()
    export(pages)
