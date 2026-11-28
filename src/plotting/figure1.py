def build(source_data):
    from pathlib import Path
    import csv, io, json, hashlib, zipfile, math
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle, FancyBboxPatch, FancyArrowPatch
    from matplotlib.font_manager import FontProperties
    cohort = list(csv.DictReader((source_data / 'clinical_cohort.csv').open(encoding='utf-8-sig', newline='')))
    patients = [sum((r['analysis_group'] == group for r in cohort)) for group in ['FITTED_PAIR', 'ROLE_UNAVAILABLE', 'BASELINE_ONLY']]
    units = [patients[0], patients[1], sum((int(r['baseline_sites']) for r in cohort)) - patients[0] - patients[1]]
    assert patients == [5, 5, 6] and units == [5, 5, 9]
    assert len(cohort) == 16 and sum((int(r['baseline_sites']) for r in cohort)) == 19
    matplotlib.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 7, 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'mathtext.fontset': 'dejavusans', 'savefig.facecolor': 'white'})
    W, H = (183, 166)
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis('off')
    C = {'ink': '#20313F', 'muted': '#697581', 'line': '#C9D2D9', 'blue': '#0072B2', 'green': '#00A087', 'orange': '#DB9C36', 'purple': '#676AAF', 'navy': '#3C5488', 'coral': '#D56750', 'slate': '#8FA5B6', 'pale': '#D8E0E6'}
    texts = []
    width_limits = []

    def txt(x, y, s, fs=7, color=None, bold=False, ha='left', va='center', width=None, **kw):
        s = s
        fp = FontProperties(family='DejaVu Sans', weight='bold' if bold else 'normal')
        fp.set_size(fs)
        t = ax.text(x, y, s, fontproperties=fp, color=color or C['ink'], ha=ha, va=va, linespacing=1.35, zorder=10, **kw)
        texts.append(t)
        if width:
            width_limits.append((t, width))
        return t

    def rule(x0, y, x1, color=None, lw=0.6):
        ax.plot([x0, x1], [y, y], color=color or C['line'], lw=lw, zorder=1)

    def arrow(x0, y0, x1, y1, color=None, lw=0.85, style='-|>', ms=7):
        p = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=ms, lw=lw, color=color or C['muted'], shrinkA=0, shrinkB=0, zorder=3)
        ax.add_patch(p)
        return p

    def box(x, y, w, h, fc, ec='none', radius=1.5, lw=0.5):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0,rounding_size={radius}', fc=fc, ec=ec, lw=lw, zorder=1))

    def cell(cx, cy, r, kind):
        if kind == 'mac':
            angles = [i * 2 * math.pi / 96 for i in range(96)]
            pts = [(cx + r * (1 + 0.12 * math.sin(5 * a) + 0.055 * math.cos(9 * a)) * math.cos(a), cy + r * (1 + 0.12 * math.sin(5 * a) + 0.055 * math.cos(9 * a)) * math.sin(a)) for a in angles]
            ax.add_patch(Polygon(pts, closed=True, fc='#FAECD3', ec=C['orange'], lw=0.75, zorder=3))
            ax.add_patch(Ellipse((cx - 0.5, cy + 0.25), r * 0.85, r * 1.0, angle=-30, fc='#ECD09C', ec='none', zorder=4))
            col = C['orange']
        else:
            ax.add_patch(Ellipse((cx, cy), 2 * r, 1.8 * r, angle=-15, fc='#E0F1E9', ec=C['green'], lw=0.75, zorder=3))
            ax.add_patch(Ellipse((cx + 0.35, cy - 0.2), r * 0.85, r * 0.9, angle=20, fc='#ACD9C7', ec='none', zorder=4))
            col = C['green']
        for dx, dy in [(-0.65, -0.6), (0.57, -0.52), (0.67, 0.4), (-0.65, 0.47)]:
            ax.plot([cx + r * dx - 0.35, cx + r * dx + 0.4], [cy + r * dy + 0.15, cy + r * dy - 0.15], color=col, lw=0.7, zorder=5)

    def person(cx, cy, fc):
        ax.add_patch(Circle((cx, cy - 2.25), 0.88, fc=fc, ec='none', zorder=4))
        box(cx - 1.25, cy - 0.95, 2.5, 3.5, fc, radius=0.8)

    def section_header(x, num, label, w):
        txt(x, 15.0, num, fs=7.4, color=C['navy'], bold=True)
        txt(x + 6.2, 15.0, label, fs=7.8, bold=True, width=w - 6.2)
        rule(x, 19, x + w)
    txt(2, 5, 'a', fs=10, bold=True)
    txt(9, 5, 'From transcript counts to patient-level change', fs=9.2, bold=True)
    txt(179, 5, 'LongiPersist-CCI', fs=7.6, color=C['navy'], bold=True, ha='right')
    section_header(6, '01', 'Three measurements', 50)
    section_header(65, '02', 'Baseline uncertainty', 53)
    section_header(130, '03', 'Paired score changes', 48)
    txt(31, 24, 'Summarize before and after treatment', fs=6.4, color=C['muted'], ha='center', width=50)
    cell(19, 34, 5.2, 'mac')
    cell(44, 34, 5.2, 'cancer')
    txt(19, 42, 'Macrophage', fs=6.7, ha='center')
    txt(44, 42, 'Cancer cell', fs=6.7, ha='center')
    rows = [('$Z_1$', 51, C['orange'], '#FBF6E8', 'TNF share → logit', 'Ligand transcripts in macrophages'), ('$Z_2$', 67, C['green'], '#EEF7F3', 'TNFRSF1A share → logit', 'Receptor transcripts in cancer cells'), ('$Z_3$', 83, C['purple'], '#F1F0F8', 'TNF-response footprint', '100 genes: weighted ln(1 + 10⁴p)')]
    for z, y, col, fill, title, desc in rows:
        box(6, y - 5.3, 50, 12.7, fill)
        ax.add_patch(Rectangle((6, y - 5.3), 0.85, 12.7, fc=col, ec='none', zorder=2))
        txt(9, y, z, fs=8.4, color=col, bold=True)
        txt(18, y - 1.0, title, fs=6.35, bold=True, width=37)
        txt(18, y + 3.5, desc, fs=5.9, color=C['muted'], width=37)
    txt(31, 95, 'Footprint constructed using PROGENy weights', fs=5.9, color=C['muted'], ha='center', width=51)
    txt(31, 99, 'Shares use all transcripts in that cell population', fs=5.9, color=C['muted'], ha='center', width=51)
    arrow(58.1, 59, 62.6, 59, color=C['slate'], lw=1.0)
    box(65, 23, 53, 30, '#EFF4FA')
    txt(69, 28, 'Baseline module', fs=8.0, color=C['navy'], bold=True)
    txt(69, 34, 'Pre-treatment data → posterior', fs=6.7, width=45)
    for rr in range(4):
        for cc in range(4):
            ax.add_patch(Rectangle((69 + cc * 2.9, 40 + rr * 2.4), 1.8, 1.5, fc=['#CED9EA', '#A7BAD5', '#8099BF', '#5978A6'][rr], ec='none', zorder=4))
    txt(83, 42, '16 selected baseline states', fs=6.7, bold=True, width=34)
    txt(83, 47.5, 'Reference centres and scales', fs=6.15, color=C['muted'], width=34)
    arrow(79, 53, 79, 69, color=C['navy'], lw=1.1, ms=7.5)
    txt(83, 60, 'Forward information flow', fs=6.2, color=C['navy'], width=32)
    arrow(113, 69, 113, 53, color=C['coral'], lw=0.75, ms=5.5)
    ax.add_patch(Circle((113, 64), 1.55, fc='white', ec=C['coral'], lw=0.65, zorder=5))
    ax.plot([111.9, 114.1], [65.1, 62.9], color=C['coral'], lw=0.9, zorder=6)
    box(65, 70, 53, 23, '#F5F7FA')
    txt(69, 75, 'Post-treatment module', fs=8.0, color=C['navy'], bold=True)
    txt(69, 81, 'Conditional inference at each baseline state', fs=6.3, width=45)
    txt(69, 87, 'cut: no feedback to the baseline module', fs=6.3, width=45)
    txt(91.5, 99, 'Equal-weight pooling across 16 baseline states', fs=6.25, color=C['navy'], ha='center', width=53)
    arrow(120, 59, 126.4, 59, color=C['slate'], lw=1.0)
    box(130, 23, 48, 18, '#F4F6F8')
    txt(154, 28, 'One reference for both time points', fs=6.85, bold=True, ha='center', width=46)
    txt(154, 36, '$\\widetilde{Z}_{c}=(Z_c-\\theta_c)/s_c$', fs=9.5, ha='center', width=46)
    for x, heights, lab in [(135, (12, 6, 9), 'Before'), (160, (14, 10, 12), 'After')]:
        for j, (height, col) in enumerate(zip(heights, [C['orange'], C['green'], C['purple']])):
            ax.add_patch(Rectangle((x + j * 4.0, 63 - height), 2.85, height, fc=col, ec='none', zorder=3))
        rule(x - 1, 63, x + 11.5, C['muted'], lw=0.5)
        xm = x + 4 + 1.425
        ym = 63 - heights[1]
        ax.plot([xm - 2.2, xm + 2.2], [ym, ym], color=C['ink'], lw=0.95, zorder=5)
        txt(xm, ym - 2.4, 'M', fs=6.6, bold=True, ha='center')
        txt(x + 5.5, 67, lab, fs=6.6, ha='center')
    txt(154, 44.5, 'Minimum of three standardized coordinates', fs=6.2, color=C['muted'], ha='center', width=48)
    txt(154, 76, '$M=\\min_c\\widetilde{Z}_{c}$', fs=10.1, ha='center', width=47)
    txt(154, 84.5, '$\\Delta M=M_{\\mathrm{post}}-M_{\\mathrm{pre}}$', fs=10.1, ha='center', width=47)
    txt(154, 91.7, 'Illustrative heights; not patient observations', fs=5.9, color=C['muted'], ha='center', width=48)
    txt(154, 99, '262,144 retained draws per fitted patient', fs=6.3, color=C['navy'], ha='center', width=48)
    box(6, 104, 172, 9, '#F4F7FA', radius=1.2)
    txt(10, 108.5, 'Outputs', fs=6.9, bold=True, color=C['navy'])
    txt(38, 108.5, 'ΔM median and 95% equal-tailed interval', fs=6.7)
    txt(87, 108.5, 'Proportion ΔM > 0', fs=6.7)
    txt(121, 108.5, 'Limiting coordinates and state sensitivity', fs=6.7)
    txt(2, 120, 'b', fs=10, bold=True)
    txt(9, 120, 'One cohort, two counting units', fs=8.5, bold=True)
    txt(178, 120, 'All 16 patients inform the baseline reference', fs=6.2, color=C['muted'], ha='right')
    centres = [62, 113, 162]
    catcolors = [C['blue'], C['slate'], C['pale']]
    txt(6, 129.5, '16 patients', fs=8.6, bold=True)
    txt(6, 135, 'Each patient counted once', fs=6.1, color=C['muted'])
    for n, cx, col in zip(patients, centres, catcolors):
        for j in range(n):
            person(cx + (j - (n - 1) / 2) * 4.1, 130, col)
    for cx, lab in zip(centres, ['5 provide fitted pairs', '5 selected post-treatment specimens\nwithout cancer-cell annotations', '6 have baseline tissue only']):
        txt(cx, 138.4, lab, fs=6.05, ha='center', width=43)
    rule(6, 145, 178, color='#E0E6EB', lw=0.45)
    txt(6, 152.2, '19 baseline units', fs=7.3, bold=True, width=37)
    txt(6, 158, 'Counted by patient–organ', fs=6.1, color=C['muted'])
    for n, cx, col in zip(units, centres, catcolors):
        for j in range(n):
            ax.add_patch(Circle((cx + (j - (n - 1) / 2) * 3.6, 151.5), 1.25, fc=col, ec='#8896A3' if col == C['pale'] else 'none', lw=0.4, zorder=3))
    for cx, lab in zip(centres, ['5 with both scores calculable', '5 selected post-treatment specimens\nwithout cancer-cell annotations', '9 without a matched\npost-treatment specimen']):
        txt(cx, 158.5, lab, fs=6.05, ha='center', width=43)
    return (fig, texts, width_limits)
