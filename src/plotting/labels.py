import re
from matplotlib.text import Text
EN_REPL = [('Z1 ligand share', 'Z1 ligand logit'), ('Z2 receptor share', 'Z2 receptor logit'), ('Z3 expression footprint', 'Z3 TNF-response footprint'), ('weighted log(1 + κp)', 'weighted ln(1 + κp)'), ('ligand share', 'ligand logit'), ('receptor share', 'receptor logit'), ('expression footprint', 'TNF-response footprint'), ('Outer state', 'Baseline state'), ('Outer states', 'Baseline states'), ('Outer group', 'Baseline-state group'), ('Baseline opportunity', 'Baseline sampling unit'), ('patient–organ opportunities', 'patient–organ sampling units'), ('opportunities', 'sampling units'), ('Outer\\nstate', 'Baseline\\nstate'), ('Outer\nstate', 'Baseline\nstate'), ('outer-state', 'baseline-state'), ('outer states', 'baseline states'), ('outer state', 'baseline state'), ('outer group', 'baseline-state group'), ('Positive-draw fraction', 'Proportion of draws with ΔM > 0'), ('Fraction of draws > 0', 'Proportion of draws with ΔM > 0'), ('Fraction\n> 0', 'Proportion\nΔM > 0'), ('frozen', 'fixed'), ('Blue: conditional replication. Orange: fresh residual.', 'Teal: conditional replication. Indigo: fresh residual.')]
EN_REPL.extend([('Reused development PPC', 'Earlier four-state PPC'), ('Expression footprint', 'TNF-response footprint'), ('Energy BFMI has no newly added gate.', 'No additional energy BFMI criterion is imposed.'), ('A2 conditional median ΔM', 'Model median ΔM'), ('Source chain', 'Baseline chain'), ('source chain', 'baseline chain'), ('100 TNFα-response genes,', '100 TNF-response genes,'), ('Zero-count programme genes', 'Zero-count TNF-response genes'), ('Role measurements unavailable (5)', 'Required cell labels absent (5)'), ('role measurements unavailable (5)', 'required cell labels absent (5)'), ('jointly measurable (5)', 'score calculable at both times (5)'), ('All native target representations retained; these checks do not establish full-cut precision', 'All recorded parameter representations retained; these checks do not establish full-cut precision'), ('Undefined baseline targets: C.8 and M.8 (P11). Strict baseline gate = false.', 'P11 score and centred score: diagnostics undefined. Baseline criteria not fully met.'), ('A1 rows are historical.', 'A1 rows refer to the preceding model.'), ('8/outer × chain/layer', '8/state × chain/layer'), ('87-gene spectrum (no pseudocount)', '87-gene spectrum (no added counts)'), ('Undefined no-pseudocount spectra remain explicit in source status; absence of a curve is not a passed check.', 'Undefined 87-gene spectra remain explicit; a missing curve is not a passed check.')])
EN_REPL.extend([('weighted ln(1 + κp)', 'weighted ln(1 + 10⁴p)'), ('cell labels absent', 'cell annotations absent'), ('cancer-labelled', 'cancer-cell'), ('Dominant coordinate', 'Dominant limiting coordinate'), ('Dominant after', 'Dominant limiting\ncoordinate after'), ('P11 score and centred score: diagnostics undefined. Baseline criteria not fully met.', 'P11: two constant quantities have undefined diagnostics. Baseline criteria not fully met.')])
EN_REPL.extend([('Required cell annotations absent (5)', 'Selected post-treatment specimen:\nno cancer-cell annotations (5)'), ('required cell annotations absent (5)', 'Selected post-treatment specimen:\nno cancer-cell annotations (5)')])
FIG_RENUMBER = {'1': '2', '2': '3', '3': '1'}

def norm(t):
    for a, b in EN_REPL:
        t = t.replace(a, b)
    return t

def transform_text(f):
    for t in f.findobj(match=Text):
        raw = t.get_text()
        s = norm(raw)
        t.set_fontsize(max(t.get_fontsize(), 5.7))
        t.set_fontfamily(['Arial', 'DejaVu Sans'])
        s = s
        s = s.replace('M = min[(Zc − θc) / sc]', '$M = \\min_c[(Z_c-\\theta_c)/s_c]$')
        s = re.sub('(Figure S)([123])', lambda m: m[1] + FIG_RENUMBER[m[2]], s)
        if '$' in s:
            t.set_fontsize(max(t.get_fontsize(), 8.0))
        s = s.replace('Earlier four-state PPC', 'Four-state PPC')
        t.set_text(s)
    f.canvas.draw()
