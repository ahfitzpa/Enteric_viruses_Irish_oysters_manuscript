"""Supplementary tables for Fitzpatrick et al. (enteric viruses in Irish oysters).

Recomputes the tables from data/DL_clean.csv and writes
  paper/supplementary/tables/TableS*.csv
  paper/supplementary/Online_Resource_1.docx
Concentration = 'right' column of DL_clean.csv (positives below the LOQ set to half the LOQ, negatives 0).
Season: spring Feb-Apr, summer May-Jul, autumn Aug-Oct, winter Nov-Jan. Shellfisheries are numbered 1-7 in the
alphabetical order of the organisation names (as in scripts/statistics.R).
Usage (from the repository root): python3 scripts/make_supplement.py   (needs pandas, numpy, scipy, python-docx)
"""
import itertools
import os

import numpy as np
import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt
from scipy import stats

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
OUT = 'paper/supplementary/'; os.makedirs(OUT + 'tables', exist_ok=True)
d = pd.read_csv('data/DL_clean.csv')
d['date'] = pd.to_datetime(d['date']).dt.tz_localize(None)
d['tr'] = np.where(d.treatment == 1, 'EP', 'PA')
d['v'] = d.variable.map({'NoV_GI': 'NoV GI', 'NoV_GII': 'NoV GII', 'SaV': 'SaV'})
d['y'] = pd.to_numeric(d.right, errors='coerce')
d['pos'] = pd.to_numeric(d.positive, errors='coerce')
d['org'] = d.organisation.astype('category').cat.codes + 1
m = d.date.dt.month
d['season'] = np.select([m.isin([11, 12, 1]), m.isin([2, 3, 4]), m.isin([5, 6, 7]), m.isin([8, 9, 10])],
                        ['Winter', 'Spring', 'Summer', 'Autumn'], default='NA')
V = ['NoV GI', 'NoV GII', 'SaV']; T = ['EP', 'PA']
tables = {}  # name -> (caption, DataFrame, note)

def fmt_p(p):
    return '<0.0001' if p < 1e-4 else (f'{p:.1e}' if p < 1e-3 else f'{p:.3f}')

# S1 sample numbers
s = d[d.v == 'SaV'].groupby(['org', 'tr']).lab_number.nunique().unstack(fill_value=0)
s = s.reindex(range(1, 8), fill_value=0)
for t in T:
    if t not in s: s[t] = 0
s['Total'] = s.EP + s.PA
s.loc['All'] = s.sum()
t1 = s[['EP', 'PA', 'Total']].reset_index().rename(columns={'org': 'Shellfishery'}); t1['Shellfishery'] = t1['Shellfishery'].astype(str)
tables['S1'] = ('Number of samples tested by shellfishery and sample type', t1, 'EP, end-product; PA, production area.')

# S2 summary by virus and sample type
rows = []
for v in V:
    for t in T:
        x = d[(d.v == v) & (d.tr == t)]
        n = len(x); pos = int((x.pos == 1).sum())
        rows.append([v, t, n, pos, f'{100*pos/n:.1f}', f'{x.y.median():.1f}', f'{x.y.mean():.1f}', f'{x.y.max():.0f}',
                     int((x.y > 250).sum()), int((x.y > 500).sum())])
t2 = pd.DataFrame(rows, columns=['Virus', 'Sample type', 'n', 'Positive (n)', 'Positive (%)', 'Median (gc/g)', 'Mean (gc/g)', 'Maximum (gc/g)', 'n > 250 gc/g', 'n > 500 gc/g'])
tables['S2'] = ('Summary of results by virus and sample type', t2, 'Concentrations are as used in the analyses: positive results below the LOQ were assigned half the LOQ and negative results zero. gc/g, genome copies per gram.')

# S3 monthly tables
d['mo'] = d.date.dt.to_period('M'); mos = sorted(d.mo.unique()); lbl = [p.strftime('%b-%y') for p in mos]
def monthly(fn, name, cap, note, fmt):
    r = []
    for v in V:
        for t in T:
            x = d[(d.v == v) & (d.tr == t)].groupby('mo')
            val = fn(x).reindex(mos)
            r.append([v, t] + [fmt(a) if pd.notna(a) else '–' for a in val.values])
    tables[name] = (cap, pd.DataFrame(r, columns=['Virus', 'Sample type'] + lbl), note)
monthly(lambda g: 100 * g.pos.mean(), 'S3', 'Monthly prevalence (% of samples positive) by virus and sample type', '– indicates that no samples were received.', lambda a: f'{a:.0f}')
monthly(lambda g: g.y.mean(), 'S4', 'Monthly mean concentration (gc/g) by virus and sample type', '– indicates that no samples were received.', lambda a: f'{a:.0f}')
monthly(lambda g: g.y.max(), 'S5', 'Monthly maximum concentration (gc/g) by virus and sample type', '– indicates that no samples were received.', lambda a: f'{a:.0f}')
nm = []
for t in T:
    g = d[(d.v == 'SaV') & (d.tr == t)].groupby('mo').lab_number.nunique().reindex(mos)
    nm.append([t] + [f'{int(a)}' if pd.notna(a) else '–' for a in g.values])
tables['S6'] = ('Number of samples received per month by sample type', pd.DataFrame(nm, columns=['Sample type'] + lbl), '– indicates that no samples were received.')

# S7 tests
r = []
for v in V:
    pa = d[(d.v == v) & (d.tr == 'PA')].y.dropna(); ep = d[(d.v == v) & (d.tr == 'EP')].y.dropna()
    sh = stats.shapiro(pd.concat([pa, ep]))
    u = stats.mannwhitneyu(pa, ep, alternative='two-sided', method='asymptotic', use_continuity=True)
    r.append([v, f'{sh.pvalue:.1e}', f'{u.statistic:.1f}', fmt_p(u.pvalue)])
tables['S7'] = ('Comparison of concentrations between PA and EP samples', pd.DataFrame(r, columns=['Virus', 'Shapiro-Wilk p', 'Wilcoxon W', 'Wilcoxon p']),
                'Two-sided Wilcoxon rank sum test (PA versus EP) with continuity correction.')
r = []
for v in V:
    for t in T:
        x = d[(d.v == v) & (d.tr == t)]
        g = [a.y.dropna().values for _, a in x.groupby('org')]
        kw = stats.kruskal(*g); r.append(['Shellfishery', v, t, f'{kw.statistic:.2f}', len(g) - 1, fmt_p(kw.pvalue)])
for v in V:
    for t in T:
        x = d[(d.v == v) & (d.tr == t)]
        g = [a.y.dropna().values for _, a in x.groupby('season')]
        kw = stats.kruskal(*g); r.append(['Season', v, t, f'{kw.statistic:.2f}', len(g) - 1, fmt_p(kw.pvalue)])
tables['S8'] = ('Kruskal-Wallis tests of concentration by shellfishery and by season', pd.DataFrame(r, columns=['Factor', 'Virus', 'Sample type', 'Chi-squared', 'df', 'p']), 'Kruskal-Wallis rank sum tests within each virus and sample type.')
def ptest(x1, n1, x2, n2):
    p1, p2 = x1 / n1, x2 / n2; pp = (x1 + x2) / (n1 + n2); diff = p1 - p2
    yates = min(.5 * (1 / n1 + 1 / n2), abs(diff)); z = (abs(diff) - yates) ** 2 / (pp * (1 - pp) * (1 / n1 + 1 / n2))
    return z, (0.5 * stats.chi2.sf(z, 1) if diff > 0 else 1 - 0.5 * stats.chi2.sf(z, 1))
r = []
for v in V:
    a = d[(d.v == v) & (d.tr == 'PA')]; e = d[(d.v == v) & (d.tr == 'EP')]
    for lim, f in (('Positive', lambda q: (q.pos == 1).sum()), ('>250 gc/g', lambda q: (q.y > 250).sum()), ('>500 gc/g', lambda q: (q.y > 500).sum())):
        x1, x2 = f(a), f(e); z, p = ptest(x1, len(a), x2, len(e))
        r.append([v, lim, f'{x1}/{len(a)} ({100*x1/len(a):.1f}%)', f'{x2}/{len(e)} ({100*x2/len(e):.1f}%)', f'{z:.2f}', fmt_p(p)])
tables['S9'] = ('Comparison of the proportion of PA and EP samples that were positive or exceeded 250 or 500 gc/g', pd.DataFrame(r, columns=['Virus', 'Category', 'PA', 'EP', 'Chi-squared', 'p']),
                'One-sided two-sample test for equality of proportions (PA greater than EP), chi-squared with continuity correction.')
r = []
for t in ['All'] + T:
    x = d if t == 'All' else d[d.tr == t]
    w = x.pivot_table(index='lab_number', columns='v', values='y')
    for a, b in itertools.combinations(V, 2):
        k = stats.kendalltau(w[a], w[b]); r.append([t, f'{a} vs {b}', f'{k.statistic:.2f}', fmt_p(k.pvalue)])
tables['S10'] = ('Kendall rank correlation between viruses', pd.DataFrame(r, columns=['Samples', 'Viruses', 'Kendall tau', 'p']), 'Tau-b calculated on the concentrations used in the analyses.')
kc = pd.read_excel('results/kmode-edited.xlsx')
kc = kc.set_index('cluster').T.reset_index().rename(columns={'index': 'Cluster', 'shellfishery': 'Shellfishery', 'treatment': 'Treatment', 'season': 'Season'})
kc['Cluster'] = kc['Cluster'].astype(str)
tables['S11'] = ('Most frequent shellfishery, treatment and season in each of the seven clusters identified by partitioning around medoids', kc, 'Treatment: EP, end-product; PA, production area. Clusters correspond to Fig. 5A.')

for k, (cap, df, note) in tables.items(): df.to_csv(f'{OUT}tables/Table{k}.csv', index=False)

# ---- Word document ----
doc = Document()
sec = doc.sections[0]; sec.orientation = WD_ORIENT.LANDSCAPE; sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
for a in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(sec, a, Cm(2))
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(10); st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
for h, sz in (('Heading 1', 13), ('Title', 15)):
    s_ = doc.styles[h]; s_.font.name = 'Times New Roman'; s_.font.size = Pt(sz); s_.font.bold = True
    s_.element.rPr.rFonts.set(qn('w:ascii'), 'Times New Roman'); s_.element.rPr.rFonts.set(qn('w:hAnsi'), 'Times New Roman')
    s_.font.color.rgb = None
doc.add_paragraph('Online Resource 1', style='Title')
p = doc.add_paragraph(); p.add_run('Enteric viruses in Irish oysters: the interplay of treatment, geographical location and seasonality').italic = True
doc.add_paragraph('Amy H. Fitzpatrick, Agnieszka Rupnik, Leon Devilly, James Fahy, William Doré, Sinéad Keaveney')
doc.add_paragraph('Food and Environmental Virology. Corresponding author: Sinéad Keaveney, sinead.keaveney@marine.ie')
doc.add_paragraph('This file contains supplementary tables S1–S11. The tables are reproduced from the analysis code and data at https://github.com/ahfitzpa/Enteric_viruses_Irish_oysters_manuscript (scripts/make_supplement.py). '
                  'NoV, norovirus; GI/GII, genogroup I/II; SaV, sapovirus; PA, production area; EP, end-product; LOQ, limit of quantification; gc/g, genome copies per gram.')

def border(tbl):
    tblPr = tbl._tbl.tblPr; b = OxmlElement('w:tblBorders')
    for e in ('top', 'bottom'):
        el = OxmlElement(f'w:{e}'); el.set(qn('w:val'), 'single'); el.set(qn('w:sz'), '6'); el.set(qn('w:color'), '000000'); b.append(el)
    tblPr.append(b)
for i, (k, (cap, df, note)) in enumerate(tables.items()):
    if i and k in ('S2', 'S3', 'S7'): doc.add_page_break()
    cp = doc.add_paragraph(); cp.paragraph_format.keep_with_next = True; cp.paragraph_format.space_before = Pt(12)
    cp.add_run(f'Table {k} ').bold = True; cp.add_run(cap)
    tb = doc.add_table(rows=1, cols=len(df.columns)); border(tb)
    for j, c in enumerate(df.columns):
        cell = tb.rows[0].cells[j]; cell.text = ''; r_ = cell.paragraphs[0].add_run(str(c)); r_.bold = True; r_.font.size = Pt(8.5)
        if j: cell.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
    hdr = tb.rows[0]._tr.get_or_add_trPr(); th = OxmlElement('w:tblHeader'); th.set(qn('w:val'), 'true'); hdr.append(th)
    for _, row in df.iterrows():
        cells = tb.add_row().cells
        for j, val in enumerate(row):
            cells[j].text = ''; r_ = cells[j].paragraphs[0].add_run(str(val)); r_.font.size = Pt(8.5)
            if j: cells[j].paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
    n = doc.add_paragraph(); r_ = n.add_run(note); r_.font.size = Pt(9)
doc.save(OUT + 'Online_Resource_1.docx')
print('wrote', len(tables), 'tables')
