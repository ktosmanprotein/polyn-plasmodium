#!/usr/bin/env python3
"""Figure 7 and Figure 7-figure supplement 1 (step 11 revision analyses), in the style of make_figures_v2.py.
Usage: python3 make_figure7.py <step11_dir> <exportome_final.csv> <lcr_tracts.tsv> <outdir>
Reads gene_classes.tsv, tract_table_step11.tsv, exported_stratification.json, inhost_constraint.json.
Writes Figure7.png/.pdf, Figure7_S1.png/.pdf and source-data CSVs.
"""
import csv, json, math, os, re, sys, collections
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S11, EXPO, LCR, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, AQUA, YELLOW = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
DEEP = '#104281'
GREY, LGREY, INK, MUTED = '#a9a8a2', '#e9e8e4', '#1a1a19', '#5c5b57'
AGE = ['#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b']
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.titlesize': 8, 'axes.labelsize': 7.5,
    'axes.edgecolor': MUTED, 'axes.linewidth': 0.6, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': MUTED, 'ytick.color': MUTED, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': False, 'legend.frameon': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42})


def panel(ax, letter, title):
    import textwrap
    fig = ax.figure
    w_in = ax.get_position().width * fig.get_size_inches()[0]
    lines = textwrap.wrap(title, width=max(14, int(w_in * 13.5)))
    top = 1.0 + 0.62 / ax.get_position().height / fig.get_size_inches()[1]
    ax.text(0.0, top, '\n'.join(lines), transform=ax.transAxes, fontsize=7.6, fontweight='bold', va='top', ha='left',
            color=INK, linespacing=1.15)
    ax.text(-0.04, top + 0.02, letter, transform=ax.transAxes, fontsize=12, fontweight='bold', va='top', ha='right')


def xgrid(ax):
    ax.xaxis.grid(True, color=LGREY, lw=0.6)
    ax.set_axisbelow(True)


def pill(ax, x, y, s, color, fs=6.6, ha='center'):
    ax.text(x, y, s, transform=ax.transAxes, ha=ha, va='center', fontsize=fs, color='white', fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.35,rounding_size=0.6', fc=color, ec='none'))


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=400, bbox_inches='tight', facecolor='white')
    fig.savefig(os.path.join(OUT, name + '.pdf'), bbox_inches='tight', facecolor='white')
    plt.close(fig)


def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


G = list(csv.DictReader(open(os.path.join(S11, 'gene_classes.tsv')), delimiter='\t'))
T = list(csv.DictReader(open(os.path.join(S11, 'tract_table_step11.tsv')), delimiter='\t'))
E = json.load(open(os.path.join(S11, 'exported_stratification.json')))
H = json.load(open(os.path.join(S11, 'inhost_constraint.json')))
pexel = {r['pf3d7_id'].split('.')[0] for r in csv.DictReader(open(EXPO)) if r['pf3d7_id']}
has = lambda g: int(g['n_Nrich_tracts']) > 0
pct = lambda gs: 100 * sum(map(has, gs)) / len(gs)
fam = re.compile(r"rifin|stevor|PfEMP1|erythrocyte membrane protein 1|Pfmc-2TM|SURFIN", re.I)

# length-matched expectation for exported (200 resamples, as in extras.py)
rng = np.random.default_rng(1)
ex = [g for g in G if g['class'] == 'exported']
ot = [g for g in G if g['class'] == 'other']
Lo = np.array([int(g['length']) for g in ot])
qs = np.quantile([int(g['length']) for g in ex], np.linspace(0, 1, 11))
fr = []
for rep in range(200):
    pick = []
    for i in range(10):
        lo, hi = qs[i], qs[i + 1]
        nx = sum(lo <= int(g['length']) <= hi for g in ex)
        idx = np.where((Lo >= lo) & (Lo <= hi))[0]
        pick += [ot[j] for j in rng.choice(idx, nx, replace=True)]
    fr.append(pct(pick))
lm, lm_lo, lm_hi = np.mean(fr), np.quantile(fr, .025), np.quantile(fr, .975)

# LCR residues per 1000 aa by LCR class
L = collections.defaultdict(list)
for r in csv.DictReader(open(LCR), delimiter='\t'):
    L[r['gene']].append(r)
def dens(cl, kinds):
    gs = [g for g in G if g['class'] == cl]
    tot = sum(int(g['length']) for g in gs)
    return 1000 * sum(int(t['length']) for g in gs for t in L[g['gene']] if t['tract_class'] in kinds) / tot
LKIND = [('asparagine-rich', ('N-rich',)), ('charged (K/E/D)', ('charged-KED',)), ('G/S-rich', ('GS-rich',)),
         ('other mixed', ('mixed',))]

# ================= Figure 7 =================
fig = plt.figure(figsize=(7.2, 2.9))
axA = fig.add_axes([0.10, 0.17, 0.22, 0.58])
axB = fig.add_axes([0.45, 0.17, 0.20, 0.58])
axC = fig.add_axes([0.80, 0.17, 0.19, 0.58])

# A: % genes with an N-rich tract
cats = [('other', 'other proteins', GREY), ('surface', 'surface antigens', AQUA), ('exported', 'exported proteins', ORANGE)]
rowsA = []
for i, (k, lab, col) in enumerate(cats):
    gs = [g for g in G if g['class'] == k]
    v = pct(gs)
    rowsA.append([lab, len(gs), sum(map(has, gs)), round(v, 1)])
    axA.barh(i, v, color=col, height=0.62, edgecolor='white')
    axA.text(v + 1, i, f'{v:.1f}%', va='center', fontsize=6.4, fontweight='bold', color=ORANGE if k == 'exported' else MUTED)
axA.errorbar(lm, 2, xerr=[[lm - lm_lo], [lm_hi - lm]], fmt='D', ms=4, color=INK, mfc='white', mew=0.9, capsize=2, lw=0.8)
axA.text(lm, 2.47, 'length-matched\nexpectation', ha='center', va='bottom', fontsize=5.6, color=MUTED, linespacing=1.1)
axA.set_yticks(range(3))
axA.set_yticklabels([f'{c[1]}\n(n = {r[1]:,})' for c, r in zip(cats, rowsA)], fontsize=6.2)
axA.set_xlim(0, 42)
axA.set_ylim(-0.6, 3.0)
axA.set_xlabel('Genes with an N-rich tract (%)')
xgrid(axA)
f = E['1_enrichment']['logit_tract~exported+loglen+subtel150kb']['exported']
pill(axA, 0.5, -0.33, "exported: OR 0.15, p = 3×10⁻⁴⁸", ORANGE, fs=6.0)
panel(axA, 'A', 'Exported proteins rarely carry poly-N')
rowsA.append(['length-matched other proteins (mean, 95% interval of 200 resamples)', '', '', f'{lm:.1f} ({lm_lo:.1f}-{lm_hi:.1f})'])
wcsv('Figure 7-source data 1.csv', ['gene class', 'genes', 'genes with N-rich tract', 'percent'], rowsA)

# B: LCR composition, exported vs other (dumbbell)
rowsB = []
for i, (lab, kinds) in enumerate(LKIND[::-1]):
    a, b = dens('other', kinds), dens('exported', kinds)
    rowsB.append([lab, round(a, 1), round(b, 1), round(dens('surface', kinds), 1)])
    axB.plot([a, b], [i, i], color=LGREY, lw=3.7, solid_capstyle='round', zorder=1)
    axB.scatter([a], [i], s=34, color=GREY, zorder=3, edgecolor='white', linewidth=0.7)
    axB.scatter([b], [i], s=34, color=ORANGE, zorder=3, edgecolor='white', linewidth=0.7)
axB.set_yticks(range(len(LKIND)))
axB.set_yticklabels([k[0] for k in LKIND[::-1]], fontsize=6.4)
axB.set_xscale('log')
axB.set_xlim(0.2, 300)
axB.set_xlabel('LCR residues per 1,000 aa (log)')
xgrid(axB)
axB.text(0.02, 1.0, 'exported', color=ORANGE, fontsize=6.3, fontweight='bold', transform=axB.transAxes, va='bottom')
axB.text(0.36, 1.0, 'other', color=MUTED, fontsize=6.3, fontweight='bold', transform=axB.transAxes, va='bottom')
axB.set_ylim(-0.6, len(LKIND) - 0.2)
panel(axB, 'B', 'Their repeats are charged, not asparagine')
wcsv('Figure 7-source data 2.csv', ['LCR class', 'other proteins', 'exported proteins', 'surface antigens'],
     [r for r in rowsB[::-1]])

# C: Pf8 length variation by in vitro / in vivo requirement
grp = [('in vitro', [('essential', H['A_in_vitro']['essential (MIS<=0.26)']),
                     ('dispensable', H['A_in_vitro']['dispensable (MIS>0.8)'])]),
       ('in vivo ($\\it{P.\\ berghei}$)', [('essential', H['B_in_vivo_Pb']['Essential']), ('slow', H['B_in_vivo_Pb']['Slow']),
                                 ('dispensable', H['B_in_vivo_Pb']['Dispensable'])]),
       ('dispensable in vitro', [('required in vivo', H['C_groups']['vitro-dispensable / vivo-required']),
                                 ('dispensable in vivo', H['C_groups']['dispensable in both'])])]
y = 0
yt, yl, rowsC = [], [], []
for gname, items in grp[::-1]:
    for lab, d in items[::-1]:
        col = BLUE if 'required' in lab or lab in ('essential', 'slow') else GREY
        v = d['pct_indel_ge5']
        axC.plot([0, v], [y, y], color=col, lw=2.4, solid_capstyle='round', alpha=0.9)
        axC.scatter(v, y, s=24, color=col, zorder=3, edgecolor='white', linewidth=0.6)
        axC.text(v + 1.5, y, f"{v:.0f}%", va='center', fontsize=5.8, color=MUTED)
        yt.append(y)
        yl.append(f"{lab} ({d['n_tracts']})")
        rowsC.append([gname, lab, d['n_tracts'], d['n_genes'], d['pct_indel_ge5'], d['median_len_het'], d['pct_bigdel_ge5codons']])
        y += 1
    axC.text(-0.02, y - 0.35, gname, transform=axC.get_yaxis_transform(), ha='right', va='center', fontsize=6.0,
             fontweight='bold', color=INK, )
    y += 0.9
axC.set_yticks(yt)
axC.set_yticklabels(yl, fontsize=5.8)
axC.set_xlim(0, 62)
axC.set_ylim(-0.7, y - 0.4)
axC.set_xlabel('Tracts with a length allele ≥ 5% (%)')
xgrid(axC)
c = H['C_models_vivo_required_among_vitro_dispensable']['indel>=5%']['vivo_required']
pill(axC, 0.5, -0.33, f"in vivo required: OR {c['OR']:.2f}, p = {c['p']:.2f}", MUTED, fs=6.0)
panel(axC, 'C', 'Field length variation ignores in vivo need')
wcsv('Figure 7-source data 3.csv', ['screen', 'group', 'tracts', 'genes', 'percent with length allele >=5%',
                                    'median length heterozygosity', 'percent with deletion >=5 codons at >=1%'], rowsC[::-1])
save(fig, 'Figure7')

# ================= Figure 7 - figure supplement 1 =================
fig = plt.figure(figsize=(7.2, 5.2))
axA = fig.add_axes([0.20, 0.60, 0.28, 0.29])
axB = fig.add_axes([0.66, 0.60, 0.32, 0.29])
defs = [('other proteins', [g for g in G if g['class'] == 'other'], GREY),
        ('exported, all', ex, ORANGE),
        ('PEXEL list only', [g for g in G if g['gene'] in pexel], ORANGE),
        ('PEXEL-negative, by annotation', [g for g in G if g['source'] == 'annot (PNEP/family)'], ORANGE),
        ('exported, variant families removed', [g for g in ex if not fam.search(g['product'])], ORANGE),
        ('variant antigen families', [g for g in ex if fam.search(g['product'])], ORANGE)]
rowsS = []
for i, (lab, gs, col) in enumerate(defs[::-1]):
    v = pct(gs)
    rowsS.append([lab, len(gs), sum(map(has, gs)), round(v, 1)])
    axA.barh(i, v, color=col, height=0.62, edgecolor='white', alpha=1 if col == GREY or lab == 'exported, all' else 0.75)
    axA.text(v + 1, i, f'{v:.1f}%', va='center', fontsize=6.2, color=MUTED)
axA.set_yticks(range(len(defs)))
axA.set_yticklabels([f'{d[0]} ({len(d[1])})' for d in defs[::-1]], fontsize=6.2)
axA.set_xlim(0, 42)
axA.set_xlabel('Genes with an N-rich tract (%)')
xgrid(axA)
panel(axA, 'A', 'Depletion holds for every definition')
wcsv('Figure 7-source data 4.csv', ['exported set definition', 'genes', 'genes with N-rich tract', 'percent'], rowsS[::-1])

AG = ['Pf only', 'Pf+Pprf', '+Pr', '+Pbilc', 'clade B (+Pblac)', 'all Laverania (+clade A)']
AGL = ['Pf only', '+Pprf', '+Pr', '+Pbilc', 'clade B', 'all Laverania']
rowsT = []
for i, (cl, lab) in enumerate([('other', 'other'), ('exported', 'exported')]):
    s = [t for t in T if t['cls'] == cl and t['origin'] in AG]
    left = 0
    for j, a in enumerate(AG):
        v = 100 * sum(t['origin'] == a for t in s) / len(s)
        axB.barh(i, v, left=left, color=AGE[j], height=0.6, edgecolor='white', linewidth=0.8)
        if v >= 7:
            axB.text(left + v / 2, i, f'{v:.0f}', ha='center', va='center', fontsize=5.8, color='white' if j >= 2 else INK)
        left += v
        rowsT.append([lab, a, sum(t['origin'] == a for t in s), round(v, 1)])
axB.set_yticks([0, 1])
axB.set_yticklabels([f"other\n({sum(t['cls']=='other' and t['origin'] in AG for t in T):,} tracts)",
                     f"exported\n({sum(t['cls']=='exported' and t['origin'] in AG for t in T)} tracts)"], fontsize=6.2)
axB.set_xlim(0, 100)
axB.set_xlabel('Tracts by origin (%)')
from matplotlib.patches import Patch
axB.legend([Patch(fc=AGE[j], ec='none') for j in range(6)], AGL, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.24),
           fontsize=5.9, handlelength=1.0, columnspacing=1.2, title='tract origin', title_fontsize=6.0)
axB.set_ylim(-0.5, 1.5)
pill(axB, 0.5, 1.08, 'age distribution: χ² p = 0.80', MUTED, fs=6.0)
panel(axB, 'B', 'The few tracts in exported proteins are of ordinary age')
wcsv('Figure 7-source data 5.csv', ['gene class', 'tract origin', 'tracts', 'percent'], rowsT)
# C: secretory pathway and gene age (step 12, amendment 5a)
if len(sys.argv) > 5:
    EC = json.load(open(sys.argv[5]))
    axC = fig.add_axes([0.20, 0.08, 0.78, 0.22])
    sec, age = EC['secretory'], EC['age']
    bars = [('no signal peptide,\nnot exported', sec['pct_noSP_nonexported'], sec['n_noSP_nonexported'], GREY),
            ('signal peptide,\nnot exported', sec['pct_SP_nonexported'], sec['n_SP_nonexported'], AQUA),
            ('exported', sec['pct_exported'], 561, ORANGE), (None, None, None, None),
            ('other,\nconserved', age['pct_other_conserved'], age['n_other_conserved'], GREY),
            ('exported,\nconserved', age['pct_exported_conserved'], age['n_exported_conserved'], ORANGE),
            ('other,\nLaverania-only', age['pct_other_restricted'], age['n_other_restricted'], GREY),
            ('exported,\nLaverania-only', age['pct_exported_restricted'], age['n_exported_restricted'], ORANGE)]
    rowsC = []
    for i, (lab, v, n, col) in enumerate(bars):
        if lab is None: continue
        axC.bar(i, v, color=col, width=0.62, edgecolor='white')
        axC.text(i, v + 0.8, f'{v:.1f}%', ha='center', fontsize=6, color=MUTED)
        rowsC.append([lab.replace('\n', ' '), n, v])
    axC.set_xticks([i for i, b in enumerate(bars) if b[0]]); axC.set_xticklabels([b[0] for b in bars if b[0]], fontsize=5.8)
    axC.set_ylabel('Genes with an N-rich tract (%)'); axC.set_ylim(0, 45)
    axC.yaxis.grid(True, color=LGREY, lw=0.6); axC.set_axisbelow(True)
    axC.axvline(3, color=LGREY, lw=0.8)
    sm_ = sec['model']['signal_peptide']; ph = EC['posthoc_exported_vs_SP_nonexported']['model']['exported']; ag = age['model_with_age']['exported']
    axC.text(1, 42, f"signal peptide OR {sm_['OR']:.2f}; exported vs signal peptide OR {ph['OR']:.2f}", ha='center', fontsize=5.8, color=INK)
    axC.text(5.5, 42, f"exported OR {ag['OR']:.2f} with gene age controlled", ha='center', fontsize=5.8, color=INK)
    panel(axC, 'C', 'Shared with other secreted proteins; persists with gene age controlled')
    wcsv('Figure 7-source data 7.csv', ['group', 'genes', 'percent with N-rich tract'], rowsC)
save(fig, 'Figure7_S1')
print('lm', lm, lm_lo, lm_hi)
