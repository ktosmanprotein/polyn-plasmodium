#!/usr/bin/env python3
"""Figures 8-10 (step 12) in the style of make_figures_v2.py, with source-data CSVs.
Usage: make_figures_step12.py <step12 dir> <outdir>
Reads denovo_indels.json, neutral_baseline.json, neutral_baseline_regions.tsv, calibrated_neutral.json,
seroreactivity_test.json, aggregation_expression.json, xeuk_stats.json."""
import csv, json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S, OUT = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, AQUA, YELLOW = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
DEEP = '#104281'
GREY, LGREY, INK, MUTED = '#a9a8a2', '#e9e8e4', '#1a1a19', '#5c5b57'
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.titlesize': 8, 'axes.labelsize': 7.5,
    'axes.edgecolor': MUTED, 'axes.linewidth': 0.6, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': MUTED, 'ytick.color': MUTED, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': False, 'legend.frameon': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42})
J = lambda p: json.load(open(os.path.join(S, p)))

def panel(ax, letter, title):
    import textwrap
    fig = ax.figure
    w_in = ax.get_position().width * fig.get_size_inches()[0]
    lines = textwrap.wrap(title, width=max(14, int(w_in * 13.5)))
    top = 1.0 + 0.62 / ax.get_position().height / fig.get_size_inches()[1]
    ax.text(0.0, top, '\n'.join(lines), transform=ax.transAxes, fontsize=7.6, fontweight='bold', va='top', ha='left', color=INK, linespacing=1.15)
    ax.text(-0.04, top + 0.02, letter, transform=ax.transAxes, fontsize=12, fontweight='bold', va='top', ha='right')

def grid(ax, axis='y'):
    (ax.yaxis if axis == 'y' else ax.xaxis).grid(True, color=LGREY, lw=0.6)
    ax.set_axisbelow(True)

def pill(ax, x, y, s, color, fs=6.0, ha='center'):
    ax.text(x, y, s, transform=ax.transAxes, ha=ha, va='center', fontsize=fs, color='white', fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.35,rounding_size=0.6', fc=color, ec='none'))

def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=400, bbox_inches='tight', facecolor='white')
    fig.savefig(os.path.join(OUT, name + '.pdf'), bbox_inches='tight', facecolor='white')
    plt.close(fig)

def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(header); w.writerows(rows)

# ======================= Figure 8 =======================
D = J('denovo_indels.json'); NB = J('neutral_baseline.json'); CN = J('calibrated_neutral.json')
fig = plt.figure(figsize=(7.2, 2.9))
axA = fig.add_axes([0.07, 0.17, 0.24, 0.58]); axB = fig.add_axes([0.41, 0.17, 0.24, 0.58]); axC = fig.add_axes([0.75, 0.17, 0.24, 0.58])
# A: MA mutation rate by repeat number
bins = ['<5', '5-7', '8-11', '12+']
series = [('AT-trinucleotide', 'coding', 'AAT-type, coding', BLUE, 'o'), ('dinucleotide', 'noncoding', '(AT)n, non-coding', ORANGE, 's'),
          ('homopolymer', 'noncoding', 'A/T runs, non-coding', GREY, '^')]
rowsA = []
for kind, loc, lab, col, mk in series:
    xs, ys, lo, hi, zx, zy = [], [], [], [], [], []
    for i, b in enumerate(bins):
        t = [x for x in D['McDewWhite_rates']['table'] if x['kind'] == kind and x['location'] == loc and x['repeat_bin'] == b]
        if not t:
            continue
        t = t[0]
        rowsA.append([lab, b, t['loci'], t['mutations'], '%.3g' % t['rate_per_locus_cycle'], '%.3g' % t['CI95'][0], '%.3g' % t['CI95'][1]])
        if t['mutations'] > 0:
            xs.append(i); ys.append(t['rate_per_locus_cycle']); lo.append(t['rate_per_locus_cycle'] - t['CI95'][0]); hi.append(t['CI95'][1] - t['rate_per_locus_cycle'])
        else:
            zx.append(i); zy.append(t['CI95'][1])
    off = {'o': -0.12, 's': 0, '^': 0.12}[mk]
    axA.errorbar(np.array(xs) + off, ys, yerr=[lo, hi], fmt=mk + '-', color=col, ms=4, lw=1.4, capsize=1.5, mec='white', mew=0.5, label=lab)
    if zx:
        axA.scatter(np.array(zx) + off, zy, marker='v', s=14, facecolor='white', edgecolor=col, lw=0.8, zorder=3)
axA.set_yscale('log'); axA.set_xticks(range(4)); axA.set_xticklabels(['<5', '5–7', '8–11', '≥12'])
axA.set_xlabel('Repeat units'); axA.set_ylabel('De novo indels per locus per cycle'); axA.set_ylim(1e-9, 3e-4); grid(axA)
axA.text(0.03, 0.97, 'AAT-type, coding', color=BLUE, fontsize=6.2, fontweight='bold', transform=axA.transAxes, va='top')
axA.text(0.03, 0.88, '(AT)n, non-coding', color=ORANGE, fontsize=6.2, fontweight='bold', transform=axA.transAxes, va='top')
axA.text(0.03, 0.79, 'A/T runs, non-coding', color=MUTED, fontsize=6.2, fontweight='bold', transform=axA.transAxes, va='top')
axA.text(0.97, 0.06, '▽ upper 95% bound,\n   no events', color=MUTED, fontsize=5.4, transform=axA.transAxes, ha='right', va='bottom')
panel(axA, 'A', 'AAT-type repeats mutate fast once they reach ~8 units')
wcsv('Figure 8-source data 1.csv', ['class', 'repeat units', 'loci', 'de novo events', 'rate per locus per cycle', 'CI95 low', 'CI95 high'], rowsA)

# B: coding vs non-coding pure AAT-type runs in Pf8
p = NB['primary_inframe_ge5']; f = NB['secondary_frameshift_ge1']
cats = [('in-frame allele\n≥ 5%', p['pct_coding'], p['pct_noncoding'], p), ('frameshift allele\n≥ 1%', f['pct_coding'], f['pct_noncoding'], f)]
for i, (lab, c, n, d) in enumerate(cats):
    axB.bar(i - 0.18, c, width=0.34, color=BLUE, edgecolor='white')
    axB.bar(i + 0.18, n, width=0.34, color=GREY, edgecolor='white')
    axB.text(i - 0.18, c + 0.8, f'{c:.1f}', ha='center', fontsize=6, color=BLUE, fontweight='bold')
    axB.text(i + 0.18, n + 0.8, f'{n:.1f}', ha='center', fontsize=6, color=MUTED)
    axB.text(i, max(c, n) + 5, f"OR {d['OR']:.2g}", ha='center', fontsize=6, color=INK)
axB.set_xticks([0, 1]); axB.set_xticklabels([c[0] for c in cats], fontsize=6.4); axB.set_ylabel('Pure AAT-type runs (%)'); axB.set_ylim(0, 36); grid(axB)
axB.text(0.98, 0.97, f"coding ({p['n_coding']:,})", color=BLUE, fontsize=6.2, fontweight='bold', transform=axB.transAxes, ha='right', va='top')
axB.text(0.98, 0.88, f"non-coding ({p['n_noncoding']})", color=MUTED, fontsize=6.2, fontweight='bold', transform=axB.transAxes, ha='right', va='top')
panel(axB, 'B', 'Field genomes purge frameshifts, not codon-step changes')
wcsv('Figure 8-source data 2.csv', ['metric', 'coding runs %', 'non-coding runs %', 'n coding', 'n non-coding', 'OR (run length, SNV density, AN controlled)', 'p'],
     [[c[0], c[1], c[2], c[3]['n_coding'], c[3]['n_noncoding'], c[3]['OR'], '%.2g' % c[3]['p']] for c in cats])

# C: calibration: observed vs predicted by class
rowsC = []
for c in CN['classes']:
    if c['pct_predicted'] is None:
        continue
    k = (c['kind'], c['location'], c['repeat_bin'])
    hl = k[0] == 'AT-trinucleotide' and k[1] == 'coding' and k[2] in ('8-11', '12+')
    hp = k[0] == 'homopolymer' and k[1] == 'coding' and k[2] == '8-11'
    cal = c['location'] == 'noncoding' and c['measured']
    rowsC.append([c['kind'], c['location'], c['repeat_bin'], c['n'], '%.3g' % c['mu'], c['measured'], c['pct_len5'], c['pct_predicted']])
    if not (hl or hp or cal):
        continue
    col = BLUE if hl else (ORANGE if hp else GREY)
    s = 10 + 40 * min(1, math.log10(c['n']) / 4.5)
    axC.scatter(c['pct_predicted'], c['pct_len5'], s=s, color=col, edgecolor='white', lw=0.5, zorder=3 if (hl or hp) else 2, alpha=1 if (hl or hp) else 0.8)
axC.plot([0, 60], [0, 60], color=MUTED, lw=0.7, ls=(0, (2, 2)))
axC.set_xlim(15, 60); axC.set_ylim(0, 65)
axC.set_xlabel('Predicted from mutation rate (%)'); axC.set_ylabel('Observed: length allele ≥ 5% (%)'); grid(axC)
axC.text(0.98, 0.25, 'coding AAT-type\n(8–11, ≥12 units)', color=BLUE, fontsize=5.8, fontweight='bold', transform=axC.transAxes, ha='right', va='top')
axC.text(0.98, 0.10, 'coding A/T runs', color=ORANGE, fontsize=5.8, fontweight='bold', transform=axC.transAxes, ha='right', va='top')
axC.text(0.03, 0.97, 'grey: non-coding\ncalibration classes', color=MUTED, fontsize=5.8, fontweight='bold', transform=axC.transAxes, va='top')
pr = CN['primary_coding_AAT_8plus']
pill(axC, 0.5, -0.36, f"coding AAT: obs/pred OR {pr['obs_over_pred_OR']:.2f} (calibration {CN['check_noncoding_dinuc_12plus']['obs_over_pred_OR']:.2f})", MUTED, fs=5.6)
panel(axC, 'C', 'Tract variation matches its mutation rate')
wcsv('Figure 8-source data 3.csv', ['repeat class', 'location', 'repeat units', 'loci with Pf8 sites', 'MA rate (upper bound if no events)', 'rate measured', 'observed % length allele >=5%', 'predicted %'], rowsC)
save(fig, 'Figure8')

# ======================= Figure 9 =======================
SR = J('seroreactivity_test.json'); AE = J('aggregation_expression.json')
fig = plt.figure(figsize=(7.2, 2.7))
axA = fig.add_axes([0.08, 0.18, 0.36, 0.58]); axB = fig.add_axes([0.60, 0.18, 0.38, 0.58])
w = SR['peptide_level_within_recognised_proteins']; a = SR['peptide_level_all']
labs = ['asparagine-rich', 'neither', 'charged (K/E/D)']
vals_all = [a['pct_hit_Nrich'], a['pct_hit_neither'], a['pct_hit_charged']]
vals_w = [w['pct_hit_Nrich'], w['pct_hit_neither'], w['pct_hit_charged']]
cols = [BLUE, GREY, ORANGE]
for i in range(3):
    axA.barh(i + 0.18, vals_all[i], height=0.34, color=cols[i], alpha=0.45, edgecolor='white')
    axA.barh(i - 0.18, vals_w[i], height=0.34, color=cols[i], edgecolor='white')
    axA.text(vals_w[i] + 0.2, i - 0.18, f'{vals_w[i]:.1f}%', va='center', fontsize=6, color=INK)
    axA.text(vals_all[i] + 0.2, i + 0.18, f'{vals_all[i]:.1f}%', va='center', fontsize=5.6, color=MUTED)
axA.set_yticks(range(3)); axA.set_yticklabels(['overlaps\n' + l if l != 'neither' else 'neither' for l in labs], fontsize=6.4)
axA.set_xlabel('Peptides recognised by antibodies (%)'); axA.set_xlim(0, 15); grid(axA, 'x')
axA.text(0.98, 0.10, 'solid: within recognised proteins\npale: all tiled peptides', fontsize=5.6, color=MUTED, transform=axA.transAxes, ha='right')
pill(axA, 0.5, -0.33, f"N-rich OR {w['model']['overlaps_Nrich']['OR']:.2f}; charged OR {w['model']['overlaps_charged']['OR']:.2f}", MUTED, fs=5.8)
panel(axA, 'A', 'Antibodies target charged repeats, not asparagine tracts')
wcsv('Figure 9-source data 1.csv', ['peptide class', '% hits within recognised proteins', '% hits all peptides'],
     [[labs[i], vals_w[i], vals_all[i]] for i in range(3)] + [['n peptides within recognised proteins', w['n_peptides'], ''], ['n peptides all', a['n_peptides'], '']])
q = AE['tract_len_by_expression_quintile']
axB.plot([x['q'] for x in q], [x['median_total_tract_aa'] for x in q], '-o', color=BLUE, lw=1.8, ms=4.5, mec='white', mew=0.6)
for x in q:
    axB.text(x['q'], x['median_total_tract_aa'] + 4, f"{x['median_total_tract_aa']:.0f}", ha='center', fontsize=5.8, color=BLUE)
axB.set_xticks([1, 2, 3, 4, 5]); axB.set_xticklabels(['lowest', '2', '3', '4', 'highest'])
axB.set_xlabel('Blood-stage expression quintile (tract-bearing genes)'); axB.set_ylabel('Median poly-N per gene (aa)'); axB.set_ylim(40, 140); grid(axB)
e = AE['expr_vs_PLAAC_LLR_scerbg']; t = AE['expr_vs_total_tract_len']
pill(axB, 0.5, -0.33, f"partial ρ: tract length +{t['rho']:.2f}, prion-like score +{e['rho']:.2f}", MUTED, fs=5.8)
panel(axB, 'B', 'Highly expressed genes carry longer, not shorter, tracts')
wcsv('Figure 9-source data 2.csv', ['expression quintile', 'median total poly-N (aa)', 'median PLAAC LLR'], [[x['q'], x['median_total_tract_aa'], x['median_LLR']] for x in q])
save(fig, 'Figure9')

# ======================= Figure 10 =======================
X = J('xeuk_stats.json')
T = X['table']
GC = {'Apicomplexa': BLUE, 'Amoebozoa': ORANGE, 'Ciliophora': AQUA, 'Fungi': YELLOW, 'Metazoa': GREY, 'Viridiplantae': '#6b8e23',
      'Discoba': '#8a5cb8', 'Metamonada': '#b05a7a', 'Stramenopiles': '#7a7a7a', 'Choanoflagellata': '#c08040'}
fig = plt.figure(figsize=(7.2, 2.9))
axA = fig.add_axes([0.08, 0.17, 0.40, 0.58]); axB = fig.add_axes([0.60, 0.17, 0.38, 0.58])
LBL = {'Plasmodium falciparum': 'P. falciparum', 'Dictyostelium discoideum': 'Dictyostelium', 'Tetrahymena thermophila': 'Tetrahymena',
       'Paramecium tetraurelia': 'Paramecium', 'Chlamydomonas reinhardtii': 'Chlamydomonas', 'Entamoeba histolytica': 'Entamoeba',
       'Leishmania major': 'Leishmania', 'Plasmodium vivax': 'P. vivax', 'Toxoplasma gondii': 'Toxoplasma', 'Giardia intestinalis': 'Giardia'}
rows10 = []
for r in T:
    col = GC.get(r['group'], GREY)
    for ax, xv in [(axA, r['ms']), (axB, r['at'])]:
        ax.scatter(xv, r['any'], s=22, color=col, edgecolor='white', lw=0.5, zorder=3)
    if r['name'] in LBL:
        offA = {'Plasmodium vivax': (0.62, 1.25, 'right'), 'Tetrahymena thermophila': (0.85, 0.80, 'right'), 'Paramecium tetraurelia': (1.15, 0.85, 'left'),
                'Chlamydomonas reinhardtii': (0.88, 1.0, 'right'), 'Dictyostelium discoideum': (1.12, 1.18, 'left'), 'Entamoeba histolytica': (1.15, 0.9, 'left')}
        fx, fy, ha = offA.get(r['name'], (1.12, 1.0, 'left'))
        axA.text(r['ms'] * fx, r['any'] * fy, LBL[r['name']], fontsize=5.6, color=col, va='center', ha=ha, style='italic')
        offB = {'Dictyostelium discoideum': (-0.008, 1.18, 'right'), 'Plasmodium falciparum': (-0.008, 0.85, 'right'), 'Tetrahymena thermophila': (-0.008, 1.2, 'right'),
                'Paramecium tetraurelia': (-0.008, 0.82, 'right'), 'Entamoeba histolytica': (-0.008, 0.8, 'right')}
        dx, fy, ha = offB.get(r['name'], (0.008, 1.0, 'left'))
        axB.text(r['at'] + dx, r['any'] * fy, LBL[r['name']], fontsize=5.6, color=col, va='center', ha=ha, style='italic')
    rows10.append([r['name'], r['acc'], r['group'], r['any'], r['N'], r['Q'], r['ms'], r['ms_at'], r['at']])
axA.set_xscale('log'); axA.set_yscale('log'); axA.set_ylim(0.1, 60)
axA.set_xlabel('Non-coding microsatellites per Mb (period 2–3)'); axA.set_ylabel('Proteins with a homopeptide LCR (%)'); grid(axA)
pa = X['primary_partial_spearman_any_vs_ms']; pg = X['PGLS_any']
pill(axA, 0.5, -0.36, f"partial ρ = {pa['partial_rho']:.2f} (AT controlled); PGLS p = {pg['p_log10ms']:.0e}", BLUE, fs=5.8)
panel(axA, 'A', 'Across eukaryotes, protein repeats follow genome repeat-proneness')
axB.set_yscale('log'); axB.set_ylim(0.1, 60); axB.set_xlim(0.35, 0.92)
axB.set_xlabel('Non-coding AT content'); axB.set_ylabel('Proteins with a homopeptide LCR (%)'); grid(axB)
pill(axB, 0.5, -0.36, f"ρ = {pa['rho_with_AT']:.2f}, p = {pa['p_with_AT']:.2f}", MUTED, fs=5.8)
panel(axB, 'B', 'Base composition alone does not predict them')
ys = 0.98
for g, c in GC.items():
    axB.text(1.03, ys, g, color=c, fontsize=5.4, transform=axB.transAxes, va='top', fontweight='bold'); ys -= 0.085
wcsv('Figure 10-source data 1.csv', ['species', 'NCBI assembly', 'group', '% proteins homopeptide LCR (any)', '% N', '% Q', 'non-coding microsatellites per Mb (p2+p3)',
                                     'A/T-only p2+p3 per Mb', 'non-coding AT'], rows10)
save(fig, 'Figure10')
print('ok')
