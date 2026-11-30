#!/usr/bin/env python3
"""Step 12, item 3b: are aggregation-prone (prion-like) tracts depleted from highly expressed genes?
PLAAC (Lancaster et al. 2014; github.com/whitehead/plaac) run on the Pf primary proteome with its default S. cerevisiae background
(primary, as pre-registered) and with a Pf-proteome background (sensitivity).
Partial Spearman (rank-residuals after log protein length) among genes carrying dated N-rich tracts:
  expression percentile (PlasmoDB blood-stage RNA-seq) vs total tract length, vs PLAAC LLR, vs PLAAC PRD score.
Usage: aggregation_expression.py <plaac scer tsv> <plaac pfbg tsv> <tract_table_step11.tsv> <gene_classes.tsv> <expression tsv> <out.json>"""
import sys, csv, json, math, collections
import numpy as np
from scipy import stats
ps, pp, ttf, gcf, exf, outp = sys.argv[1:7]
def plaac(f):
    d = {}
    for l in open(f):
        if l.startswith('#') or l.startswith('SEQid'): continue
        x = l.rstrip('\n').split('\t')
        if len(x) > 20:
            d[x[0]] = dict(LLR=float(x[5]), PRD=float(x[15]) if x[15] != 'NaN' else 0.0, CORE=float(x[11]) if x[11] != 'NaN' else None)
    return d
P1, P2 = plaac(ps), plaac(pp)
expr = {r['gene']: float(r['value']) for r in csv.DictReader(open(exf), delimiter='\t') if r['dataset'] == 'pf'}
L = {r['gene']: int(r['length']) for r in csv.DictReader(open(gcf), delimiter='\t')}
tl = collections.Counter(); nt = collections.Counter()
for r in csv.DictReader(open(ttf), delimiter='\t'):
    tl[r['gene']] += int(r['len']); nt[r['gene']] += 1
genes = [g for g in tl if g in expr and g in P1 and g in L]
def resid(y, x):
    ry, rx = stats.rankdata(y), stats.rankdata(x)
    b = np.polyfit(rx, ry, 1)
    return ry - np.polyval(b, rx)
def partial(a, b, ctrl):
    r, p = stats.spearmanr(resid(a, ctrl), resid(b, ctrl))
    return dict(rho=round(float(r), 4), p=float(p), n=len(a))
ex = [expr[g] for g in genes]; ll = [math.log(L[g]) for g in genes]
res = {'n_genes': len(genes)}
res['expr_vs_total_tract_len'] = partial(ex, [tl[g] for g in genes], ll)
res['expr_vs_tract_fraction'] = partial(ex, [tl[g] / L[g] for g in genes], ll)
res['expr_vs_PLAAC_LLR_scerbg'] = partial(ex, [P1[g]['LLR'] for g in genes], ll)
res['expr_vs_PLAAC_PRD_scerbg'] = partial(ex, [P1[g]['PRD'] for g in genes], ll)
res['expr_vs_PLAAC_LLR_pfbg'] = partial(ex, [P2[g]['LLR'] for g in genes], ll)
# whole proteome (all genes): does carrying any tract associate with expression?
allg = [g for g in L if g in expr and g in P1]
res['all_genes_expr_vs_PLAAC_LLR_scerbg'] = partial([expr[g] for g in allg], [P1[g]['LLR'] for g in allg], [math.log(L[g]) for g in allg])
pr = res['expr_vs_total_tract_len']; pl = res['expr_vs_PLAAC_LLR_scerbg']
res['verdict'] = ('tolerated-cost prediction met' if (pr['rho'] < -0.1 and pr['p'] < 0.01) or (pl['rho'] < -0.1 and pl['p'] < 0.01)
                  else 'tolerated-cost prediction not met (|rho| small or positive)')
# deciles for a figure
q = np.quantile(ex, np.linspace(0, 1, 6))
res['tract_len_by_expression_quintile'] = [dict(q=i + 1, median_total_tract_aa=float(np.median([tl[g] for g, e in zip(genes, ex) if q[i] <= e <= q[i + 1]])),
    median_LLR=float(np.median([P1[g]['LLR'] for g, e in zip(genes, ex) if q[i] <= e <= q[i + 1]]))) for i in range(5)]
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1))
