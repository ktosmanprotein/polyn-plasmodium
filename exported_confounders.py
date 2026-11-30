#!/usr/bin/env python3
"""Step 12, amendment 5a: secretory-pathway and gene-age controls for the exported-protein depletion of N-rich tracts.
Usage: exported_confounders.py <gene_classes.tsv> <Pfalciparum_3D7.tsv (PlasmoDB, SignalP 6.0)> <pfalciparum_tracts.tsv> <pf_primary.fa> <rbh dir> <out.json>"""
import sys, csv, json, math, os, collections
import numpy as np, statsmodels.api as sm
from scipy import stats
gcf, annf, lcrf, faf, rbhd, outp = sys.argv[1:7]
G = {r['gene']: r for r in csv.DictReader(open(gcf), delimiter='\t')}
sp = {}
for r in csv.DictReader(open(annf), delimiter='\t'):
    try: sp[r['Gene ID']] = max(sp.get(r['Gene ID'], 0.0), float(r['SignalP 6.0 Signal Probability']))
    except (ValueError, TypeError): sp.setdefault(r['Gene ID'], 0.0)  # N/A = no signal peptide predicted
seq = {}; cur = None
for l in open(faf):
    if l.startswith('>'): cur = l[1:].strip(); seq[cur] = []
    else: seq[cur].append(l.strip())
seq = {g: ''.join(v) for g, v in seq.items()}
lcr = collections.defaultdict(list)
for r in csv.DictReader(open(lcrf), delimiter='\t'):
    lcr[r['gene']].append((int(r['start']), int(r['end'])))
def bgN(g):
    s = seq.get(g, ''); m = [False] * len(s)
    for a, b in lcr[g]:
        for i in range(a - 1, min(len(s), b)): m[i] = True
    k = [c for c, x in zip(s, m) if not x]
    return k.count('N') / max(1, len(k))
cons = set()
for sp_ in ['pvivax', 'pknowlesi', 'pberghei', 'pyoelii', 'pgallinaceum', 'prelictum']:
    f = os.path.join(rbhd, f'rbh_pfalciparum__{sp_}.m8')
    for l in open(f):
        cons.add(l.split('\t')[0].split('.')[0].split('-')[0])
has = lambda g: int(int(G[g]['n_Nrich_tracts']) > 0)
genes = [g for g in G if G[g]['dist_to_chrom_end_kb'] not in ('None', '') and g in seq]
def fit(gs, xs, names):
    X = sm.add_constant(np.column_stack(xs + [[math.log(int(G[g]['length'])) for g in gs], [int(float(G[g]['dist_to_chrom_end_kb']) < 150) for g in gs], [bgN(g) for g in gs]]))
    m = sm.Logit(np.array([has(g) for g in gs]), X).fit(disp=0, maxiter=300)
    return {n: dict(OR=round(float(np.exp(m.params[i + 1])), 3), CI95=[round(float(np.exp(m.params[i + 1] - 1.96 * m.bse[i + 1])), 3), round(float(np.exp(m.params[i + 1] + 1.96 * m.bse[i + 1])), 3)], p=float(m.pvalues[i + 1])) for i, n in enumerate(names)}
pct = lambda gs: round(100 * np.mean([has(g) for g in gs]), 1) if gs else None
res = {'n_genes': len(genes), 'n_conserved_outside_Laverania': sum(g in cons for g in genes)}
# 5a-1 secretory pathway among non-exported
ne = [g for g in genes if G[g]['class'] != 'exported' and sp.get(g) is not None]
spg = [g for g in ne if sp[g] >= 0.5]; nsp = [g for g in ne if sp[g] < 0.5]
res['secretory'] = dict(n_SP_nonexported=len(spg), pct_SP_nonexported=pct(spg), n_noSP_nonexported=len(nsp), pct_noSP_nonexported=pct(nsp),
    pct_exported=pct([g for g in genes if G[g]['class'] == 'exported']),
    pct_exported_with_SP=pct([g for g in genes if G[g]['class'] == 'exported' and (sp.get(g) or 0) >= 0.5]),
    model=fit(ne, [[int(sp[g] >= 0.5) for g in ne]], ['signal_peptide']))
s = res['secretory']['model']['signal_peptide']
res['secretory']['verdict'] = 'secretory-pathway depletion (OR<0.5, p<0.01)' if s['OR'] < 0.5 and s['p'] < 0.01 else 'not a general secretory-pathway effect'
# 5a-2 gene age
eo = [g for g in genes if G[g]['class'] in ('exported', 'other')]
res['age'] = dict(
    pct_exported_restricted=pct([g for g in eo if G[g]['class'] == 'exported' and g not in cons]), n_exported_restricted=sum(G[g]['class'] == 'exported' and g not in cons for g in eo),
    pct_exported_conserved=pct([g for g in eo if G[g]['class'] == 'exported' and g in cons]), n_exported_conserved=sum(G[g]['class'] == 'exported' and g in cons for g in eo),
    pct_other_restricted=pct([g for g in eo if G[g]['class'] == 'other' and g not in cons]), n_other_restricted=sum(G[g]['class'] == 'other' and g not in cons for g in eo),
    pct_other_conserved=pct([g for g in eo if G[g]['class'] == 'other' and g in cons]), n_other_conserved=sum(G[g]['class'] == 'other' and g in cons for g in eo),
    model_with_age=fit(eo, [[int(G[g]['class'] == 'exported') for g in eo], [int(g not in cons) for g in eo]], ['exported', 'Laverania_restricted']))
r_ = [g for g in eo if g not in cons]; c_ = [g for g in eo if g in cons]
res['age']['within_restricted'] = fit(r_, [[int(G[g]['class'] == 'exported') for g in r_]], ['exported'])
res['age']['within_conserved'] = fit(c_, [[int(G[g]['class'] == 'exported') for g in c_]], ['exported'])
e = res['age']['model_with_age']['exported']
res['age']['verdict'] = 'gene-age effect (exported OR > 0.5 once age controlled)' if e['OR'] > 0.5 else 'depletion persists with gene age controlled'
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1))
# post hoc (labelled): exported vs non-exported signal-peptide proteins, same covariates
sx = [g for g in genes if G[g]['class'] == 'exported' or (G[g]['class'] != 'exported' and sp.get(g, 0) >= 0.5)]
res['posthoc_exported_vs_SP_nonexported'] = dict(n_exported=sum(G[g]['class'] == 'exported' for g in sx), n_SP_nonexported=sum(G[g]['class'] != 'exported' for g in sx),
    model=fit(sx, [[int(G[g]['class'] == 'exported') for g in sx]], ['exported']))
json.dump(res, open(outp, 'w'), indent=1)
print('POSTHOC', res['posthoc_exported_vs_SP_nonexported'])
