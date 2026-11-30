#!/usr/bin/env python3
"""Step 12, item 2: 90% CIs, equivalence (margin OR 0.67-1.5, TOST at alpha 0.05) and minimum detectable OR
(80% power, two-sided alpha 0.05) for the null results in the manuscript.
Usage: power_equivalence.py <tract_table_step11.tsv> <Pfalciparum_3D7.tsv> <out.json>
"""
import csv, json, math, sys, collections
import numpy as np, statsmodels.api as sm
from statsmodels.stats.power import NormalIndPower
from scipy import stats

tt, annot, outp = sys.argv[1:4]
T = list(csv.DictReader(open(tt), delimiter='\t'))
f = lambda x: float(x) if x not in ('', None) else None
mis = {r['Gene ID']: f(r.get('Mutagenesis Index Score')) if r.get('Mutagenesis Index Score') not in ('N/A',) else None
       for r in csv.DictReader(open(annot), delimiter='\t')}
LO, HI = 0.67, 1.5

def mde(n1, n2, p_ref):
    """smallest OR >1 and <1 detectable at 80% power (two-sided 0.05) for two proportions, p_ref in reference group"""
    pw = NormalIndPower()
    h = pw.solve_power(nobs1=n1, ratio=n2 / n1, alpha=0.05, power=0.8)
    out = {}
    for sgn, k in [(1, 'OR_up'), (-1, 'OR_down')]:
        phi = 2 * math.asin(math.sqrt(p_ref)) + sgn * h
        p2 = math.sin(phi / 2) ** 2 if 0 < phi < math.pi else (1.0 if sgn > 0 else 0.0)
        out[k] = round((p2 / (1 - p2)) / (p_ref / (1 - p_ref)), 3) if 0 < p2 < 1 else None
    return out

def judge(lo90, hi90, p):
    if lo90 >= LO and hi90 <= HI:
        return 'equivalent (90% CI within 0.67-1.5)'
    if p < 0.05:
        return 'difference'
    return 'inconclusive: cannot exclude OR %.2f-%.2f' % (lo90, hi90)

def logit_or(y, x, covs, names):
    X = sm.add_constant(np.column_stack([x] + covs))
    m = sm.Logit(np.asarray(y, float), X).fit(disp=0)
    b, se = m.params[1], m.bse[1]
    lo90, hi90 = math.exp(b - 1.645 * se), math.exp(b + 1.645 * se)
    lo95, hi95 = math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)
    return dict(OR=round(math.exp(b), 3), CI90=[round(lo90, 3), round(hi90, 3)], CI95=[round(lo95, 3), round(hi95, 3)],
                p=float(m.pvalues[1]), verdict=judge(lo90, hi90, m.pvalues[1]), covariates=names)

res = {'margin': [LO, HI]}

# --- A. gene level: old-only vs young-only tracts, essential in culture (Fig 6A) ---
OLD = {'all Laverania (+clade A)'}; YOUNG = {'Pf only', 'Pf+Pprf'}
byg = collections.defaultdict(set)
for r in T:
    if r['origin'] and r['origin'] != 'uninformative':
        byg[r['gene']].add(r['origin'])
def gcl(o):
    if o & OLD and not o & YOUNG: return 'old'
    if o <= YOUNG: return 'young'
    return None
G = [(g, gcl(o)) for g, o in byg.items() if gcl(o) and mis.get(g) is not None]
e = {c: [mis[g] <= 0.26 for g, cc in G if cc == c] for c in ('old', 'young')}
a, b = sum(e['old']), len(e['old']) - sum(e['old']); c, d = sum(e['young']), len(e['young']) - sum(e['young'])
OR = (a * d) / (b * c); se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
lo90, hi90 = OR * math.exp(-1.645 * se), OR * math.exp(1.645 * se)
res['A_old_vs_young_essential_genes'] = dict(old=[a, a + b], young=[c, c + d], OR=round(OR, 3),
    CI90=[round(lo90, 3), round(hi90, 3)], p_fisher=float(stats.fisher_exact([[a, b], [c, d]])[1]),
    verdict=judge(lo90, hi90, stats.fisher_exact([[a, b], [c, d]])[1]), MDE=mde(c + d, a + b, c / (c + d)))

# --- tract-level table with Pf8 ---
R = []
for r in T:
    if r['age_rank'] == '' or r['len_het'] == '' or f(r['nsite']) in (None, 0.0):
        continue
    R.append(dict(cls=r['cls'], age=int(r['age_rank']), L=int(r['len']), snp=f(r['snp_per_bp']),
                  y=int((f(r['max_len_f']) or 0) >= 0.05), mis=f(r['mis']), pb=r['pb_pheno'] or None,
                  bigdel=int((f(r['big_del']) or 0) >= 5)))
cov = lambda s: [[math.log(t['L']) for t in s], [t['age'] for t in s], [t['snp'] for t in s]]
cn = ['log_len', 'age_rank', 'snp_per_bp']
def block(s, x, label):
    o = logit_or([t['y'] for t in s], x, cov(s), cn)
    n1 = sum(x); n0 = len(x) - n1
    p0 = np.mean([t['y'] for t, xx in zip(s, x) if xx == 0])
    o.update(n_exposed=n1, n_reference=n0, rate_exposed=round(float(np.mean([t['y'] for t, xx in zip(s, x) if xx == 1])), 3),
             rate_reference=round(float(p0), 3), MDE=mde(n1, n0, p0))
    res[label] = o

pbs = [t for t in R if t['pb'] in ('Essential', 'Slow', 'Dispensable')]
block(pbs, [int(t['pb'] != 'Dispensable') for t in pbs], 'B_in_vivo_required_vs_dispensable_indel5')
dv = [t for t in R if t['mis'] is not None and t['mis'] > 0.5 and t['pb'] in ('Essential', 'Slow', 'Dispensable')]
block(dv, [int(t['pb'] != 'Dispensable') for t in dv], 'C_among_vitro_dispensable_vivo_required_indel5')
es = [t for t in R if t['mis'] is not None and (t['mis'] <= 0.26 or t['mis'] > 0.8)]
block(es, [int(t['mis'] <= 0.26) for t in es], 'D_in_vitro_essential_vs_dispensable_indel5')
eo = [t for t in R if t['cls'] in ('exported', 'other')]
block(eo, [int(t['cls'] == 'exported') for t in eo], 'E_exported_vs_other_tracts_indel5')
json.dump(res, open(outp, 'w'), indent=1)
for k, v in res.items():
    if isinstance(v, dict):
        print(k, {x: v.get(x) for x in ['OR', 'CI90', 'p', 'p_fisher', 'verdict', 'MDE', 'n_exposed', 'n_reference', 'old', 'young']})
