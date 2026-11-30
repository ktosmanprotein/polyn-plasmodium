#!/usr/bin/env python3
"""Step 12, item 4c: are young or length-polymorphic tracts near meiotic recombination events (Miles et al. 2016 crosses)?
Usage: recombination_test.py <tbl_co.txt> <tbl_conversion_tracts.txt> <tract_table_step11.tsv> <tract_regions.json> <out.json>"""
import sys, csv, json, bisect, collections, math
import numpy as np, statsmodels.api as sm
from scipy import stats
cof, ncof, ttf, trf, outp = sys.argv[1:6]
W = 5000
ev = collections.defaultdict(list)
for r in csv.DictReader(open(cof), delimiter='\t'):
    ev[r['chrom'].strip("b'")].append(int(r['co_pos_mid']))
nco = 0
for r in csv.DictReader(open(ncof), delimiter='\t'):
    if r['tract_type'] == 'NCO':
        ev[r['chrom'].strip("b'")].append(int(r['tract_start_mid'])); nco += 1
for c in ev: ev[c].sort()
TR = {t['id']: t for t in json.load(open(trf))}
T = list(csv.DictReader(open(ttf), delimiter='\t'))
def near(c, s, e):
    a = ev.get(c, [])
    i = bisect.bisect_left(a, s - W)
    return int(i < len(a) and a[i] <= e + W)
rows = []
for r in T:
    t = TR[int(r['id'])]
    if r['age_rank'] == '':
        continue
    rows.append(dict(near=near(t['chrom'], t['start'], t['end']), young=int(r['origin'] in ('Pf only', 'Pf+Pprf')),
                     old=int(r['origin'] == 'all Laverania (+clade A)'), L=int(r['len']),
                     poly=None if r['max_len_f'] == '' else int(float(r['max_len_f']) >= 0.05)))
def fisher(a, b):
    t = [[sum(x['near'] for x in a), len(a) - sum(x['near'] for x in a)], [sum(x['near'] for x in b), len(b) - sum(x['near'] for x in b)]]
    o, p = stats.fisher_exact(t)
    return dict(table=t, pct_near=[round(100 * t[0][0] / len(a), 1), round(100 * t[1][0] / len(b), 1)], OR=round(o, 3), p=float(p))
res = dict(n_crossovers=sum(1 for _ in open(cof)) - 1, n_NCO=nco, window_bp=W,
           young_vs_old=fisher([x for x in rows if x['young']], [x for x in rows if x['old']]),
           polymorphic_vs_monomorphic=fisher([x for x in rows if x['poly'] == 1], [x for x in rows if x['poly'] == 0]))
s = [x for x in rows if x['poly'] is not None]
X = sm.add_constant(np.column_stack([[x['near'] for x in s], [math.log(x['L']) for x in s], [x['young'] for x in s]]))
m = sm.Logit(np.array([x['poly'] for x in s]), X).fit(disp=0)
res['logit_polymorphic~near+loglen+young'] = dict(OR_near=round(float(np.exp(m.params[1])), 3), p_near=float(m.pvalues[1]))
v = res['young_vs_old']; w = res['polymorphic_vs_monomorphic']
res['verdict'] = ('recombination-associated' if (v['OR'] > 2 and v['p'] < 0.01) or (w['OR'] > 2 and w['p'] < 0.01) else 'no enrichment (prediction of recombination-driven expansion not met)')
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1))
