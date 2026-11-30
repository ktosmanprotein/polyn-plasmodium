#!/usr/bin/env python3
"""Step 12, item 3c: immune 'smokescreen' test with proteome-wide antibody profiling (PhIP-seq; Raghavan et al. 2023 eLife 12:e81401,
Supplementary file 1: 9,927 seroreactive 62-aa peptides from 198 Ugandan children and adults; library tiles every protein with
62-aa peptides at 25-aa steps).
Protein level (pre-registered): do proteins with an N-rich tract more often carry a seroreactive peptide than tract-free proteins,
controlling protein length and expression (logistic)?
Peptide level (more direct): among all 3D7 tiled peptides, are peptides overlapping an N-rich tract (>= 50% of the tract inside the
peptide, or >= 20 residues) more often seroreactive, controlling the protein's expression and the protein having any hit?
Charged (K/E/D) LCR overlap is tested the same way as a comparison.
Usage: seroreactivity_test.py <Raghavan Supp file 1 xlsx> <pf_primary.fa> <pfalciparum_tracts.tsv> <expression tsv> <gene_classes.tsv> <out.json>
"""
import sys, re, csv, json, math, collections
import numpy as np, openpyxl, statsmodels.api as sm
from scipy import stats
s1, faf, lcrf, exf, gcf, outp = sys.argv[1:7]
seq = {}
cur = None
for l in open(faf):
    if l.startswith('>'):
        cur = l[1:].strip(); seq[cur] = []
    else:
        seq[cur].append(l.strip())
seq = {g: ''.join(v) for g, v in seq.items()}
hits = collections.defaultdict(set)
check = [0, 0]
for r in list(openpyxl.load_workbook(s1, read_only=True, data_only=True).worksheets[0].iter_rows(values_only=True))[1:]:
    if not r[1] or not str(r[1]).startswith('PF3D7'):
        continue
    g = str(r[1]).split('.')[0]
    m = re.match(r'\((\d+), (\d+)\)', str(r[2]))
    if not m or g not in seq:
        continue
    a = int(m.group(1))
    hits[g].add(a)
    pep = str(r[4]).strip()
    check[0] += 1
    check[1] += int(seq[g][a - 1:a - 1 + 62].startswith(pep[:20]) or seq[g][a:a + 62].startswith(pep[:20]))
nrich = collections.defaultdict(list); charged = collections.defaultdict(list)
for r in csv.DictReader(open(lcrf), delimiter='\t'):
    iv = (int(r['start']), int(r['end']))
    if r['tract_class'] == 'N-rich': nrich[r['gene']].append(iv)
    elif r['tract_class'] == 'charged-KED': charged[r['gene']].append(iv)
expr = {r['gene']: float(r['value']) for r in csv.DictReader(open(exf), delimiter='\t') if r['dataset'] == 'pf'}
cls = {r['gene']: r['class'] for r in csv.DictReader(open(gcf), delimiter='\t')}
hits = dict(hits)
HITG = set(hits)
res = {'hit_peptides_3D7': check[0], 'hit_sequence_matches_proteome': check[1], 'proteins_with_hit': len(hits)}
# protein level
G = [g for g in seq if g in expr]
y = np.array([int(g in hits) for g in G])
def logit(x, covs, names):
    X = sm.add_constant(np.column_stack([x] + covs)); m = sm.Logit(y_, X).fit(disp=0)
    return {n: dict(OR=round(float(np.exp(m.params[i])), 3), p=float(m.pvalues[i])) for i, n in enumerate(['const'] + names)}
y_ = y
res['protein_level'] = dict(
    pct_hit_with_Nrich=round(100 * np.mean([g in hits for g in G if nrich.get(g)]), 1),
    pct_hit_without_Nrich=round(100 * np.mean([g in hits for g in G if not nrich.get(g)]), 1),
    model=logit([int(bool(nrich.get(g))) for g in G], [[math.log(len(seq[g])) for g in G], [expr[g] for g in G],
                [int(cls.get(g) == 'exported') for g in G]], ['has_Nrich', 'log_len', 'expression', 'exported']))
# peptide level
P = []
for g in G:
    L = len(seq[g])
    starts = list(range(1, max(2, L - 61 + 1), 25))
    if starts[-1] + 61 < L:
        starts.append(starts[-1] + 25)
    for a in starts:
        b = a + 61
        def ov(ivs):
            best = 0
            for s, e in ivs:
                o = min(b, e) - max(a, s) + 1
                if o > 0 and (o >= 20 or o >= 0.5 * (e - s + 1)):
                    best = 1
            return best
        P.append(dict(g=g, hit=int(a in hits.get(g, ())), n=ov(nrich.get(g, [])), k=ov(charged.get(g, [])), e=expr[g],
                      anyhit=int(g in HITG), L=math.log(L)))
y_ = np.array([p['hit'] for p in P])
X = sm.add_constant(np.column_stack([[p['n'] for p in P], [p['k'] for p in P], [p['e'] for p in P], [p['L'] for p in P]]))
m = sm.Logit(y_, X).fit(disp=0)
res['peptide_level_all'] = dict(n_peptides=len(P), n_hits=int(y_.sum()),
    pct_hit_Nrich=round(100 * np.mean([p['hit'] for p in P if p['n']]), 2), pct_hit_charged=round(100 * np.mean([p['hit'] for p in P if p['k']]), 2),
    pct_hit_neither=round(100 * np.mean([p['hit'] for p in P if not p['n'] and not p['k']]), 2),
    model={n: dict(OR=round(float(np.exp(m.params[i])), 3), CI95=[round(float(np.exp(m.params[i] - 1.96 * m.bse[i])), 3), round(float(np.exp(m.params[i] + 1.96 * m.bse[i])), 3)], p=float(m.pvalues[i]))
           for i, n in enumerate(['const', 'overlaps_Nrich', 'overlaps_charged', 'expression', 'log_len'])})
# within seroreactive proteins only (which peptides of a recognised protein are the targets?)
Q = [p for p in P if p['anyhit']]
yq = np.array([p['hit'] for p in Q])
Xq = sm.add_constant(np.column_stack([[p['n'] for p in Q], [p['k'] for p in Q], [p['L'] for p in Q]]))
mq = sm.Logit(yq, Xq).fit(disp=0)
res['peptide_level_within_recognised_proteins'] = dict(n_peptides=len(Q),
    pct_hit_Nrich=round(100 * np.mean([p['hit'] for p in Q if p['n']]), 2), pct_hit_charged=round(100 * np.mean([p['hit'] for p in Q if p['k']]), 2),
    pct_hit_neither=round(100 * np.mean([p['hit'] for p in Q if not p['n'] and not p['k']]), 2),
    model={n: dict(OR=round(float(np.exp(mq.params[i])), 3), p=float(mq.pvalues[i])) for i, n in enumerate(['const', 'overlaps_Nrich', 'overlaps_charged', 'log_len'])})
pm = res['protein_level']['model']['has_Nrich']
res['verdict_prereg_protein_level'] = 'smokescreen prediction met' if pm['OR'] > 1.5 and pm['p'] < 0.01 else 'smokescreen prediction not met'
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1))
