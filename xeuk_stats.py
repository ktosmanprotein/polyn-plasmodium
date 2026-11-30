#!/usr/bin/env python3
"""Step 12, item 5 statistics (PREREG amendment 3).
Usage: xeuk_stats.py <species.tsv> <species_measures.tsv> <lineages.json> <out.json>
Primary: partial Spearman of % proteins with a single-residue LCR (any aa) on non-coding period-2+3 microsatellite density,
controlling non-coding AT, Plasmodium (4 species) averaged into one point.
PGLS: GLS, Brownian covariance on an NCBI-taxonomy tree with Grafen branch lengths; y = logit(pct/100), x = log10(density), AT.
"""
import sys, csv, json, math
import numpy as np
from scipy import stats
import statsmodels.api as sm
spf, mf, linf, outp = sys.argv[1:5]
sp = {r['accession']: r for r in csv.DictReader(open(spf), delimiter='\t')}
M = {r['accession']: r for r in csv.DictReader(open(mf), delimiter='\t')}
lin = json.load(open(linf))
rows = []
for acc, m in M.items():
    s = sp[acc]
    rows.append(dict(acc=acc, name=s['name'], taxon=s['taxon'], group=s['group'], plas=s['name'].startswith('Plasmodium'),
                     any=float(m['pct_lcr_any']), N=float(m['pct_lcr_N']), Q=float(m['pct_lcr_Q']),
                     ms=float(m['ms_p23_perMb']), ms_at=float(m['ms_p2at_perMb']) + float(m['ms_p3at_perMb']),
                     at=float(m['noncoding_AT']), cat=float(m['coding_AT']) if m['coding_AT'] else None))

def collapse(rs):
    pl = [r for r in rs if r['plas']]
    other = [r for r in rs if not r['plas']]
    if not pl:
        return rs
    mean = dict(acc='Plasmodium(mean)', name='Plasmodium (4 spp. mean)', taxon=pl[0]['taxon'], group='Apicomplexa', plas=True)
    for k in ['any', 'N', 'Q', 'ms', 'ms_at', 'at']:
        mean[k] = float(np.mean([r[k] for r in pl]))
    return other + [mean]

def resid(y, x):
    ry, rx = stats.rankdata(y), stats.rankdata(x)
    return ry - np.polyval(np.polyfit(rx, ry, 1), rx)

def pspear(rs, yk, xk, ck='at'):
    y = [r[yk] for r in rs]; x = [r[xk] for r in rs]; c = [r[ck] for r in rs]
    r_, p = stats.spearmanr(resid(y, c), resid(x, c))
    r0, p0 = stats.spearmanr(y, x)
    ra, pa = stats.spearmanr(y, c)
    return dict(n=len(rs), partial_rho=round(float(r_), 3), partial_p=float(p), raw_rho=round(float(r0), 3), raw_p=float(p0),
                rho_with_AT=round(float(ra), 3), p_with_AT=float(pa))

def grafen_cov(rs):
    L = [lin[r['taxon']] for r in rs]
    n = len(L)
    # internal nodes = all lineage ids shared by >= 2 tips; Grafen height = (tips below - 1) / (n - 1)
    below = {}
    for l in L:
        for t in l:
            below[t] = below.get(t, 0) + 1
    root_h = 1.0
    C = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                C[i, j] = root_h
            else:
                common = [t for t in L[i] if t in set(L[j])]
                mrca = common[-1]
                h = (below[mrca] - 1) / (n - 1)
                C[i, j] = root_h - h
    return C

def pgls(rs, yk):
    C = grafen_cov(rs)
    y = np.array([math.log((r[yk] / 100 + 0.001) / (1 - r[yk] / 100 + 0.001)) for r in rs])
    X = sm.add_constant(np.column_stack([[math.log10(r['ms'] + 1) for r in rs], [r['at'] for r in rs]]))
    m = sm.GLS(y, X, sigma=C).fit()
    o = sm.OLS(y, X).fit()
    return dict(n=len(rs), slope_log10ms=round(float(m.params[1]), 3), p_log10ms=float(m.pvalues[1]), slope_AT=round(float(m.params[2]), 3),
                p_AT=float(m.pvalues[2]), OLS_slope_log10ms=round(float(o.params[1]), 3), OLS_p=float(o.pvalues[1]))

C1 = collapse(rows)
res = {'species': len(rows), 'points_primary': len(C1)}
res['primary_partial_spearman_any_vs_ms'] = pspear(C1, 'any', 'ms')
res['PGLS_any'] = pgls(C1, 'any')
res['secondary_N'] = dict(partial=pspear(C1, 'N', 'ms'), pgls=pgls(C1, 'N'))
res['secondary_Q'] = dict(partial=pspear(C1, 'Q', 'ms'), pgls=pgls(C1, 'Q'))
res['all_species_any'] = dict(partial=pspear(rows, 'any', 'ms'), pgls=pgls(rows, 'any'))
res['AT_only_microsatellites_any'] = pspear(C1, 'any', 'ms_at')
p = res['primary_partial_spearman_any_vs_ms']; g = res['PGLS_any']
res['verdict'] = ('general' if p['partial_rho'] > 0.4 and g['p_log10ms'] < 0.01 and g['slope_log10ms'] > 0 else
                  'Plasmodium-specific' if p['partial_rho'] < 0.2 or g['p_log10ms'] > 0.05 else 'suggestive')
res['table'] = sorted([{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows], key=lambda r: -r['ms'])
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'table'}, indent=1))
for r in res['table']:
    print('%-28s %-14s any %5.2f N %5.2f Q %5.2f ms %7.1f AT %.3f' % (r['name'], r['group'], r['any'], r['N'], r['Q'], r['ms'], r['at']))
