#!/usr/bin/env python3
"""Step 12, amendment 5b: (i) repeat-context covariate for the coding vs non-coding AAT-run comparison; (ii) rate-matched calibration.
Usage: baseline_refined.py <neutral_baseline_regions.tsv> <genome pkl> <ms_regions.tsv> <pf8_scan_ms dir> <denovo_indels.json> <out.json>"""
import sys, csv, json, math, pickle, glob, os, re, collections
import numpy as np, statsmodels.api as sm
nbf, genf, msf, msd, dnf, outp = sys.argv[1:7]
seq = pickle.load(open(genf, 'rb'))
UNITS = {'AAT', 'ATA', 'TAA', 'ATT', 'TTA', 'TAT'}
def runs(s):
    out = []; i = 0; n = len(s)
    while i < n - 8:
        u = s[i:i + 3]
        if u in UNITS:
            j = i + 3
            while s[j:j + 3] == u: j += 3
            if (j - i) // 3 >= 3:
                out.append((i, j)); i = j; continue
        i += 1
    return out
def context(c, a, b):
    lo, hi = max(0, a - 1 - 300), min(len(seq[c]), b + 300)
    w = seq[c][lo:hi]
    rs = [(x + lo, y + lo) for x, y in runs(w)]
    rs.sort(); merged = []
    for x, y in rs:
        if merged and x - merged[-1][1] <= 6: merged[-1][1] = y
        else: merged.append([x, y])
    span = b - a + 1
    for x, y in merged:
        if x <= a - 1 < y or x < b <= y: span = max(span, y - x)
    n60 = sum(max(0, min(y, b + 60) - max(x, a - 1 - 60)) for x, y in rs) / 3
    return span, n60
R = [r for r in csv.DictReader(open(nbf), delimiter='\t') if r['class'] in ('C-run', 'N-run') and int(r['nsite']) > 0]
for r in R:
    r['span'], r['n60'] = context(r['chrom'], int(r['start']), int(r['end']))
def fit(rs, ycol, thr, extra):
    y = np.array([int(float(r[ycol]) >= thr) for r in rs]); x = [int(r['class'] == 'C-run') for r in rs]
    cats = sorted({min(int(r['pure_units']), 12) for r in rs})
    D = [[int(min(int(r['pure_units']), 12) == c) for r in rs] for c in cats[1:]]
    X = sm.add_constant(np.column_stack([x] + D + [[float(r['snv_per_bp']) for r in rs], [float(r['an_frac']) for r in rs]] + extra))
    m = sm.Logit(y, X).fit(disp=0, maxiter=300)
    b, se = m.params[1], m.bse[1]
    return dict(OR=round(math.exp(b), 3), CI90=[round(math.exp(b - 1.645 * se), 3), round(math.exp(b + 1.645 * se), 3)], p=float(m.pvalues[1]))
res = {'n_runs': len(R)}
res['context_medians'] = {cl: dict(span_bp=float(np.median([r['span'] for r in R if r['class'] == cl])), units_within_60bp=float(np.median([r['n60'] for r in R if r['class'] == cl]))) for cl in ('C-run', 'N-run')}
res['inframe5_original'] = fit(R, 'inframe_max', 0.05, [])
res['inframe5_plus_log_span'] = fit(R, 'inframe_max', 0.05, [[math.log(r['span']) for r in R]])
res['inframe5_plus_log_span_and_n60'] = fit(R, 'inframe_max', 0.05, [[math.log(r['span']) for r in R], [r['n60'] for r in R]])
res['frameshift1_plus_context'] = fit(R, 'fs_max', 0.01, [[math.log(r['span']) for r in R], [r['n60'] for r in R]])
o = res['inframe5_plus_log_span_and_n60']
res['verdict_context'] = 'context explains the excess' if (o['OR'] < 1.5 or o['CI90'][0] <= 1) else 'excess persists with context controlled'
# isolated runs only (span == run length, no other AAT-type units within 60 bp beyond the run)
iso = [r for r in R if r['span'] <= int(r['len_bp']) + 6 and r['n60'] <= int(r['pure_units']) + 1]
res['isolated_runs'] = dict(n_coding=sum(r['class'] == 'C-run' for r in iso), n_noncoding=sum(r['class'] == 'N-run' for r in iso), model=fit(iso, 'inframe_max', 0.05, []) if sum(r['class'] == 'C-run' for r in iso) > 20 else None)
# (ii) rate-matched calibration
DN = json.load(open(dnf))['McDewWhite_rates']['table']
rate = {(t['kind'], t['location'], t['repeat_bin']): t for t in DN}
REG = list(csv.DictReader(open(msf), delimiter='\t'))
rec = collections.defaultdict(list)
for fn in glob.glob(os.path.join(msd, 'chunk_*.tsv')):
    for line in open(fn):
        if line.strip():
            idx, pos, ps, an, ref, alts, acs = line.rstrip('\n').split('\t')
            rec[int(idx)].append((int(pos), ps == '1', int(an), ref, alts.split(',') if alts else [], [int(x) for x in acs.split(',')] if acs else []))
ANMAX = max(r[2] for v in rec.values() for r in v)
L = []
for r in REG:
    s, e = int(r['start']), int(r['end'])
    sites = [x for x in rec.get(int(r['idx']), []) if x[1] and x[2] > 0 and x[0] <= e and x[0] + len(x[3]) - 1 >= s - 1]
    if not sites: continue
    lm = 0.0; snv = 0; an = 0
    for pos, ps, AN, ref, alts, acs in sites:
        an = max(an, AN); tot = 0.0; hl = False
        for a, c in zip(alts, acs):
            if a == '*' or c <= 0 or len(a) == len(ref): continue
            hl = True; tot += c / AN
        snv += not hl; lm = max(lm, tot)
    k = (r['kind'], r['location'], r['repeat_bin'])
    L.append(dict(k=k, y=int(lm >= 0.05), snv=snv / (e - s + 1), an=an / ANMAX))
out = {}
for tk in [('AT-trinucleotide', 'coding', '8-11'), ('AT-trinucleotide', 'coding', '12+')]:
    mu = rate[tk]['rate_per_locus_cycle']
    refs = [k for k, t in rate.items() if t['location'] == 'noncoding' and t['mutations'] > 0 and mu / 2 <= t['rate_per_locus_cycle'] <= mu * 2]
    sub = [x for x in L if x['k'] == tk or x['k'] in refs]
    X = sm.add_constant(np.column_stack([[int(x['k'] == tk) for x in sub], [x['snv'] for x in sub], [x['an'] for x in sub]]))
    m = sm.Logit(np.array([x['y'] for x in sub]), X).fit(disp=0)
    b, se = m.params[1], m.bse[1]; lo, hi = math.exp(b - 1.645 * se), math.exp(b + 1.645 * se)
    v = ('consistent with neutral' if lo >= 0.67 and hi <= 1.5 else 'constrained' if math.exp(b) < 0.67 and m.pvalues[1] < 0.01 else
         'more variable' if math.exp(b) > 1.5 and m.pvalues[1] < 0.01 else 'inconclusive')
    out['/'.join(tk)] = dict(rate=mu, reference_classes=['/'.join(k) + ' (%.2g)' % rate[k]['rate_per_locus_cycle'] for k in refs],
        n=sum(x['k'] == tk for x in sub), n_ref=sum(x['k'] in refs for x in sub),
        pct=round(100 * np.mean([x['y'] for x in sub if x['k'] == tk]), 1), pct_ref=round(100 * np.mean([x['y'] for x in sub if x['k'] in refs]), 1) if refs else None,
        OR=round(math.exp(b), 3), CI90=[round(lo, 3), round(hi, 3)], p=float(m.pvalues[1]), verdict=v)
res['rate_matched'] = out
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1))
