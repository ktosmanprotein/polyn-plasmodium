#!/usr/bin/env python3
"""Step 12, item 4b' (PREREG amendment 2): mutation-rate-calibrated neutral test.
Usage: calibrated_neutral.py <ms_regions.tsv> <pf8_scan_ms dir> <denovo_indels.json> <out prefix>"""
import csv, glob, json, math, os, sys, collections
import numpy as np, statsmodels.api as sm
regf, scand, dnf, outp = sys.argv[1:5]
sys.argv = [sys.argv[0]]
REG = list(csv.DictReader(open(regf), delimiter='\t'))
rec = collections.defaultdict(list)
for fn in glob.glob(os.path.join(scand, 'chunk_*.tsv')):
    for line in open(fn):
        if line.strip():
            idx, pos, ps, an, ref, alts, acs = line.rstrip('\n').split('\t')
            rec[int(idx)].append((int(pos), ps == '1', int(an), ref, alts.split(',') if alts else [], [int(x) for x in acs.split(',')] if acs else []))
ANMAX = max(r[2] for v in rec.values() for r in v)
DN = json.load(open(dnf))['McDewWhite_rates']['table']
rate = {}
for t in DN:
    k = (t['kind'], t['location'], t['repeat_bin'])
    rate[k] = (t['rate_per_locus_cycle'], t['mutations'], t['CI95'][1])
rows = []
for r in REG:
    s, e = int(r['start']), int(r['end'])
    sites = [x for x in rec.get(int(r['idx']), []) if x[1] and x[2] > 0 and x[0] <= e and x[0] + len(x[3]) - 1 >= s - 1]
    lm = 0.0; snv = 0; an = 0; inf = 0.0; fs = 0.0
    for pos, ps, AN, ref, alts, acs in sites:
        an = max(an, AN)
        tot = i_ = f_ = 0.0; haslen = False
        for a, c in zip(alts, acs):
            if a == '*' or c <= 0: continue
            d = len(a) - len(ref)
            if d == 0: continue
            haslen = True; tot += c / AN
            if d % 3 == 0: i_ += c / AN
            else: f_ += c / AN
        if not haslen: snv += 1
        lm = max(lm, tot); inf = max(inf, i_); fs = max(fs, f_)
    k = (r['kind'], r['location'], r['repeat_bin'])
    mu, m, up = rate.get(k, (None, 0, None))
    rows.append(dict(kind=r['kind'], loc=r['location'], rbin=r['repeat_bin'], nsite=len(sites), y=int(lm >= 0.05), yin=int(inf >= 0.05),
                     snv=snv / (e - s + 1), an=an / ANMAX, mu=mu if m > 0 else up, measured=m > 0))
# calibration on non-coding classes with measured rates
cal = [x for x in rows if x['loc'] == 'noncoding' and x['measured'] and x['nsite'] > 0]
X = lambda s: sm.add_constant(np.column_stack([[math.log10(x['mu']) for x in s], [x['snv'] for x in s], [x['an'] for x in s]]), has_constant='add')
m = sm.Logit(np.array([x['y'] for x in cal]), X(cal)).fit(disp=0)
res = {'calibration_n': len(cal), 'calibration_coef_log10mu': float(m.params[1]), 'calibration_p': float(m.pvalues[1])}
# class summary
summ = []
for k in sorted({(x['kind'], x['loc'], x['rbin']) for x in rows}):
    s = [x for x in rows if (x['kind'], x['loc'], x['rbin']) == k and x['nsite'] > 0]
    if not s: continue
    pred = m.predict(X(s)) if s[0]['mu'] else None
    summ.append(dict(kind=k[0], location=k[1], repeat_bin=k[2], n=len(s), mu=s[0]['mu'], measured=s[0]['measured'],
                     pct_len5=round(100 * np.mean([x['y'] for x in s]), 1),
                     pct_predicted=round(100 * float(np.mean(pred)), 1) if pred is not None else None))
res['classes'] = summ
# test: coding AT-trinucleotide classes with measured rates, offset model
def test(sel, label):
    s = [x for x in rows if sel(x) and x['nsite'] > 0]
    off = np.log(np.clip(m.predict(X(s)), 1e-6, 1 - 1e-6) / (1 - np.clip(m.predict(X(s)), 1e-6, 1 - 1e-6)))
    g = sm.GLM(np.array([x['y'] for x in s]), np.ones((len(s), 1)), family=sm.families.Binomial(), offset=off).fit()
    b, se = g.params[0], g.bse[0]
    lo, hi = math.exp(b - 1.645 * se), math.exp(b + 1.645 * se)
    v = ('consistent with neutral' if lo >= 0.67 and hi <= 1.5 else
         'constrained relative to neutral' if math.exp(b) < 0.67 and g.pvalues[0] < 0.01 else
         'more variable than neutral calibration' if math.exp(b) > 1.5 and g.pvalues[0] < 0.01 else 'inconclusive')
    return dict(test=label, n=len(s), obs_pct=round(100 * np.mean([x['y'] for x in s]), 1), pred_pct=round(100 * float(np.mean(m.predict(X(s)))), 1),
                obs_over_pred_OR=round(math.exp(b), 3), CI90=[round(lo, 3), round(hi, 3)], p=float(g.pvalues[0]), verdict=v)
res['primary_coding_AAT_8plus'] = test(lambda x: x['kind'] == 'AT-trinucleotide' and x['loc'] == 'coding' and x['rbin'] in ('8-11', '12+'), 'coding AT-trinucleotide, 8+ units')
res['coding_AAT_8_11'] = test(lambda x: x['kind'] == 'AT-trinucleotide' and x['loc'] == 'coding' and x['rbin'] == '8-11', 'coding AT-trinucleotide 8-11')
res['coding_AAT_12plus'] = test(lambda x: x['kind'] == 'AT-trinucleotide' and x['loc'] == 'coding' and x['rbin'] == '12+', 'coding AT-trinucleotide 12+')
res['check_noncoding_dinuc_12plus'] = test(lambda x: x['kind'] == 'dinucleotide' and x['loc'] == 'noncoding' and x['rbin'] == '12+', 'calibration self-check: non-coding (AT)n 12+')
res['coding_homopolymer_8_11'] = test(lambda x: x['kind'] == 'homopolymer' and x['loc'] == 'coding' and x['rbin'] == '8-11', 'coding homopolymer 8-11 (frameshift-only changes)')
json.dump(res, open(outp + '.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'classes'}, indent=1))
for c in summ: print(c)
