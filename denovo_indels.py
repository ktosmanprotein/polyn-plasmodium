#!/usr/bin/env python3
"""Step 12, item 4a: de novo indels from P. falciparum mutation-accumulation (MA) experiments and the poly-N tracts.
Sources (public supplementary tables):
  Hamilton et al. 2017 NAR (doi:10.1093/nar/gkw1259) Table S6: 164 de novo indels, 3D7 clone tree;
     genome-wide indel rate 21.1e-10 per bp per erythrocytic life cycle (ELC).
  McDew-White et al. 2019 GBE (doi:10.1093/gbe/evz140) Table S6: 123,722 3D7 microsatellite loci (period, repeat number,
     location); Table S10: microsatellite indels in 3D7 MA lines; overall rate 4.43e-7 per locus per cycle.
Usage: denovo_indels.py <Hamilton Supp_Tables.xlsx> <McDew-White tables.xlsx> <tract_regions.json> <regions_step12.tsv> <genome pkl> <out.json>
"""
import sys, json, csv, math, pickle, collections, bisect
import numpy as np
import openpyxl
from scipy import stats

hamf, mcdf, trf, regf, genf, outp = sys.argv[1:7]
seq = pickle.load(open(genf, 'rb'))
GENOME_BP = sum(len(s) for s in seq.values())

def chrom(c):
    c = str(c)
    return c if c.endswith('_v3') else c + '_v3'

# ---- de novo indels ----
ham = []
for r in list(openpyxl.load_workbook(hamf, read_only=True, data_only=True)['Table S6'].iter_rows(values_only=True))[1:]:
    if r[0] and r[2] and isinstance(r[3], (int, float)):
        ham.append(dict(src='Hamilton2017', chrom=chrom(r[2]), pos=int(r[3]), ref=str(r[4]), alt=str(r[5]), sample=r[1]))
mw_rows = list(openpyxl.load_workbook(mcdf, read_only=True, data_only=True)['Table S10'].iter_rows(values_only=True))
mw = []
for r in mw_rows[2:]:
    if r[1] and isinstance(r[2], (int, float)):
        n_mut = int(r[13]) if isinstance(r[13], (int, float)) else 1
        for k in range(n_mut):   # independent mutation events in different MA lines
            mw.append(dict(src='McDewWhite2019', chrom=chrom(r[1]), pos=int(r[2]), ref=str(r[3]), alt=str(r[4]),
                           locus=r[0], motif=r[6], repeat_no=r[7], loc=r[16]))
print('de novo indels: Hamilton %d, McDew-White %d events' % (len(ham), len(mw)))

# ---- intervals ----
TR = json.load(open(trf))
tract_iv = collections.defaultdict(list)
for t in TR:
    tract_iv[t['chrom']].append((t['start'], t['end'], t['id'], t['origin']))
for c in tract_iv:
    tract_iv[c].sort()
TRACT_BP = sum(t['end'] - t['start'] + 1 for t in TR)
REG = list(csv.DictReader(open(regf), delimiter='\t'))
reg_iv = collections.defaultdict(list)
for r in REG:
    reg_iv[r['chrom']].append((int(r['start']), int(r['end']), r['class'], int(r['pure_units']) if r['class'] in ('C-run', 'N-run') else int(r['len_bp'])))
for c in reg_iv:
    reg_iv[c].sort()

def hit(iv, c, a, b):
    out = []
    for s, e, *rest in iv.get(c, []):
        if s - 1 <= b and e >= a:
            out.append((s, e, *rest))
        if s > b + 1:
            break
    return out

def span(d):
    # indel REF span (VCF: first base is anchor)
    return d['pos'], d['pos'] + max(len(d['ref']), 1)

res = {'genome_bp': GENOME_BP, 'tract_bp': TRACT_BP, 'n_tracts': len(TR)}
for name, D in [('Hamilton2017', ham), ('McDewWhite2019', mw), ('combined', ham + mw)]:
    nt = 0
    by_age = collections.Counter()
    inframe = 0
    classes = collections.Counter()
    for d in D:
        a, b = span(d)
        h = hit(tract_iv, d['chrom'], a, b)
        if h:
            nt += 1
            by_age[h[0][3]] += 1
            inframe += int((len(d['alt']) - len(d['ref'])) % 3 == 0)
        for s, e, cl, k in hit(reg_iv, d['chrom'], a, b):
            classes[cl] += 1
    exp = len(D) * TRACT_BP / GENOME_BP
    p = stats.binomtest(nt, len(D), TRACT_BP / GENOME_BP).pvalue if D else None
    res[name] = dict(n_indels=len(D), in_dated_tracts=nt, expected_if_uniform=round(exp, 2),
                     enrichment=round(nt / exp, 2) if exp else None, binom_p=float(p) if p is not None else None,
                     in_tract_inframe=inframe, in_tract_by_origin=dict(by_age), hits_by_region_class=dict(classes))

# ---- absolute per-tract rate from Hamilton exposure ----
H_RATE = 21.1e-10
ELC_TOTAL = len(ham) / (H_RATE * GENOME_BP)       # summed ELC across subclones implied by the published rate
nt = res['Hamilton2017']['in_dated_tracts']
res['Hamilton_exposure'] = dict(summed_ELC_implied=round(ELC_TOTAL, 1),
    per_tract_bp_rate=(nt / (TRACT_BP * ELC_TOTAL)) if nt else 0,
    per_tract_bp_rate_95CI=[stats.chi2.ppf(0.025, 2 * nt) / 2 / (TRACT_BP * ELC_TOTAL) if nt else 0,
                            stats.chi2.ppf(0.975, 2 * nt + 2) / 2 / (TRACT_BP * ELC_TOTAL)],
    genome_rate=H_RATE)
mean_tract_bp = TRACT_BP / len(TR)
res['Hamilton_exposure']['per_tract_rate_per_ELC'] = res['Hamilton_exposure']['per_tract_bp_rate'] * mean_tract_bp

# ---- McDew-White per-locus rates by period, repeat number and location ----
loci = list(openpyxl.load_workbook(mcdf, read_only=True, data_only=True)['Table S6'].iter_rows(values_only=True))[2:]
MW_RATE = 4.43e-7
loc_count = collections.Counter()
key_of = {}
for r in loci:
    if not r[0]:
        continue
    per = int(r[3])
    unit = str(r[8]).strip().upper()
    rn = float(r[4])
    loc = str(r[10]).strip()
    at3 = per == 3 and set(unit) <= {'A', 'T'}
    kind = {1: 'homopolymer', 2: 'dinucleotide'}.get(per, 'AT-trinucleotide' if at3 else ('trinucleotide-other' if per == 3 else 'period4+'))
    rbin = '<5' if rn < 5 else ('5-7' if rn < 8 else ('8-11' if rn < 12 else '12+'))
    k = (kind, 'coding' if loc == 'CDS' else 'noncoding', rbin)
    loc_count[k] += 1
    key_of[str(r[5]).strip()] = k
n_loci = sum(loc_count.values())
E_MW = len(mw) / (MW_RATE * n_loci)   # summed cycles per locus implied
mut_count = collections.Counter(key_of.get(str(d['locus']).strip()) for d in mw)
tab = []
for k in sorted(loc_count):
    m = mut_count.get(k, 0)
    n = loc_count[k]
    lo = stats.chi2.ppf(0.025, 2 * m) / 2 if m else 0.0
    hi = stats.chi2.ppf(0.975, 2 * m + 2) / 2
    tab.append(dict(kind=k[0], location=k[1], repeat_bin=k[2], loci=n, mutations=m,
                    rate_per_locus_cycle=m / (n * E_MW), CI95=[lo / (n * E_MW), hi / (n * E_MW)]))
res['McDewWhite_rates'] = dict(summed_cycles_implied=round(E_MW, 1), unassigned_mutations=mut_count.get(None, 0), table=tab)
# fold change AT-trinucleotide (all locations) from <5 to >=8 units
def pooled(kind, bins):
    m = sum(t['mutations'] for t in tab if t['kind'] == kind and t['repeat_bin'] in bins)
    n = sum(t['loci'] for t in tab if t['kind'] == kind and t['repeat_bin'] in bins)
    return m, n
for kind in ['AT-trinucleotide', 'dinucleotide', 'homopolymer']:
    m1, n1 = pooled(kind, ['<5'])
    m2, n2 = pooled(kind, ['8-11', '12+'])
    res.setdefault('fold_long_vs_short', {})[kind] = dict(short=[m1, n1], long=[m2, n2],
        fold=round((m2 / n2) / (m1 / n1), 1) if m1 and n2 else None,
        poisson_p=float(stats.binomtest(m2, m1 + m2, n2 / (n1 + n2)).pvalue) if (m1 + m2) else None)
json.dump(res, open(outp, 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in res.items() if k != 'McDewWhite_rates'}, indent=1, default=float))
for t in tab:
    if t['mutations'] or t['kind'] == 'AT-trinucleotide':
        print(t['kind'], t['location'], t['repeat_bin'], t['loci'], t['mutations'], '%.2e' % t['rate_per_locus_cycle'])
