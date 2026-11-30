#!/usr/bin/env python3
"""Step 12, item 1 (PREREG + amendment 1): neutral baseline for length variation in Pf8.
Usage: neutral_baseline.py <regions_step12.tsv> <pf8_scan dir> <tract_table_step11.tsv> <gene_classes.tsv> <out prefix>
Per region (PASS sites whose REF overlaps [start-1, end]):
  inframe_max  max over sites of the summed frequency of length alleles with change a multiple of 3
  fs_max       same for frameshift (non-multiple-of-3) alleles
  len_max      same for all length alleles
  len_het      sum over sites of 1 - sum(f^2) over length classes
  snv_per_bp   PASS sites with only same-length alleles, per bp of region
  an_frac      max AN at overlapping PASS sites / max AN overall
"""
import csv, glob, json, math, os, sys, collections
import numpy as np, statsmodels.api as sm
from scipy import stats

regf, scand, ttf, gcf, outp = sys.argv[1:6]
REG = list(csv.DictReader(open(regf), delimiter='\t'))
rec = collections.defaultdict(list)
for fn in glob.glob(os.path.join(scand, 'chunk_*.tsv')):
    for line in open(fn):
        if not line.strip():
            continue
        idx, pos, ps, an, ref, alts, acs = line.rstrip('\n').split('\t')
        rec[int(idx)].append((int(pos), ps == '1', int(an), ref, alts.split(',') if alts else [],
                              [int(x) for x in acs.split(',')] if acs else []))
ANMAX = max((r[2] for v in rec.values() for r in v), default=1)

def metrics(r):
    s, e = int(r['start']), int(r['end'])
    sites = [x for x in rec.get(int(r['idx']), []) if x[1] and x[2] > 0 and x[0] <= e and x[0] + len(x[3]) - 1 >= s - 1]
    inf = fs = lm = het = 0.0
    snv = 0
    an = 0
    seen = set()
    for pos, ps, AN, ref, alts, acs in sites:
        key = (pos, ref)
        if key in seen:
            continue
        seen.add(key)
        an = max(an, AN)
        cls = collections.Counter()
        i_ = f_ = 0.0
        haslen = False
        for a, c in zip(alts, acs):
            if a == '*' or c <= 0:
                continue
            d = len(a) - len(ref)
            if d == 0:
                continue
            haslen = True
            fr = c / AN
            cls[d] += fr
            if d % 3 == 0:
                i_ += fr
            else:
                f_ += fr
        if not haslen:
            snv += 1
            continue
        tot = sum(cls.values())
        het += 1 - (max(0.0, 1 - tot) ** 2 + sum(v * v for v in cls.values()))
        inf, fs, lm = max(inf, i_), max(fs, f_), max(lm, tot)
    return dict(nsite=len(seen), inframe_max=inf, fs_max=fs, len_max=lm, len_het=het,
                snv_per_bp=snv / (e - s + 1), an_frac=an / ANMAX)

rows = []
for r in REG:
    m = metrics(r)
    if m['nsite'] == 0:
        m.update(inframe_max=0.0, fs_max=0.0, len_max=0.0, len_het=0.0)
    rows.append({**r, **m})

# annotations for descriptive splits
tt = {r['id']: r for r in csv.DictReader(open(ttf), delimiter='\t')}
gc = {r['gene']: r['class'] for r in csv.DictReader(open(gcf), delimiter='\t')}

def ucat(k):
    k = int(k)
    return min(k, 12)

def fit(sub, ycol, thr, coding_cls, label, lencat):
    y = np.array([int(r[ycol] >= thr) for r in sub])
    x = np.array([int(r['class'] == coding_cls) for r in sub])
    cats = sorted({lencat(r) for r in sub})
    D = [[int(lencat(r) == c) for r in sub] for c in cats[1:]]
    X = sm.add_constant(np.column_stack([x] + D + [[r['snv_per_bp'] for r in sub], [r['an_frac'] for r in sub]]))
    m = sm.Logit(y, X).fit(disp=0, maxiter=300)
    b, se = m.params[1], m.bse[1]
    lo90, hi90 = math.exp(b - 1.645 * se), math.exp(b + 1.645 * se)
    rate = lambda c: round(100 * float(np.mean([yy for yy, xx in zip(y, x) if xx == c])), 1)
    if lo90 >= 0.67 and hi90 <= 1.5:
        verdict = 'equivalent to non-coding (90% CI within 0.67-1.5)'
    elif math.exp(b) < 0.67 and m.pvalues[1] < 0.01:
        verdict = 'coding constrained (OR < 0.67, p < 0.01)'
    elif math.exp(b) > 1.5 and m.pvalues[1] < 0.01:
        verdict = 'coding more variable (OR > 1.5, p < 0.01)'
    else:
        verdict = 'inconclusive'
    return dict(test=label, n_coding=int(x.sum()), n_noncoding=int(len(x) - x.sum()),
                pct_coding=rate(1), pct_noncoding=rate(0), OR=round(math.exp(b), 3),
                CI90=[round(lo90, 3), round(hi90, 3)], CI95=[round(math.exp(b - 1.96 * se), 3), round(math.exp(b + 1.96 * se), 3)],
                p=float(m.pvalues[1]), verdict=verdict)

res = {}
hom = [r for r in rows if r['class'] in ('C-hom', 'N-hom')]
res['positive_control_homopolymer_any_length_ge5'] = fit(hom, 'len_max', 0.05, 'C-hom', 'C-hom vs N-hom', lambda r: min(int(r['len_bp']), 20))
pc = res['positive_control_homopolymer_any_length_ge5']
res['positive_control_passed'] = bool(pc['OR'] < 0.5 and pc['p'] < 0.01)
runs = [r for r in rows if r['class'] in ('C-run', 'N-run')]
res['primary_inframe_ge5'] = fit(runs, 'inframe_max', 0.05, 'C-run', 'C-run vs N-run, in-frame length allele >= 5%', lambda r: ucat(r['pure_units']))
res['secondary_frameshift_ge1'] = fit(runs, 'fs_max', 0.01, 'C-run', 'C-run vs N-run, frameshift allele >= 1%', lambda r: ucat(r['pure_units']))
res['also_inframe_ge1'] = fit(runs, 'inframe_max', 0.01, 'C-run', 'C-run vs N-run, in-frame length allele >= 1%', lambda r: ucat(r['pure_units']))
res['also_homopolymer_frameshift_ge1'] = fit(hom, 'len_max', 0.01, 'C-hom', 'C-hom vs N-hom, any length allele >= 1%', lambda r: min(int(r['len_bp']), 20))

# by run length (descriptive)
byk = {}
for k in range(5, 13):
    c = [r for r in runs if ucat(r['pure_units']) == k]
    byk[str(k) + ('+' if k == 12 else '')] = {cl: dict(n=sum(r['class'] == cl for r in c),
        pct_inframe5=round(100 * np.mean([r['inframe_max'] >= 0.05 for r in c if r['class'] == cl]), 1) if any(r['class'] == cl for r in c) else None,
        pct_fs1=round(100 * np.mean([r['fs_max'] >= 0.01 for r in c if r['class'] == cl]), 1) if any(r['class'] == cl for r in c) else None)
        for cl in ('C-run', 'N-run')}
res['by_units'] = byk

# descriptive splits of coding runs vs all non-coding runs (each against the same N-run reference)
def split(label, pred):
    sub = [r for r in runs if r['class'] == 'N-run' or (r['class'] == 'C-run' and pred(r))]
    if sum(r['class'] == 'C-run' for r in sub) < 20:
        return None
    return fit(sub, 'inframe_max', 0.05, 'C-run', label, lambda r: ucat(r['pure_units']))
AGE = {'Pf only': 'young', 'Pf+Pprf': 'young', 'all Laverania (+clade A)': 'old'}
desc = {}
desc['in_dated_tract_young'] = split('young tracts', lambda r: AGE.get(tt.get(r['tract_id'], {}).get('origin')) == 'young')
desc['in_dated_tract_old'] = split('old tracts', lambda r: AGE.get(tt.get(r['tract_id'], {}).get('origin')) == 'old')
desc['outside_dated_tracts'] = split('coding runs outside dated tracts', lambda r: r['tract_id'] == '')
desc['exported_genes'] = split('exported genes', lambda r: gc.get(r['gene']) == 'exported')
desc['other_genes'] = split('other genes', lambda r: gc.get(r['gene']) == 'other')
pb = {}
for r in tt.values():
    if r['pb_pheno']:
        pb[r['gene']] = r['pb_pheno']
desc['Pb_in_vivo_required'] = split('Pb Essential/Slow', lambda r: pb.get(r['gene']) in ('Essential', 'Slow'))
desc['Pb_in_vivo_dispensable'] = split('Pb Dispensable', lambda r: pb.get(r['gene']) == 'Dispensable')
res['descriptive_splits_inframe_ge5'] = desc
res['n_regions_with_sites'] = dict(collections.Counter(r['class'] for r in rows if r['nsite'] > 0))
res['n_regions'] = dict(collections.Counter(r['class'] for r in rows))
json.dump(res, open(outp + '.json', 'w'), indent=1)
keys = ['idx', 'id', 'class', 'chrom', 'start', 'end', 'len_bp', 'pure_units', 'gene', 'tract_id', 'match_of',
        'nsite', 'inframe_max', 'fs_max', 'len_max', 'len_het', 'snv_per_bp', 'an_frac']
with open(outp + '_regions.tsv', 'w') as f:
    f.write('\t'.join(keys) + '\n')
    for r in rows:
        f.write('\t'.join(f'{r[k]:.4g}' if isinstance(r[k], float) else str(r[k]) for k in keys) + '\n')
print(json.dumps(res, indent=1))
