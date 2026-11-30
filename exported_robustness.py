"""Step 11.1b robustness: LCR class composition by gene class; PEXEL-only set; background N (outside LCRs) as covariate."""
import csv, collections, math, sys, numpy as np, statsmodels.api as sm
from scipy import stats
lcr_path, classes_path, prot_fa, exportome = sys.argv[1:5]
cls = {r['gene']: r for r in csv.DictReader(open(classes_path), delimiter='\t')}
pexel = {r['pf3d7_id'].split('.')[0] for r in csv.DictReader(open(exportome)) if r['pf3d7_id']}
# sequences
seq = {}; h=None
for line in open(prot_fa):
    if line.startswith('>'):
        g = [x.split('=')[1] for x in line.split('|') if x.strip().startswith('gene=')][0].strip()
        tx = [x.split('=')[1] for x in line.split('|') if x.strip().startswith('transcript=')][0].strip()
        h = g if (g not in seq or tx.endswith('.1')) else None
        if h: seq[h] = []
    elif h: seq[h].append(line.strip())
seq = {g: ''.join(s).rstrip('*') for g, s in seq.items()}
lcr = collections.defaultdict(list)
for r in csv.DictReader(open(lcr_path), delimiter='\t'):
    lcr[r['gene']].append(r)
out = {}
# 1. LCR classes per gene class: % genes with >=1 LCR of each class, residues per kaa
tab = {}
for c in ['exported', 'surface', 'other']:
    gs = [g for g in cls if cls[g]['class'] == c]
    L = sum(len(seq.get(g, '')) for g in gs)
    row = {}
    for k in ['N-rich', 'N-run', 'charged-KED', 'mixed', 'Q-rich', 'GS-rich']:
        has = sum(any(t['tract_class'] == k for t in lcr[g]) for g in gs)
        res = sum(int(t['length']) for g in gs for t in lcr[g] if t['tract_class'] == k)
        row[k] = (round(100*has/len(gs),1), round(1000*res/L,1))
    tab[c] = row
print('LCR class: (% genes with >=1, LCR residues per 1000 aa)')
for c, r in tab.items(): print(c, r)
# 2. background N outside LCR intervals
def bgN(g):
    s = seq.get(g, '')
    mask = [False]*len(s)
    for t in lcr[g]:
        for i in range(int(t['start'])-1, min(len(s), int(t['end']))): mask[i] = True
    kept = [a for a, m in zip(s, mask) if not m]
    return kept.count('N')/max(1, len(kept))
gs = [g for g in cls if cls[g]['class'] in ('exported','other') and cls[g]['dist_to_chrom_end_kb'] not in ('None','')]
y = np.array([int(int(cls[g]['n_Nrich_tracts'])>0) for g in gs])
def fit(expvec, label):
    X = sm.add_constant(np.column_stack([expvec, [math.log(int(cls[g]['length'])) for g in gs],
        [int(float(cls[g]['dist_to_chrom_end_kb'])<150) for g in gs], [bgN(g) for g in gs]]))
    m = sm.Logit(y, X).fit(disp=0)
    print(label, 'OR exported %.3f p %.2g | bgN coef %.1f p %.2g' % (np.exp(m.params[1]), m.pvalues[1], m.params[4], m.pvalues[4]))
fit([int(cls[g]['class']=='exported') for g in gs], 'all exported, +loglen+subtel+background N:')
print('median background N: exported %.3f other %.3f' % (np.median([bgN(g) for g in gs if cls[g]['class']=='exported']), np.median([bgN(g) for g in gs if cls[g]['class']=='other'])))
# PEXEL-only definition (exportome survey list), others = 'other'
pg = [g for g in gs if g in pexel or cls[g]['class']=='other']
a = sum(int(cls[g]['n_Nrich_tracts'])>0 for g in pg if g in pexel); n1 = sum(g in pexel for g in pg)
b = sum(int(cls[g]['n_Nrich_tracts'])>0 for g in pg if g not in pexel); n2 = len(pg)-n1
o, p = stats.fisher_exact([[a, n1-a],[b, n2-b]])
print('PEXEL list only: %d/%d (%.1f%%) vs other %d/%d (%.1f%%), OR %.3f p %.2g' % (a, n1, 100*a/n1, b, n2, 100*b/n2, o, p))
# annotation-only exported (PNEPs/families without PEXEL call)
an = [g for g in gs if cls[g]['source']=='annot (PNEP/family)']
a2 = sum(int(cls[g]['n_Nrich_tracts'])>0 for g in an)
print('annotation-only exported: %d/%d (%.1f%%)' % (a2, len(an), 100*a2/len(an)))
# length-matched comparison: other genes sampled in exported length deciles
rng = np.random.default_rng(1)
ex = [g for g in gs if cls[g]['class']=='exported']; ot = [g for g in gs if cls[g]['class']=='other']
Lo = np.array([int(cls[g]['length']) for g in ot]); qs = np.quantile([int(cls[g]['length']) for g in ex], np.linspace(0,1,11))
fr = []
for rep in range(200):
    pick = []
    for i in range(10):
        lo, hi = qs[i], qs[i+1]
        nx = sum(lo <= int(cls[g]['length']) <= hi for g in ex)
        pool = [ot[j] for j in np.where((Lo>=lo)&(Lo<=hi))[0]]
        pick += list(rng.choice(pool, nx, replace=True))
    fr.append(np.mean([int(cls[g]['n_Nrich_tracts'])>0 for g in pick]))
print('length-matched other genes: %.1f%% (95%% %.1f-%.1f) vs exported %.1f%%' % (100*np.mean(fr), 100*np.quantile(fr,.025), 100*np.quantile(fr,.975), 100*np.mean([int(cls[g]['n_Nrich_tracts'])>0 for g in ex])))
