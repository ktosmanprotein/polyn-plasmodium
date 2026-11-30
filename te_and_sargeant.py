#!/usr/bin/env python3
"""Step 12, amendment 4: (3a substitute) translational efficiency vs poly-N tracts (Caro et al. 2014), and the Sargeant et al. 2006 exportome benchmark.
Usage: te_and_sargeant.py <pf3d7_previous_ids.tsv> <Caro elife04106s002.xlsx> <Sargeant xls> <gene_classes.tsv> <pfalciparum_tracts.tsv> <out.json>"""
import sys, csv, json, math, re, collections
import numpy as np, openpyxl, xlrd, statsmodels.api as sm
from scipy import stats
prevf, carof, sargf, gcf, lcrf, outp = sys.argv[1:7]
NRES = collections.Counter()
for r in csv.DictReader(open(lcrf), delimiter='\t'):
    if r['tract_class'] == 'N-rich':
        NRES[r['gene']] += int(r['length'])
old2new = {}
amb = set()
for r in csv.DictReader(open(prevf), delimiter='\t'):
    for o in re.sub(r'^Previous IDs:\s*', '', r['Previous ID(s)'] or '').split(';'):
        o = o.strip().lower()
        if not o or o == 'n/a':
            continue
        if o in old2new and old2new[o] != r['Gene ID']:
            amb.add(o)
        old2new[o] = r['Gene ID']
for o in amb:
    old2new.pop(o, None)
G = {r['gene']: r for r in csv.DictReader(open(gcf), delimiter='\t')}
res = {'previous_id_entries': len(old2new), 'ambiguous_dropped': len(amb)}

# ---- Caro TE ----
ws = openpyxl.load_workbook(carof, read_only=True, data_only=True).worksheets[0]
rows = list(ws.iter_rows(values_only=True))
hdr = list(rows[2])
stages = ['Ring', 'Early troph.', 'Late troph.', 'Schizont', 'Merozoite']
def col(name):
    return hdr.index(name)
te_cols = [i for i, h in enumerate(hdr) if h and 'TE' in str(h)]
mr_cols = [i for i, h in enumerate(hdr) if h and 'mRNArpkM' in str(h)]
res['TE_columns'] = [hdr[i] for i in te_cols]; res['mRNA_columns'] = [hdr[i] for i in mr_cols]
data = {}
unm = 0
for r in rows[3:]:
    if not r[0]:
        continue
    g = old2new.get(str(r[0]).strip().lower())
    if not g:
        unm += 1; continue
    def f(x):
        try:
            v = float(x); return v if math.isfinite(v) else None
        except (TypeError, ValueError):
            return None
    te = [f(r[i]) for i in te_cols]; mr = [f(r[i]) for i in mr_cols]
    data[g] = (te, mr)
res['caro_genes_mapped'] = len(data); res['caro_genes_unmapped'] = unm
def resid(y, X):
    ry = stats.rankdata(y); RX = np.column_stack([stats.rankdata(x) for x in X])
    b = np.linalg.lstsq(np.column_stack([np.ones(len(ry)), RX]), ry, rcond=None)[0]
    return ry - np.column_stack([np.ones(len(ry)), RX]) @ b
out = {}
for si in range(len(te_cols) + 1):
    lab = 'mean_across_stages' if si == len(te_cols) else str(hdr[te_cols[si]])
    gs, te, fr, has, L, M = [], [], [], [], [], []
    for g, (t, m) in data.items():
        if g not in G:
            continue
        if si == len(te_cols):
            tv = [x for x in t if x is not None]; mv = [x for x in m if x is not None and x > 0]
            if len(tv) < 3 or not mv: continue
            tt, mm = float(np.mean(tv)), float(np.mean(np.log2(mv)))
        else:
            if t[si] is None or m[min(si, len(m) - 1)] in (None, 0): continue
            tt = t[si]; mm = math.log2(m[min(si, len(m) - 1)]) if m[min(si, len(m) - 1)] > 0 else None
            if mm is None: continue
        gr = G[g]
        n = int(gr['n_Nrich_tracts'])
        gs.append(g); te.append(tt); has.append(int(n > 0)); L.append(math.log(int(gr['length']))); M.append(mm)
        fr.append(0.0)
    # tract fraction: residues in N-rich LCRs / length (from gene_classes we only have counts; use counts per kaa as fraction proxy)
    fr = [NRES[g] / int(G[g]['length']) for g in gs]
    rp, pp = stats.spearmanr(resid(te, [L, M]), resid(fr, [L, M]))
    X = sm.add_constant(np.column_stack([has, L, M]))
    m_ = sm.OLS(np.array(te), X).fit()
    out[lab] = dict(n=len(gs), partial_rho_TE_vs_tract_fraction=round(float(rp), 3), p=float(pp),
                    TE_diff_tract_vs_none=round(float(m_.params[1]), 3), p_diff=float(m_.pvalues[1]),
                    median_TE_tract=round(float(np.median([t for t, h in zip(te, has) if h])), 3),
                    median_TE_none=round(float(np.median([t for t, h in zip(te, has) if not h])), 3))
res['TE'] = out
mm = out['mean_across_stages']
res['verdict_3a_substitute'] = ('sponge prediction met' if mm['partial_rho_TE_vs_tract_fraction'] > 0.1 and mm['p'] < 0.01 and mm['TE_diff_tract_vs_none'] > 0 and mm['p_diff'] < 0.01
                                else 'sponge prediction not met')
# ---- Sargeant ----
b = xlrd.open_workbook(sargf); sh = b.sheets()[0]
sg = set(); sun = []
for i in range(1, sh.nrows):
    o = str(sh.row_values(i)[0]).strip()
    if not o: continue
    g = old2new.get(o.lower())
    if g: sg.add(g)
    else: sun.append(o)
ours = {g for g, r in G.items() if r['class'] == 'exported'}
has = lambda g: int(G[g]['n_Nrich_tracts']) > 0
sgG = [g for g in sg if g in G]
other = [g for g in G if g not in sg and G[g]['class'] == 'other']
a = sum(map(has, sgG)); c = sum(map(has, other))
o_, p_ = stats.fisher_exact([[a, len(sgG) - a], [c, len(other) - c]])
res['Sargeant'] = dict(listed=sh.nrows - 1, mapped=len(sg), unmapped=len(sun), unmapped_examples=sun[:10],
                       overlap_with_our_exported=len(sg & ours), pct_of_Sargeant_in_ours=round(100 * len(sg & ours) / max(1, len(sg)), 1),
                       pct_of_ours_in_Sargeant=round(100 * len(sg & ours) / len(ours), 1),
                       pct_Sargeant_with_Nrich=round(100 * a / len(sgG), 1), pct_other_with_Nrich=round(100 * c / len(other), 1),
                       OR=round(float(o_), 3), p=float(p_),
                       pct_Sargeant_not_in_ours_with_Nrich=round(100 * np.mean([has(g) for g in sgG if g not in ours]), 1) if any(g not in ours for g in sgG) else None,
                       n_Sargeant_not_in_ours=sum(g not in ours for g in sgG))
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1))
