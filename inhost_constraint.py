#!/usr/bin/env python3
"""Step 11.2 - In-host constraint on tract length, from Pf8 field genomes.

Pf8 genomes come from parasites sampled from infected people, so allele frequencies there
integrate selection inside the human host (plus transmission). Question: is tract length
variation (length heterozygosity, any length allele >= 5 %, large deletions/insertions,
deletion vs insertion balance) lower in genes that matter in vivo?

Gene groups (tract-bearing genes only), from two independent screens:
  in vitro : P. falciparum piggyBac MIS (Zhang 2018; essential MIS <= 0.26, dispensable MIS > 0.8)
  in vivo  : P. berghei PlasmoGEM blood-stage phenotype in mice (Bushell 2017), via Pf-Pb RBH
  key contrast: genes dispensable in vitro (MIS > 0.5) but Essential/Slow in vivo (host-
  required) vs genes dispensable in both.
Models control tract length, age rank and SNV density (callability/mutability).
Input: tract_table_step11.tsv from exported_stratification.py. Output: inhost_constraint.json
"""
import csv, json, math, sys, collections
import numpy as np, statsmodels.api as sm
from scipy import stats

rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
out_path = sys.argv[2]
f = lambda x: float(x) if x not in ('', None) else None
T = []
for r in rows:
    if r['age_rank'] == '' or r['len_het'] == '' or f(r['nsite']) in (None, 0.0):
        continue
    T.append(dict(gene=r['gene'], cls=r['cls'], age=int(r['age_rank']), L=int(r['len']),
                  het=f(r['len_het']), maxf=f(r['max_len_f']) or 0, snp=f(r['snp_per_bp']),
                  del_f=f(r['del_f']) or 0, ins_f=f(r['ins_f']) or 0, big_del=f(r['big_del']) or 0,
                  big_ins=f(r['big_ins']) or 0, mis=f(r['mis']), pb=r['pb_pheno'] or None))

def group(t):
    vivo = t['pb'] in ('Essential', 'Slow')
    if t['mis'] is None or t['pb'] in (None, 'Insufficient data'):
        return None
    if t['mis'] > 0.5 and vivo: return 'vitro-dispensable / vivo-required'
    if t['mis'] > 0.5 and t['pb'] == 'Dispensable': return 'dispensable in both'
    if t['mis'] <= 0.26 and vivo: return 'essential in both'
    return 'other combination'

def summ(s):
    return dict(n_tracts=len(s), n_genes=len({t['gene'] for t in s}),
                median_tract_len=float(np.median([t['L'] for t in s])) if s else None,
                median_len_het=round(float(np.median([t['het'] for t in s])), 4) if s else None,
                pct_indel_ge5=round(100*np.mean([t['maxf'] >= 0.05 for t in s]), 1) if s else None,
                mean_del_f=round(float(np.mean([t['del_f'] for t in s])), 4) if s else None,
                mean_ins_f=round(float(np.mean([t['ins_f'] for t in s])), 4) if s else None,
                pct_bigdel_ge5codons=round(100*np.mean([t['big_del'] >= 5 for t in s]), 1) if s else None)

def model(s, yfun, kind, pred, pname):
    X = sm.add_constant(np.column_stack([[pred(t) for t in s], [math.log(t['L']) for t in s],
                                         [t['age'] for t in s], [t['snp'] for t in s]]))
    y = np.array([yfun(t) for t in s], float)
    m = (sm.Logit(y, X).fit(disp=0) if kind == 'logit' else sm.OLS(y, X).fit())
    names = ['const', pname, 'log_len', 'age_rank', 'snp_per_bp']
    return {n: dict(coef=round(float(m.params[i]), 4), p=float(m.pvalues[i]),
                    **({'OR': round(float(np.exp(m.params[i])), 3)} if kind == 'logit' else {}))
            for i, n in enumerate(names)}

res = {'n_tracts_with_pf8': len(T)}
# A. in vitro MIS classes
mis_cls = lambda t: None if t['mis'] is None else ('essential (MIS<=0.26)' if t['mis'] <= 0.26 else ('dispensable (MIS>0.8)' if t['mis'] > 0.8 else 'intermediate'))
res['A_in_vitro'] = {k: summ([t for t in T if mis_cls(t) == k]) for k in ['essential (MIS<=0.26)', 'intermediate', 'dispensable (MIS>0.8)']}
s = [t for t in T if t['mis'] is not None]
res['A_models_MIS_continuous'] = {
    'indel>=5%': model(s, lambda t: t['maxf'] >= 0.05, 'logit', lambda t: t['mis'], 'MIS'),
    'log_len_het': model(s, lambda t: math.log(t['het'] + 0.01), 'ols', lambda t: t['mis'], 'MIS'),
    'bigdel>=5': model(s, lambda t: t['big_del'] >= 5, 'logit', lambda t: t['mis'], 'MIS')}
# B. in vivo P. berghei
pbs = [t for t in T if t['pb'] in ('Essential', 'Slow', 'Dispensable')]
res['B_in_vivo_Pb'] = {k: summ([t for t in pbs if t['pb'] == k]) for k in ['Essential', 'Slow', 'Dispensable']}
res['B_models_vivo_required'] = {
    'indel>=5%': model(pbs, lambda t: t['maxf'] >= 0.05, 'logit', lambda t: int(t['pb'] != 'Dispensable'), 'vivo_required'),
    'log_len_het': model(pbs, lambda t: math.log(t['het'] + 0.01), 'ols', lambda t: int(t['pb'] != 'Dispensable'), 'vivo_required'),
    'bigdel>=5': model(pbs, lambda t: t['big_del'] >= 5, 'logit', lambda t: int(t['pb'] != 'Dispensable'), 'vivo_required'),
    'log_del_f': model(pbs, lambda t: math.log(t['del_f'] + 0.001), 'ols', lambda t: int(t['pb'] != 'Dispensable'), 'vivo_required')}
# C. discordant genes: dispensable in vitro, required in vivo
G = collections.defaultdict(list)
for t in T:
    g = group(t)
    if g: G[g].append(t)
res['C_groups'] = {k: summ(v) for k, v in G.items()}
c = G['vitro-dispensable / vivo-required'] + G['dispensable in both']
res['C_models_vivo_required_among_vitro_dispensable'] = {
    'indel>=5%': model(c, lambda t: t['maxf'] >= 0.05, 'logit', lambda t: int(group(t).startswith('vitro')), 'vivo_required'),
    'log_len_het': model(c, lambda t: math.log(t['het'] + 0.01), 'ols', lambda t: int(group(t).startswith('vitro')), 'vivo_required'),
    'bigdel>=5': model(c, lambda t: t['big_del'] >= 5, 'logit', lambda t: int(group(t).startswith('vitro')), 'vivo_required')}
# D. deletion vs insertion balance overall and by class
def bal(s):
    d = sum(t['del_f'] for t in s); i = sum(t['ins_f'] for t in s)
    nd = sum(t['del_f'] > t['ins_f'] for t in s); ni = sum(t['ins_f'] > t['del_f'] for t in s)
    return dict(del_share_of_indel_freq=round(d/(d+i), 3) if d+i else None, tracts_del_dominant=nd,
                tracts_ins_dominant=ni, sign_test_p=float(stats.binomtest(nd, nd+ni).pvalue) if nd+ni else None)
res['D_deletion_bias'] = {'all': bal(T), 'young (age 0-1)': bal([t for t in T if t['age'] <= 1]),
                          'old (all Laverania)': bal([t for t in T if t['age'] == 5]),
                          'vivo-required': bal([t for t in pbs if t['pb'] != 'Dispensable']),
                          'vivo-dispensable': bal([t for t in pbs if t['pb'] == 'Dispensable']),
                          'exported': bal([t for t in T if t['cls'] == 'exported'])}
json.dump(res, open(out_path, 'w'), indent=1)
print(json.dumps(res, indent=1))
