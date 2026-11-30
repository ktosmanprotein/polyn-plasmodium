#!/usr/bin/env python3
"""Step 11.1 - Are poly-N tracts in exported (host-facing) proteins different?

Revision analysis 1 for the eLife resubmission. Splits P. falciparum genes into
  exported      PEXEL proteins from the exportome survey (Exportome/data/pf_exportome_final.csv,
                394 proteins, PEXEL RxLxE/Q/D at 15-100 + hydrophobic N-terminal stretch)
                UNION PEXEL-negative exported proteins (PNEPs) and exported families named
                in the PlasmoDB product description (PfEMP1, rifin, stevor, SURFIN, Pfmc-2TM,
                PHIST, FIKK, 'Plasmodium exported protein', SBP1, MAHRP, REX, KAHRP, RESA ...)
  surface       merozoite / sporozoite surface and invasion antigens (secreted, host-exposed,
                not exported into the red cell) - a second host-facing class
  other         everything else
and asks, gene- and tract-level:
  1. enrichment: is an N-rich tract more/less common in exported genes (length, N content
     and subtelomeric position controlled)?
  2. age: origin-class distribution of tracts (Pf-only ... all Laverania)
  3. codon purity: AAT share, and within-tract codon divergence vs Pprf / Pr
  4. population length variation in Pf8 (field samples from infected people): length
     heterozygosity, any indel >= 5 %, deletion vs insertion allele frequency, frameshift alleles
  5. essentiality context: piggyBac MIS (in vitro) and P. berghei PlasmoGEM phenotype (in vivo,
     mouse blood stage) for the tract-bearing genes in each class
Inputs are passed as arguments; outputs: exported_stratification.json, gene_classes.tsv,
tract_table_step11.tsv.
"""
import argparse, csv, json, math, re, collections
import numpy as np
from scipy import stats
import statsmodels.api as sm

AGE = ['Pf only', 'Pf+Pprf', '+Pr', '+Pbilc', 'clade B (+Pblac)', 'all Laverania (+clade A)']
RANK = {a: i for i, a in enumerate(AGE)}
YOUNG = set(AGE[:2])
OLD = {AGE[5]}

EXPORT_RX = re.compile(
    r"PfEMP1|erythrocyte membrane protein 1|\brifin\b|\bstevor\b|SURFIN|Pfmc-2TM|PHIST|FIKK|"
    r"Plasmodium exported protein|exported protein family|trophozoite exported|small exported membrane|"
    r"skeleton-binding protein 1|membrane associated histidine-rich|ring-exported protein|"
    r"knob-associated|knob associated|ring-infected erythrocyte surface|RESA|"
    r"erythrocyte membrane-associated antigen|histidine-rich protein (II|III)|GEXP|"
    r"glycophorin binding|mature parasite-infected erythrocyte surface antigen|MESA|"
    r"erythrocyte membrane protein 3|Maurer's cleft", re.I)
NOT_EXPORT_RX = re.compile(r"nuclear export|nucleus export|re-exporter|export factor|export mediator|"
                           r"exportin|mRNA export", re.I)
SURFACE_RX = re.compile(
    r"merozoite surface protein|MSP7-like|MSA180|erythrocyte binding antigen|\bEBA-?\d|"
    r"reticulocyte binding protein|\bRh\d|apical membrane antigen|rhoptry-associated|rhoptry neck|"
    r"circumsporozoite|thrombospondin-related anonymous|serine repeat antigen|SERA|"
    r"merozoite TRAP|MTRAP|S-antigen|glutamate-rich protein|GLURP|cysteine-rich protective antigen|"
    r"6-cysteine|Pfs\d|liver stage antigen|sporozoite surface|merozoite-associated", re.I)


def rd(p, delim='\t'):
    with open(p, newline='') as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def read_proteome(path):
    """primary isoform (-p1 of .1 transcript, else first) per gene: seq, product, chrom, start, end"""
    out = {}
    h = None
    seq = []

    def flush():
        if h is None:
            return
        f = dict(kv.split('=', 1) for kv in (x.strip() for x in h[1:].split('|')[1:]) if '=' in kv)
        g = f.get('gene')
        if not g or 'pseudo' in f.get('SO', '').lower():
            return
        tx = f.get('transcript', '')
        loc = re.match(r"(\S+):(\d+)-(\d+)\(([+-])\)", f.get('location', ''))
        rec = dict(seq=''.join(seq).rstrip('*'), product=f.get('gene_product', ''),
                   chrom=loc.group(1) if loc else None,
                   start=int(loc.group(2)) if loc else None, end=int(loc.group(3)) if loc else None)
        if g not in out or tx.endswith('.1'):
            out[g] = rec

    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                flush()
                h, seq = line.strip(), []
            else:
                seq.append(line.strip())
    flush()
    return out


def fisher(a, b, c, d):
    o, p = stats.fisher_exact([[a, b], [c, d]])
    return dict(table=[[a, b], [c, d]], OR=round(float(o), 3) if np.isfinite(o) else None, p=float(p))


def logit(y, X, names):
    X = sm.add_constant(np.column_stack(X))
    try:
        m = sm.Logit(np.asarray(y, float), X).fit(disp=0, maxiter=200)
    except Exception as e:  # perfect separation etc.
        return {'error': str(e)}
    return {n: dict(coef=round(float(m.params[i]), 4), OR=round(float(np.exp(m.params[i])), 3),
                    p=float(m.pvalues[i])) for i, n in enumerate(['const'] + names)}


def ols(y, X, names):
    X = sm.add_constant(np.column_stack(X))
    m = sm.OLS(np.asarray(y, float), X).fit()
    return {n: dict(coef=round(float(m.params[i]), 4), p=float(m.pvalues[i]))
            for i, n in enumerate(['const'] + names)}


def mwu(a, b):
    a = [x for x in a if x is not None and np.isfinite(x)]
    b = [x for x in b if x is not None and np.isfinite(x)]
    if len(a) < 3 or len(b) < 3:
        return None
    return float(stats.mannwhitneyu(a, b).pvalue)


def med(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return round(float(np.median(v)), 4) if v else None


def mean(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return round(float(np.mean(v)), 4) if v else None


def site_alleles(recs, s, e):
    """per tract: deletion / insertion allele frequency sums at the PASS site with most indel
    signal, frameshift allele frequency, largest deletion/insertion (codons) at >= 1 %"""
    best = None
    for pos, ps, an, ref, alts, acs in recs:
        if not ps or an <= 0 or pos > e or pos + len(ref) - 1 < s - 1:
            continue
        dl = ins = fs = 0.0
        big_del = big_ins = 0
        for a, c in zip(alts, acs):
            if a == '*' or c <= 0 or len(a) == len(ref):
                continue
            f = c / an
            d = len(a) - len(ref)
            if d < 0:
                dl += f
                if f >= 0.01:
                    big_del = max(big_del, -d // 3)
            else:
                ins += f
                if f >= 0.01:
                    big_ins = max(big_ins, d // 3)
            if d % 3:
                fs += f
        tot = dl + ins
        if best is None or tot > best['indel_f']:
            best = dict(indel_f=tot, del_f=dl, ins_f=ins, fs_f=fs, big_del=big_del, big_ins=big_ins)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--proteome', required=True)
    ap.add_argument('--exportome', required=True, help='Exportome/data/pf_exportome_final.csv')
    ap.add_argument('--lcr-tracts', required=True, help='results/tracts/pfalciparum_tracts.tsv')
    ap.add_argument('--dating', required=True, help='results/step6/pf_tract_dating.tsv')
    ap.add_argument('--regions', required=True, help='results/step7/tract_regions.json')
    ap.add_argument('--popvar', required=True, help='results/step7/pop_length_variation_from_table.tsv')
    ap.add_argument('--variants', required=True, help='results/step7/pf8_tract_variants_dedup.tsv')
    ap.add_argument('--codon-pprf', required=True)
    ap.add_argument('--codon-pr', required=True)
    ap.add_argument('--pf-annot', required=True, help='PlasmoDB Pfalciparum_3D7.tsv (MIS, Pb phenotype not here)')
    ap.add_argument('--pb-annot', required=True, help='PlasmoDB Pberghei_ANKA.tsv (PlasmoGEM phenotype)')
    ap.add_argument('--rbh-pb', default=None, help='optional Pf->Pb RBH m8')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    prot = read_proteome(a.proteome)
    genes = sorted(prot)

    # chromosome ends from gene coordinates -> distance of each gene to nearest end
    cmax = collections.defaultdict(int)
    for g in genes:
        if prot[g]['chrom']:
            cmax[prot[g]['chrom']] = max(cmax[prot[g]['chrom']], prot[g]['end'])
    for g in genes:
        p = prot[g]
        p['tel_kb'] = (min(p['start'], cmax[p['chrom']] - p['end']) / 1000) if p['chrom'] else None
        p['len'] = len(p['seq'])
        p['nfrac'] = p['seq'].count('N') / max(1, len(p['seq']))

    pexel = {r['pf3d7_id'].split('.')[0] for r in rd(a.exportome, ',') if r['pf3d7_id']}
    cls = {}
    src = {}
    for g in genes:
        prodn = prot[g]['product']
        ann_exp = bool(EXPORT_RX.search(prodn)) and not NOT_EXPORT_RX.search(prodn)
        if g in pexel or ann_exp:
            cls[g] = 'exported'
            src[g] = 'PEXEL+annot' if (g in pexel and ann_exp) else ('PEXEL' if g in pexel else 'annot (PNEP/family)')
        elif SURFACE_RX.search(prodn):
            cls[g] = 'surface'
            src[g] = 'annot'
        else:
            cls[g] = 'other'
            src[g] = ''
    nclass = collections.Counter(cls.values())

    # N-rich LCR tracts (fLPS caller; all 4,562) per gene, and dated tracts (2,202)
    nrich = collections.defaultdict(list)
    for r in rd(a.lcr_tracts):
        if r['tract_class'] == 'N-rich':
            nrich[r['gene']].append(int(r['length']))
    dating = rd(a.dating)
    regions = json.load(open(a.regions))
    assert len(regions) == len(dating)
    pop = {int(r['id']): r for r in rd(a.popvar)}

    # Pf8 per-site records
    var = collections.defaultdict(list)
    with open(a.variants) as fh:
        for line in fh:
            if line.startswith('tract'):
                continue
            t, pos, ps, an, ref, alts, acs = line.rstrip('\n').split('\t')
            var[int(t)].append((int(pos), ps == '1', int(an), ref,
                                alts.split(',') if alts else [],
                                [int(x) for x in acs.split(',')] if acs else []))

    # codon within-tract comparisons (keyed by gene + origin + order of appearance)
    def codon_table(p):
        d = collections.defaultdict(list)
        for r in rd(p):
            d[r['gene']].append(r)
        return d
    cw = {'Pprf': codon_table(a.codon_pprf), 'Pr': codon_table(a.codon_pr)}

    mis = {}
    for r in rd(a.pf_annot):
        mis[r['Gene ID']] = num(r.get('Mutagenesis Index Score'))
    pbph = {r['Gene ID']: r.get('Phenotype') for r in rd(a.pb_annot)
            if r.get('Phenotype') not in (None, '', 'N/A')}
    pf2pb = {}
    if a.rbh_pb:
        for line in open(a.rbh_pb):
            f = line.split('\t')
            pf2pb[f[0].split('.')[0].split('-')[0]] = f[1].split('.')[0].split('-')[0]

    res = {'class_sizes': dict(nclass),
           'exported_source': dict(collections.Counter(src[g] for g in genes if cls[g] == 'exported')),
           'pexel_list_size': len(pexel), 'pexel_in_proteome': len(pexel & set(genes))}

    # ---------- 1. gene-level enrichment ----------
    def has_tract(g):
        return int(bool(nrich.get(g)))
    enr = {}
    for c in ['exported', 'surface', 'other']:
        gs = [g for g in genes if cls[g] == c]
        enr[c] = dict(n=len(gs), pct_with_Nrich=round(100 * np.mean([has_tract(g) for g in gs]), 1),
                      tracts_per_kaa=round(1000 * sum(len(nrich.get(g, [])) for g in gs) /
                                           sum(prot[g]['len'] for g in gs), 3),
                      median_len=med([prot[g]['len'] for g in gs]),
                      median_Nfrac=med([prot[g]['nfrac'] for g in gs]),
                      median_tel_kb=med([prot[g]['tel_kb'] for g in gs]))
    e_ = [g for g in genes if cls[g] == 'exported']
    o_ = [g for g in genes if cls[g] == 'other']
    enr['exported_vs_other_fisher'] = fisher(sum(map(has_tract, e_)), len(e_) - sum(map(has_tract, e_)),
                                             sum(map(has_tract, o_)), len(o_) - sum(map(has_tract, o_)))
    gs = [g for g in genes if cls[g] in ('exported', 'other') and prot[g]['tel_kb'] is not None]
    y = [has_tract(g) for g in gs]
    X = [[int(cls[g] == 'exported') for g in gs], [math.log(prot[g]['len']) for g in gs],
         [int(prot[g]['tel_kb'] < 150) for g in gs]]
    enr['logit_tract~exported+loglen+subtel150kb'] = logit(y, X, ['exported', 'log_len', 'subtel'])
    X2 = X + [[prot[g]['nfrac'] for g in gs]]
    enr['logit_+Nfraction'] = logit(y, X2, ['exported', 'log_len', 'subtel', 'N_fraction'])
    # within families vs PEXEL-only singles: variant antigen families have few tracts
    fam = re.compile(r"rifin|stevor|PfEMP1|erythrocyte membrane protein 1|Pfmc-2TM|SURFIN", re.I)
    vf = [g for g in e_ if fam.search(prot[g]['product'])]
    nvf = [g for g in e_ if not fam.search(prot[g]['product'])]
    enr['exported_split'] = {
        'variant_families(rif/stevor/var/Pfmc-2TM/SURFIN)': dict(n=len(vf), pct_with_Nrich=round(100 * np.mean([has_tract(g) for g in vf]), 1)),
        'other_exported(PHIST, FIKK, hyp, PNEPs...)': dict(n=len(nvf), pct_with_Nrich=round(100 * np.mean([has_tract(g) for g in nvf]), 1))}
    enr['other_exported_vs_other_fisher'] = fisher(sum(map(has_tract, nvf)), len(nvf) - sum(map(has_tract, nvf)),
                                                   sum(map(has_tract, o_)), len(o_) - sum(map(has_tract, o_)))
    gs2 = [g for g in nvf + o_ if prot[g]['tel_kb'] is not None]
    enr['logit_tract~nonfamily_exported+loglen+subtel+Nfrac'] = logit(
        [has_tract(g) for g in gs2],
        [[int(cls[g] == 'exported') for g in gs2], [math.log(prot[g]['len']) for g in gs2],
         [int(prot[g]['tel_kb'] < 150) for g in gs2], [prot[g]['nfrac'] for g in gs2]],
        ['exported', 'log_len', 'subtel', 'N_fraction'])
    res['1_enrichment'] = enr

    # ---------- per-tract table ----------
    seen = collections.Counter()
    rows = []
    for i, (d, rg) in enumerate(zip(dating, regions)):
        g = d['gene']
        assert g == rg['gene'] and int(rg['id']) == i
        k = seen[g]
        seen[g] += 1
        pv = pop.get(i, {})
        sa = site_alleles(var.get(i, []), rg['start'], rg['end']) or {}
        row = dict(id=i, gene=g, cls=cls.get(g, 'other'), product=prot.get(g, {}).get('product', ''),
                   origin=d['origin'], age_rank=RANK.get(d['origin']), len=int(d['length']),
                   aat=num(d['aat_frac']), pure=int(d['longest_pure_aat']),
                   tel_kb=prot.get(g, {}).get('tel_kb'),
                   len_het=num(pv.get('len_het')), max_len_f=num(pv.get('max_len_f')),
                   n_len_1pct=num(pv.get('n_len_1pct')), snp_per_bp=num(pv.get('snp_per_bp')),
                   nsite=num(pv.get('nsite')),
                   del_f=sa.get('del_f'), ins_f=sa.get('ins_f'), fs_f=sa.get('fs_f'),
                   big_del=sa.get('big_del'), big_ins=sa.get('big_ins'),
                   mis=mis.get(g), pb_pheno=pbph.get(pf2pb.get(g)) if pf2pb else None)
        for sp in ('Pprf', 'Pr'):
            lst = cw[sp].get(g, [])
            r = lst[k] if k < len(lst) and lst[k]['origin'] == d['origin'] else None
            row[f'dAAT_{sp}'] = num(r['delta']) if r else None
            row[f'samelen_{sp}'] = (r['same_len'] == 'True') if r else None
            row[f'cdiv_{sp}'] = (int(r['diff']) / int(r['nn'])) if r and int(r['nn']) > 0 else None
        rows.append(row)

    ok = [r for r in rows if r['origin'] in RANK]
    ex = [r for r in ok if r['cls'] == 'exported']
    ot = [r for r in ok if r['cls'] == 'other']
    sf = [r for r in ok if r['cls'] == 'surface']

    # ---------- 2. age ----------
    age = {}
    for nm, s in [('exported', ex), ('surface', sf), ('other', ot)]:
        c = collections.Counter(r['origin'] for r in s)
        age[nm] = dict(n=len(s), **{o: c.get(o, 0) for o in AGE},
                       pct_young=round(100 * sum(r['origin'] in YOUNG for r in s) / max(1, len(s)), 1),
                       pct_old=round(100 * sum(r['origin'] in OLD for r in s) / max(1, len(s)), 1),
                       median_len=med([r['len'] for r in s]))
    yE, yO = sum(r['origin'] in YOUNG for r in ex), sum(r['origin'] in YOUNG for r in ot)
    age['young_exported_vs_other'] = fisher(yE, len(ex) - yE, yO, len(ot) - yO)
    age['age_rank_mwu_p'] = mwu([r['age_rank'] for r in ex], [r['age_rank'] for r in ot])
    eo = ex + ot
    age['ols_age_rank~exported+loglen'] = ols([r['age_rank'] for r in eo],
                                              [[int(r['cls'] == 'exported') for r in eo],
                                               [math.log(r['len']) for r in eo]], ['exported', 'log_len'])
    # chi-square on full age distribution
    tab = np.array([[sum(r['origin'] == o for r in ex) for o in AGE], [sum(r['origin'] == o for r in ot) for o in AGE]])
    chi = stats.chi2_contingency(tab)
    age['chi2_age_distribution'] = dict(chi2=round(float(chi[0]), 2), dof=int(chi[2]), p=float(chi[1]))
    res['2_age'] = age

    # ---------- 3. codon purity / turnover ----------
    cod = {}
    for nm, s in [('exported', ex), ('surface', sf), ('other', ot)]:
        cod[nm] = dict(median_AAT=med([r['aat'] for r in s]), mean_AAT=mean([r['aat'] for r in s]),
                       by_age_mean_AAT={o: mean([r['aat'] for r in s if r['origin'] == o]) for o in AGE},
                       mean_dAAT_Pprf=mean([r['dAAT_Pprf'] for r in s]), n_Pprf=sum(r['dAAT_Pprf'] is not None for r in s),
                       mean_dAAT_Pr=mean([r['dAAT_Pr'] for r in s]), n_Pr=sum(r['dAAT_Pr'] is not None for r in s),
                       mean_codon_div_samelen_Pprf=mean([r['cdiv_Pprf'] for r in s if r['samelen_Pprf']]),
                       pct_len_differs_Pprf=round(100 * np.mean([not r['samelen_Pprf'] for r in s if r['samelen_Pprf'] is not None]), 1)
                       if any(r['samelen_Pprf'] is not None for r in s) else None)
    cod['AAT_mwu_p'] = mwu([r['aat'] for r in ex], [r['aat'] for r in ot])
    cod['ols_AAT~exported+age_rank+loglen'] = ols([r['aat'] for r in eo],
                                                  [[int(r['cls'] == 'exported') for r in eo],
                                                   [r['age_rank'] for r in eo], [math.log(r['len']) for r in eo]],
                                                  ['exported', 'age_rank', 'log_len'])
    cod['dAAT_Pprf_mwu_p'] = mwu([r['dAAT_Pprf'] for r in ex], [r['dAAT_Pprf'] for r in ot])
    cod['dAAT_Pr_mwu_p'] = mwu([r['dAAT_Pr'] for r in ex], [r['dAAT_Pr'] for r in ot])
    res['3_codon'] = cod

    # ---------- 4. Pf8 population variation ----------
    pv = [r for r in eo + sf if r['len_het'] is not None and r['nsite']]
    popres = {}
    for nm in ['exported', 'surface', 'other']:
        s = [r for r in pv if r['cls'] == nm]
        indel5 = [int((r['max_len_f'] or 0) >= 0.05) for r in s]
        popres[nm] = dict(n=len(s), median_len_het=med([r['len_het'] for r in s]),
                          pct_indel_ge5=round(100 * np.mean(indel5), 1) if s else None,
                          mean_del_f=mean([r['del_f'] for r in s]), mean_ins_f=mean([r['ins_f'] for r in s]),
                          del_share=round(sum((r['del_f'] or 0) for r in s) /
                                          max(1e-9, sum((r['del_f'] or 0) + (r['ins_f'] or 0) for r in s)), 3),
                          mean_frameshift_f=mean([r['fs_f'] for r in s]),
                          pct_frameshift_ge1=round(100 * np.mean([(r['fs_f'] or 0) >= 0.01 for r in s]), 1) if s else None,
                          pct_big_del_ge5codons=round(100 * np.mean([(r['big_del'] or 0) >= 5 for r in s]), 1) if s else None,
                          median_tract_len=med([r['len'] for r in s]))
    pe = [r for r in pv if r['cls'] in ('exported', 'other')]
    Xb = [[int(r['cls'] == 'exported') for r in pe], [math.log(r['len']) for r in pe],
          [r['age_rank'] for r in pe], [r['snp_per_bp'] for r in pe]]
    nm4 = ['exported', 'log_len', 'age_rank', 'snp_per_bp']
    popres['logit_indel>=5%~exported+loglen+age+snp'] = logit([int((r['max_len_f'] or 0) >= 0.05) for r in pe], Xb, nm4)
    popres['ols_log(len_het+0.01)~...'] = ols([math.log(r['len_het'] + 0.01) for r in pe], Xb, nm4)
    popres['ols_log(del_f+0.001)~...'] = ols([math.log((r['del_f'] or 0) + 0.001) for r in pe], Xb, nm4)
    popres['ols_log(ins_f+0.001)~...'] = ols([math.log((r['ins_f'] or 0) + 0.001) for r in pe], Xb, nm4)
    popres['logit_frameshift>=1%~...'] = logit([int((r['fs_f'] or 0) >= 0.01) for r in pe], Xb, nm4)
    popres['logit_bigdel>=5codons~...'] = logit([int((r['big_del'] or 0) >= 5) for r in pe], Xb, nm4)
    res['4_pf8'] = popres

    # ---------- 5. essentiality context ----------
    ess = {}
    for nm in ['exported', 'surface', 'other']:
        tg = sorted({r['gene'] for r in ok if r['cls'] == nm})
        allg = [g for g in genes if cls[g] == nm]
        m1 = [mis[g] for g in tg if mis.get(g) is not None]
        m2 = [mis[g] for g in allg if mis.get(g) is not None]
        ess[nm] = dict(tract_genes=len(tg), tract_genes_with_MIS=len(m1),
                       pct_essential_tract_genes=round(100 * np.mean([x <= 0.26 for x in m1]), 1) if m1 else None,
                       pct_essential_all_genes=round(100 * np.mean([x <= 0.26 for x in m2]), 1) if m2 else None,
                       median_MIS_tract_genes=med(m1))
        if pf2pb:
            ph = [pbph.get(pf2pb.get(g)) for g in tg if pbph.get(pf2pb.get(g))]
            ess[nm]['tract_genes_with_Pb_phenotype'] = len(ph)
            ess[nm]['Pb_phenotypes'] = dict(collections.Counter(ph))
    res['5_essentiality'] = ess

    json.dump(res, open(f'{a.out}/exported_stratification.json', 'w'), indent=1, default=str)
    with open(f'{a.out}/gene_classes.tsv', 'w') as f:
        f.write('gene\tclass\tsource\tproduct\tlength\tN_fraction\tdist_to_chrom_end_kb\tn_Nrich_tracts\n')
        for g in genes:
            p = prot[g]
            f.write(f"{g}\t{cls[g]}\t{src[g]}\t{p['product']}\t{p['len']}\t{p['nfrac']:.4f}\t"
                    f"{p['tel_kb'] if p['tel_kb'] is None else round(p['tel_kb'], 1)}\t{len(nrich.get(g, []))}\n")
    keys = list(rows[0].keys())
    with open(f'{a.out}/tract_table_step11.tsv', 'w') as f:
        f.write('\t'.join(keys) + '\n')
        for r in rows:
            f.write('\t'.join('' if r[k] is None else (f'{r[k]:.4g}' if isinstance(r[k], float) else str(r[k])) for k in keys) + '\n')
    print(json.dumps(res, indent=1, default=str))


if __name__ == '__main__':
    main()
