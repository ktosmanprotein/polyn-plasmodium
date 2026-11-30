#!/usr/bin/env python3
"""Step 12, item 1: regions for the neutral-baseline test (see PREREG.md).
Classes (PREREG amendment 1):
  C-run  maximal pure AAT-type runs (units AAT/ATA/TAA/ATT/TTA/TAT) of >=5 units entirely inside one CDS segment
  N-run  the same in non-coding DNA >=50 bp from any CDS, outside ncRNA genes, >=100 kb from chromosome ends
  C-hom  (A)n/(T)n >= 10 bp entirely inside one CDS segment
  N-hom  (A)n/(T)n >= 10 bp under the N-run exclusion rules, matched 3:1 to C-hom by length (seed 12)
Usage: make_baseline_regions.py <genome.fna.gz> <Pf8 gff.gz> <tract_regions.json> <outdir>
Writes regions_step12.tsv (id, class, chrom, start, end, len_bp, pure_units, match_of) and reg_js.json for the browser scan.
"""
import gzip, json, re, sys, random, collections, bisect

GEN, GFF, TR, OUT = sys.argv[1:5]
NAMES = {'NC_004325.2': 1, 'NC_037280.1': 2, 'NC_000521.4': 3, 'NC_004318.2': 4, 'NC_004326.2': 5, 'NC_004327.3': 6,
         'NC_004328.3': 7, 'NC_004329.3': 8, 'NC_004330.2': 9, 'NC_037281.1': 10, 'NC_037282.1': 11, 'NC_037284.1': 12,
         'NC_004331.3': 13, 'NC_037283.1': 14}
seq, cur = {}, None
for l in gzip.open(GEN, 'rt'):
    if l[0] == '>':
        a = l[1:].split()[0]
        cur = ('Pf3D7_%02d_v3' % NAMES[a]) if a in NAMES else None
        if cur:
            seq[cur] = []
    elif cur:
        seq[cur].append(l.strip().upper())
seq = {k: ''.join(v) for k, v in seq.items()}

cds = collections.defaultdict(list)
mask = collections.defaultdict(list)   # CDS +-200 and ncRNA genes
for l in gzip.open(GFF, 'rt'):
    if l.startswith('#'):
        continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[0] not in seq:
        continue
    s, e = int(f[3]), int(f[4])
    if f[2] == 'CDS':
        cds[f[0]].append((s, e))
        mask[f[0]].append((s - 50, e + 50))
    elif f[2] == 'ncRNA_gene':
        mask[f[0]].append((s, e))


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


cds = {c: merge(v) for c, v in cds.items()}
mask = {c: merge(v) for c, v in mask.items()}


def overlaps(ivs, s, e):
    i = bisect.bisect_right([x[0] for x in ivs], e) - 1
    return i >= 0 and ivs[i][1] >= s


def inside_one(ivs, s, e):
    i = bisect.bisect_right([x[0] for x in ivs], s) - 1
    return i >= 0 and ivs[i][1] >= e


starts_cache = {}
def ov(c, s, e, kind):
    ivs = (mask if kind == 'mask' else cds)[c]
    key = (c, kind)
    if key not in starts_cache:
        starts_cache[key] = [x[0] for x in ivs]
    st = starts_cache[key]
    i = bisect.bisect_right(st, e) - 1
    if kind == 'inside':
        i = bisect.bisect_right(st, s) - 1
        return i >= 0 and ivs[i][1] >= e
    return i >= 0 and ivs[i][1] >= s


UNITS = {'AAT', 'ATA', 'TAA', 'ATT', 'TTA', 'TAT'}
PURE_RX = re.compile(r'((AAT|ATA|TAA|ATT|TTA|TAT)\2{2,})')   # >=3 units


def pure_runs(s):
    """maximal perfect runs (>=3 units) of an AAT/ATT-type unit: list of (start0, end0excl, units)"""
    out = []
    i = 0
    n = len(s)
    while i < n - 8:
        u = s[i:i + 3]
        if u in UNITS:
            j = i + 3
            while s[j:j + 3] == u:
                j += 3
            k = (j - i) // 3
            if k >= 3:
                out.append((i, j, k))
                i = j
                continue
        i += 1
    return out


def aat_regions(c, s):
    """merge pure runs of the same unit family separated by <= 6 bp; return (start1, end1, longest_units)"""
    runs = pure_runs(s)
    regs = []
    for a, b, k in runs:
        if regs and a - regs[-1][1] <= 6:
            regs[-1][1] = b
            regs[-1][2] = max(regs[-1][2], k)
        else:
            regs.append([a, b, k])
    return [(a + 1, b, k) for a, b, k in regs]


def longest_pure_in(s):
    r = pure_runs(s)
    return max([k for _, _, k in r], default=0)


HOM = re.compile(r'A{10,}|T{10,}')


TRS = json.load(open(TR))
tr_by = collections.defaultdict(list)
for t in TRS:
    tr_by[t['chrom']].append((t['start'], t['end'], t['id'], t['gene']))
gene_iv = collections.defaultdict(list)
for l in gzip.open(GFF, 'rt'):
    if l.startswith('#'):
        continue
    f = l.rstrip('\n').split('\t')
    if len(f) >= 9 and f[2] == 'protein_coding_gene' and f[0] in seq:
        gene_iv[f[0]].append((int(f[3]), int(f[4]), re.search(r'ID=([^;]+)', f[8]).group(1)))
def tract_of(c, a, b):
    for s, e, i, g in tr_by[c]:
        if s <= a and b <= e:
            return str(i)
    return ''
def gene_of(c, a, b):
    for s, e, g in gene_iv[c]:
        if s <= a and b <= e:
            return g
    return ''
rows = []
cH, nH = [], []
for c, s in seq.items():
    L = len(s)
    for a0, b0, k in pure_runs(s):
        if k < 5:
            continue
        a, b = a0 + 1, b0
        if ov(c, a, b, 'inside'):
            rows.append(dict(cls='C-run', chrom=c, start=a, end=b, len_bp=b - a + 1, pure=k, gene=gene_of(c, a, b), tract=tract_of(c, a, b), match_of=''))
        elif a >= 100000 and b <= L - 100000 and not ov(c, a, b, 'mask'):
            rows.append(dict(cls='N-run', chrom=c, start=a, end=b, len_bp=b - a + 1, pure=k, gene='', tract='', match_of=''))
    for m in HOM.finditer(s):
        a, b = m.start() + 1, m.end()
        if ov(c, a, b, 'inside'):
            cH.append(dict(cls='C-hom', chrom=c, start=a, end=b, len_bp=b - a + 1, pure=b - a + 1, gene=gene_of(c, a, b), tract=tract_of(c, a, b)))
        elif a >= 100000 and b <= L - 100000 and not ov(c, a, b, 'mask'):
            nH.append(dict(cls='N-hom', chrom=c, start=a, end=b, len_bp=b - a + 1, pure=b - a + 1, gene='', tract=''))
rng = random.Random(12)
nH_by = collections.defaultdict(list)
for i, r in enumerate(nH):
    nH_by[r['len_bp']].append(i)
used = set()
stats = collections.Counter()
for j, r in enumerate(cH):
    r['match_of'] = ''
    rows.append(r)
    cand = [i for i in nH_by.get(r['len_bp'], []) if i not in used]
    pick = rng.sample(cand, min(3, len(cand)))
    stats[len(pick)] += 1
    for i in pick:
        used.add(i)
        rows.append(dict(match_of='CH%d' % j, **nH[i]))
    r['_id'] = 'CH%d' % j
print('C-hom matches per region:', dict(stats))
print(collections.Counter(r['cls'] for r in rows))
for k, r in enumerate(rows):
    r['id'] = r.get('_id') or ('R%d' % k)
with open(f'{OUT}/regions_step12.tsv', 'w') as f:
    f.write('idx\tid\tclass\tchrom\tstart\tend\tlen_bp\tpure_units\tgene\ttract_id\tmatch_of\n')
    for k, r in enumerate(rows):
        f.write(f"{k}\t{r['id']}\t{r['cls']}\t{r['chrom']}\t{r['start']}\t{r['end']}\t{r['len_bp']}\t{r['pure']}\t{r['gene']}\t{r['tract']}\t{r['match_of']}\n")
reg = collections.defaultdict(list)
for k, r in enumerate(rows):
    reg[r['chrom']].append([r['start'], r['end'], k])
for c in reg:
    reg[c].sort()
json.dump(reg, open(f'{OUT}/reg_js.json', 'w'), separators=(',', ':'))
print('regions for scan:', len(rows))
