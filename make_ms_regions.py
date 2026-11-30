#!/usr/bin/env python3
"""Step 12, item 4b': regions = McDew-White 2019 3D7 microsatellite loci (Table S6), with class labels, for the Pf8 scan.
Usage: make_ms_regions.py <McDew-White tables.xlsx> <genome pkl> <outdir>"""
import sys, json, pickle, collections, openpyxl
mcdf, genf, out = sys.argv[1:4]
seq = pickle.load(open(genf, 'rb'))
L = {c: len(s) for c, s in seq.items()}
rows = []
for r in list(openpyxl.load_workbook(mcdf, read_only=True, data_only=True)['Table S6'].iter_rows(values_only=True))[2:]:
    if not r[0] or r[0] not in L:
        continue
    c, s, e, per, rn, sid, unit, loc = r[0], int(r[1]), int(r[2]), int(r[3]), float(r[4]), str(r[5]).strip(), str(r[8]).strip().upper(), str(r[10]).strip()
    if s < 100000 or e > L[c] - 100000:
        continue
    at3 = per == 3 and set(unit) <= {'A', 'T'}
    kind = {1: 'homopolymer', 2: 'dinucleotide'}.get(per, 'AT-trinucleotide' if at3 else ('trinucleotide-other' if per == 3 else 'period4+'))
    rbin = '<5' if rn < 5 else ('5-7' if rn < 8 else ('8-11' if rn < 12 else '12+'))
    rows.append(dict(id=sid, chrom=c, start=s, end=e, kind=kind, location='coding' if loc == 'CDS' else 'noncoding', rbin=rbin, repeat_no=rn))
with open(f'{out}/ms_regions.tsv', 'w') as f:
    f.write('idx\tid\tchrom\tstart\tend\tkind\tlocation\trepeat_bin\trepeat_no\n')
    for k, r in enumerate(rows):
        f.write(f"{k}\t{r['id']}\t{r['chrom']}\t{r['start']}\t{r['end']}\t{r['kind']}\t{r['location']}\t{r['rbin']}\t{r['repeat_no']}\n")
reg = collections.defaultdict(list)
for k, r in enumerate(rows):
    reg[r['chrom']].append([r['start'], r['end'], k])
for c in reg:
    reg[c].sort()
json.dump(reg, open(f'{out}/ms_reg_js.json', 'w'), separators=(',', ':'))
print(len(rows), collections.Counter((r['kind'], r['location']) for r in rows))
