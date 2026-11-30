#!/usr/bin/env python3
"""Step 12, item 5: per-species proteome homopeptide LCRs and genome-wide non-coding microsatellite density (PREREG amendment 3).
Usage: measure_species.py <species.tsv> <data dir> <out.tsv>
For each NCBI Datasets zip (genomic.fna, protein.faa, genomic.gff):
  proteins: longest protein per gene (GFF CDS protein_id -> gene/locus_tag); % with >= 14 identical residues in a 20-aa window (any aa / N / Q)
  genome:   nuclear sequences >= 10 kb (names with mitochondrion/chloroplast/apicoplast/plastid excluded); CDS masked;
            perfect microsatellites per Mb non-coding: period 1 >= 12 bp; period 2 >= 8 units; period 3 >= 5 units (all, and A/T-only units)
            AT content of non-coding and coding sequence
"""
import sys, os, re, io, csv, zipfile, collections, gzip
from multiprocessing import Pool

SPF, DD, OUT = sys.argv[1:4]
P1 = re.compile(r'A{12,}|C{12,}|G{12,}|T{12,}')
P2 = re.compile(r'([ACGT]{2})\1{7,}')
P3 = re.compile(r'([ACGT]{3})\1{4,}')
ORG = re.compile(r'mitochondri|chloroplast|apicoplast|plastid', re.I)

def lcr_flags(s):
    n = len(s)
    if n < 20:
        return (0, 0, 0)
    anyf = nf = qf = 0
    cnt = collections.Counter(s[:20])
    def check():
        nonlocal anyf, nf, qf
        aa, c = cnt.most_common(1)[0]
        if c >= 14:
            anyf = 1
        if cnt.get('N', 0) >= 14:
            nf = 1
        if cnt.get('Q', 0) >= 14:
            qf = 1
    check()
    for i in range(20, n):
        cnt[s[i]] += 1
        cnt[s[i - 20]] -= 1
        if not (anyf and nf and qf):
            check()
    return (anyf, nf, qf)

def measure(acc):
    z = zipfile.ZipFile(os.path.join(DD, acc + '.zip'))
    names = z.namelist()
    fna = [n for n in names if n.endswith('_genomic.fna') or n.endswith('genomic.fna')]
    faa = [n for n in names if n.endswith('protein.faa')]
    gff = [n for n in names if n.endswith('genomic.gff')]
    if not (fna and faa and gff):
        return acc, {'error': 'missing files %s' % names}
    # GFF: CDS intervals and protein->gene
    cds = collections.defaultdict(list)
    p2g = {}
    for l in io.TextIOWrapper(z.open(gff[0])):
        if l.startswith('#'):
            continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        cds[f[0]].append((int(f[3]) - 1, int(f[4])))
        a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        pid = a.get('protein_id')
        g = a.get('locus_tag') or a.get('gene') or a.get('Parent')
        if pid and g:
            p2g[pid] = g
    # proteins
    prot = {}
    cur = None
    buf = []
    def flush():
        if cur:
            s = ''.join(buf)
            g = p2g.get(cur, cur)
            if g not in prot or len(s) > len(prot[g]):
                prot[g] = s
    for l in io.TextIOWrapper(z.open(faa[0])):
        if l.startswith('>'):
            flush()
            cur = l[1:].split()[0]
            buf = []
        else:
            buf.append(l.strip().upper())
    flush()
    fl = [lcr_flags(s) for s in prot.values()]
    npr = len(fl)
    # genome
    nc_len = nc_at = c_len = c_at = 0
    m1 = m2 = m3 = m2at = m3at = 0
    seqname = None
    chunks = []
    def process(name, s):
        nonlocal nc_len, nc_at, c_len, c_at, m1, m2, m3, m2at, m3at
        if len(s) < 10000 or ORG.search(name):
            return
        sid = name.split()[0]
        s = s.upper()
        ivs = sorted(cds.get(sid, []))
        merged = []
        for a, b in ivs:
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        parts = []
        last = 0
        for a, b in merged:
            cs = s[a:b]
            c_len += len(cs) - cs.count('N')
            c_at += cs.count('A') + cs.count('T')
            parts.append(s[last:a])
            last = b
        parts.append(s[last:])
        nc = 'N'.join(parts)
        nc_len += len(nc) - nc.count('N')
        nc_at += nc.count('A') + nc.count('T')
        m1 += len(P1.findall(nc))
        for u in P2.findall(nc):
            if u[0] != u[1]:
                m2 += 1
                m2at += set(u) <= {'A', 'T'}
        for u in P3.findall(nc):
            if not (u[0] == u[1] == u[2]):
                m3 += 1
                m3at += set(u) <= {'A', 'T'}
    for l in io.TextIOWrapper(z.open(fna[0])):
        if l.startswith('>'):
            if seqname:
                process(seqname, ''.join(chunks))
            seqname = l[1:].strip()
            chunks = []
        else:
            chunks.append(l.strip())
    if seqname:
        process(seqname, ''.join(chunks))
    Mb = nc_len / 1e6
    return acc, dict(n_proteins=npr, pct_lcr_any=100 * sum(x[0] for x in fl) / npr, pct_lcr_N=100 * sum(x[1] for x in fl) / npr,
                     pct_lcr_Q=100 * sum(x[2] for x in fl) / npr, noncoding_Mb=Mb, coding_Mb=c_len / 1e6,
                     noncoding_AT=nc_at / nc_len, coding_AT=c_at / c_len if c_len else None,
                     ms_p1_perMb=m1 / Mb, ms_p2_perMb=m2 / Mb, ms_p3_perMb=m3 / Mb, ms_p2at_perMb=m2at / Mb, ms_p3at_perMb=m3at / Mb,
                     ms_p23_perMb=(m2 + m3) / Mb)

if __name__ == '__main__':
    sp = list(csv.DictReader(open(SPF), delimiter='\t'))
    done = set()
    if os.path.exists(OUT):
        done = {r['accession'] for r in csv.DictReader(open(OUT), delimiter='\t')}
    todo = [r['accession'] for r in sp if r['accession'] not in done and os.path.exists(os.path.join(DD, r['accession'] + '.zip'))]
    keys = ['n_proteins', 'pct_lcr_any', 'pct_lcr_N', 'pct_lcr_Q', 'noncoding_Mb', 'coding_Mb', 'noncoding_AT', 'coding_AT',
            'ms_p1_perMb', 'ms_p2_perMb', 'ms_p3_perMb', 'ms_p2at_perMb', 'ms_p3at_perMb', 'ms_p23_perMb']
    new = not os.path.exists(OUT)
    with open(OUT, 'a') as f:
        if new:
            f.write('accession\t' + '\t'.join(keys) + '\n')
        with Pool(2) as pool:
            for acc, d in pool.imap_unordered(measure, todo):
                if 'error' in d:
                    print(acc, d['error'][:200], flush=True)
                    continue
                f.write(acc + '\t' + '\t'.join('%.6g' % d[k] if d[k] is not None else '' for k in keys) + '\n')
                f.flush()
                print(acc, 'N %.2f%% any %.2f%% p23 %.0f/Mb AT %.3f' % (d['pct_lcr_N'], d['pct_lcr_any'], d['ms_p23_perMb'], d['noncoding_AT']), flush=True)
