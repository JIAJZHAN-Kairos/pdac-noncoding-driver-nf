#!/usr/bin/env python3
"""Check REF of lifted hg19 mutations (Dig six-column bed) against hg19.fasta.
Records whose REF does not match are dropped and counted.
Usage: dig_check_ref.py in.bed hg19.fasta hg19.fasta.fai out.bed summary.tsv"""
import sys
from collections import defaultdict

src, fasta, fai, out, summ = sys.argv[1:6]
idx = {}
for line in open(fai):
    name, length, offset, lb, lbytes = line.split("\t")[:5]
    idx[name] = (int(length), int(offset), int(lb), int(lbytes))

def load(chrom):
    name = chrom if chrom in idx else "chr" + chrom
    length, offset, lb, lbytes = idx[name]
    nlines = (length + lb - 1) // lb
    with open(fasta, "rb") as f:
        f.seek(offset)
        raw = f.read(nlines * lbytes)
    return raw.replace(b"\n", b"").replace(b"\r", b"")[:length].upper()

rows = defaultdict(list)
order = []
for line in open(src):
    p = line.rstrip("\n").split("\t")
    if p[0] not in rows:
        order.append(p[0])
    rows[p[0]].append(p)

n = {"in": 0, "kept": 0, "ref_mismatch": 0}
with open(out, "w") as o:
    for chrom in order:
        seq = load(chrom)
        for p in rows[chrom]:
            n["in"] += 1
            s, e, ref = int(p[1]), int(p[2]), p[3]
            if ref != "-" and seq[s:e].decode() != ref:
                n["ref_mismatch"] += 1
                continue
            n["kept"] += 1
            o.write("\t".join(p) + "\n")
        del seq
with open(summ, "w") as s:
    for k, v in n.items():
        s.write(f"{k}\t{v}\n")
print(n)
