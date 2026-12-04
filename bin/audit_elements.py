#!/usr/bin/env python3
"""Independent audit of build_elements.R output (reads the files only; standard library).
Usage: audit_elements.py <elements dir> [<previous elements_hg38.bed> for a per-family comparison]
Checks (WP3a definition of done):
  1. pdac_ocr_annotation.tsv is 1:1 with the pdac_ocr elements of elements_hg38.bed (ids, span, bp, segments)
  2. element_info_hg38.tsv agrees with the BED
  3. pdac_ocr: no final element with near_dist == 0
  4. no segment < 20 bp in region families built by subtraction; no element below its family minimum
  5. pairwise family overlap (bp) by category; overlaps are kept and recorded; none may touch a gene-anchored
     family outside the PCAWG rules (promcore x utr5/utr3, lncRNA exon x promoter, miRNA minus CDS only)
  6. key_loci_check.tsv: all pass
"""
import collections, csv, os, sys

d = sys.argv[1]
old = sys.argv[2] if len(sys.argv) > 2 else None
SEGF = {"promcore", "prom_ext", "enhancers", "lncrna_ncrna", "lncrna_promcore", "smallrna_ncrna", "pdac_ocr",
        "ctcf_sites"}
def min_bp(f): return 0 if f.startswith("mirna") else 20 if f in ("pc_ss", "utr5", "utr3") else 50

def read_bed(p):
    seg = collections.defaultdict(list); fam = {}
    for l in open(p):
        c, s, e, i, f, _ = l.rstrip("\n").split("\t")
        seg[i].append((c, int(s), int(e))); fam[i] = f
    return seg, fam

seg, fam = read_bed(os.path.join(d, "elements_hg38.bed"))
res = []
def check(name, ok, detail=""):
    res.append((name, "PASS" if ok else "FAIL", detail))

# 1. annotation 1:1
ann = list(csv.DictReader(open(os.path.join(d, "pdac_ocr_annotation.tsv")), delimiter="\t"))
ocr = {i for i, f in fam.items() if f == "pdac_ocr"}
aid = [r["element_id"] for r in ann]
check("ocr annotation rows == BED elements", len(aid) == len(ocr), f"{len(aid)} vs {len(ocr)}")
check("ocr annotation ids == BED ids", set(aid) == ocr and len(set(aid)) == len(aid))
bad = 0
for r in ann:
    s = seg.get(r["element_id"], [])
    if not s or (r["chr"], int(r["start0"]), int(r["end"]), int(r["bp"]), int(r["n_segments"])) != \
            (s[0][0], min(x[1] for x in s), max(x[2] for x in s), sum(x[2] - x[1] for x in s), len(s)):
        bad += 1
check("ocr annotation span/bp/segments == BED", bad == 0, f"{bad} mismatches")
# element id carries the hg38 peak span recorded in the annotation
bad = sum(1 for r in ann if r["element_id"].split("::")[1] != f'{r["peak_chr38"]}:{r["peak_start0"]}-{r["peak_end"]}')
check("ocr element_id == hg38 peak span", bad == 0, f"{bad} mismatches")
# segments lie inside their peak
bad = sum(1 for r in ann for c, s, e in seg[r["element_id"]]
          if c != r["peak_chr38"] or s < int(r["peak_start0"]) or e > int(r["peak_end"]))
check("ocr segments inside the peak span", bad == 0, f"{bad} segments outside")

# 2. element_info vs BED
info = {r["element_id"]: r for r in csv.DictReader(open(os.path.join(d, "element_info_hg38.tsv")), delimiter="\t")}
bad = sum(1 for i, s in seg.items() if i not in info or int(info[i]["bp"]) != sum(e - b for _, b, e in s)
          or int(info[i]["n_segments"]) != len(s) or info[i]["family"] != fam[i])
check("element_info == BED", bad == 0 and len(info) == len(seg), f"{bad} mismatches; {len(info)} vs {len(seg)}")

# 3. near_dist == 0
n0 = sum(1 for r in ann if r["near_dist"] not in ("", "NA") and int(float(r["near_dist"])) == 0)
check("ocr final elements with near_dist == 0", n0 == 0, str(n0))

# 4. fragments / minimum length
frag = collections.Counter(fam[i] for i, s in seg.items() if fam[i] in SEGF for _, b, e in s if e - b < 20)
check("segments < 20 bp in region families", not frag, dict(frag))
short = collections.Counter(fam[i] for i, s in seg.items() if sum(e - b for _, b, e in s) < min_bp(fam[i]))
check("elements below family minimum length", not short, dict(short))
lt20 = collections.Counter(fam[i] for i, s in seg.items() if not fam[i].startswith("mirna") and sum(e - b for _, b, e in s) < 20)
check("non-miRNA elements < 20 bp", not lt20, dict(lt20))

# 5. overlap matrix (merged intervals per family)
iv = collections.defaultdict(lambda: collections.defaultdict(list))
for i, s in seg.items():
    for c, b, e in s: iv[fam[i]][c].append((b, e))
def merge(L):
    L.sort(); o = []
    for b, e in L:
        if o and b <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
        else: o.append([b, e])
    return o
M = {f: {c: merge(v) for c, v in x.items()} for f, x in iv.items()}
tot = {f: sum(e - b for c in x for b, e in x[c]) for f, x in M.items()}
def ov(a, b):
    t = 0
    for c in M[a]:
        A, B = M[a][c], M[b].get(c, []); i = j = 0
        while i < len(A) and j < len(B):
            s, e = max(A[i][0], B[j][0]), min(A[i][1], B[j][1])
            if s < e: t += e - s
            if A[i][1] < B[j][1]: i += 1
            else: j += 1
    return t
fams = sorted(M)
# overlap policy (accepted 2026-12-04): families are tested separately with per-family BH, so overlaps are kept and
# recorded by category; only an overlap touching a gene-anchored family outside the PCAWG rules is a failure.
#   rule          : promcore x utr5 / utr3; lncrna_ncrna x lncrna_promcore; mirna_mat within mirna_pre
#   mirna_vs_gene : miRNA families subtract CDS only (PCAWG)
#   cross_source  : two independent non-gene-anchored annotations (enhancers, lncRNA, small RNA, miRNA promoter, ATAC)
#   conflict      : anything else touching a gene-anchored family
GA = {"cds", "pc_ss", "utr5", "utr3", "promcore", "prom_ext"}
RULE = {("promcore", "utr5"), ("promcore", "utr3"), ("mirna_mat", "mirna_pre"), ("lncrna_ncrna", "lncrna_promcore")}
def cat(a, b):
    if (a, b) in RULE: return "rule"
    if (a.startswith("mirna") and b in GA) or (b.startswith("mirna") and a in GA): return "mirna_vs_gene"
    return "conflict" if (a in GA or b in GA) else "cross_source"
rows = []
for x in range(len(fams)):
    for y in range(x + 1, len(fams)):
        a, b = fams[x], fams[y]; o = ov(a, b)
        if o: rows.append((a, b, o, o / tot[a], o / tot[b], cat(a, b)))
with open(os.path.join(d, "audit_overlap_pairs.tsv"), "w") as fo:
    fo.write("family_a\tfamily_b\toverlap_bp\tfrac_of_a\tfrac_of_b\tcategory\n")
    for r in sorted(rows, key=lambda r: (r[5], -r[2])):
        fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.4f}\t{r[4]:.4f}\t{r[5]}\n")
bycat = collections.defaultdict(list)
for r in rows: bycat[r[5]].append(r)
fmt = lambda L: "; ".join(f"{a}x{b} {o}bp ({fa:.1%}/{fb:.1%})" for a, b, o, fa, fb, _ in sorted(L, key=lambda r: -r[2]))
check("family overlaps: no conflict with gene-anchored families", not bycat["conflict"],
      fmt(bycat["conflict"]) if bycat["conflict"] else
      ", ".join(f"{k} {len(v)} pairs {sum(r[2] for r in v)} bp" for k, v in sorted(bycat.items())) + " (kept, recorded by category)")

# 5b. lncRNA annotation flags == final BED; ctcf_sites BED strand == motif strand; subsets within the parent family
def bed_strand(fm):
    o = {}
    for l in open(os.path.join(d, "elements_hg38.bed")):
        c = l.rstrip("\n").split("\t")
        if c[4] == fm: o[c[3]] = c[5]
    return o
lp = os.path.join(d, "lncrna_annotation.tsv")
if os.path.exists(lp):
    la = list(csv.DictReader(open(lp), delimiter="\t")); bad = 0
    for f in ("lncrna_ncrna", "lncrna_promcore"):
        g = {i.split("::")[1] for i, x in fam.items() if x == f}
        bad += len({r["gene_id"] for r in la if r["has_" + f] == "TRUE"} ^ g)
    check("lncrna_annotation flags == BED genes", bad == 0, f"{bad} mismatches")
cp_ = os.path.join(d, "ctcf_sites_annotation.tsv")
if os.path.exists(cp_):
    st = bed_strand("ctcf_sites"); ca = [r for r in csv.DictReader(open(cp_), delimiter="\t") if r["in_final_bed"] == "TRUE"]
    bad = sum(1 for r in ca if st.get(r["element_id"]) != r["strand"]) + abs(len(ca) - len(st))
    check("ctcf_sites BED column 6 == motif strand", bad == 0, f"{bad} mismatches; {len(st)} sites")
sp = os.path.join(d, "element_subsets.tsv")
if os.path.exists(sp):
    sb = list(csv.DictReader(open(sp), delimiter="\t"))
    bad = sum(1 for r in sb if fam.get(r["element_id"]) != r["family"])
    n = collections.Counter(r["subset"] for r in sb)
    check("element subsets within their parent family", bad == 0, f"{bad} outside; " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))

# 6. key loci
kl = list(csv.DictReader(open(os.path.join(d, "key_loci_check.tsv")), delimiter="\t"))
fail = [r["locus"] + "=" + r["found"] for r in kl if r["pass"] != "TRUE"]
check("key loci", not fail, "; ".join(fail) if fail else f"{len(kl)} loci")

# per-family summary (and comparison with a previous build)
cnt = collections.Counter(fam.values())
raw = collections.Counter()
for i, s in seg.items(): raw[fam[i]] += sum(e - b for _, b, e in s)
summary = [(f, cnt[f], raw[f], tot[f]) for f in fams]
if old:
    oseg, ofam = read_bed(old)
    ocnt = collections.Counter(ofam.values())
    obp = collections.Counter()
    for i, s in oseg.items(): obp[ofam[i]] += sum(e - b for _, b, e in s)
with open(os.path.join(d, "audit_summary.tsv"), "w") as fo:
    fo.write("family\telements\tbp\tbp_merged" + ("\tprev_elements\tprev_bp" if old else "") + "\n")
    for f, n, b, bm in summary:
        fo.write(f"{f}\t{n}\t{b}\t{bm}" + (f"\t{ocnt.get(f, 0)}\t{obp.get(f, 0)}" if old else "") + "\n")
with open(os.path.join(d, "audit_checks.tsv"), "w") as fo:
    fo.write("check\tresult\tdetail\n")
    for r in res: fo.write("\t".join(map(str, r)) + "\n")
for r in res: print(*r, sep="\t")
