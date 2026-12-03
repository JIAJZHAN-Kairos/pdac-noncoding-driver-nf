#!/usr/bin/env python
"""Drop bed12 elements that Dig cannot preprocess.

DigPreprocess preprocess_element_model looks up every "ideal" window of an element
(genic_driver_tools.get_ideal_overlaps: per block, windows from floor(start/w)*w to ceil(end/w)*w)
in element_data.h5 window_<w>/full_window_si_index and fails with KeyError when one is absent
(partial windows at chromosome ends, map gaps). Dig also only reads chromosomes 1-22.
Usage: dig_filter_bed12.py in.bed12 element_data.h5 window out.bed12 audit.tsv
"""
import math, sys
import h5py

f_bed, f_h5, w, f_out, f_audit = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
with h5py.File(f_h5, "r") as h:
    idx = {tuple(int(v) for v in r) for r in h[f"window_{w}/full_window_si_index"][:]}
n = kept = drop_chr = drop_win = 0
with open(f_bed) as fi, open(f_out, "w") as fo, open(f_audit, "w") as fa:
    fa.write("element\treason\n")
    for line in fi:
        n += 1
        c = line.rstrip("\n").split("\t")
        chrom = c[0][3:] if c[0].startswith("chr") else c[0]
        if chrom not in {str(i) for i in range(1, 23)}:
            drop_chr += 1; fa.write(f"{c[3]}\tnot_autosome\n"); continue
        s0 = int(c[1]); sizes = [int(x) for x in c[10].rstrip(",").split(",")]
        starts = [s0 + int(x) for x in c[11].rstrip(",").split(",")]
        ok = True
        for bs, sz in zip(starts, sizes):
            lo = math.floor(bs / w) * w; hi = math.ceil((bs + sz) / w) * w
            if any((int(chrom), b, b + w) not in idx for b in range(lo, hi, w)):
                ok = False; break
        if ok:
            kept += 1; fo.write(line)
        else:
            drop_win += 1; fa.write(f"{c[3]}\twindow_not_in_map\n")
print(f"bed12 elements {n}; kept {kept}; dropped non-autosome {drop_chr}; dropped missing window {drop_win}")
