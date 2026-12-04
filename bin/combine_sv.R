#!/usr/bin/env Rscript
# SV breakpoint enrichment (ActiveDriverWGS, +/-500 kb background): per-family BH (from collect_adwgs.R),
# annotation and flags.
#  - significant: q < q_cut and element_enriched
#  - flags: < 3 donors; > 50% GIAB low-map/segdup; one caller group (esvee / pcawg / icgc) > 80% of the element's
#    breakpoints and above its breakpoint share in the set (one-sided binomial P < 0.05);
#    flag_subtelomere: element within 500 kb of a GRCh38 chromosome end (subtelomeric breakpoint hits were Esvee-only
#    mapping / caller artefacts, e.g. 11qter LINC02684, 18qter PARD6G, 4qter DUX4);
#    for every element with q < 0.25: n_unique_positions (distinct breakpoint coordinates), max_donors_same_pos (donors
#    sharing one coordinate +/- 5 bp; residual position-recurrence artefacts), l1_overlap (element within 1 kb of a known
#    L1 source element). pass_postfilter = significant, >= 3 donors, not low-map, n_unique_positions >= 3,
#    max_donors_same_pos < 2, no single caller group > 80%, no L1 overlap and not subtelomeric
#  - per element (significant or q < 0.25 elements only): breakpoints by caller group (bp_esvee / bp_pcawg / bp_icgc),
#    breakpoints by source (bp_sources) and donor list
#  - pre-specified subsets (element_subsets.tsv): BH within the subset over the parent family's P (q_sv_family kept)
# Args: adwgs_<set>.tsv sv_breakpoints.tsv.gz element_info_hg38.tsv elements_hg38.bed set q_cut element_subsets.tsv
#       line_elements.38.csv
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
a <- commandArgs(TRUE); st <- a[5]; q_cut <- as.numeric(a[6])
ad <- fread(a[1]); info <- fread(a[3])
bp <- fread(cmd = paste("gzip -dc", shQuote(a[2])))
if (st == "primary") bp <- bp[set == "primary"]
bp[, caller := fifelse(source %in% c("hmf", "internal", "apgi"), "esvee", fifelse(source == "pcawg", "pcawg", "icgc"))]
bed <- fread(a[4], header = FALSE, col.names = c("chr", "start0", "end", "id", "family", "strand"))
od <- paste0("combined_sv_", st); dir.create(od)
x <- merge(ad[, .(id, family, p_sv = pp_element, q_sv = q_adwgs, obs_sv = element_muts_obs, exp_sv = element_muts_exp,
                  enr_sv = element_enriched %in% TRUE, mutated_donors, fitted)],
           info[, .(id = element_id, gene_id, symbol, n_segments, bp, lowmap_frac, chr)], by = "id", all.x = TRUE)
x[, sig_sv := q_sv < q_cut & enr_sv]
look <- x[q_sv < 0.25 & enr_sv, id]
if (length(look)) {
  b <- bed[id %in% look]
  h <- findOverlaps(GRanges(bp$chr, IRanges(bp$pos, width = 1L)), GRanges(b$chr, IRanges(b$start0 + 1L, b$end)))
  hit <- unique(data.table(id = b$id[subjectHits(h)], donor = bp$donor[queryHits(h)], caller = bp$caller[queryHits(h)],
                           source = bp$source[queryHits(h)], pos = bp$pos[queryHits(h)]))
  sp <- hit[, { o <- sort(pos); cl <- cumsum(c(1L, diff(o) > 5L)); d <- donor[order(pos)]
                .(n_unique_positions = uniqueN(pos), max_donors_same_pos = max(tapply(d, cl, uniqueN))) }, by = id]
  comp <- hit[, .(bp_esvee = sum(caller == "esvee"), bp_pcawg = sum(caller == "pcawg"), bp_icgc = sum(caller == "icgc"),
                  bp_sources = paste(names(table(source)), table(source), sep = ":", collapse = ","),
                  donor_list = paste(sort(unique(donor)), collapse = ",")), by = id]
  comp <- merge(comp, sp, by = "id")
  x <- merge(x, comp, by = "id", all.x = TRUE)
} else x[, `:=`(bp_esvee = NA_integer_, bp_pcawg = NA_integer_, bp_icgc = NA_integer_, bp_sources = NA_character_,
                donor_list = NA_character_, n_unique_positions = NA_integer_, max_donors_same_pos = NA_integer_)]
x[, l1_overlap := FALSE]
if (length(a) >= 8 && file.exists(a[8])) {
  l1 <- fread(a[8]); eb <- bed[id %in% x$id]
  ov <- overlapsAny(GRanges(eb$chr, IRanges(eb$start0 + 1L, eb$end)), GRanges(l1$Chromosome, IRanges(l1$PosStart - 1000L, l1$PosEnd + 1000L)))
  x[id %in% eb$id[ov], l1_overlap := TRUE]
}
x[, max_caller_share := pmax(bp_esvee, bp_pcawg, bp_icgc) / pmax(1L, bp_esvee + bp_pcawg + bp_icgc)]
# one caller group > 80% AND more than expected from that group's share of all breakpoints in the set (one-sided
# binomial P < 0.05): Esvee donors are most of the primary set and carry more breakpoints each, so a high Esvee share
# alone is expected (e.g. CDKN2A small deletions resolved inside the gene)
bg <- bp[, .N, by = caller][, share := N / sum(N)]
x[, top_caller := fifelse(is.na(max_caller_share), NA_character_,
                          c("esvee", "pcawg", "icgc")[max.col(cbind(fcoalesce(bp_esvee, 0L), fcoalesce(bp_pcawg, 0L), fcoalesce(bp_icgc, 0L)), "first")])]
x[, caller_binom_p := NA_real_]
x[!is.na(top_caller), caller_binom_p := mapply(function(k, n, c) binom.test(k, n, bg[caller == c, share], "greater")$p.value,
                                                 pmax(bp_esvee, bp_pcawg, bp_icgc), bp_esvee + bp_pcawg + bp_icgc, top_caller)]
x[, `:=`(flag_lt3_donors = mutated_donors < 3, flag_lowmap = lowmap_frac > 0.5,
         flag_one_caller = !is.na(max_caller_share) & max_caller_share > 0.8 & caller_binom_p < 0.05)]
x[, flag_position_recurrence := !is.na(max_donors_same_pos) & max_donors_same_pos >= 2L]
x[, flag_few_positions := !is.na(n_unique_positions) & n_unique_positions < 3L]
# GRCh38 chromosome lengths (primary assembly)
chrlen <- c(chr1 = 248956422, chr2 = 242193529, chr3 = 198295559, chr4 = 190214555, chr5 = 181538259, chr6 = 170805979,
            chr7 = 159345973, chr8 = 145138636, chr9 = 138394717, chr10 = 133797422, chr11 = 135086622, chr12 = 133275309,
            chr13 = 114364328, chr14 = 107043718, chr15 = 101991189, chr16 = 90338345, chr17 = 83257441, chr18 = 80373285,
            chr19 = 58617616, chr20 = 64444167, chr21 = 46709983, chr22 = 50818468, chrX = 156040895, chrY = 57227415)
ends <- bed[id %in% x$id, .(chr = chr[1], s = min(start0), e = max(end)), by = id]
ends[, dist_chrom_end := pmin(s, chrlen[chr] - e)]
x[ends, on = "id", dist_chrom_end := i.dist_chrom_end]
x[, flag_subtelomere := !is.na(dist_chrom_end) & dist_chrom_end < 5e5]
x[, pass_postfilter := sig_sv & !flag_lt3_donors & !flag_lowmap & !flag_few_positions & !flag_position_recurrence &
                       !flag_one_caller & !l1_overlap & !flag_subtelomere]
setorder(x, family, p_sv)
for (f in unique(x$family)) fwrite(x[family == f], file.path(od, paste0(f, ".tsv")), sep = "\t")
summ <- x[, .(elements = .N, fitted = sum(fitted %in% TRUE), sig_sv = sum(sig_sv), pass_postfilter = sum(pass_postfilter)), by = family]
fwrite(summ, file.path(od, "family_summary.tsv"), sep = "\t")
fwrite(x[sig_sv == TRUE][order(q_sv)], file.path(od, "sv_candidates.tsv"), sep = "\t")
pdf(file.path(od, "qq_by_family.pdf"), width = 12, height = 9); par(mfrow = c(3, 5))
for (f in unique(x$family)) {
  p <- sort(x[family == f & fitted %in% TRUE & p_sv < 1, p_sv])
  if (length(p) < 10) { plot.new(); title(paste(f, "n<10")); next }
  plot(-log10(ppoints(length(p))), -log10(pmax(p, 1e-300)), pch = 16, cex = .3, main = paste(f, st),
       xlab = "Expected -log10 P", ylab = "Observed -log10 P"); abline(0, 1, col = "red")
}
dev.off()
print(summ)
if (length(a) >= 7 && file.exists(a[7])) {
  sb <- fread(a[7]); ss <- list()
  for (s in unique(sb$subset)) {
    pf <- sb[subset == s, family[1]]
    y <- copy(x[family == pf & id %in% sb[subset == s, element_id]]); if (!nrow(y)) next
    y[, q_sv_family := q_sv][, q_sv := p.adjust(fifelse(is.na(p_sv), 1, p_sv), "BH")]
    y[, sig_sv := q_sv < q_cut & enr_sv]
    y[, pass_postfilter := sig_sv & !flag_lt3_donors & !flag_lowmap & !flag_few_positions & !flag_position_recurrence &
                           !flag_one_caller & !l1_overlap & !flag_subtelomere][, subset := s]
    setorder(y, p_sv)
    fwrite(y, file.path(od, paste0("subset_", s, ".tsv")), sep = "\t")
    ss[[s]] <- y[, .(subset = s, family = pf, elements = .N, fitted = sum(fitted %in% TRUE), sig_sv = sum(sig_sv),
                     pass_postfilter = sum(pass_postfilter))]
  }
  fwrite(rbindlist(ss), file.path(od, "subset_summary.tsv"), sep = "\t"); print(rbindlist(ss))
}
