#!/usr/bin/env Rscript
# SV breakpoint enrichment (ActiveDriverWGS, +/-500 kb background): per-family BH (from collect_adwgs.R),
# annotation and flags.
#  - significant: q < q_cut and element_enriched
#  - flags: < 3 donors; > 50% GIAB low-map/segdup; one caller group (esvee / pcawg / icgc) > 80% of donors
#  - per element: donors by source and donor list (significant or q < 0.25 elements only)
#  - pre-specified subsets (element_subsets.tsv): BH within the subset over the parent family's P (q_sv_family kept)
# Args: adwgs_<set>.tsv sv_breakpoints.tsv.gz element_info_hg38.tsv elements_hg38.bed set q_cut [element_subsets.tsv]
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
                           source = bp$source[queryHits(h)]))
  comp <- hit[, .(donors_esvee = sum(caller == "esvee"), donors_pcawg = sum(caller == "pcawg"), donors_icgc = sum(caller == "icgc"),
                  sources = paste(names(table(source)), table(source), sep = ":", collapse = ","),
                  donor_list = paste(sort(donor), collapse = ",")), by = id]
  x <- merge(x, comp, by = "id", all.x = TRUE)
} else x[, `:=`(donors_esvee = NA_integer_, donors_pcawg = NA_integer_, donors_icgc = NA_integer_, sources = NA_character_, donor_list = NA_character_)]
x[, max_caller_share := pmax(donors_esvee, donors_pcawg, donors_icgc) / pmax(1L, donors_esvee + donors_pcawg + donors_icgc)]
x[, `:=`(flag_lt3_donors = mutated_donors < 3, flag_lowmap = lowmap_frac > 0.5,
         flag_one_caller = !is.na(max_caller_share) & max_caller_share > 0.8)]
x[, pass_postfilter := sig_sv & !flag_lt3_donors & !flag_lowmap]
setorder(x, family, p_sv)
for (f in unique(x$family)) fwrite(x[family == f], file.path(od, paste0(f, ".tsv")), sep = "\t")
summ <- x[, .(elements = .N, fitted = sum(fitted %in% TRUE), sig_sv = sum(sig_sv), pass_postfilter = sum(pass_postfilter),
              pass_and_multi_caller = sum(pass_postfilter & !flag_one_caller)), by = family]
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
    y[, sig_sv := q_sv < q_cut & enr_sv][, pass_postfilter := sig_sv & !flag_lt3_donors & !flag_lowmap][, subset := s]
    setorder(y, p_sv)
    fwrite(y, file.path(od, paste0("subset_", s, ".tsv")), sep = "\t")
    ss[[s]] <- y[, .(subset = s, family = pf, elements = .N, fitted = sum(fitted %in% TRUE), sig_sv = sum(sig_sv),
                     pass_postfilter = sum(pass_postfilter), pass_and_multi_caller = sum(pass_postfilter & !flag_one_caller))]
  }
  fwrite(rbindlist(ss), file.path(od, "subset_summary.tsv"), sep = "\t"); print(rbindlist(ss))
}
