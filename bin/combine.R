#!/usr/bin/env Rscript
# Combine ActiveDriverWGS, OncodriveFML and Dig per element family.
#  - each method: BH within family over the full family (elements a method could not test: P = 1)
#  - significant in a method: q < q_cut and enrichment direction (obs > exp / positive score)
#  - consensus: significant in >= 2 methods
#  - PCAWG-style post-filter flags: >= 3 mutated donors; > 50% GIAB low-map/segdup bp; Dig FLAG
#    (palindrome filter not applied here; reviewed manually for candidates)
#  - pre-specified subsets (element_subsets.tsv: subset, family, element_id): BH within the subset over the parent
#    family's P values (q_*_family keeps the family-wide q); written to subset_<name>.tsv, subset_summary.tsv,
#    consensus_candidates_subsets.tsv
# Args: adwgs_all.tsv ofml_dir dig_dir element_info_hg38.tsv q_cut [element_subsets.tsv]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); q_cut <- as.numeric(a[5])
ad <- fread(a[1]); info <- fread(a[4])
fams <- unique(ad$family)
read_fam <- function(dir, suffix, f) {
  p <- file.path(dir, paste0(f, suffix)); if (!file.exists(p)) return(NULL)
  if (grepl("\\.gz$", p)) fread(cmd = paste("gzip -dc", shQuote(p))) else fread(p)
}
dir.create("combined"); summ <- list(); cands <- list(); allx <- list()
call_sig <- function(x) {
  x[, `:=`(sig_adwgs = q_adwgs < q_cut & enr_adwgs,
           sig_ofml = q_ofml < q_cut & !is.na(ofml_p_neg) & p_ofml < ofml_p_neg,
           sig_dig = q_dig < q_cut & !is.na(dig_obs) & dig_obs > dig_exp)]
  x[, n_methods_sig := sig_adwgs + sig_ofml + sig_dig]
}
bh <- function(x) for (m in c("adwgs", "ofml", "dig")) {
  p <- x[[paste0("p_", m)]]; p[is.na(p)] <- 1
  set(x, j = paste0("q_", m), value = p.adjust(p, "BH"))
}
pdf("combined/qq_by_family_method.pdf", width = 12, height = 4)
for (f in fams) {
  x <- ad[family == f, .(id, family, p_adwgs = pp_element, obs_adwgs = element_muts_obs, exp_adwgs = element_muts_exp,
                         enr_adwgs = element_enriched %in% TRUE, mutated_donors)]
  o <- read_fam(a[2], ".ofml.tsv.gz", f)
  if (!is.null(o)) x <- merge(x, o[, .(id = GENE_ID, p_ofml = P_VALUE, ofml_muts = MUTS, ofml_samples = SAMPLES,
                                         ofml_p_neg = P_VALUE_NEG)], by = "id", all.x = TRUE)
  else x[, `:=`(p_ofml = NA_real_, ofml_muts = NA_integer_, ofml_samples = NA_integer_, ofml_p_neg = NA_real_)]
  d <- read_fam(a[3], ".results.txt", f)
  if (!is.null(d)) {   # Dig omits indel columns when a family has no indels
    if (!"OBS_INDEL" %in% names(d)) d[, OBS_INDEL := 0L]
    if (!"EXP_INDEL" %in% names(d)) d[, EXP_INDEL := 0]
    if (!"PVAL_MUT_BURDEN" %in% names(d)) d[, PVAL_MUT_BURDEN := PVAL_SNV_BURDEN]
  }
  if (!is.null(d)) x <- merge(x, d[, .(id = ELT, p_dig = PVAL_MUT_BURDEN, dig_obs_samples = OBS_SAMPLES,
                                         dig_obs = OBS_SNV + fifelse(is.na(OBS_INDEL), 0L, OBS_INDEL),
                                         dig_exp = EXP_SNV + fifelse(is.na(EXP_INDEL), 0, EXP_INDEL), dig_flag = as.character(FLAG) %in% c('True','TRUE'))],
                              by = "id", all.x = TRUE)
  else x[, `:=`(p_dig = NA_real_, dig_obs_samples = NA_integer_, dig_obs = NA_real_, dig_exp = NA_real_, dig_flag = NA)]
  x[, `:=`(tested_ofml = !is.na(p_ofml), tested_dig = !is.na(p_dig))]
  bh(x); call_sig(x)
  x <- merge(x, info[, .(id = element_id, gene_id, symbol, n_segments, bp, lowmap_frac, chr)], by = "id", all.x = TRUE)
  x[, `:=`(flag_lt3_donors = mutated_donors < 3, flag_lowmap = lowmap_frac > 0.5)]
  x[, consensus := n_methods_sig >= 2L]
  x[, pass_postfilter := consensus & !flag_lt3_donors & !flag_lowmap]
  setorder(x, -n_methods_sig, q_adwgs)
  fwrite(x, file.path("combined", paste0(f, ".tsv")), sep = "\t")
  cands[[f]] <- x[consensus == TRUE]; allx[[f]] <- x
  summ[[f]] <- x[, .(family = f, elements = .N, tested_ofml = sum(tested_ofml), tested_dig = sum(tested_dig),
                     sig_adwgs = sum(sig_adwgs), sig_ofml = sum(sig_ofml), sig_dig = sum(sig_dig),
                     consensus = sum(consensus), pass_postfilter = sum(pass_postfilter))]
  par(mfrow = c(1, 3))
  for (m in c("adwgs", "ofml", "dig")) {
    p <- sort(x[[paste0("p_", m)]][x[[paste0("p_", m)]] < 1 & !is.na(x[[paste0("p_", m)]])])
    if (length(p) < 10) { plot.new(); title(paste(f, m, "n<10")); next }
    plot(-log10(ppoints(length(p))), -log10(pmax(p, 1e-300)), pch = 16, cex = .3, main = paste(f, m),
         xlab = "Expected -log10 P", ylab = "Observed -log10 P"); abline(0, 1, col = "red")
  }
}
dev.off()
fwrite(rbindlist(summ), "combined/family_summary.tsv", sep = "\t")
fwrite(rbindlist(cands, fill = TRUE), "combined/consensus_candidates.tsv", sep = "\t")
print(rbindlist(summ))
if (length(a) >= 6 && file.exists(a[6])) {
  sb <- fread(a[6]); ss <- list(); sc <- list()
  for (s in unique(sb$subset)) {
    pf <- sb[subset == s, family[1]]; if (is.null(allx[[pf]])) next
    y <- copy(allx[[pf]][id %in% sb[subset == s, element_id]])
    setnames(y, c("q_adwgs", "q_ofml", "q_dig"), c("q_adwgs_family", "q_ofml_family", "q_dig_family"))
    bh(y); call_sig(y)
    y[, consensus := n_methods_sig >= 2L][, pass_postfilter := consensus & !flag_lt3_donors & !flag_lowmap]
    y[, subset := s]; setorder(y, -n_methods_sig, q_adwgs)
    fwrite(y, file.path("combined", paste0("subset_", s, ".tsv")), sep = "\t")
    sc[[s]] <- y[consensus == TRUE]
    ss[[s]] <- y[, .(subset = s, family = pf, elements = .N, sig_adwgs = sum(sig_adwgs), sig_ofml = sum(sig_ofml),
                     sig_dig = sum(sig_dig), consensus = sum(consensus), pass_postfilter = sum(pass_postfilter))]
  }
  fwrite(rbindlist(ss), "combined/subset_summary.tsv", sep = "\t")
  fwrite(rbindlist(sc, fill = TRUE), "combined/consensus_candidates_subsets.tsv", sep = "\t")
  print(rbindlist(ss))
}
