#!/usr/bin/env Rscript
# Combine ActiveDriverWGS, OncodriveFML and Dig per element family.
#  - ActiveDriverWGS, Dig: BH within family over the full family (untested elements: P = 1)
#  - OncodriveFML: BH over the elements OncodriveFML gives a Q_VALUE (mutated in >= 2 samples; its own convention,
#    reproduced here so subsets can use it; q_ofml_native = its Q_VALUE) = q_ofml, used for calls; q_ofml_full (untested P = 1, full family) kept as a sensitivity column.
#    Reason: OncodriveFML's empirical P has a floor of 1 / sampling_max, so full-family BH can make a family
#    (e.g. 93k pdac_ocr elements) unable to reach q < q_cut at all.
#  - significant in a method: q < q_cut and enrichment direction (obs > exp / P < P_neg)
#  - n_methods_tested: ActiveDriverWGS always; OncodriveFML if it reported the element; Dig if it reported the element
#    (Dig has no X/Y map, so X/Y elements have at most 2). consensus = significant in >= 2 methods.
#  - element mutation profile (mut_annot.tsv.gz from annotate_mutations.R overlapped with the element BED):
#    muts, SNVs, indels, indels in a reference repeat, donors, max mutations in one donor, unique positions
#  - flags (post-filter): flag_lt3_donors (< 3 mutated donors); flag_lowmap (> 50% GIAB low-map/segdup bp);
#    flag_single_sample_cluster (mean >= 2 mutations per mutated donor, i.e. clustered / kataegis-like);
#    flag_repeat_or_unverified (miR-548 family (MADE1 repeat-derived), TJU predicted miRNAs, tRNAscan-SE tRNAs);
#    flag_repeat_indel (>= 50% of the element's mutations are indels in a homopolymer / short tandem repeat);
#    flag_ctcf_sbs17 (CTCF-site hypermutation, Katainen 2015: >= 50% of the element's mutations lie in ctcf_sites
#    elements (motif +-20 bp) AND, of those, >= 50% of SNVs are T>G/A>C or T>C/A>G (SBS17a/b-like) OR < 50% hit the
#    motif core; applies to every family, so e.g. a pdac_ocr peak carrying a CTCF site is caught);
#    dig_flag (Dig's FLAG, ~8% of elements in every family incl. KRAS / TP53: reported, not used as a filter).
#    flag_ctcf_background (>= 50% of the element's mutations lie in ctcf_sites elements and none of the CTCF sites it
#    overlaps is significant in the ctcf_sites within-family test below; for ctcf_sites itself = not significant
#    within family; e.g. a core-motif CTCF site inside a pdac_ocr peak that is unremarkable among CTCF sites);
#    overlaps_ctcf_site: the element overlaps a ctcf_sites element (annotation only).
#    pass_postfilter = consensus and none of the other flags; for ctcf_sites also significant in the within-family
#    test below. *_pf columns: per-method calls without flags.
#  - ctcf_sites within-family test: CTCF sites carry a site-intrinsic mutation-rate excess (whole family Dig SNV
#    obs/exp ~1.2, highest at constitutively bound sites) that the genome-wide backgrounds of ActiveDriverWGS and Dig do
#    not model. Per binding stratum (n_tissue 0-2 / 3-5 / 6-8 / 9-11 of 11 ENCODE tissues), Dig SNV counts are fitted
#    with a negative binomial glm  obs ~ offset(log(Dig expected)), i.e. Dig's regional expectation rescaled by the
#    stratum's own rate ratio with the stratum's overdispersion; p_ctcf_within = upper tail, BH over the family
#    (q_ctcf_within). Strata fits in ctcf_within_strata.tsv.
#  - mut_class: SNV (< 20% indels), indel (> 80% indels) or mixed, from the profile
#  - locus clusters: candidate elements (consensus, or significant in any method after flags) of all families whose
#    spans lie within 1 kb are given one locus_id, so one locus called in several families is read as one signal
#  - calibration: per family x method, lambda (median chi-square / 0.455) over all tested elements, over elements with
#    expected >= 1 (ADWGS, Dig) or >= 3 mutations (OncodriveFML), and the old conditional version (P < 1 only),
#    plus Dig observed / expected SNVs and indels. QQ plots show all tested elements (expected >= 1 highlighted).
#  - pre-specified subsets (element_subsets.tsv: subset, family, element_id): BH within the subset over the parent
#    family's P values (q_*_family keeps the family-wide q); subset_<name>.tsv, subset_summary.tsv,
#    consensus_candidates_subsets.tsv
# Args: adwgs_all.tsv ofml_dir dig_dir element_info_hg38.tsv q_cut element_subsets.tsv elements_hg38.bed mut_annot.tsv.gz
#       ctcf_sites_annotation.tsv
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
a <- commandArgs(TRUE); q_cut <- as.numeric(a[5])
arg <- function(i) if (length(a) >= i && nzchar(a[i]) && file.exists(a[i])) a[i] else NA_character_
ad <- fread(a[1]); info <- fread(a[4])
fams <- unique(ad$family)
read_fam <- function(dir, suffix, f) {
  p <- file.path(dir, paste0(f, suffix)); if (!file.exists(p)) return(NULL)
  if (grepl("\\.gz$", p)) fread(cmd = paste("gzip -dc", shQuote(p))) else fread(p)
}
dir.create("combined")

## element mutation profiles
bed <- if (!is.na(arg(7))) fread(arg(7), header = FALSE, col.names = c("chr", "start0", "end", "id", "family", "strand")) else NULL
prof <- NULL
ctcf <- if (!is.na(arg(9))) fread(arg(9))[in_final_bed %in% TRUE] else NULL
cb <- if (!is.null(bed)) bed[family == "ctcf_sites"] else NULL
cgr <- if (!is.null(cb) && nrow(cb)) GRanges(cb$chr, IRanges(cb$start0 + 1L, cb$end)) else NULL
el2c <- if (!is.null(cgr)) { h <- findOverlaps(GRanges(bed$chr, IRanges(bed$start0 + 1L, bed$end)), cgr)
                               unique(data.table(id = bed$id[queryHits(h)], ctcf_id = cb$id[subjectHits(h)])) } else data.table(id = character(), ctcf_id = character())
el_ctcf <- unique(el2c$id)
fams <- c(intersect("ctcf_sites", fams), setdiff(fams, "ctcf_sites"))   # ctcf_sites first: its within-family calls feed flag_ctcf_background
ctcf_sig_ids <- character()
if (!is.null(bed) && !is.na(arg(8))) {
  mu <- fread(cmd = paste("gzip -dc", shQuote(arg(8))))
  mgr <- GRanges(mu$chr, IRanges(mu$pos, mu$end))
  h <- findOverlaps(mgr, GRanges(bed$chr, IRanges(bed$start0 + 1L, bed$end)))
  hm <- unique(data.table(id = bed$id[subjectHits(h)], k = queryHits(h)))
  # CTCF-site context per mutation: in a ctcf_sites element; in a motif core; SBS17a/b-like SNV (T>G/A>C, T>C/A>G)
  in_ctcf <- if (!is.null(cgr)) overlapsAny(mgr, cgr) else rep(FALSE, nrow(mu))
  in_core <- if (!is.null(ctcf)) overlapsAny(mgr, GRanges(ctcf$chr, IRanges(ctcf$motif_start0 + 1L, ctcf$motif_end)))
             else if (!is.null(cb) && nrow(cb)) overlapsAny(mgr, GRanges(cb$chr, IRanges(cb$start0 + 21L, cb$end - 20L)))
             else rep(FALSE, nrow(mu))
  s17 <- if ("ref" %in% names(mu)) mu$vt == "SNV" & paste0(mu$ref, ">", mu$alt) %in% c("T>G", "A>C", "T>C", "A>G")
         else rep(NA, nrow(mu))
  hm[, `:=`(vt = mu$vt[k], donor = mu$donor[k], rep = mu$repeat_indel[k] %in% TRUE, p = paste(mu$chr[k], mu$pos[k]),
            ctcf = in_ctcf[k], core = in_core[k], s17 = s17[k])]
  prof <- hm[, .(muts = .N, snv = sum(vt == "SNV"), indel = sum(vt != "SNV"), indel_repeat = sum(rep),
                 donors = uniqueN(donor), max_muts_one_donor = max(table(donor)), unique_positions = uniqueN(p),
                 ctcf_muts = sum(ctcf), ctcf_snv = sum(ctcf & vt == "SNV"), ctcf_core = sum(ctcf & core),
                 ctcf_sbs17 = if (anyNA(s17)) NA_integer_ else sum(ctcf & s17)), by = id]
  rm(mu, mgr, h, hm, in_ctcf, in_core, s17); gc()
}
strata <- list()

bh <- function(x, cols = c("adwgs", "ofml", "dig")) for (m in cols) {
  p <- x[[paste0("p_", m)]]
  if (m == "ofml") {   # OncodriveFML convention: elements mutated in >= 2 samples
    k <- !is.na(p) & !is.na(x$ofml_samples) & x$ofml_samples >= 2
    q <- rep(NA_real_, length(p)); q[k] <- p.adjust(p[k], "BH"); set(x, j = "q_ofml", value = q)
    p[is.na(p)] <- 1; set(x, j = "q_ofml_full", value = p.adjust(p, "BH"))
  } else { p[is.na(p)] <- 1; set(x, j = paste0("q_", m), value = p.adjust(p, "BH")) }
}
call_sig <- function(x) {
  x[, `:=`(sig_adwgs = q_adwgs < q_cut & enr_adwgs,
           sig_ofml = !is.na(q_ofml) & q_ofml < q_cut & !is.na(ofml_p_neg) & p_ofml < ofml_p_neg,
           sig_ofml_full = q_ofml_full < q_cut & !is.na(ofml_p_neg) & p_ofml < ofml_p_neg,
           sig_dig = q_dig < q_cut & !is.na(dig_obs) & dig_obs > dig_exp)]
  x[, n_methods_sig := sig_adwgs + sig_ofml + sig_dig]
  x[, consensus := n_methods_sig >= 2L]
  x[, consensus_ofml_full := (sig_adwgs + sig_ofml_full + sig_dig) >= 2L]
  x[, any_flag := flag_lt3_donors | flag_lowmap | flag_single_sample_cluster | flag_repeat_or_unverified |
                  flag_repeat_indel | flag_ctcf_sbs17 | flag_ctcf_background]
  x[, `:=`(sig_adwgs_pf = sig_adwgs & !any_flag, sig_ofml_pf = sig_ofml & !any_flag, sig_dig_pf = sig_dig & !any_flag)]
  x[, pass_postfilter := consensus & !any_flag & (family != "ctcf_sites" | sig_ctcf_within %in% TRUE)]
}
lam <- function(p) { p <- p[!is.na(p)]; if (length(p) < 10) NA_real_ else round(median(qchisq(pmin(p, 1), 1, lower.tail = FALSE)) / qchisq(0.5, 1), 3) }

summ <- list(); cands <- list(); allx <- list(); cal <- list()
pdf("combined/qq_by_family_method.pdf", width = 12, height = 4)
for (f in fams) {
  x <- ad[family == f, .(id, family, p_adwgs = pp_element, obs_adwgs = element_muts_obs, exp_adwgs = element_muts_exp,
                         enr_adwgs = element_enriched %in% TRUE, fitted_adwgs = fitted %in% TRUE, mutated_donors)]
  o <- read_fam(a[2], ".ofml.tsv.gz", f)
  if (!is.null(o)) x <- merge(x, o[, .(id = GENE_ID, p_ofml = P_VALUE, q_ofml_native = Q_VALUE, ofml_muts = MUTS,
                                         ofml_samples = SAMPLES, ofml_p_neg = P_VALUE_NEG)], by = "id", all.x = TRUE)
  else x[, `:=`(p_ofml = NA_real_, q_ofml_native = NA_real_, ofml_muts = NA_integer_, ofml_samples = NA_integer_, ofml_p_neg = NA_real_)]
  d <- read_fam(a[3], ".results.txt", f)
  if (!is.null(d)) {   # Dig omits indel columns when a family has no indels
    for (cc in c("OBS_INDEL", "EXP_INDEL")) if (!cc %in% names(d)) d[, (cc) := 0]
    if (!"PVAL_INDEL_BURDEN" %in% names(d)) d[, PVAL_INDEL_BURDEN := NA_real_]
    if (!"PVAL_MUT_BURDEN" %in% names(d)) d[, PVAL_MUT_BURDEN := PVAL_SNV_BURDEN]
    x <- merge(x, d[, .(id = ELT, p_dig = PVAL_MUT_BURDEN, p_dig_snv = PVAL_SNV_BURDEN, p_dig_indel = PVAL_INDEL_BURDEN,
                        dig_obs_samples = OBS_SAMPLES, dig_obs_snv = OBS_SNV, dig_exp_snv = EXP_SNV,
                        dig_obs_indel = fifelse(is.na(OBS_INDEL), 0, as.numeric(OBS_INDEL)),
                        dig_exp_indel = fifelse(is.na(EXP_INDEL), 0, EXP_INDEL),
                        dig_flag = as.character(FLAG) %in% c("True", "TRUE"))], by = "id", all.x = TRUE)
    x[, `:=`(dig_obs = dig_obs_snv + dig_obs_indel, dig_exp = dig_exp_snv + dig_exp_indel)]
  } else x[, `:=`(p_dig = NA_real_, p_dig_snv = NA_real_, p_dig_indel = NA_real_, dig_obs_samples = NA_integer_,
                  dig_obs_snv = NA_real_, dig_exp_snv = NA_real_, dig_obs_indel = NA_real_, dig_exp_indel = NA_real_,
                  dig_flag = NA, dig_obs = NA_real_, dig_exp = NA_real_)]
  x[, `:=`(tested_ofml = !is.na(p_ofml), tested_dig = !is.na(p_dig))]
  x[, n_methods_tested := 1L + tested_ofml + tested_dig]
  x <- merge(x, info[, .(id = element_id, gene_id, symbol, n_segments, bp, lowmap_frac, chr)], by = "id", all.x = TRUE)
  if (!is.null(prof)) x <- merge(x, prof, by = "id", all.x = TRUE)
  else x[, `:=`(muts = NA_integer_, snv = NA_integer_, indel = NA_integer_, indel_repeat = NA_integer_, donors = NA_integer_,
                max_muts_one_donor = NA_integer_, unique_positions = NA_integer_, ctcf_muts = NA_integer_, ctcf_snv = NA_integer_,
                ctcf_core = NA_integer_, ctcf_sbs17 = NA_integer_)]
  for (cc in c("muts", "snv", "indel", "indel_repeat", "donors", "max_muts_one_donor", "unique_positions", "ctcf_muts",
               "ctcf_snv", "ctcf_core"))
    set(x, i = which(is.na(x[[cc]])), j = cc, value = 0L)
  x[, mut_class := fifelse(muts == 0L, NA_character_, fifelse(indel / muts > 0.8, "indel", fifelse(indel / muts < 0.2, "SNV", "mixed")))]
  x[, `:=`(flag_lt3_donors = mutated_donors < 3, flag_lowmap = lowmap_frac > 0.5,
           flag_single_sample_cluster = (donors > 0 & muts / pmax(donors, 1L) >= 2) |
             (!is.na(ofml_samples) & ofml_muts / pmax(ofml_samples, 1L) >= 2) |
             (!is.na(dig_obs_samples) & dig_obs / pmax(dig_obs_samples, 1L) >= 2),
           flag_repeat_or_unverified = grepl("mir-548|miR-548|tjumirna|trnascanse", id),
           flag_repeat_indel = muts > 0L & indel_repeat / pmax(muts, 1L) >= 0.5)]
  x[, `:=`(overlaps_ctcf_site = id %in% el_ctcf,
           ctcf_share = fifelse(muts > 0L, ctcf_muts / pmax(muts, 1L), NA_real_),
           ctcf_sbs17_frac = fifelse(ctcf_snv > 0L, ctcf_sbs17 / pmax(ctcf_snv, 1L), NA_real_),
           ctcf_core_frac = fifelse(ctcf_muts > 0L, ctcf_core / pmax(ctcf_muts, 1L), NA_real_))]
  x[, flag_ctcf_sbs17 := muts > 0L & ctcf_share >= 0.5 & ((ctcf_sbs17_frac >= 0.5) %in% TRUE | ctcf_core_frac < 0.5)]
  ## ctcf_sites: within-family negative-binomial test per binding stratum (see header)
  x[, `:=`(ctcf_n_tissue = NA_integer_, ctcf_stratum = NA_character_, ctcf_rate_ratio = NA_real_, ctcf_theta = NA_real_,
           p_ctcf_within = NA_real_, q_ctcf_within = NA_real_, sig_ctcf_within = NA)]
  if (f == "ctcf_sites" && !is.null(ctcf)) {
    x[ctcf, on = c(id = "element_id"), ctcf_n_tissue := i.n_tissue]
    x[, ctcf_stratum := as.character(cut(ctcf_n_tissue, c(-1, 2, 5, 8, 11), labels = c("0-2", "3-5", "6-8", "9-11")))]
    k <- x[, which(tested_dig & !is.na(dig_exp_snv) & dig_exp_snv > 0 & !is.na(ctcf_stratum))]
    for (st in sort(unique(x$ctcf_stratum[k]))) {
      ks <- k[x$ctcf_stratum[k] == st]; y <- x[ks, .(o = as.integer(round(dig_obs_snv)), e = dig_exp_snv)]
      fit <- tryCatch(suppressWarnings(MASS::glm.nb(o ~ 1 + offset(log(e)), data = y)), error = function(e) NULL)
      r <- if (is.null(fit)) sum(y$o) / sum(y$e) else unname(exp(coef(fit)[1]))
      th <- if (is.null(fit) || !is.finite(fit$theta) || fit$theta > 1e4) Inf else fit$theta
      m <- r * y$e
      p <- if (is.finite(th)) pnbinom(y$o - 1L, size = th, mu = m, lower.tail = FALSE) else ppois(y$o - 1L, m, lower.tail = FALSE)
      p[y$o == 0L] <- 1
      set(x, i = ks, j = "p_ctcf_within", value = p); set(x, i = ks, j = "ctcf_rate_ratio", value = r)
      set(x, i = ks, j = "ctcf_theta", value = th)
      strata[[st]] <- data.table(stratum = st, n_sites = length(ks), obs_snv = sum(y$o), exp_snv_dig = round(sum(y$e), 1),
                                 rate_ratio = round(r, 3), theta = round(th, 3), fit = if (is.null(fit)) "poisson_ratio" else "glm.nb")
    }
    x[, q_ctcf_within := p.adjust(fifelse(is.na(p_ctcf_within), 1, p_ctcf_within), "BH")]
    x[, sig_ctcf_within := q_ctcf_within < q_cut]
    ctcf_sig_ids <- x[sig_ctcf_within %in% TRUE, id]
  }
  x[, flag_ctcf_background := !is.null(ctcf) & muts > 0L & ctcf_share >= 0.5 &
                              !(id %in% el2c[ctcf_id %in% ctcf_sig_ids, id])]
  bh(x); call_sig(x)
  setorder(x, -n_methods_sig, q_adwgs)
  allx[[f]] <- x
  cands[[f]] <- x[consensus == TRUE]
  summ[[f]] <- x[, .(family = f, elements = .N, tested_ofml = sum(tested_ofml), tested_dig = sum(tested_dig),
                     sig_adwgs = sum(sig_adwgs), sig_ofml = sum(sig_ofml), sig_ofml_full = sum(sig_ofml_full), sig_dig = sum(sig_dig),
                     sig_adwgs_pf = sum(sig_adwgs_pf), sig_ofml_pf = sum(sig_ofml_pf), sig_dig_pf = sum(sig_dig_pf),
                     consensus = sum(consensus), consensus_ofml_full = sum(consensus_ofml_full),
                     flag_ctcf_sbs17 = sum(flag_ctcf_sbs17), flag_ctcf_background = sum(flag_ctcf_background), sig_ctcf_within = sum(sig_ctcf_within, na.rm = TRUE),
                     pass_postfilter = sum(pass_postfilter))]
  ## calibration
  # ActiveDriverWGS tests every element (no mutation -> P = 1); conditioning on fitted (mutated) elements inflates
  # lambda in families of tiny elements, so "all tested" = the whole family here
  pa <- fifelse(is.na(x$p_adwgs), 1, x$p_adwgs); po <- x[tested_ofml == TRUE, p_ofml]; pd <- x[tested_dig == TRUE, p_dig]
  cal[[f]] <- data.table(family = f, method = c("adwgs", "ofml", "dig"),
    n_tested = c(length(pa), length(po), length(pd)),
    lambda_all_tested = c(lam(pa), lam(po), lam(pd)),
    n_expected_ge1 = c(x[exp_adwgs >= 1, .N], x[tested_ofml == TRUE & ofml_muts >= 3, .N], x[tested_dig == TRUE & dig_exp >= 1, .N]),
    lambda_expected_ge1 = c(lam(x[exp_adwgs >= 1, fifelse(is.na(p_adwgs), 1, p_adwgs)]), lam(x[tested_ofml == TRUE & ofml_muts >= 3, p_ofml]),
                            lam(x[tested_dig == TRUE & dig_exp >= 1, p_dig])),
    lambda_fitted_only = c(lam(x[fitted_adwgs == TRUE, p_adwgs]), NA, NA),
    lambda_p_lt1_conditional = c(lam(pa[pa < 1]), lam(po[po < 1]), lam(pd[pd < 1])),
    obs_snv = c(NA, NA, x[tested_dig == TRUE, sum(dig_obs_snv)]), exp_snv = c(NA, NA, x[tested_dig == TRUE, round(sum(dig_exp_snv), 1)]),
    obs_indel = c(NA, NA, x[tested_dig == TRUE, sum(dig_obs_indel)]), exp_indel = c(NA, NA, x[tested_dig == TRUE, round(sum(dig_exp_indel), 1)]))
  cal[[f]][, `:=`(obs_exp_snv = round(obs_snv / exp_snv, 3), obs_exp_indel = round(obs_indel / exp_indel, 3))]
  if (any(!is.na(x$p_ctcf_within))) {
    w <- x[!is.na(p_ctcf_within)]
    cal[[f]] <- rbind(cal[[f]], data.table(family = f, method = "ctcf_within", n_tested = nrow(w), lambda_all_tested = lam(w$p_ctcf_within),
      n_expected_ge1 = w[dig_exp_snv * ctcf_rate_ratio >= 1, .N], lambda_expected_ge1 = lam(w[dig_exp_snv * ctcf_rate_ratio >= 1, p_ctcf_within]),
      obs_snv = sum(w$dig_obs_snv), exp_snv = round(sum(w$dig_exp_snv * w$ctcf_rate_ratio), 1)), fill = TRUE)
    cal[[f]][method == "ctcf_within", obs_exp_snv := round(obs_snv / exp_snv, 3)]
  }
  par(mfrow = c(1, 3))
  for (m in c("adwgs", "ofml", "dig")) {
    y <- switch(m, adwgs = x[, .(p = fifelse(is.na(p_adwgs), 1, p_adwgs), hi = exp_adwgs >= 1 & !is.na(exp_adwgs))],
                   ofml = x[tested_ofml == TRUE, .(p = p_ofml, hi = ofml_muts >= 3)],
                   dig = x[tested_dig == TRUE, .(p = p_dig, hi = dig_exp >= 1)])
    if (nrow(y) < 10) { plot.new(); title(paste(f, m, "n<10")); next }
    y <- y[order(p)][, e := ppoints(.N)]
    plot(-log10(y$e), -log10(pmax(y$p, 1e-300)), pch = 16, cex = .3, col = ifelse(y$hi, "black", "grey70"),
         main = sprintf("%s %s  lambda %.2f (exp>=1 %.2f)", f, m, lam(y$p), lam(y[hi == TRUE, p])),
         xlab = "Expected -log10 P (all tested)", ylab = "Observed -log10 P"); abline(0, 1, col = "red")
  }
}
dev.off()

## locus clusters across families (candidate elements within 1 kb)
X <- rbindlist(allx, fill = TRUE)
cand_ids <- X[consensus | sig_adwgs_pf | sig_ofml_pf | sig_dig_pf, id]
X[, `:=`(locus_id = NA_character_, locus_families = NA_character_)]
if (!is.null(bed) && length(cand_ids)) {
  sp <- bed[id %in% cand_ids, .(chr = chr[1], s = min(start0) + 1L, e = max(end)), by = .(id, family)]
  gr <- GRanges(sp$chr, IRanges(sp$s, sp$e)); red <- reduce(gr + 1000L)
  k <- findOverlaps(gr, red, select = "first", ignore.strand = TRUE)
  sp[, locus_id := sprintf("%s:%d-%d", as.character(seqnames(red))[k], start(red)[k] + 1000L, end(red)[k] - 1000L)]
  sp[, locus_families := paste(sort(unique(family)), collapse = ","), by = locus_id]
  X[sp, on = "id", `:=`(locus_id = i.locus_id, locus_families = i.locus_families)]
}
for (f in fams) fwrite(X[family == f], file.path("combined", paste0(f, ".tsv")), sep = "\t")
S <- rbindlist(summ)[order(family)]; fwrite(S, "combined/family_summary.tsv", sep = "\t")
fwrite(rbindlist(cal, fill = TRUE)[order(family)], "combined/calibration.tsv", sep = "\t")
fwrite(X[consensus == TRUE][order(family, -n_methods_sig, q_adwgs)], "combined/consensus_candidates.tsv", sep = "\t")
fwrite(X[sig_adwgs_pf | sig_ofml_pf | sig_dig_pf | consensus][order(locus_id, family)], "combined/any_method_hits.tsv", sep = "\t")
if (length(strata)) { fwrite(rbindlist(strata), "combined/ctcf_within_strata.tsv", sep = "\t"); print(rbindlist(strata)) }
print(S); print(rbindlist(cal, fill = TRUE)[, .(family, method, n_tested, lambda_all_tested, lambda_expected_ge1, lambda_fitted_only, lambda_p_lt1_conditional, obs_exp_snv, obs_exp_indel)])

## pre-specified subsets
if (!is.na(arg(6))) {
  sb <- fread(arg(6)); ss <- list(); sc <- list()
  for (s in unique(sb$subset)) {
    pf <- sb[subset == s, family[1]]; if (is.null(allx[[pf]])) next
    y <- copy(X[family == pf & id %in% sb[subset == s, element_id]]); if (!nrow(y)) next
    setnames(y, c("q_adwgs", "q_ofml", "q_ofml_full", "q_dig"), c("q_adwgs_family", "q_ofml_family", "q_ofml_full_family", "q_dig_family"))
    bh(y); call_sig(y)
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
