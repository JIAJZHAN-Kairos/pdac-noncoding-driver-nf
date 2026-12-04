#!/usr/bin/env Rscript
# Build PCAWG-style test elements on GRCh38 (element definition v3, WP3a clean-up).
#  - Protein-coding families rebuilt on GENCODE v41 with the PCAWG rules
#    (Rheinbay et al. 2020 Nature, Supplementary Note section 4):
#      cds      : CDS (+ stop codon) bases collapsed per gene
#      pc_ss    : intronic 6 bp at donor / 20 bp at acceptor, per gene, minus CDS
#      utr5     : 5'UTR bases per gene, minus CDS, pc_ss
#      utr3     : 3'UTR bases per gene, minus CDS, pc_ss, utr5
#      promcore : TSS +/-200 bp, per gene, minus CDS, pc_ss (PCAWG rule: overlaps utr5 by design)
#      prom_ext : TSS -2,000 to -201 bp (upstream), per gene, minus CDS, pc_ss, utr5, utr3, promcore
#    TSSs come from protein-coding transcripts without the GENCODE tag mRNA_start_NF
#    (5' end not found: their first base is not a TSS).
#  - Other PCAWG families lifted hg19 -> hg38 from grch37.PCAWG_noncoding.bed
#    (Dig download of the Rheinbay 2020 element universe):
#      enhancers, lncrna.ncrna, lncrna.promCore, smallrna.ncrna : minus all gene-anchored bases
#        (CDS, pc_ss, utr5, utr3, promcore, prom_ext)
#      mirna_pre / mirna_mat : miRBase entries only (TJU predicted miRNAs dropped), minus CDS
#      mirna.prom : minus CDS
#  - pdac_ocr: Dhara et al. 2021 Nat Commun (GSE124229) ATAC peaks of EpCAM-sorted PDAC tumour cells
#    (hg19). Peaks overlapping a protein-coding promoter window (TSS -2,000 / +200 bp) are promoter-proximal
#    and are not tested (whole peak out; no holes cut at TSSs). Distal peaks minus gene-anchored bases.
#    element_id = pdac_ocr::<chr38>:<peak start0>-<peak end>::<nearest gene>::<gene id> (hg38 peak span).
#  - All elements: hg38 assembly gaps and ENCODE blacklist ENCFF356LFX removed; then
#      * segments < 20 bp dropped in region families built by subtraction
#        (promcore, prom_ext, enhancers, lncrna_*, smallrna_ncrna, pdac_ocr);
#      * elements shorter than 50 bp in total dropped (20 bp for pc_ss, utr5, utr3; no limit for mirna_*).
#    GIAB v3.3 low-mappability/segdup bases recorded per element (flag; PCAWG-style post-filter later).
# Output BED: 0-based half-open. Audit tables: element_audit.tsv, family_overlap_bp.tsv, key_loci_check.tsv,
#   element_filter_audit.tsv, pdac_ocr_annotation.tsv (1:1 with the BED), pdac_ocr_peak_audit.tsv (every peak).
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
args <- commandArgs(trailingOnly = TRUE)
res <- if (length(args)) args[1] else "."
out <- "elements"; dir.create(out, showWarnings = FALSE)
chroms <- paste0("chr", c(1:22, "X", "Y"))
logf <- file.path(out, "build_log.txt"); cat("", file = logf)
say <- function(...) { m <- paste0(...); message(m); cat(m, "\n", file = logf, append = TRUE) }

cs <- fread(file.path(res, "hg38.chrom.sizes"), header = FALSE)[V1 %in% chroms]
SI <- Seqinfo(cs$V1, cs$V2, genome = "hg38")
G <- function(chr, s, e, nm = NULL) { g <- GRanges(chr, IRanges(s, e), seqinfo = SI); if (!is.null(nm)) names(g) <- nm; g }
# per-group subtraction, vectorised: intersect each range with the complement of g
setdiff_by <- function(u, g) {
  u <- unstrand(u); comp <- gaps(reduce(unstrand(g))); comp <- comp[strand(comp) == "*"]
  h <- findOverlaps(u, comp)
  r <- pintersect(u[queryHits(h)], comp[subjectHits(h)])
  l <- reduce(split(r, names(u)[queryHits(h)])); l[lengths(l) > 0]
}
per_gene <- function(gr) { l <- reduce(split(unstrand(gr), names(gr))); l[lengths(l) > 0] }
glob <- function(l) reduce(unlist(l, use.names = FALSE))
clip <- function(d) { d[, `:=`(start = pmax(1L, start), end = pmin(seqlengths(SI)[chr], end))]; d[end >= start] }

## ---------- GENCODE v41 (protein-coding lines only) ----------
say("Reading GENCODE v41 GTF (protein_coding genes)")
gtf <- fread(cmd = paste("gzip -dc", shQuote(file.path(res, "gencode.v41.annotation.gtf.gz")),
                         "| grep -v '^#' | grep 'gene_type \"protein_coding\"'",
                         "| awk -F'\\t' '$3==\"transcript\"||$3==\"exon\"||$3==\"CDS\"||$3==\"stop_codon\"||$3==\"UTR\"'"),
             sep = "\t", header = FALSE, quote = "",
             col.names = c("chr","src","feature","start","end","score","strand","frame","attr"))
gtf <- gtf[chr %in% chroms]
ga <- function(a, key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", a)
gtf[, `:=`(gene_id = ga(attr, "gene_id"), gene_type = ga(attr, "gene_type"),
           transcript_type = ga(attr, "transcript_type"), transcript_id = ga(attr, "transcript_id"),
           gene_name = ga(attr, "gene_name"),
           start_nf = grepl('tag "mRNA_start_NF"', attr, fixed = TRUE),
           basic = grepl('tag "basic"', attr, fixed = TRUE),
           mane = grepl('tag "MANE_Select"', attr, fixed = TRUE))]
gtf[, attr := NULL]
gtf <- gtf[!grepl("_PAR_Y$", gene_id)]
pc <- gtf[gene_type == "protein_coding" & transcript_type == "protein_coding"]
rm(gtf); invisible(gc())
say("protein-coding genes: ", uniqueN(pc$gene_id), "; protein-coding transcripts: ", uniqueN(pc$transcript_id))
genes <- unique(pc[, .(gene_id, gene_name)])
mk <- function(d) G(d$chr, d$start, d$end, d$gene_id)

cds <- per_gene(mk(pc[feature %in% c("CDS", "stop_codon")])); CDS <- glob(cds)

ex <- pc[feature == "exon"][order(transcript_id, start)]
ex[, `:=`(nstart = data.table::shift(start, type = "lead"), n = .N, i = seq_len(.N)), by = transcript_id]
it <- ex[i < n]
ssd <- rbind(
  it[strand == "+", .(chr, start = end + 1L, end = end + 6L, gene_id)],          # donor (+)
  it[strand == "+", .(chr, start = nstart - 20L, end = nstart - 1L, gene_id)],   # acceptor (+)
  it[strand == "-", .(chr, start = nstart - 6L, end = nstart - 1L, gene_id)],    # donor (-)
  it[strand == "-", .(chr, start = end + 1L, end = end + 20L, gene_id)])         # acceptor (-)
ssd <- ssd[end >= start]
pc_ss <- setdiff_by(unlist(per_gene(mk(ssd))), CDS); PCSS <- glob(pc_ss)

# GENCODE UTR features include the stop codon, so the coding span for 5'/3' assignment is CDS only
span <- pc[feature == "CDS", .(cmin = min(start), cmax = max(end)), by = transcript_id]
utr <- merge(pc[feature == "UTR"], span, by = "transcript_id")
utr[, side := fifelse((strand == "+" & end < cmin) | (strand == "-" & start > cmax), "5",
               fifelse((strand == "+" & start > cmax) | (strand == "-" & end < cmin), "3", NA_character_))]
say("UTR segments not classifiable as 5'/3': ", sum(is.na(utr$side)))
stopifnot(mean(is.na(utr$side)) < 0.001)
utr5 <- setdiff_by(unlist(per_gene(mk(utr[side == "5"]))), c(CDS, PCSS)); U5 <- glob(utr5)
utr3 <- setdiff_by(unlist(per_gene(mk(utr[side == "3"]))), c(CDS, PCSS, U5)); U3 <- glob(utr3)

## ---------- promoters ----------
tx <- pc[feature == "transcript"]
tx[, tss := fifelse(strand == "+", start, end)]
core_win <- function(t) clip(t[, .(chr, start = tss - 200L, end = tss + 200L, gene_id)])
prom_of <- function(t) setdiff_by(unlist(per_gene(mk(core_win(t)))), c(CDS, PCSS))
tss_ok <- tx[start_nf == FALSE]
v_all <- prom_of(tx); v_bas <- prom_of(tx[basic == TRUE])
promcore <- prom_of(tss_ok); PROM <- glob(promcore)
say("promcore TSS sets (transcripts / genes / bp): all protein-coding ", nrow(tx), " / ", length(v_all), " / ", sum(width(glob(v_all))),
    "; without mRNA_start_NF (used) ", nrow(tss_ok), " / ", length(promcore), " / ", sum(width(PROM)),
    "; basic only ", sum(tx$basic), " / ", length(v_bas), " / ", sum(width(glob(v_bas))))
say("transcripts tagged mRNA_start_NF: ", sum(tx$start_nf), " (", round(100 * mean(tx$start_nf), 1), "%); promcore bp removed vs all: ",
    sum(width(setdiff(glob(v_all), PROM))), "; genes with no promcore (all transcripts start_NF): ",
    length(setdiff(names(v_all), names(promcore))))
rm(v_all, v_bas)
pe <- clip(tss_ok[, .(chr, start = fifelse(strand == "+", tss - 2000L, tss + 201L),
                      end = fifelse(strand == "+", tss - 201L, tss + 2000L), gene_id)])
prom_ext <- setdiff_by(unlist(per_gene(mk(pe))), c(CDS, PCSS, U5, U3, PROM)); PEXT <- glob(prom_ext)
# promoter window for classifying ATAC peaks: TSS -2,000 / +200 (strand-aware)
PROMWIN <- reduce(G(tss_ok$chr, pmax(1L, fifelse(tss_ok$strand == "+", tss_ok$tss - 2000L, tss_ok$tss - 200L)),
                    pmin(seqlengths(SI)[tss_ok$chr], fifelse(tss_ok$strand == "+", tss_ok$tss + 200L, tss_ok$tss + 2000L))))
GENE_ANCH <- reduce(c(CDS, PCSS, U5, U3, PROM, PEXT))

## ---------- PCAWG hg19 families, lifted ----------
say("Lifting PCAWG hg19 elements")
chain_txt <- file.path(tempdir(), "hg19ToHg38.over.chain")
system(paste("gzip -dc", shQuote(file.path(res, "hg19ToHg38.over.chain.gz")), ">", shQuote(chain_txt)))
ch <- import.chain(chain_txt)
pb <- fread(file.path(res, "grch37.PCAWG_noncoding.bed"), header = FALSE, sep = "\t",
            col.names = c("chr","start","end","name","score","strand","ts","te","rgb","nb","bsz","bst"))
pb[, family := sub("::.*", "", name)]
keepfam <- c("enhancers","lncrna.ncrna","lncrna.promCore","smallrna.ncrna","mirna_pre","mirna_mat","mirna.prom")
pb <- pb[family %in% keepfam]
say("PCAWG hg19 elements per family: ", paste(names(table(pb$family)), table(pb$family), collapse = "; "))
pb[, src := tstrsplit(name, "::", keep = 2L)]
tju <- pb[family %in% c("mirna_pre", "mirna_mat") & grepl("^tju", src)]
say("miRNA: dropped TJU predicted entries: ", paste(names(table(tju$family)), table(tju$family), collapse = "; "),
    "; kept miRBase: ", paste(names(table(pb[family %in% c("mirna_pre","mirna_mat") & grepl("^mirbase", src), family])),
                              table(pb[family %in% c("mirna_pre","mirna_mat") & grepl("^mirbase", src), family]), collapse = "; "))
pb <- pb[!(family %in% c("mirna_pre", "mirna_mat") & !grepl("^mirbase", src))]
blk <- pb[, .(bstart = start + as.integer(strsplit(bst, ",")[[1]]),
              bwidth = as.integer(strsplit(bsz, ",")[[1]])), by = .(name, family, chr)]
blk[, chr := paste0("chr", sub("^chr", "", chr))]
blk[, bid := .I]
lo <- liftOver(GRanges(blk$chr, IRanges(blk$bstart + 1L, width = blk$bwidth)), ch)
lu <- unlist(lo)
lt <- data.table(bid = rep(seq_along(lo), lengths(lo)), chr38 = as.character(seqnames(lu)),
                 start = start(lu), end = end(lu))
bs <- lt[, .(nchr = uniqueN(chr38), chr38 = chr38[1], w = sum(end - start + 1L)), by = bid]
blk <- merge(blk, bs, by = "bid", all.x = TRUE)
blk[, ok := !is.na(nchr) & nchr == 1 & chr38 %in% chroms & w / bwidth >= 0.95 & w / bwidth <= 1.05]
el <- blk[, .(bp19 = sum(bwidth), bp_ok = sum(bwidth[ok]), nchr38 = uniqueN(chr38[ok])), by = .(name, family)]
el[, keep := bp_ok / bp19 >= 0.95 & nchr38 == 1]
la <- el[, .(n_hg19 = .N, n_kept = sum(keep), bp_hg19 = sum(bp19), bp_kept = sum(bp_ok[keep])), by = family]
fwrite(la, file.path(out, "liftover_audit_by_family.tsv"), sep = "\t"); print(la)
fwrite(el, file.path(out, "liftover_audit_elements.tsv.gz"), sep = "\t")
lg <- merge(lt[bid %in% blk[ok == TRUE & name %in% el[keep == TRUE, name], bid]],
            blk[, .(bid, name, family)], by = "bid")
lift_family <- function(fam, sub_gr) {
  x <- lg[family == fam]; setdiff_by(G(x$chr38, x$start, x$end, x$name), sub_gr)
}

## ---------- PDAC tumour-cell open chromatin (optional) ----------
ocr_f <- file.path(res, "pdac_atac_dhara2021_hg19.bed")
pdac_ocr <- NULL
if (file.exists(ocr_f)) {
  oc <- fread(ocr_f, header = FALSE, col.names = c("chr", "start0", "end"))[chr %in% chroms]
  oc[, `:=`(pid = .I, w = end - start0, peak_hg19 = sprintf("%s:%d-%d", chr, start0, end))]
  lo2 <- liftOver(GRanges(oc$chr, IRanges(oc$start0 + 1L, oc$end)), ch)
  lu2 <- unlist(lo2)
  lt2 <- data.table(pid = rep(seq_along(lo2), lengths(lo2)), chr38 = as.character(seqnames(lu2)),
                    start = start(lu2), end = end(lu2))
  s2 <- lt2[, .(nchr = uniqueN(chr38), chr38 = chr38[1], s38 = min(start), e38 = max(end),
                w38 = sum(end - start + 1L)), by = pid]
  oc <- merge(oc, s2, by = "pid", all.x = TRUE)
  oc[, lift_ok := !is.na(nchr) & nchr == 1 & chr38 %in% chroms & w38 / w >= 0.95 & w38 / w <= 1.05]
  ok <- oc[lift_ok == TRUE]
  okg <- G(ok$chr38, ok$s38, ok$e38)
  ok[, proximal := overlapsAny(okg, PROMWIN)]
  dn <- distanceToNearest(okg, G(tss_ok$chr, tss_ok$tss, tss_ok$tss), ignore.strand = TRUE)
  ok[queryHits(dn), `:=`(near_gene_id = tss_ok$gene_id[subjectHits(dn)], near_dist = mcols(dn)$distance)]
  ok[, near_gene := genes$gene_name[match(near_gene_id, genes$gene_id)]]
  ok[, element_id := sprintf("pdac_ocr::%s:%d-%d::%s::%s", chr38, s38 - 1L, e38, near_gene, near_gene_id)]
  # distinct hg19 peaks can lift onto the same hg38 span (hg19 duplications collapsed in hg38): one element, both hg19 ids kept
  dup <- ok[duplicated(element_id) | duplicated(element_id, fromLast = TRUE)]
  if (nrow(dup)) {
    say("hg19 peaks lifting onto an identical hg38 span (collapsed to one element): ",
        paste(dup[, paste(peak_hg19, collapse = "+"), by = element_id]$V1, collapse = "; "))
    hj <- ok[, .(peak_hg19_all = paste(peak_hg19, collapse = ";")), by = element_id]
    oc[pid %in% ok[duplicated(element_id), pid], lift_ok := FALSE]
    oc[pid %in% ok[duplicated(element_id), pid], collapsed := TRUE]
    ok <- ok[!duplicated(element_id)][, peak_hg19 := hj$peak_hg19_all[match(element_id, hj$element_id)]]
  }
  say("PDAC ATAC peaks (hg19): ", nrow(oc), "; lifted to hg38: ", nrow(ok), "; promoter-proximal (TSS -2kb/+200): ",
      sum(ok$proximal), "; distal: ", sum(!ok$proximal))
  x <- merge(lt2[pid %in% ok[proximal == FALSE, pid]], ok[, .(pid, element_id)], by = "pid")
  xg <- G(x$chr38, x$start, x$end, x$element_id)
  say("distal peaks touching gene-anchored bases (exon/UTR/splice; subtracted): ",
      uniqueN(names(xg)[overlapsAny(xg, GENE_ANCH)]))
  pdac_ocr <- setdiff_by(xg, GENE_ANCH)
}

fams <- list(
  cds = cds, pc_ss = pc_ss, utr5 = utr5, utr3 = utr3, promcore = promcore, prom_ext = prom_ext,
  enhancers = lift_family("enhancers", GENE_ANCH),
  lncrna_ncrna = lift_family("lncrna.ncrna", GENE_ANCH),
  lncrna_promcore = lift_family("lncrna.promCore", GENE_ANCH),
  smallrna_ncrna = lift_family("smallrna.ncrna", GENE_ANCH),
  mirna_pre = lift_family("mirna_pre", CDS),
  mirna_mat = lift_family("mirna_mat", CDS),
  mirna_prom = lift_family("mirna.prom", CDS))
if (!is.null(pdac_ocr)) fams$pdac_ocr <- pdac_ocr

## ---------- masks ----------
gap <- fread(cmd = paste("gzip -dc", shQuote(file.path(res, "gap.txt.gz"))), header = FALSE)[V2 %in% chroms]
bl <- fread(cmd = paste("gzip -dc", shQuote(file.path(res, "ENCFF356LFX.bed.gz"))), header = FALSE)[V1 %in% chroms]
MASK <- reduce(c(G(gap$V2, gap$V3 + 1L, gap$V4), G(bl$V1, bl$V2 + 1L, bl$V3)))
lm <- fread(cmd = paste("gzip -dc", shQuote(file.path(res, "GRCh38_alllowmapandsegdupregions.bed.gz"))),
            header = FALSE)[V1 %in% chroms]
LOWMAP <- reduce(G(lm$V1, lm$V2 + 1L, lm$V3))
say("mask bp (gaps+blacklist): ", sum(width(MASK)), "; GIAB low-map/segdup bp: ", sum(width(LOWMAP)))

## ---------- mask, fragment filters, write ----------
SEGF <- c("promcore", "prom_ext", "enhancers", "lncrna_ncrna", "lncrna_promcore", "smallrna_ncrna", "pdac_ocr")
min_bp <- function(f) if (grepl("^mirna", f)) 0L else if (f %in% c("pc_ss", "utr5", "utr3")) 20L else 50L
gs <- tx[, .(strand = strand[1]), by = gene_id]; gstr <- setNames(gs$strand, gs$gene_id)
v41fam <- c("cds", "pc_ss", "utr5", "utr3", "promcore", "prom_ext")
rows <- list(); faud <- list()
for (f in names(fams)) {
  n_in <- length(fams[[f]])
  l <- setdiff_by(unlist(fams[[f]]), MASK)
  u <- unlist(l); nm0 <- unique(names(u))
  seg_drop <- 0L
  if (f %in% SEGF) { k <- width(u) >= 20L; seg_drop <- sum(!k); u <- u[k] }
  tot <- tapply(width(u), names(u), sum)
  keepn <- names(tot)[tot >= min_bp(f)]
  short <- setdiff(names(tot), keepn)
  u <- u[names(u) %in% keepn]; nm <- names(u)
  faud[[f]] <- data.table(family = f, elements_built = n_in, lost_to_mask = n_in - length(nm0),
                          segments_lt20_dropped = seg_drop, elements_lost_to_segment_filter = length(nm0) - length(tot),
                          min_element_bp = min_bp(f), elements_below_min_bp = length(short), elements_final = length(keepn))
  if (f %in% v41fam) {
    gid <- nm; gname <- genes$gene_name[match(nm, genes$gene_id)]; std <- unname(gstr[nm])
    eid <- paste(f, gid, gname, sep = "::")
  } else {
    p <- tstrsplit(nm, "::", fill = NA)  # e.g. lncrna.ncrna::gencode::NAME::ENSG ; pdac_ocr::chr1:s-e::GENE::ENSG
    gname <- p[[3]]; gid <- if (length(p) >= 4) p[[4]] else NA_character_
    std <- "."; eid <- paste(f, sub("^[^:]+::", "", nm), sep = "::")
  }
  h <- findOverlaps(u, LOWMAP); lmbp <- numeric(length(u))
  if (length(h)) {
    w <- width(pintersect(u[queryHits(h)], LOWMAP[subjectHits(h)]))
    a <- tapply(w, queryHits(h), sum); lmbp[as.integer(names(a))] <- a
  }
  rows[[f]] <- data.table(chr = as.character(seqnames(u)), start0 = start(u) - 1L, end = end(u),
                          element_id = eid, family = f, strand = std, gene_id = gid, symbol = gname, lowmap_bp = lmbp)
  say(f, ": elements ", uniqueN(eid), ", segments ", length(u), ", bp ", sum(width(u)))
}
fwrite(rbindlist(faud), file.path(out, "element_filter_audit.tsv"), sep = "\t")
seg <- rbindlist(rows); setorder(seg, family, chr, start0)
info <- seg[, .(n_segments = .N, bp = sum(end - start0), lowmap_frac = round(sum(lowmap_bp) / sum(end - start0), 4),
                chr = chr[1]), by = .(element_id, family, gene_id, symbol)]
fwrite(seg[, .(chr, start0, end, element_id, family, strand)], file.path(out, "elements_hg38.bed"),
       sep = "\t", col.names = FALSE)
fwrite(info, file.path(out, "element_info_hg38.tsv"), sep = "\t")
summ <- info[, .(n_elements = .N, total_bp = as.numeric(sum(bp)), median_bp = as.numeric(median(bp)),
                 n_lowmap_gt50pct = sum(lowmap_frac > 0.5)), by = family]
pcawg_n <- c(cds = 20185, pc_ss = 18729, utr5 = 19188, utr3 = 19369, promcore = 20164, enhancers = 30816,
             lncrna_ncrna = 5580, lncrna_promcore = 5373)   # PCAWG GENCODE v19 element counts (DriverPower Methods)
summ[, pcawg_v19_n := pcawg_n[family]]
fwrite(summ, file.path(out, "family_summary.tsv"), sep = "\t"); print(summ)

## ---------- pdac_ocr annotation (after mask and filters, 1:1 with the BED) ----------
if (!is.null(pdac_ocr)) {
  po <- seg[family == "pdac_ocr", .(chr = chr[1], start0 = min(start0), end = max(end), bp = sum(end - start0),
                                    n_segments = .N, lowmap_frac = round(sum(lowmap_bp) / sum(end - start0), 4)), by = element_id]
  ann <- merge(po, ok[, .(element_id, peak_hg19, peak_chr38 = chr38, peak_start0 = s38 - 1L, peak_end = e38,
                          near_gene, near_gene_id, near_dist)], by = "element_id", all.x = TRUE)
  stopifnot(!anyNA(ann$peak_hg19))
  ann[, in_final_bed := TRUE]
  fwrite(ann, file.path(out, "pdac_ocr_annotation.tsv"), sep = "\t")
  if (!"collapsed" %in% names(oc)) oc[, collapsed := FALSE]
  pa <- merge(oc[, .(pid, peak_hg19, lift_ok, collapsed = collapsed %in% TRUE)], ok[, .(pid, element_id, proximal, near_gene, near_dist)], by = "pid", all.x = TRUE)
  pa[, status := fifelse(collapsed, "same_hg38_span_as_another_peak", fifelse(!lift_ok, "liftover_failed", fifelse(proximal, "promoter_proximal",
                 fifelse(element_id %in% ann$element_id, "in_final_bed", "removed_by_subtraction_mask_or_length"))))]
  fwrite(pa[, .(peak_hg19, element_id, status, near_gene, near_dist)], file.path(out, "pdac_ocr_peak_audit.tsv"), sep = "\t")
  say("pdac_ocr peak status: ", paste(names(table(pa$status)), table(pa$status), collapse = "; "))
}

## ---------- overlap matrix (all families) ----------
gl <- split(G(seg$chr, seg$start0 + 1L, seg$end), seg$family); gl <- endoapply(gl, reduce)
fn <- names(gl)
ovm <- sapply(fn, function(b) sapply(fn, function(a) if (a == b) sum(width(gl[[a]])) else sum(width(intersect(gl[[a]], gl[[b]])))))
fwrite(data.table(family = fn, ovm), file.path(out, "family_overlap_bp.tsv"), sep = "\t")
# overlap categories:
#  rule          : promcore x utr5 / utr3 (promcore subtracts CDS and pc_ss only, PCAWG); lncrna_ncrna x lncrna_promcore
#                  (PCAWG lncRNA promoters keep exon 1); mirna_mat within mirna_pre
#  mirna_vs_gene : miRNA families subtract CDS only (PCAWG), so intronic/UTR/promoter miRNAs overlap gene-anchored families
#  cross_source  : two independent non-gene-anchored annotations (enhancers, lncRNA, small RNA, miRNA promoters, ATAC)
#  conflict      : anything else touching a gene-anchored family (should be 0)
GA <- c("cds", "pc_ss", "utr5", "utr3", "promcore", "prom_ext")
rule <- c("promcore|utr5", "promcore|utr3", "mirna_mat|mirna_pre", "lncrna_ncrna|lncrna_promcore")
pairs <- CJ(a = fn, b = fn)[a < b]
pairs[, bp := mapply(function(x, y) ovm[x, y], a, b)]
pairs[, `:=`(frac_a = bp / diag(ovm)[a], frac_b = bp / diag(ovm)[b])]
pairs[, category := fifelse(paste(a, b, sep = "|") %in% rule, "rule",
                    fifelse((grepl("^mirna", a) & b %in% GA) | (grepl("^mirna", b) & a %in% GA), "mirna_vs_gene",
                    fifelse(a %in% GA | b %in% GA, "conflict", "cross_source")))]
fwrite(pairs[bp > 0][order(category, -bp)], file.path(out, "family_overlap_pairs.tsv"), sep = "\t")
say("family overlaps > 0 bp by category: ", paste(pairs[bp > 0, .(x = paste0(category, " ", .N, " pairs ", sum(bp), " bp")), by = category]$x, collapse = "; "))
capture.output(print(pairs[bp > 0][order(category, -bp)]), file = logf, append = TRUE)

## ---------- key loci ----------
mane <- tx[mane == TRUE]
kg <- c("TERT", "WDR74", "PLEKHS1", "FOXA1", "KRAS", "CDKN2A", "TP53", "SMAD4")
pts <- rbindlist(lapply(kg, function(gn) {
  m <- mane[gene_name == gn][1]
  if (is.na(m$chr)) return(NULL)
  up <- if (m$strand == "+") m$tss - 1000L else m$tss + 1000L
  data.table(locus = c(paste0(gn, "_MANE_TSS"), paste0(gn, "_TSS_up1kb")), chr = m$chr, pos = c(m$tss, up),
             expect_family = c("promcore", "prom_ext"), expect_symbol = gn)
}))
hs19 <- data.table(locus = c("PLEKHS1_hotspot_115511590", "PLEKHS1_hotspot_115511593"), chr = "chr10",
                   pos19 = c(115511590L, 115511593L), expect_family = "promcore|utr5", expect_symbol = "PLEKHS1")
l19 <- liftOver(GRanges(hs19$chr, IRanges(hs19$pos19, width = 1L)), ch)
hs19[, pos := as.integer(sapply(l19, function(g) if (length(g) == 1) start(g) else NA_integer_))]
pts <- rbind(pts, data.table(locus = c("TERT_C228T", "TERT_C250T", "WDR74_promoter_cohort_cluster", "KRAS_G12", "TP53_R273",
                                       "CDKN2A_exon2"),
                             chr = c("chr5", "chr5", "chr11", "chr12", "chr17", "chr9"),
                             pos = c(1295113L, 1295135L, 62841800L, 25245350L, 7673802L, 21971000L),
                             expect_family = c("promcore", "promcore", "promcore", "cds", "cds", "cds"),
                             expect_symbol = c("TERT", "TERT", "WDR74", "KRAS", "TP53", "CDKN2A")),
             hs19[, .(locus, chr, pos, expect_family, expect_symbol)])
sg <- G(seg$chr, seg$start0 + 1L, seg$end)
pts[, found := sapply(seq_len(.N), function(i) {
  if (is.na(pos[i])) return("liftover_failed")
  h <- subjectHits(findOverlaps(G(chr[i], pos[i], pos[i]), sg))
  if (!length(h)) return("none") else paste(unique(paste(seg$family[h], seg$symbol[h], sep = ":")), collapse = ",")
})]
pts[, masked := sapply(seq_len(.N), function(i) !is.na(pos[i]) && overlapsAny(G(chr[i], pos[i], pos[i]), MASK))]
pts[, pass := mapply(function(f, s, x) any(sapply(strsplit(f, "\\|")[[1]], function(ff) grepl(paste0("(^|,)", ff, ":", s, "(,|$)"), x))),
                     expect_family, expect_symbol, found)]
# an upstream point taken by a higher-priority gene-anchored family (e.g. a head-to-head neighbour's promoter) is correct by the hierarchy
pts[, shadowed := !pass & expect_family == "prom_ext" & grepl("(^|,)(cds|pc_ss|utr5|utr3|promcore):", found)]
pts[, pass := pass | shadowed]
fwrite(pts, file.path(out, "key_loci_check.tsv"), sep = "\t")
say("key loci check: ", sum(pts$pass), "/", nrow(pts), " pass")
capture.output(print(pts), file = logf, append = TRUE)

## ---------- DoD audit ----------
aud <- list()
if (!is.null(pdac_ocr)) {
  bid <- unique(seg[family == "pdac_ocr", element_id])
  aud$ocr_annotation_rows_eq_bed_elements <- nrow(ann) == length(bid)
  aud$ocr_annotation_ids_eq_bed_ids <- setequal(ann$element_id, bid)
  chk <- merge(ann[, .(element_id, a_chr = chr, a_s = start0, a_e = end, a_bp = bp)],
               seg[family == "pdac_ocr", .(b_chr = chr[1], b_s = min(start0), b_e = max(end), b_bp = sum(end - start0)), by = element_id], by = "element_id")
  aud$ocr_annotation_coords_eq_bed <- with(chk, all(a_chr == b_chr & a_s == b_s & a_e == b_e & a_bp == b_bp))
  aud$ocr_final_near_dist0 <- sum(ann$near_dist == 0, na.rm = TRUE)
  aud$ocr_final_overlapping_promoter_window <- sum(overlapsAny(G(ann$peak_chr38, ann$peak_start0 + 1L, ann$peak_end), PROMWIN))
}
aud$segments_lt20_in_region_families <- seg[family %in% SEGF & end - start0 < 20L, .N]
aud$non_mirna_elements_lt20bp <- info[!grepl("^mirna", family) & bp < 20L, .N]
aud$elements_below_family_min_bp <- info[, sum(bp < sapply(family, min_bp))]
aud$overlap_conflict_pairs <- pairs[bp > 0 & category == "conflict", .N]
aud$overlap_rule_pairs <- pairs[bp > 0 & category == "rule", .N]
aud$overlap_mirna_vs_gene_pairs <- pairs[bp > 0 & category == "mirna_vs_gene", .N]
aud$overlap_cross_source_pairs <- pairs[bp > 0 & category == "cross_source", .N]
aud$key_loci_failed <- sum(!pts$pass)
aud$key_loci_shadowed_by_neighbour <- sum(pts$shadowed)
fwrite(data.table(check = names(aud), value = unlist(aud)), file.path(out, "element_audit.tsv"), sep = "\t")
say("DoD audit:"); capture.output(print(data.table(check = names(aud), value = unlist(aud))), file = logf, append = TRUE)
print(data.table(check = names(aud), value = unlist(aud)))
say("done")
