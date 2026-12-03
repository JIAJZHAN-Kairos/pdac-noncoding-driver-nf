#!/usr/bin/env Rscript
# Build PCAWG-style test elements on GRCh38.
#  - Protein-coding families rebuilt on GENCODE v41 with the PCAWG rules
#    (Rheinbay et al. 2020 Nature, Supplementary Note section 4):
#      cds      : CDS (+ stop codon) bases collapsed per gene
#      pc_ss    : intronic 6 bp at donor / 20 bp at acceptor, per gene, minus CDS
#      utr5     : 5'UTR bases per gene, minus CDS, pc_ss
#      utr3     : 3'UTR bases per gene, minus CDS, pc_ss, utr5
#      promcore : TSS +/-200 bp of every protein-coding transcript, per gene, minus CDS, pc_ss
#  - Other PCAWG families lifted hg19 -> hg38 from grch37.PCAWG_noncoding.bed
#    (Dig download of the Rheinbay 2020 element universe):
#      enhancers (minus CDS, as PCAWG); lncrna.ncrna / lncrna.promCore / smallrna.ncrna
#      (minus CDS, pc_ss, utr5, utr3, promcore, as PCAWG); mirna_pre / mirna_mat / mirna.prom (minus CDS).
#  - All elements: hg38 assembly gaps and ENCODE blacklist ENCFF356LFX removed.
#    GIAB v3.3 low-mappability/segdup bases recorded per element (flag; PCAWG-style post-filter later).
# Output BED: 0-based half-open.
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

## ---------- GENCODE v41 ----------
say("Reading GENCODE v41 GTF")
gtf <- fread(cmd = paste("gzip -dc", shQuote(file.path(res, "gencode.v41.annotation.gtf.gz")), "| grep -v '^#'"),
             sep = "\t", header = FALSE, quote = "",
             col.names = c("chr","src","feature","start","end","score","strand","frame","attr"))
gtf <- gtf[chr %in% chroms & feature %in% c("transcript","exon","CDS","stop_codon","UTR")]
ga <- function(a, key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", a)
gtf[, `:=`(gene_id = ga(attr, "gene_id"), gene_type = ga(attr, "gene_type"),
           transcript_type = ga(attr, "transcript_type"), transcript_id = ga(attr, "transcript_id"),
           gene_name = ga(attr, "gene_name"))]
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

tx <- pc[feature == "transcript"]
tx[, tss := fifelse(strand == "+", start, end)]
prom <- tx[, .(chr, start = pmax(1L, tss - 200L), end = pmin(seqlengths(SI)[chr], tss + 200L), gene_id)]
promcore <- setdiff_by(unlist(per_gene(mk(prom))), c(CDS, PCSS)); PROM <- glob(promcore)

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
GENE_ANCH <- reduce(c(CDS, PCSS, U5, U3, PROM))
lift_family <- function(fam, sub_gr) {
  x <- lg[family == fam]; setdiff_by(G(x$chr38, x$start, x$end, x$name), sub_gr)
}
## ---------- PDAC tumour-cell open chromatin (optional) ----------
# Dhara et al. 2021 Nat Commun (GSE124229 atlas): ATAC-seq of EpCAM-sorted malignant cells from
# 54 resected PDAC, hg19. Each peak is one element: lifted with the same 95-105% one-chromosome
# rule, then minus CDS, pc_ss, utr5, utr3, promcore (non-redundant with the gene-anchored families).
# Nearest protein-coding TSS is recorded for annotation only.
ocr_f <- file.path(res, "pdac_atac_dhara2021_hg19.bed")
pdac_ocr <- NULL
if (file.exists(ocr_f)) {
  oc <- fread(ocr_f, header = FALSE, col.names = c("chr", "start0", "end"))[chr %in% chroms]
  oc[, `:=`(pid = .I, w = end - start0, hg19 = sprintf("%s:%d-%d", chr, start0 + 1L, end))]
  lo2 <- liftOver(GRanges(oc$chr, IRanges(oc$start0 + 1L, oc$end)), ch)
  lu2 <- unlist(lo2)
  lt2 <- data.table(pid = rep(seq_along(lo2), lengths(lo2)), chr38 = as.character(seqnames(lu2)),
                    start = start(lu2), end = end(lu2))
  s2 <- lt2[, .(nchr = uniqueN(chr38), chr38 = chr38[1], s38 = min(start), e38 = max(end),
                w38 = sum(end - start + 1L)), by = pid]
  oc <- merge(oc, s2, by = "pid", all.x = TRUE)
  oc[, ok := !is.na(nchr) & nchr == 1 & chr38 %in% chroms & w38 / w >= 0.95 & w38 / w <= 1.05]
  say("PDAC ATAC peaks (hg19): ", nrow(oc), "; lifted to hg38: ", sum(oc$ok))
  ok <- oc[ok == TRUE]
  dn <- distanceToNearest(G(ok$chr38, ok$s38, ok$e38), G(tx$chr, tx$tss, tx$tss), ignore.strand = TRUE)
  ok[queryHits(dn), `:=`(near_gene_id = tx$gene_id[subjectHits(dn)], near_dist = mcols(dn)$distance)]
  ok[, near_gene := genes$gene_name[match(near_gene_id, genes$gene_id)]]
  ok[, name := paste("pdac_ocr", hg19, near_gene, near_gene_id, sep = "::")]
  x <- merge(lt2[pid %in% ok$pid], ok[, .(pid, name)], by = "pid")
  pdac_ocr <- setdiff_by(G(x$chr38, x$start, x$end, x$name), GENE_ANCH)
  fwrite(ok[, .(hg19, chr38, start38 = s38, end38 = e38, near_gene, near_gene_id, near_dist,
                kept_after_gene_anchored = name %in% names(pdac_ocr))],
         file.path(out, "pdac_ocr_annotation.tsv"), sep = "\t")
  say("PDAC ATAC elements after removing gene-anchored bases: ", length(pdac_ocr))
}

fams <- list(
  cds = cds, pc_ss = pc_ss, utr5 = utr5, utr3 = utr3, promcore = promcore,
  enhancers = lift_family("enhancers", CDS),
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

## ---------- write ----------
gs <- tx[, .(strand = strand[1]), by = gene_id]; gstr <- setNames(gs$strand, gs$gene_id)
v41fam <- c("cds","pc_ss","utr5","utr3","promcore")
rows <- list()
for (f in names(fams)) {
  l <- setdiff_by(unlist(fams[[f]]), MASK)
  u <- unlist(l); nm <- names(u)
  if (f %in% v41fam) {
    gid <- nm; gname <- genes$gene_name[match(nm, genes$gene_id)]; std <- unname(gstr[nm])
    eid <- paste(f, gid, gname, sep = "::")
  } else {
    p <- tstrsplit(nm, "::", fill = NA)  # e.g. lncrna.ncrna::gencode::NAME::ENSG ; enhancers::chr1:...::NA::NA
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
gax <- seg[family %in% v41fam]
gl <- split(G(gax$chr, gax$start0 + 1L, gax$end), gax$family)
ovm <- sapply(names(gl), function(a) sapply(names(gl), function(b)
  if (a == b) 0 else sum(width(intersect(gl[[a]], gl[[b]])))))
say("pairwise overlap bp among v41 families (expect all 0):")
capture.output(print(ovm), file = logf, append = TRUE); print(ovm)
say("done")
