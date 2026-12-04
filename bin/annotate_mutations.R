#!/usr/bin/env Rscript
# Per-mutation annotation used by the combine step (element mutation profiles and post-filter flags).
# Input: ofml_mutations.tsv.gz from prep_mutations.R (CHROMOSOME POSITION REF ALT SAMPLE; GRCh38, no chr prefix;
#        '-' indels; insertion POSITION = first base after the anchor).
# Output: mut_annot.tsv.gz  chr pos end vt donor repeat_indel ref alt   (ref/alt as in the input, '-' for indels)
#   pos..end : hg38 1-based span used for element overlap (SNV: the base; DEL: the deleted bases;
#              INS: the first base after the insertion point)
#   repeat_indel (indels only): the indel lies in a reference repeat of its own unit:
#      homopolymer (unit 1 bp) spanning >= 6 reference bases, or a short tandem repeat (unit 2-6 bp) spanning
#      >= max(3 units, 8 bp) of reference sequence (deleted bases included, inserted bases not)
# Args: ofml_mutations.tsv.gz
suppressPackageStartupMessages({ library(data.table); library(Biostrings); library(BSgenome.Hsapiens.UCSC.hg38) })
a <- commandArgs(TRUE)
g <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
m <- fread(cmd = paste("gzip -dc", shQuote(a[1])), colClasses = list(character = "CHROMOSOME"))
m[, chr := paste0("chr", CHROMOSOME)]
m[, vt := fifelse(REF == "-", "INS", fifelse(ALT == "-", "DEL", "SNV"))]
m[, `:=`(pos = POSITION, end = fifelse(vt == "DEL", POSITION + nchar(REF) - 1L, POSITION))]
m[, repeat_indel := NA]
ix <- which(m$vt != "SNV")
if (length(ix)) {
  W <- 60L
  x <- m[ix, .(chr, pos, vt, s = fifelse(vt == "DEL", REF, ALT), len = fifelse(vt == "DEL", nchar(REF), nchar(ALT)))]
  # reference: W bases before the indel site, then (DEL) the deleted bases, then W bases after
  x[, `:=`(ws = pmax(1L, pos - W), we = pmin(seqlengths(g)[chr], pos + fifelse(vt == "DEL", len, 0L) + W - 1L))]
  sq <- as.character(getSeq(g, x$chr, x$ws, x$we))
  per <- function(s) { n <- nchar(s); for (p in seq_len(min(n, 6L))) if (n %% p == 0L && strrep(substr(s, 1L, p), n %/% p) == s) return(p); n }
  rep_len <- function(ref, site, s, del) {
    # site: 1-based index in ref of the first base after the insertion point / first deleted base
    p <- per(s); if (p > 6L) return(c(p, 0L))
    u <- strsplit(substr(s, 1L, p), "")[[1]]; r <- strsplit(ref, "")[[1]]; n <- length(r)
    f <- 0L; j <- site
    while (j <= n && r[j] == u[(f %% p) + 1L]) { f <- f + 1L; j <- j + 1L }
    b <- 0L; j <- site - 1L
    while (j >= 1L && r[j] == u[((p - 1L - b) %% p) + 1L]) { b <- b + 1L; j <- j - 1L }
    c(p, f + b)
  }
  site <- x$pos - x$ws + 1L
  rr <- vapply(seq_len(nrow(x)), function(i) rep_len(sq[i], site[i], x$s[i], x$vt[i] == "DEL"), integer(2))
  unit <- rr[1, ]; span <- rr[2, ]
  m[ix, repeat_indel := (unit == 1L & span >= 6L) | (unit >= 2L & unit <= 6L & span >= pmax(3L * unit, 8L))]
}
fwrite(m[, .(chr, pos, end, vt, donor = SAMPLE, repeat_indel, ref = REF, alt = ALT)], "mut_annot.tsv.gz", sep = "\t")
s <- m[, .(n = .N, repeat_indel = sum(repeat_indel %in% TRUE)), by = vt]
fwrite(s, "mut_annot_summary.tsv", sep = "\t"); print(s)
