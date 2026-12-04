#!/usr/bin/env Rscript
# Export the GRCh38 element set (elements_hg38.bed from build_elements.R) into the input
# formats of the three methods. One element = one element_id (possibly several segments,
# always one chromosome).
#   adwgs/elements_<chr>.tsv     chr, start (0-based), end, id
#   blocks/<chr>__<k>.ids        element ids per ActiveDriverWGS block
#   universe.tsv                 id, family (the full test family used for BH)
#   ofml/<family>.regions.tsv.gz OncodriveFML regions (1-based, no chr prefix)
#   cadd/<chr>.bed               padded, merged regions for the CADD subset (no chr prefix)
#   dig/<family>.bed12           hg19 bed12 for Dig (segments lifted hg38 -> hg19)
#   dig_liftover_audit.tsv
# Args: elements_hg38.bed hg38ToHg19.over.chain.gz chroms(all|chr21,chr22) block_size [pilot genes, e.g. TERT,KRAS]
#   pilot genes: elements whose symbol (3rd id field) is listed are kept in addition to the chromosomes
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
a <- commandArgs(TRUE)
bed <- fread(a[1], header = FALSE, col.names = c("chr", "start0", "end", "id", "family", "strand"))
keep_chr <- if (a[3] == "all") paste0("chr", c(1:22, "X", "Y")) else strsplit(a[3], ",")[[1]]
block_size <- as.integer(a[4])
pilot <- if (length(a) >= 5 && nzchar(a[5])) strsplit(a[5], ",")[[1]] else character(0)
bed <- bed[chr %in% keep_chr | tstrsplit(id, "::", fill = NA, keep = 3L)[[1]] %in% pilot]
stopifnot(nrow(bed) > 0, bed[, uniqueN(chr), by = id][, all(V1 == 1L)])
message("segments ", nrow(bed), "; elements ", uniqueN(bed$id))

uni <- unique(bed[, .(id, family)])
stopifnot(!anyDuplicated(uni$id))
fwrite(uni, "universe.tsv", sep = "\t")

## ActiveDriverWGS
dir.create("adwgs"); dir.create("blocks")
for (ch in unique(bed$chr)) {
  x <- bed[chr == ch]
  fwrite(x[, .(chr, start = start0, end, id)], file.path("adwgs", paste0("elements_", ch, ".tsv")), sep = "\t")
  ids <- unique(x$id)
  grp <- ceiling(seq_along(ids) / block_size)
  for (k in unique(grp)) writeLines(ids[grp == k], file.path("blocks", sprintf("%s__%03d.ids", ch, k)))
}

## OncodriveFML regions (1-based inclusive; STRAND must be + or -)
dir.create("ofml")
info_sym <- function(id) { p <- tstrsplit(id, "::", fill = NA); s <- p[[3]]; ifelse(is.na(s) | s == "NA", id, s) }
for (f in unique(bed$family)) {
  x <- bed[family == f]
  out <- x[, .(CHROMOSOME = sub("^chr", "", chr), START = start0 + 1L, END = end,
               STRAND = fifelse(strand %in% c("+", "-"), strand, "+"), ELEMENT = id,
               SEGMENT = paste0(id, "_", seq_len(.N)), SYMBOL = info_sym(id)), by = NULL]
  fwrite(out, file.path("ofml", paste0(f, ".regions.tsv.gz")), sep = "\t")
}

## CADD subset regions: +/-25 bp, merged within 1 kb (fewer remote range requests)
dir.create("cadd")
g <- reduce(GRanges(bed$chr, IRanges(pmax(1L, bed$start0 + 1L - 25L), bed$end + 25L)), min.gapwidth = 1000L)
for (ch in unique(as.character(seqnames(g)))) {
  x <- g[seqnames(g) == ch]
  fwrite(data.table(sub("^chr", "", ch), start(x) - 1L, end(x)), file.path("cadd", paste0(sub("^chr", "", ch), ".bed")),
         sep = "\t", col.names = FALSE)
}
message("CADD regions: ", length(g), " intervals, ", sum(width(g)), " bp")

## Dig: lift each segment to hg19; keep an element only if every segment lifts to one
## hg19 interval of the same width on the same chromosome (strict, so the tested
## territory is identical across methods).
dir.create("dig")
chain_txt <- file.path(tempdir(), "hg38ToHg19.over.chain")
system(paste("gzip -dc", shQuote(a[2]), ">", shQuote(chain_txt)))
ch <- import.chain(chain_txt)
seg <- bed[, .(chr, s = start0 + 1L, e = end, id, family, sid = .I)]
lo <- liftOver(GRanges(seg$chr, IRanges(seg$s, seg$e)), ch)
lu <- unlist(lo)
lt <- data.table(sid = rep(seq_along(lo), lengths(lo)), chr19 = as.character(seqnames(lu)), s19 = start(lu), e19 = end(lu))
ls <- lt[, .(n = .N, chr19 = chr19[1], s19 = min(s19), e19 = max(e19), w = sum(e19 - s19 + 1L)), by = sid]
seg <- merge(seg, ls, by = "sid", all.x = TRUE)
seg[, ok := !is.na(n) & n == 1L & w == (e - s + 1L) & chr19 %in% paste0("chr", c(1:22, "X", "Y"))]
el <- seg[, .(all_ok = all(ok), nchr = uniqueN(chr19[ok])), by = .(id, family)]
el[, dig_ok := all_ok & nchr == 1L]
fwrite(el[, .(n_elements = .N, n_lifted = sum(dig_ok)), by = family], "dig_liftover_audit.tsv", sep = "\t")
good <- seg[id %in% el[dig_ok == TRUE, id]]
for (f in unique(good$family)) {
  x <- good[family == f]
  gr <- GRanges(x$chr19, IRanges(x$s19, x$e19)); names(gr) <- x$id
  rl <- reduce(split(gr, names(gr)))
  u <- unlist(rl)
  d <- data.table(id = names(u), chr = as.character(seqnames(u)), s0 = start(u) - 1L, e = end(u))
  setorder(d, id, s0)
  b <- d[, .(chrom = sub("^chr", "", chr[1]), start = min(s0), end = max(e), name = id[1], score = 0L, strand = ".",
             thickStart = min(s0), thickEnd = max(e), rgb = 0L, blockCount = .N,
             blockSizes = paste0(paste(e - s0, collapse = ","), ","),
             blockStarts = paste0(paste(s0 - min(s0), collapse = ","), ",")), by = id][, id := NULL]
  setorder(b, chrom, start)
  fwrite(b, file.path("dig", paste0(f, ".bed12")), sep = "\t", col.names = FALSE)
}
print(fread("dig_liftover_audit.tsv"))
