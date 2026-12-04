#!/usr/bin/env Rscript
# SV junctions -> breakpoints -> ActiveDriverWGS input (each breakpoint = one 1-bp "indel", ref = hg38 base, alt = "-",
# so ActiveDriverWGS models it without trinucleotide context).
# Manifest columns: donor source set format file key
#   esvee : GRCh38 Esvee somatic VCF (file inside esvee_vcfs.tar); FILTER == PASS, breakend pairs joined by
#           ID <-> MATEID (SGL and INS excluded; a PASS breakend whose mate is not PASS is dropped)
#   pcawg : PCAWG consensus SV 1.6 bedpe (GRCh37) inside the tgz (key = member); end1 / end2
#   icgc  : ICGC release 28 structural_somatic_mutation (GRCh37), rows of icgc_sample_id == key,
#           unique by sv_id; chr_from_bkpt / chr_to_bkpt
# GRCh37 ends lifted to hg38 one by one (exactly one hit); a junction is kept only if both ends lift. Exact duplicate
# junctions within a donor dropped. Then three artefact filters (removed records written to audit files):
#   1. recurrent junctions (as pdac-fishhook-nf prep_events.R): both ends within +/- jtol bp of a junction of
#      >= jmin donors (own donor included; same chromosome pair, canonical end order)
#   2. recurrent breakpoints: a breakpoint within +/- btol bp of breakpoints of >= bmin donors (Esvee calls the same
#      base in unrelated tumours at GC-rich / subtelomeric / Alu sites; such breakpoints are removed, the junction's
#      other end is kept)
#   3. L1-linked junctions: either end within l1_pad bp of a known L1 source element (somatic L1 transductions,
#      e.g. TTC28); the whole junction is removed
# Breakpoints deduplicated per donor; optional per-donor collapse of breakpoints closer than collapse_bp (0 = off).
# Sets: primary = set 'primary'; all = primary + sensitivity.
# Outputs: sv_primary/<chr>.rds, sv_all/<chr>.rds (every chromosome, possibly empty),
#          sv_breakpoints.tsv.gz, sv_removed_junctions.tsv.gz, sv_removed_breakpoints.tsv.gz,
#          sv_filter_by_source.tsv, sv_donor_summary.tsv, sv_prep_summary.tsv
# Args: manifest esvee_vcfs.tar pcawg.tgz icgc_dir hg19ToHg38.over.chain.gz collapse_bp
#       jtol jmin btol bmin line_elements.38.csv l1_pad
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer)
  library(BSgenome.Hsapiens.UCSC.hg38) })
a <- commandArgs(TRUE); collapse_bp <- as.integer(a[6])
jtol <- as.integer(a[7]); jmin <- as.integer(a[8]); btol <- as.integer(a[9]); bmin <- as.integer(a[10])
l1_file <- a[11]; l1_pad <- as.integer(a[12])
chroms <- paste0("chr", c(1:22, "X", "Y"))
g <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
man <- fread(a[1]); S <- list(); S$manifest_rows <- nrow(man); S$manifest_donors <- uniqueN(man$donor)
stopifnot(all(man$format %in% c("esvee", "pcawg", "icgc")), all(man$set %in% c("primary", "sensitivity")))
nchr <- function(x) { x <- sub("^chr", "", as.character(x)); x[x == "23"] <- "X"; x[x == "24"] <- "Y"; paste0("chr", x) }
info_field <- function(info, key) {
  m <- regmatches(info, regexec(paste0("(^|;)", key, "=([^;]+)"), info))
  vapply(m, function(z) if (length(z) == 3) z[3] else NA_character_, "")
}

## esvee (hg38): junctions from breakend pairs
untar(a[2], exdir = ".")
es <- man[format == "esvee"]
jx_es <- rbindlist(lapply(seq_len(nrow(es)), function(i) {
  v <- fread(cmd = paste("gzip -dc", shQuote(es$file[i]), "| grep -v '^#'"), header = FALSE, sep = "\t",
             select = c(1, 2, 3, 7, 8), col.names = c("chr", "pos", "id", "filter", "info"),
             colClasses = list(character = c(1, 3)))
  if (!nrow(v)) return(NULL)
  v <- v[filter == "PASS"]
  v[, `:=`(svtype = info_field(info, "SVTYPE"), mate = info_field(info, "MATEID"))]
  v <- v[svtype %in% c("DEL", "DUP", "INV", "BND") & !is.na(mate)]
  m <- merge(v[, .(id, chr1 = chr, pos1 = pos, mate)], v[, .(id2 = id, chr2 = chr, pos2 = pos)], by.x = "mate", by.y = "id2")
  m <- m[id < mate]
  if (!nrow(m)) return(NULL)
  m[, .(donor = es$donor[i], chr1 = nchr(chr1), pos1 = as.integer(pos1), chr2 = nchr(chr2), pos2 = as.integer(pos2), build = "hg38")]
}))
S$esvee_files <- nrow(es); S$esvee_junctions <- nrow(jx_es)

## pcawg consensus (hg19)
pc <- man[format == "pcawg"]
dir.create("pcawg"); untar(a[3], files = unique(pc$key), exdir = "pcawg")
jx_pc <- rbindlist(lapply(seq_len(nrow(pc)), function(i) {
  b <- fread(cmd = paste("gzip -dc", shQuote(file.path("pcawg", pc$key[i]))), colClasses = list(character = c("chrom1", "chrom2")))
  if (!nrow(b)) return(NULL)
  b[, .(donor = pc$donor[i], chr1 = nchr(chrom1), pos1 = as.integer(end1), chr2 = nchr(chrom2), pos2 = as.integer(end2), build = "hg19")]
}))
S$pcawg_files <- nrow(pc); S$pcawg_junctions <- nrow(jx_pc)

## icgc release 28 (hg19)
ic <- man[format == "icgc"]
jx_ic <- rbindlist(lapply(unique(ic$file), function(f) {
  k <- ic[file == f]
  x <- fread(cmd = paste("gzip -dc", shQuote(file.path(a[4], f))), sep = "\t",
             select = c("icgc_sample_id", "sv_id", "chr_from", "chr_from_bkpt", "chr_to", "chr_to_bkpt", "assembly_version"),
             colClasses = list(character = c("chr_from", "chr_to")))
  x <- unique(x[icgc_sample_id %in% k$key], by = c("icgc_sample_id", "sv_id"))
  stopifnot(all(x$assembly_version == "GRCh37"))
  x[, .(donor = k$donor[match(icgc_sample_id, k$key)], chr1 = nchr(chr_from), pos1 = as.integer(chr_from_bkpt),
        chr2 = nchr(chr_to), pos2 = as.integer(chr_to_bkpt), build = "hg19")]
}))
S$icgc_junctions <- nrow(jx_ic)

## lift hg19 ends -> hg38 (one hit each; both ends required)
chain_txt <- file.path(tempdir(), "hg19ToHg38.over.chain")
system(paste("gzip -dc", shQuote(a[5]), ">", shQuote(chain_txt)))
chain <- import.chain(chain_txt)
lift <- function(chr, pos) {
  ok <- chr %in% chroms & !is.na(pos) & pos >= 1L; n <- length(chr)
  out <- data.table(chr = rep(NA_character_, n), pos = rep(NA_integer_, n))
  lo <- liftOver(GRanges(chr[ok], IRanges(pos[ok], width = 1L)), chain)
  one <- lengths(lo) == 1L; lu <- unlist(lo[one]); idx <- which(ok)[one]
  out[idx, `:=`(chr = as.character(seqnames(lu)), pos = start(lu))]
  out
}
h19 <- rbind(jx_pc, jx_ic)
e1 <- lift(h19$chr1, h19$pos1); e2 <- lift(h19$chr2, h19$pos2)
h19[, `:=`(chr1 = e1$chr, pos1 = e1$pos, chr2 = e2$chr, pos2 = e2$pos)]
S$hg19_junctions <- nrow(h19); h19 <- h19[!is.na(chr1) & !is.na(chr2)]; S$hg19_junctions_both_ends_lifted <- nrow(h19)

ds <- unique(man[, .(donor, source, set)])
stopifnot(!anyDuplicated(ds$donor))
jx <- rbind(jx_es, h19)[chr1 %in% chroms & chr2 %in% chroms & pos1 >= 1L & pos2 >= 1L]
jx <- jx[pos1 <= seqlengths(g)[chr1] & pos2 <= seqlengths(g)[chr2]]
jx <- unique(jx[, .(donor, chr1, pos1, chr2, pos2)])
jx <- merge(jx, ds, by = "donor")
jx[, j := .I]
S$junctions_unique <- nrow(jx)

## filter 1: recurrent junctions across donors (both ends within +/- jtol)
sw <- jx$chr1 > jx$chr2 | (jx$chr1 == jx$chr2 & jx$pos1 > jx$pos2)
cj <- data.table(k = jx$j, donor = jx$donor, c1 = fifelse(sw, jx$chr2, jx$chr1), p1 = fifelse(sw, jx$pos2, jx$pos1),
                 c2 = fifelse(sw, jx$chr1, jx$chr2), p2 = fifelse(sw, jx$pos1, jx$pos2))
x <- cj[, .(k, c1, s = p1 - jtol, e = p1 + jtol, c2, p2)]; setkey(x, c1, s, e)
y <- cj[, .(k2 = k, donor2 = donor, c1, s = p1, e = p1, c2b = c2, p2b = p2)]
hit <- foverlaps(y, x, by.x = c("c1", "s", "e"), type = "within", nomatch = 0L)[c2 == c2b & abs(p2 - p2b) <= jtol]
rec <- hit[, .(rec_donors = uniqueN(donor2)), by = k]
jx[, rec_donors := 1L]; jx[match(rec$k, j), rec_donors := rec$rec_donors]

## filter 3: L1-linked junctions (either end within l1_pad of a known L1 source element)
l1 <- fread(l1_file)[, .(chr = Chromosome, s = PosStart - l1_pad, e = PosEnd + l1_pad)]; setkey(l1, chr, s, e)
endhit <- function(ch, p) unique(foverlaps(data.table(k = seq_along(ch), chr = ch, s = p, e = p), l1, nomatch = 0L)$k)
jx[, l1_linked := FALSE][unique(c(endhit(chr1, pos1), endhit(chr2, pos2))), l1_linked := TRUE]
jx[, reason := fifelse(rec_donors >= jmin, "recurrent_junction", fifelse(l1_linked, "l1_linked", NA_character_))]
fwrite(jx[!is.na(reason)], "sv_removed_junctions.tsv.gz", sep = "\t")
S$junctions_removed_recurrent <- jx[reason == "recurrent_junction", .N]; S$junctions_removed_l1_linked <- jx[reason == "l1_linked", .N]
jk <- jx[is.na(reason)]

## breakpoints (both ends), then filter 2: recurrent breakpoints across donors (+/- btol)
bp <- unique(rbind(jk[, .(donor, chr = chr1, pos = pos1)], jk[, .(donor, chr = chr2, pos = pos2)]))
S$breakpoints_from_kept_junctions <- nrow(bp)
xb <- bp[, .(i = .I, chr, s = pos - btol, e = pos + btol)]; setkey(xb, chr, s, e)
yb <- bp[, .(donor2 = donor, chr, s = pos, e = pos)]
hb <- foverlaps(yb, xb, type = "within", nomatch = 0L)[, .(bp_donors = uniqueN(donor2)), by = i]
bp[, bp_donors := 1L][hb$i, bp_donors := hb$bp_donors]
fwrite(merge(bp[bp_donors >= bmin], ds, by = "donor")[order(chr, pos)], "sv_removed_breakpoints.tsv.gz", sep = "\t")
S$breakpoints_removed_recurrent <- bp[bp_donors >= bmin, .N]
bp <- bp[bp_donors < bmin][, bp_donors := NULL]
fs <- rbind(jx[!is.na(reason), .(n = .N, unit = "junctions"), by = .(source, reason)],
            merge(fread("sv_removed_breakpoints.tsv.gz")[, .(donor)], ds, by = "donor")[, .(n = .N, unit = "breakpoints", reason = "recurrent_breakpoint"), by = source],
            jk[, .(n = .N, unit = "junctions", reason = "kept"), by = source], use.names = TRUE)
fwrite(fs[order(source, unit, reason)], "sv_filter_by_source.tsv", sep = "\t")
S$breakpoints_unique <- nrow(bp)
if (collapse_bp > 0L) {
  setorder(bp, donor, chr, pos)
  bp[, keep := { k <- logical(.N); last <- -Inf; for (j in seq_len(.N)) if (pos[j] - last > collapse_bp) { k[j] <- TRUE; last <- pos[j] }; k },
     by = .(donor, chr)]
  bp <- bp[keep == TRUE][, keep := NULL]
}
bp[, ref := as.character(getSeq(g, chr, pos, pos))]
bp <- bp[ref %in% c("A", "C", "G", "T")]
S$breakpoints_final <- nrow(bp)
bp <- merge(bp, ds, by = "donor")
setorder(bp, chr, pos)
fwrite(bp[, .(donor, source, set, chr, pos)], "sv_breakpoints.tsv.gz", sep = "\t")
dsum <- merge(ds, bp[, .(breakpoints = .N), by = donor], by = "donor", all.x = TRUE)
dsum[is.na(breakpoints), breakpoints := 0L]
fwrite(dsum[order(-breakpoints)], "sv_donor_summary.tsv", sep = "\t")
for (st in c("primary", "all")) {
  x <- if (st == "primary") bp[set == "primary"] else bp
  dir.create(paste0("sv_", st))
  for (ch in chroms) {
    y <- x[chr == ch]
    saveRDS(data.frame(chr = y$chr, pos1 = y$pos, pos2 = y$pos, ref = y$ref, alt = rep("-", nrow(y)), patient = y$donor,
                       stringsAsFactors = FALSE), file.path(paste0("sv_", st), paste0(ch, ".rds")))
  }
  S[[paste0(st, "_donors")]] <- uniqueN(x$donor); S[[paste0(st, "_breakpoints")]] <- nrow(x)
}
S$donors_zero_breakpoints <- sum(dsum$breakpoints == 0L)
fwrite(data.table(item = names(S), value = unlist(S)), "sv_prep_summary.tsv", sep = "\t")
print(fread("sv_prep_summary.tsv"))
print(dsum[, .(donors = .N, median_bp = as.numeric(median(breakpoints)), max_bp = max(breakpoints)), by = .(set, source)])
