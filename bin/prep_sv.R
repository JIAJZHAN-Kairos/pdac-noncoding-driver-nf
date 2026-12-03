#!/usr/bin/env Rscript
# SV breakpoints -> ActiveDriverWGS input (each breakpoint = one 1-bp "indel", ref = hg38 base, alt = "-",
# so ActiveDriverWGS models it without trinucleotide context).
# Manifest columns: donor source set format file key
#   esvee : GRCh38 Esvee somatic VCF (file inside esvee_vcfs.tar); FILTER == PASS, SVTYPE DEL/DUP/INV/BND
#           with a MATEID (single breakends and INS excluded); one breakpoint per breakend record
#   pcawg : PCAWG consensus SV 1.6 bedpe (GRCh37) inside the tgz (key = member); both ends
#   icgc  : ICGC release 28 structural_somatic_mutation (GRCh37), rows of icgc_sample_id == key,
#           unique by sv_id; chr_from_bkpt and chr_to_bkpt
# GRCh37 positions lifted to hg38 (one hit, same chromosome set). Breakpoints deduplicated per donor;
# optional per-donor collapse of breakpoints closer than collapse_bp (0 = off).
# Sets: primary = set 'primary'; all = primary + sensitivity.
# Outputs: sv_primary/<chr>.rds, sv_all/<chr>.rds (every chromosome, possibly empty),
#          sv_breakpoints.tsv.gz, sv_donor_summary.tsv, sv_prep_summary.tsv
# Args: manifest esvee_vcfs.tar pcawg.tgz icgc_dir hg19ToHg38.over.chain.gz collapse_bp
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer)
  library(BSgenome.Hsapiens.UCSC.hg38) })
a <- commandArgs(TRUE); collapse_bp <- as.integer(a[6])
chroms <- paste0("chr", c(1:22, "X", "Y"))
g <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
man <- fread(a[1]); S <- list(); S$manifest_rows <- nrow(man); S$manifest_donors <- uniqueN(man$donor)
stopifnot(all(man$format %in% c("esvee", "pcawg", "icgc")), all(man$set %in% c("primary", "sensitivity")))
nchr <- function(x) { x <- sub("^chr", "", as.character(x)); x[x == "23"] <- "X"; x[x == "24"] <- "Y"; paste0("chr", x) }

## esvee (hg38)
untar(a[2], exdir = ".")
es <- man[format == "esvee"]
bp_es <- rbindlist(lapply(seq_len(nrow(es)), function(i) {
  v <- fread(cmd = paste("gzip -dc", shQuote(es$file[i]), "| grep -v '^#'"), header = FALSE, sep = "\t",
             select = c(1, 2, 7, 8), col.names = c("chr", "pos", "filter", "info"), colClasses = list(character = 1))
  if (!nrow(v)) return(NULL)
  v[, svtype := sub(".*SVTYPE=([^;]+).*", "\\1", info)]
  v <- v[filter == "PASS" & svtype %in% c("DEL", "DUP", "INV", "BND") & grepl("(^|;)MATEID=", info)]
  v[, .(donor = es$donor[i], chr = nchr(chr), pos = as.integer(pos), build = "hg38")]
}))
S$esvee_files <- nrow(es); S$esvee_breakpoints <- nrow(bp_es)

## pcawg consensus (hg19)
pc <- man[format == "pcawg"]
dir.create("pcawg"); untar(a[3], files = unique(pc$key), exdir = "pcawg")
bp_pc <- rbindlist(lapply(seq_len(nrow(pc)), function(i) {
  b <- fread(cmd = paste("gzip -dc", shQuote(file.path("pcawg", pc$key[i]))), colClasses = list(character = c("chrom1", "chrom2")))
  if (!nrow(b)) return(NULL)
  rbind(b[, .(donor = pc$donor[i], chr = nchr(chrom1), pos = as.integer(end1), build = "hg19")],
        b[, .(donor = pc$donor[i], chr = nchr(chrom2), pos = as.integer(end2), build = "hg19")])
}))
S$pcawg_files <- nrow(pc); S$pcawg_breakpoints <- nrow(bp_pc)

## icgc release 28 (hg19)
ic <- man[format == "icgc"]
bp_ic <- rbindlist(lapply(unique(ic$file), function(f) {
  k <- ic[file == f]
  x <- fread(cmd = paste("gzip -dc", shQuote(file.path(a[4], f))), sep = "\t",
             select = c("icgc_sample_id", "sv_id", "chr_from", "chr_from_bkpt", "chr_to", "chr_to_bkpt", "assembly_version"),
             colClasses = list(character = c("chr_from", "chr_to")))
  x <- unique(x[icgc_sample_id %in% k$key], by = c("icgc_sample_id", "sv_id"))
  stopifnot(all(x$assembly_version == "GRCh37"))
  x[, donor := k$donor[match(icgc_sample_id, k$key)]]
  rbind(x[, .(donor, chr = nchr(chr_from), pos = as.integer(chr_from_bkpt), build = "hg19")],
        x[, .(donor, chr = nchr(chr_to), pos = as.integer(chr_to_bkpt), build = "hg19")])
}))
S$icgc_breakpoints <- nrow(bp_ic)

## lift hg19 -> hg38 (single hit, width 1)
h19 <- rbind(bp_pc, bp_ic)[chr %in% chroms & !is.na(pos)]
chain_txt <- file.path(tempdir(), "hg19ToHg38.over.chain")
system(paste("gzip -dc", shQuote(a[5]), ">", shQuote(chain_txt)))
lo <- liftOver(GRanges(h19$chr, IRanges(h19$pos, width = 1L)), import.chain(chain_txt))
one <- which(lengths(lo) == 1L); lu <- unlist(lo[one])
h38 <- data.table(donor = h19$donor[one], chr = as.character(seqnames(lu)), pos = start(lu), build = "hg38")
S$hg19_breakpoints <- nrow(h19); S$hg19_lifted <- nrow(h38)

bp <- rbind(bp_es, h38)[chr %in% chroms & !is.na(pos) & pos >= 1L]
bp <- bp[pos <= seqlengths(g)[chr]]
bp <- unique(bp[, .(donor, chr, pos)])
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
ds <- unique(man[, .(donor, source, set)])
stopifnot(!anyDuplicated(ds$donor))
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
