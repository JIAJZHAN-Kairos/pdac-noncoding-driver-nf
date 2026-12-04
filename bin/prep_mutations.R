#!/usr/bin/env Rscript
# One shared mutation set for all three methods, from the IntOGen v2 WGS MAF (GRCh38).
#  - chromosomes 1-22, X, Y; DNP/TNP/ONP split into single-base SNVs (ref != alt)
#  - REF checked against BSgenome hg38; mismatching records dropped and counted
#  - duplicates removed per donor (DONOR = patient); donors with > max_muts mutations
#    removed (90,000 = 30 mut/Mb, ActiveDriverWGS / PCAWG hypermutator rule)
# Outputs
#   adwgs/<chr>.rds              chr, pos1, pos2, ref, alt, patient (VCF-anchored indels)
#   ofml_mutations.tsv.gz        CHROMOSOME POSITION REF ALT SAMPLE ('-' indels, no chr)
#   dig_mutations_hg19.bed       CHROM START0 END REF ALT SAMPLE (hg19 via liftOver, no chr)
#   donor_summary.tsv, prep_summary.tsv
# Args: mutations.maf hg38ToHg19.over.chain.gz max_muts
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer)
  library(BSgenome.Hsapiens.UCSC.hg38) })
setDTthreads(4)
a <- commandArgs(TRUE); max_muts <- as.integer(a[3])
g <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
S <- list()
m <- fread(a[1], select = c("DONOR", "SOURCE", "Chromosome", "Start_Position", "End_Position", "Variant_Type",
                            "Reference_Allele", "Tumor_Seq_Allele2"), colClasses = list(character = c("Chromosome")))
setnames(m, c("donor", "source", "chr", "start", "end", "vt", "ref", "alt"))
S$maf_rows <- nrow(m); S$maf_donors <- uniqueN(m$donor)
m <- m[chr %in% c(1:22, "X", "Y")]; m[, chr := paste0("chr", chr)]
S$rows_main_chroms <- nrow(m)

# split MNPs
mnp <- m[vt %in% c("DNP", "TNP", "ONP")]
if (nrow(mnp)) {
  stopifnot(all(nchar(mnp$ref) == nchar(mnp$alt)), all(mnp$end - mnp$start + 1L == nchar(mnp$ref)))
  mnp[, k := .I]
  sp <- mnp[, .(i = seq_len(nchar(ref))), by = .(k, donor, source, chr, start, ref, alt)]
  sp[, `:=`(pos = start + i - 1L, r = substr(ref, i, i), x = substr(alt, i, i))]
  sp <- sp[r != x, .(donor, source, chr, start = pos, end = pos, vt = "SNP", ref = r, alt = x)]
  S$mnp_records <- nrow(mnp); S$mnp_to_snv <- nrow(sp)
  m <- rbind(m[!vt %in% c("DNP", "TNP", "ONP")], sp)
}
stopifnot(all(m$vt %in% c("SNP", "INS", "DEL")))
m <- m[vt != "SNP" | (nchar(ref) == 1L & nchar(alt) == 1L & ref != alt)]
m <- m[vt != "DEL" | (alt == "-" & nchar(ref) == end - start + 1L)]
m <- m[vt != "INS" | (ref == "-" & alt != "-" & end == start + 1L)]

# REF check against hg38 (SNV base; deleted bases)
snv <- m$vt == "SNP"; del <- m$vt == "DEL"
ref_ok <- rep(TRUE, nrow(m))
ref_ok[snv] <- as.character(getSeq(g, m$chr[snv], m$start[snv], m$start[snv])) == toupper(m$ref[snv])
ref_ok[del] <- as.character(getSeq(g, m$chr[del], m$start[del], m$end[del])) == toupper(m$ref[del])
S$ref_mismatch_snv <- sum(!ref_ok & snv); S$ref_mismatch_del <- sum(!ref_ok & del)
m <- m[ref_ok]
m[, `:=`(ref = toupper(ref), alt = toupper(alt))]

m <- unique(m, by = c("donor", "chr", "start", "end", "ref", "alt"))
S$after_dedup <- nrow(m)
dn <- m[, .(n = .N, snv = sum(vt == "SNP"), ins = sum(vt == "INS"), del = sum(vt == "DEL"), source = source[1]), by = donor]
dn[, hypermutator_removed := n > max_muts]
fwrite(dn[order(-n)], "donor_summary.tsv", sep = "\t")
m <- m[!donor %in% dn[hypermutator_removed == TRUE, donor]]
S$donors_hypermutator_removed <- sum(dn$hypermutator_removed); S$donors_kept <- uniqueN(m$donor); S$mutations_kept <- nrow(m)
setorder(m, chr, start)

## ActiveDriverWGS: VCF-anchored indels
ins <- m$vt == "INS"; del <- m$vt == "DEL"
anc_pos <- ifelse(ins, m$start, ifelse(del, m$start - 1L, m$start))
anc <- character(nrow(m)); w <- ins | del
anc[w] <- as.character(getSeq(g, m$chr[w], anc_pos[w], anc_pos[w]))
ad <- data.table(chr = m$chr,
                 pos1 = ifelse(w, anc_pos, m$start),
                 pos2 = ifelse(del, m$end, ifelse(ins, anc_pos, m$start)),
                 ref = ifelse(del, paste0(anc, m$ref), ifelse(ins, anc, m$ref)),
                 alt = ifelse(del, anc, ifelse(ins, paste0(anc, m$alt), m$alt)),
                 patient = m$donor)
dir.create("adwgs")
for (ch in unique(ad$chr)) saveRDS(as.data.frame(ad[chr == ch]), file.path("adwgs", paste0(ch, ".rds")))

## OncodriveFML: '-' notation; insertion position = first base after the anchor
fml <- data.table(CHROMOSOME = sub("^chr", "", m$chr), POSITION = ifelse(ins, m$start + 1L, m$start),
                  REF = m$ref, ALT = m$alt, SAMPLE = m$donor)
fwrite(fml, "ofml_mutations.tsv.gz", sep = "\t")

## Dig: hg19, zero-based; SNV [pos-1,pos), DEL [start-1,end), INS [anchor, anchor+1)
lift_from <- GRanges(m$chr, IRanges(ifelse(ins, m$start + 1L, m$start), ifelse(ins, m$start + 1L, m$end)),
                     strand = "+")   # '+' input so that blocks inverted in hg19 come back as '-' (with '*' they stay '*')
chain_txt <- file.path(tempdir(), "hg38ToHg19.over.chain")
system(paste("gzip -dc", shQuote(a[2]), ">", shQuote(chain_txt)))
lo <- liftOver(lift_from, import.chain(chain_txt))
one <- lengths(lo) == 1L
lu <- unlist(lo[one]); idx <- which(one)
okw <- width(lu) == width(lift_from[idx]) & as.character(seqnames(lu)) %in% paste0("chr", c(1:22, "X", "Y"))
lu <- lu[okw]; idx <- idx[okw]
# blocks lifted onto the minus strand (inverted in hg19): alleles reverse-complemented; for an insertion the hg19
# base after the insertion point is the one the hg38 anchor maps to, i.e. start(lu) + 1
rc <- function(x) ifelse(x == "-", x, as.character(reverseComplement(DNAStringSet(x))))
neg <- as.character(strand(lu)) == "-"
ref19 <- m$ref[idx]; alt19 <- m$alt[idx]
ref19[neg] <- rc(ref19[neg]); alt19[neg] <- rc(alt19[neg])
ins19 <- ins[idx]; st <- start(lu); st[neg & ins19] <- st[neg & ins19] + 1L
dig <- data.table(CHROM = sub("^chr", "", as.character(seqnames(lu))), START = st - 1L,
                  END = ifelse(ins19, st, end(lu)), REF = ref19, ALT = alt19, SAMPLE = m$donor[idx])
S$dig_lifted <- nrow(dig); S$dig_not_lifted <- nrow(m) - nrow(dig); S$dig_minus_strand_revcomp <- sum(neg)
fwrite(dig, "dig_mutations_hg19.bed", sep = "\t", col.names = FALSE)

S$snv <- sum(m$vt == "SNP"); S$ins <- sum(ins); S$del <- sum(del)
fwrite(data.table(item = names(S), value = unlist(S)), "prep_summary.tsv", sep = "\t")
print(fread("prep_summary.tsv"))
