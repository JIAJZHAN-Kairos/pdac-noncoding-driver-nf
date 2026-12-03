# pdac-noncoding-driver-nf

Recurrent non-coding element mutations in PDAC whole genomes, using one uniform element set and
three driver methods.

## Elements (GRCh38)
PCAWG element rules (Rheinbay et al. 2020 *Nature*, Supplementary Note 4), rebuilt on GENCODE v41
(`bin/build_elements.R`):

| family | definition |
|---|---|
| cds | CDS + stop codon, collapsed per gene |
| pc_ss | intronic 6 bp donor / 20 bp acceptor, minus CDS |
| utr5 | 5'UTR minus CDS, pc_ss |
| utr3 | 3'UTR minus CDS, pc_ss, utr5 |
| promcore | TSS ±200 bp of every protein-coding transcript, minus CDS, pc_ss |
| enhancers, lncrna_*, smallrna_ncrna, mirna_* | PCAWG hg19 sets (`grch37.PCAWG_noncoding.bed`), lifted to hg38 (≥95% bp, one chromosome) |
| pdac_ocr | PDAC tumour-cell open chromatin: ATAC-seq atlas of EpCAM-sorted malignant cells from 54 resected PDAC (Dhara et al. 2021 *Nat Commun*, GSE124229), lifted to hg38 (95–105% width, one chromosome), minus cds, pc_ss, utr5, utr3, promcore; nearest protein-coding TSS recorded |

Assembly gaps and the ENCODE blacklist (ENCFF356LFX) are removed. GIAB v3.3 low-mappability /
segdup bases are recorded per element (post-filter flag).

## Mutations
One MAF → one mutation set (`bin/prep_mutations.R`): MNPs split to SNVs, REF checked against hg38,
duplicates removed per donor, donors with >90,000 mutations removed (30 mut/Mb).

## Methods
* **ActiveDriverWGS 1.2.1**: ±50 kb local background, blocks of elements per chromosome.
* **OncodriveFML**: CADD 1.6 PHRED (GRCh38) for element positions only, read remotely with
  `tabix -R`; signature from all mutations, normalised to whole-genome sites.
* **Dig**: pretrained Panc-AdenoCA map (hg19); elements and mutations lifted hg38 → hg19;
  `--max-muts-per-elt-per-sample 3`, `--scale-type genome`.

**SV breakpoints (optional, `--sv_manifest`, `--sv_dir`)**: ActiveDriverWGS on the same elements with each
breakpoint as a 1-bp event and a ±500 kb background (as in the PPCG 2026 prostate WGS study). Inputs: Esvee
(GRCh38) and PCAWG consensus SV 1.6 (GRCh37, lifted) = `sv_primary`; plus ICGC release 28 PACA-AU/CA
structural_somatic_mutation (GRCh37, lifted) = `sv_all` (sensitivity). `bin/combine_sv.R` reports per-family
BH, ≥ 3-donor and low-mappability flags and the caller composition of each candidate.

`bin/combine.R` applies BH within each family to each method (P = 1 where a method could not test
an element) and calls consensus = q < 0.1 with enrichment in ≥ 2 methods, plus PCAWG-style flags
(≥ 3 donors, > 50% low-mappability).

## Run
```
nextflow run JIAJZHAN-Kairos/pdac-noncoding-driver-nf \
  --maf mutations.maf --resources <dir> --store <dir> --outdir <dir> \
  --adwgs_container <image> --bgdata <bgdata root> [--chroms chr22]
```
`--resources` must hold the files listed in `params.resource_files` plus `hg38ToHg19.over.chain.gz`.
