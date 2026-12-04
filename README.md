# pdac-noncoding-driver-nf

Recurrent non-coding element mutations in PDAC whole genomes, using one uniform element set and
three driver methods.

## Elements (GRCh38, definition v4)
PCAWG element rules (Rheinbay et al. 2020 *Nature*, Supplementary Note 4), rebuilt on GENCODE v41
(`bin/build_elements.R`). Precedence: cds > pc_ss > utr5 > utr3 > promcore > prom_ext; every other family
minus all of them ("gene-anchored"), except miRNA families (minus CDS only, as PCAWG).

| family | definition |
|---|---|
| cds | CDS + stop codon, collapsed per gene |
| pc_ss | intronic 6 bp donor / 20 bp acceptor, minus CDS |
| utr5 | 5'UTR minus CDS, pc_ss |
| utr3 | 3'UTR minus CDS, pc_ss, utr5 |
| promcore | TSS ±200 bp, minus CDS, pc_ss (overlaps utr5 by the PCAWG rule) |
| prom_ext | TSS −2,000 to −201 bp (upstream), minus CDS, pc_ss, utr5, utr3, promcore |
| lncrna_ncrna | GENCODE v41 lncRNA exons (gene_type and transcript_type lncRNA), collapsed per gene, minus gene-anchored |
| lncrna_promcore | GENCODE v41 lncRNA TSS ±200 bp (transcripts without `mRNA_start_NF`), per gene, minus gene-anchored |
| enhancers, smallrna_ncrna | PCAWG hg19 sets (`grch37.PCAWG_noncoding.bed`), lifted to hg38 (≥95% bp, one chromosome), minus gene-anchored |
| mirna_pre, mirna_mat | PCAWG miRBase entries only (TJU predicted miRNAs dropped), lifted, minus CDS |
| mirna_prom | PCAWG miRNA promoters, lifted, minus CDS |
| pdac_ocr | distal PDAC tumour-cell open chromatin: ATAC peaks of EpCAM-sorted malignant cells from 54 resected PDAC (Dhara et al. 2021 *Nat Commun*, GSE124229), lifted to hg38 (95–105% width, one chromosome); peaks touching a protein-coding promoter window (TSS −2 kb/+200 bp) are not tested; distal peaks minus gene-anchored. `element_id = pdac_ocr::<chr38>:<start0>-<end>::<nearest gene>::<gene id>` (hg38 peak span) |
| ctcf_sites | ENCODE CTCF IDR peaks (Panc1 and 11 normal pancreas tissue experiments, GRCh38) merged; regions bound in Panc1 or ≥3 tissues; best JASPAR MA0139.2 match per region (log-odds score with P ≤ 1e-4, either strand); element = motif ±20 bp; sites touching gene-anchored bases are not tested. `element_id = ctcf_sites::<chr>:<start0>-<end>::<motif strand>`; BED column 6 = motif strand |

Pre-specified subsets (`element_subsets.tsv`: subset, parent family, element_id) are not separate BED families:
the parent family is tested once and the combine steps apply BH within each subset to the same P values
(`subset_<name>.tsv`, `subset_summary.tsv`; `q_*_family` keeps the family-wide q).

| subset | parent | definition |
|---|---|---|
| pdac_active_enh | pdac_ocr | peak overlaps an H3K27ac peak in ≥2 of 7 PDAC cell lines (Diaferia et al. 2016 *EMBO J*, GSE64557; 4 classical, 3 quasi-mesenchymal; hg19 MACS peaks lifted to hg38) |
| pdac_ocr_h3k27ac_classical_only / _qm_only | pdac_ocr | H3K27ac in ≥2 lines of one subtype and none of the other |
| lncrna_ncrna_pcawg_v19 / lncrna_promcore_pcawg_v19 | lncrna_* | lncRNA genes also in the PCAWG GENCODE v19 lncRNA set |

Promoter TSSs come from protein-coding transcripts without the GENCODE tag `mRNA_start_NF`.
Assembly gaps and the ENCODE blacklist (ENCFF356LFX) are removed; then segments < 20 bp are dropped in the
region families built by subtraction (promcore, prom_ext, enhancers, lncrna_*, smallrna_ncrna, pdac_ocr,
ctcf_sites) and
elements shorter than 50 bp in total are dropped (20 bp for pc_ss, utr5, utr3; no limit for miRNA). GIAB v3.3
low-mappability / segdup bases are recorded per element (post-filter flag).

Families overlap where independent sources overlap (e.g. PCAWG enhancers and ATAC peaks) and where the PCAWG rules
allow it (promcore x utr5/utr3, lncRNA exon x lncRNA promoter, miRNA minus CDS only). These overlaps are kept and
recorded by category, since every family is tested and corrected separately; no overlap may touch a gene-anchored
family outside those rules.

Audit outputs: `element_audit.tsv` (definition-of-done checks), `family_overlap_bp.tsv` and
`family_overlap_pairs.tsv` (pairwise overlap by category), `key_loci_check.tsv`, `element_filter_audit.tsv`,
`pdac_ocr_annotation.tsv` (1:1 with the BED; H3K27ac line counts per peak) and `pdac_ocr_peak_audit.tsv` (status of
every peak), `lncrna_annotation.tsv` (v41 lncRNA genes, flag for the PCAWG GENCODE v19 set),
`ctcf_sites_annotation.tsv` (every motif site: score, Panc1 / tissue support, gene-anchored, in final BED).
The H3K27ac subsets and ctcf_sites are built only when their resource files are present.
`bin/audit_elements.py <elements dir> [previous BED]` re-checks the same items from the files alone.

## Mutations
One MAF → one mutation set (`bin/prep_mutations.R`): MNPs split to SNVs, REF checked against hg38,
duplicates removed per donor, donors with >90,000 mutations removed (30 mut/Mb). For Dig the mutations are
lifted to hg19; positions lifted onto inverted (minus-strand) chain blocks get reverse-complemented alleles.
`bin/annotate_mutations.R` marks indels lying in a homopolymer (≥ 6 bp) or short tandem repeat (unit 2–6 bp,
≥ 3 units and ≥ 8 bp).

## Methods
* **ActiveDriverWGS 1.2.1**: ±50 kb local background, blocks of elements per chromosome.
* **OncodriveFML**: CADD 1.6 PHRED (GRCh38) for element positions only, read remotely with
  `tabix -R`; signature from all mutations, normalised to whole-genome sites; `sampling_max` 5×10⁶
  (10⁷ for pdac_ocr) so the empirical P floor does not block significance in large families.
* **Dig**: pretrained Panc-AdenoCA map (hg19); elements and mutations lifted hg38 → hg19;
  `--max-muts-per-elt-per-sample 3`, `--scale-type genome` (`--dig_scale_type ''` = Dig's default
  synonymous-SNV scaling).

`bin/combine.R` (per family):
* BH per method: ActiveDriverWGS and Dig over the full family (P = 1 where untested); OncodriveFML over the
  elements it gives a Q value (mutated in ≥ 2 samples, its own convention; full-family `q_ofml_full` kept).
* significant = q < 0.1 with enrichment; consensus = ≥ 2 methods; `n_methods_tested` (Dig has no X/Y map).
* element mutation profile (SNVs, indels, repeat indels, donors, max per donor, unique positions), `mut_class`
  and Dig SNV / indel burden columns.
* flags: < 3 donors; > 50% low-mappability; mean ≥ 2 mutations per mutated donor (clustered / kataegis-like);
  miR-548 (MADE1-derived), TJU predicted miRNA or tRNAscan-SE element; ≥ 50% of mutations are repeat indels;
  CTCF-site hypermutation (Katainen 2015): ≥ 50% of the element's mutations in CTCF sites (motif ±20 bp) and either
  SBS17a/b-like (≥ 50% T>G/T>C SNVs) or mostly outside the motif core (`flag_ctcf_sbs17`), or the CTCF site is not
  significant in the CTCF within-family test (`flag_ctcf_background`); applies to every family (e.g. an ATAC peak
  carrying a CTCF site). `pass_postfilter` = consensus and no flag (ctcf_sites: also significant within family);
  `*_pf` = per-method calls without flags. Dig's FLAG is reported only. `any_method_hits.tsv` = elements significant
  in any method after flags, or consensus.
* ctcf_sites within-family test: per CTCF binding stratum (bound in 0-2 / 3-5 / 6-8 / 9-11 of 11 ENCODE tissues),
  negative-binomial fit of Dig SNV counts with Dig's expectation as offset (the stratum's own rate ratio and
  overdispersion; constitutive sites carry ~1.5x the Dig expectation); `p_ctcf_within`, `q_ctcf_within`
  (`ctcf_within_strata.tsv`).
* candidate elements within 1 kb across families share a `locus_id`.
* `calibration.tsv`: λ over all tested elements, over elements with expected ≥ 1, and the P < 1 conditional
  version; Dig observed/expected SNVs and indels per family. QQ plots use all tested elements.

**SV breakpoints (optional, `--sv_manifest`, `--sv_dir`)**: ActiveDriverWGS on the same elements with each
breakpoint as a 1-bp event and a ±500 kb background (as in the PPCG 2026 prostate WGS study). Inputs: Esvee
(GRCh38) and PCAWG consensus SV 1.6 (GRCh37, lifted) = `sv_primary`; plus ICGC release 28 PACA-AU/CA
structural_somatic_mutation (GRCh37, lifted) = `sv_all` (sensitivity). `bin/prep_sv.R` works on junctions and
removes (audit files kept): junctions recurring across donors (both ends ±50 bp, ≥ 2 donors, as in
pdac-fishhook-nf), breakpoints recurring across donors (±5 bp, ≥ 2 donors) and junctions with an end within
1 kb of a known L1 source element (`resources/line_elements.38.csv`). `bin/combine_sv.R` reports per-family
BH and, per candidate, unique breakpoint positions, donors sharing one position, L1 overlap and caller
composition; pass = significant, ≥ 3 donors, ≥ 3 unique positions, no shared position, no L1 overlap, not
low-mappability, not within 500 kb of a chromosome end (`flag_subtelomere`), and no caller group > 80% of its
breakpoints beyond the group's share of all breakpoints (binomial P < 0.05). Breakpoint counts per caller group /
source: `bp_esvee`, `bp_pcawg`, `bp_icgc`, `bp_sources`.

## Run
```
nextflow run JIAJZHAN-Kairos/pdac-noncoding-driver-nf \
  --maf mutations.maf --resources <dir> --store <dir> --outdir <dir> \
  --adwgs_container <image> --bgdata <bgdata root> [--chroms chr22]
```
`--resources` must hold the files listed in `params.resource_files` plus `hg38ToHg19.over.chain.gz`
(and `line_elements.38.csv` with `--sv_manifest`). Pilot: `--chroms chr22 --pilot_genes TERT,KRAS,TP53,CDKN2A,KDM6A,SMAD4`.
