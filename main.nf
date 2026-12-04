nextflow.enable.dsl=2

/*
 * PDAC recurrent non-coding element mutations: one GRCh38 element set (PCAWG rules on
 * GENCODE v41 + lifted PCAWG non-coding families), one mutation set, three methods
 * (ActiveDriverWGS, OncodriveFML with CADD 1.6, Dig with the Panc-AdenoCA map), then
 * per-family BH and a >= 2-method consensus.
 */

process BUILD_ELEMENTS {
    container params.adwgs_container
    cpus 2; memory '24 GB'; time '3h'
    publishDir "${params.outdir}/elements", mode: 'copy'
    input:
    path resources
    output:
    path 'elements/elements_hg38.bed', emit: bed
    path 'elements/element_info_hg38.tsv', emit: info
    path 'elements/element_subsets.tsv', emit: subsets
    path 'elements/ctcf_sites_annotation.tsv', emit: ctcf
    path 'elements/*'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1
    build_elements.R .
    """
}

process EXPORT_ELEMENTS {
    container params.adwgs_container
    cpus 1; memory '16 GB'; time '2h'
    publishDir "${params.outdir}/elements_export", mode: 'copy', pattern: '{universe.tsv,dig_liftover_audit.tsv,dig/*,ofml/*}'
    input:
    path bed
    path chain
    output:
    path 'universe.tsv', emit: universe
    path 'adwgs/*.tsv', emit: adwgs
    path 'blocks/*.ids', emit: blocks
    path 'ofml/*.regions.tsv.gz', emit: ofml
    path 'cadd/*.bed', emit: cadd
    path 'dig/*.bed12', emit: dig
    path 'dig_liftover_audit.tsv'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1
    export_elements.R ${bed} ${chain} '${params.chroms}' ${params.block_size} '${params.pilot_genes}'
    """
}

process PREP_MUTATIONS {
    container params.adwgs_container
    cpus 4; memory '48 GB'; time '4h'
    publishDir "${params.outdir}/mutations", mode: 'copy', pattern: '*.tsv'
    input:
    path maf
    path chain
    output:
    path 'adwgs/*.rds', emit: adwgs
    path 'ofml_mutations.tsv.gz', emit: ofml
    path 'dig_mutations_hg19.bed', emit: dig
    path '*.tsv'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1
    prep_mutations.R ${maf} ${chain} ${params.max_muts}
    """
}

// per-mutation annotation (vt, repeat indel) for element mutation profiles in COMBINE
process ANNOTATE_MUTATIONS {
    container params.adwgs_container
    cpus 1; memory '12 GB'; time '2h'
    publishDir "${params.outdir}/mutations", mode: 'copy', pattern: '*.tsv'
    input:
    path ofml
    output:
    path 'mut_annot.tsv.gz', emit: annot
    path '*.tsv'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1
    annotate_mutations.R ${ofml}
    """
}

process PREP_SV {
    container params.adwgs_container
    cpus 2; memory '16 GB'; time '3h'
    publishDir "${params.outdir}/sv", mode: 'copy', pattern: '*.tsv*'
    input:
    path manifest
    path esvee_tar
    path pcawg_tgz
    path icgc, stageAs: 'icgc/*'
    path chain19to38
    path line_elements
    output:
    path 'sv_primary/*.rds', emit: primary
    path 'sv_all/*.rds', emit: all
    path 'sv_breakpoints.tsv.gz', emit: bp
    path '*.tsv'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1
    prep_sv.R ${manifest} ${esvee_tar} ${pcawg_tgz} icgc ${chain19to38} ${params.sv_collapse_bp} \\
        ${params.sv_rec_junction_tol} ${params.sv_rec_junction_min_donors} ${params.sv_rec_bp_tol} ${params.sv_rec_bp_min_donors} \\
        ${line_elements} ${params.sv_l1_pad}
    """
}

// one ActiveDriverWGS block; set = snv (+/-50 kb) | sv_primary | sv_all (breakpoints, +/-500 kb)
process FIT_BLOCK {
    tag "${set}:${block_id}"
    container params.adwgs_container
    cpus 1; memory '6 GB'; time '12h'
    maxForks params.max_parallel
    errorStrategy { task.exitStatus in [137, 143] || task.attempt < 2 ? 'retry' : 'terminate' }
    maxRetries 2
    publishDir "${params.outdir}/adwgs_${set}/blocks", mode: 'copy'
    input:
    tuple val(set), val(chr), val(block_id), path(ids), path(muts), path(elements), val(window)
    output:
    tuple val(set), path("${block_id}.tsv"), emit: tests
    path "${block_id}.qc.json"
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    fit_block.R ${muts} ${elements} ${ids} ${block_id} ${window}
    """
}

process COLLECT_ADWGS {
    tag "${set}"
    container params.adwgs_container
    cpus 1; memory '8 GB'; time '1h'
    publishDir "${params.outdir}/adwgs_${set}", mode: 'copy'
    input:
    tuple val(set), path(tests, stageAs: 'tests/*')
    path ids, stageAs: 'ids/*'
    path universe
    output:
    tuple val(set), path("adwgs_${set}.tsv"), emit: all
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib
    collect_adwgs.R tests ids ${universe}
    mv adwgs_all.tsv adwgs_${set}.tsv
    """
}

process COMBINE_SV {
    tag "${set}"
    container params.adwgs_container
    cpus 1; memory '8 GB'; time '1h'
    publishDir params.outdir, mode: 'copy'
    input:
    tuple val(set), path(adwgs)
    path bp
    path info
    path bed
    path subsets
    path line_elements
    output:
    path 'combined_sv_*'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib
    combine_sv.R ${adwgs} ${bp} ${info} ${bed} ${set.replace('sv_', '')} ${params.q_cut} ${subsets} ${line_elements}
    """
}

// CADD 1.6 GRCh38 PHRED for element positions only, read remotely with tabix (no 87 GB copy)
process CADD_CHROM {
    tag "${regions.baseName}"
    container params.tools_container
    cpus 1; memory '2 GB'; time '12h'
    maxForks 24
    errorStrategy 'retry'; maxRetries 3
    storeDir "${params.store}/cadd_v1.6_grch38_subset/${params.store_tag}"
    input:
    path regions
    output:
    path "cadd_${regions.baseName}.tsv.gz"
    script:
    """
    tabix -R ${regions} '${params.cadd_url}' > raw.tsv
    test -s raw.tsv
    cut -f1-4,6 raw.tsv | gzip -c > tmp.tsv.gz
    rm raw.tsv
    mv tmp.tsv.gz cadd_${regions.baseName}.tsv.gz
    """
}

process CADD_MERGE {
    container params.tools_container
    cpus 2; memory '4 GB'; time '3h'
    storeDir "${params.store}/cadd_v1.6_grch38_subset/${params.store_tag}_${params.chroms.replace(',', '_')}${params.pilot_genes ? '_' + params.pilot_genes.replace(',', '_') : ''}"
    input:
    path parts
    output:
    tuple path('cadd_subset.tsv.gz'), path('cadd_subset.tsv.gz.tbi')
    script:
    """
    for c in \$(seq 1 22) X Y; do [ -f cadd_\$c.tsv.gz ] && gzip -dc cadd_\$c.tsv.gz; done | bgzip -@2 -c > cadd_subset.tsv.gz
    tabix -s1 -b2 -e2 cadd_subset.tsv.gz
    """
}

process ONCODRIVEFML {
    tag "${family}"
    container params.ofml_container
    cpus 16; memory '64 GB'; time '24h'
    publishDir "${params.outdir}/oncodrivefml", mode: 'copy'
    input:
    tuple val(family), path(regions), path(muts), path(cadd), path(cadd_tbi), path(conf_template)
    path hg38dir, stageAs: 'bgdata/datasets/genomereference/hg38-20161209'
    path master, stageAs: 'bgdata/datasets/genomereference/hg38.master'
    output:
    path "${family}.ofml.tsv.gz", emit: res
    script:
    def smax = params.ofml_large_families.tokenize(',').contains(family) ? params.ofml_sampling_max_large : params.ofml_sampling_max
    """
    export LC_ALL=C.UTF-8 LANG=C.UTF-8 BGDATA_LOCAL=\$PWD/bgdata BGDATA_OFFLINE=TRUE
    sed -e "s|__SCORES__|\$PWD/${cadd}|" -e "s|__SAMPLING_MAX__|${smax}|" ${conf_template} > fml.conf
    oncodrivefml -i ${muts} -e ${regions} -c fml.conf -s wgs --cores ${task.cpus} --seed 20261203 -o out
    mv out/*oncodrivefml.tsv.gz ${family}.ofml.tsv.gz
    """
}

process DIG_FETCH {
    container params.tools_container
    cpus 1; memory '2 GB'; time '6h'
    errorStrategy 'retry'; maxRetries 3
    storeDir "${params.store}/dig_data"
    output:
    tuple path('Panc-AdenoCA_SNV_MNV_INDEL.Pretrained.h5'), path('element_data.h5'), path('hg19.fasta'), path('hg19.fasta.fai')
    script:
    """
    b=https://cb.csail.mit.edu/cb/DIG/downloads
    wget -q \$b/mutation_maps/Panc-AdenoCA_SNV_MNV_INDEL.Pretrained.h5
    wget -q \$b/dig_data_files/element_data.h5
    wget -q \$b/dig_data_files/hg19.fasta.fai
    wget -q \$b/dig_data_files/hg19.fasta
    test \$(stat -c%s hg19.fasta) -eq 3199905909
    test \$(stat -c%s element_data.h5) -eq 150965124
    test \$(stat -c%s Panc-AdenoCA_SNV_MNV_INDEL.Pretrained.h5) -eq 70042561
    """
}

process DIG_ANNOTATE {
    container params.dig_container
    cpus 8; memory '32 GB'; time '6h'
    publishDir "${params.outdir}/dig", mode: 'copy', pattern: '*.tsv'
    input:
    path muts
    tuple path(map), path(eltdata), path(fasta), path(fai)
    output:
    path 'dig_mutations.annot.txt.gz', emit: annot
    path 'dig_refcheck.tsv'
    script:
    """
    dig_check_ref.py ${muts} ${fasta} ${fai} checked.bed dig_refcheck.tsv
    DigPreprocess.py annotMutationFile checked.bed ${fasta} dig_mutations.annot.txt --n-procs ${task.cpus}
    gzip dig_mutations.annot.txt
    """
}

process DIG_ELEMENTS {
    tag "${family}"
    container params.dig_container
    cpus 8; memory '48 GB'; time '24h'
    publishDir "${params.outdir}/dig", mode: 'copy'
    input:
    tuple val(family), path(bed12), path(annot)
    tuple path(map), path(eltdata), path(fasta), path(fai)
    output:
    path "${family}.results.txt", emit: res
    path "${family}.dig_filter.tsv"
    script:
    def scale = params.dig_scale_type ? "--scale-type ${params.dig_scale_type}" : ''
    """
    cp -L ${map} model.h5
    cp -L ${eltdata} elt.h5
    dig_filter_bed12.py ${bed12} elt.h5 10000 dig_input.bed12 ${family}.dig_filter.tsv
    DigPreprocess.py preprocess_element_model elt.h5 model.h5 ${fasta} ${family} --f-bed dig_input.bed12 --n-procs ${task.cpus}
    DigPretrain.py elementModel model.h5 elt.h5 ${family} --n-procs ${task.cpus}
    DigDriver.py elementDriver ${annot} model.h5 ${family} --f-bed dig_input.bed12 --outdir . --outpfx ${family} \\
        --max-muts-per-elt-per-sample 3 ${scale}
    """
}

process COMBINE {
    container params.adwgs_container
    cpus 1; memory '16 GB'; time '2h'
    publishDir params.outdir, mode: 'copy'
    input:
    path adwgs
    path ofml, stageAs: 'ofml/*'
    path dig, stageAs: 'dig/*'
    path info
    path subsets
    path bed
    path mut_annot
    path ctcf_annot
    output:
    path 'combined'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib
    combine.R ${adwgs} ofml dig ${info} ${params.q_cut} ${subsets} ${bed} ${mut_annot} ${ctcf_annot}
    """
}

workflow {
    if (!params.maf || !params.outdir || !params.resources || !params.store || !params.adwgs_container) error 'Required: --maf, --outdir, --resources, --store, --adwgs_container'
    if (params.run_ofml && !params.bgdata) error 'Required with run_ofml: --bgdata'
    def run_sv = params.sv_manifest as boolean
    if (run_sv && !params.sv_dir) error 'Required with --sv_manifest: --sv_dir'
    def res = params.resource_files.collect { f -> file("${params.resources}/${f}", checkIfExists: true) }
    def chain38to19 = file("${params.resources}/hg38ToHg19.over.chain.gz", checkIfExists: true)

    BUILD_ELEMENTS(res)
    EXPORT_ELEMENTS(BUILD_ELEMENTS.out.bed, chain38to19)
    PREP_MUTATIONS(file(params.maf, checkIfExists: true), chain38to19)

    // ActiveDriverWGS: SNV/indel (+/-50 kb) and, optionally, SV breakpoints (+/-500 kb), same blocks
    def ch_ids  = EXPORT_ELEMENTS.out.blocks.flatten().map { f -> tuple(f.baseName.tokenize('__')[0], f.baseName, f) }
    def ch_el   = EXPORT_ELEMENTS.out.adwgs.flatten().map { f -> tuple(f.baseName.replace('elements_', ''), f) }
    def ch_muts = PREP_MUTATIONS.out.adwgs.flatten().map { f -> tuple(f.baseName, 'snv', f, params.snv_window) }
    def l1_file = run_sv ? file("${params.resources}/line_elements.38.csv", checkIfExists: true) : null
    if (run_sv) {
        def sv_dir = params.sv_dir
        PREP_SV(file(params.sv_manifest, checkIfExists: true), file("${sv_dir}/esvee_vcfs.tar", checkIfExists: true),
                file("${sv_dir}/final_consensus_sv_bedpe_passonly.icgc.public.tgz", checkIfExists: true),
                files("${sv_dir}/structural_somatic_mutation.*.tsv.gz"),
                file("${params.resources}/hg19ToHg38.over.chain.gz", checkIfExists: true), l1_file)
        ch_muts = ch_muts
            .mix(PREP_SV.out.primary.flatten().map { f -> tuple(f.baseName, 'sv_primary', f, params.sv_window) })
            .mix(PREP_SV.out.all.flatten().map { f -> tuple(f.baseName, 'sv_all', f, params.sv_window) })
    }
    def ch_fit = ch_ids.combine(ch_muts, by: 0).combine(ch_el, by: 0)
        .map { chr, block, ids, set, muts, window, el -> tuple(set, chr, block, ids, muts, el, window) }
    FIT_BLOCK(ch_fit)
    COLLECT_ADWGS(FIT_BLOCK.out.tests.groupTuple(), EXPORT_ELEMENTS.out.blocks, EXPORT_ELEMENTS.out.universe)
    def ch_adwgs_snv = COLLECT_ADWGS.out.all.filter { s, f -> s == 'snv' }.map { s, f -> f }
    if (run_sv) COMBINE_SV(COLLECT_ADWGS.out.all.filter { s, f -> s != 'snv' }, PREP_SV.out.bp, BUILD_ELEMENTS.out.info, BUILD_ELEMENTS.out.bed,
                           BUILD_ELEMENTS.out.subsets, l1_file)

    // OncodriveFML
    def ch_ofml_out = channel.empty()
    if (params.run_ofml) {
        CADD_CHROM(EXPORT_ELEMENTS.out.cadd.flatten())
        CADD_MERGE(CADD_CHROM.out.collect())
        def conf = file("${projectDir}/conf/oncodrivefml_noncoding.conf")
        def ch_fam = EXPORT_ELEMENTS.out.ofml.flatten().map { f -> tuple(f.name.replace('.regions.tsv.gz', ''), f) }
        ONCODRIVEFML(ch_fam.combine(PREP_MUTATIONS.out.ofml).combine(CADD_MERGE.out).map { t -> t + [conf] },
                     file("${params.bgdata}/datasets/genomereference/hg38-20161209", checkIfExists: true),
                     file("${params.bgdata}/datasets/genomereference/hg38.master", checkIfExists: true))
        ch_ofml_out = ONCODRIVEFML.out.res
    }

    // Dig
    def ch_dig_out = channel.empty()
    if (params.run_dig) {
        DIG_FETCH()
        DIG_ANNOTATE(PREP_MUTATIONS.out.dig, DIG_FETCH.out)
        def ch_bed = EXPORT_ELEMENTS.out.dig.flatten().map { f -> tuple(f.baseName, f) }
        DIG_ELEMENTS(ch_bed.combine(DIG_ANNOTATE.out.annot), DIG_FETCH.out)
        ch_dig_out = DIG_ELEMENTS.out.res
    }

    COMBINE(ch_adwgs_snv, ch_ofml_out.collect().ifEmpty([]), ch_dig_out.collect().ifEmpty([]),
            BUILD_ELEMENTS.out.info, BUILD_ELEMENTS.out.subsets, BUILD_ELEMENTS.out.bed,
            ANNOTATE_MUTATIONS(PREP_MUTATIONS.out.ofml).annot, BUILD_ELEMENTS.out.ctcf)
}
