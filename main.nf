#!/usr/bin/env nextflow

nextflow.enable.dsl = 2
params.type = params.type ?: 'single'
params.reads = params.reads ?: null
params.threads = params.threads ?: 4
params.threads_featureCounts = params.threads_featureCounts ?: 20
params.results_dir = params.results_dir ?: "${launchDir}/results"
params.genome = params.genome ?: "${launchDir}/GENOME/caenorhabditis_elegans.PRJNA13758.WBPS19.genomic.fa"
params.annotation = params.annotation ?: "${launchDir}/ANNOTATION/caenorhabditis_elegans.PRJNA13758.WBP19.overlapping_annotation.gff3"
params.sjdbOverhang = params.sjdbOverhang ?: 92
params.srcDir         = "${workflow.projectDir}/bin"
params.stranded_mode = params.stranded_mode ?: 0
params.fastp_min_length = params.fastp_min_length ?: 20
params.fastp_extra = params.fastp_extra ?: ''
params.star_mismatch_rate = params.star_mismatch_rate ?: 0.04


process FASTQC {
    label 'preproc'
    cpus params.threads

    tag { read.simpleName }

    publishDir "${params.results_dir}/01.raw_qc", mode: 'copy'

    input:
    path read

    output:
    path "*.html", emit: qc_html
    path "*.zip",  emit: qc_zip

    script:
    """
    fastqc --threads ${task.cpus} ${read}
    """
}


process FASTP {

    label 'preproc'

    cpus params.threads

    tag { sample_id }

    publishDir "${params.results_dir}/02.fastp",
        mode: 'copy'

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    tuple val(sample_id), path("${sample_id}_R1.trimmed.fastq.gz"), 
                          path("${sample_id}_R2.trimmed.fastq.gz"),
                          emit: reads

    tuple val(sample_id), path("${sample_id}.fastp.html"), emit: html
    tuple val(sample_id), path("${sample_id}.fastp.json"), emit: json

    script:
    """
    fastp \
        --in1 ${read1} \
        --in2 ${read2} \
        --out1 ${sample_id}_R1.trimmed.fastq.gz \
        --out2 ${sample_id}_R2.trimmed.fastq.gz \
        --thread ${task.cpus} \
        --detect_adapter_for_pe \
        --length_required ${params.fastp_min_length} \
        --html ${sample_id}.fastp.html \
        --json ${sample_id}.fastp.json \
        --report_title "${sample_id}" \
        ${params.fastp_extra}
    """
}


process MULTIQC {
    label 'preproc'

    tag "MultiQC summary"

    publishDir "${params.results_dir}/01.raw_qc", mode: 'copy'

    input:
    path fastqc_reports

    output:
    path "multiqc_report.html", emit: html
    path "multiqc_data",        emit: data

    script:
    """
    multiqc . --outdir .
    """
}


process STAR_INDEX {
    label 'index'
    cpus params.threads

    publishDir "${params.results_dir}/00.index/star", mode: 'copy'

    input:
    path genome_fasta
    path annotation_gff

    output:
    path "star_index", emit: index

    script:
    """
    mkdir -p star_index

    STAR \
      --runMode genomeGenerate \
      --runThreadN ${task.cpus} \
      --genomeDir star_index \
      --genomeFastaFiles ${genome_fasta} \
      --sjdbGTFfile ${annotation_gff} \
      --sjdbGTFtagExonParentTranscript Parent \
      --sjdbOverhang ${params.sjdbOverhang}
    """
}


process STAR_ALIGN {
    label 'align'
    cpus params.threads

    tag { read.simpleName }

    publishDir "${params.results_dir}/02.star", mode: 'copy'

    input:
    path read
    path star_index

    output:
    path "*Aligned.out.bam",     emit: bam
    path "*Log.final.out",       emit: log_final
    path "*Log.out",             emit: log
    path "*SJ.out.tab",          emit: sj
    path "*Unmapped.out.mate1",  emit: unmapped, optional: true

    script:
    def sample_id = read.name
    .replaceFirst(/\.fastq\.gz$/, "")
    .replaceFirst(/\.fq\.gz$/, "")
    .replaceFirst(/\.fastq$/, "")
    .replaceFirst(/\.fq$/, "")


    """
    STAR \
      --runThreadN ${task.cpus} \
      --genomeDir ${star_index} \
      --readFilesIn ${read} \
      --readFilesCommand zcat \
      --outFileNamePrefix ${sample_id}. \
      --outSAMtype BAM Unsorted \
      --outReadsUnmapped Fastx \
      --outFilterMismatchNmax 999 \
      --outFilterMismatchNoverReadLmax ${params.star_mismatch_rate} \
      --clip3pAdapterSeq AGATCGGAAGAGCACACGT \
      --clip3pAdapterMMp 0.1

    """
}


process STAR_ALIGN_PE {

    label 'align'
    cpus params.threads

    tag { sample_id }

    publishDir "${params.results_dir}/03.star",
        mode: 'copy'

    input:
    tuple val(sample_id), path(read1), path(read2)
    path star_index

    output:
    tuple val(sample_id), path("${sample_id}.Aligned.out.bam"), emit: bam
    tuple val(sample_id), path("${sample_id}.Log.final.out"),   emit: log_final
    tuple val(sample_id), path("${sample_id}.Log.out"),         emit: log
    tuple val(sample_id), path("${sample_id}.SJ.out.tab"),      emit: sj
    tuple val(sample_id), path("${sample_id}.Unmapped.out.mate1"), 
                          path("${sample_id}.Unmapped.out.mate2"), emit: unmapped, optional: true

    script:
    """
    STAR \
        --runThreadN ${task.cpus} \
        --genomeDir ${star_index} \
        --readFilesIn ${read1} ${read2} \
        --readFilesCommand zcat \
        --outFileNamePrefix ${sample_id}. \
        --outSAMtype BAM Unsorted \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverReadLmax ${params.star_mismatch_rate} \
        --outReadsUnmapped Fastx
    """
}



process SAMTOOLS_SORT {
    label 'align'
    cpus params.threads

    tag { bam.simpleName }

    publishDir "${params.results_dir}/03.sorted_bam", mode: 'copy'

    input:
    path bam

    output:
    path "*.sorted.bam", emit: bam

    script:
    def sample_id = bam.name
    .replaceFirst(/\.Aligned\.out\.bam$/, "")
    .replaceFirst(/\.bam$/, "")

    """
    samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam ${bam}
    """
}


process FEATURECOUNTS {
    label 'count'
    cpus params.threads_featureCounts

    tag {paired_end ? "featureCounts paired-end" : "featureCounts single-end"}


    publishDir "${params.results_dir}/04.featureCounts", mode: 'copy'

    input:
    val paired_end
    path bam_files
    path annotation
    path featureCounts_script

    output:
    path "*.txt", emit: tables
    path "*.RDS", emit: rds

    script:
    def paired_flag = paired_end ? 1 : 0
    """
    Rscript ${featureCounts_script} \
      ${annotation} \
      ${paired_flag} \
      ${task.cpus} \
      ${params.stranded_mode} \
      ${bam_files.join(" ")}
    """
}


workflow {
    genome_ch = Channel.fromPath(params.genome, checkIfExists: true).first()
    annotation_ch = Channel.fromPath(params.annotation, checkIfExists: true).first()
    featureCounts_script_ch = Channel.fromPath("${params.srcDir}/featurecounts.R", checkIfExists: true).first()

    def input_type = params.type.toString().toLowerCase()
    def paired_aliases = ['paired', 'paired-end', 'pair-end', 'pairend', 'pe']
    def single_aliases = ['single', 'single-end', 'singleend', 'se']

    if (!(input_type in paired_aliases + single_aliases)) {
        error """
        Invalid --type '${params.type}'.
        Use: single, single-end, se, paired, paired-end or pe
        """.stripIndent()
    }

    def paired_mode = input_type in paired_aliases
    def reads_pattern = params.reads ?: (paired_mode ? "${launchDir}/test/*_{R1,R2}.fastq.gz" : "${launchDir}/test/*.fastq.gz")

    star_index = STAR_INDEX(genome_ch, annotation_ch)
    star_index_ch = star_index.index.first()

    def fastqc_reads_ch
    def unsorted_bam_ch
    def star_log_final_ch
    def fastp_json_ch

    if (paired_mode) {
        reads_ch = Channel.fromFilePairs(reads_pattern, checkIfExists: true, flat: true)
        fastqc_reads_ch = reads_ch.flatMap { sample_id, read1, read2 -> [read1, read2] }
        fastp_out = FASTP(reads_ch)

        star_align_pe = STAR_ALIGN_PE(fastp_out.reads,star_index_ch)
        unsorted_bam_ch = star_align_pe.bam.map {sample_id, bam ->  bam}
        star_log_final_ch = star_align_pe.log_final.map { sample_id, log_file -> log_file}
        fastp_json_ch = fastp_out.json.map {sample_id, json_file -> json_file}

    } else {


        reads_ch = Channel.fromPath(reads_pattern, checkIfExists: true)
        fastqc_reads_ch = reads_ch
        star_align_se = STAR_ALIGN(reads_ch,star_index_ch)
        unsorted_bam_ch = star_align_se.bam
        star_log_final_ch = star_align_se.log_final

        fastp_json_ch = Channel.empty()
    }

    fastqc_raw = FASTQC(fastqc_reads_ch)
    samtools_sort = SAMTOOLS_SORT( unsorted_bam_ch)
    fc_out = FEATURECOUNTS(paired_mode, samtools_sort.bam.collect(), annotation_ch, featureCounts_script_ch)

    multiqc_inputs_ch = fastqc_raw.qc_zip.mix(star_log_final_ch).mix(fastp_json_ch).collect()
    multiqc_out = MULTIQC(multiqc_inputs_ch)
}
