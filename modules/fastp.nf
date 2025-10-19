#!/usr/bin/env nextflow

/*
 * Fastp - an ultra-fast all-in-one FASTQ preprocessor
 * https://github.com/OpenGene/fastp
 */ 

process fastp {

    container 'community.wave.seqera.io/library/fastp:1.0.1--c8b87fe62dcc103c'
    publishDir "results/fastp", mode: 'copy'

    input:
    tuple val(sample), path(fastq1), path(fastq2)

    output:
    path "${sample}_merged.fastq.gz" , emit: merged_fastq
    path "${sample}_fastp.html", emit: html_report
    path "${sample}_fastp.json", emit: json_report
    val sample, emit: sample

    script:
    """
    fastp --merge --in1 ${fastq1} --in2 ${fastq2} \
          --out1 ${sample}_R1.fastq.gz \
          --out2 ${sample}_R2.fastq.gz \
          --unpaired1 ${sample}_U1.fastq.gz \
          --unpaired2 ${sample}_U2.fastq.gz \
          --merged_out ${sample}_merged.fastq.gz \
          --html ${sample}_fastp.html \
          --json ${sample}_fastp.json 
    """
}
