#!/usr/bin/env nextflow

/*
 * Bowtie2 - an ultrafast memory-efficient short read aligner
 * https://github.com/BenLangmead/bowtie2
 */ 

process bowtie2Build {

    container 'community.wave.seqera.io/library/bowtie2_samtools:a08292672802bd5b'
    publishDir "data", mode: 'copy'

    input:
    tuple val(ref_name), path(ref_fasta)

    output:
    tuple val(ref_name), path("*.bt2"), emit: genome_with_index

    script:
    """
    samtools faidx ${ref_fasta}
    bowtie2-build ${ref_fasta} ${ref_name}
    """
}

process bowtie2Align {

    container 'community.wave.seqera.io/library/bowtie2_samtools:a08292672802bd5b'
    publishDir "results/bowtie2", mode: 'copy'

    input:
    tuple val(ref_name), path(genome_index)
    path merged_fastq
    val sample

    output:
    path "${sample}.bam", emit: bam_file
    path "${sample}.bam.bai", emit: bam_index
    val sample, emit: sample

    script:
    """
    bowtie2 ${merged_fastq} -x ${ref_name} \
        --very-sensitive-local -S ${sample}.sam
    samtools sort -o ${sample}.bam ${sample}.sam
    samtools index ${sample}.bam    
    """
}
