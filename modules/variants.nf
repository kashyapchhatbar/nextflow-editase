#!/usr/bin/env nextflow

/*
 * Custom filter process to remove low quality reads
 * using pysam and biopython
 */ 

process removeSingletons {

    conda 'envs/removeSingletons.yaml'
    publishDir "results/bowtie2", mode: 'copy'

    input:
    val sample
    path bam_file
    path bam_index

    output:
    path "${sample}_filtered.bam", emit: filtered_bam
    path "${sample}_filtered.bam.bai", emit: filtered_bam_index
    val sample, emit: sample

    script:
    """
    remove_singletons.py ${bam_file} ${bam_index} ${sample}_filtered.bam
    samtools index ${sample}_filtered.bam
    """
}

process callVariants {

    container 'community.wave.seqera.io/library/bcftools:1.22--a51ee80717c2467e'
    publishDir "results/variants", mode: 'copy'

    input:
    val sample
    path filtered_bam
    path filtered_bam_index
    path ref_fasta    

    output:
    path "${sample}.vcf.gz", emit: vcf_file
    path "${sample}.vcf.gz.csi", emit: vcf_index   
    val sample, emit: sample 

    script:
    """
    bcftools mpileup -f ${ref_fasta} \
        --max-depth 50000 --min-BQ 30 \
        -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,FORMAT/SCR \
        ${filtered_bam} | bcftools call -mA -Oz -o ${sample}.vcf.gz
    bcftools index ${sample}.vcf.gz
    """
}

process allelicDepths {

    conda 'envs/allelicDepths.yaml'
    publishDir "results/tables", mode: 'copy'

    input:
    val sample
    path vcf_file
    path vcf_index

    output:
    path "${sample}_allelic_depths.tsv", emit: allelic_depths
    path "${sample}_allelic_fractions.tsv", emit: allelic_fractions

    script:
    """
    allelic_depths.py ${vcf_file} ${vcf_index} ${sample}_allelic_depths.tsv ${sample}_allelic_fractions.tsv
    """
}