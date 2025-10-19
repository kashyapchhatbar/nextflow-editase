#!/usr/bin/env nextflow

include { fastp } from './modules/fastp.nf'
include { bowtie2Build; bowtie2Align } from './modules/bowtie2.nf'
include { removeSingletons; callVariants } from './modules/variants.nf'
include { allelicDepths } from './modules/variants.nf'

params.input_csv = 'config/samples.csv'
params.ref_fasta = 'data/reference.fa'
params.ref_name = 'reference'

workflow {

    // build reference index
    bowtie2Build(tuple(params.ref_name, file(params.ref_fasta)))

    // read input data
    read_ch = Channel.fromPath(params.input_csv)
                     .splitCsv(header:true)                     
                     .map { row -> tuple(row.sample, file(row.fastq1), file(row.fastq2)) }

    // run fastp
    fastp(read_ch)

    // align reads
    bowtie2Align(bowtie2Build.out.genome_with_index,
        fastp.out.merged_fastq, fastp.out.sample)

    // remove singletons
    removeSingletons(bowtie2Align.out.sample, bowtie2Align.out.bam_file, 
        bowtie2Align.out.bam_index)

    // call variants
    callVariants(removeSingletons.out.sample, removeSingletons.out.filtered_bam,
        removeSingletons.out.filtered_bam_index, file(params.ref_fasta))

    // compute allelic depths and fractions
    allelicDepths(callVariants.out.sample, callVariants.out.vcf_file,
        callVariants.out.vcf_index)
}