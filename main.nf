#!/usr/bin/env nextflow
/*
 * PROYECTO FINAL DE BIOINFORMATICA - From FASTQ to GWAS
 *
 * Entry point.  The workflow itself lives in workflows/fastq2gwas.nf and the
 * individual steps in modules/local/.  Execution and analysis parameters are
 * defined in nextflow.config and the samples in config/samples.tsv.
 *
 *   nextflow run main.nf -profile local --stage full -resume
 */
include { FASTQ2GWAS } from './workflows/fastq2gwas.nf'

workflow {
    FASTQ2GWAS()
}
