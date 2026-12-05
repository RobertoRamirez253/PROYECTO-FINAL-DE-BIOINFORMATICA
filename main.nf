#!/usr/bin/env nextflow
/*
 * PROYECTO FINAL DE BIOINFORMATICA - From FASTQ to GWAS
 *
 * Entry point.  The workflow itself lives in workflows/fastq2gwas.nf and the
 * individual steps in modules/local/.  Execution parameters are described in
 * nextflow.config; the scientific parameters are mirrored in
 * config/analysis_params.tsv.
 *
 *   nextflow run main.nf -profile local --stage full -resume
 */
include { FASTQ2GWAS } from './workflows/fastq2gwas.nf'

workflow {
    FASTQ2GWAS()
}
