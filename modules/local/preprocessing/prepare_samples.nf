/*
 * Module 1 - prepare_samples
 * Validate the manifest and the identifier mapping before anything else runs.
 */
process PREPARE_SAMPLES {
    tag "manifest"
    label 'process_low'
    publishDir "${params.outdir}/metadata", mode: 'copy'

    input:
    path samples
    path mapping

    output:
    path "samples.validated.tsv", emit: samples
    path "sample_id_mapping.validated.tsv", emit: mapping
    path "validation_report.txt", emit: report

    script:
    """
    python3 ${projectDir}/scripts/prepare_samples.py \\
        --samples '${samples}' \\
        --mapping '${mapping}' \\
        --outdir . \\
        --allow-missing-fastq
    """
}
