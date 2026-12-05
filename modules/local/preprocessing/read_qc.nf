/*
 * Module 4 - read_qc
 * fastp performs adapter detection, quality trimming and pair preservation in
 * a single pass and produces both the HTML report and the JSON metrics.
 */
process READ_QC {
    tag "$sample_id"
    label 'process_medium'
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample_id), val(canonical_id), val(run_accession), path(r1), path(r2)

    output:
    tuple val(sample_id), val(canonical_id), val(run_accession), path("${sample_id}_R1.clean.fastq.gz"), path("${sample_id}_R2.clean.fastq.gz"), emit: fastq
    tuple val(sample_id), path("${sample_id}.fastp.json"), path("${sample_id}.fastp.html"), emit: reports

    script:
    """
    fastp \\
        --in1 '${r1}' --in2 '${r2}' \\
        --out1 ${sample_id}_R1.clean.fastq.gz --out2 ${sample_id}_R2.clean.fastq.gz \\
        --detect_adapter_for_pe \\
        --qualified_quality_phred ${params.min_phred} \\
        --length_required ${params.min_trimmed_length} \\
        --cut_tail \\
        --thread ${task.cpus} \\
        --json ${sample_id}.fastp.json \\
        --html ${sample_id}.fastp.html \\
        2> ${sample_id}.fastp.log
    """
}
