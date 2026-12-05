/*
 * Module 5 - alignment
 * BWA-MEM with an explicit read group; the SM field is the canonical strain
 * identifier and becomes the sample name reported by BCFtools.
 * Duplicate reads are marked (not removed) so that BCFtools can skip them.
 */
process ALIGNMENT {
    tag "$sample_id"
    label 'process_high'
    publishDir "${params.outdir}/alignment", mode: 'copy', pattern: "*.bam"

    input:
    tuple val(sample_id), val(canonical_id), val(run_accession), path(r1), path(r2)
    path ref_dir

    output:
    tuple val(sample_id), val(canonical_id), val(run_accession), path("${sample_id}.markdup.bam"), path("${sample_id}.markdup.bam.bai"), emit: bam

    script:
    """
    bwa mem -t ${task.cpus} \\
        -R '@RG\\tID:${run_accession}\\tSM:${canonical_id}\\tPL:ILLUMINA\\tLB:${sample_id}\\tPU:${run_accession}' \\
        ${ref_dir}/reference.fasta '${r1}' '${r2}' 2> ${sample_id}.bwa.log \\
      | samtools fixmate -m - - 2> ${sample_id}.fixmate.log \\
      | samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam - 2> ${sample_id}.sort.log

    samtools markdup -@ ${task.cpus} -s ${sample_id}.sorted.bam ${sample_id}.markdup.bam 2> ${sample_id}.markdup.log
    samtools index ${sample_id}.markdup.bam
    rm -f ${sample_id}.sorted.bam

    echo "read group: ID=${run_accession} SM=${canonical_id}"
    samtools view -H ${sample_id}.markdup.bam | grep '^@RG'
    """
}
