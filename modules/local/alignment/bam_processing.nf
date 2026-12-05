/*
 * Module 6 - bam_processing
 * Alignment quality metrics required by the brief: mapping rate, per-sample
 * coverage, properly paired reads and per-chromosome depth.
 */
process BAM_PROCESSING {
    tag "$sample_id"
    label 'process_medium'
    publishDir "${params.outdir}/qc", mode: 'copy',
               pattern: "{*.flagstat.txt,*.coverage.tsv,*.stats.txt,*.mapping_summary.tsv,*.idxstats.tsv}"

    input:
    tuple val(sample_id), val(canonical_id), val(run_accession), path(bam), path(bai)

    output:
    tuple val(sample_id), val(canonical_id), val(run_accession), path(bam), path(bai), emit: bam
    path "${sample_id}.flagstat.txt", emit: flagstat
    path "${sample_id}.coverage.tsv", emit: coverage
    path "${sample_id}.stats.txt", emit: stats

    script:
    """
    samtools flagstat '${bam}' > ${sample_id}.flagstat.txt
    samtools stats '${bam}' > ${sample_id}.stats.txt
    samtools idxstats '${bam}' > ${sample_id}.idxstats.tsv

    # samtools coverage columns:
    # rname startpos endpos numreads covbases coverage meandepth meanbaseq meanmapq
    samtools coverage '${bam}' \\
      | awk 'BEGIN{OFS="\\t"; print "chrom","size","covered_bases","coverage_pct","mean_depth"}
             NR>1 {print \$1, \$3-\$2+1, \$5, \$6, \$7}' \\
      > ${sample_id}.coverage.tsv

    awk '/in total/ {total=\$1}
         / mapped \\(/ && !done {done=1; split(\$0,a,"("); split(a[2],b,"%"); rate=b[1]}
         END {printf "total_reads\\t%s\\nmapping_rate_pct\\t%s\\n", total, rate}' \\
      ${sample_id}.flagstat.txt > ${sample_id}.mapping_summary.tsv

    cat ${sample_id}.mapping_summary.tsv
    echo "chromosomes with coverage: \$(awk 'NR>1' ${sample_id}.coverage.tsv | wc -l)"
    """
}
