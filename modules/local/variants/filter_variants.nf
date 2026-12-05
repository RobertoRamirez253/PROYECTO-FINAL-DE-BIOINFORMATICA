/*
 * Module 8 - filter_variants
 * Normalisation, biallelic SNP selection, low-depth/low-GQ genotypes set to
 * missing, QUAL filter and per-variant missingness.  Every step is counted.
 */
process FILTER_VARIANTS {
    tag "filter"
    label 'process_medium'
    publishDir "${params.outdir}/variants", mode: 'copy',
               pattern: "{variants.filtered.vcf.gz,variants.filtered.vcf.gz.tbi,filtering_statistics.tsv,variants_per_chromosome.tsv,final_bcftools_stats.txt}"

    input:
    path raw_vcf
    path ref_dir

    output:
    path "variants.filtered.vcf.gz", emit: vcf
    path "variants.filtered.vcf.gz.tbi", emit: index
    path "filtering_statistics.tsv", emit: stats
    path "variants_per_chromosome.tsv", emit: per_chrom

    script:
    """
    bash ${projectDir}/scripts/filter_variants.sh \\
        '${raw_vcf}' \\
        ${ref_dir}/reference.fasta \\
        . \\
        ${params.min_qual} ${params.min_dp} ${params.min_gq} ${params.max_variant_missing}
    """
}
