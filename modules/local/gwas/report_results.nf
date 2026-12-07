/*
 * Module 15 - report_results
 * Mandatory figures (variants before/after filtering, functional consequences,
 * PCA, Manhattan, QQ, genotype vs phenotype) plus the top-variant table and
 * the textual summary used in the README.
 */
process REPORT_RESULTS {
    tag "report"
    label 'process_low'
    publishDir "${params.outdir}/figures", mode: 'copy',
               pattern: "{fig*.png,table_top_variants.tsv,gwas_report.txt,figure_summary.json}"

    input:
    path filtering_stats
    path consequence_summary
    path annotation_table
    path eigenvec
    path eigenval
    path gwas_results
    path top_raw
    path plink_pheno
    path sizes
    path coverage
    path afreq

    output:
    path "fig*.png", emit: figures
    path "table_top_variants.tsv", emit: table
    path "gwas_report.txt", emit: report
    path "figure_summary.json", emit: summary

    script:
    """
    python3 ${projectDir}/scripts/visualize_results.py \\
        --filtering '${filtering_stats}' \\
        --consequence-summary '${consequence_summary}' \\
        --annotation-table '${annotation_table}' \\
        --eigenvec '${eigenvec}' \\
        --eigenval '${eigenval}' \\
        --gwas '${gwas_results}' \\
        --top-raw '${top_raw}' \\
        --phenotypes-plink '${plink_pheno}' \\
        --sizes '${sizes}' \\
        --coverage '${coverage}' \\
        --maf '${afreq}' \\
        --outdir . \\
        --alpha ${params.alpha} \\
        --n-pcs ${params.n_pcs} \\
        --phenotype-name ${params.phenotype}
    ls -la fig*.png
    """
}
