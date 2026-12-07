/*
 * Module 13 - match_samples
 * Genotype-phenotype integration with automatic validation.  The process
 * fails (and therefore stops the pipeline) when identifiers are duplicated,
 * ambiguous or when the intersection is empty.
 */
process MATCH_SAMPLES {
    tag "integration"
    label 'process_low'
    publishDir "${params.outdir}/integration", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)
    path eigenvec
    path phenotype_table
    path mapping

    output:
    path "matched_samples.tsv", emit: matched
    path "excluded_samples.tsv", emit: excluded
    path "sample_matching_report.tsv", emit: report
    path "phenotypes.plink.tsv", emit: pheno
    path "covariates.plink.tsv", emit: covar
    path "matching_summary.json", emit: summary

    script:
    """
    python3 ${projectDir}/scripts/match_samples.py \\
        --genotypes '${fam}' \\
        --eigenvec '${eigenvec}' \\
        --phenotypes '${phenotype_table}' \\
        --phenotype-name ${params.phenotype} \\
        --mapping '${mapping}' \\
        --n-pcs ${params.n_pcs} \\
        --outdir .
    """
}
