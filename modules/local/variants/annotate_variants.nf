/*
 * Module 9 - annotate_variants
 * SnpEff functional annotation.  The same process is reused for the published
 * GWAS sites (branch B) so that the top associations can be interpreted
 * biologically with exactly the same annotation engine.
 */
process ANNOTATE_VARIANTS {
    tag "$prefix"
    label 'process_medium'
    publishDir "${params.outdir}/annotation", mode: 'copy',
               pattern: "*.{tsv,txt,html,vcf.gz,vcf.gz.tbi}"

    input:
    path vcf
    path snpeff_db
    val prefix

    output:
    path "${prefix}.annotated.vcf.gz", emit: vcf
    path "${prefix}.variant_annotations.tsv", emit: table
    path "${prefix}.consequence_summary.tsv", emit: summary
    path "${prefix}.annotation_summary.txt", emit: report
    path "${prefix}.snpEff.html", emit: html, optional: true

    script:
    """
    snpEff ann -v -noLog \\
        -c ${snpeff_db}/snpEff.config \\
        -stats ${prefix}.snpEff.html \\
        R64-1-1.110 '${vcf}' \\
      | bgzip -c > ${prefix}.annotated.vcf.gz
    tabix -p vcf ${prefix}.annotated.vcf.gz

    python3 ${projectDir}/scripts/annotate_vcf.py \\
        --vcf ${prefix}.annotated.vcf.gz \\
        --outdir ${prefix}_annotation

    mv ${prefix}_annotation/variant_annotations.tsv ${prefix}.variant_annotations.tsv
    mv ${prefix}_annotation/consequence_summary.tsv ${prefix}.consequence_summary.tsv
    mv ${prefix}_annotation/annotation_summary.txt ${prefix}.annotation_summary.txt
    """
}
