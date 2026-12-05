/*
 * Module 10 - prepare_published_genotypes
 * Branch B entry point: unpack the published PLINK matrix, keep the 16
 * nuclear chromosomes and build a site VCF for functional annotation.
 */
process PREPARE_PUBLISHED_GENOTYPES {
    tag "1011GWASMatrix"
    label 'process_medium'
    publishDir "${params.outdir}/population", mode: 'copy',
               pattern: "{published.bed,published.bim,published.fam,published_samples.tsv}"

    input:
    path matrix
    path gvcf
    path sizes

    output:
    tuple path("published.bed"), path("published.bim"), path("published.fam"), emit: bfile
    path "published_samples.tsv", emit: samples
    path "published_sites.vcf", emit: sites
    path "published_summary.txt", emit: report

    script:
    """
    tar -xzf '${matrix}'
    mv 1011GWAS_matrix.bed published.bed
    mv 1011GWAS_matrix.bim published.bim
    mv 1011GWAS_matrix.fam published.fam

    # 17 contigs are distributed (16 nuclear + mitochondrial); keep 1..16
    plink2 --bfile published --chr 1-16 --make-bed --out published16 > plink_chr.log 2>&1

    awk '{print \$1"\\t"\$2}' published16.fam | \\
        awk 'BEGIN{OFS="\\t"; print "FID","IID"} {print}' > published_samples.tsv

    python3 ${projectDir}/scripts/published_sites_vcf.py \\
        --bim published16.bim \\
        --sizes '${sizes}' \\
        --gvcf '${gvcf}' \\
        --out published_sites.vcf 2> sites.log
    cat sites.log

    {
      echo "# Published genotype matrix"
      echo ""
      echo "samples            : \$(wc -l < published16.fam)"
      echo "variants           : \$(wc -l < published16.bim)"
      echo "contigs            : \$(cut -f1 published16.bim | sort -uV | tr '\\n' ' ')"
      echo "site VCF records   : \$(grep -vc '^#' published_sites.vcf)"
      cat sites.log
    } > published_summary.txt
    cat published_summary.txt
    """
}
