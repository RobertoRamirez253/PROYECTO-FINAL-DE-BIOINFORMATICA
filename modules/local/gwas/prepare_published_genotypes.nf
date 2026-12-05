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
    mv 1011GWAS_matrix.bed raw.bed
    mv 1011GWAS_matrix.bim raw.bim
    mv 1011GWAS_matrix.fam raw.fam

    # 17 contigs are distributed (16 nuclear + mitochondrial); keep 1..16.
    # The filtered fileset becomes the branch-B genotype input.
    plink2 --bfile raw --chr 1-16 --make-bed --out published > plink_chr.log 2>&1
    tail -5 plink_chr.log

    awk '{print \$1"\\t"\$2}' published.fam | \\
        awk 'BEGIN{OFS="\\t"; print "FID","IID"} {print}' > published_samples.tsv

    python3 ${projectDir}/scripts/published_sites_vcf.py \\
        --bim published.bim \\
        --sizes '${sizes}' \\
        --gvcf '${gvcf}' \\
        --out published_sites.vcf 2> sites.log
    cat sites.log

    {
      echo "# Published genotype matrix"
      echo ""
      echo "samples            : \$(wc -l < published.fam)"
      echo "variants           : \$(wc -l < published.bim)"
      echo "contigs            : \$(cut -f1 published.bim | sort -uV | tr '\\n' ' ')"
      echo "site VCF records   : \$(grep -vc '^#' published_sites.vcf)"
      cat sites.log
    } > published_summary.txt
    cat published_summary.txt
    """
}
