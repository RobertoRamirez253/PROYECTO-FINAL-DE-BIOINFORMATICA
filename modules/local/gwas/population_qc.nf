/*
 * Module 11 - population_qc
 * MAF / MAC / missingness / biallelic SNP filters before any population
 * genetics.  Hardy-Weinberg filters are intentionally NOT applied: the
 * isolates are not a random-mating population.
 */
process POPULATION_QC {
    tag "population_qc"
    label 'process_medium'
    publishDir "${params.outdir}/population", mode: 'copy',
               pattern: "{qc.bed,qc.bim,qc.fam,qc_freq.afreq,population_qc_summary.txt}"

    input:
    tuple path(bed), path(bim), path(fam)

    output:
    tuple path("qc.bed"), path("qc.bim"), path("qc.fam"), emit: bfile
    path "qc_freq.afreq", emit: afreq
    path "population_qc_summary.txt", emit: report

    script:
    """
    plink2 --bfile published \\
        --maf ${params.min_maf} \\
        --mac ${params.min_mac} \\
        --geno ${params.max_variant_missing} \\
        --mind ${params.max_sample_missing} \\
        --max-alleles 2 \\
        --snps-only \\
        --make-bed --out qc > qc.log 2>&1
    tail -30 qc.log

    plink2 --bfile qc --freq --out qc_freq > qc_freq.log 2>&1

    {
      echo "# Population QC"
      echo ""
      echo "input samples      : \$(wc -l < published.fam)"
      echo "input variants     : \$(wc -l < published.bim)"
      echo "retained samples   : \$(wc -l < qc.fam)"
      echo "retained variants  : \$(wc -l < qc.bim)"
      echo "MAF >= ${params.min_maf} | MAC >= ${params.min_mac} | geno <= ${params.max_variant_missing} | mind <= ${params.max_sample_missing}"
    } > population_qc_summary.txt
    cat population_qc_summary.txt
    """
}
