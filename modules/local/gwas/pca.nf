/*
 * Module 12 - pca
 * LD pruning followed by PCA.  The eigenvectors are used both as covariates
 * in the GWAS and as the population-structure figure.
 */
process PCA {
    tag "pca"
    label 'process_medium'
    publishDir "${params.outdir}/population", mode: 'copy',
               pattern: "{pca.eigenvec,pca.eigenval,prune.prune.in,prune.prune.out}"

    input:
    tuple path(bed), path(bim), path(fam)

    output:
    path "pca.eigenvec", emit: eigenvec
    path "pca.eigenval", emit: eigenval
    path "prune.prune.in", emit: prune_in

    script:
    """
    # Always compute at least 10 components so that --n_pcs values above 10
    # still work; the GWAS only uses the first params.n_pcs of them.
    NPCS=\$(( ${params.n_pcs} > 10 ? ${params.n_pcs} : 10 ))
    echo "components to compute: \$NPCS"

    plink2 --bfile qc --indep-pairwise 50 5 0.2 --out prune > prune.log 2>&1
    echo "LD-pruned variants: \$(wc -l < prune.prune.in)"

    plink2 --bfile qc \\
        --extract prune.prune.in \\
        --pca "\$NPCS" \\
        --out pca > pca.log 2>&1
    tail -5 pca.log
    head -2 pca.eigenvec
    """
}
