/*
 * Module 14 - gwas
 * Linear regression of the phenotype on the additive allele dosage adjusted
 * for the first principal components (PLINK 2 --glm).
 *
 *   Y_i = beta0 + beta1 * G_i + sum_k gamma_k * PC_ik + eps_i
 */
process GWAS {
    tag "gwas"
    label 'process_high'
    publishDir "${params.outdir}/gwas", mode: 'copy',
               pattern: "{gwas.glm.linear,gwas_top_variant.raw,gwas_summary.txt}"

    input:
    tuple path(bed), path(bim), path(fam)
    path plink_pheno
    path plink_covar

    output:
    path "gwas.glm.linear", emit: results
    path "gwas_top_variant.raw", emit: top_raw
    path "gwas_summary.txt", emit: report

    script:
    """
    COVAR_NAMES=\$(head -1 ${plink_covar} | cut -f3- | tr '\\t' ',')
    echo "covariates: \$COVAR_NAMES"

    plink2 --bfile qc \\
        --pheno '${plink_pheno}' --pheno-name PHENOTYPE \\
        --covar '${plink_covar}' --covar-name \$COVAR_NAMES \\
        --glm hide-covar cols=+a1freq \\
        --out gwas > gwas.log 2>&1
    tail -15 gwas.log

    if [ -f gwas.PHENOTYPE.glm.linear ]; then
        mv gwas.PHENOTYPE.glm.linear gwas.glm.linear
    fi

    # variant with the smallest p-value
    TOP=\$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="P") p=i; next} \$p!="" && \$p!="NA" {print \$3"\\t"\$p}' gwas.glm.linear \\
          | sort -k2,2g | head -1 | cut -f1)
    echo "top variant: \$TOP"
    echo "\$TOP" > gwas_top_variant.id

    plink2 --bfile qc --snp "\$TOP" \\
        --pheno '${plink_pheno}' --pheno-name PHENOTYPE \\
        --export A --out gwas_top_variant > top_export.log 2>&1

    N=\$(awk 'NR>1' gwas.glm.linear | wc -l)
    NSIG=\$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="P") p=i; next} \$p!="" && \$p+0 < 0.05/'"\$N"' {c++} END{print c+0}' gwas.glm.linear)
    {
      echo "# GWAS (PLINK 2 --glm)"
      echo ""
      echo "model              : additive linear regression, covariates \$COVAR_NAMES"
      echo "variants tested    : \$N"
      echo "Bonferroni alpha   : 0.05/\$N = \$(awk -v n=\$N 'BEGIN{printf \"%.3e\", 0.05/n}')"
      echo "significant hits   : \$NSIG"
      echo "top variant        : \$TOP"
      echo ""
      awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++){if(\$i=="P") p=i; if(\$i=="BETA") b=i; if(\$i=="SE") s=i; if(\$i=="A1") a=i}} NR>1 && NR<6 {print \$1":"\$2" "\$3" A1="\$a" beta="\$b" se="\$s" p="\$p}' gwas.glm.linear
    } > gwas_summary.txt
    cat gwas_summary.txt
    """
}
