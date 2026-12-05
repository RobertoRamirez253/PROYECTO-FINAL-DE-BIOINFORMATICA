/*
 * Module 7 - joint_variant_calling
 * One multi-sample BCFtools call over the 16 nuclear chromosomes.  Diploid
 * ploidy is set explicitly because the selected isolates are diploid.
 */
process JOINT_VARIANT_CALLING {
    tag "joint_call"
    label 'process_high'
    publishDir "${params.outdir}/variants", mode: 'copy', pattern: "variants.raw.vcf.gz*"

    input:
    path bams
    path ref_dir

    output:
    path "variants.raw.vcf.gz", emit: vcf
    path "variants.raw.vcf.gz.tbi", emit: index

    script:
    """
    bcftools mpileup \\
        -Ou \\
        -f ${ref_dir}/reference.fasta \\
        -q 20 -Q 20 -d 1000 \\
        -a AD,DP,SP \\
        ${bams} \\
      | bcftools call -mv --ploidy 2 -a GQ -Oz -o variants.raw.vcf.gz

    tabix -p vcf variants.raw.vcf.gz
    echo "samples: \$(bcftools query -l variants.raw.vcf.gz | wc -l)"
    bcftools query -l variants.raw.vcf.gz > variant_samples.txt
    """
}
