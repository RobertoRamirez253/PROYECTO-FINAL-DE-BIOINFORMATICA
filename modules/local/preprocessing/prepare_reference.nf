/*
 * Module 3 - prepare_reference
 * Build the 16-chromosome S288C reference (I..XVI) and the BWA/SAMtools
 * indexes, and fetch the SnpEff database matching the R64 assembly.
 */
process PREPARE_REFERENCE {
    tag "S288C_R64"
    label 'process_medium'
    publishDir "${params.outdir}/reference", mode: 'copy',
               pattern: "{chromosome_sizes.tsv,reference_report.txt}"

    input:
    path fasta
    path gff

    output:
    path "reference", emit: dir
    path "snpEff_db", emit: snpeff
    path "chromosome_sizes.tsv", emit: sizes
    path "annotation.gff3", emit: gff3
    path "reference_report.txt", emit: report

    script:
    """
    python3 ${projectDir}/scripts/prepare_reference.py \\
        --fasta '${fasta}' --gff '${gff}' --outdir .

    # keep the FASTA and its indexes together so that every downstream module
    # only needs a single reference directory
    mkdir -p reference
    mv reference.fasta reference/reference.fasta

    samtools faidx reference/reference.fasta
    bwa index reference/reference.fasta 2> bwa_index.log

    # SnpEff database for the same assembly (R64 / GCF_000146045.2).
    # Ensembl release 110, distributed as a 6 MB binary archive.
    curl -fsSL -o snpeff_db.zip \\
        https://snpeff-public.s3.amazonaws.com/databases/v5_2/snpEff_v5_2_R64-1-1.110.zip
    unzip -o -q snpeff_db.zip -d snpEff_db

    test -s snpEff_db/data/R64-1-1.110/snpEffectPredictor.bin || {
        echo "[prepare_reference] SnpEff database not found"; exit 1; }

    echo "reference: \$(grep -c '>' reference/reference.fasta) chromosomes, "\\
         "\$(awk '/^>/{if(n){s+=n}; n=0; next}{n+=length(\$0)} END{s+=n; print s}' reference/reference.fasta) bp"
    """
}
