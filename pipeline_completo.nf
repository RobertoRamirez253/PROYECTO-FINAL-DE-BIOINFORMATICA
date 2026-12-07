#!/usr/bin/env nextflow
/*
 * PROYECTO FINAL DE BIOINFORMATICA - From FASTQ to GWAS
 *
 * Pipeline completo en un solo archivo: ejecuta las tres etapas (día 1, 2 y 3)
 * en una única corrida. Hace exactamente lo mismo que
 *
 *     nextflow run main.nf -profile local --stage full
 *
 * pero sin depender de workflows/fastq2gwas.nf ni del parámetro --stage.
 *
 *   nextflow run pipeline_completo.nf -profile local -resume
 */
include { PREPARE_SAMPLES }         from './modules/local/preprocessing/prepare_samples.nf'
include { DOWNLOAD_FASTQ }          from './modules/local/preprocessing/download_fastq.nf'
include { PREPARE_REFERENCE }       from './modules/local/preprocessing/prepare_reference.nf'
include { READ_QC }                 from './modules/local/preprocessing/read_qc.nf'
include { ALIGNMENT }               from './modules/local/alignment/alignment.nf'
include { BAM_PROCESSING }          from './modules/local/alignment/bam_processing.nf'
include { JOINT_VARIANT_CALLING }   from './modules/local/variants/joint_variant_calling.nf'
include { FILTER_VARIANTS }         from './modules/local/variants/filter_variants.nf'
include { ANNOTATE_VARIANTS }       from './modules/local/variants/annotate_variants.nf'
include { ANNOTATE_VARIANTS as ANNOTATE_PUBLISHED } from './modules/local/variants/annotate_variants.nf'
include { PREPARE_PUBLISHED_GENOTYPES } from './modules/local/gwas/prepare_published_genotypes.nf'
include { POPULATION_QC }           from './modules/local/gwas/population_qc.nf'
include { PCA }                     from './modules/local/gwas/pca.nf'
include { MATCH_SAMPLES }           from './modules/local/gwas/match_samples.nf'
include { GWAS }                    from './modules/local/gwas/gwas.nf'
include { REPORT_RESULTS }          from './modules/local/gwas/report_results.nf'

workflow {

    /* ------------------------------------------------------------------ */
    /* Etapa 1 - manifiesto, lecturas, referencia, QC y alineamiento       */
    /* ------------------------------------------------------------------ */
    PREPARE_SAMPLES(file(params.samples, checkIfExists: true),
                    file(params.id_mapping, checkIfExists: true))

    def samples_meta = PREPARE_SAMPLES.out.samples.splitCsv(header: true, sep: '\t', strip: true)

    def fastq_ch
    if (params.download_fastq) {
        def requests = samples_meta
            .map { row -> tuple(row.sample_id, row.run_accession, row.url_1, row.url_2) }
            .collect()
        DOWNLOAD_FASTQ(requests)
        fastq_ch = DOWNLOAD_FASTQ.out.fastq
            .join(samples_meta.map { row -> tuple(row.sample_id, row.canonical_id) }, by: 0)
            .map { sid, run, r1, r2, canonical -> tuple(sid, canonical, run, r1, r2) }
    } else {
        fastq_ch = samples_meta.map { row ->
            def r1 = file(row.fastq_1)
            def r2 = file(row.fastq_2)
            if (!r1.exists() || !r2.exists()) {
                error "FASTQ not found: ${row.fastq_1} / ${row.fastq_2}. " +
                      "Run with --download_fastq true or place the files in data/raw/fastq."
            }
            tuple(row.sample_id, row.canonical_id, row.run_accession, r1, r2)
        }
    }

    PREPARE_REFERENCE(file(params.fasta_source, checkIfExists: true),
                      file(params.gff_source, checkIfExists: true))

    READ_QC(fastq_ch)
    ALIGNMENT(READ_QC.out.fastq, PREPARE_REFERENCE.out.dir)
    BAM_PROCESSING(ALIGNMENT.out.bam)

    def coverage_first = BAM_PROCESSING.out.coverage.collect().map { files -> files.first() }

    /* ------------------------------------------------------------------ */
    /* Etapa 2 - llamado, filtrado y anotación de variantes                */
    /* ------------------------------------------------------------------ */
    def bams = BAM_PROCESSING.out.bam.map { it[3] }.collect()
    JOINT_VARIANT_CALLING(bams, PREPARE_REFERENCE.out.dir)
    FILTER_VARIANTS(JOINT_VARIANT_CALLING.out.vcf, PREPARE_REFERENCE.out.dir)
    ANNOTATE_VARIANTS(FILTER_VARIANTS.out.vcf, PREPARE_REFERENCE.out.snpeff, 'fastq_variants')

    /* ------------------------------------------------------------------ */
    /* Etapa 3 - genotipos publicados, PCA, integración y GWAS             */
    /* ------------------------------------------------------------------ */
    def gvcf_candidate = params.published_gvcf ? file(params.published_gvcf) : null
    def has_gvcf = gvcf_candidate != null && gvcf_candidate.exists() &&
                   gvcf_candidate.size() > 0
    def gvcf_in = has_gvcf ? gvcf_candidate :
                  file("${projectDir}/data/published_variants/EMPTY", checkIfExists: true)
    if (!has_gvcf) {
        log.warn "Published gVCF not found: GWAS sites will not be annotated " +
                 "because REF/ALT alleles are unavailable."
    }

    PREPARE_PUBLISHED_GENOTYPES(file(params.published_matrix, checkIfExists: true),
                                gvcf_in,
                                PREPARE_REFERENCE.out.sizes)

    POPULATION_QC(PREPARE_PUBLISHED_GENOTYPES.out.bfile)
    PCA(POPULATION_QC.out.bfile)

    MATCH_SAMPLES(POPULATION_QC.out.bfile,
                  PCA.out.eigenvec,
                  file(params.phenotype_table, checkIfExists: true),
                  PREPARE_SAMPLES.out.mapping)

    GWAS(POPULATION_QC.out.bfile, MATCH_SAMPLES.out.pheno, MATCH_SAMPLES.out.covar)

    def published_annotation_table = file("${projectDir}/config/empty_annotation.tsv")
    if (has_gvcf) {
        ANNOTATE_PUBLISHED(PREPARE_PUBLISHED_GENOTYPES.out.sites,
                           PREPARE_REFERENCE.out.snpeff, 'published_sites')
        published_annotation_table = ANNOTATE_PUBLISHED.out.table
    }

    REPORT_RESULTS(FILTER_VARIANTS.out.stats,
                   ANNOTATE_VARIANTS.out.summary,
                   published_annotation_table,
                   PCA.out.eigenvec,
                   PCA.out.eigenval,
                   GWAS.out.results,
                   GWAS.out.top_raw,
                   MATCH_SAMPLES.out.pheno,
                   PREPARE_REFERENCE.out.sizes,
                   coverage_first)
}
