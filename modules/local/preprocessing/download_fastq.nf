/*
 * Module 2 - download_fastq
 * Fetch paired-end reads from ENA.  aria2c is used because ENA throttles each
 * connection; splitting the file into parallel ranges is roughly 15x faster.
 * The process is skipped automatically when the FASTQ files already exist.
 */
process DOWNLOAD_FASTQ {
    tag "$sample_id"
    label 'process_io'
    publishDir "${params.fastq_dir}", mode: 'copy', overwrite: true, pattern: "*.fastq.gz"

    input:
    tuple val(sample_id), val(run_accession), val(url_1), val(url_2)

    output:
    tuple val(sample_id), val(run_accession), path("${run_accession}_1.fastq.gz"), path("${run_accession}_2.fastq.gz"), emit: fastq

    script:
    """
    fetch() {
        local url=\$1 out=\$2
        if [ -s "\$out" ]; then
            echo "[download] \$out already present"
            return 0
        fi
        if command -v aria2c >/dev/null 2>&1; then
            aria2c -x16 -s16 -k2M --max-tries=10 --retry-wait=5 \\
                   --auto-file-renaming=false --allow-overwrite=true \\
                   --summary-interval=0 --console-log-level=warn -o "\$out" "\$url"
        else
            curl -fSL --retry 5 -o "\$out" "\$url"
        fi
    }
    fetch '${url_1}' '${run_accession}_1.fastq.gz'
    fetch '${url_2}' '${run_accession}_2.fastq.gz'
    """
}
