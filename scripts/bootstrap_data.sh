#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# bootstrap_data.sh - fetch every public input required by the pipeline.
#
#   bash scripts/bootstrap_data.sh            # reference + phenotypes + matrix
#   bash scripts/bootstrap_data.sh --with-gvcf  # also the 5.4 GB published gVCF
#
# Files are placed exactly where nextflow.config expects them.  Nothing is
# committed to git: see .gitignore.
# ---------------------------------------------------------------------------
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="$ROOT/data/reference"
PHENO="$ROOT/data/phenotypes"
PUB="$ROOT/data/published_variants"
META="$ROOT/data/metadata"
FASTQ="$ROOT/data/raw/fastq"

mkdir -p "$REF" "$PHENO" "$PUB" "$META" "$FASTQ"

NCBI="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64"
GENOMES="http://1002genomes.u-strasbg.fr/files"

fetch() {  # fetch <url> <destination>
    local url=$1 dest=$2
    if [ -s "$dest" ]; then
        echo "[skip] $(basename "$dest") already present"
        return 0
    fi
    echo "[get ] $url"
    if command -v aria2c >/dev/null 2>&1; then
        aria2c -x8 -s8 -k4M --max-tries=5 --retry-wait=3 --summary-interval=0 \
               --console-log-level=warn -d "$(dirname "$dest")" -o "$(basename "$dest")" "$url"
    else
        curl -fSL --retry 5 -o "$dest" "$url"
    fi
}

echo "== reference genome and annotation (S288C, GCF_000146045.2) =="
fetch "$NCBI/GCF_000146045.2_R64_genomic.fna.gz" "$REF/GCF_000146045.2_R64_genomic.fna.gz"
fetch "$NCBI/GCF_000146045.2_R64_genomic.gff.gz" "$REF/GCF_000146045.2_R64_genomic.gff.gz"

echo "== phenotypes (35 conditions, 971 isolates) =="
fetch "$GENOMES/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz" \
      "$PHENO/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"

echo "== published genotypes used for the population GWAS (branch B) =="
fetch "$GENOMES/1011GWASMatrix.tar.gz" "$PUB/1011GWASMatrix.tar.gz"

if [ "${1:-}" = "--with-gvcf" ]; then
    echo "== published gVCF (5.4 GB, only needed to annotate GWAS sites) =="
    fetch "$GENOMES/1011Matrix.gvcf.gz" "$PUB/1011Matrix.gvcf.gz"
else
    echo "[info] gVCF not requested; run with --with-gvcf to enable functional"
    echo "       annotation of the GWAS hits (REF/ALT alleles)."
    : > "$PUB/EMPTY"
fi

echo "== repository documentation =="
fetch "$GENOMES/README.txt" "$META/1002genomes_README.txt" || true
fetch "$GENOMES/filesDescription.txt" "$META/1002genomes_filesDescription.txt" || true

echo
echo "Data ready in $ROOT/data"
du -sh "$REF" "$PHENO" "$PUB" 2>/dev/null || true
