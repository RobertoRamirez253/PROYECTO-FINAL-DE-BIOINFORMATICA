#!/usr/bin/env bash
# Module 8 (filter_variants): normalisation + technical filters for the
# multi-sample VCF produced by the FASTQ branch.
#
# Order of operations matters.  Genotypes that do not reach the depth /
# genotype-quality thresholds are first set to *missing*; only afterwards is
# the per-variant missingness filter applied.  Converting a low-quality
# genotype into a homozygous reference call would fabricate evidence of
# reference agreement, which is exactly the error the project brief warns
# about.
#
# Usage: filter_variants.sh <raw.vcf.gz> <reference.fasta> <outdir> \
#                           [min_qual] [min_dp] [min_gq] [max_missing]
set -euo pipefail

IN=$1; REF=$2; OUT=$3
MIN_QUAL=${4:-30}
MIN_DP=${5:-5}
MIN_GQ=${6:-20}
MAX_MISSING=${7:-0.10}

mkdir -p "$OUT"
LOG="$OUT/filtering.log"
: > "$LOG"

count() { bcftools view -H "$1" | wc -l; }

echo "[1/7] raw" | tee -a "$LOG"
RAW_N=$(count "$IN")
SAMPLES=$(bcftools query -l "$IN" | wc -l)

echo "[2/7] normalise (split multi-allelics, left-align, check REF)" | tee -a "$LOG"
# -c w: report REF mismatches instead of aborting, so that a mismatch is
# visible in the log without silently discarding the whole call set.
bcftools norm -c w -f "$REF" -m -any -Oz -o "$OUT/01.normalised.vcf.gz" "$IN" 2>>"$LOG"
tabix -f -p vcf "$OUT/01.normalised.vcf.gz"
NORM_N=$(count "$OUT/01.normalised.vcf.gz")

echo "[3/7] biallelic SNPs only" | tee -a "$LOG"
bcftools view -v snps -m2 -M2 -Oz -o "$OUT/02.biallelic_snps.vcf.gz" "$OUT/01.normalised.vcf.gz" 2>>"$LOG"
tabix -f -p vcf "$OUT/02.biallelic_snps.vcf.gz"
SNP_N=$(count "$OUT/02.biallelic_snps.vcf.gz")

echo "[4/7] DP<$MIN_DP or GQ<$MIN_GQ -> missing genotype" | tee -a "$LOG"
# GQ is emitted by `bcftools call -a GQ`; if it is absent (older call sets) the
# depth filter is applied alone rather than failing the whole run.
if bcftools view -h "$OUT/02.biallelic_snps.vcf.gz" | grep -q '##FORMAT=<ID=GQ'; then
    MASK_EXPR="FMT/DP<${MIN_DP} || FMT/GQ<${MIN_GQ}"
else
    MASK_EXPR="FMT/DP<${MIN_DP}"
    echo "WARNING: FORMAT/GQ not present, masking on depth only" | tee -a "$LOG"
fi
bcftools +setGT "$OUT/02.biallelic_snps.vcf.gz" -Oz -o "$OUT/03.dp_gq_masked.vcf.gz" \
    -- -t q -n . -i "$MASK_EXPR" 2>>"$LOG"
tabix -f -p vcf "$OUT/03.dp_gq_masked.vcf.gz"

echo "[5/7] QUAL >= $MIN_QUAL" | tee -a "$LOG"
bcftools view -i "QUAL>=${MIN_QUAL}" -Oz -o "$OUT/04.qual.vcf.gz" "$OUT/03.dp_gq_masked.vcf.gz" 2>>"$LOG"
tabix -f -p vcf "$OUT/04.qual.vcf.gz"
QUAL_N=$(count "$OUT/04.qual.vcf.gz")

echo "[6/7] missingness <= $MAX_MISSING" | tee -a "$LOG"
bcftools +fill-tags "$OUT/04.qual.vcf.gz" -Oz -o "$OUT/05.with_missingness.vcf.gz" -- -t F_MISSING 2>>"$LOG"
tabix -f -p vcf "$OUT/05.with_missingness.vcf.gz"
bcftools view -i "F_MISSING<=${MAX_MISSING}" -Oz -o "$OUT/variants.filtered.vcf.gz" "$OUT/05.with_missingness.vcf.gz" 2>>"$LOG"
tabix -f -p vcf "$OUT/variants.filtered.vcf.gz"
FINAL_N=$(count "$OUT/variants.filtered.vcf.gz")

echo "[7/7] statistics" | tee -a "$LOG"
bcftools stats "$OUT/variants.filtered.vcf.gz" > "$OUT/final_bcftools_stats.txt"
bcftools query -f '%CHROM\n' "$OUT/variants.filtered.vcf.gz" | sort -V | uniq -c \
    | awk 'BEGIN{OFS="\t"; print "chrom","n_variants"} {print $2,$1}' > "$OUT/variants_per_chromosome.tsv"

cat > "$OUT/filtering_statistics.tsv" <<EOF
stage	n_variants	retained_pct	description
raw	${RAW_N}	100.00	bcftools call -mv, all samples ($SAMPLES)
normalised	${NORM_N}	$(awk -v a=$NORM_N -v b=$RAW_N 'BEGIN{printf "%.2f", 100*a/b}')	bcftools norm -m -any, left-aligned
biallelic_snps	${SNP_N}	$(awk -v a=$SNP_N -v b=$RAW_N 'BEGIN{printf "%.2f", 100*a/b}')	SNPs with exactly two alleles
dp_gq_masked	$(count "$OUT/03.dp_gq_masked.vcf.gz")	$(awk -v a=$(count "$OUT/03.dp_gq_masked.vcf.gz") -v b=$RAW_N 'BEGIN{printf "%.2f", 100*a/b}')	DP<${MIN_DP} or GQ<${MIN_GQ} set to missing
qual_filtered	${QUAL_N}	$(awk -v a=$QUAL_N -v b=$RAW_N 'BEGIN{printf "%.2f", 100*a/b}')	QUAL>=${MIN_QUAL}
final	${FINAL_N}	$(awk -v a=$FINAL_N -v b=$RAW_N 'BEGIN{printf "%.2f", 100*a/b}')	missingness<=${MAX_MISSING}
EOF

echo "raw=$RAW_N normalised=$NORM_N snps=$SNP_N qual=$QUAL_N final=$FINAL_N" | tee -a "$LOG"
