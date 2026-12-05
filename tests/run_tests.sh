#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# run_tests.sh - smoke tests for the helper scripts (no sequencing data needed)
#
#   1. python syntax check of every script
#   2. synthetic VCF -> filter_variants.sh -> SnpEff-free assertions
#   3. sample-matching validation on tiny tables
# ---------------------------------------------------------------------------
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP="${TMPDIR:-/tmp}/fastq2gwas_tests"
rm -rf "$TMP" && mkdir -p "$TMP"

echo "== 1. python syntax =="
python3 -m py_compile "$ROOT"/scripts/*.py
echo "ok"

echo "== 2. variant filtering =="
cp "$ROOT/data/reference/reference.fasta" "$TMP/" 2>/dev/null || true
if [ -s "$TMP/reference.fasta" ]; then
  samtools faidx "$TMP/reference.fasta"
  cat > "$TMP/raw.vcf" <<'EOF'
##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
I	1000	.	A	G	100	.	.	GT:PL:DP:GQ	0/1:90,0,90:30:99	0/0:0,90,90:30:99
I	2000	.	A	G	10	.	.	GT:PL:DP:GQ	0/1:90,0,90:30:99	0/0:0,90,90:30:99
I	3000	.	A	G	100	.	.	GT:PL:DP:GQ	0/1:90,0,90:3:99	0/0:0,90,90:30:99
EOF
  bgzip -c "$TMP/raw.vcf" > "$TMP/raw.vcf.gz" && tabix -p vcf "$TMP/raw.vcf.gz"
  bash "$ROOT/scripts/filter_variants.sh" "$TMP/raw.vcf.gz" "$TMP/reference.fasta" "$TMP/out" 30 5 20 0.10 >/dev/null
  n=$(bcftools view -H "$TMP/out/variants.filtered.vcf.gz" | wc -l)
  # variant 2000 fails QUAL, variant 3000 has one low-depth genotype -> 50% missing
  [ "$n" -eq 1 ] || { echo "FAIL: expected 1 surviving variant, got $n"; exit 1; }
  echo "ok (1/3 variants retained)"
else
  echo "skipped (run 'make data' first)"
fi

echo "== 3. sample matching =="
mkdir -p "$TMP/integration"
printf 'FID\tIID\n0\tAAA\n0\tAAB\n0\tAAC\n0\tAAD\n' > "$TMP/geno.fam"
printf '#FID\tIID\tPC1\tPC2\tPC3\n0\tAAA\t0.1\t0.2\t0.3\n0\tAAB\t0.2\t0.1\t0.4\n0\tAAC\t0.3\t0.3\t0.1\n0\tAAD\t0.2\t0.2\t0.2\n' > "$TMP/pca.eigenvec"
printf '\tYPDCAFEIN50\nAAA\t0.5\nAAB\t0.7\nAAC\t0.9\n' > "$TMP/pheno.tsv"
printf 'canonical_id\tphenotype_id\trun_accession\nAAA\tAAA\tERR1\n' > "$TMP/map.tsv"
python3 "$ROOT/scripts/match_samples.py" --genotypes "$TMP/geno.fam" \
  --eigenvec "$TMP/pca.eigenvec" --phenotypes "$TMP/pheno.tsv" \
  --phenotype-name YPDCAFEIN50 --mapping "$TMP/map.tsv" \
  --n-pcs 3 --outdir "$TMP/integration" >/dev/null
grep -q "AAA" "$TMP/integration/matched_samples.tsv" || { echo "FAIL: AAA not matched"; exit 1; }
grep -q "AAD" "$TMP/integration/excluded_samples.tsv" || { echo "FAIL: AAD not excluded"; exit 1; }
echo "ok (3 matched, 1 excluded)"

echo
echo "all tests passed"
