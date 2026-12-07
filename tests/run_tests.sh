#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# run_tests.sh - smoke tests for the helper scripts (no sequencing data needed)
#
#   1. python syntax check of every script
#   2. synthetic reference + VCF -> filter_variants.sh -> assertions
#   3. sample-matching validation on tiny tables
#
# The tests are self-contained: they build a small synthetic reference in a
# temporary directory, so they can run in CI without downloading any data.
# ---------------------------------------------------------------------------
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP="${TMPDIR:-/tmp}/fastq2gwas_tests"
rm -rf "$TMP" && mkdir -p "$TMP"

echo "== 1. python syntax =="
python3 -m py_compile "$ROOT"/scripts/*.py
echo "ok"

echo "== 2. variant filtering =="
# 5 kb synthetic contig; every position 3 (mod 4) is a T
python3 - "$TMP/reference.fasta" <<'PY'
import sys
seq = ("ACGT" * 1250)[:5000]
with open(sys.argv[1], "w") as fh:
    fh.write(">I\n")
    for i in range(0, len(seq), 60):
        fh.write(seq[i:i + 60] + "\n")
PY
samtools faidx "$TMP/reference.fasta"

cat > "$TMP/raw.vcf" <<'EOF'
##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
I	100	.	T	A	100	.	.	GT:PL:DP:GQ	0/1:90,0,90:30:99	0/0:0,90,90:30:99
I	200	.	T	A	10	.	.	GT:PL:DP:GQ	0/1:90,0,90:30:99	0/0:0,90,90:30:99
I	300	.	T	A	100	.	.	GT:PL:DP:GQ	0/1:90,0,90:3:99	0/0:0,90,90:30:99
EOF
bgzip -c "$TMP/raw.vcf" > "$TMP/raw.vcf.gz" && tabix -p vcf "$TMP/raw.vcf.gz"
bash "$ROOT/scripts/filter_variants.sh" "$TMP/raw.vcf.gz" "$TMP/reference.fasta" "$TMP/out" 30 5 20 0.10 >/dev/null
n=$(bcftools view -H "$TMP/out/variants.filtered.vcf.gz" | wc -l)
# variant 200 fails QUAL; variant 300 has one low-depth genotype -> 50% missing
[ "$n" -eq 1 ] || { echo "FAIL: expected 1 surviving variant, got $n"; exit 1; }
grep -q "missingness<=0.10" "$TMP/out/filtering_statistics.tsv" || { echo "FAIL: no filtering report"; exit 1; }
echo "ok (1/3 variants retained)"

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

echo "== 4. request more PCs than available =="
if python3 "$ROOT/scripts/match_samples.py" --genotypes "$TMP/geno.fam" \
     --eigenvec "$TMP/pca.eigenvec" --phenotypes "$TMP/pheno.tsv" \
     --phenotype-name YPDCAFEIN50 --mapping "$TMP/map.tsv" \
     --n-pcs 10 --outdir "$TMP/integration_bad" >/dev/null 2>&1; then
  echo "FAIL: requesting 10 PCs should abort with a clear error"
  exit 1
fi
echo "ok (aborted as expected)"

echo
echo "all tests passed"
