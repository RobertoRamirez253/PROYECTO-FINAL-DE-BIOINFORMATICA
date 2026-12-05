#!/usr/bin/env python3
"""Verify the identity of a FASTQ-derived sample against the published panel.

The ENA records for the 1002 Yeast Genomes project identify isolates with
submission aliases (``sample_BCM_4932_OS_1275``), whereas the phenotype matrix
and the published genotype matrix use the three-letter isolate codes
(``AAA``...).  No public file maps one namespace onto the other, so this
script resolves the correspondence empirically:

  1. a random subset of published SNPs is extracted with PLINK,
  2. the dosages of the sequenced isolate are read from the branch-A VCF,
  3. Pearson correlation between the query dosage vector and every isolate of
     the published panel is computed (``|r|`` so that allele flips do not
     matter),
  4. the best hit is reported together with the gap to the second best.

A true re-sequencing of the same isolate correlates at r > 0.9 with its
published counterpart and clearly above the rest of the panel (median r ~ 0.3).

Usage
-----
verify_sample_identity.py --bfile qc --vcf variants.filtered.vcf.gz \
    --sample OS_1275 --bim published.bim --n-snps 5000 --outdir identity/
"""
from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np


def read_bim(path: Path) -> dict[tuple[str, int], str]:
    out: dict[tuple[str, int], str] = {}
    with path.open() as fh:
        for line in fh:
            f = line.split()
            if len(f) < 4:
                continue
            out[(f[0], int(f[3]))] = f[1]
    return out


def read_vcf_sample(path: Path, sample: str) -> dict[tuple[str, int], float]:
    """Return {(chrom, pos): alt dosage} for one sample of a VCF."""
    opener = gzip.open if str(path).endswith(".gz") else open
    dosages: dict[tuple[str, int], float] = {}
    idx = None
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                if sample not in fields:
                    sys.exit(f"sample {sample} not in VCF header")
                idx = fields.index(sample)
                continue
            if idx is None:
                continue
            gt = fields[idx].split(":")[0]
            if gt in ("./.", ".", "./.", "NA"):
                continue
            alleles = gt.replace("|", "/").split("/")
            if len(alleles) != 2 or "." in alleles:
                continue
            dosages[(fields[0], int(fields[1]))] = float(sum(int(a) for a in alleles))
    return dosages


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bfile", required=True, help="PLINK fileset of the published panel (QC'd)")
    ap.add_argument("--vcf", required=True, help="branch-A filtered VCF")
    ap.add_argument("--sample", required=True, help="sample name as it appears in the VCF")
    ap.add_argument("--bim", required=True, help="published .bim (numeric contigs)")
    ap.add_argument("--n-snps", type=int, default=5000)
    ap.add_argument("--min-corr", type=float, default=0.85)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    roman = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X",
             "XI", "XII", "XIII", "XIV", "XV", "XVI"]
    num = {r: str(i + 1) for i, r in enumerate(roman)}

    bim = read_bim(Path(args.bim))
    query = read_vcf_sample(Path(args.vcf), args.sample)
    print(f"[identity] {len(query):,} genotyped sites for {args.sample}", file=sys.stderr)

    shared = []
    for (chrom, pos), dosage in query.items():
        key = (num.get(chrom, chrom), pos)
        if key in bim:
            shared.append((bim[key], dosage))
    print(f"[identity] {len(shared):,} sites shared with the published panel", file=sys.stderr)
    if len(shared) < 500:
        sys.exit("[identity] not enough shared sites to verify identity")

    rng = np.random.default_rng(42)
    if len(shared) > args.n_snps:
        pick = rng.choice(len(shared), size=args.n_snps, replace=False)
        shared = [shared[i] for i in sorted(pick)]

    ids = [s[0] for s in shared]
    extract = outdir / "extract.txt"
    extract.write_text("\n".join(ids) + "\n")

    raw = outdir / "panel_subset.raw"
    subprocess.run([
        "plink2", "--bfile", args.bfile, "--extract", str(extract),
        "--export", "A", "--out", str(outdir / "panel_subset"),
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    with raw.open() as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        samples, matrix = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            samples.append(f[1])
            matrix.append(f[5:])
    mat = np.array(matrix, dtype=object)
    mat[mat == "NA"] = np.nan
    mat = mat.astype(float)
    mat[mat < 0] = np.nan

    q = np.array([s[1] for s in shared], dtype=float)

    # correlate query against every published isolate
    keep = ~np.isnan(q)
    qv = q[keep]
    m = mat[:, keep]
    qc = qv - qv.mean()
    mc = m - np.nanmean(m, axis=1, keepdims=True)
    num_ = np.nansum(mc * qc, axis=1)
    den = np.sqrt(np.nansum(mc ** 2, axis=1) * np.sum(qc ** 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = np.abs(num_ / den)
    corr = np.nan_to_num(corr)

    order = np.argsort(corr)[::-1]
    with (outdir / "identity_ranking.tsv").open("w") as fh:
        fh.write("rank\tpublished_id\tabs_correlation\n")
        for rank, i in enumerate(order[:20], start=1):
            fh.write(f"{rank}\t{samples[i]}\t{corr[i]:.4f}\n")

    best, second = order[0], order[1]
    verdict = "resolved" if corr[best] >= args.min_corr and corr[best] - corr[second] > 0.02 else "unresolved"
    lines = [
        f"sample                : {args.sample}",
        f"sites compared        : {keep.sum():,}",
        f"best match            : {samples[best]} (|r| = {corr[best]:.4f})",
        f"second best           : {samples[second]} (|r| = {corr[second]:.4f})",
        f"gap                   : {corr[best] - corr[second]:.4f}",
        f"verdict               : {verdict}",
    ]
    (outdir / "identity_report.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"[identity] {verdict}: {args.sample} -> {samples[best]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
