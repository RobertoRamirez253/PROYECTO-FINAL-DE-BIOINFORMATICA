#!/usr/bin/env python3
"""Build a site-only VCF from the published GWAS matrix (branch B).

The 1011GWASMatrix distributed by the 1002 Yeast Genomes consortium is a PLINK
binary fileset in which the alleles are coded ``1``/``2`` (additive coding)
rather than nucleotides.  SnpEff needs real REF/ALT alleles, so when the
published gVCF is available we look up the alleles at every genotyped
position; otherwise the sites are emitted without alleles and the annotation
step is skipped for branch B.

Usage
-----
published_sites_vcf.py --bim published.bim --sizes chromosome_sizes.tsv \
                       [--gvcf 1011Matrix.gvcf.gz] --out published_sites.vcf
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X",
         "XI", "XII", "XIII", "XIV", "XV", "XVI"]


def opener(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bim", required=True)
    ap.add_argument("--sizes", required=True)
    ap.add_argument("--gvcf", default="")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # Roman <-> RefSeq accession map (the published gVCF uses accessions)
    acc2roman: dict[str, str] = {}
    with open(args.sizes) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc2roman[row["refseq_accession"]] = row["chrom"]

    def normalize(chrom: str) -> str | None:
        """Accept chromosome1 / chr1 / 1 / NC_001133.9 / I and return the Roman name."""
        if chrom in acc2roman:
            return acc2roman[chrom]
        if chrom in ROMAN:
            return chrom
        low = chrom.lower()
        for prefix in ("chromosome", "chrm", "chr"):
            if low.startswith(prefix):
                low = low[len(prefix):]
                break
        if low.isdigit() and 1 <= int(low) <= 16:
            return ROMAN[int(low) - 1]
        return None

    sites: list[tuple[str, str, str]] = []          # (chrom, pos, rsid)
    with open(args.bim) as fh:
        for line in fh:
            fields = line.split()
            if len(fields) < 5:
                continue
            chrom = fields[0]
            try:
                idx = int(chrom)
            except ValueError:
                continue
            if not 1 <= idx <= 16:
                continue
            sites.append((ROMAN[idx - 1], fields[3], fields[1]))

    wanted = {(c, p): rs for c, p, rs in sites}
    alleles: dict[tuple[str, str], tuple[str, str]] = {}

    if args.gvcf and Path(args.gvcf).stat().st_size > 0:
        print(f"[sites] scanning alleles from {args.gvcf}", file=sys.stderr)
        with opener(args.gvcf) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                fields = line.split("\t", 6)
                if len(fields) < 5:
                    continue
                chrom = normalize(fields[0])
                if chrom is None:
                    continue
                key = (chrom, fields[1])
                if key not in wanted or key in alleles:
                    continue
                ref = fields[3].upper()
                alt = fields[4].split(",")[0].upper()
                if ref in ("A", "C", "G", "T") and alt in ("A", "C", "G", "T") and alt != ref:
                    alleles[key] = (ref, alt)
        print(f"[sites] alleles found for {len(alleles):,}/{len(sites):,} sites",
              file=sys.stderr)

    written = 0
    with open(args.out, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=1011GWASMatrix (1002 Yeast Genomes) processed by "
                  "published_sites_vcf.py\n")
        with open(args.sizes) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                out.write(f"##contig=<ID={row['chrom']},length={row['length_bp']}>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, rsid in sites:
            ref, alt = alleles.get((chrom, pos), ("N", "<NON_REF>"))
            out.write(f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\t.\t.\n")
            written += 1

    print(f"[sites] wrote {written:,} sites ({len(alleles):,} with real alleles)",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
