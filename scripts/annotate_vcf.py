#!/usr/bin/env python3
"""Convert the SnpEff ANN field into a tidy table and a summary.

SnpEff writes one VCF INFO/ANN entry per allele with fields separated by
``|`` (Allele, Annotation, Annotation_Impact, Gene_Name, Gene_ID,
Feature_Type, Feature_ID, Transcript_BioType, Rank, HGVS.c, HGVS.p, ...).
This module turns that into:

  variant_annotations.tsv  one row per non-redundant (variant, gene, consequence)
  consequence_summary.tsv  counts per consequence and per impact
  annotation_summary.txt   human-readable digest

Usage: annotate_vcf.py --vcf annotated.vcf.gz --outdir annotation/
"""
from __future__ import annotations

import argparse
import gzip
import sys
from collections import Counter
from pathlib import Path

IMPACT_ORDER = ["HIGH", "MODERATE", "LOW", "MODIFIER"]

# SnpEff consequence strings may be combinations ("missense_variant&splice_region_variant").
CONSEQUENCE_ORDER = [
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "splice_acceptor_variant", "splice_donor_variant", "missense_variant",
    "inframe_insertion", "inframe_deletion", "synonymous_variant",
    "stop_retained_variant", "start_retained_variant", "5_prime_UTR_variant",
    "3_prime_UTR_variant", "intron_variant", "upstream_gene_variant",
    "downstream_gene_variant", "intergenic_region", "splice_region_variant",
]


def opener(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_ann(info: str) -> list[list[str]]:
    for field in info.split(";"):
        if field.startswith("ANN="):
            return [entry.split("|") for entry in field[4:].split(",")]
    return []


def primary_consequence(annotation: str) -> str:
    """Pick the most severe term out of a comma/& separated combination."""
    terms = [t for t in annotation.replace("&", ",").split(",") if t]
    for rank in CONSEQUENCE_ORDER:
        if rank in terms:
            return rank
    return terms[0] if terms else "unknown"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    consequence_counts: Counter = Counter()
    impact_counts: Counter = Counter()
    chrom_counts: Counter = Counter()
    n_variants = 0
    n_rows = 0

    table = outdir / "variant_annotations.tsv"
    with opener(args.vcf) as fh, table.open("w") as out:
        out.write("variant_id\tchrom\tpos\tref\talt\tgene\tgene_id\t"
                  "consequence\timpact\thgvs_c\thgvs_p\tfeature_type\n")
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom, pos, vid, ref, alt, info = fields[0], fields[1], fields[2], fields[3], fields[4], fields[7]
            n_variants += 1
            chrom_counts[chrom] += 1
            entries = parse_ann(info)
            if not entries:
                consequence_counts["intergenic_region"] += 1
                impact_counts["MODIFIER"] += 1
                out.write(f"{chrom}:{pos}:{ref}:{alt}\t{chrom}\t{pos}\t{ref}\t{alt}\t\t\t"
                          f"intergenic_region\tMODIFIER\t\t\t\n")
                n_rows += 1
                continue
            seen = set()
            for entry in entries:
                entry = entry + [""] * (11 - len(entry))
                annotation, impact, gene, gene_id = entry[1], entry[2], entry[3], entry[4]
                cons = primary_consequence(annotation)
                key = (gene, cons)
                if key in seen:
                    continue
                seen.add(key)
                out.write(f"{chrom}:{pos}:{ref}:{alt}\t{chrom}\t{pos}\t{ref}\t{alt}\t"
                          f"{gene}\t{gene_id}\t{cons}\t{impact}\t{entry[9]}\t{entry[10]}\t{entry[5]}\n")
                consequence_counts[cons] += 1
                impact_counts[impact or "MODIFIER"] += 1
                n_rows += 1

    with (outdir / "consequence_summary.tsv").open("w") as fh:
        fh.write("consequence\tn_variants\tpercentage\n")
        total = sum(consequence_counts.values()) or 1
        for cons, n in sorted(consequence_counts.items(), key=lambda kv: -kv[1]):
            fh.write(f"{cons}\t{n}\t{100 * n / total:.2f}\n")

    with (outdir / "impact_summary.tsv").open("w") as fh:
        fh.write("impact\tn_variants\tpercentage\n")
        total_imp = sum(impact_counts.values()) or 1
        for impact in IMPACT_ORDER:
            n = impact_counts.get(impact, 0)
            fh.write(f"{impact}\t{n}\t{100 * n / total_imp:.2f}\n")

    with (outdir / "variants_per_chromosome.tsv").open("w") as fh:
        fh.write("chrom\tn_annotated_variants\n")
        for chrom, n in sorted(chrom_counts.items(), key=lambda kv: kv[0]):
            fh.write(f"{chrom}\t{n}\n")

    summary = [
        "# Functional annotation summary",
        "",
        f"variants annotated : {n_variants:,}",
        f"annotation rows    : {n_rows:,}",
        "",
        "## Impact distribution",
    ]
    total_imp = sum(impact_counts.values()) or 1
    for impact in IMPACT_ORDER:
        n = impact_counts.get(impact, 0)
        summary.append(f"{impact:<10} {n:>8,}  ({100 * n / total_imp:5.2f}%)")
    summary += ["", "## Top consequences"]
    for cons, n in sorted(consequence_counts.items(), key=lambda kv: -kv[1])[:12]:
        summary.append(f"{cons:<28} {n:>8,}")
    (outdir / "annotation_summary.txt").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
