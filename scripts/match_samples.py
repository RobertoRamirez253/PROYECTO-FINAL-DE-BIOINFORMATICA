#!/usr/bin/env python3
"""Module 13 (match_samples): integrate genotypes, phenotypes and covariates.

The join is performed on identifiers, never on row order.  If the tables are
inconsistent the module stops the pipeline instead of allowing PLINK to run a
GWAS on mis-assigned phenotypes.

S_GWAS = S_genotypes INTERSECT S_phenotypes INTERSECT S_covariates

Outputs
-------
matched_samples.tsv          final cohort, one row per sample
excluded_samples.tsv         every dropped sample with the reason
sample_matching_report.tsv   step-by-step counts (also printed)
phenotypes.plink.tsv         FID IID phenotype (PLINK 2 --pheno)
covariates.plink.tsv         FID IID PC1..PCk  (PLINK 2 --covar)
matching_summary.json        machine-readable summary for the report
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path


def opener(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_plink_samples(path: Path) -> list[tuple[str, str]]:
    """Read FID/IID from a .fam or .psam file."""
    rows: list[tuple[str, str]] = []
    with opener(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            fields = line.split()
            if fields[0].startswith("#"):
                # .psam header: #FID IID ... or #IID ...
                continue
            if len(fields) == 1:
                rows.append((fields[0], fields[0]))
            else:
                rows.append((fields[0], fields[1]))
    return rows


def read_eigenvec(path: Path, n_pcs: int) -> tuple[list[tuple[str, str]], dict[str, list[float]]]:
    rows: list[tuple[str, str]] = []
    values: dict[str, list[float]] = {}
    available = None
    with opener(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            fields = line.split()
            if fields[0].startswith("#"):
                continue
            fid, iid = fields[0], fields[1]
            if available is None:
                available = len(fields) - 2
                if available < n_pcs:
                    sys.exit(
                        f"[match_samples] ERROR the eigenvec file only has "
                        f"{available} principal components but {n_pcs} were requested. "
                        f"Re-run the pca module with at least {n_pcs} components "
                        f"(the pipeline does this automatically)."
                    )
            rows.append((fid, iid))
            values[iid] = [float(x) for x in fields[2:2 + n_pcs]]
    return rows, values


def read_phenotypes(path: Path, column: str) -> dict[str, float]:
    """Read the 1002-genomes phenotype matrix (first column = isolate id)."""
    with opener(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        if column not in header:
            sys.exit(f"[match_samples] ERROR phenotype '{column}' not in {header[:6]}...")
        idx = header.index(column)
        out: dict[str, float] = {}
        for row in reader:
            if not row or not row[0].strip():
                continue
            sid = row[0].strip()
            raw = row[idx].strip() if idx < len(row) else ""
            if raw in ("", "NA", "NaN", "nan"):
                continue
            try:
                val = float(raw)
            except ValueError:
                continue
            if math.isfinite(val):
                out[sid] = val
    return out


def read_mapping(path: Path) -> tuple[dict[str, str], list[str]]:
    """canonical_id -> phenotype_id, plus a list of ambiguity messages."""
    mapping: dict[str, str] = {}
    problems: list[str] = []
    with opener(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            cid = (row.get("canonical_id") or "").strip()
            pid = (row.get("phenotype_id") or "").strip()
            if not cid:
                continue
            if cid in mapping and mapping[cid] != pid:
                problems.append(f"{cid} -> {mapping[cid]} / {pid}")
            mapping[cid] = pid
    return mapping, problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genotypes", required=True, help=".fam or .psam after population QC")
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--phenotypes", required=True, help="raw phenotype matrix")
    ap.add_argument("--phenotype-name", required=True)
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--n-pcs", type=int, default=3)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    report: list[tuple[str, int]] = []
    fatal: list[str] = []

    geno = read_plink_samples(Path(args.genotypes))
    if not geno:
        sys.exit("[match_samples] ERROR no samples in the genotype file")
    ids = [iid for _, iid in geno]
    if len(ids) != len(set(ids)):
        fatal.append("duplicated IID in the genotype file")
    report.append(("genotyped samples", len(geno)))

    cov_ids, cov_values = read_eigenvec(Path(args.eigenvec), args.n_pcs)
    cov_set = {iid for _, iid in cov_ids}
    report.append(("samples with covariates", len(cov_set)))

    pheno = read_phenotypes(Path(args.phenotypes), args.phenotype_name)
    report.append((f"phenotyped samples ({args.phenotype_name})", len(pheno)))

    mapping, ambiguity = read_mapping(Path(args.mapping))
    if ambiguity:
        fatal.extend([f"ambiguous identifier mapping: {m}" for m in ambiguity])
    report.append(("identifier mappings", len(mapping)))

    # ---- translate genotype ids into phenotype ids ------------------------
    translated: dict[str, str] = {}
    unmapped: list[str] = []
    for _, iid in geno:
        pid = mapping.get(iid)
        if pid is None:
            pid = iid if iid in pheno else None
        if pid is None or pid == "NA" or pid not in pheno:
            unmapped.append(iid)
            continue
        translated[iid] = pid

    matched = [iid for _, iid in geno if iid in translated and iid in cov_set]
    excluded = []
    for fid, iid in geno:
        if iid not in translated:
            excluded.append((fid, iid, "no phenotype for the mapped identifier"))
        elif iid not in cov_set:
            excluded.append((fid, iid, "no principal components available"))

    report.append(("samples excluded without phenotype", len(unmapped)))
    report.append(("S_GWAS (genotypes & phenotypes & covariates)", len(matched)))

    if not matched:
        fatal.append("the intersection of genotypes, phenotypes and covariates is empty")
    if len(matched) < 3:
        fatal.append("fewer than 3 samples remain; GWAS is not identifiable")

    with (outdir / "sample_matching_report.tsv").open("w") as fh:
        fh.write("step\tn_samples\n")
        for step, n in report:
            fh.write(f"{step}\t{n}\n")
        fh.write(f"status\t{'OK' if not fatal else 'FAILED'}\n")

    print("[match_samples] integration summary")
    for step, n in report:
        print(f"  {step:<55} {n:>6}")
    for msg in fatal:
        print(f"  FATAL: {msg}")

    if fatal:
        (outdir / "sample_matching_report.tsv").open("a").write(
            "error\t" + "; ".join(fatal) + "\n")
        sys.exit("[match_samples] integration validation failed")

    # ---- outputs ----------------------------------------------------------
    with (outdir / "matched_samples.tsv").open("w") as fh:
        fh.write("FID\tIID\tphenotype_id\tphenotype\t" +
                 "\t".join(f"PC{i}" for i in range(1, args.n_pcs + 1)) + "\n")
        for fid, iid in geno:
            if iid not in matched:
                continue
            pcs = "\t".join(f"{v:.6g}" for v in cov_values[iid])
            fh.write(f"{fid}\t{iid}\t{translated[iid]}\t{pheno[translated[iid]]:.6g}\t{pcs}\n")

    with (outdir / "excluded_samples.tsv").open("w") as fh:
        fh.write("FID\tIID\treason\n")
        for fid, iid, reason in excluded:
            fh.write(f"{fid}\t{iid}\t{reason}\n")

    with (outdir / "phenotypes.plink.tsv").open("w") as fh:
        fh.write("FID\tIID\tPHENOTYPE\n")
        for fid, iid in geno:
            if iid in matched:
                fh.write(f"{fid}\t{iid}\t{pheno[translated[iid]]:.6g}\n")

    with (outdir / "covariates.plink.tsv").open("w") as fh:
        fh.write("FID\tIID\t" + "\t".join(f"PC{i}" for i in range(1, args.n_pcs + 1)) + "\n")
        for fid, iid in geno:
            if iid in matched:
                pcs = "\t".join(f"{v:.6g}" for v in cov_values[iid])
                fh.write(f"{fid}\t{iid}\t{pcs}\n")

    summary = {
        "phenotype": args.phenotype_name,
        "n_genotyped": len(geno),
        "n_phenotyped": len(pheno),
        "n_covariates": len(cov_set),
        "n_matched": len(matched),
        "n_excluded": len(excluded),
        "n_unmapped": len(unmapped),
        "n_pcs": args.n_pcs,
    }
    (outdir / "matching_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
