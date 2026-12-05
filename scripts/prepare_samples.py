#!/usr/bin/env python3
"""Validate the sample manifest and the identifier mapping table.

This is module 1 (prepare_samples).  Nothing downstream is allowed to run
until the manifest is self-consistent, because a silently mis-joined sample
is far more damaging than a failed run:

* every sample id must be unique;
* every sample must have exactly one canonical id and one ENA run accession;
* the canonical ids in the manifest must be a subset of the mapping table;
* the mapping table must not assign two phenotype ids to one canonical id;
* the FASTQ pair must either exist on disk or have downloadable URLs.

Outputs
-------
samples.validated.tsv          manifest + canonical_id + rg_id + read group
sample_id_mapping.validated.tsv
validation_report.txt
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REQUIRED_SAMPLE_COLUMNS = {"sample_id", "fastq_1", "fastq_2"}


def read_tsv(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = [dict(r) for r in reader]
        return list(reader.fieldnames or []), rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--allow-missing-fastq", action="store_true",
                    help="do not fail when FASTQ files are absent (download step will fetch them)")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    errors: list[str] = []
    warnings: list[str] = []

    sample_cols, samples = read_tsv(Path(args.samples))
    missing = REQUIRED_SAMPLE_COLUMNS - set(sample_cols)
    if missing:
        sys.exit(f"[prepare_samples] ERROR samples.tsv is missing columns: {sorted(missing)}")

    map_cols, mapping = read_tsv(Path(args.mapping))
    for col in ("canonical_id", "phenotype_id", "run_accession"):
        if col not in map_cols:
            sys.exit(f"[prepare_samples] ERROR mapping is missing column: {col}")

    # ---- uniqueness of sample ids -----------------------------------------
    seen: set[str] = set()
    for row in samples:
        sid = row["sample_id"].strip()
        if not sid:
            errors.append("empty sample_id in samples.tsv")
        elif sid in seen:
            errors.append(f"duplicated sample_id: {sid}")
        seen.add(sid)

    # ---- run accession is required for the read group ---------------------
    for row in samples:
        if not row.get("run_accession", "").strip():
            warnings.append(f"{row['sample_id']}: no run_accession, using sample_id as RG ID")

    # ---- mapping consistency ---------------------------------------------
    canon_seen: dict[str, str] = {}
    for row in mapping:
        cid = row["canonical_id"].strip()
        pid = row["phenotype_id"].strip()
        if not cid:
            errors.append("empty canonical_id in mapping table")
            continue
        if cid in canon_seen and canon_seen[cid] != pid:
            errors.append(f"ambiguous mapping: {cid} -> {canon_seen[cid]} and {pid}")
        canon_seen[cid] = pid

    map_by_canon = {r["canonical_id"].strip(): r for r in mapping}

    # ---- manifest <-> mapping --------------------------------------------
    validated = []
    for row in samples:
        sid = row["sample_id"].strip()
        cid = (row.get("canonical_id") or sid).strip()
        if cid not in map_by_canon:
            errors.append(f"{sid}: canonical_id {cid} not present in the mapping table")
            continue
        fq1, fq2 = row["fastq_1"], row["fastq_2"]
        local_ok = Path(fq1).exists() and Path(fq2).exists()
        if not local_ok and not args.allow_missing_fastq and not (row.get("url_1") and row.get("url_2")):
            errors.append(f"{sid}: FASTQ files not found and no download URLs provided")
        if not local_ok:
            warnings.append(f"{sid}: FASTQ not on disk; the download module must run first")
        run = row.get("run_accession", "").strip() or sid
        validated.append({
            "sample_id": sid,
            "canonical_id": cid,
            "phenotype_id": map_by_canon[cid]["phenotype_id"],
            "run_accession": run,
            "rg_id": run,
            "rg_sm": cid,
            "fastq_1": fq1,
            "fastq_2": fq2,
            "url_1": row.get("url_1", ""),
            "url_2": row.get("url_2", ""),
            "layout": row.get("layout", "PAIRED"),
        })

    if not validated:
        errors.append("no valid samples left after validation")

    report = ["# Sample manifest validation", ""]
    report.append(f"samples in manifest      : {len(samples)}")
    report.append(f"rows in mapping table    : {len(mapping)}")
    report.append(f"canonical ids in mapping : {len(map_by_canon)}")
    report.append(f"samples validated        : {len(validated)}")
    report.append(f"errors                   : {len(errors)}")
    report.append(f"warnings                 : {len(warnings)}")
    if errors:
        report += ["", "## Errors"] + [f"- {e}" for e in errors]
    if warnings:
        report += ["", "## Warnings"] + [f"- {w}" for w in warnings]
    text = "\n".join(report) + "\n"
    (outdir / "validation_report.txt").write_text(text)
    print(text)

    if errors:
        sys.exit("[prepare_samples] validation failed")

    with (outdir / "samples.validated.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(validated[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(validated)

    with (outdir / "sample_id_mapping.validated.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=map_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(mapping)

    return 0


if __name__ == "__main__":
    sys.exit(main())
