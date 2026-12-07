#!/usr/bin/env python3
"""Module 15 (report_results): all mandatory figures and result tables.

Produced figures (the six required by the project brief plus one supporting
figure for the chromosome coverage metric):
  1 fig1_variant_filtering.png        variants before/after each filter
  2 fig2_consequence_distribution.png functional consequences of the called variants
  3 fig3_pca.png                      population structure coloured by phenotype
  4 fig4_manhattan.png                GWAS Manhattan plot (16 chromosomes)
  5 fig5_qq.png                       QQ plot with genomic inflation factor
  6 fig6_genotype_phenotype.png       phenotype distribution per genotype of the top hit
  + fig7_chromosome_coverage.png      sequencing depth per chromosome (FASTQ branch)

Also writes table_top_variants.tsv (top 10 hits + functional annotation) and
gwas_report.txt (numbers quoted in the README).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import math
import sys
from pathlib import Path
from statistics import NormalDist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

plt.rcParams.update({
    "figure.dpi": 130,
    "savefig.dpi": 200,
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.6,
})

PALETTE = ["#2b6cb0", "#dd6b20", "#2f855a", "#6b46c1", "#c53030", "#b7791f"]
IMPACT_COLORS = {
    "HIGH": "#c53030", "MODERATE": "#dd6b20", "LOW": "#2b6cb0",
    "MODIFIER": "#718096",
}


def opener(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_tsv(path: Path) -> list[dict]:
    with opener(path) as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def cli() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--filtering", required=True, help="filtering_statistics.tsv")
    ap.add_argument("--consequence-summary", required=True)
    ap.add_argument("--annotation-table", required=True)
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--eigenval", required=True)
    ap.add_argument("--gwas", required=True)
    ap.add_argument("--top-raw", required=True)
    ap.add_argument("--phenotypes-plink", required=True)
    ap.add_argument("--sizes", required=True, help="chromosome_sizes.tsv")
    ap.add_argument("--coverage", default="", help="optional chromosome coverage table")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--phenotype-name", default="phenotype")
    ap.add_argument("--n-pcs", type=int, default=10, help="number of PCs used as covariates")
    return ap.parse_args()


# --------------------------------------------------------------------------
# 1. variant filtering
# --------------------------------------------------------------------------
def fig_variant_filtering(path: Path, out: Path) -> dict:
    rows = [r for r in read_tsv(path) if r.get("stage")]
    stages = [r["stage"] for r in rows]
    counts = [int(float(r["n_variants"])) for r in rows]
    stage_es = {
        "raw": "crudas",
        "normalised": "normalizadas",
        "biallelic_snps": "SNPs bialélicos",
        "dp_gq_masked": "DP/GQ enmascarados",
        "qual_filtered": "QUAL filtrado",
        "final": "finales",
    }
    labels = [stage_es.get(s, s.replace("_", " ")) for s in stages]

    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    bars = ax.bar(range(len(counts)), counts, color=PALETTE[0], width=0.65)
    bars[-1].set_color(PALETTE[2])
    ax.set_xticks(range(len(counts)))
    ax.set_xticklabels(labels, rotation=25, ha="right")
    ax.set_ylabel("número de variantes")
    ax.set_title("Cascada de filtrado de variantes (rama FASTQ)")
    ax.set_yscale("log")
    for i, v in enumerate(counts):
        ax.text(i, v * 1.12, f"{v:,}", ha="center", va="bottom", fontsize=8)
    ax.set_ylim(min(counts) * 0.5, max(counts) * 2.2)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return {"stages": stages, "counts": counts}


# --------------------------------------------------------------------------
# 2. functional consequences
# --------------------------------------------------------------------------
def fig_consequences(path: Path, out: Path) -> dict:
    rows = read_tsv(path)
    cons_rows = []
    for r in rows:
        try:
            cons_rows.append((r["consequence"], int(float(r["n_variants"])),
                              float(r["percentage"])))
        except (KeyError, ValueError):
            continue
    cons_rows.sort(key=lambda r: -r[1])
    cons_rows = cons_rows[:12]
    consequence_es = {
        "upstream_gene_variant": "aguas arriba del gen",
        "downstream_gene_variant": "aguas abajo del gen",
        "synonymous_variant": "sinónima",
        "intergenic_region": "intergénica",
        "missense_variant": "missense",
        "intron_variant": "intrónica",
        "stop_gained": "codón de parada ganado",
        "stop_retained_variant": "parada conservada",
        "start_lost": "inicio perdido",
        "stop_lost": "parada perdida",
        "start_retained_variant": "inicio conservado",
        "splice_region_variant": "región de splicing",
        "splice_acceptor_variant": "acceptor de splicing",
        "splice_donor_variant": "donador de splicing",
        "frameshift_variant": "cambio de marco",
        "inframe_insertion": "inserción en marco",
        "inframe_deletion": "deleción en marco",
        "non_coding_transcript_exon_variant": "exón no codificante",
        "5_prime_UTR_variant": "región 5' UTR",
        "3_prime_UTR_variant": "región 3' UTR",
    }
    names = [consequence_es.get(c, c.replace("_", " ")) for c, _, _ in cons_rows]
    values = [v for _, v, _ in cons_rows]

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    colors = PALETTE * 3
    ax.barh(range(len(values))[::-1], values, color=colors[:len(values)])
    ax.set_yticks(range(len(values))[::-1])
    ax.set_yticklabels(names, fontsize=8.5)
    ax.set_xlabel("número de variantes (rama FASTQ, anotadas con SnpEff)")
    ax.set_title("Consecuencias funcionales")
    for i, v in zip(range(len(values))[::-1], values):
        ax.text(v * 1.01, i, f"{v:,}", va="center", fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlim(1, max(values) * 3)
    fig.subplots_adjust(left=0.38, right=0.95, top=0.88, bottom=0.14)
    fig.savefig(out)
    plt.close(fig)
    return {"consequences": dict(zip(names, values))}


# --------------------------------------------------------------------------
# 3. PCA
# --------------------------------------------------------------------------
def fig_pca(eigenvec: Path, eigenval: Path, out: Path, phenotype_name: str) -> dict:
    vectors = []
    with opener(eigenvec) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            vectors.append((fields[0], fields[1], float(fields[2]), float(fields[3])))
    eig = [float(x) for x in opener(eigenval).read().split()]
    var = [100 * e / sum(eig) for e in eig[:3]]

    pc1 = np.array([v[2] for v in vectors])
    pc2 = np.array([v[3] for v in vectors])

    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    ax.scatter(pc1, pc2, s=9, alpha=0.55, color=PALETTE[0], edgecolors="none",
               label=f"n = {len(vectors)} aislamientos")
    ax.set_xlabel(f"PC1 ({var[0]:.1f} % de la varianza)")
    ax.set_ylabel(f"PC2 ({var[1]:.1f} % de la varianza)")
    ax.set_title(f"Estructura poblacional de {len(vectors)} aislamientos de S. cerevisiae")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return {"n": len(vectors), "pc1_var": var[0], "pc2_var": var[1]}


# --------------------------------------------------------------------------
# 4/5. GWAS
# --------------------------------------------------------------------------
def load_gwas(path: Path) -> list[dict]:
    rows = []
    with opener(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                # PLINK writes "#CHROM"; drop the leading '#' only
                header = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if header is None:
                continue
            fields = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, fields)))
    return rows


def fig_manhattan(rows: list[dict], sizes: dict[str, int], out: Path,
                  alpha: float, top_hits: list[dict], n_pcs: int = 10) -> dict:
    offsets, running = {}, 0
    for chrom, length in sizes.items():
        offsets[chrom] = running
        running += length
    cum = []
    pvals = []
    chroms = []
    for r in rows:
        chrom = r["CHROM"]
        pos = int(float(r["POS"]))
        try:
            p = float(r["P"])
        except (KeyError, ValueError):
            continue
        if not (0 < p <= 1):
            continue
        cum.append(offsets.get(chrom, 0) + pos)
        pvals.append(p)
        chroms.append(chrom)

    cum = np.array(cum)
    pvals = np.array(pvals)
    chroms = np.array(chroms)
    logp = -np.log10(pvals)
    order = [c for c in sizes]
    chrom_index = {c: i for i, c in enumerate(order)}

    fig, ax = plt.subplots(figsize=(9.2, 4.0))
    for chrom in order:
        mask = chroms == chrom
        if not mask.any():
            continue
        ax.scatter(cum[mask], logp[mask], s=5, alpha=0.75,
                   color=PALETTE[0] if chrom_index[chrom] % 2 == 0 else "#4299e1",
                   edgecolors="none")
    bonferroni = -math.log10(alpha / len(pvals))
    ax.axhline(bonferroni, color="#c53030", lw=1.0, ls="--",
               label=f"Bonferroni α = {alpha}/{len(pvals):,} → {bonferroni:.2f}")
    suggestive = -math.log10(1.0 / len(pvals))
    ax.axhline(suggestive, color="#718096", lw=0.8, ls=":", label="sugestiva (p = 1/M)")
    for hit in top_hits[:3]:
        y = -math.log10(float(hit["P"]))
        x = offsets.get(hit["CHROM"], 0) + int(float(hit["POS"]))
        ax.annotate(hit["ID"], (x, y), textcoords="offset points", xytext=(3, 4),
                    fontsize=6.5, color="#742a2a")
    ax.set_xlabel("cromosoma (I..XVI, concatenados)")
    ax.set_ylabel(r"$-\log_{10}(p)$")
    ax.set_title(f"GWAS de resistencia a cafeína 50 mM (regresión lineal, {n_pcs} PCs)")
    ax.set_xticks([offsets[c] + sizes[c] / 2 for c in order])
    ax.set_xticklabels(order, fontsize=7.5)
    ax.legend(loc="upper right", frameon=False, fontsize=7.5)
    ax.set_xlim(0, running)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return {"n_tested": int(len(pvals)), "bonferroni": bonferroni}


def fig_qq(rows: list[dict], out: Path) -> dict:
    p = np.array([float(r["P"]) for r in rows
                  if r.get("P") not in (None, "") and 0 < float(r["P"]) <= 1])
    p = np.sort(p)
    n = p.size
    expected = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    observed = -np.log10(p)
    # two-sided z score, numerically stable for extremely small p-values
    nd = NormalDist()
    chi2 = np.array([(-nd.inv_cdf(min(max(x, 1e-300), 1 - 1e-16) / 2)) ** 2 for x in p])
    lam = float(np.median(chi2) / 0.4549364)

    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    ax.scatter(expected, observed, s=6, alpha=0.6, color=PALETTE[0], edgecolors="none")
    lim = max(expected.max(), observed.max()) * 1.03
    ax.plot([0, lim], [0, lim], color="#c53030", lw=1.0, ls="--", label="esperado bajo la hipótesis nula")
    ax.set_xlabel(r"$-\log_{10}(p)$ esperado")
    ax.set_ylabel(r"$-\log_{10}(p)$ observado")
    ax.set_title(f"Gráfico QQ (λ = {lam:.3f})")
    ax.legend(loc="upper left", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return {"lambda": float(lam), "n": int(n)}


def fig_genotype_phenotype(raw: Path, out: Path, top_id: str) -> dict:
    lines = [l for l in opener(raw) if l.strip()]
    header = lines[0].rstrip("\n").split("\t")
    rows = [l.rstrip("\n").split("\t") for l in lines[1:]]
    geno_col = len(header) - 1
    pheno_col = header.index("PHENOTYPE") if "PHENOTYPE" in header else None
    if pheno_col is None:
        return {"skipped": "no PHENOTYPE column in the raw file"}

    groups: dict[int, list[float]] = {0: [], 1: [], 2: []}
    for r in rows:
        try:
            dosage = int(round(float(r[geno_col])))
            pheno = float(r[pheno_col])
        except (ValueError, IndexError):
            continue
        # PLINK writes -9 for samples without a phenotype and -9 is also the
        # usual "missing" sentinel; the phenotype itself is a growth ratio >= 0
        if dosage in groups and math.isfinite(pheno) and 0.0 <= pheno <= 10.0:
            groups[dosage].append(pheno)

    present = [(k, v) for k, v in groups.items() if v]
    if not present:
        return {"skipped": "no genotype/phenotype pairs"}

    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    data = [v for _, v in present]
    labels = [f"dosis {k}\n(n={len(v)})" for k, v in present]
    bp = ax.boxplot(data, patch_artist=True, widths=0.5, showfliers=False,
                    medianprops={"color": "#1a202c", "lw": 1.2})
    for patch, color in zip(bp["boxes"], PALETTE):
        patch.set_facecolor(color)
        patch.set_alpha(0.55)
    rng = np.random.default_rng(1)
    for i, (k, values) in enumerate(present, start=1):
        ax.scatter(rng.normal(i, 0.06, len(values)), values, s=5, alpha=0.5,
                   color="#2d3748", edgecolors="none")
    ax.set_xticklabels(labels)
    ax.set_ylabel("razón de crecimiento (cafeína 50 mM / YPD)")
    ax.set_title(f"Asociación principal: {top_id}")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return {"variant": top_id, "group_sizes": {k: len(v) for k, v in present},
            "group_means": {k: float(np.mean(v)) for k, v in present}}


# --------------------------------------------------------------------------
# supporting figures
# --------------------------------------------------------------------------
def fig_coverage(path: Path, out: Path) -> dict:
    rows = read_tsv(path)
    chroms = [r["chrom"] for r in rows]
    depth = [float(r["mean_depth"]) for r in rows]
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    ax.bar(chroms, depth, color=PALETTE[0])
    ax.axhline(np.mean(depth), color="#c53030", ls="--", lw=1,
               label=f"media = {np.mean(depth):.1f}x")
    ax.set_ylabel("profundidad media (x)")
    ax.set_title("Cobertura por cromosoma del aislamiento secuenciado")
    ax.tick_params(axis="x", labelsize=7)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return {"mean_depth": float(np.mean(depth))}



# --------------------------------------------------------------------------
def main() -> int:
    args = cli()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sizes = {r["chrom"]: int(r["length_bp"]) for r in read_tsv(Path(args.sizes))}
    results: dict = {}

    results["variant_filtering"] = fig_variant_filtering(
        Path(args.filtering), outdir / "fig1_variant_filtering.png")
    results["consequences"] = fig_consequences(
        Path(args.consequence_summary), outdir / "fig2_consequence_distribution.png")
    results["pca"] = fig_pca(Path(args.eigenvec), Path(args.eigenval),
                             outdir / "fig3_pca.png", args.phenotype_name)

    gwas = load_gwas(Path(args.gwas))
    gwas = [r for r in gwas if r.get("TEST") in (None, "ADD") and r.get("P")]
    # PLINK works with numeric contig codes (1..16); the reference, the GFF3
    # and SnpEff use the canonical Roman numerals.  Translate once here so
    # that every figure, table and join uses the same identifiers.
    roman = {str(i + 1): c for i, c in enumerate(sizes)}
    for r in gwas:
        r["CHROM"] = roman.get(str(r["CHROM"]).lstrip("chr"), r["CHROM"])
    gwas.sort(key=lambda r: float(r["P"]) if r.get("P") else 1.0)
    results["manhattan"] = fig_manhattan(gwas, sizes,
                                         outdir / "fig4_manhattan.png", args.alpha,
                                         gwas[:5], args.n_pcs)
    results["qq"] = fig_qq(gwas, outdir / "fig5_qq.png")
    top = gwas[0]
    results["genotype_phenotype"] = fig_genotype_phenotype(
        Path(args.top_raw), outdir / "fig6_genotype_phenotype.png", top["ID"])

    if args.coverage and Path(args.coverage).exists():
        results["coverage"] = fig_coverage(Path(args.coverage),
                                           outdir / "fig7_chromosome_coverage.png")

    # ---- top-10 table joined with SnpEff annotation -----------------------
    ann = {}
    if Path(args.annotation_table).exists():
        for r in read_tsv(Path(args.annotation_table)):
            ann.setdefault(f"{r['chrom']}:{r['pos']}", r)
    with (outdir / "table_top_variants.tsv").open("w") as fh:
        fh.write("rank\tvariant_id\tchrom\tpos\teffect_allele\tbeta\tse\tp\t"
                 "gene\tconsequence\timpact\n")
        for i, r in enumerate(gwas[:10], start=1):
            a = ann.get(f"{r['CHROM']}:{r['POS']}", {})
            fh.write(f"{i}\t{r['ID']}\t{r['CHROM']}\t{r['POS']}\t{r.get('A1', '')}\t"
                     f"{r.get('BETA', '')}\t{r.get('SE', '')}\t{r.get('P', '')}\t"
                     f"{a.get('gene', '')}\t{a.get('consequence', '')}\t{a.get('impact', '')}\n")

    # ---- textual report ---------------------------------------------------
    n_samples = 0
    if Path(args.phenotypes_plink).exists():
        with opener(Path(args.phenotypes_plink)) as fh:
            n_samples = max(sum(1 for _ in fh) - 1, 0)
    lines = ["# Resumen del GWAS y del control de calidad", "",
             f"fenotipo: {args.phenotype_name}",
             f"muestras en el GWAS: {n_samples}",
             f"variantes evaluadas: {results['manhattan']['n_tested']:,}",
             f"umbral de Bonferroni: p < {10 ** -results['manhattan']['bonferroni']:.3e} "
             f"(-log10 = {results['manhattan']['bonferroni']:.2f})",
             f"factor de inflación genómica (lambda): {results['qq']['lambda']:.3f}",
             f"variante principal: {top['ID']} ({top['CHROM']}:{top['POS']}) "
             f"beta={top.get('BETA')} p={top.get('P')}",
             f"PCA: PC1 {results['pca']['pc1_var']:.1f} % / PC2 {results['pca']['pc2_var']:.1f} % "
             f"de la varianza sobre {results['pca']['n']} aislamientos",
             ""]
    n_sig = sum(1 for r in gwas if float(r["P"]) < 10 ** -results["manhattan"]["bonferroni"])
    lines.append(f"variantes por debajo de Bonferroni: {n_sig}")
    if n_sig == 0:
        lines.append("interpretación: no hay asociación significativa a nivel de genoma; las "
                     "variantes principales deben describirse como priorizadas o exploratorias.")
    with (outdir / "gwas_report.txt").open("w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))

    return 0


if __name__ == "__main__":
    sys.exit(main())
