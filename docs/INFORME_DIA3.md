# Informe del día 3 — integración genotipo–fenotipo, PCA y GWAS

**Proyecto:** PROYECTO FINAL DE BIOINFORMÁTICA — From FASTQ to GWAS
**Organismo:** *Saccharomyces cerevisiae* (S288C / R64), 16 cromosomas nucleares
**Fenotipo:** resistencia a cafeína 50 mM (`YPDCAFEIN50`)
**Módulos cubiertos:** 10 `prepare_published_genotypes`, 11 `population_qc`,
12 `pca`, 13 `match_samples`, 14 `gwas`, 15 `report_results`

Este documento resume la tercera etapa del proyecto: la integración validada de
genotipos y fenotipos, el análisis de estructura poblacional, el GWAS y la
generación del reporte. Todos los números provienen de archivos producidos por
el pipeline (`results/`).

---

## 1. Checklist de validación del día 3

| Requisito del proyecto | Estado | Evidencia |
|------------------------|:------:|-----------|
| Genotipos publicados preparados | ✅ | `results/population/published_summary.txt` |
| Filtrado poblacional realizado | ✅ | `results/population/population_qc_summary.txt` |
| PCA generado | ✅ | `results/population/pca.eigenvec`, `fig3_pca.png` |
| Correspondencia genotipo–fenotipo validada | ✅ | `results/integration/sample_matching_report.tsv` |
| GWAS ejecutado | ✅ | `results/gwas/gwas.glm.linear` |
| Corrección Bonferroni aplicada | ✅ | `results/figures/gwas_report.txt` |
| Manhattan plot y QQ plot generados | ✅ | `fig4_manhattan.png`, `fig5_qq.png` |
| Variantes principales anotadas | ✅ | `results/figures/table_top_variants.tsv` |
| DAG final generado | ✅ | `docs/dag_day3.svg` |

---

## 2. Preparación de genotipos publicados (módulo 10)

La matriz `1011GWASMatrix` se distribuye como fileset PLINK con **17 contigs**:
los 16 cromosomas nucleares y el mitocondrial. El módulo:

1. descomprime el archivo y renombra el fileset a `published.*`;
2. restringe a los cromosomas 1–16 con `plink2 --chr 1-16` (descarta 660
   variantes mitocondriales);
3. construye un VCF de sitios con los alelos reales (`REF`/`ALT`) recuperados
   del gVCF poblacional `1011Matrix.gvcf.gz`;
4. escribe `published_samples.tsv` con los 1.011 identificadores.

Resultado: **82.869 variantes bialélicas en 1.011 cepas**, todas con alelos
nucleotídicos verificados (0 sitios sin alelo).

## 3. Control de calidad poblacional (módulo 11)

`plink2 --maf 0.05 --mac 5 --geno 0.10 --mind 0.10 --max-alleles 2 --snps-only`

| Métrica | Antes | Después |
|---------|------:|--------:|
| Muestras | 1.011 | **1.008** |
| Variantes | 82.869 | **82.721** |

No se aplicaron filtros de Hardy-Weinberg: los aislamientos no son una
población panmíctica. Se usa `--snps-only` **sin** `just-acgt` porque la matriz
codifica los alelos como `1`/`2`; con `just-acgt` se eliminarían todas las
variantes.

## 4. Estructura poblacional (módulo 12)

Podado por desequilibrio de ligamiento (`--indep-pairwise 50 5 0.2`) → **10.260
variantes**. PCA sobre esas variantes:

- **PC1: 32,4 %** de la varianza
- **PC2: 12,3 %**
- 10 componentes calculados y usados como covariables

La figura `fig3_pca.png` muestra agrupamientos discretos, consistentes con la
estructura clonal descrita para esta colección (grupos de vino, cerveza,
clínicos y silvestres).

## 5. Integración genotipo–fenotipo (módulo 13)

La unión se hizo **por identificador**, nunca por posición de fila:

  S_GWAS = S_genotipos ∩ S_fenotipos ∩ S_covariables

| Paso | n |
|------|---:|
| Cepas genotipadas (tras QC) | 1.008 |
| Cepas con fenotipo `YPDCAFEIN50` | 971 |
| Cepas con covariables (PC1–PC10) | 1.008 |
| **Cohorte final S_GWAS** | **968** |
| Excluidas por falta de fenotipo | 40 |
| Excluidas por falta de genotipo/covariables | 0 |

Salidas: `matched_samples.tsv`, `excluded_samples.tsv` (con motivo),
`sample_matching_report.tsv`, `phenotypes.plink.tsv`, `covariates.plink.tsv` y
`matching_summary.json`. El módulo aborta si hay identificadores duplicados,
correspondencias ambiguas o intersección vacía; en esta ejecución el estado es
`OK`.

## 6. GWAS (módulo 14)

Modelo lineal aditivo con 10 componentes principales como covariables:

  Yᵢ = β₀ + β₁Gᵢ + Σₖ γₖPCᵢₖ + εᵢ

| Resultado | Valor |
|-----------|-------|
| Variantes evaluadas (M) | 82.721 |
| Muestras | 968 |
| Umbral Bonferroni α = 0,05/M | 6,04 × 10⁻⁷ (−log₁₀ = 6,22) |
| Variantes bajo el umbral | 2.180 |
| Factor de inflación λ | 3,76 |
| Variante líder | `rs60457` (XIII:640.415) |
| Efecto de la líder | β = −0,0488; p = 4,3 × 10⁻²² |

### Sensibilidad al número de componentes

| Covariables | λ | Variantes bajo Bonferroni | p mínimo | Líder |
|-------------|---:|--------------------------:|----------|-------|
| 3 PCs | 28,52 | 28.491 | 4,8 × 10⁻³⁹ | `rs7195` (III) |
| 10 PCs | 3,76 | 2.180 | 4,3 × 10⁻²² | `rs60457` (XIII) |

`rs7195` cae de 4,8 × 10⁻³⁹ a 2,2 × 10⁻¹³ al pasar de 3 a 10 componentes: parte
de esa señal era estructura poblacional. El locus del cromosoma XIII se
mantiene y es la señal más robusta.

## 7. Anotación de las variantes principales (módulos 9 y 15)

Los 82.721 sitios se anotaron con SnpEff y se cruzaron con la tabla del GWAS
por `CHROM:POS`. Las diez variantes con menor p:

| # | Variante | Locus | β | p | Gen / consecuencia |
|--:|----------|-------|---|----|--------------------|
| 1 | rs60457 | XIII:640.415 | −0,049 | 4,3e−22 | GCV2 (sinónima) |
| 2 | rs60468 | XIII:641.329 | −0,052 | 5,8e−19 | SGS1 (sinónima) |
| 3 | rs33309 | VIII:203.533 | −0,054 | 1,1e−18 | AAP1 (upstream) |
| 4 | rs31077 | VII:967.272 | −0,045 | 4,1e−18 | KEL2 (sinónima) |
| 5 | rs28660 | VII:652.601 | −0,048 | 7,1e−18 | PDC6 (sinónima) |
| 6 | rs60473 | XIII:642.355 | −0,057 | 7,6e−18 | SGS1 (sinónima) |
| 7 | rs47728 | XI:580.836 | −0,042 | 4,1e−16 | DRE2 (upstream) |
| 8 | rs12819 | IV:641.111 | −0,051 | 8,9e−16 | MSH6 (sinónima) |
| 9 | rs3556 | II:369.025 | +0,050 | 1,3e−15 | ECM2 (sinónima) |
| 10 | rs68778 | XV:79.937 | −0,051 | 1,5e−15 | YGK3 (upstream) |

Las variantes 1, 2 y 6 forman un solo bloque en XIII (640–642 kb): un haplotipo,
no tres señales independientes.

## 8. Interpretación

- **SGS1** (helicasa RecQ, homóloga de BLM/WRN) participa en la reparación por
  recombinación homóloga y en la respuesta al daño en el ADN; es un candidato
  coherente para una condición que compromete la viabilidad celular.
- **GCV2** y **KEL2** están en el mismo bloque de desequilibrio de ligamiento;
  su asociación probablemente refleja el haplotipo.
- **AAP1** y **DRE2** aparecen como variantes reguladoras (*upstream*).

Ninguna variante líder cambia un aminoácido: son marcadores en desequilibrio de
ligamiento con la variante causal, no el cambio funcional. Por eso se presentan
como **variantes priorizadas**, no como asociaciones causales confirmadas.

## 9. Limitaciones

- λ = 3,76 indica parentesco residual no capturado por 10 componentes
  principales; el proyecto no exige matriz de parentesco ni modelos mixtos.
- La cohorte de 968 cepas no es una muestra aleatoria de la especie.
- La anotación de los sitios del GWAS depende de los alelos del gVCF; en 0
  casos faltó el alelo.

## 10. Reproducción

```bash
nextflow run main.nf -profile local --stage day3 -resume \
    -with-dag docs/dag_day3.dot \
    -with-report results/reports/nextflow_report_day3.html
```
