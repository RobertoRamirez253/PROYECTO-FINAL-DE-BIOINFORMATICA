# PROYECTO FINAL DE BIOINFORMÁTICA

## From FASTQ to GWAS — *Saccharomyces cerevisiae* (1002 Yeast Genomes)

Pipeline **Nextflow (DSL2)** de 15 módulos que va de lecturas crudas de
secuenciación hasta un estudio de asociación de genoma completo (GWAS) en
*S. cerevisiae*, procesando los **16 cromosomas nucleares** del genoma de
referencia S288C/R64. Consta de dos ramas que convergen en una integración
genotipo–fenotipo validada:

- **Rama A (FASTQ):** dos aislamientos reales del proyecto ERP014555 → fastp →
  BWA-MEM → SAMtools → BCFtools → SnpEff.
- **Rama B (genotipos publicados):** matriz `1011GWASMatrix` + fenotipos de 971
  cepas → control de calidad poblacional → PCA → GWAS con PLINK 2.

Fenotipo analizado: **resistencia a cafeína 50 mM** (`YPDCAFEIN50`).

---

## 1. Código del pipeline completo

Las tres etapas están en **un solo archivo**:

| Archivo | Contenido |
|---------|-----------|
| **`pipeline_completo.nf`** | **las tres etapas (día 1, 2 y 3) en un único archivo. Es el que se ejecuta** |
| `main.nf` + `workflows/fastq2gwas.nf` | la misma lógica, con `--stage day1`, `day2`, `day3` o `full` |
| `modules/local/` | los 15 procesos que invoca el pipeline |
| `scripts/` | lógica en Python y shell que usan esos procesos |

Se ejecuta con una sola orden: `nextflow run pipeline_completo.nf -profile local
-resume` (ver §3).

---

## 2. Estructura y módulos

```
pipeline_completo.nf   las tres etapas en un solo archivo
main.nf                entrada por etapas (--stage)
nextflow.config        parámetros y perfiles de ejecución
config/                manifiesto de muestras y mapeo de identificadores
modules/local/         preprocessing · alignment · variants · gwas
scripts/               lógica en Python y shell
environments/          Dockerfile y environment.yml
data/                  entradas     results/  salidas     docs/  DAG     logs/  reportes
```

| Etapa | Módulos |
|-------|---------|
| Día 1 — datos, QC y alineamiento | 1 `prepare_samples` · 2 `download_fastq` · 3 `prepare_reference` · 4 `read_qc` · 5 `alignment` · 6 `bam_processing` |
| Día 2 — variantes y anotación | 7 `joint_variant_calling` · 8 `filter_variants` · 9 `annotate_variants` |
| Día 3 — integración y GWAS | 10 `prepare_published_genotypes` · 11 `population_qc` · 12 `pca` · 13 `match_samples` · 14 `gwas` · 15 `report_results` |

---

## 3. Instrucciones de ejecución

**Requisitos:** Nextflow ≥ 24.10, fastp, BWA, SAMtools, BCFtools, SnpEff,
PLINK 2, Python 3 con pandas/NumPy/Matplotlib y Graphviz.

```bash
# entorno
conda env create -f environments/environment.yml && conda activate fastq-to-gwas
# alternativa: docker build -t fastq-to-gwas:1.0.0 environments/

# datos de entrada (genoma, GFF3, fenotipos y matriz de genotipos)
BASE=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64
curl -O $BASE/GCF_000146045.2_R64_genomic.fna.gz
curl -O $BASE/GCF_000146045.2_R64_genomic.gff.gz
curl -O http://1002genomes.u-strasbg.fr/files/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz
curl -O http://1002genomes.u-strasbg.fr/files/1011GWASMatrix.tar.gz

# lecturas: con el módulo 2 (--download_fastq true) o manualmente en data/raw/fastq

# ejecución completa: las tres etapas en una sola corrida
nextflow run pipeline_completo.nf -profile local -resume \
    -with-dag docs/dag_day3.dot -with-report logs/nextflow_report.html

# DAG a SVG
dot -Tsvg docs/dag_day3.dot -o docs/dag_day3.svg
```

El pipeline completo equivale a ejecutar las tres etapas por separado (esta vía
solo es necesaria para regenerar los tres DAG de `docs/`):

```bash
nextflow run main.nf -profile local --stage day1 -resume -with-dag docs/dag_day1.dot
nextflow run main.nf -profile local --stage day2 -resume -with-dag docs/dag_day2.dot
nextflow run main.nf -profile local --stage day3 -resume -with-dag docs/dag_day3.dot
```

Parámetros principales:

| Parámetro | Defecto | Descripción |
|-----------|---------|-------------|
| `--samples` | `config/samples.tsv` | manifiesto de muestras |
| `--phenotype` | `YPDCAFEIN50` | columna del fenotipo cuantitativo |
| `--n_pcs` | `10` | componentes principales como covariables |
| `--download_fastq` | `false` | descargar las lecturas dentro del pipeline |
| `--stage` | `full` | solo en `main.nf`: `day1`, `day2`, `day3` o `full` |

**Datos.** Lecturas: ENA `ERP014555` (espejo NCBI SRA `ERR1308579`,
`ERR1308587`). Genoma: `GCF_000146045.2` (R64). Fenotipos y genotipos
publicados: [1002genomes](http://1002genomes.u-strasbg.fr/files/). La base
SnpEff `R64-1-1.110` la descarga el módulo 3.

---

## 4. Diagramas DAG

Los tres diagramas acumulados los genera Nextflow con `-with-dag`:

**Día 1 — QC y alineamiento**

![DAG del día 1](docs/dag_day1.svg)

**Día 2 — llamado, filtrado y anotación de variantes**

![DAG del día 2](docs/dag_day2.svg)

**Día 3 — integración, PCA y GWAS**

![DAG del día 3](docs/dag_day3.svg)

---

## 5. Figuras generadas

| # | Figura | Archivo |
|---|--------|---------|
| 1 | Cascada de filtrado de variantes | `results/figures/fig1_variant_filtering.png` |
| 2 | Consecuencias funcionales (SnpEff) | `results/figures/fig2_consequence_distribution.png` |
| 3 | Estructura poblacional (PCA) | `results/figures/fig3_pca.png` |
| 4 | Manhattan plot del GWAS | `results/figures/fig4_manhattan.png` |
| 5 | Gráfico QQ | `results/figures/fig5_qq.png` |
| 6 | Genotipo frente a fenotipo | `results/figures/fig6_genotype_phenotype.png` |
| 7 | Cobertura por cromosoma (apoyo) | `results/figures/fig7_chromosome_coverage.png` |

![Filtrado de variantes](results/figures/fig1_variant_filtering.png)
![Consecuencias funcionales](results/figures/fig2_consequence_distribution.png)
![PCA](results/figures/fig3_pca.png)
![Manhattan](results/figures/fig4_manhattan.png)
![QQ](results/figures/fig5_qq.png)
![Genotipo frente a fenotipo](results/figures/fig6_genotype_phenotype.png)

---

## 6. Interpretación de los resultados

**Rama A (FASTQ).** Los dos aislamientos aportan 35,1 y 34,1 millones de
lecturas (97,7 % y 98,2 % retenidas tras fastp; Q30 ≈ 93 %). Alinean al 95,1 %
y 94,99 % con una cobertura media de 263× y 251× sobre los 16 cromosomas. El
llamado conjunto produce **110.141 variantes crudas** que, tras normalización,
selección de SNPs bialélicos, enmascarado de genotipos con DP < 5 o GQ < 20,
filtro QUAL ≥ 30 y missingness ≤ 10 %, quedan en **98.908 SNPs (89,8 %)**. La
anotación funcional identifica 20.227 variantes missense, 153 codones de parada
ganados y 240 de impacto alto.

**Rama B (GWAS).** La matriz publicada pasa de 82.869 a **82.721 variantes** y
de 1.011 a **1.008 cepas** tras el control de calidad poblacional (MAF ≥ 0,05,
MAC ≥ 5, missingness ≤ 10 %). El podado por desequilibrio de ligamiento deja
10.260 variantes para el PCA, cuyos dos primeros componentes explican el
**32,4 % y el 12,3 %** de la varianza. La intersección validada de genotipos,
fenotipos y covariables es de **968 cepas**.

El GWAS ajustado por 10 componentes principales evalúa 82.721 variantes con un
umbral de Bonferroni de **6,04 × 10⁻⁷**. Se obtienen **2.180 variantes
significativas** y un factor de inflación **λ = 3,76**. La señal más fuerte es
`rs60457` (XIII:640.415, β = −0,049, **p = 4,3 × 10⁻²²**), acompañada de
`rs60468` y `rs60473` en el mismo bloque de 640–642 kb: un solo locus, no tres
señales independientes. La región contiene **SGS1** (helicasa RecQ de reparación
del ADN, candidato plausible para una condición que compromete la viabilidad
celular) y **GCV2**; `rs33309` cae aguas arriba de **AAP1**, un candidato de
expresión. Ninguna variante líder cambia un aminoácido, de modo que se
interpretan como **marcadores en desequilibrio de ligamiento** con la variante
causal y se presentan como variantes priorizadas, no como asociaciones
confirmadas.

Con 3 componentes —lo que proponía el enunciado— λ sube a 28,5 y el ranking
cambia (`rs7195` pasa de p = 4,8 × 10⁻³⁹ a 2,2 × 10⁻¹³): parte de esa señal era
estructura poblacional mal controlada. Aun con 10 componentes, λ = 3,76 indica
parentesco residual, que el proyecto no pide corregir con matriz de parentesco.

---

## 7. Referencias

1. Peter, J. *et al.* (2018) Genome evolution across 1,011 *Saccharomyces
   cerevisiae* isolates. *Nature* 556, 339–344.
2. ENA, proyecto ERP014555: https://www.ebi.ac.uk/ena/browser/view/ERP014555
3. NCBI Datasets, GCF_000146045.2: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/
4. 1002 Yeast Genomes: http://1002genomes.u-strasbg.fr/files/
5. Cingolani, P. *et al.* (2012) SnpEff. *Fly* 6, 80–92.
6. Chang, C.C. *et al.* (2015) Second-generation PLINK. *GigaScience* 4, 7.
