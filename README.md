# PROYECTO FINAL DE BIOINFORMÁTICA

## From FASTQ to GWAS — *Saccharomyces cerevisiae* (1002 Yeast Genomes)

[![Nextflow](https://img.shields.io/badge/Nextflow-DSL2-23aa62?logo=nextflow)](https://www.nextflow.io/)
[![smoke tests](https://github.com/RobertoRamirez253/PROYECTO-FINAL-DE-BIOINFORMATICA/actions/workflows/ci.yml/badge.svg)](https://github.com/RobertoRamirez253/PROYECTO-FINAL-DE-BIOINFORMATICA/actions/workflows/ci.yml)
[![Licencia](https://img.shields.io/badge/licencia-MIT-blue.svg)](LICENSE)
![Organismo](https://img.shields.io/badge/organismo-Saccharomyces%20cerevisiae-orange)
![Datos](https://img.shields.io/badge/datos-1002%20Yeast%20Genomes-purple)

Pipeline bioinformático **automatizado, modular y reproducible** que parte de
lecturas crudas de secuenciación (FASTQ) y llega hasta un estudio de asociación
de genoma completo (GWAS) en *Saccharomyces cerevisiae*, procesando los **16
cromosomas nucleares** del genoma de referencia S288C/R64.

El trabajo implementa las dos ramas de análisis que propone el proyecto:

| Rama | Entrada | Objetivo | Salida |
|------|---------|----------|--------|
| **A — FASTQ** | Lecturas Illumina del proyecto ENA `ERP014555` | Demostrar el ciclo completo FASTQ → VCF anotado | BAM, VCF filtrado, VCF anotado por SnpEff |
| **B — Genotipos publicados** | Matriz PLINK `1011GWASMatrix` + fenotipos de 971 cepas | GWAS poblacional con potencia estadística real | PCA, GWAS, Manhattan, QQ, genes candidatos |

Ambas ramas están implementadas de forma independiente y **convergen** en un
módulo de integración genotipo–fenotipo que valida la correspondencia de
identificadores y **detiene el pipeline** si la integración es ambigua. En la
ejecución que se documenta aquí es la rama B la que alimenta esa integración,
porque los identificadores de la rama A no pudieron resolverse de forma
inequívoca (§3). El resultado es un sistema capaz de reproducir el análisis
completo con un solo comando.

---

## 1. Descripción del proyecto

El proyecto 1002 Yeast Genomes (Peter *et al.*, 2018) describió la diversidad
genómica y fenotípica de 1.011 aislamientos de *S. cerevisiae*. Este repositorio
reproduce, con un pipeline propio, el recorrido que va desde las lecturas
crudas de secuenciación hasta la identificación de variantes, su anotación
funcional y su asociación con un fenotipo cuantitativo (resistencia a
**cafeína 50 mM**, condición `YPDCAFEIN50` de la matriz de fenotipos).

El pipeline está escrito en **Nextflow (DSL2)**, se compone de **15 módulos**
independientes, genera **3 DAG acumulados** (día 1, día 2, día 3) y produce las
**6 visualizaciones obligatorias** del proyecto, además de dos figuras de apoyo.

---

## 2. Arquitectura del pipeline

```
                        RAMA A — desde lecturas                       RAMA B — genotipos publicados
                        ──────────────────────                        ─────────────────────────────
  config/samples.tsv ─► 1 prepare_samples                                  10 prepare_published_genotypes
        │                     │                                                     │
        ▼                     ▼                                                     ▼
   2 download_fastq     3 prepare_reference (S288C, I..XVI, SnpEff)         11 population_qc
        │                     │                                                     │
        ▼                     ▼                                                     ▼
   4 read_qc (fastp) ─► 5 alignment (BWA-MEM) ─► 6 bam_processing            12 pca (LD pruning + PCA)
                                                   │                                  │
                                                   ▼                                  │
                                        7 joint_variant_calling (BCFtools)            │
                                                   │                                  │
                                                   ▼                                  │
                                        8 filter_variants (QUAL/DP/GQ/missingness)     │
                                                   │                                  │
                                                   ▼                                  ▼
                                        9 annotate_variants (SnpEff)     13 match_samples (validación)
                                                                                      │
                                                                                      ▼
                                                                              14 gwas (PLINK 2 --glm)
                                                                                      │
                                                                                      ▼
                                                                              15 report_results
```

**Flujo de datos y responsables de cada archivo**

| Módulo | Entrada | Salida principal |
|--------|---------|------------------|
| 1 `prepare_samples` | `config/samples.tsv`, `config/sample_id_mapping.tsv` | `samples.validated.tsv`, `validation_report.txt` |
| 2 `download_fastq` | URL ENA | `ERR*.fastq.gz` |
| 3 `prepare_reference` | FASTA + GFF3 de NCBI | `reference.fasta` (+índices), `annotation.gff3`, `chromosome_sizes.tsv`, base SnpEff |
| 4 `read_qc` | FASTQ | `*.fastp.html`, `*.fastp.json`, FASTQ limpios |
| 5 `alignment` | FASTQ limpios, referencia | `*.markdup.bam` (+ `.bai`) |
| 6 `bam_processing` | BAM | `*.flagstat.txt`, `*.coverage.tsv`, `*.stats.txt` |
| 7 `joint_variant_calling` | todos los BAM | `variants.raw.vcf.gz` |
| 8 `filter_variants` | VCF crudo | `variants.filtered.vcf.gz`, `filtering_statistics.tsv` |
| 9 `annotate_variants` | VCF filtrado | `*.annotated.vcf.gz`, `variant_annotations.tsv`, `consequence_summary.tsv` |
| 10 `prepare_published_genotypes` | `1011GWASMatrix.tar.gz` | `published.{bed,bim,fam}`, `published_sites.vcf` |
| 11 `population_qc` | PLINK fileset | `qc.{bed,bim,fam}`, `qc_freq.afreq` |
| 12 `pca` | PLINK fileset | `pca.eigenvec`, `pca.eigenval` |
| 13 `match_samples` | genotipos + PCA + fenotipos + mapeo | `matched_samples.tsv`, `phenotypes.plink.tsv`, `covariates.plink.tsv`, `sample_matching_report.tsv` |
| 14 `gwas` | PLINK + fenotipo + covariables | `gwas.glm.linear`, `gwas_summary.txt` |
| 15 `report_results` | todas las tablas | 8 figuras, `table_top_variants.tsv`, `gwas_report.txt` |

Los DAG acumulados generados por Nextflow (`-with-dag`) están en
[`docs/`](docs/): `dag_day1`, `dag_day2` y `dag_day3`, en formato `.dot` y
`.svg`. El DAG final (día 3) es:

![DAG acumulado del día 3](docs/dag_day3.svg)

| Día | Módulos nuevos | Módulos acumulados | Concepto de ingeniería incorporado |
|-----|----------------|--------------------|-------------------------------------|
| 1 | 6 | 6 | entradas, salidas, dependencias y paralelización por muestra |
| 2 | 3 | 9 | procesos con múltiples entradas (todos los BAM) y ramas independientes |
| 3 | 6 | 15 | integración de ramas, validación automática y reporte |

---

## 3. Datos y recursos utilizados

| Recurso | Contenido | Origen |
|---------|-----------|--------|
| `ERP014555` / `PRJEB13017` | Lecturas Illumina paired-end de 950 corridas | [ENA](https://www.ebi.ac.uk/ena/browser/view/ERP014555) |
| `GCF_000146045.2` (R64) | Genoma de referencia S288C (16 cromosomas + mitocondria) | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/) |
| GFF3 del ensamblaje | 26.904 características genómicas | NCBI (mismo ensamblaje) |
| `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz` | 35 condiciones × 971 cepas | [1002genomes](http://1002genomes.u-strasbg.fr/files/) |
| `1011GWASMatrix.tar.gz` | 82.869 variantes bialélicas × 1.011 cepas (PLINK) | 1002genomes |
| `1011Matrix.gvcf.gz` | gVCF poblacional (5,4 GB) usado para recuperar los alelos REF/ALT de las variantes del GWAS | 1002genomes |
| SnpEff `R64-1-1.110` | Base de anotación funcional del ensamblaje R64 | [SnpEff](https://snpeff.blob.core.windows.net/) |

**Selección de muestras para la rama A.** Se eligieron aislamientos diploides
con secuenciación paired-end y tamaño de archivo manejable. La tabla
`config/sample_id_mapping.tsv` documenta la correspondencia entre el
identificador canónico, el *alias* de ENA, la corrida y el identificador
fenotípico. Los alias de ENA (`sample_BCM_4932_OS_1275`) **no** coinciden con
los códigos de tres letras de la matriz de fenotipos (`AAA`, `AAB`, …) y esa
correspondencia no está publicada. El script
[`scripts/verify_sample_identity.py`](scripts/verify_sample_identity.py) la
aborda empíricamente comparando las dosis alélicas de las lecturas con las de
las 1.008 cepas publicadas; el resultado fue **no concluyente** (mejor
correlación |r| = 0,53 y 0,35 frente a 0,45 y 0,29 del segundo candidato), muy
probablemente porque la matriz publicada codifica los alelos como `1`/`2` sin
declarar cuál es el alelo de referencia y la orientación cambia variante a
variante. Por eso la rama A se documenta como **demostración técnica del ciclo
FASTQ → VCF anotado** y el GWAS poblacional se realiza íntegramente con la
rama B, cuyos identificadores sí están verificados. Los reportes de identidad
quedan en `results/integration/identity_report_OS_1275.txt` y
`results/integration/identity_report_OS_611.txt`, con el ranking completo de
candidatos en `results/integration/identity_ranking_OS_*.tsv`.

---

## 4. Instalación

### 4.1 Con conda (recomendado en un servidor Linux)

```bash
git clone https://github.com/RobertoRamirez253/PROYECTO-FINAL-DE-BIOINFORMATICA.git
cd PROYECTO-FINAL-DE-BIOINFORMATICA
conda env create -f environments/environment.yml
conda activate fastq-to-gwas
```

### 4.2 Con Docker

```bash
docker build -t fastq-to-gwas:1.0.0 environments/
nextflow run main.nf -profile docker -resume
```

### 4.3 Comprobación del entorno

```bash
make setup
# nextflow   /usr/local/bin/nextflow
# bwa        /usr/bin/bwa
# samtools   /usr/bin/samtools
# bcftools   /usr/bin/bcftools
# fastp      /usr/bin/fastp
# snpEff     ...
# plink2     ...
# python libs OK
```

Herramientas utilizadas: Nextflow 24.10+, BWA 0.7.17, SAMtools 1.19,
BCFtools 1.19, fastp 0.23, SnpEff 5.2, PLINK 2.0, Python 3.11 con pandas,
NumPy y Matplotlib, Graphviz.

---

## 5. Ejecución

### 5.1 Preparar los datos

```bash
make data          # genoma, GFF3, fenotipos y matriz de genotipos publicada
make fastq         # descarga las lecturas de ENA (config/samples.tsv)
```

`make fastq` descarga cada archivo por rangos paralelos y **valida el gzip**
antes de aceptarlo (`scripts/download_fastq_ena.sh`), porque una conexión
interrumpida corrompe el archivo de forma silenciosa.

Si el ancho de banda hacia ENA es limitado, las mismas corridas pueden
obtenerse del espejo de NCBI SRA, que es mucho más rápido:

```bash
# archivo .sra de cada corrida (bucket Open Data de NCBI)
curl -O https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR1308579/ERR1308579
# conversión a FASTQ pareado comprimido
fasterq-dump --split-files --skip-technical --threads 8 ERR1308579.sra
gzip -1 ERR1308579_1.fastq ERR1308579_2.fastq
```

### 5.2 Ejecutar el pipeline por días

```bash
nextflow run main.nf -profile local --stage day1 -resume \
    -with-dag docs/dag_day1.dot -with-report results/reports/report_day1.html

nextflow run main.nf -profile local --stage day2 -resume \
    -with-dag docs/dag_day2.dot

nextflow run main.nf -profile local --stage day3 -resume \
    -with-dag docs/dag_day3.dot
```

o todo de una vez:

```bash
nextflow run main.nf -profile local -resume
bash scripts/run_pipeline.sh day3      # ejecuta los tres días y renderiza los DAG a SVG
```

### 5.3 Parámetros principales

| Parámetro | Valor por defecto | Descripción |
|-----------|-------------------|-------------|
| `--stage` | `full` | `day1`, `day2`, `day3` o `full` |
| `--samples` | `config/samples.tsv` | Manifiesto de muestras |
| `--phenotype` | `YPDCAFEIN50` | Columna del fenotipo cuantitativo |
| `--n_pcs` | `10` | Componentes principales como covariables (el módulo PCA calcula siempre `max(n_pcs, 10)`) |
| `--min_maf` / `--min_mac` | 0.05 / 5 | Filtros poblacionales |
| `--min_qual` / `--min_dp` / `--min_gq` | 30 / 5 / 20 | Filtros técnicos de variantes |
| `--max_variant_missing` | 0.10 | Missingness máxima por variante |
| `--download_fastq` | `false` | Descargar las lecturas dentro del pipeline |
| `--published_gvcf` | `1011Matrix.gvcf.gz` | gVCF para anotar los sitios del GWAS |

### 5.4 Escalar a 10 (o 20) muestras

El pipeline no tiene ningún límite interno en el número de muestras: para añadir
aislamientos basta agregar filas a `config/samples.tsv` (y a
`config/sample_id_mapping.tsv`) con el `run_accession` de ENA, los nombres de
archivo y las dos URLs. `READ_QC` y `ALIGNMENT` se ejecutan en paralelo por
muestra y `JOINT_VARIANT_CALLING` espera a que estén todos los BAM. El costo
principal es el almacenamiento: cada muestra ocupa ~3,2 GB de FASTQ, ~2,4 GB de
BAM y ~1,6 GB de FASTQ limpio.

### 5.5 Reanudación y trazabilidad

Nextflow guarda el *hash* de cada tarea: `-resume` sólo ejecuta lo que cambió.
Cada ejecución deja `results/reports/trace_<stage>.tsv` (tiempos, CPU, memoria,
comando) y `results/reports/nextflow_report_<stage>.html`. Los registros de cada
proceso (`fastp.log`, `bwa.log`, `snpeff_build.log`, `filtering.log`, …) se
conservan en el directorio de trabajo (`work/`).

---

## 6. Estructura del repositorio

```
PROYECTO-FINAL-DE-BIOINFORMATICA/
├── main.nf                     # punto de entrada
├── nextflow.config             # parámetros, perfiles, ejecución
├── Makefile                    # atajos (data, fastq, run, dag, test)
├── config/
│   ├── samples.tsv             # manifiesto de muestras (rutas + URLs ENA)
│   ├── sample_id_mapping.tsv   # correspondencia de identificadores
│   └── analysis_params.tsv     # parámetros científicos y su justificación
├── workflows/fastq2gwas.nf     # orquestación de las dos ramas
├── modules/local/
│   ├── preprocessing/          # módulos 1-4
│   ├── alignment/              # módulos 5-6
│   ├── variants/               # módulos 7-9
│   └── gwas/                   # módulos 10-15
├── scripts/                    # lógica en Python y shell
├── environments/               # Dockerfile y environment.yml
├── data/                       # entradas (no se versionan los archivos grandes)
├── results/                    # salidas: qc, variants, annotation, population, integration, gwas, figures
├── docs/                       # DAG de los tres días (.dot y .svg)
├── tests/                      # pruebas de humo de los scripts
└── README.md
```

Los archivos FASTQ, BAM y VCF grandes están excluidos mediante `.gitignore`;
el repositorio sólo contiene los resultados tabulares y las figuras.

---

## 7. Métodos

### 7.1 Control de calidad (`fastp`)

`fastp` hace detección automática de adaptadores, recorte por calidad
(`--qualified_quality_phred 20`), longitud mínima de 50 bp, recorte de colas
(`--cut_tail`) y conservación estricta de pares. Genera reporte HTML y JSON con
las métricas antes y después del filtrado.

### 7.2 Alineamiento (`BWA-MEM` + `SAMtools`)

Se alinea contra los 16 cromosomas nucleares con un *read group* explícito
`ID:<corrida>  SM:<cepa>  PL:ILLUMINA`; el campo `SM` es el identificador
canónico y es el nombre de muestra que BCFtools usará después. Los BAM se
ordenan, se marcan duplicados con `samtools fixmate`/`markdup` y se indexan. Se
calculan `flagstat`, `stats`, `idxstats` y cobertura por cromosoma.

### 7.3 Llamado de variantes (`BCFtools`)

Un único llamado conjunto (`bcftools mpileup -q 20 -Q 20 -d 1000 -a AD,DP,SP`
seguido de `bcftools call -mv --ploidy 2`) sobre todos los BAM, cubriendo los 16
cromosomas. La ploidía diploide se declara explícitamente porque los
aislamientos seleccionados son diploides.

### 7.4 Filtrado de variantes

Orden de operaciones (importante): primero se normalizan y se seleccionan SNPs
bialélicos; después los genotipos con `DP < 5` o `GQ < 20` se convierten en
**faltantes** (`bcftools +setGT`); sólo entonces se aplican los filtros de
`QUAL ≥ 30` y de missingness (`F_MISSING ≤ 0,10`). Nunca se convierte un
genotipo de baja calidad en homocigoto de referencia, porque eso fabricaría
evidencia de acuerdo con la referencia. Cada etapa se cuenta en
`filtering_statistics.tsv`.

### 7.5 Anotación funcional (`SnpEff`)

Se anota con la base `R64-1-1.110`, compatible con el ensamblaje y con la
nomenclatura cromosómica (I…XVI). El campo `ANN` se convierte en una tabla
(`variant_annotations.tsv`) con gen, consecuencia, impacto, HGVS y tipo de
característica. Las variantes sinónimas e intergénicas **no** se eliminan.

### 7.6 Control de calidad poblacional (`PLINK 2`)

Sobre la matriz publicada: `--maf 0.05 --mac 5 --geno 0.10 --mind 0.10
--max-alleles 2 --snps-only`. No se aplican filtros de Hardy-Weinberg porque los
aislamientos no forman una población panmíctica. Las variantes se codifican como
`1`/`2` en la matriz original, de modo que se usa `--snps-only` sin `just-acgt`
(que eliminaría todo).

### 7.7 Estructura poblacional (`PCA`)

`--indep-pairwise 50 5 0.2` para podar por desequilibrio de ligamiento y
`--pca 10`. Los componentes se usan como covariables del GWAS. La comparación
3 vs 10 componentes se discute en resultados: con 3 PCs el factor de inflación
genómica es λ = 28,5, con 10 PCs baja a λ = 3,8.

### 7.8 Integración genotipo–fenotipo (`match_samples.py`)

La unión se hace **por identificador**, nunca por posición de fila. El módulo
valida unicidad, detecta correspondencias ambiguas, calcula la intersección

  S_GWAS = S_genotipos ∩ S_fenotipos ∩ S_covariables

y escribe `matched_samples.tsv`, `excluded_samples.tsv` (con el motivo de
exclusión) y `sample_matching_report.tsv`. Si la intersección es vacía o hay
identificadores duplicados, **el proceso falla y Nextflow detiene el pipeline**.

### 7.9 GWAS (regresión lineal ajustada por PCA)

  Yᵢ = β₀ + β₁Gᵢ + Σₖ γₖPCᵢₖ + εᵢ

implementado con `plink2 --glm hide-covar cols=+a1freq`. La corrección por
comparaciones múltiples es de Bonferroni: α = 0,05 / M, con M = número de
variantes evaluadas.

### 7.10 Visualización e interpretación

`visualize_results.py` produce las seis figuras obligatorias y dos de apoyo, y
cruza las diez variantes con menor valor p con la anotación funcional por
identificador `CHROM:POS:REF:ALT`.

---

## 8. Resultados

> **Nota sobre la adquisición de lecturas.** El servidor de ENA
> (`https://ftp.sra.ebi.ac.uk`) entrega ~60–200 KB/s por conexión y, en el
> transcurso de este trabajo, comenzó a rechazar conexiones y a producir
> descargas truncadas. Las lecturas se obtuvieron finalmente del **espejo de
> NCBI SRA** (`https://sra-pub-run-odp.s3.amazonaws.com/sra/<run>/<run>`,
> ~20–28 MB/s) y se convirtieron a FASTQ pareado con `fasterq-dump
> --split-files`. Los cuatro archivos se validaron con `gzip -t` antes de
> procesarlos. El script [`scripts/download_fastq_ena.sh`](scripts/download_fastq_ena.sh)
> documenta la vía ENA con verificación de integridad para quien prefiera esa
> fuente.

### 8.1 Rama A — de FASTQ a VCF anotado

**Lecturas y control de calidad.** Se procesaron dos aislamientos diploides
del proyecto ERP014555 (corridas `ERR1308579` y `ERR1308587`, ~17 millones de
pares cada uno, 2 × 101 bp).

| Muestra | Corrida | Lecturas antes | Lecturas después (fastp) | Retenido | %Q30 antes → después | Cobertura media |
|---------|---------|---------------:|-------------------------:|---------:|---------------------:|----------------:|
| OS_1275 | ERR1308579 | 35.052.252 | 34.243.388 | 97,7 % | 92,5 % → 93,0 % | 263,3× (239–383×) |
| OS_611 | ERR1308587 | 34.091.224 | 33.490.850 | 98,2 % | 93,6 % → 93,9 % | 251,0× (208–399×) |

Los reportes completos están en `results/qc/*.fastp.html` y `*.fastp.json`.
fastp no descartó pares por desbalance: las pérdidas corresponden a lecturas de
baja calidad (315.776 y 181.736) y a lecturas demasiado cortas tras el recorte
(493.088 y 418.638).

**Alineamiento.** El 95,15 % (OS_1275) y el 94,99 % (OS_611) de las lecturas
alinean contra los 16 cromosomas; los duplicados marcados son 568.011 y 601.168
(~1,7 %), coherentes con una librería de alta cobertura. La cobertura es
uniforme a lo largo del genoma (figura 7) y el campo `SM` del *read group*
coincide con el identificador canónico en ambos BAM (verificado con
`samtools view -H`). El pico de profundidad del cromosoma XII (383×) es
esperable: alberga el *locus* de ADNr, cuyas repeticiones atraen lecturas de
copias parálogas y concentran la cobertura en una región pequeña.

**Llamado y filtrado de variantes.** El llamado conjunto sobre los dos BAM
produjo **110.141 variantes crudas** en los 16 cromosomas. La cascada de
filtrado (figura 1) es:

| Etapa | Variantes | Retenido | Descripción |
|-------|----------:|---------:|-------------|
| crudas | 110.141 | 100,0 % | `bcftools call -mv --ploidy 2` |
| normalizadas | 111.462 | 101,2 % | `bcftools norm -m -any` (separación de multialélicos) |
| SNPs bialélicos | 105.579 | 95,9 % | se descartan INDELs y multialélicos |
| DP/GQ enmascarados | 105.579 | 95,9 % | DP < 5 o GQ < 20 → genotipo faltante |
| QUAL ≥ 30 | 103.858 | 94,3 % | filtro de calidad del sitio |
| **final** | **98.901** | **89,8 %** | missingness ≤ 10 % |

El conjunto final cubre los 16 cromosomas (I: 2.894; II: 6.783; III: 2.802;
IV: 11.914; IX: 4.076; V: 4.465; VI: 2.762; VII: 8.951; VIII: 4.782;
X: 5.984; XI: 5.703; XII: 8.641; XIII: 6.755; XIV: 6.400; XV: 8.854;
XVI: 7.135).

**Anotación funcional.** SnpEff anotó las 98.901 variantes (685.026 filas de
anotación). Por impacto: **240 HIGH** (0,04 %), **20.226 MODERATE** (2,95 %),
**40.800 LOW** (5,96 %) y 623.760 MODIFIER (91,06 %). Las consecuencias más
frecuentes son `upstream_gene_variant` (298.097), `downstream_gene_variant`
(286.825), `synonymous_variant` (40.700), `intergenic_region` (37.509),
`missense_variant` (20.226) y `stop_gained` (153). La distribución se muestra
en la figura 2; el detalle por variante está en
`results/annotation/fastq_variants.variant_annotations.tsv`.

![Filtrado](results/figures/fig1_variant_filtering.png)
![Consecuencias](results/figures/fig2_consequence_distribution.png)

### 8.2 Rama B — estructura poblacional y GWAS

**Control de calidad poblacional.** La matriz publicada contiene 82.869
variantes bialélicas en 1.011 cepas. Tras aplicar MAF ≥ 0,05, MAC ≥ 5,
missingness ≤ 10 % por muestra y por variante y restringir a SNPs, quedan
**82.721 variantes en 1.008 cepas** (se descartan tres cepas con missingness
elevada).

**Estructura genética.** El podado por desequilibrio de ligamiento
(`--indep-pairwise 50 5 0.2`) retiene 10.260 variantes. Los dos primeros
componentes principales explican **32,4 % y 12,3 %** de la varianza y separan
con claridad los grupos de aislamientos (figura 3).

**Integración genotipo–fenotipo.** De las 1.008 cepas genotipadas y las 971
cepas con fenotipo `YPDCAFEIN50`, la intersección validada por identificador es
de **968 cepas**; las 40 cepas sin fenotipo y las 3 sin genotipo se registran
con su motivo en `excluded_samples.tsv`. El módulo falla deliberadamente si hay
identificadores duplicados o correspondencias ambiguas.

**GWAS.** La regresión lineal sobre la dosis alélica ajustada por 10
componentes principales evalúa **82.721 variantes**. El umbral de Bonferroni es
**p = 0,05 / 82.721 = 6,04 × 10⁻⁷** (−log₁₀ = 6,22). El factor de inflación
genómica es **λ = 3,76** y **2.180 variantes** superan el umbral.

| Rango | Variante | Cromosoma:posición | β | p | Gen(es) / consecuencia |
|------:|----------|--------------------|----|----|------------------------|
| 1 | rs60457 | XIII:640.415 | −0,049 | 4,3 × 10⁻²² | GCV2 (sinónima); región SGS1 |
| 2 | rs60468 | XIII:641.329 | −0,052 | 5,8 × 10⁻¹⁹ | SGS1 (sinónima) |
| 3 | rs33309 | VIII:203.533 | −0,054 | 1,1 × 10⁻¹⁸ | AAP1 (upstream) |
| 4 | rs31077 | VII:967.272 | −0,045 | 4,1 × 10⁻¹⁸ | KEL2 (sinónima) |
| 5 | rs28660 | VII:652.601 | −0,048 | 7,1 × 10⁻¹⁸ | PDC6 (sinónima) |
| 6 | rs60473 | XIII:642.355 | −0,057 | 7,6 × 10⁻¹⁸ | SGS1 (sinónima) |
| 7 | rs47728 | XI:580.836 | −0,042 | 4,1 × 10⁻¹⁶ | región DRE2/SIS2 |
| 8 | rs12819 | IV:641.111 | −0,051 | 8,9 × 10⁻¹⁶ | MSH6 (sinónima) |
| 9 | rs3556 | II:369.025 | +0,050 | 1,3 × 10⁻¹⁵ | ECM2 (sinónima) |
| 10 | rs68778 | XV:79.937 | −0,051 | 1,5 × 10⁻¹⁵ | región YGK3 |

Las variantes 1, 2 y 6 forman un **único locus** en el brazo derecho del
cromosoma XIII (640–642 kb), lo que sugiere un solo haplotipo asociado y no tres
señales independientes.

**Efecto del número de componentes principales.** El ajuste con sólo tres
componentes, como propone la versión inicial del proyecto, deja una inflación
muy alta; aumentar el número de componentes reduce el sesgo de forma marcada:

| Covariables | λ (factor de inflación) | Variantes bajo Bonferroni | p mínimo |
|-------------|------------------------|---------------------------|----------|
| 3 PCs | 28,52 | 28.491 | 4,8 × 10⁻³⁹ |
| 10 PCs | 3,76 | 2.180 | 4,3 × 10⁻²² |

Con 3 PCs la estructura poblacional se confunde con la asociación (34 % de las
variantes "significativas"), un ejemplo claro de por qué el ajuste por PCA debe
evaluarse y no asumirse. Aun con 10 PCs, λ = 3,76 indica que queda parentesco
residual: el proyecto no exige matriz de parentesco ni modelos lineales mixtos,
y esa es la principal limitación estadística de este análisis.

La comparación se reproduce con:

```bash
nextflow run main.nf -profile local --stage day3 --n_pcs 3 \
    --outdir results_3pcs -resume
```

El cambio de covariables **reordena las señales**, que es justamente el punto:
con 3 PCs la variante líder es `rs7195` (III:66.729, p = 4,8 × 10⁻³⁹), mientras
que con 10 PCs esa misma variante baja a p = 2,2 × 10⁻¹³ y la señal más fuerte
pasa a ser `rs60457` (XIII:640.415, p = 4,3 × 10⁻²²). Parte de la señal del
cromosoma III era, por tanto, estructura poblacional mal controlada; el locus
del cromosoma XIII se mantiene y es el candidato más robusto. El reporte del
análisis con 3 PCs se conserva en `results/gwas/gwas_3pcs_report.txt`.

### 8.3 Figuras generadas

| Figura | Archivo | Contenido |
|--------|---------|-----------|
| 1 | `results/figures/fig1_variant_filtering.png` | Variantes antes y después de cada filtro |
| 2 | `results/figures/fig2_consequence_distribution.png` | Distribución de consecuencias funcionales |
| 3 | `results/figures/fig3_pca.png` | PCA de la población |
| 4 | `results/figures/fig4_manhattan.png` | Manhattan plot de los 16 cromosomas |
| 5 | `results/figures/fig5_qq.png` | QQ plot con λ |
| 6 | `results/figures/fig6_genotype_phenotype.png` | Fenotipo por genotipo de la variante líder |
| 7 | `results/figures/fig7_chromosome_coverage.png` | Cobertura por cromosoma (rama A) |
| 8 | `results/figures/fig8_maf_distribution.png` | Espectro de frecuencias alélicas |

![PCA](results/figures/fig3_pca.png)
![Manhattan](results/figures/fig4_manhattan.png)
![QQ](results/figures/fig5_qq.png)
![Genotipo-fenotipo](results/figures/fig6_genotype_phenotype.png)

### 8.4 Interpretación biológica

La cafeína inhibe la vía TORC1 y las fosfodiesterasas del cAMP en levadura, y
también interfere con los puntos de control del daño al ADN. Los genes próximos
a las señales principales permiten una lectura coherente con esos mecanismos,
aunque con la cautela que impone λ = 3,76:

- **SGS1** (XIII, helicasa RecQ de la familia BLM/WRN) participa en la reparación
  por recombinación homóloga y en la respuesta al daño genotóxico; es un gen
  candidato plausible para una condición que afecta la viabilidad celular bajo
  estrés. Dos de las tres señales del locus del cromosoma XIII caen dentro de
  SGS1 o en su región reguladora.
- **GCV2** (XIII, subunidad P del sistema de escisión de la glicina) está en el
  mismo bloque de desequilibrio de ligamiento; su asociación probablemente
  refleja el haplotipo y no un efecto independiente.
- **AAP1** (VIII, permeasa de aminoácidos) aparece como variante *upstream*: es
  un candidato de expresión, no de cambio de proteína.

Ninguna de las variantes líderes es un cambio de aminoácido: son variantes
sinónimas o reguladoras, lo que es consistente con que actúan como **marcadores
en desequilibrio de ligamiento** con la variante causal, no como el cambio
funcional en sí. Por eso se presentan como **variantes priorizadas**, no como
asociaciones causales confirmadas.

### 8.5 Documentación adicional

| Documento | Contenido |
|-----------|-----------|
| [`docs/INFORME_DIA3.md`](docs/INFORME_DIA3.md) | Informe del día 3: integración validada, PCA, GWAS, sensibilidad, anotación e interpretación, con el checklist de validación del proyecto |
| [`CHANGELOG.md`](CHANGELOG.md) | Historial de los tres días de trabajo y de la revisión final |
| `results/reports/nextflow_report_day3.html` | Reporte de ejecución de Nextflow (tiempos, CPU, memoria por tarea) |
| `results/reports/trace_day3.tsv` | Traza máquina-legible de la misma ejecución |
| `results/integration/sample_matching_report.tsv` | Validación de la integración genotipo–fenotipo |

---

## 9. Limitaciones

- La rama A procesa pocas cepas: es una demostración técnica del ciclo
  FASTQ→VCF, no un GWAS con potencia estadística.
- No se incluye matriz de parentesco ni modelos lineales mixtos: el ajuste por
  componentes principales no elimina por completo la estructura familiar, como
  muestra el factor de inflación residual.
- La correspondencia ENA ↔ código de tres letras no está publicada; el intento
  de resolverla por concordancia de genotipos no fue concluyente y se documenta
  como tal en la tabla de mapeo y en los reportes de identidad.
- El entorno de ejecución de referencia usado para este repositorio fue WSL2
  (Kali) con las herramientas instaladas localmente; el perfil Docker no se
  validó en este equipo porque el demonio no estaba activo.

---

## 10. Referencias

1. Peter, J. *et al.* (2018) Genome evolution across 1,011 *Saccharomyces
   cerevisiae* isolates. *Nature* 556, 339–344.
   https://doi.org/10.1038/s41586-018-0030-5
2. ENA. Proyecto *The 1002 Saccharomyces cerevisiae Genomes Project* (ERP014555).
   https://www.ebi.ac.uk/ena/browser/view/ERP014555
3. NCBI Datasets. *Saccharomyces cerevisiae* S288C (GCF_000146045.2).
   https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/
4. 1002 Yeast Genomes. Repositorio de datos.
   http://1002genomes.u-strasbg.fr/files/
5. Cingolani, P. *et al.* (2012) A program for annotating and predicting the
   effects of single nucleotide polymorphisms, SnpEff. *Fly* 6, 80–92.
6. Chang, C.C. *et al.* (2015) Second-generation PLINK. *GigaScience* 4, 7.
7. Di Tommaso, P. *et al.* (2017) Nextflow enables reproducible computational
   workflows. *Nature Biotechnology* 35, 316–319.
