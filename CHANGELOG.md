# Historial de cambios

Todas las fechas corresponden al avance del proyecto en tres días de trabajo,
más una revisión final de cierre.

## Día 3 — 2026-12-06 · integración, GWAS y cierre

### Añadido

- `docs/INFORME_DIA3.md`: informe técnico del día 3 (integración validada, PCA,
  GWAS, sensibilidad al número de componentes, anotación de las variantes
  principales, interpretación y limitaciones) con el checklist de validación
  del proyecto.
- `.github/workflows/ci.yml`: integración continua que ejecuta las pruebas de
  humo en cada push y en cada *pull request*.
- Prueba 4 en `tests/run_tests.sh`: pedir más componentes principales de los
  disponibles debe abortar con un mensaje claro.

### Corregido

- `README.md`: las rutas de los reportes de identidad apuntaban a
  `results/integration/identity_OS_*/identity_report.txt`, pero los archivos se
  publican como `results/integration/identity_report_OS_*.txt`.
- `scripts/match_samples.py`: si el archivo de componentes principales tenía
  menos columnas que `--n_pcs`, el error aparecía más tarde y de forma confusa
  (columnas faltantes en `covariates.plink.tsv`). Ahora falla al leer el
  eigenvec con un mensaje explícito.
- `modules/local/gwas/pca.nf`: el número de componentes estaba fijado a 10, de
  modo que `--n_pcs 20` rompía el pipeline. Ahora se calculan
  `max(n_pcs, 10)` componentes.
- `modules/local/gwas/report_results.nf`: `figure_summary.json` se generaba pero
  no se publicaba en `results/figures/`.

### Cambiado

- `tests/run_tests.sh` es autocontenido: construye una referencia sintética de
  5 kb en lugar de depender de `data/reference/reference.fasta`, por lo que
  puede ejecutarse en CI sin descargar datos.

### Verificado

- Re-ejecución del día 3 con `-resume`: PCA, integración, GWAS y reporte se
  reproducen con los mismos resultados (λ = 3,76; 2.180 variantes bajo
  Bonferroni; `rs60457` p = 4,3 × 10⁻²²).

## Día 2 — 2026-12-05 · variantes y anotación

### Añadido

- Llamado conjunto con BCFtools sobre los dos BAM, filtrado por DP/GQ/QUAL y
  missingness, y anotación funcional con SnpEff (`R64-1-1.110`).
- `results/variants/filtering_statistics.tsv`: 110.141 variantes crudas →
  98.901 SNPs finales en los 16 cromosomas.
- `results/annotation/`: tabla de anotaciones, distribución de consecuencias y
  reporte HTML de SnpEff.

### Corregido

- El llamado no emitía `GQ`; se añadió `bcftools call -a GQ` y el filtro de
  profundidad/calidad pudo aplicarse como pide el proyecto.

## Día 1 — 2026-12-04/05 · datos, QC y alineamiento

### Añadido

- Estructura del proyecto Nextflow (15 módulos, perfiles `local`/`docker`,
  `Dockerfile` y `environment.yml`).
- `config/samples.tsv` y `config/sample_id_mapping.tsv` con dos aislamientos
  reales de ERP014555 (`ERR1308579`, `ERR1308587`).
- Preparación de la referencia S288C/R64 con los 16 cromosomas renombrados
  I…XVI y base SnpEff compatible.
- fastp, BWA-MEM con *read group* (`SM` = identificador canónico), marcado de
  duplicados, `flagstat`, `stats` y cobertura por cromosoma.
- Cascada de filtrado sobre genotipos (no sobre sitios): los genotipos con
  DP < 5 o GQ < 20 pasan a faltantes **antes** del filtro de missingness.

### Corregido

- La matriz publicada incluía el contig mitocondrial: el módulo
  `prepare_published_genotypes` emitía el fileset sin filtrar. Ahora restringe
  a los cromosomas 1–16 antes de publicarlo.
- `--covar-name` se generaba con tabuladores en vez de comas, por lo que PLINK
  ignoraba las componentes principales.

## Versión inicial — 2026-12-04

- Primer esqueleto del pipeline y de los scripts de análisis.
