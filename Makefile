# Convenience targets for the fastq-to-gwas pipeline.
#   make setup      install the Python/Nextflow toolchain check
#   make data       download reference, phenotypes and published genotypes
#   make fastq      download the two initial FASTQ samples from ENA
#   make run        execute the whole pipeline
#   make dag        regenerate the three cumulative DAGs
#   make clean      remove work/ and .nextflow/

SHELL := /bin/bash
NXF   ?= nextflow
PROFILE ?= local

.PHONY: help setup data fastq run run-day1 run-day2 run-day3 dag test clean

help:
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN{FS=":.*?## "}{printf "  %-12s %s\n", $$1, $$2}'

setup: ## check that every required tool is available
	@for t in nextflow bwa samtools bcftools fastp snpEff plink2 tabix bgzip dot python3; do \
	  printf '%-10s %s\n' $$t "$$(command -v $$t || echo MISSING)"; done
	@python3 -c "import pandas, matplotlib, numpy; print('python libs OK')"

data: ## download reference, GFF3, phenotypes and published genotypes
	bash scripts/bootstrap_data.sh

fastq: ## download the FASTQ files listed in config/samples.tsv
	bash scripts/download_fastq_ena.sh

run: ## run the complete pipeline
	$(NXF) run main.nf -profile $(PROFILE) --stage full -resume

run-day1: ## QC + alignment
	$(NXF) run main.nf -profile $(PROFILE) --stage day1 -resume -with-dag docs/dag_day1.dot

run-day2: ## + variant calling, filtering and annotation
	$(NXF) run main.nf -profile $(PROFILE) --stage day2 -resume -with-dag docs/dag_day2.dot

run-day3: ## + published genotypes, PCA, integration, GWAS and figures
	$(NXF) run main.nf -profile $(PROFILE) --stage day3 -resume -with-dag docs/dag_day3.dot

dag: ## render the three cumulative DAGs to SVG
	bash scripts/run_pipeline.sh day3

test: ## run the smoke tests of the helper scripts
	bash tests/run_tests.sh

clean: ## remove the Nextflow work directory
	rm -rf work .nextflow .nextflow.log*
