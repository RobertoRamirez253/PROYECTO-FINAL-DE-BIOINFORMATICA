# Single image with every tool used by the pipeline.
# The Docker profile in nextflow.config points every process at this image:
#   docker build -t fastq-to-gwas:1.0.0 environments/
#   nextflow run main.nf -profile docker
FROM mambaorg/micromamba:1.5.8

LABEL org.opencontainers.image.title="fastq-to-gwas" \
      org.opencontainers.image.description="FASTQ to GWAS pipeline for Saccharomyces cerevisiae (1002 Yeast Genomes)" \
      org.opencontainers.image.version="1.0.0"

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates curl unzip graphviz procps \
    && rm -rf /var/lib/apt/lists/*

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes

# SnpEff database for the R64 assembly (~6 MB) is fetched at run time by the
# prepare_reference process so that the image stays small and reproducible.
ENV PATH=/opt/conda/bin:$PATH \
    NXF_ANSI_LOG=false \
    MPLBACKEND=Agg

USER $MAMBA_USER
WORKDIR /work
