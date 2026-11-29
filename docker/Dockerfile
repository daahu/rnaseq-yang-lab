# Lab RNA-seq command-line tools (STAR, samtools, featureCounts, fastp, umi_tools, MultiQC)
#   make image                         # native architecture (arm64 on Apple Silicon)
#   make image PLATFORM=linux/amd64    # if a bioconda package has no arm64 build
FROM mambaorg/micromamba:1.5.10

COPY --chown=$MAMBA_USER:$MAMBA_USER docker/environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes

# tools on PATH also when the container runs as the host user (-u $(id -u):$(id -g))
ENV PATH=/opt/conda/bin:$PATH \
    HOME=/tmp
WORKDIR /data

LABEL org.opencontainers.image.title="rnaseq-tools" \
      org.opencontainers.image.description="CLI tools for the lab bulk RNA-seq Snakemake pipeline"
