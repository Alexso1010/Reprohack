# Utilitaires : wget, gzip, coreutils + gffread (construction du transcriptome)
FROM mambaorg/micromamba:1.5.8
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH
USER root
LABEL description="gffread + wget/gzip pour le projet Toxoplasma RNA-seq"
