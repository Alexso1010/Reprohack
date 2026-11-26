# fasterq-dump (sra-tools). Vérifier d'abord Damona : `damona search sratoolkit`
FROM mambaorg/micromamba:1.5.8
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH
USER root
LABEL description="sra-tools (fasterq-dump) pour le projet Toxoplasma RNA-seq"
