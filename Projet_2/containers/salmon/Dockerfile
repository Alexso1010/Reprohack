# Salmon 1.2.0 (version du papier). Existe aussi sur Damona : salmon:1.2.0
FROM mambaorg/micromamba:1.5.8
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH
USER root
LABEL description="Salmon 1.2.0 pour le projet Toxoplasma RNA-seq"
