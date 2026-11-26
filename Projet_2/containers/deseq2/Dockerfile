# R + DESeq2 + tximport + ggVennDiagram (aucune image fournie pour cette étape)
FROM mambaorg/micromamba:1.5.8
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH
USER root
LABEL description="DESeq2 / tximport / ggVennDiagram pour le projet Toxoplasma RNA-seq"
