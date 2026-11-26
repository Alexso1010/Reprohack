#!/usr/bin/env bash
# =============================================================================
# run.sh - lance tout le workflow (Projet 2 : Toxoplasma RNA-seq, fig. 2B)
#
# Usage :
#   bash run.sh                 # tout exécuter
#   bash run.sh dry             # simulation (snakemake -n)
#   CORES=16 bash run.sh        # choisir le nombre de coeurs
#
# Prérequis : snakemake (>= 7), apptainer, python3, accès réseau (SRA, Ensembl,
# Zenodo). Docker n'est nécessaire que pour construire les images manquantes
# (sratools, gffread, deseq2). Voir README.md.
#
# Les images sont préparées automatiquement si elles n'existent pas déjà :
#   - Salmon 1.2.0 et Trimmomatic 0.39.0 : téléchargées depuis Damona (Zenodo)
#   - sratools, gffread, deseq2          : construites depuis containers/*/Dockerfile
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
CORES="${CORES:-8}"

# --- 1a. Images Damona (téléchargées si absentes) ---------------------------------
# ID Zenodo = nombre après "zenodo." dans le DOI donné par `damona search`.
SALMON_ZENODO=22144681         # salmon:1.2.0         (10.5281/zenodo.22144681)
TRIMMOMATIC_ZENODO=22145522    # trimmomatic:0.39.0   (10.5281/zenodo.22145522)

python3 containers/fetch_damona.py "$SALMON_ZENODO"      containers/salmon_1.2.0.sif
python3 containers/fetch_damona.py "$TRIMMOMATIC_ZENODO" containers/trimmomatic_0.39.sif

# --- 1b. Images à construire si absentes (seulement celles qui manquent) ------------
TO_BUILD=()
for tool in sratools gffread deseq2; do
    [ -f "containers/$tool.sif" ] || TO_BUILD+=("$tool")
done
if [ ${#TO_BUILD[@]} -gt 0 ]; then
    echo ">> Construction des images manquantes : ${TO_BUILD[*]}"
    bash containers/build_images.sh "${TO_BUILD[@]}"
fi

# --- 2. Table des échantillons ----------------------------------------------------------
if [ ! -f config/samples.tsv ]; then
    echo ">> Génération de config/samples.tsv depuis ENA"
    python3 workflow/scripts/make_samples.py || {
        echo "Complétez config/samples.tsv à la main puis relancez run.sh" >&2
        exit 1
    }
fi

# --- 3. Snakemake (le flag dépend de la version) -------------------------------------------
# Snakemake >= 8 : --software-deployment-method apptainer ; 7.x : --use-singularity
# (on lit la version plutôt que de grepper --help : `grep -q` + pipefail donne un
#  faux négatif à cause du SIGPIPE)
SM_MAJOR="$(snakemake --version | cut -d. -f1)"
if [ "$SM_MAJOR" -ge 8 ]; then
    CONTAINER_FLAG="--software-deployment-method apptainer"
else
    CONTAINER_FLAG="--use-singularity"
fi
echo ">> Snakemake $(snakemake --version) : conteneurs via '$CONTAINER_FLAG'"

# Options supplémentaires : tout ce qui suit "dry" (ou tout, sinon) est transmis à
# Snakemake, ex. : bash run.sh --keep-going
# --rerun-incomplete est toujours actif : il refait les fichiers laissés partiels
# par un run interrompu (kill de tmux, Ctrl+C...).
# Le flag conteneur vient EN DERNIER : en Snakemake 9 il accepte plusieurs valeurs
# et avalerait un argument positionnel placé juste après.
if [ "${1:-}" = "dry" ]; then
    shift
    snakemake -s workflow/Snakefile -n -p --cores "$CORES" --rerun-incomplete "$@" $CONTAINER_FLAG
else
    snakemake -s workflow/Snakefile --cores "$CORES" --printshellcmds --rerun-incomplete "$@" $CONTAINER_FLAG
    echo "Résultats : results/deseq2/ (fig2B_venn.png, venn_region_counts_vs_paper.tsv)"
fi