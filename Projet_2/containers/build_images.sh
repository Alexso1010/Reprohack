#!/usr/bin/env bash
# Construit les images à écrire soi-même puis les convertit en .sif (Apptainer).
#
# Avant de construire : `damona search <PATTERN>` pour voir si une image existe
# déjà (l'énoncé demande d'utiliser Damona en priorité).
#
# Usage :
#   bash containers/build_images.sh                # sratools, gffread, deseq2
#   bash containers/build_images.sh salmon         # uniquement Salmon 1.2.0
#   bash containers/build_images.sh salmon deseq2  # plusieurs outils au choix
#
# Outils possibles : sratools gffread deseq2 salmon
# Salmon et Trimmomatic sont fournis par l'enseignement (ou Damona) : la recette
# salmon/ n'est là que si vous voulez reconstruire l'image vous-mêmes.
set -euo pipefail
cd "$(dirname "$0")"

if ! command -v docker >/dev/null; then
    echo "docker est nécessaire pour construire les images" >&2
    exit 1
fi

TOOLS=("$@")
if [ ${#TOOLS[@]} -eq 0 ]; then
    TOOLS=(sratools gffread deseq2)
fi

for tool in "${TOOLS[@]}"; do
    [ -d "$tool" ] || { echo "Recette inconnue : $tool" >&2; exit 1; }
    # nom du .sif attendu par config/config.yaml
    case "$tool" in
        salmon) sif="salmon_1.2.0.sif" ;;
        *)      sif="$tool.sif" ;;
    esac
    echo "== Build $tool -> $sif =="
    docker build -t "toxo-$tool:1.0" "$tool"
    if command -v apptainer >/dev/null; then
        apptainer build --force "$sif" "docker-daemon://toxo-$tool:1.0"
    else
        echo "apptainer absent : image Docker toxo-$tool:1.0 construite, pas de .sif"
    fi
done
echo "Terminé. Les .sif sont dans containers/ ; vérifiez les chemins dans config/config.yaml"
