# Projet 2 : Toxoplasma gondii, RNA-seq de cerveau de souris

Reproduction de la **figure 2B** (diagramme de Venn des transcrits
différentiellement exprimés, DETs, up/down, à j11 et j33) de :

> Hu R-S et al. (2020) *Transcriptomic Profiling of Mouse Brain During Acute and
> Chronic Infections by Toxoplasma gondii Oocysts.* Front. Microbiol. 11:570903.
> doi:10.3389/fmicb.2020.570903 ; données SRA : PRJNA483261.

Workflow : **Snakemake** + **conteneurs** (Apptainer / Docker), un conteneur par outil.

```
SRA --fasterq-dump--> FASTQ --Trimmomatic 0.39--> FASTQ propres
Ensembl 100 (cDNA ou génome+GFF3) --Salmon index--> index
FASTQ propres + index --Salmon quant (v1.2.0)--> quant.sf
quant.sf --tximport + DESeq2 (j11, j33)--> DETs up/down --> Venn + comparaison au papier
```

## Arborescence

```
run.sh                         # lance tout
config/config.yaml             # tous les paramètres et chemins d'images
config/samples.tsv             # généré par make_samples.py (à vérifier !)
workflow/Snakefile
workflow/scripts/make_samples.py   # métadonnées ENA -> samples.tsv
workflow/scripts/deseq2_venn.R     # tximport, DESeq2, Venn, comparaison au papier
containers/                    # Dockerfiles + build_images.sh (sratools, gffread, deseq2)
resources/                     # adapters.fa, comptes de la fig. 2B du papier
docs/reproducibility_gaps.md   # hypothèses et zones d'ombre (base de votre rapport)
```

## Prérequis

- Linux, `snakemake` (>= 7), `apptainer`, `docker` (pour construire les images), `python3`.
- Accès réseau (SRA, Ensembl). Prévoir de la place : FASTQ de 12 échantillons
  (~60 M reads chacun) ; génome mouse 2,7 Gb seulement si `use_decoys: true` ou
  `transcriptome_mode: gffread`.
- Les conteneurs **Salmon** et **Trimmomatic** fournis (ou Damona) : renseigner
  leur chemin dans `config/config.yaml` (`containers:`) et la commande
  Trimmomatic (`trimmomatic_cmd`).

## Utilisation

```bash
# 1. Construire les images manquantes (vérifier d'abord Damona : damona search <PATTERN>)
bash containers/build_images.sh

# 2. Générer et VÉRIFIER la table des échantillons
python3 workflow/scripts/make_samples.py
$EDITOR config/samples.tsv

# 3. Simulation puis exécution
bash run.sh dry
CORES=16 bash run.sh
```

Pour développer vite : renseigner `run_subset` dans `config.yaml` avec 2 runs
(mais le Venn demande au moins 2 réplicats par groupe, donc tester surtout les
étapes amont).

## Plan d'expérience (à vérifier !)

Le papier ne donne pas le lien run SRA -> condition. `make_samples.py` essaie de
le déduire des noms d'échantillons (codes T111-T113, C111-C113, T331-T333,
C331-C333 de la Table 1 : T = infecté, C = contrôle, 11/33 = jours). Si les
métadonnées ne les contiennent pas, il sort avec un message et vous devez
remplir `condition` (`control`/`infected`) et `timepoint` (`d11`/`d33`) à la
main, via le Run Selector NCBI. **Documentez la méthode dans le rapport** et
contrôlez avec les PCA générées (`results/deseq2/pca_d11.png`, `pca_d33.png`) :
les infectés doivent se séparer des contrôles.

## Résultats produits

Dans `results/deseq2/` :

| Fichier | Contenu |
|---|---|
| `fig2B_venn.png/.pdf` | votre Venn à 4 ensembles |
| `venn_region_counts_vs_paper.tsv` | comptes par région : vous vs papier |
| `set_totals_vs_paper.tsv` | totaux up/down par temps (papier : 789/147 et 1908/173) |
| `deseq2_results_d11.tsv`, `_d33.tsv` | tous les résultats DESeq2 |
| `DETs_*.txt` | listes d'identifiants de transcrits par ensemble |
| `pca_*.png`, `sessionInfo.txt` | contrôle qualité et versions R |

Valeurs cibles (papier) : voir `resources/paper_fig2B_counts.tsv`.
Pour aller plus loin que les comptes, comparez vos listes d'identifiants à la
Supplementary Table 1 (non incluse ici : format inconnu).

## Hypothèses principales

Détail et justifications dans `docs/reproducibility_gaps.md`. En bref : Trimmomatic
(ILLUMINACLIP + LEADING/TRAILING 3, SLIDINGWINDOW 4:15, MINLEN 36), index Salmon
k=31 sans décoys sur le cDNA Ensembl 100, `-l A --validateMappings`, DESeq2 par
temps via tximport (`txOut=TRUE`), filtre de faible expression (somme des counts
>= 10), p brute < 0,05 et |log2FC| >= 1,5.

## Limites

Ce code n'a **pas été exécuté sur les vraies données** lors de sa rédaction
(pas d'accès réseau dans l'environnement de génération). Il faut s'attendre à
quelques ajustements : nom exact de la commande Trimmomatic dans l'image fournie,
format des métadonnées ENA, versions de paquets.
