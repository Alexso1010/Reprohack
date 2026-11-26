# Reproducibility gaps : ce que le papier ne dit pas, et nos choix

Base pour la section « Reproducibility gaps » du rapport. À compléter avec vos
observations réelles (écarts de comptes, versions, etc.).

## Ce que le papier fournit

- Outils et versions : Trimmomatic v0.39, Salmon v1.2.0, DESeq2, clusterProfiler.
- Référence : « GRCm38.p6, Ensembl release 100 ».
- Données : SRA PRJNA483261 (12 cerveaux de souris BALB/c, 3 par groupe).
- Seuils : p-value < 0,05 et |log2FC| >= 1,5.
- Résultats cibles (fig. 2B) : 936 DETs à j11 (789 up, 147 down), 2 081 à j33
  (1 908 up, 173 down), 618 up partagés, 6 down partagés.

## Zones d'ombre et choix effectués

| # | Zone d'ombre (papier) | Notre choix | Justification |
|---|---|---|---|
| 1 | Lien run SRA -> condition absent | Déduit des codes T/C + jours (Table 1) dans les métadonnées, vérifié par PCA | Seule information disponible ; contrôlable a posteriori |
| 2 | Single-end ou paired-end non indiqué | Lu dans les métadonnées ENA (`library_layout`) | Évite une hypothèse ; le Snakefile gère SE et PE |
| 3 | Paramètres Trimmomatic absents | ILLUMINACLIP (adaptateurs TruSeq, 2:30:10), LEADING 3, TRAILING 3, SLIDINGWINDOW 4:15, MINLEN 36 | Valeurs usuelles du manuel Trimmomatic ; séquençage Illumina HiSeq 2500 (Novogene) |
| 4 | Index Salmon (k-mer, décoys) non précisé | k = 31 (défaut), sans décoys par défaut (option `use_decoys`) | Défaut de Salmon ; décoys coûteux et non mentionnés. À tester en variante |
| 5 | Source du transcriptome | FASTA cDNA Ensembl 100 par défaut ; mode `gffread` (génome + GFF3) disponible | Le papier dit « Ensembl release 100 » ; l'énoncé suggère de construire depuis génome + annotation. Les deux sont possibles, à comparer |
| 6 | Options `salmon quant` absentes | `-l A --validateMappings` | Détection auto du type de librairie ; mapping sélectif recommandé en v1.x |
| 7 | Version DESeq2 absente (« DEseq2 v3.6.1 » = version de R) | DESeq2 1.42 / R 4.3 (conteneur) | Version moderne ; l'écart de version peut modifier légèrement les p-values |
| 8 | Contrastes non précisés | Infecté vs contrôle, **un modèle par temps** (j11, j33) | Cohérent avec les deux jeux de DETs du Venn ; un modèle avec interaction testerait autre chose |
| 9 | Filtrage des transcrits peu exprimés non décrit | Somme des counts >= 10 avant DESeq2 | Hypothèse usuelle ; fait varier le nombre de DETs, à discuter |
| 10 | « p-value » vs « adjusted P-value » incohérents (résumé, méthodes, résultats) | p-value brute < 0,05 (option `use_padj`) | Les 936 / 2 081 DETs sont trop nombreux pour un seuil ajusté strict avec 3 réplicats |
| 11 | Seuil FC : ≥ 1,5 (méthodes) vs > 1,5 (résultats) | ≥ 1,5 | Valeur des méthodes |
| 12 | « 3 réplicats poolés » dans les méthodes vs 3 réplicats séparés dans Venn/heatmap | 3 réplicats traités séparément | Le Venn et Table 1 montrent 12 échantillons distincts |
| 13 | Transcrits vs gènes | DESeq2 sur transcrits (`tximport txOut=TRUE`) | Imposé par l'énoncé |
| 14 | Pas de code d'analyse partagé | Script `deseq2_venn.R` écrit par nos soins | |

Remarque : Table 1 du papier donne Q30 = 99,22 % pour l'échantillon C112, ce qui
semble une coquille (les autres valent ~90 %). Anecdotique, mais bon exemple
d'incohérence à citer.

## Discussion à mener dans le rapport

- Écarts de comptes par région du Venn : quelles hypothèses (3, 5, 7, 9, 10)
  peuvent l'expliquer ? Idéalement, testez 1 ou 2 variantes (avec/sans décoys,
  filtre de faible expression, p brute vs ajustée) et reportez les écarts.
- Les 618 up partagés sont-ils retrouvés ? Les down (faibles effectifs) sont les
  plus sensibles aux choix.
- Interaction vs modèles séparés : justifier le choix.
