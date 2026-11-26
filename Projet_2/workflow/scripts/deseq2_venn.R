#!/usr/bin/env Rscript
# =============================================================================
# deseq2_venn.R
# Expression différentielle par TRANSCRIT (Salmon -> tximport -> DESeq2),
# infecté vs contrôle à j11 (aigu) et j33 (chronique), puis diagramme de Venn
# des DETs up/down (figure 2B de Hu et al. 2020) et comparaison des comptes
# par région avec ceux du papier.
#
# Seuils du papier : p < 0.05 (non ajustée) et |log2FC| >= 1.5.
# =============================================================================
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ggplot2)
  library(ggVennDiagram)
})

# ---- arguments : --flag valeur ------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
samples_file <- get_arg("--samples")
quant_dir    <- get_arg("--quant", "results/quant")
outdir       <- get_arg("--outdir", "results/deseq2")
paper_file   <- get_arg("--paper")
pval_cut     <- as.numeric(get_arg("--pvalue", "0.05"))
use_padj     <- toupper(get_arg("--use_padj", "FALSE")) == "TRUE"
lfc_cut      <- as.numeric(get_arg("--lfc", "1.5"))
min_count    <- as.numeric(get_arg("--min_count", "10"))
design_mode  <- get_arg("--design", "separate")

stopifnot(!is.null(samples_file), !is.null(paper_file))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Seuils :", ifelse(use_padj, "padj", "pvalue"), "<", pval_cut,
    "| |log2FC| >=", lfc_cut, "| filtre somme counts >=", min_count, "\n")

# ---- échantillons + import Salmon ----------------------------------------------
samples <- read.delim(samples_file, stringsAsFactors = FALSE)
rownames(samples) <- samples$run
files <- file.path(quant_dir, samples$run, "quant.sf")
names(files) <- samples$run
stopifnot(all(file.exists(files)))

# txOut = TRUE : on reste au niveau transcrit (le papier teste des transcrits)
# dropInfReps = TRUE : on ignore les réplicats d'inférence (bootstraps) de Salmon,
# inutiles pour DESeq2 et dont la lecture exige le paquet jsonlite.
txi <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = TRUE)

samples$condition <- factor(samples$condition, levels = c("control", "infected"))

subset_txi <- function(txi, cols) {
  txi$abundance <- txi$abundance[, cols, drop = FALSE]
  txi$counts    <- txi$counts[, cols, drop = FALSE]
  txi$length    <- txi$length[, cols, drop = FALSE]
  txi
}

# ---- DESeq2 pour un temps donné --------------------------------------------------
run_timepoint <- function(tp) {
  cols <- samples$run[samples$timepoint == tp]
  cd <- samples[cols, , drop = FALSE]
  cat("\n== Temps", tp, ":", nrow(cd), "échantillons\n")
  print(table(cd$condition))
  stopifnot(all(table(cd$condition) >= 2))

  dds <- DESeqDataSetFromTximport(subset_txi(txi, cols), colData = cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= min_count, ]
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", "infected", "control"))
  df <- as.data.frame(res)
  df$transcript <- rownames(df)
  write.table(df[, c("transcript", setdiff(colnames(df), "transcript"))],
              file.path(outdir, paste0("deseq2_results_", tp, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # PCA de contrôle qualité (permet de vérifier le plan d'expérience)
  try({
    vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
    p <- plotPCA(vsd, intgroup = "condition") + ggtitle(paste("PCA (VST) -", tp))
    ggsave(file.path(outdir, paste0("pca_", tp, ".png")), p, width = 5, height = 4, dpi = 150)
  }, silent = TRUE)

  stat <- if (use_padj) df$padj else df$pvalue
  sig <- !is.na(stat) & stat < pval_cut & !is.na(df$log2FoldChange) &
    abs(df$log2FoldChange) >= lfc_cut
  list(up   = df$transcript[sig & df$log2FoldChange > 0],
       down = df$transcript[sig & df$log2FoldChange < 0])
}

if (design_mode != "separate") {
  stop("Seul design = 'separate' est implémenté (un modèle par temps). ",
       "Voir docs/reproducibility_gaps.md pour la discussion du modèle avec interaction.")
}
acute   <- run_timepoint("d11")
chronic <- run_timepoint("d33")

sets <- list(
  Acute_up     = acute$up,
  Acute_down   = acute$down,
  Chronic_up   = chronic$up,
  Chronic_down = chronic$down
)

# ---- totaux vs papier -------------------------------------------------------------
totals_paper <- c(Acute_up = 789, Acute_down = 147, Chronic_up = 1908, Chronic_down = 173)
totals <- data.frame(set = names(sets), ours = vapply(sets, length, 1L),
                     paper = totals_paper[names(sets)], row.names = NULL)
write.table(totals, file.path(outdir, "set_totals_vs_paper.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(totals)

# ---- listes de DETs ---------------------------------------------------------------
for (nm in names(sets)) {
  writeLines(sets[[nm]], file.path(outdir, paste0("DETs_", nm, ".txt")))
}

# ---- comptes par région du Venn ----------------------------------------------------
all_ids <- unique(unlist(sets))
if (length(all_ids) > 0) {
  membership <- sapply(sets, function(s) all_ids %in% s)
  if (is.null(dim(membership))) membership <- matrix(membership, nrow = length(all_ids),
                                                     dimnames = list(NULL, names(sets)))
  region_key <- apply(membership, 1, function(r) paste(names(sets)[r], collapse = "&"))
  ours <- as.data.frame(table(region = region_key), stringsAsFactors = FALSE)
  colnames(ours)[2] <- "ours"
} else {
  ours <- data.frame(region = character(), ours = integer())
}
paper <- read.delim(paper_file, stringsAsFactors = FALSE)   # colonnes region, paper
cmp <- merge(paper, ours, by = "region", all = TRUE)
cmp$paper[is.na(cmp$paper)] <- 0
cmp$ours[is.na(cmp$ours)] <- 0
cmp$diff <- cmp$ours - cmp$paper
cmp <- cmp[order(-cmp$paper), ]
write.table(cmp, file.path(outdir, "venn_region_counts_vs_paper.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nComptes par région (nous vs papier) :\n")
print(cmp)

# ---- diagramme de Venn --------------------------------------------------------------
p <- ggVennDiagram(sets, label = "count", label_alpha = 0) +
  scale_fill_gradient(low = "white", high = "#2c7fb8") +
  labs(title = "DETs (infecté vs contrôle) - reproduction de la fig. 2B",
       fill = "Transcrits") +
  theme(legend.position = "right")
ggsave(file.path(outdir, "fig2B_venn.png"), p, width = 8, height = 6, dpi = 200)
ggsave(file.path(outdir, "fig2B_venn.pdf"), p, width = 8, height = 6)

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("\nTerminé.\n")