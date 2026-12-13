# Original 15 programs, pseudobulk GSVA, AddModuleScore, concordance, and panel-background GO BP.
source("00_setup.R")
source("gene_sets.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

obj <- readRDS(CHECKPOINT)
niche_fac <- obj$spatial_niche
lv <- levels(niche_fac)
measured <- rownames(obj)
cat(sprintf("  %d niches, %d cells, %d measured genes\n",
            length(lv), ncol(obj), length(measured)))

step("Gene-set coverage against the measured panel")

sets_measured <- lapply(FUNCTIONAL_PROGRAMS, intersect, y = measured)
cov <- data.frame(
  program = names(FUNCTIONAL_PROGRAMS),
  n_curated = lengths(FUNCTIONAL_PROGRAMS),
  n_measured = lengths(sets_measured),
  coverage = lengths(sets_measured) / lengths(FUNCTIONAL_PROGRAMS),
  measured_genes = vapply(sets_measured, paste, character(1), collapse = ";"),
  missing_genes = vapply(names(FUNCTIONAL_PROGRAMS), function(n)
    paste(setdiff(FUNCTIONAL_PROGRAMS[[n]], measured), collapse = ";"),
    character(1)),
  row.names = NULL)
cov$retained <- cov$n_measured >= MIN_SET_SIZE
cov$low_coverage <- cov$coverage < 0.5
write_tab(cov, "S_functional_program_coverage")
print(cov[, c("program", "n_curated", "n_measured", "coverage",
              "retained", "low_coverage")], row.names = FALSE, digits = 2)

sets_use <- sets_measured[cov$retained]
if (any(!cov$retained)) {
  cat(sprintf("\n  dropped (fewer than %d measured genes): %s\n", MIN_SET_SIZE,
              paste(cov$program[!cov$retained], collapse = ", ")))
}
cat(sprintf("  scoring %d programs\n", length(sets_use)))
stopifnot(length(sets_use) == 15L, length(lv) == 8L)

step("st_niche_pathway(): GSVA on niche pseudobulk")

if (!requireNamespace("GSVA", quietly = TRUE)) stop("GSVA is required; do not use fallback signature scoring.")
write_tab(data.frame(package = "GSVA", version = as.character(packageVersion("GSVA"))), "gsva_version")
gsva_mat <- st_niche_pathway(obj, niche_col = "spatial_niche",
                             pathway_db = "GSVA", gene_sets = sets_use,
                             per_cell = FALSE)
gsva_mat <- gsva_mat[, lv, drop = FALSE]      # fix the column order
write_tab(data.frame(program = rownames(gsva_mat),
                     as.data.frame(round(gsva_mat, 4)), check.names = FALSE),
          "niche_gsva_scores")
cat("\n  GSVA enrichment score per niche:\n")
print(round(gsva_mat, 2))

step("Per-cell module scores (Seurat::AddModuleScore -- external supplement)")

set.seed(SEED)
obj <- AddModuleScore(obj, features = sets_use, assay = "Spatial",
                      name = "prog_", nbin = 24, ctrl = 50, seed = SEED)
score_cols <- paste0("prog_", seq_along(sets_use))
names(obj@meta.data)[match(score_cols, names(obj@meta.data))] <-
  paste0("score_", names(sets_use))
score_cols <- paste0("score_", names(sets_use))

scores <- obj@meta.data[, score_cols, drop = FALSE]

step("Kruskal-Wallis across niches, with epsilon-squared effect size")

n_cells <- nrow(scores)
stat <- do.call(rbind, lapply(seq_along(score_cols), function(i) {
  v <- scores[[i]]
  kw <- kruskal.test(v ~ niche_fac)
  eps2 <- (kw$statistic - length(lv) + 1) / (n_cells - length(lv))
  data.frame(program = names(sets_use)[i],
             n_genes = lengths(sets_use)[i],
             kruskal_H = unname(kw$statistic),
             df = unname(kw$parameter),
             p_value = kw$p.value,
             epsilon_squared = unname(eps2),
             row.names = NULL)
}))
stat$FDR <- p.adjust(stat$p_value, method = "BH")
stat <- stat[order(-stat$epsilon_squared), ]
write_tab(stat, "S_functional_kruskal")
cat("\n  programs ranked by how much of the rank variance the niche label explains:\n")
print(stat, row.names = FALSE, digits = 3)

mean_by_niche <- t(vapply(lv, function(n)
  colMeans(scores[niche_fac == n, , drop = FALSE]), numeric(ncol(scores))))
colnames(mean_by_niche) <- names(sets_use)
write_tab(data.frame(niche = rownames(mean_by_niche),
                     as.data.frame(round(mean_by_niche, 5)), check.names = FALSE),
          "niche_module_score_mean")

msz <- scale(mean_by_niche)
write_tab(data.frame(niche = rownames(msz),
                     as.data.frame(round(msz, 4)), check.names = FALSE),
          "niche_module_score_zscore")
cat("\n  module-score z across niches (rows = niche):\n")
print(round(msz, 2))

# Use the same rounded, paired values used by the original concordance figure.
gs_long <- as.data.frame(as.table(round(gsva_mat, 4)), responseName = "gsva")
colnames(gs_long)[1:2] <- c("program", "niche")
mz_long <- as.data.frame(as.table(t(round(msz, 4))), responseName = "mz")
colnames(mz_long)[1:2] <- c("program", "niche")
agreement <- merge(gs_long, mz_long, by = c("program", "niche"))
stopifnot(nrow(agreement) == 120L)
write_tab(agreement, "GSVA_module_score_pairs")
write_tab(data.frame(n_pairs = nrow(agreement), rho = cor(agreement$gsva, agreement$mz, method = "spearman")), "GSVA_module_score_concordance")

step("Top niche per program, with Cliff's delta")

cliffs <- do.call(rbind, lapply(names(sets_use), function(p) {
  v <- scores[[paste0("score_", p)]]
  r <- rank(v)
  do.call(rbind, lapply(lv, function(n) {
    i <- niche_fac == n
    n1 <- sum(i); n2 <- n_cells - n1
    auc <- (mean(r[i]) - (n1 + 1) / 2) / n2
    data.frame(program = p, niche = n, mean_score = mean(v[i]),
               cliffs_delta = 2 * auc - 1, row.names = NULL)
  }))
}))
write_tab(cliffs, "S_functional_cliffs_delta")
top_prog <- cliffs %>% group_by(program) %>%
  slice_max(cliffs_delta, n = 1) %>% ungroup() %>% as.data.frame()
cat("\n  highest-scoring niche per program:\n")
print(top_prog, row.names = FALSE, digits = 3)

step("Per-cell score source data")

write_tab(data.frame(cell_id = colnames(obj), x = obj$x, y = obj$y,
                     spatial_niche = as.character(niche_fac),
                     round(scores, 5), check.names = FALSE),
          "cells_module_scores")

step("GO over-representation per niche (SpaOmni::st_enrichment_go, measured-panel background)")

rep_mk <- read.csv(file.path(PATHS$source_dat, "S_niche_DE_full.csv"))
go_all <- list()
for (n in lv) {
  genes <- rep_mk$gene[rep_mk$niche == n & rep_mk$FDR < 0.05 &
                         rep_mk$avg_log2FC > 0.25]
  if (length(genes) < 10) {
    cat(sprintf("    %-10s only %d markers; skipped\n", n, length(genes)))
    next
  }
  res <- st_enrichment_go(data.frame(gene = genes), species = "human", ont = "BP",
                          pvalue_cutoff = 0.05, qvalue_cutoff = 0.2,
                          universe = measured)
  df <- if (is.null(res)) NULL else as.data.frame(res)
  if (is.null(df) || nrow(df) == 0) {
    cat(sprintf("    %-10s %d markers -> no term passes\n", n, length(genes)))
    next
  }
  df$niche <- n
  df$n_input_genes <- length(genes)
  go_all[[n]] <- df
  cat(sprintf("    %-10s %d markers -> %d terms | top: %s\n", n, length(genes),
              nrow(df), paste(head(df$Description, 3), collapse = " / ")))
}
if (length(go_all)) {
  go_df <- bind_rows(go_all)
  write_tab(go_df, "S_niche_GO_BP")
  go_top <- go_df %>% group_by(niche) %>% slice_min(p.adjust, n = 8) %>%
    ungroup() %>%
    select(niche, ID, Description, GeneRatio, BgRatio, pvalue, p.adjust,
           qvalue, Count, geneID) %>% as.data.frame()
  write_tab(go_top, "niche_GO_top_terms")
} else {
  stop("No niche produced a significant GO term against the measured-panel background.")
}

step("Updating the rolling checkpoint")
obj@misc$functional <- list(gsva = gsva_mat, coverage = cov,
                            kruskal = stat, score_cols = score_cols)
saveRDS(obj, CHECKPOINT, compress = FALSE)
cat(sprintf("  %s (%.2f GB)\n", CHECKPOINT, file.info(CHECKPOINT)$size / 1024^3))
