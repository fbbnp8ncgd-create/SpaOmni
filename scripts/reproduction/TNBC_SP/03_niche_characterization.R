#!/usr/bin/env Rscript
source("00_setup.R")

library(ggrepel)

# Figure 5e: 36-protein expression heatmap.
sp    <- readRDS(file.path(RDS_DIR, "sp_03_niche.rds"))
state <- readRDS(file.path(RDS_DIR, "sp_03_niche_state.rds"))

mat_raw <- as.matrix(state$state)[, NICHE_LEVELS, drop = FALSE]
mat_z   <- t(scale(t(mat_raw)))
mat_z[is.na(mat_z)] <- 0
colnames(mat_z) <- niche_short(colnames(mat_z))
colnames(mat_raw) <- niche_short(colnames(mat_raw))

write_tab(as.data.frame(mat_raw), "05_niche_protein_mean_raw", row.names = TRUE)
write_tab(as.data.frame(mat_z), "05_niche_protein_mean_zscore", row.names = TRUE)

row_ord <- stats::hclust(stats::dist(mat_z), method = "ward.D2")

ha <- ComplexHeatmap::HeatmapAnnotation(
  Niche = factor(colnames(mat_z), levels = niche_short(NICHE_LEVELS)),
  col = list(Niche = setNames(NICHE_COLORS, niche_short(NICHE_LEVELS))),
  show_annotation_name = FALSE, show_legend = FALSE,
  simple_anno_size = unit(2.4, "mm")
)

hm_e <- ComplexHeatmap::Heatmap(
  mat_z,
  name = "Mean intensity\n(z across niches)",
  col  = RAMP_DIV,
  cluster_rows = row_ord, cluster_columns = FALSE,
  top_annotation = ha,
  row_names_gp = gpar(fontsize = 5.2),
  column_names_gp = gpar(fontsize = 6.2), column_names_rot = 0,
  column_names_centered = TRUE,
  row_dend_width = unit(5, "mm"), show_row_dend = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.25),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 5.5, fontface = "bold"),
    labels_gp = gpar(fontsize = 5),
    grid_width = unit(2.6, "mm"), legend_height = unit(14, "mm"))
)
save_fig(hm_e, "e_niche_protein_state_heatmap", FIG_MAIN, 3.2, 5.0)

# Figure 5g: full-panel one-vs-rest Wilcoxon tests and N1/N2 volcanoes.
set.seed(SEED)
sp <- readRDS(file.path(RDS_DIR, "sp_03_niche.rds"))
expr <- as.matrix(SeuratObject::LayerData(sp, assay = ASSAY, layer = "data"))
niche <- factor(sp$sp_niche, levels = NICHE_LEVELS)
prots <- rownames(expr)


# (B) complete-panel one-vs-rest Wilcoxon
res <- do.call(rbind, lapply(NICHE_LEVELS, function(nv) {
  inx <- niche == nv
  do.call(rbind, lapply(prots, function(p) {
    a <- expr[p, inx]; b <- expr[p, !inx]
    wt <- suppressWarnings(stats::wilcox.test(a, b))
    sd_pool <- sqrt(((length(a) - 1) * stats::var(a) +
                     (length(b) - 1) * stats::var(b)) /
                    (length(a) + length(b) - 2))
    data.frame(
      niche = nv, protein = p,
      n_in = length(a), n_out = length(b),
      mean_in = mean(a), mean_out = mean(b),
      delta_mean = mean(a) - mean(b),
      cohens_d = if (is.finite(sd_pool) && sd_pool > 0)
        (mean(a) - mean(b)) / sd_pool else NA_real_,
      # rank-biserial AUC: P(x_in > x_out)
      auc = unname(wt$statistic) / (length(a) * length(b)),
      p_value = wt$p.value
    )
  }))
}))
res$p_adj <- stats::p.adjust(res$p_value, method = "BH")
res$significant <- res$p_adj < 0.05 & abs(res$delta_mean) > 0.1
res <- res[order(res$niche, -res$delta_mean), ]
rownames(res) <- NULL
write_tab(res, "06_niche_differential_proteins_full")

sig_tab <- res %>% group_by(niche) %>%
  summarise(n_tested = n(),
            n_sig = sum(significant),
            n_up = sum(significant & delta_mean > 0),
            n_down = sum(significant & delta_mean < 0),
            top_up = paste(protein[order(-delta_mean)][1:3], collapse = ", "),
            top_down = paste(protein[order(delta_mean)][1:3], collapse = ", "),
            .groups = "drop")
write_tab(as.data.frame(sig_tab), "06_niche_differential_protein_summary")
print(as.data.frame(sig_tab))

# agreement with the package screen (A)
pkg <- read.csv(file.path(TAB_DIR, "03_niche_protein_markers_full.csv"))
cmp <- merge(pkg[, c("niche", "protein", "avg_log2FC", "p_val_adj")],
             res[, c("niche", "protein", "delta_mean", "p_adj")],
             by = c("niche", "protein"))
agree <- data.frame(
  n_overlap = nrow(cmp),
  spearman_effect = stats::cor(cmp$avg_log2FC, cmp$delta_mean, method = "spearman"),
  same_sign_pct = 100 * mean(sign(cmp$avg_log2FC) == sign(cmp$delta_mean)),
  both_significant_pct = 100 * mean(cmp$p_val_adj < 0.05 & cmp$p_adj < 0.05)
)
write_tab(agree, "06_agreement_pkg_vs_fullpanel")
print(agree)
res <- read.csv(file.path(TAB_DIR, "06_niche_differential_proteins_full.csv"),
                stringsAsFactors = FALSE)
res$significant <- as.logical(res$significant)

`%||%` <- function(a, b) if (!is.null(a)) a else b

volcano <- function(nv, label_n = 8, title = NULL,
                    nudge_proteins = character(0),
                    nudge_x = numeric(0),
                    nudge_y = numeric(0)) {
  d <- res[res$niche == nv, ]
  d$neglog10 <- -log10(pmax(d$p_adj, .Machine$double.xmin))
  d$cls <- ifelse(!d$significant, "n.s.",
                  ifelse(d$delta_mean > 0, "Up in niche", "Down in niche"))
  d$cls <- factor(d$cls, levels = c("Up in niche", "Down in niche", "n.s."))
  lab <- d[d$significant, ]
  lab <- lab[order(-abs(lab$delta_mean)), ][seq_len(min(label_n, nrow(lab))), ]
  lim <- max(abs(d$delta_mean)) * 1.15

  nx <- rep(0, nrow(lab))
  ny <- rep(0, nrow(lab))
  if (length(nudge_proteins)) {
    for (i in seq_along(nudge_proteins)) {
      j <- which(lab$protein == nudge_proteins[i])
      if (length(j)) {
        nx[j] <- nudge_x[i]
        ny[j] <- nudge_y[i]
      }
    }
  }
  x_pad <- if (any(nx != 0)) max(abs(nx)) + 0.05 else 0
  y_hi  <- max(d$neglog10, na.rm = TRUE)
  y_pad <- if (any(ny > 0)) max(ny) + 5 else 0

  p <- ggplot(d, aes(delta_mean, neglog10)) +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed",
               colour = "grey70", linewidth = 0.25) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               colour = "grey70", linewidth = 0.25) +
    geom_point(aes(colour = cls), size = 1.0, alpha = 0.9) +
    ggrepel::geom_text_repel(
      data = lab, aes(label = protein), size = 1.9,
      nudge_x = nx, nudge_y = ny,
      max.overlaps = 30, min.segment.length = 0.1,
      segment.size = 0.15, box.padding = 0.22,
      seed = SEED
    ) +
    scale_colour_manual(values = c("Up in niche" = "#B2182B",
                                   "Down in niche" = "#2166AC",
                                   "n.s." = "grey75"), name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(-(lim + x_pad), lim + x_pad)) +
    labs(x = expression(Delta~"mean intensity (niche - rest)"),
         y = expression(-log[10]~italic(P)[adj]),
         title = title %||% sprintf("%s differential proteins", niche_short(nv))) +
    theme_pub() +
    theme(legend.position = "top", legend.key.size = unit(0.22, "cm"),
          legend.margin = margin(0, 0, -4, 0))
  if (y_pad > 0) {
    p <- p + scale_y_continuous(limits = c(NA, y_hi + y_pad))
  }
  p
}

# N1: unchanged
p1 <- volcano("Niche_1", label_n = 8)
save_fig(p1, "g_volcano_N1", FIG_MAIN, width = 3.6, height = 3.0)

# N2: only separate the two overlapping right-edge labels (CD11c / CD45RO)
p2 <- volcano(
  "Niche_2", label_n = 8,
  nudge_proteins = c("CD11c", "CD45RO"),
  nudge_x = c(0.12, 0.12),
  nudge_y = c(22, -28)
)
save_fig(p2, "g_volcano_N2", FIG_MAIN, width = 3.6, height = 3.0)

# Figure 5f: marker-based functional scores.
set.seed(SEED)
sp <- readRDS(file.path(RDS_DIR, "sp_03_niche.rds"))

FUNC_SETS <- list(
  "Tumour/epithelial"      = c("Pan.Keratin", "Keratin6", "Keratin17", "EGFR",
                               "Beta.catenin"),
  "T cell"                 = c("CD3", "CD4", "CD8", "CD45RO"),
  "B/plasma cell"          = c("CD20", "CD138"),
  "Myeloid"                = c("CD68", "CD11b", "CD11c", "CD16", "CD209", "MPO"),
  "Antigen presentation"   = c("HLA.DR", "HLA-Class-1", "CD209"),
  "Checkpoint/immunoreg."  = c("PD1", "PD.L1", "Lag3", "IDO", "FoxP3"),
  "Proliferation/growth"   = c("Ki67", "phospho.S6"),
  "Stromal/vascular"       = c("Vimentin", "SMA", "CD31"),
  "Chromatin regulation"   = c("H3K9ac", "H3K27me3")
)
stopifnot(all(unlist(FUNC_SETS) %in% rownames(sp)))   # every member is measured

# score with the package function
step_log("07 | sp_pathway_score (method = 'zscore')")
scores <- sp_pathway_score(sp, gene_sets = FUNC_SETS, assay = ASSAY,
                           method = "zscore", add_to_metadata = FALSE)
scores <- scores[colnames(sp), , drop = FALSE]
write_tab(data.frame(cell_id = rownames(scores), as.data.frame(scores),
                     check.names = FALSE),
          "07_functional_scores_per_cell")

# record which panel proteins backed each module
found <- attr(scores, "found")
write_tab(data.frame(
  module = names(found),
  n_proteins = lengths(found),
  proteins = vapply(found, paste, character(1), collapse = "; ")
), "07_functional_module_definition")

sp <- sp_pathway_score(sp, gene_sets = FUNC_SETS, assay = ASSAY,
                       method = "zscore", add_to_metadata = TRUE)

niche <- factor(sp$sp_niche, levels = NICHE_LEVELS)
mods  <- colnames(scores)

# niche x module matrix
fmat <- sapply(NICHE_LEVELS, function(nv) colMeans(scores[niche == nv, , drop = FALSE]))
colnames(fmat) <- niche_short(NICHE_LEVELS)
write_tab(as.data.frame(fmat), "07_niche_functional_state_mean", row.names = TRUE)

fmat_z <- t(scale(t(fmat))); fmat_z[is.na(fmat_z)] <- 0
write_tab(as.data.frame(fmat_z), "07_niche_functional_state_zscore", row.names = TRUE)

# statistics
kw <- do.call(rbind, lapply(mods, function(m) {
  k <- stats::kruskal.test(scores[, m] ~ niche)
  data.frame(module = m, chisq = unname(k$statistic), df = unname(k$parameter),
             p_value = k$p.value)
}))
kw$p_adj <- stats::p.adjust(kw$p_value, "BH")
write_tab(kw, "07_functional_kruskal_across_niches")
print(kw)

ovr <- do.call(rbind, lapply(mods, function(m) {
  do.call(rbind, lapply(NICHE_LEVELS, function(nv) {
    a <- scores[niche == nv, m]; b <- scores[niche != nv, m]
    w <- suppressWarnings(stats::wilcox.test(a, b))
    data.frame(module = m, niche = nv, n_in = length(a),
               mean_in = mean(a), mean_rest = mean(b),
               delta = mean(a) - mean(b),
               auc = unname(w$statistic) / (length(a) * length(b)),
               p_value = w$p.value)
  }))
}))
ovr$p_adj <- stats::p.adjust(ovr$p_value, "BH")
ovr <- ovr[order(ovr$module, -ovr$delta), ]
write_tab(ovr, "07_functional_one_vs_rest")

sig_mark <- matrix("", nrow = nrow(fmat_z), ncol = ncol(fmat_z),
                   dimnames = dimnames(fmat_z))
for (i in seq_len(nrow(ovr))) {
  r <- ovr$module[i]; cc <- niche_short(ovr$niche[i])
  sig_mark[r, cc] <- if (ovr$p_adj[i] < 1e-4) "***" else
                     if (ovr$p_adj[i] < 1e-2) "**"  else
                     if (ovr$p_adj[i] < 0.05) "*"   else ""
}

ha <- ComplexHeatmap::HeatmapAnnotation(
  Niche = factor(colnames(fmat_z), levels = niche_short(NICHE_LEVELS)),
  col = list(Niche = setNames(NICHE_COLORS, niche_short(NICHE_LEVELS))),
  show_annotation_name = FALSE, show_legend = FALSE,
  simple_anno_size = unit(2.4, "mm")
)

hm_f <- ComplexHeatmap::Heatmap(
  fmat_z,
  name = "Functional score\n(z across niches)",
  col = RAMP_DIV,
  cluster_rows = TRUE, cluster_columns = FALSE,
  top_annotation = ha,
  row_names_gp = gpar(fontsize = 6), row_names_side = "left",
  column_names_gp = gpar(fontsize = 6.2), column_names_rot = 0,
  column_names_centered = TRUE,
  row_dend_side = "right", row_dend_width = unit(4, "mm"),
  rect_gp = gpar(col = "white", lwd = 0.3),
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid::grid.text(sig_mark[i, j], x, y, gp = gpar(fontsize = 4.6,
                                                    col = "grey15"))
  },
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 5.5, fontface = "bold"),
    labels_gp = gpar(fontsize = 5), grid_width = unit(2.6, "mm"))
)
save_fig(hm_f, "f_niche_functional_state_heatmap", FIG_MAIN, 3.8, 2.6)

stopifnot(identical(as.character(sp$sp_cell_type), as.character(sp$all_group_name)),
          setequal(unique(sp$sp_niche), NICHE_LEVELS),
          ncol(sp) == 6616L, nrow(sp) == 36L)
saveRDS(sp, file.path(RDS_DIR, "sp_final.rds"))

# Figure 5h: local heterotypic neighbor fraction.
sp <- readRDS(file.path(RDS_DIR, "sp_03_niche.rds"))
niche <- factor(sp$sp_niche, levels = NICHE_LEVELS)
A <- sp@misc$ccx_graph                       # SpaOmni CCX Delaunay contact graph
stopifnot(!is.null(A))

mix_df <- data.frame(cell_id = colnames(sp), niche = niche,
                     mixing = sp$niche_mixing,
                     cell_type = as.character(sp$sp_cell_type))
write_tab(mix_df, "08_niche_mixing_per_cell")

mix_kw <- stats::kruskal.test(mixing ~ niche, data = mix_df)
mix_stat <- mix_df %>% group_by(niche) %>%
  summarise(n = n(), mean_mixing = mean(mixing), median_mixing = median(mixing),
            sd = sd(mixing), .groups = "drop")
mix_stat$wilcox_p_vs_rest <- vapply(NICHE_LEVELS, function(nv)
  suppressWarnings(stats::wilcox.test(
    mix_df$mixing[mix_df$niche == nv],
    mix_df$mixing[mix_df$niche != nv])$p.value), numeric(1))
mix_stat$p_adj <- stats::p.adjust(mix_stat$wilcox_p_vs_rest, "BH")
mix_stat$kruskal_p_overall <- mix_kw$p.value
write_tab(as.data.frame(mix_stat), "08_niche_mixing_summary")
print(as.data.frame(mix_stat))

ann <- mix_stat %>% mutate(
  star = ifelse(p_adj < 1e-4, "***", ifelse(p_adj < 1e-2, "**",
         ifelse(p_adj < 0.05, "*", "ns"))))

p_g <- ggplot(mix_df, aes(niche, mixing, fill = niche)) +
  geom_violin(scale = "width", linewidth = 0.15, colour = "grey35",
              alpha = 0.85) +
  geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.18,
               fill = "white", colour = "grey20") +
  geom_text(data = ann, aes(x = niche, y = 1.06, label = star),
            inherit.aes = FALSE, size = 1.7, colour = "grey20") +
  scale_fill_manual(values = NICHE_COLORS, guide = "none") +
  scale_x_discrete(labels = niche_short(NICHE_LEVELS)) +
  scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25),
                     expand = c(0, 0)) +
  labs(x = NULL, y = "Heterotypic contact ratio\n(cell mixing index)",
       title = "Niche compartmentalisation") +
  theme_pub()
save_fig(p_g, "h_niche_mixing", FIG_MAIN, 3.1, 2.4)
