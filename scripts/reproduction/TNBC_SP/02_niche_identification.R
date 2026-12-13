#!/usr/bin/env Rscript
source("00_setup.R")

# Select K from the original discovery-sample scan.
sp <- readRDS(file.path(RDS_DIR, "sp_01_celltype.rds"))
K_RANGE <- 6:10
N_REP   <- 10L
SUBFRAC <- 0.8

# metric helpers
#' Share of contact-graph edges whose two cells share a niche label.
contact_continuity <- function(A, labels) {
  A <- methods::as(A, "TsparseMatrix")
  mean(labels[A@i + 1L] == labels[A@j + 1L])
}

size_stats <- function(labels) {
  p <- as.numeric(table(labels)) / length(labels)
  list(min_pct = 100 * min(p),
       n_small = sum(p < 0.01),
       evenness = -sum(p * log(p)) / log(length(p)))
}

# scan
scan_rows <- list()
size_rows <- list()

for (K in K_RANGE) {
  step_log("02 | sp_define_niche(n_niches = ", K, ")")
  set.seed(SEED)
  o <- define_ccx(sp, K, SEED)
  lab <- setNames(as.character(o$sp_niche), colnames(o))
  emb <- o@misc$ccx_embedding
  A   <- o@misc$ccx_graph

  cont <- contact_continuity(A, lab)
  ss   <- size_stats(lab)

  simm <- sp_niche_similarity(o, niche_col = "sp_niche", group_by = CT_COL)
  offd <- simm[upper.tri(simm)]

  sil <- cluster::silhouette(as.integer(factor(lab)), stats::dist(emb))
  sil_mean <- mean(sil[, "sil_width"])

  # stability: rerun the full CCX pipeline on 80% subsamples
  aris <- vapply(seq_len(N_REP), function(r) {
    set.seed(SEED + 1000L * r)
    idx <- sample(colnames(sp), floor(SUBFRAC * ncol(sp)))
    os <- define_ccx(sp[, idx], K, SEED + r)
    sub_lab <- setNames(as.character(os$sp_niche), colnames(os))
    adj_rand(lab[names(sub_lab)], sub_lab)
  }, numeric(1))

  scan_rows[[as.character(K)]] <- data.frame(
    K                 = K,
    spatial_continuity = cont,
    min_niche_pct     = ss$min_pct,
    n_niches_below_1pct = ss$n_small,
    size_evenness     = ss$evenness,
    comp_distinctiveness = 1 - mean(offd),
    max_pairwise_comp_similarity = max(offd),
    stability_ARI_mean = mean(aris),
    stability_ARI_sd   = stats::sd(aris),
    silhouette_CCX    = sil_mean
  )
  size_rows[[as.character(K)]] <- data.frame(
    K = K, niche = names(table(lab)), n_cells = as.integer(table(lab)),
    pct_cells = round(100 * as.numeric(table(lab)) / length(lab), 3))
  step_log("02 | K=", K, "  cont=", round(cont, 3),
           "  minPct=", round(ss$min_pct, 2),
           "  distinct=", round(1 - mean(offd), 3),
           "  ARI=", round(mean(aris), 3))
}

scan <- do.call(rbind, scan_rows)
rownames(scan) <- NULL
write_tab(scan, "02_niche_K_scan")
print(scan)

write_tab(do.call(rbind, size_rows), "02_niche_sizes_per_K")
# Final CCX partition.
sp <- readRDS(file.path(RDS_DIR, "sp_01_celltype.rds"))

# 1. CCX niches
step_log("03 | sp_define_niche(n_niches = ", NICHE_K, ", graph = 'delaunay')")
set.seed(SEED)
sp <- define_ccx(sp, NICHE_K, SEED)

# deterministic renumbering: largest niche -> Niche_1
raw <- as.character(sp$sp_niche)
ord <- names(sort(table(raw), decreasing = TRUE))
map <- setNames(paste0("Niche_", seq_along(ord)), ord)
sp$sp_niche_raw <- raw
sp$sp_niche     <- unname(map[raw])
write_tab(data.frame(raw_kmeans_label = names(map), final_label = unname(map),
                     n_cells = as.integer(table(raw)[names(map)])),
          "03_niche_label_mapping")

stopifnot(setequal(unique(sp$sp_niche), NICHE_LEVELS))
print(table(factor(sp$sp_niche, levels = NICHE_LEVELS)))

# 2. niche-level summaries (package functions)
niche_state <- sp_niche_state(sp, niche_col = "sp_niche", group_by = CT_COL,
                              assay = ASSAY)
saveRDS(niche_state, file.path(RDS_DIR, "sp_03_niche_state.rds"))
write_tab(as.data.frame(niche_state$state), "03_niche_protein_mean_state", row.names = TRUE)
write_tab(as.data.frame(niche_state$composition), "03_niche_celltype_composition", row.names = TRUE)
write_tab(data.frame(niche = names(niche_state$mixing),
                     mean_mixing_index = as.numeric(niche_state$mixing)),
          "03_niche_mean_mixing")

# one-vs-rest protein screen; top_n = all 36 proteins so the full statistics
# table is kept for the differential expression comparison
step_log("03 | sp_niche_markers (one-vs-rest, all 36 proteins retained)")
nm <- sp_niche_markers(sp, niche_col = "sp_niche", assay = ASSAY,
                       test = "wilcox", top_n = nrow(sp))
nm_df <- do.call(rbind, lapply(names(nm), function(n) {
  d <- nm[[n]]; d$protein <- rownames(d); d$niche <- n; d
}))
rownames(nm_df) <- NULL
write_tab(nm_df, "03_niche_protein_markers_full")

# Export discovery labels and the heterotypic neighbor fraction.
write_tab(data.frame(
  cell_id = colnames(sp), x = sp$x, y = sp$y,
  cell_type = as.character(sp$sp_cell_type),
  cell_class = as.character(sp$sp_cell_class),
  sp_niche = sp$sp_niche, niche_mixing = sp$niche_mixing
), "03_cells_niche_assignment")

stopifnot(!is.null(sp@misc$ccx_graph), !is.null(sp@misc$ccx_embedding),
          identical(as.character(sp$sp_cell_type), as.character(sp$all_group_name)))
saveRDS(sp, file.path(RDS_DIR, "sp_03_niche.rds"))

# Figure 5b-d
sp <- readRDS(file.path(RDS_DIR, "sp_03_niche.rds"))
sp$sp_niche_f <- factor(sp$sp_niche, levels = NICHE_LEVELS)

umap_name <- paste0("umap_", tolower(gsub("[^A-Za-z0-9]", "", ASSAY)))
emb <- as.data.frame(Seurat::Embeddings(sp, reduction = umap_name))
colnames(emb) <- c("UMAP1", "UMAP2")

cells <- data.frame(
  cell_id   = colnames(sp),
  x = sp$x, y = sp$y,
  UMAP1 = emb$UMAP1, UMAP2 = emb$UMAP2,
  cell_type = factor(as.character(sp$sp_cell_type), levels = CELLTYPE_LEVELS),
  niche     = sp$sp_niche_f,
  mixing    = sp$niche_mixing
)
write_tab(cells, "04_panel_source_cells")

ct_n <- table(cells$cell_type)
ct_lab <- sprintf("%s (%d)", names(ct_n), as.integer(ct_n))

p_a <- ggplot(cells, aes(UMAP1, UMAP2, colour = cell_type)) +
  geom_point(size = 0.30, alpha = 0.85, stroke = 0) +
  scale_colour_manual(values = CT_COLORS, labels = ct_lab, name = NULL,
                      drop = FALSE) +
  guides(colour = guide_legend(ncol = 1, byrow = TRUE,
                               override.aes = list(size = 1.4, alpha = 1))) +
  coord_fixed() +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_pub_open() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", legend.text = element_text(size = 5),
        legend.key.height = unit(0.22, "cm"),
        legend.spacing.y = unit(0.04, "cm"))

niche_n <- table(cells$niche)
niche_lab <- sprintf("%s (%s%%)", niche_short(names(niche_n)),
                     formatC(100 * as.numeric(niche_n) / sum(niche_n),
                             format = "f", digits = 1))

p_c <- ggplot(cells, aes(x, y, colour = niche)) +
  geom_point(size = 0.62, alpha = 0.95, stroke = 0) +
  scale_colour_manual(values = NICHE_COLORS, labels = niche_lab, name = NULL,
                      drop = FALSE) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.4, alpha = 1))) +
  coord_fixed() + scale_y_reverse() +
  labs(x = NULL, y = NULL) +
  theme_pub_spatial_open() +
  theme(legend.position = "right", legend.text = element_text(size = 5.5),
        legend.key.height = unit(0.26, "cm"))

comp <- readRDS(file.path(RDS_DIR, "sp_03_niche_state.rds"))$composition
comp_df <- as.data.frame(as.table(as.matrix(comp)))
names(comp_df) <- c("cell_type", "niche", "fraction")
comp_df$niche <- factor(as.character(comp_df$niche), levels = NICHE_LEVELS)
comp_df$cell_type <- factor(as.character(comp_df$cell_type),
                            levels = CELLTYPE_LEVELS)
write_tab(comp_df, "04_niche_composition_long")

niche_n <- table(factor(as.character(sp$sp_niche), levels = NICHE_LEVELS))

size_df <- data.frame(
  niche = factor(names(niche_n), levels = NICHE_LEVELS),
  n = as.integer(niche_n)
)

p_d <- ggplot(comp_df, aes(niche, fraction, fill = cell_type)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.12) +
  # counts above 100%; "n" sits in the gap left of N1 (not across the axis)
  geom_text(
    data = size_df, aes(x = niche, y = 1.035, label = n),
    inherit.aes = FALSE, size = 1.9, colour = "grey15", vjust = 0
  ) +
  annotate(
    "text", x = 0.55, y = 1.035, label = "n",
    size = 1.9, colour = "grey15", hjust = 0.5, vjust = 0, fontface = "italic"
  ) +
  # L-axes drawn explicitly: y only to 100%, x along baseline
  annotate("segment", x = 0.45, xend = 0.45, y = 0, yend = 1,
           linewidth = 0.35, colour = "black", lineend = "square") +
  annotate("segment", x = 0.45, xend = 8.55, y = 0, yend = 0,
           linewidth = 0.35, colour = "black", lineend = "square") +
  scale_fill_manual(values = CT_COLORS_SOFT, name = NULL, drop = FALSE) +
  scale_x_discrete(
    labels = niche_short(NICHE_LEVELS),
    expand = expansion(add = c(0.85, 0.40))
  ) +
  scale_y_continuous(
    limits = c(0, 1.16), breaks = seq(0, 1, 0.25),
    expand = c(0, 0),
    labels = scales::percent_format(accuracy = 1)
  ) +
  coord_cartesian(ylim = c(0, 1.16), clip = "off") +
  guides(fill = guide_legend(
    ncol = 1, byrow = TRUE,
    keyheight = unit(0.28, "cm"),
    keywidth = unit(0.30, "cm")
  )) +
  labs(x = NULL, y = "Cell-type composition of niche") +
  theme_bw(base_size = BASE_SIZE) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.line = element_blank(),          # custom segments above
    axis.ticks = element_line(colour = "black", linewidth = 0.3),
    axis.ticks.length = unit(1.2, "pt"),
    axis.text = element_text(colour = "black", size = BASE_SIZE - 1),
    axis.text.x = element_text(size = 6.5),
    axis.title.y = element_text(size = 7, colour = "black"),
    legend.position = "right",
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.2),
    legend.key.height = unit(0.28, "cm"),
    legend.spacing.y = unit(0.05, "cm"),
    legend.margin = margin(l = 4),
    plot.margin = margin(12, 6, 6, 8)
  )

save_fig(p_d, "d_niche_size_composition", FIG_MAIN, 4.8, 4.6)

save_fig(p_a, "b_celltype_umap", FIG_MAIN, 5.2, 3.6)
save_fig(p_c, "c_niche_spatial", FIG_MAIN, 4.6, 3.8)
