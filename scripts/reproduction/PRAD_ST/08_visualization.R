# Regenerate the original individual panels. Figure 4i is written by 07_survival_analysis.R.
source("00_setup.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(grid)
})

if (!exists("niche_label")) {
  stop("Niche display labels are missing.")
}

SD <- function(name) {
  f <- file.path(PATHS$source_dat, paste0(name, ".csv"))
  if (!file.exists(f)) stop("missing source data: ", f, call. = FALSE)
  read.csv(f, check.names = FALSE)
}

load_cells <- function() {
  d <- SD("cells_with_niche")
  d$niche <- factor(niche_label(d$spatial_niche), levels = NICHE_LEVELS)
  d$cell_type <- factor(d$cell_type)
  d
}

PAL_CT <- NULL
celltype_palette <- function(x) {
  if (is.null(PAL_CT)) PAL_CT <<- pal_for(x, PAL_CELLTYPE)
  PAL_CT
}

CT_ABBR <- c(
  "Epithelial basal/progenitor"        = "Basal/prog.",
  "Epithelial luminal differentiating" = "Lum. diff.",
  "Malignant luminal"                  = "Malignant lum.",
  "Stromal Fibroblast"                 = "Fibroblast",
  "Mast / Myeloid"                     = "Mast/myeloid",
  "Macrophage / Monocyte"              = "Mac./mono.",
  "Mixed Inflammatory / Proliferative" = "Mixed infl./prolif.",
  "T cytotoxic"                        = "T cytotoxic")

ct_label <- function(x) {
  x <- as.character(x)
  unname(ifelse(x %in% names(CT_ABBR), CT_ABBR[x], x))
}

legend_inside <- function(x = 0.01, y = 0.01, size = BASE_SIZE - 2) {
  ggplot2::theme(
    legend.position      = "inside",
    legend.position.inside = c(x, y),
    legend.justification = c(0, 0),
    legend.background    = ggplot2::element_rect(fill = "white", colour = NA),
    legend.key           = ggplot2::element_blank(),
    legend.key.spacing.y = grid::unit(0, "mm"),
    legend.margin        = ggplot2::margin(0.5, 1, 0.5, 0.5),
    legend.text          = ggplot2::element_text(size = size))
}

SPATIAL_COORD <- list(
  ggplot2::scale_y_reverse(expand = ggplot2::expansion(mult = 0.01)),
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)),
  ggplot2::coord_fixed()
)

scale_bar <- function(d, len_um = 1000, lab = "1 mm", side = c("right", "left")) {
  side <- match.arg(side)
  x0 <- if (side == "left") min(d$x) + 0.04 * diff(range(d$x))
        else max(d$x) - 0.04 * diff(range(d$x)) - len_um
  y0 <- max(d$y) - 0.03 * diff(range(d$y))
  list(
    ggplot2::annotate("segment", x = x0, xend = x0 + len_um, y = y0, yend = y0,
                      linewidth = 0.6, colour = "black"),
    ggplot2::annotate("text", x = x0 + len_um / 2, y = y0, label = lab,
                      vjust = -0.6, size = (BASE_SIZE - 2) / .pt,
                      family = BASE_FAMILY)
  )
}

PT_SIZE <- 0.12

cat("[figures] common helpers loaded\n")


# Figure 4a_celltype_map
local({
d <- load_cells()
pal <- celltype_palette(d$cell_type)

names(pal) <- ct_label(names(pal))
levels(d$cell_type) <- ct_label(levels(d$cell_type))

p <- ggplot(d, aes(x, y, colour = cell_type)) +
  raster_pts(geom_point(size = PT_SIZE, stroke = 0, shape = 16)) +
  scale_colour_manual(values = pal, name = NULL) +
  SPATIAL_COORD +
  scale_bar(d) +
  guides(colour = guide_legend(override.aes = list(size = 1.0), ncol = 1,
                               keyheight = unit(2.3, "mm"),
                               keywidth = unit(2.3, "mm"))) +
  theme_spatial() +
  legend_inside() +
  labs(tag = "a")

save_fig(p, "fig4a_celltype_map", "main", width = 62, height = 122)

cat(sprintf("  %d cells, %d cell types\n", nrow(d), nlevels(d$cell_type)))
})

# Figure 4b_niche_map
local({
d <- load_cells()
st <- SD("niche_stats")
st$niche <- niche_label(st$niche)

lab <- setNames(sprintf("%s (%.1f%%)", st$niche, st$pct_cells), st$niche)
d$niche_lab <- factor(lab[as.character(d$niche)],
                      levels = lab[NICHE_LEVELS])

p <- ggplot(d, aes(x, y, colour = niche_lab)) +
  raster_pts(geom_point(size = PT_SIZE, stroke = 0, shape = 16)) +
  scale_colour_manual(values = setNames(PAL_NICHE_NAMED[NICHE_LEVELS],
                                        lab[NICHE_LEVELS]), name = NULL) +
  SPATIAL_COORD +
  scale_bar(d) +
  guides(colour = guide_legend(override.aes = list(size = 1.0), ncol = 1,
                               keyheight = unit(2.3, "mm"),
                               keywidth = unit(2.3, "mm"))) +
  theme_spatial() +
  legend_inside() +
  labs(tag = "b")

save_fig(p, "fig4b_niche_map", "main", width = 62, height = 122)

cat(sprintf("  %d niches, %.1f%% - %.1f%% of cells\n",
            nrow(st), min(st$pct_cells), max(st$pct_cells)))
})

# Figure 4c_marker_heatmap
local({
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

z <- SD("niche_marker_heatmap_zscore")
mk <- SD("niche_representative_markers")

m <- as.matrix(z[, -1])
rownames(m) <- z$gene
colnames(m) <- niche_label(colnames(m))
m <- m[, NICHE_LEVELS, drop = FALSE]

gene2niche <- setNames(niche_label(mk$niche), mk$gene)
row_grp <- factor(gene2niche[rownames(m)], levels = NICHE_LEVELS)
ord <- order(row_grp, -m[cbind(seq_len(nrow(m)),
                               match(as.character(row_grp), colnames(m)))])
m <- m[ord, , drop = FALSE]
row_grp <- row_grp[ord]

col_fun <- colorRamp2(seq(-2, 2, length.out = length(COL_DIVERGING)),
                      COL_DIVERGING)

ht <- Heatmap(
  m, name = "row z",
  col = col_fun,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = row_grp, row_title_rot = 0,
  row_title_gp = gpar(fontsize = BASE_SIZE - 1, fontfamily = BASE_FAMILY),
  row_names_gp = gpar(fontsize = BASE_SIZE - 2, fontfamily = BASE_FAMILY,
                      fontface = "italic"),
  column_names_gp = gpar(fontsize = BASE_SIZE - 1, fontfamily = BASE_FAMILY),
  column_names_rot = 45,
  row_gap = unit(0.5, "mm"),
  border = TRUE, border_gp = gpar(lwd = 0.4),
  rect_gp = gpar(col = "white", lwd = 0.3),
  top_annotation = HeatmapAnnotation(
    niche = colnames(m),
    col = list(niche = PAL_NICHE_NAMED[NICHE_LEVELS]),
    show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = unit(1.6, "mm")),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = BASE_SIZE - 1, fontfamily = BASE_FAMILY),
    labels_gp = gpar(fontsize = BASE_SIZE - 2, fontfamily = BASE_FAMILY),
    grid_width = unit(2.5, "mm"), legend_height = unit(12, "mm")))

draw_c <- function() {
  draw(ht, heatmap_legend_side = "right", merge_legend = TRUE,
       padding = unit(c(1, 1, 3, 1), "mm"))
  grid.text("c", x = unit(1.5, "mm"), y = unit(1, "npc") - unit(1.5, "mm"),
            just = c("left", "top"),
            gp = gpar(fontsize = BASE_SIZE + 3, fontface = "bold",
                      fontfamily = BASE_FAMILY))
}

save_fig(draw_c, "fig4c_marker_heatmap", "main", width = 62, height = 125)

cat(sprintf("  %d genes x %d niches\n", nrow(m), ncol(m)))
})

# Figure 4d_niche_size_composition
local({
suppressPackageStartupMessages({
  library(tidyr)
  library(scales)
})

prop <- SD("niche_celltype_proportion")
st   <- SD("niche_stats")

comp_df <- prop %>%
  pivot_longer(-niche, names_to = "cell_type", values_to = "fraction")
comp_df$niche <- niche_label(comp_df$niche)
comp_df$cell_type <- factor(ct_label(comp_df$cell_type),
                            levels = ct_label(colnames(prop)[-1]))

pal <- c(
  "CAF"               = "#8FB4D8",
  "Endothelial"       = "#F5B87A",
  "Basal/prog."       = "#E88B8D",
  "Lum. diff."        = "#8FCFC8",
  "Mac./mono."        = "#7EBF72",
  "Malignant lum."    = "#F0D06A",
  "Mast/myeloid"      = "#C9A0C4",
  "Mixed infl./prolif." = "#FFB0B8",
  "Neutrophil"        = "#C9A882",
  "Fibroblast"        = "#C8C2BC",
  "T cytotoxic"       = "#7EBDB8"
)
pal <- pal[levels(comp_df$cell_type)]

size_df <- data.frame(
  niche = niche_label(st$niche),
  n = as.integer(st$n_cells),
  stringsAsFactors = FALSE
)
size_df <- size_df[match(NICHE_LEVELS, as.character(size_df$niche)), ]

n_niche <- length(NICHE_LEVELS)

p <- ggplot(comp_df, aes(niche, fraction, fill = cell_type)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.12) +
  geom_text(
    data = size_df, aes(x = niche, y = 1.035, label = format(n, big.mark = ",")),
    inherit.aes = FALSE, size = 1.9, colour = "grey15", vjust = 0
  ) +
  annotate(
    "text", x = 0.55, y = 1.035, label = "n",
    size = 1.9, colour = "grey15", hjust = 0.5, vjust = 0, fontface = "italic"
  ) +
  annotate("segment", x = 0.45, xend = 0.45, y = 0, yend = 1,
           linewidth = 0.35, colour = "black", lineend = "square") +
  annotate("segment", x = 0.45, xend = n_niche + 0.55, y = 0, yend = 0,
           linewidth = 0.35, colour = "black", lineend = "square") +
  scale_fill_manual(values = pal, name = NULL, drop = FALSE) +
  scale_x_discrete(expand = expansion(add = c(0.85, 0.40))) +
  scale_y_continuous(
    limits = c(0, 1.16), breaks = seq(0, 1, 0.25),
    expand = c(0, 0),
    labels = percent_format(accuracy = 1)
  ) +
  coord_cartesian(ylim = c(0, 1.16), clip = "off") +
  guides(fill = guide_legend(
    ncol = 1, byrow = TRUE,
    keyheight = unit(0.28, "cm"),
    keywidth = unit(0.30, "cm")
  )) +
  labs(x = NULL, y = "Cell-type composition of niche", tag = "d") +
  theme_sci() +
  theme(
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_line(colour = "black", linewidth = 0.3),
    axis.ticks.length = unit(1.2, "pt"),
    axis.text.x = element_text(size = BASE_SIZE - 0.5),
    axis.title.y = element_text(size = BASE_SIZE, colour = "black"),
    legend.position = "right",
    legend.text = element_text(size = BASE_SIZE - 1.5),
    legend.key.height = unit(0.28, "cm"),
    legend.spacing.y = unit(0.05, "cm"),
    legend.margin = margin(l = 4),
    plot.margin = margin(12, 6, 6, 8)
  )

save_fig(p, "fig4d_niche_size_composition", "main", width = 122, height = 117)

cat(sprintf("  stacked composition: %d niches x %d cell types\n",
            n_niche, nlevels(comp_df$cell_type)))
})

# Figure 4e_composition_vs_transcriptome
local({
suppressPackageStartupMessages(library(ggrepel))

pp <- SD("niche_pairwise_similarity")
pp$A <- niche_label(pp$niche_A)
pp$B <- niche_label(pp$niche_B)
pp$pair <- paste(pp$A, pp$B, sep = " / ")

pp <- pp[order(-pp$composition_similarity), ]
pp$highlight <- seq_len(nrow(pp)) <= 3
top <- pp[1, ]

Y_FLOOR <- min(0, min(pp$transcriptional_similarity_centered)) - 0.30

de <- SD("S_niche_pair_DE_composition_matched")
sig_raw <- de$FDR < 0.05 & abs(de$avg_log2FC) > 0.25
sig_dm  <- de$FDR_depth_matched < 0.05 & abs(de$log2FC_depth_matched) > 0.25
n_de   <- sum(sig_raw, na.rm = TRUE)
n_de_m <- sum(sig_raw & sig_dm, na.rm = TRUE)

p <- ggplot(pp, aes(composition_similarity, transcriptional_similarity_centered)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25,
              colour = "grey60") +
  geom_point(aes(fill = highlight, size = highlight), shape = 21,
             stroke = 0.25, colour = "grey20") +
  geom_text_repel(data = subset(pp, highlight), aes(label = pair),
                  size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY,
                  min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.35, max.overlaps = Inf, seed = SEED) +
  scale_fill_manual(values = c(`FALSE` = "grey75", `TRUE` = "#D62728"),
                    guide = "none") +
  scale_size_manual(values = c(`FALSE` = 1.3, `TRUE` = 2.1), guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(Y_FLOOR, 1)) +
  labs(x = "cell-type composition similarity (Jaccard)",
       y = "transcriptional similarity\n(gene-centred pseudobulk r)",
       tag = "e") +
  theme_sci() +
  theme(plot.margin = margin(2, 3, 2, 2))

p <- p + annotate("text", x = 0.17, y = Y_FLOOR + 0.02,
                  hjust = 0, vjust = 0, size = (BASE_SIZE - 2.5) / .pt,
                  family = BASE_FAMILY, colour = "grey25",
                  label = sprintf(paste0("%s\ncomposition Jaccard %.3f, neighbourhood cosine %.4f\n",
                                         "yet %s genes differ (FDR < 0.05, |log2FC| > 0.25);\n",
                                         "%s remain significant after depth matching"),
                                  top$pair, top$composition_similarity,
                                  top$neighborhood_similarity,
                                  format(n_de, big.mark = ","),
                                  format(n_de_m, big.mark = ",")))

save_fig(p, "fig4e_composition_vs_transcriptome", "main", width = 85, height = 62)

cat(sprintf("  %d pairs; most composition-similar: %s (Jaccard %.3f), %d DE genes\n",
            nrow(pp), top$pair, top$composition_similarity, n_de))
})

# Figure 4f_volcano_tumour_pair
local({
suppressPackageStartupMessages(library(ggrepel))

FC_CUT  <- 0.25
FDR_CUT <- 0.05
N_LABEL <- 8L

de <- SD("S_niche_pair_DE_composition_matched")
stopifnot(nrow(de) > 0, length(unique(de$niche_A)) == 1)

nA <- as.character(niche_label(de$niche_A[1]))   # positive log2FC
nB <- as.character(niche_label(de$niche_B[1]))   # negative log2FC

pos <- de$FDR[de$FDR > 0]
CAP <- -log10(min(pos, na.rm = TRUE))
de$y <- pmin(-log10(de$FDR), CAP)
de$y[de$FDR == 0] <- CAP
de$capped <- de$FDR == 0

de$sig_raw <- de$FDR < FDR_CUT & abs(de$avg_log2FC) > FC_CUT
de$sig_dm  <- de$FDR_depth_matched < FDR_CUT &
              abs(de$log2FC_depth_matched) > FC_CUT
de$class <- ifelse(!de$sig_raw, "n.s.",
            ifelse(!de$sig_dm, "depth-sensitive",
            ifelse(de$avg_log2FC > 0, nA, nB)))
de$class <- factor(de$class, levels = c(nA, nB, "depth-sensitive", "n.s."))

cols <- c(setNames(c(PAL_NICHE_NAMED[[nA]], PAL_NICHE_NAMED[[nB]]), c(nA, nB)),
          "depth-sensitive" = "grey55", "n.s." = "grey82")

lab <- de %>%
  filter(class %in% c(nA, nB)) %>%
  group_by(class) %>%
  slice_max(abs(avg_log2FC), n = N_LABEL, with_ties = FALSE) %>%
  ungroup()

n_up   <- sum(de$class == nA)
n_down <- sum(de$class == nB)

p <- ggplot(de, aes(avg_log2FC, y)) +
  geom_hline(yintercept = -log10(FDR_CUT), linetype = "22",
             linewidth = 0.2, colour = "grey60") +
  geom_vline(xintercept = c(-FC_CUT, FC_CUT), linetype = "22",
             linewidth = 0.2, colour = "grey60") +
  geom_point(aes(colour = class, size = class, shape = capped),
             stroke = 0, alpha = 0.85) +
  geom_point(data = lab, shape = 21, size = 1.2, stroke = 0.3,
             fill = NA, colour = "grey15") +
  geom_text_repel(data = lab, aes(label = gene), size = (BASE_SIZE - 2.5) / .pt,
                  family = BASE_FAMILY, fontface = "italic",
                  min.segment.length = 0, segment.size = 0.15,
                  segment.colour = "grey50", box.padding = 0.2,
                  max.overlaps = Inf, seed = SEED) +
  scale_colour_manual(values = cols, name = NULL,
                      labels = c(sprintf("%s (%d)", nA, n_up),
                                 sprintf("%s (%d)", nB, n_down),
                                 "depth-sensitive", "n.s.")) +
  scale_size_manual(values = c(0.55, 0.55, 0.4, 0.3), guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  guides(colour = guide_legend(override.aes = list(size = 1.1, alpha = 1),
                               nrow = 1)) +
  labs(x = sprintf("log2 fold change  (%s / %s)", nA, nB),
       y = expression(-log[10]~FDR), tag = "f",
       caption = sprintf(paste0("triangles: %d genes whose FDR underflows to 0, ",
                                "drawn at the cap (%.0f)"), sum(de$FDR == 0), CAP)) +
  theme_sci() +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.margin = margin(-2, 0, 0, 0),
        legend.text = element_text(size = BASE_SIZE - 1),
        legend.key.spacing.x = unit(1, "mm"),
        plot.caption = element_text(size = BASE_SIZE - 2.5, colour = "grey40",
                                    hjust = 1, margin = margin(0, 0, 0, 0)))

save_fig(p, "fig4f_volcano_tumour_pair", "main", width = 88, height = 74)

cat(sprintf("  %s vs %s: %d + %d genes pass both filters; %d depth-sensitive; %d capped\n",
            nA, nB, n_up, n_down, sum(de$class == "depth-sensitive"),
            sum(de$capped)))
})

# Figure 4g_functional_heatmap
local({
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

gs  <- SD("niche_gsva_scores")
cov <- SD("S_functional_program_coverage")
kw  <- SD("S_functional_kruskal")

m <- as.matrix(gs[, -1])
rownames(m) <- gs$program
colnames(m) <- as.character(niche_label(colnames(m)))
m <- m[, NICHE_LEVELS, drop = FALSE]

ord <- hclust(dist(m))$order
m <- m[ord, , drop = FALSE]

cov <- cov[match(rownames(m), cov$program), ]
kw  <- kw[match(rownames(m), kw$program), ]
stopifnot(!any(is.na(cov$coverage)), !any(is.na(kw$epsilon_squared)))

LIM <- max(abs(m))
col_fun <- colorRamp2(seq(-LIM, LIM, length.out = length(COL_DIVERGING)),
                      COL_DIVERGING)

row_lab <- sprintf("%s  (%d/%d)", rownames(m), cov$n_measured, cov$n_curated)

left <- rowAnnotation(
  coverage = anno_barplot(
    cov$coverage, ylim = c(0, 1), border = FALSE,
    gp = gpar(fill = "grey70", col = NA),
    axis_param = list(at = c(0, 0.5, 1), labels = c("0", "", "1"),
                      gp = gpar(fontsize = BASE_SIZE - 3,
                                fontfamily = BASE_FAMILY)),
    width = unit(7, "mm")),
  annotation_name_gp = gpar(fontsize = BASE_SIZE - 2,
                            fontfamily = BASE_FAMILY),
  annotation_name_rot = 0, annotation_name_side = "top")

ht <- Heatmap(
  m, name = "GSVA",
  col = col_fun,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_labels = row_lab,
  row_names_gp = gpar(fontsize = BASE_SIZE - 1, fontfamily = BASE_FAMILY),
  column_names_gp = gpar(fontsize = BASE_SIZE - 1, fontfamily = BASE_FAMILY),
  column_names_rot = 45,
  border = TRUE, border_gp = gpar(lwd = 0.4),
  rect_gp = gpar(col = "white", lwd = 0.4),
  left_annotation = left,
  top_annotation = HeatmapAnnotation(
    niche = colnames(m),
    col = list(niche = PAL_NICHE_NAMED[NICHE_LEVELS]),
    show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = unit(1.6, "mm")),
  heatmap_legend_param = list(
    title = "GSVA score",
    title_gp = gpar(fontsize = BASE_SIZE - 1, fontfamily = BASE_FAMILY),
    labels_gp = gpar(fontsize = BASE_SIZE - 2, fontfamily = BASE_FAMILY),
    grid_width = unit(2.5, "mm"), legend_height = unit(14, "mm")))

draw_g <- function() {
  draw(ht, heatmap_legend_side = "right", merge_legend = TRUE,
       padding = unit(c(1, 1, 6, 1), "mm"))
  grid.text("g", x = unit(1.5, "mm"), y = unit(1, "npc") - unit(1.5, "mm"),
            just = c("left", "top"),
            gp = gpar(fontsize = BASE_SIZE + 3, fontface = "bold",
                      fontfamily = BASE_FAMILY))
}

save_fig(draw_g, "fig4g_functional_heatmap", "main", width = 95, height = 80)

cat(sprintf("  %d programs x %d niches; coverage %.0f%%-%.0f%%; all Kruskal FDR < %.3g\n",
            nrow(m), ncol(m), 100 * min(cov$coverage), 100 * max(cov$coverage),
            max(kw$FDR, na.rm = TRUE) + 1e-300))
})

# Figure 4h_niche_network
local({
suppressPackageStartupMessages(library(scales))

nd <- SD("niche_interaction_network_nodes")
adj_df <- SD("niche_adjacency_matrix")
rownames(adj_df) <- adj_df$niche
adj <- as.matrix(adj_df[, setdiff(colnames(adj_df), "niche"), drop = FALSE])
storage.mode(adj) <- "numeric"

ord <- paste0("Niche_", 1:8)
ord <- intersect(ord, rownames(adj))
adj <- adj[ord, ord, drop = FALSE]

idx <- which(upper.tri(adj), arr.ind = TRUE)
edge_df <- data.frame(
  from = ord[idx[, "row"]],
  to   = ord[idx[, "col"]],
  weight = as.numeric(adj[idx] + t(adj)[idx]),
  stringsAsFactors = FALSE
)
edge_df <- edge_df[edge_df$weight > 0, , drop = FALSE]

w_cut <- as.numeric(stats::quantile(edge_df$weight, 0.25))
n_drop <- sum(edge_df$weight < w_cut)
edge_df <- edge_df[edge_df$weight >= w_cut, , drop = FALSE]
edge_df$A <- niche_label(edge_df$from)
edge_df$B <- niche_label(edge_df$to)

nd$niche <- niche_label(nd$niche)
nd <- nd[match(NICHE_LEVELS, as.character(nd$niche)), , drop = FALSE]
nd$niche <- factor(as.character(nd$niche), levels = NICHE_LEVELS)

n <- length(NICHE_LEVELS)
ang <- seq(pi / 2, by = -2 * pi / n, length.out = n)
names(ang) <- NICHE_LEVELS
R <- 1
nd$x <- R * cos(ang[as.character(nd$niche)])
nd$y <- R * sin(ang[as.character(nd$niche)])
nd$ang <- unname(ang[as.character(nd$niche)])
lab_r <- 1.22
nd$lx <- lab_r * cos(nd$ang)
nd$ly <- lab_r * sin(nd$ang)
nd$hj <- ifelse(cos(nd$ang) >  0.2, 0, ifelse(cos(nd$ang) < -0.2, 1, 0.5))
nd$vj <- ifelse(abs(cos(nd$ang)) > 0.35, 0.5, ifelse(sin(nd$ang) > 0, 0, 1))

edge_df$x    <- nd$x[match(as.character(edge_df$A), as.character(nd$niche))]
edge_df$y    <- nd$y[match(as.character(edge_df$A), as.character(nd$niche))]
edge_df$xend <- nd$x[match(as.character(edge_df$B), as.character(nd$niche))]
edge_df$yend <- nd$y[match(as.character(edge_df$B), as.character(nd$niche))]

bezier_chord <- function(x0, y0, x1, y1, n = 48, pull = 0.55) {
  mx <- (x0 + x1) / 2; my <- (y0 + y1) / 2
  cx <- pull * mx; cy <- pull * my
  t <- seq(0, 1, length.out = n)
  data.frame(
    x = (1 - t)^2 * x0 + 2 * (1 - t) * t * cx + t^2 * x1,
    y = (1 - t)^2 * y0 + 2 * (1 - t) * t * cy + t^2 * y1
  )
}
edge_df <- edge_df[order(edge_df$weight), , drop = FALSE]
edge_df$w_sqrt <- sqrt(edge_df$weight)
edge_df$eid <- seq_len(nrow(edge_df))
path_df <- do.call(rbind, lapply(seq_len(nrow(edge_df)), function(i) {
  d <- bezier_chord(edge_df$x[i], edge_df$y[i],
                    edge_df$xend[i], edge_df$yend[i])
  d$eid <- edge_df$eid[i]
  d$weight <- edge_df$weight[i]
  d$w_sqrt <- edge_df$w_sqrt[i]
  d
}))

EDGE_COLS <- c("#DEEBF7", "#9ECAE1", "#FEE090", "#FDAE61", "#F46D43", "#A50026")
SIZE_BREAKS <- c(5000, 25000, 50000)
SIZE_LABS   <- c("5k", "25k", "50k")
col_breaks <- c(10000, 30000, 50000, 70000)
col_breaks <- col_breaks[col_breaks <= max(edge_df$weight) * 1.05]

p <- ggplot() +
  annotate("path",
           x = R * cos(seq(0, 2 * pi, length.out = 160)),
           y = R * sin(seq(0, 2 * pi, length.out = 160)),
           colour = "grey92", linewidth = 0.4) +
  geom_path(
    data = path_df,
    aes(x, y, group = eid, colour = weight,
        linewidth = w_sqrt, alpha = w_sqrt),
    lineend = "round", linejoin = "round"
  ) +
  geom_point(
    data = nd,
    aes(x, y, size = n_cells, fill = niche),
    shape = 21, colour = "white", stroke = 1.05
  ) +
  geom_text(
    data = nd,
    aes(lx, ly, label = niche, hjust = hj, vjust = vj),
    size = (BASE_SIZE + 0.5) / .pt,
    family = BASE_FAMILY, fontface = "bold",
    colour = "grey10"
  ) +
  scale_fill_manual(values = PAL_NICHE_NAMED[NICHE_LEVELS], guide = "none") +
  scale_colour_gradientn(
    colours = EDGE_COLS,
    name = "Contacts",
    breaks = col_breaks,
    labels = function(x) paste0(round(x / 1000), "k"),
    limits = c(0, max(edge_df$weight) * 1.02)
  ) +
  scale_linewidth_continuous(range = c(0.35, 2.6), guide = "none") +
  scale_alpha_continuous(range = c(0.22, 0.95), guide = "none") +
  scale_size_area(
    max_size = 11.5, name = "Cells",
    breaks = SIZE_BREAKS, labels = SIZE_LABS
  ) +
  coord_equal(clip = "off", xlim = c(-1.38, 1.38), ylim = c(-1.38, 1.38)) +
  guides(
    colour = guide_colourbar(
      order = 1,
      barwidth = unit(28, "mm"),
      barheight = unit(2.0, "mm"),
      ticks.colour = "grey35",
      frame.colour = "grey45",
      title.position = "left",
      title.vjust = 0.85,
      direction = "horizontal"
    ),
    size = guide_legend(
      order = 2,
      override.aes = list(fill = "grey65", colour = "white", stroke = 0.7,
                          alpha = 1),
      title.position = "left",
      title.vjust = 0.5,
      direction = "horizontal",
      nrow = 1,
      label.position = "bottom"
    )
  ) +
  theme_void(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.justification = "center",
    legend.box.just = "center",
    legend.title = element_text(size = BASE_SIZE - 0.5, face = "bold",
                                colour = "grey15"),
    legend.text = element_text(size = BASE_SIZE - 1.5, colour = "grey25"),
    legend.spacing.x = unit(5, "mm"),
    legend.box.spacing = unit(1.5, "mm"),
    legend.margin = margin(0, 1, 0, 1),
    plot.tag = element_text(face = "bold", size = BASE_SIZE + 3,
                            colour = "black", hjust = 0, vjust = 1),
    plot.tag.position = c(0.01, 0.99),
    plot.margin = margin(1, 2, 1, 2)
  ) +
  labs(tag = "h")

save_fig(p, "fig4h_niche_network", "main", width = 84, height = 78)

cat(sprintf(
  "  SCI niche network: %d niches, %d chords (dropped %d weak; cut ≥ %s)\n",
  nrow(nd), nrow(edge_df), n_drop,
  format(round(w_cut), big.mark = ",")
))
})

# figS1_qc
local({
suppressPackageStartupMessages(library(patchwork))

qc   <- SD("cells_qc")
summ <- SD("S_qc_summary")
filt <- SD("S_qc_filter_criteria")
prob <- SD("S_qc_probe_classes")
byct <- SD("S_qc_by_celltype")

gv <- function(k) summ$value[summ$item == k]

thr_count <- as.numeric(sub(".*< ", "", filt$criterion[1]))
thr_feat  <- as.numeric(sub(".*< ", "", filt$criterion[2]))
thr_hi    <- as.numeric(sub(".*> ([0-9.]+).*", "\\1", filt$criterion[3]))

pa <- ggplot(qc, aes(nCount)) +
  geom_histogram(bins = 80, fill = "grey70", colour = NA) +
  geom_vline(xintercept = c(thr_count, thr_hi), linetype = "22",
             linewidth = 0.3, colour = "#B2182B") +
  scale_x_log10() +
  annotate("text", x = thr_count, y = Inf, vjust = 1.4, hjust = -0.1,
           size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY,
           colour = "#B2182B", label = sprintf("< %g", thr_count)) +
  annotate("text", x = thr_hi, y = Inf, vjust = 1.4, hjust = 1.1,
           size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY,
           colour = "#B2182B", label = sprintf("> %g", thr_hi)) +
  labs(x = "transcripts per cell (log10)", y = "cells", tag = "a") +
  theme_sci()

pb <- ggplot(qc, aes(nFeature)) +
  geom_histogram(bins = 80, fill = "grey70", colour = NA) +
  geom_vline(xintercept = thr_feat, linetype = "22",
             linewidth = 0.3, colour = "#B2182B") +
  scale_x_log10() +
  labs(x = "genes per cell (log10)", y = "cells", tag = "b") +
  theme_sci()

prob <- prob[prob$n_features > 0, ]
prob$probe_class <- factor(prob$probe_class,
                           levels = prob$probe_class[order(prob$n_features)])
pc <- ggplot(prob, aes(n_features, probe_class)) +
  geom_col(fill = c("grey70")[1], width = 0.7) +
  geom_text(aes(label = format(n_features, big.mark = ",")),
            hjust = -0.15, size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  scale_y_discrete(labels = function(x) gsub("_", " ", x)) +
  labs(x = "features in the h5ad", y = NULL, tag = "c",
       subtitle = sprintf("%s real genes used as the enrichment background",
                          format(as.numeric(gv("n_features_genes")), big.mark = ","))) +
  theme_sci() +
  theme(plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"))

byct <- byct[order(byct$median_counts), ]
byct$cell_type <- factor(ct_label(byct$cell_type),
                         levels = ct_label(byct$cell_type))
pd <- ggplot(byct, aes(median_counts, cell_type)) +
  geom_segment(aes(x = 0, xend = median_counts, yend = cell_type),
               linewidth = 0.3, colour = "grey75") +
  geom_point(aes(size = n_cells), shape = 21, fill = "#4E79A7",
             colour = "grey20", stroke = 0.25) +
  scale_size_area(max_size = 3.2, name = "cells",
                  breaks = c(5000, 25000, 70000),
                  labels = c("5k", "25k", "70k")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "median transcripts per cell", y = NULL, tag = "d") +
  theme_sci() +
  theme(legend.position = "right")

cap <- as.numeric(quantile(qc$nCount, 0.99))
qc$depth <- pmin(qc$nCount, cap)
pe <- ggplot(qc, aes(x, y, colour = depth)) +
  raster_pts(geom_point(size = PT_SIZE, shape = 16)) +
  scale_colour_gradientn(colours = COL_SEQUENTIAL,
                         name = sprintf("transcripts\n(capped %.0f)", cap)) +
  SPATIAL_COORD + scale_bar(qc) +
  theme_spatial() + legend_inside() + labs(tag = "e")

save_fig(pa, "figS1a_transcripts_per_cell", "supp", width = 70, height = 55)
save_fig(pb, "figS1b_genes_per_cell", "supp", width = 70, height = 55)
save_fig(pc, "figS1c_probe_classes", "supp", width = 85, height = 55)
save_fig(pd, "figS1d_depth_by_celltype", "supp", width = 85, height = 70)
save_fig(pe, "figS1e_spatial_depth", "supp", width = 70, height = 120)

cat(sprintf("  QC: %s raw -> %s cells (%s%% removed); %s real genes of %s features\n",
            format(as.numeric(gv("n_cells_raw")), big.mark = ","),
            format(as.numeric(gv("n_cells_qc")), big.mark = ","),
            gv("pct_cells_removed"),
            format(as.numeric(gv("n_features_genes")), big.mark = ","),
            format(as.numeric(gv("n_features_raw")), big.mark = ",")))
})

# figS2_celltype_atlas
local({
suppressPackageStartupMessages({
  library(patchwork)
  library(tidyr)
})

um  <- SD("umap_celltype")
cmp <- SD("celltype_composition")

pal <- celltype_palette(sort(unique(um$cell_type)))
names(pal) <- ct_label(names(pal))
um$cell_type <- ct_label(um$cell_type)

pa <- ggplot(um, aes(UMAP_1, UMAP_2, colour = cell_type)) +
  raster_pts(geom_point(size = 0.08, shape = 16, alpha = 0.6)) +
  scale_colour_manual(values = pal, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.1, alpha = 1),
                               ncol = 1, keyheight = unit(2.4, "mm"))) +
  coord_fixed() +
  labs(x = "UMAP 1", y = "UMAP 2", tag = "a") +
  theme_sci() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        legend.text = element_text(size = BASE_SIZE - 1),
        legend.key.spacing.y = unit(0, "mm"))

cmp <- cmp[order(cmp$n_cells), ]
cmp$lab <- factor(ct_label(cmp$cell_type), levels = ct_label(cmp$cell_type))
pb <- ggplot(cmp, aes(pct, lab, fill = lab)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf("%.1f%%  (%s)", pct,
                                format(n_cells, big.mark = ","))),
            hjust = -0.06, size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.38))) +
  labs(x = "% of QC-passing cells", y = NULL, tag = "b") +
  theme_sci()


save_fig(pa, "figS1_celltype_umap", "supp", width = 110, height = 95)
save_fig(pb, "figS1_celltype_abundance", "supp", width = 85, height = 95)
})

# K-selection diagnostic plots
local({
suppressPackageStartupMessages({
  library(patchwork)
  library(tidyr)
})

K_CHOSEN <- 8L

ks <- SD("S_msgd_k_scan")
sz <- SD("S_msgd_k_niche_sizes")
ag <- SD("S_msgd_k_adjacent_agreement")

METRICS <- c(silhouette = "silhouette",
             calinski_harabasz = "Calinski-Harabasz",
             davies_bouldin = "Davies-Bouldin (lower better)",
             spatial_coherence = "spatial coherence",
             transcript_distinctness = "transcriptional distinctness",
             mean_confidence = "mean niche confidence",
             ARI_vs_region = "ARI vs pathology regions")

long <- ks %>%
  select(K, all_of(names(METRICS))) %>%
  pivot_longer(-K, names_to = "metric", values_to = "value")
long$metric <- factor(METRICS[long$metric], levels = METRICS)

pa <- ggplot(long, aes(K, value)) +
  geom_line(linewidth = 0.35, colour = "grey45") +
  geom_point(size = 0.7, colour = "grey30") +
  geom_point(data = subset(long, K == K_CHOSEN), size = 1.5,
             shape = 21, fill = "#D62728", colour = "grey15", stroke = 0.3) +
  facet_wrap(~ metric, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = ks$K) +
  labs(x = "number of niches K", y = NULL, tag = "a") +
  theme_sci() +
  theme(strip.text = element_text(size = BASE_SIZE - 1),
        axis.text = element_text(size = BASE_SIZE - 2))

ks$chosen <- ks$K == K_CHOSEN
pb <- ggplot(ks, aes(K, composite_score)) +
  annotate("rect", xmin = 7.5, xmax = 12.5, ymin = -Inf, ymax = Inf,
           fill = "#D62728", alpha = 0.06) +
  geom_line(linewidth = 0.35, colour = "grey45") +
  geom_point(aes(fill = chosen), shape = 21, size = 1.6, stroke = 0.3,
             colour = "grey15") +
  scale_fill_manual(values = c(`FALSE` = "grey80", `TRUE` = "#D62728"),
                    guide = "none") +
  scale_x_continuous(breaks = ks$K) +
  annotate("text", x = 10, y = Inf, vjust = 1.5,
           size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY,
           colour = "#B2182B", label = "candidate range") +
  labs(x = "number of niches K", y = "composite score", tag = "b") +
  theme_sci()

sz$chosen <- sz$K == K_CHOSEN
pc <- ggplot(sz, aes(factor(K), 100 * frac)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = 0.3,
             colour = "#B2182B") +
  geom_point(aes(colour = chosen), size = 0.8, alpha = 0.85,
             position = position_jitter(width = 0.12, height = 0, seed = SEED)) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#D62728"),
                      guide = "none") +
  scale_y_log10() +
  annotate("text", x = 0.6, y = 1, vjust = -0.5, hjust = 0,
           size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY,
           colour = "#B2182B", label = "1% of cells") +
  labs(x = "number of niches K", y = "niche size (% of cells, log)", tag = "c") +
  theme_sci()

ag$lab <- sprintf("%d→%d", ag$K1, ag$K2)
ag$lab <- factor(ag$lab, levels = ag$lab)
agl <- pivot_longer(ag[, c("lab", "ARI", "NMI")], -lab,
                    names_to = "index", values_to = "value")
pd <- ggplot(agl, aes(lab, value, colour = index, group = index)) +
  geom_line(linewidth = 0.35) +
  geom_point(size = 0.8) +
  scale_colour_manual(values = c(ARI = "#4E79A7", NMI = "#F28E2B"), name = NULL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "adjacent K", y = "agreement with K+1", tag = "d") +
  theme_sci() +
  theme(legend.position = "inside", legend.position.inside = c(0.88, 0.18),
        legend.key.spacing.y = unit(0, "mm"),
        axis.text.x = element_text(angle = 45, hjust = 1))

save_fig(pa, "k_selection_metrics", "supp", width = 170, height = 85)
save_fig(pb, "k_selection_composite_score", "supp", width = 70, height = 55)
save_fig(pc, "k_selection_niche_sizes", "supp", width = 70, height = 55)
save_fig(pd, "k_selection_adjacent_agreement", "supp", width = 70, height = 55)

best <- ks$K[which.max(ks$composite_score)]
cat(sprintf("  best composite at K = %d (%.3f); chosen K = %d (%.3f); gap %.3f\n",
            best, max(ks$composite_score), K_CHOSEN,
            ks$composite_score[ks$K == K_CHOSEN],
            max(ks$composite_score) - ks$composite_score[ks$K == K_CHOSEN]))
})

# Supplementary GO biological process
local({
suppressPackageStartupMessages({
  library(patchwork)
  library(tidyr)
})

TOP_N   <- 5L
MAX_CHR <- 46L

prep <- function(df) {
  df$lab <- factor(niche_label(df$niche), levels = NICHE_LEVELS)
  df$gene_ratio <- vapply(strsplit(df$GeneRatio, "/"), function(z)
    as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
  df$bg_size <- vapply(strsplit(df$BgRatio, "/"), function(z)
    as.numeric(z[2]), numeric(1))
  df %>% group_by(lab) %>% slice_min(p.adjust, n = TOP_N, with_ties = FALSE) %>%
    ungroup()
}

dotplot <- function(top, tag, title) {
  top <- top %>% arrange(lab, p.adjust)
  top$Description <- ifelse(nchar(top$Description) > MAX_CHR,
                            paste0(substr(top$Description, 1, MAX_CHR - 1), "…"),
                            top$Description)
  top <- top[!duplicated(top$Description), ]
  top$Description <- factor(top$Description, levels = rev(top$Description))

  ggplot(top, aes(lab, Description)) +
    geom_point(aes(size = gene_ratio, colour = -log10(p.adjust))) +
    scale_colour_gradientn(colours = COL_SEQUENTIAL,
                           name = expression(-log[10]~italic(q))) +
    scale_size_area(max_size = 3, name = "gene ratio") +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, tag = tag, title = title) +
    theme_sci() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = BASE_SIZE - 2),
          plot.title = element_text(size = BASE_SIZE, colour = "grey25"))
}

go  <- prep(SD("S_niche_GO_BP"))

pa <- dotplot(go, "a", sprintf("GO biological process (background: %d mapped panel genes)", unique(go$bg_size)[1]))
save_fig(pa, "figS2_GO_BP", "supp", width = 110, height = 130)
})

# Supplementary functional program validation
local({
suppressPackageStartupMessages({
  library(patchwork)
  library(tidyr)
})

SPATIAL_PROGRAMS <- c("AR signaling", "Fibroblast / ECM",
                      "Neutrophil", "Hypoxia")

cd  <- SD("S_functional_cliffs_delta")
kw  <- SD("S_functional_kruskal")
cov <- SD("S_functional_program_coverage")
gs  <- SD("niche_gsva_scores")
mz  <- SD("niche_module_score_zscore")

cd$lab <- factor(niche_label(cd$niche), levels = NICHE_LEVELS)

peak <- cd %>% group_by(program) %>%
  slice_max(cliffs_delta, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(rank = as.integer(lab)) %>%
  arrange(rank, -cliffs_delta)
cd$program <- factor(cd$program, levels = rev(peak$program))

LIM <- max(abs(cd$cliffs_delta))

pa <- ggplot(cd, aes(lab, program, fill = cliffs_delta)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradientn(colours = COL_DIVERGING, limits = c(-LIM, LIM),
                       name = "Cliff's delta\n(niche vs rest)") +
  scale_x_discrete(expand = c(0, 0), position = "top") +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, tag = "a") +
  theme_sci() +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0),
        panel.border = element_blank(), axis.ticks = element_blank(),
        legend.key.width = unit(2.5, "mm"),
        legend.key.height = unit(9, "mm"))

kw$program <- factor(kw$program, levels = levels(cd$program))
kw <- kw[!is.na(kw$program), ]
kw <- left_join(kw, cov[, c("program", "coverage")], by = "program")

pb <- ggplot(kw, aes(epsilon_squared, program)) +
  geom_col(aes(fill = coverage), width = 0.72) +
  scale_fill_gradient(low = "grey85", high = "grey35",
                      limits = c(0, 1), name = "panel\ncoverage") +
  scale_x_continuous(breaks = c(0, 0.2, 0.4),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(x = expression("Kruskal-Wallis "*epsilon^2), y = NULL, tag = "b") +
  theme_sci() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.key.width = unit(2.5, "mm"),
        legend.key.height = unit(6, "mm"))


long_gs <- gs %>% pivot_longer(-program, names_to = "niche", values_to = "gsva")
long_mz <- mz %>% pivot_longer(-niche, names_to = "program", values_to = "mz")
cmp <- inner_join(long_gs, long_mz, by = c("program", "niche"))
cmp$lab <- factor(niche_label(cmp$niche), levels = NICHE_LEVELS)
rho <- cor(cmp$gsva, cmp$mz, method = "spearman")

pc <- ggplot(cmp, aes(gsva, mz, colour = lab)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") +
  geom_point(size = 0.7, stroke = 0) +
  scale_colour_manual(values = PAL_NICHE_NAMED[NICHE_LEVELS], name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.6), ncol = 1)) +
  labs(x = "pseudobulk GSVA score (Figure 4g)",
       y = "mean per-cell module score (z)", tag = "c",
       subtitle = sprintf("Spearman rho = %.3f (n = %d program x niche)",
                          rho, nrow(cmp))) +
  theme_sci() +
  theme(legend.position = "right", legend.key.height = unit(2.6, "mm"),
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"))


save_fig(pa, "figS2_functional_cliffs_delta", "supp", width = 95, height = 85)
save_fig(pb, "figS2_functional_kruskal", "supp", width = 55, height = 85)
save_fig(pc, "figS2_GSVA_vs_module", "supp", width = 95, height = 85)
})

writeLines(capture.output(sessionInfo()), file.path(PATHS$source_dat, "sessionInfo.txt"))
