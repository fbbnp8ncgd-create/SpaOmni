# Shared paths, plotting settings and helpers.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(Matrix)
})

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a

PROJ <- normalizePath(Sys.getenv("TNBC_PROJ", unset = getwd()), mustWork = TRUE)
INPUT_DIR <- Sys.getenv("TNBC_DATA_DIR", unset = file.path(PROJ, "input"))
DATA_DIR <- file.path(INPUT_DIR, "sample4")
H5AD <- file.path(INPUT_DIR, "tnbc.h5ad")
CLIN_CSV <- file.path(INPUT_DIR, "covariate_rsf_data.csv")
PKG_DIR <- Sys.getenv("SPAOMNI_PKG", unset = file.path(PROJ, "SpaOmni"))

RES_DIR <- file.path(PROJ, "results_sample4")
TAB_DIR <- file.path(RES_DIR, "tables")
RDS_DIR <- file.path(RES_DIR, "rds")
FIG_MAIN <- file.path(PROJ, "figures_main")
FIG_SUPP <- file.path(PROJ, "figures_supplementary")
SURV <- file.path(RES_DIR, "survival")
TABLES <- file.path(SURV, "tables")
for (d in c(TAB_DIR, RDS_DIR, FIG_MAIN, FIG_SUPP, TABLES)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (file.exists(file.path(PKG_DIR, "DESCRIPTION"))) {
  suppressPackageStartupMessages(pkgload::load_all(PKG_DIR, quiet = TRUE,
                                                  export_all = FALSE))
} else {
  suppressPackageStartupMessages(library(SpaOmni))
}
version <- if (file.exists(file.path(PKG_DIR, "DESCRIPTION"))) {
  read.dcf(file.path(PKG_DIR, "DESCRIPTION"), fields = "Version")[1, 1]
} else as.character(utils::packageVersion("SpaOmni"))
if (version != "1.0.0") stop("Use SpaOmni v1.0.0.")

SEED <- 42
options(SpaOmni.verbose = FALSE, SpaOmni.seed = SEED, stringsAsFactors = FALSE)
set.seed(SEED)

ASSAY   <- "Protein"
CT_COL  <- "sp_cell_type"   # published fine annotation (all_group_name)
NICHE_K <- 6L
CCX_GRAPH <- "delaunay"
CCX_PRUNE <- 0.95
CCX_WEIGHTS <- c(0.4, 0.4, 0.2)

# The package accepts an absolute edge-length threshold, not a quantile.
ccx_max_dist <- function(coords) {
  if (!requireNamespace("deldir", quietly = TRUE) ||
      requireNamespace("geometry", quietly = TRUE)) {
    stop("Use the original deldir backend (geometry must be unavailable).")
  }
  edges <- SpaOmni:::.ccx_delaunay_edges(coords)
  stopifnot(!is.null(edges), nrow(edges) > 0L)
  d <- sqrt(rowSums((coords[edges[, 1], , drop = FALSE] -
                     coords[edges[, 2], , drop = FALSE])^2))
  as.numeric(stats::quantile(d, probs = CCX_PRUNE))
}

define_ccx <- function(obj, K, seed) {
  coords <- as.matrix(SpaOmni:::.get_spatial_coords(obj)[, c("x", "y")])
  sp_define_niche(obj, group_by = CT_COL, n_niches = K, method = "kmeans",
                  assay = ASSAY, graph = CCX_GRAPH,
                  max_dist = ccx_max_dist(coords), use_motifs = TRUE,
                  comp_weight = CCX_WEIGHTS[1], state_weight = CCX_WEIGHTS[2],
                  motif_weight = CCX_WEIGHTS[3], seed = seed)
}

# unified figure style
BASE_FAMILY <- ""           # device default (Helvetica/Arial-metric sans)
BASE_SIZE   <- 7

theme_pub <- function(base_size = BASE_SIZE, base_family = BASE_FAMILY) {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid       = element_blank(),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.35),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      axis.line        = element_blank(),
      axis.ticks       = element_line(colour = "black", linewidth = 0.3),
      axis.text        = element_text(colour = "black", size = base_size - 1),
      axis.title       = element_text(colour = "black", size = base_size),
      legend.background = element_blank(),
      legend.key       = element_blank(),
      legend.title     = element_text(size = base_size - 1, face = "plain"),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.30, "cm"),
      plot.title       = element_text(size = base_size + 1, face = "bold", hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, colour = "grey25"),
      strip.background = element_rect(fill = "grey94", colour = NA),
      strip.text       = element_text(size = base_size - 1, colour = "black")
    )
}

theme_pub_spatial <- function(...) {
  theme_pub(...) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank())
}

# Open L-shaped axes (no closed panel box) — used for UMAP / spatial maps.
theme_pub_open <- function(...) {
  theme_pub(...) +
    theme(
      panel.border = element_blank(),
      axis.line    = element_line(colour = "black", linewidth = 0.35,
                                 lineend = "square"),
      axis.ticks   = element_line(colour = "black", linewidth = 0.3)
    )
}

theme_pub_spatial_open <- function(...) {
  theme_pub_open(...) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank())
}

# unified colour mappings
# Cell types: fixed, alphabetical over the 16 published labels (filled in by
# 01_*.R once the object exists, then reused everywhere via CT_COLORS).
CELLTYPE_LEVELS <- c(
  "B", "CD3 T", "CD4 T", "CD8 T", "DC", "DC/Mono", "Endothelial",
  "Keratin+ tumor", "Macrophages", "Mesenchymal like", "Mono/Neu",
  "Neutrophils", "NK", "Other immune", "Tregs", "Tumor"
)

CT_COLORS <- setNames(
  c("#E6194B", "#3CB44B", "#4363D8", "#42D4F4", "#911EB4", "#F032E6",
    "#BFEF45", "#9A6324", "#F58231", "#808000", "#FFD8B1", "#FABED4",
    "#469990", "#A9A9A9", "#000075", "#800000"),
  CELLTYPE_LEVELS
)

# Soft pastel twin of CT_COLORS for stacked composition bars (panel d).
# Light / mid chroma only — no dark browns or maroons. Spatial/UMAP keep
# the saturated CT_COLORS map.
CT_COLORS_SOFT <- setNames(
  c("#F4A6A6",  # B
    "#A8D5A2",  # CD3 T
    "#A7B8EA",  # CD4 T
    "#9ED9F0",  # CD8 T
    "#C9A7E0",  # DC
    "#E8A6D8",  # DC/Mono
    "#C8E8B8",  # Endothelial
    "#FFE08C",  # Keratin+ tumor  soft yellow (not brown)
    "#FFB3A7",  # Macrophages     soft coral (not tan)
    "#B8DDB0",  # Mesenchymal like soft green
    "#FFE8F0",  # Mono/Neu        soft blush
    "#F3C5D8",  # Neutrophils
    "#9DCBC4",  # NK
    "#D0D0D0",  # Other immune
    "#B8C4E8",  # Tregs
    "#E8B4B4"), # Tumor           soft dusty rose (not maroon)
  CELLTYPE_LEVELS
)

# Niches: stable K=6 mapping, used identically in every panel.
NICHE_LEVELS <- paste0("Niche_", seq_len(NICHE_K))
NICHE_COLORS <- setNames(
  c("#1B9E77", "#D95F02", "#7570B3", "#E7298A",
    "#66A61E", "#E6AB02")[seq_len(NICHE_K)],
  NICHE_LEVELS
)
niche_short <- function(x) sub("^Niche_", "N", as.character(x))

# Continuous ramps (one diverging, one sequential) shared by all heatmaps.
RAMP_DIV <- circlize::colorRamp2(c(-2, 0, 2),
                                 c("#2166AC", "#F7F7F7", "#B2182B"))
RAMP_SEQ <- c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B")

# writers
# Write PDF and PNG panels.
save_fig <- function(p, name, dir, width = 5, height = 4) {
  stopifnot(dir.exists(dir))
  draw_one <- function(obj) {
    if (inherits(obj, c("Heatmap", "HeatmapList"))) {
      ComplexHeatmap::draw(obj, merge_legend = TRUE)
    } else if (inherits(obj, "grob") || inherits(obj, "gTree")) {
      grid::grid.newpage(); grid::grid.draw(obj)
    } else {
      print(obj)
    }
  }
  pdf(file.path(dir, paste0(name, ".pdf")), width = width, height = height,
      useDingbats = FALSE, bg = "white")
  draw_one(p); dev.off()

  ragg::agg_png(file.path(dir, paste0(name, ".png")), width = width,
                height = height, units = "in", res = 600, background = "white")
  draw_one(p); dev.off()

  invisible(file.path(dir, name))
}

write_tab <- function(x, name, row.names = FALSE) {
  utils::write.csv(x, file.path(TAB_DIR, paste0(name, ".csv")), row.names = row.names)
  invisible(x)
}

#' Adjusted Rand index (no extra dependency; used by the K-stability scan).
adj_rand <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  cn <- function(x) sum(choose(x, 2))
  idx   <- cn(as.vector(tab))
  ea    <- cn(rowSums(tab)); eb <- cn(colSums(tab))
  exp_i <- ea * eb / choose(n, 2)
  max_i <- (ea + eb) / 2
  (idx - exp_i) / (max_i - exp_i)
}

step_log <- function(...) message(...)

# Dense AnnData matrix; hdf5r may expose transposed dimensions.
read_tnbc_h5ad <- function(extra_obs = character(), optional_extra = FALSE) {
  h5 <- hdf5r::H5File$new(H5AD, mode = "r")
  on.exit(h5$close_all())
  read_obs <- function(name) {
    g <- h5[[paste0("obs/", name)]]
    if (!inherits(g, "H5Group")) return(g$read())
    cats <- as.character(g[["categories"]]$read())
    codes <- as.integer(g[["codes"]]$read())
    v <- rep(NA_character_, length(codes))
    ok <- !is.na(codes) & codes >= 0 & codes < length(cats)
    v[ok] <- cats[codes[ok] + 1L]
    v
  }
  proteins <- as.character(h5[["var/_index"]]$read())
  ids <- as.character(h5[["obs/_index"]]$read())
  X <- h5[["X"]]$read()
  if (nrow(X) == length(ids) && ncol(X) == length(proteins)) X <- t(X)
  stopifnot(is.matrix(X), nrow(X) == length(proteins),
            ncol(X) == length(ids), length(proteins) == 36L,
            !anyDuplicated(ids), !anyDuplicated(proteins))
  dimnames(X) <- list(proteins, ids)
  meta <- data.frame(cell_id = ids, SampleID = as.integer(read_obs("SampleID")),
                     x = as.numeric(read_obs("x")), y = as.numeric(read_obs("y")),
                     all_group_name = as.character(read_obs("all_group_name")),
                     row.names = ids, stringsAsFactors = FALSE)
  for (nm in extra_obs) {
    if (h5$exists(paste0("obs/", nm))) {
      meta[[nm]] <- read_obs(nm)
    } else if (!optional_extra) {
      stop("Missing H5AD field: obs/", nm)
    }
  }
  stopifnot(!anyNA(meta$SampleID), all(is.finite(meta$x)), all(is.finite(meta$y)))
  list(X = X, meta = meta)
}
