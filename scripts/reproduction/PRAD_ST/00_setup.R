# Shared paths, seed and plotting helpers. Run from PRAD_ST/.
suppressPackageStartupMessages({
  library(SpaOmni)
  library(Matrix)
  library(ggplot2)
})
if (as.character(packageVersion("SpaOmni")) != "1.0.0") {
  stop("Install the final SpaOmni v1.0.0 release before running this workflow.")
}

PATHS <- list(
  h5ad = file.path(Sys.getenv("PRAD_DATA_DIR", unset = "input"), "preprocessed_PRAD.h5ad"),
  fig_main = "figures_main", fig_supp = "figures_supplementary",
  source_dat = "source_data", tables = "source_data", cache = "cache"
)
for (p in unique(unlist(PATHS[c("fig_main", "fig_supp", "source_dat", "cache")]))) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}
CHECKPOINT <- file.path(PATHS$cache, "prad_checkpoint.rds")
SEED <- 42
set.seed(SEED)
options(SpaOmni.seed = SEED, SpaOmni.verbose = TRUE,
        stringsAsFactors = FALSE, future.globals.maxSize = 8 * 1024^3)

step <- function(msg) message(msg)

# MSGD's reference k-means uses nstart = 10 and iter.max = 50.
# These are internal constants in the historical st_define_niche(), not arguments.
MSGD <- list(group_by = "cell_type", k = 15, scales = c(1, 3, 6),
             alpha = 0.5, comp_weight = 0.5, n_programs = 20,
             reduce_dims = 30, method = "kmeans", seed = SEED)
# Check the installed implementation without modifying the package.
check_msgd_kmeans <- function() {
  f <- SpaOmni::st_define_niche
  txt <- paste(deparse(body(f)), collapse = " ")
  confirmed <- grepl("nstart\\s*=\\s*10L?\\b", txt, perl = TRUE) &&
      grepl("iter\\.max\\s*=\\s*50L?\\b", txt, perl = TRUE)
  if (!confirmed) {
    warning("Could not confirm internal k-means settings (10 starts, 50 iterations) from st_define_niche(). Check the installed source.")
  }
  invisible(confirmed)
}


NICHE_INFO <- data.frame(
  niche_id = paste0("Niche_", 1:8),
  niche_name = paste0("N", 1:8),
  niche_long = paste0("Niche ", 1:8),
  stringsAsFactors = FALSE
)

NICHE_LEVELS <- NICHE_INFO$niche_name
NICHE_ID2NAME <- setNames(NICHE_INFO$niche_name, NICHE_INFO$niche_id)

niche_label <- function(x) {
  x <- as.character(x)
  if (all(x %in% NICHE_LEVELS | is.na(x))) {
    return(factor(x, levels = NICHE_LEVELS))
  }
  unknown <- setdiff(unique(x[!is.na(x)]), names(NICHE_ID2NAME))
  if (length(unknown)) {
    stop("Unknown niche label: ", paste(unknown, collapse = ", "),
         ". Check the MSGD output before proceeding.", call. = FALSE)
  }
  factor(unname(NICHE_ID2NAME[x]), levels = NICHE_LEVELS)
}

PAL_NICHE_NAMED <- c(
  "N1" = "#8172B2",  # Niche_1
  "N2" = "#DA8BC3",  # Niche_2
  "N3" = "#64B5CD",  # Niche_3
  "N4" = "#C44E52",  # Niche_4
  "N5" = "#937860",  # Niche_5
  "N6" = "#55A868",  # Niche_6
  "N7" = "#4C72B0",  # Niche_7
  "N8" = "#E8A33D"   # Niche_8
)
PAL_CELLTYPE <- c(
  "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948",
  "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC", "#86BCB6", "#D37295",
  "#A0CBE8", "#FFBE7D", "#8CD17D"
)

PAL_NICHE <- c(
  "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B",
  "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF", "#AEC7E8", "#FFBB78",
  "#98DF8A", "#FF9896"
)



pal_for <- function(x, pal = PAL_NICHE) {
  lv <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
  if (length(lv) > length(pal)) {
    pal <- grDevices::colorRampPalette(pal)(length(lv))
  }
  stats::setNames(pal[seq_along(lv)], lv)
}

COL_DIVERGING  <- c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7",
                    "#FDDBC7", "#EF8A62", "#B2182B")
COL_SEQUENTIAL <- c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B")


BASE_SIZE <- 7
BASE_FAMILY <- "sans"

theme_sci <- function(base_size = BASE_SIZE, grid = FALSE) {
  th <- theme_bw(base_size = base_size, base_family = BASE_FAMILY) +
    theme(
      panel.background  = element_rect(fill = "white", colour = NA),
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.border      = element_rect(colour = "black", linewidth = 0.3),
      panel.grid        = element_blank(),
      axis.line         = element_blank(),
      axis.ticks        = element_line(colour = "black", linewidth = 0.3),
      axis.text         = element_text(colour = "black", size = base_size - 1),
      axis.title        = element_text(colour = "black", size = base_size),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      strip.text        = element_text(size = base_size, colour = "black"),
      legend.key        = element_blank(),
      legend.background = element_blank(),
      legend.title      = element_text(size = base_size),
      legend.text       = element_text(size = base_size - 1),
      legend.key.size   = unit(3, "mm"),
      plot.title        = element_text(size = base_size + 1, hjust = 0,
                                       face = "plain"),
      plot.tag          = element_text(size = base_size + 3, face = "bold",
                                       hjust = 0, vjust = 1)
    )
  if (grid) th <- th + theme(panel.grid.major = element_line(colour = "grey92",
                                                             linewidth = 0.2))
  th
}

theme_spatial <- function(base_size = BASE_SIZE) {
  theme_sci(base_size) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(),
          panel.border = element_rect(colour = "grey30", linewidth = 0.3))
}

theme_set(theme_sci())

raster_pts <- function(layer, dpi = 600) {
  if (requireNamespace("ggrastr", quietly = TRUE)) {
    ggrastr::rasterise(layer, dpi = dpi, dev = "ragg")
  } else {
    layer
  }
}


save_fig <- function(p, name, where = c("main", "supp"),
                     width = 90, height = 90, formats = c("pdf", "png")) {
  where <- match.arg(where)
  dir <- if (where == "main") PATHS$fig_main else PATHS$fig_supp
  w_in <- width / 25.4
  h_in <- height / 25.4

  draw <- function() {
    if (is.function(p)) p()
    else if (inherits(p, "Heatmap") || inherits(p, "HeatmapList")) {
      ComplexHeatmap::draw(p)
    } else print(p)
  }

  if ("pdf" %in% formats) {
    grDevices::cairo_pdf(file.path(dir, paste0(name, ".pdf")),
                         width = w_in, height = h_in, family = BASE_FAMILY)
    draw(); grDevices::dev.off()
  }
  if ("svg" %in% formats) {
    svglite::svglite(file.path(dir, paste0(name, ".svg")),
                     width = w_in, height = h_in)
    draw(); grDevices::dev.off()
  }
  if ("png" %in% formats) {
    ragg::agg_png(file.path(dir, paste0(name, ".png")),
                  width = w_in, height = h_in, units = "in", res = 600,
                  background = "white")
    draw(); grDevices::dev.off()
  }
  if ("tiff" %in% formats) {
    ragg::agg_tiff(file.path(dir, paste0(name, ".tiff")),
                   width = w_in, height = h_in, units = "in", res = 600,
                   compression = "lzw", background = "white")
    draw(); grDevices::dev.off()
  }
  cat("  figure saved:", file.path(dir, name), "\n")
  invisible(file.path(dir, name))
}

write_tab <- function(df, name, where = c("source_data", "tables")) {
  where <- match.arg(where)
  dir <- if (where == "source_data") PATHS$source_dat else PATHS$tables
  f <- file.path(dir, paste0(name, ".csv"))
  utils::write.csv(df, f, row.names = FALSE, fileEncoding = "UTF-8")
  cat("  table saved:", f, " (", nrow(df), " rows )\n", sep = "")
  invisible(f)
}

tag_panel <- function(p, tag) p + labs(tag = tag)


row_z <- function(m) {
  mu <- rowMeans(m)
  sdv <- apply(m, 1, stats::sd)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  sweep(sweep(m, 1, mu, "-"), 1, sdv, "/")
}

cohens_d <- function(x, y) {
  nx <- length(x); ny <- length(y)
  if (nx < 2 || ny < 2) return(NA_real_)
  s <- sqrt(((nx - 1) * stats::var(x) + (ny - 1) * stats::var(y)) / (nx + ny - 2))
  if (!is.finite(s) || s == 0) return(0)
  (mean(x) - mean(y)) / s
}
