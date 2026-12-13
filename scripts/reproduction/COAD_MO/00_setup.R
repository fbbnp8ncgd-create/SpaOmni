suppressPackageStartupMessages({
  library(SpaOmni)
  library(Matrix)
  library(Seurat)
  library(SeuratObject)
  library(ggplot2)
  library(patchwork)
})
if (packageVersion("SpaOmni") != "1.0.0") stop("Install SpaOmni v1.0.0.")
options(stringsAsFactors = FALSE, future.globals.maxSize = 4 * 1024^3)
Sys.setenv(OMP_NUM_THREADS = "4")

DATA_DIR <- Sys.getenv("COAD_DATA_DIR", unset = "input")
RESULTS_DIR <- "results"
CACHE_DIR <- file.path(RESULTS_DIR, "_import_cache")
SRC_DIR <- "source_data"
FIG_DIR <- "figures"
for (d in c(RESULTS_DIR, CACHE_DIR, SRC_DIR, FIG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
MO_RDS <- file.path(RESULTS_DIR, "COAD_MO_integrated.rds")
SEED <- 42L
BIN_SIZE <- 50
BIN_MIN_ST <- 5L
BIN_MIN_SP <- 5L
KNN_JOINT <- 30L
K_GRID <- 6:10
PLOT_MAX_PT <- 120000L
set.seed(SEED)

so <- function(name) getFromNamespace(name, "SpaOmni")
mo_log <- function(...) message(...)
mo_stopifnot <- function(cond, msg) {
  if (!isTRUE(cond)) stop(msg, call. = FALSE)
}
mo_ari <- function(a, b) aricode::ARI(as.factor(as.character(a)), as.factor(as.character(b)))
mo_write_source <- function(df, name) {
  write.csv(df, file.path(SRC_DIR, paste0(name, ".csv")), row.names = FALSE)
}
mo_write_result <- function(df, name) {
  write.csv(df, file.path(RESULTS_DIR, paste0(name, ".csv")), row.names = FALSE)
}
mo_save_fig <- function(plot, name, width, height) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = width,
         height = height, device = grDevices::cairo_pdf, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = width,
         height = height, dpi = 600, bg = "white")
}
MO_BASE_SIZE <- 8

theme_mo <- function(base_size = MO_BASE_SIZE) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.25),
      panel.border     = ggplot2::element_rect(colour = "grey35", linewidth = 0.4),
      axis.text        = ggplot2::element_text(colour = "grey25", size = base_size - 1),
      axis.title       = ggplot2::element_text(colour = "grey15", size = base_size),
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 1,
                                               hjust = 0),
      plot.subtitle    = ggplot2::element_text(colour = "grey35", size = base_size - 1),
      plot.tag         = ggplot2::element_text(face = "bold", size = base_size + 3),
      legend.key.size  = ggplot2::unit(0.32, "cm"),
      legend.text      = ggplot2::element_text(size = base_size - 1),
      legend.title     = ggplot2::element_text(size = base_size - 1, face = "bold"),
      strip.background = ggplot2::element_rect(fill = "grey94", colour = "grey35",
                                               linewidth = 0.4),
      strip.text       = ggplot2::element_text(size = base_size - 1, colour = "grey15")
    )
}

theme_mo_spatial <- function(base_size = MO_BASE_SIZE) {
  theme_mo(base_size) +
    ggplot2::theme(
      panel.grid       = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text        = ggplot2::element_blank(),
      axis.ticks       = ggplot2::element_blank(),
      axis.title       = ggplot2::element_blank()
    )
}

## Sequential ramp used for every continuous spatial / heatmap panel.
MO_RAMP_SEQ <- c("#F7FBFF", "#D6E6F4", "#9ECAE1", "#4292C6", "#08519C", "#08306B")
## Diverging ramp used for z-scored heatmaps.
MO_RAMP_DIV <- c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B")

## Statistics always use every observation; only dense point panels are thinned,
## and the panel subtitle states how many points are drawn.
mo_display_subset <- function(df, max_n = PLOT_MAX_PT, seed = SEED) {
  if (nrow(df) <= max_n) {
    attr(df, "mo_displayed") <- nrow(df)
    attr(df, "mo_total") <- nrow(df)
    return(df)
  }
  set.seed(seed)
  idx <- sample.int(nrow(df), max_n)
  out <- df[sort(idx), , drop = FALSE]
  attr(out, "mo_displayed") <- max_n
  attr(out, "mo_total") <- nrow(df)
  out
}
