#' Spatial Transcriptomics Cell Type Annotation Module
#'
#' @description
#' Cell type annotation for clustered spatial transcriptomics (ST) Seurat
#' objects. SpaOmni exposes **two** annotation strategies:
#'
#' \describe{
#'   \item{\strong{Method 1 — Manual annotation}}{
#'     Review cluster markers with \code{\link{st_deg}()} /
#'     \code{\link{get_top_markers}()} and the \code{plot_marker_*} helpers,
#'     then freeze cluster-to-celltype labels with
#'     \code{\link{annotate_celltypes}()} into
#'     \code{obj@meta.data$celltype}.}
#'   \item{\strong{Method 2 — Spot deconvolution}}{
#'     \code{\link{st_deconvolute}()} estimates per-spot cell-type composition
#'     from a matched single-cell reference (SPOTlight / RCTD / MuSiC). Results
#'     are a spot x celltype proportion matrix plus
#'     \code{dominant_celltype} (and optional
#'     \code{celltype <- dominant_celltype} for downstream modules).}
#' }
#'
#' @section Recommended workflow:
#' \enumerate{
#'   \item Manual: \code{st_deg()} → marker plots → \code{annotate_celltypes()};
#'   \item Or deconvolution: \code{st_deconvolute()} →
#'         \code{plot_st_deconv_*} / \code{plot_annotated_umap()} /
#'         \code{plot_spatial_distribution()};
#'   \item Report with \code{plot_st_celltype_proportion()}.
#' }
#'
#' @section Smart marker input:
#' All \code{plot_marker_*} functions accept the full DEG data.frame returned
#' by \code{\link{st_deg}()} / \code{Seurat::FindAllMarkers()} directly. The plot
#' function internally calls \code{\link{get_top_markers}()} to filter by
#' \code{top_n}, \code{p_adj_cutoff}, \code{logfc_threshold}, \code{only_pos},
#' so the caller does NOT need a separate extraction step. Character vectors and
#' named lists are still supported for full control.
#'
#' @section Publication-quality figures:
#' All plotting functions in this module share one visual system tuned for
#' SCI-level manuscripts: white background, no grid, hairline axes, colour-blind
#' friendly discrete palette (\code{\link{spaomni_palette}}), perceptually
#' ordered sequential ramps for proportions, symmetric diverging ramps for
#' z-scores, compact legends with enlarged key glyphs, \code{coord_equal()} for
#' every spatial panel, and 300 dpi export with a white matte via
#' \code{save_path}.
#'
#' @name st_annotation
#' @keywords internal
NULL

# ============================================================================
# INTERNAL HELPERS - IO / VALIDATION
# ============================================================================

#' Save Annotation Plot If Requested
#'
#' Thin wrapper around \code{.save_plot_if_requested()} from \code{utils_helpers}.
#'
#' @keywords internal
.save_annotation_plot <- function(plot, save_path = NULL, width = 8, height = 6, dpi = NULL) {
  .save_plot_if_requested(plot, save_path = save_path, width = width, height = height, dpi = dpi)
}

#' Get Assay Data Safely
#'
#' Returns the expression matrix for the requested assay/layer, falling back to
#' \code{counts} when \code{data} is empty (i.e. user forgot to normalize).
#'
#' @param obj Seurat object.
#' @param assay Character or NULL. Assay name. \code{NULL} uses the default assay.
#' @param layer Character. Data layer (e.g. \code{"data"} or \code{"counts"}).
#'
#' @return Expression matrix (sparse or dense, depending on the underlying assay).
#' @keywords internal
.get_st_assay_data <- function(obj, assay = NULL, layer = "data") {
  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  if (!(assay %in% names(obj@assays))) {
    stop("Assay '", assay, "' not found in object.", call. = FALSE)
  }

  mat <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = layer),
    error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = layer)
  )

  if (length(mat) == 0 || nrow(mat) == 0 || ncol(mat) == 0) {
    if (layer == "data") {
      warning(
        "Layer 'data' is empty for assay '", assay,
        "'. Falling back to layer 'counts'. ",
        "Run st_normalize() first if normalized expression is preferred.",
        call. = FALSE
      )
      mat <- tryCatch(
        Seurat::GetAssayData(obj, assay = assay, layer = "counts"),
        error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = "counts")
      )
    }
  }

  if (length(mat) == 0 || nrow(mat) == 0 || ncol(mat) == 0) {
    stop(
      "Expression matrix is empty for assay '", assay, "' (layer '", layer, "'). ",
      "Check normalization or use layer = 'counts'.",
      call. = FALSE
    )
  }

  mat
}

#' Validate Marker Features
#'
#' Filters a marker vector down to those actually present in the given assay,
#' warning about missing markers and erroring if none survive.
#'
#' @param obj Seurat object.
#' @param markers Character vector of candidate marker gene symbols.
#' @param assay Character or NULL. Assay to check against. \code{NULL} = default assay.
#'
#' @return Valid marker vector (subset of \code{markers}).
#' @keywords internal
.validate_marker_features <- function(obj, markers, assay = NULL) {
  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  markers <- unique(as.character(markers))
  features <- rownames(obj[[assay]])
  valid_markers <- markers[markers %in% features]
  missing_markers <- setdiff(markers, valid_markers)

  if (length(missing_markers) > 0) {
    warning(
      "The following markers were not found in assay '", assay, "': ",
      paste(missing_markers, collapse = ", "),
      call. = FALSE
    )
  }

  if (length(valid_markers) == 0) {
    stop("No valid markers found in assay '", assay, "'. Check gene names, species, or assay.", call. = FALSE)
  }

  valid_markers
}

#' Resolve Discrete Colors For a Metadata Column
#'
#' @param obj Seurat object.
#' @param group_by Metadata column whose unique levels need colors.
#' @param colors Character vector or NULL. If NULL, palette is generated by
#'   \code{spaomni_colors()}. If named, must cover every level in \code{group_by}.
#'
#' @return Named color vector aligned with the sorted unique levels.
#' @keywords internal
.resolve_celltype_colors <- function(obj, group_by, colors = NULL) {
  # Same rule as every other SpaOmni figure: display order (natural sort,
  # Unknown/Other last), colours registered with spaomni_set_colors() honoured,
  # neutral grey for Unknown/Other. A positional palette over sort() gave the
  # same cell type a different colour here than on the ST/SP maps.
  .resolve_spaomni_colors(obj, group_by, colors)
}


#' Coerce User Marker Input to a Validated Form
#'
#' Smart adapter so all \code{plot_marker_*()} functions can accept either:
#' \itemize{
#'   \item a character vector of gene symbols;
#'   \item a named list (\code{list(<cluster> = c(<gene>, ...))});
#'   \item a data.frame produced by \code{\link{st_deg}()} /
#'         \code{Seurat::FindAllMarkers()} — filtering parameters
#'         (\code{top_n}, \code{p_adj_cutoff}, \code{logfc_threshold},
#'         \code{only_pos}) are applied internally.
#' }
#' Output is either a flat character vector or a named list, depending on what
#' the downstream Seurat / ggplot call expects.
#'
#' @param obj Seurat object (needed for feature validation).
#' @param markers Character vector, named list, or DEG data.frame.
#' @param output Either \code{"vector"} or \code{"list"}.
#' @param assay Character or NULL. Assay to validate features against.
#' @param top_n,p_adj_cutoff,logfc_threshold,only_pos
#'   Filtering controls applied only when \code{markers} is a data.frame.
#' @param cluster_col,gene_col,p_adj_col,logfc_col
#'   Column names in the DEG data.frame.
#'
#' @return Either a character vector (\code{output = "vector"}) or a named list
#'   of character vectors (\code{output = "list"}).
#' @keywords internal
.coerce_markers <- function(obj,
                            markers,
                            output          = c("vector", "list"),
                            assay           = NULL,
                            top_n           = 5,
                            p_adj_cutoff    = 0.05,
                            logfc_threshold = 0,
                            only_pos        = TRUE,
                            cluster_col     = "cluster",
                            gene_col        = "gene",
                            p_adj_col       = "p_val_adj",
                            logfc_col       = NULL) {
  output <- match.arg(output)

  # --- Case 1: DEG data.frame ---
  if (is.data.frame(markers)) {
    df <- get_top_markers(
      markers,
      top_n           = top_n,
      cluster_col     = cluster_col,
      gene_col        = gene_col,
      p_adj_col       = p_adj_col,
      p_adj_cutoff    = p_adj_cutoff,
      logfc_col       = logfc_col,
      logfc_threshold = logfc_threshold,
      only_pos        = only_pos
    )

    if (output == "list") {
      if (!(cluster_col %in% colnames(df))) {
        stop("Cannot split markers by cluster: column '", cluster_col, "' missing.", call. = FALSE)
      }
      # split() on a character vector orders the groups lexicographically, which
      # for numeric cluster ids gives 0, 1, 10, 12, ..., 2, 20 -- the gene block
      # for cluster 2 then sits nowhere near the row for cluster 2 and the block
      # diagonal the plot exists to show is scrambled.
      cl <- factor(as.character(df[[cluster_col]]),
                   levels = .natural_sort(df[[cluster_col]]))
      grp <- split(as.character(df[[gene_col]]), cl)
      grp <- lapply(grp, unique)
      grp <- lapply(grp, function(g) {
        tryCatch(.validate_marker_features(obj, g, assay = assay),
                 error = function(e) character(0))
      })
      grp <- grp[lengths(grp) > 0]
      if (length(grp) == 0) {
        stop("No valid marker groups left after filtering and feature validation.", call. = FALSE)
      }
      return(grp)
    }

    vec <- unique(as.character(df[[gene_col]]))
    return(.validate_marker_features(obj, vec, assay = assay))
  }

  # --- Case 2: named list ---
  if (is.list(markers) && !is.data.frame(markers)) {
    if (output == "vector") {
      vec <- unique(unlist(markers, use.names = FALSE))
      return(.validate_marker_features(obj, vec, assay = assay))
    }
    grp <- lapply(markers, function(x) unique(as.character(x)))
    grp <- lapply(grp, function(g) {
      tryCatch(.validate_marker_features(obj, g, assay = assay),
               error = function(e) character(0))
    })
    grp <- grp[lengths(grp) > 0]
    if (length(grp) == 0) {
      stop("No valid marker groups left after feature validation.", call. = FALSE)
    }
    return(grp)
  }

  # --- Case 3: character vector ---
  vec <- .validate_marker_features(obj, markers, assay = assay)
  if (output == "list") return(list(markers = vec))
  vec
}

# ============================================================================
# INTERNAL HELPERS - PUBLICATION-QUALITY VISUAL SYSTEM
# ============================================================================

#' Sequential Ramp for Proportions / Scores (0-1)
#'
#' One-sided quantities share the package's in-situ ramp (light grey through
#' sand and coral to wine), so a proportion map reads the same way as an
#' expression map.
#' @keywords internal
.anno_ramp_prop <- function(n = 256) {
  .insitu_ramp(n)
}

#' Sequential Ramp for Expression Intensity
#' @keywords internal
.anno_ramp_expr <- function(n = 256) {
  .insitu_ramp(n)
}

#' Symmetric Diverging Ramp for z-scores / correlations
#' @keywords internal
.anno_ramp_div <- function(n = 256) {
  .div_ramp(n)
}

#' Legend Column Count For Many Discrete Levels
#' @keywords internal
.anno_legend_ncol <- function(n) {
  .legend_ncol(n)
}

#' Publication Theme For Cartesian Annotation Plots
#'
#' \code{\link{theme_spaomni}()} with its own type hierarchy; \code{grid = TRUE}
#' adds faint horizontal reference lines (bar charts).
#'
#' @param base_size Numeric or NULL. Base font size (pt); NULL uses the
#'   session default (\code{spaomni_style()}).
#' @param grid Logical. Draw a faint horizontal grid (useful for bar plots).
#' @param border Logical. Full panel frame (default) or L-shaped axes.
#' @keywords internal
.anno_theme <- function(base_size = NULL, grid = FALSE, border = TRUE) {
  .safe_require("ggplot2", ".anno_theme")

  th <- theme_spaomni(base_size = base_size, border = border)
  if (isTRUE(grid)) {
    th <- th + ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.3)
    )
  }
  th
}

#' Publication Theme For Spatial Panels
#'
#' The package's tissue-map theme; combine with \code{coord_equal()} so the
#' section keeps its true shape.
#'
#' @param base_size Numeric or NULL. Base font size (pt).
#' @keywords internal
.anno_theme_spatial <- function(base_size = NULL) {
  .safe_require("ggplot2", ".anno_theme_spatial")
  .theme_st_spatial(base_size = base_size)
}

#' Continuous Colourbar Styled For Print
#'
#' ggplot2 3.5 moved the colourbar geometry from \code{barwidth}/\code{barheight}
#' to the guide's own \code{theme}. This helper emits whichever form the
#' installed ggplot2 accepts, so no deprecation warning is ever raised.
#'
#' @param title Character or NULL. Legend title.
#' @param height Numeric. Bar length in cm.
#' @keywords internal
.anno_colourbar <- function(title = NULL, height = 3) {
  bar_w <- grid::unit(0.35, "cm")
  bar_h <- grid::unit(height, "cm")

  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    return(ggplot2::guide_colourbar(
      title = title,
      theme = ggplot2::theme(
        legend.key.width  = bar_w,
        legend.key.height = bar_h,
        legend.ticks      = ggplot2::element_line(colour = "white", linewidth = 0.3)
      )
    ))
  }

  ggplot2::guide_colourbar(
    title           = title,
    barwidth        = bar_w,
    barheight       = bar_h,
    frame.colour    = NA,
    ticks.colour    = "white"
  )
}


#' Estimate Spot Radius From Spatial Coordinates
#'
#' Median nearest-neighbour distance, used to size scatterpie glyphs so that
#' neighbouring spots touch but do not overlap.
#'
#' @param coords data.frame with numeric columns \code{x} and \code{y}.
#' @param frac Numeric. Fraction of the nearest-neighbour distance to use.
#' @return Numeric radius in coordinate units.
#' @keywords internal
.anno_spot_radius <- function(coords, frac = 0.45) {
  coords <- as.matrix(coords[, 1:2, drop = FALSE])
  coords <- coords[stats::complete.cases(coords), , drop = FALSE]
  n <- nrow(coords)

  if (n < 2L) return(1)

  d <- NA_real_
  if (requireNamespace("FNN", quietly = TRUE)) {
    d <- tryCatch(
      stats::median(FNN::get.knn(coords, k = 1)$nn.dist[, 1], na.rm = TRUE),
      error = function(e) NA_real_
    )
  }

  if (!is.finite(d) || d <= 0) {
    .set_seed()
    idx <- if (n > 1200L) sample.int(n, 1200L) else seq_len(n)
    dm  <- as.matrix(stats::dist(coords[idx, , drop = FALSE]))
    diag(dm) <- NA_real_
    d <- stats::median(apply(dm, 1, function(v) suppressWarnings(min(v, na.rm = TRUE))), na.rm = TRUE)
  }

  if (!is.finite(d) || d <= 0) {
    rng <- diff(range(coords[, 1], na.rm = TRUE))
    d   <- if (is.finite(rng) && rng > 0) rng / sqrt(n) else 1
  }

  frac * d
}

# ============================================================================
# INTERNAL HELPERS - DECONVOLUTION RESULT ACCESS
# ============================================================================

#' Extract the Deconvolution Proportion Matrix From a Seurat Object
#'
#' @param obj Seurat object previously processed by \code{\link{st_deconvolute}()}.
#' @param celltypes Character vector or NULL. Subset / ordering of cell types.
#' @param min_prop Numeric. Cell types whose maximum proportion across all spots
#'   is below this value are dropped. Default 0 (keep all).
#' @param max_celltypes Integer or NULL. Keep only the \code{max_celltypes} most
#'   abundant cell types; the remainder is collapsed into \code{"Other"} when
#'   \code{collapse_other = TRUE}.
#' @param collapse_other Logical. Collapse the dropped cell types into an
#'   \code{"Other"} column so rows still sum to 1.
#'
#' @return Numeric matrix (spots x cell types) whose rows are aligned with
#'   \code{colnames(obj)}.
#' @keywords internal
.get_deconv_props <- function(obj,
                              celltypes      = NULL,
                              min_prop       = 0,
                              max_celltypes  = NULL,
                              collapse_other = FALSE) {
  props <- obj@misc$proportions_matrix

  if (is.null(props)) {
    stop(
      "No deconvolution result found in obj@misc$proportions_matrix. ",
      "Run st_deconvolute() first.",
      call. = FALSE
    )
  }

  props <- as.matrix(props)
  storage.mode(props) <- "double"

  # Align rows with the object's cells/spots.
  cells <- colnames(obj)
  if (!is.null(rownames(props)) && any(rownames(props) %in% cells)) {
    keep <- cells[cells %in% rownames(props)]
    if (length(keep) < length(cells)) {
      .msg("warn", length(cells) - length(keep),
           " spot(s) have no deconvolution result and are dropped.")
    }
    props <- props[keep, , drop = FALSE]
  } else if (nrow(props) == length(cells)) {
    rownames(props) <- cells
  } else {
    stop(
      "Proportion matrix has ", nrow(props), " rows but the object has ",
      length(cells), " spots and row names do not match.",
      call. = FALSE
    )
  }

  if (is.null(colnames(props))) {
    colnames(props) <- paste0("CellType_", seq_len(ncol(props)))
  }

  if (!is.null(celltypes)) {
    missing_ct <- setdiff(celltypes, colnames(props))
    if (length(missing_ct) > 0) {
      stop("Cell type(s) not found in the deconvolution result: ",
           paste(missing_ct, collapse = ", "), call. = FALSE)
    }
    props <- props[, celltypes, drop = FALSE]
    return(props)
  }

  keep_ct <- colnames(props)

  if (min_prop > 0) {
    keep_ct <- keep_ct[apply(props[, keep_ct, drop = FALSE], 2, max, na.rm = TRUE) >= min_prop]
    if (length(keep_ct) == 0) {
      stop("No cell type reaches min_prop = ", min_prop, ".", call. = FALSE)
    }
  }

  if (!is.null(max_celltypes) && length(keep_ct) > max_celltypes) {
    abundance <- colMeans(props[, keep_ct, drop = FALSE], na.rm = TRUE)
    keep_ct   <- names(sort(abundance, decreasing = TRUE))[seq_len(max_celltypes)]
    keep_ct   <- colnames(props)[colnames(props) %in% keep_ct]  # keep original order
  }

  dropped <- setdiff(colnames(props), keep_ct)
  out     <- props[, keep_ct, drop = FALSE]

  if (isTRUE(collapse_other) && length(dropped) > 0) {
    out <- cbind(out, Other = rowSums(props[, dropped, drop = FALSE], na.rm = TRUE))
    .msg("Collapsed ", length(dropped), " low-abundance cell type(s) into 'Other'.")
  } else if (length(dropped) > 0) {
    .msg("Dropped ", length(dropped), " low-abundance cell type(s): ",
         paste(dropped, collapse = ", "))
  }

  out
}

#' Row-Normalise a Proportion Matrix
#' @keywords internal
.normalize_prop_rows <- function(mat) {
  mat <- as.matrix(mat)
  mat[!is.finite(mat)] <- 0
  mat[mat < 0] <- 0
  rs <- rowSums(mat)
  bad <- !is.finite(rs) | rs <= 0
  if (any(bad)) {
    mat[bad, ] <- 1 / ncol(mat)
    rs[bad] <- 1
    .msg("warn", sum(bad), " spot(s) had an all-zero proportion vector and were set to uniform.")
  }
  sweep(mat, 1, rs, "/")
}

#' Shannon Entropy of Each Row, Scaled to [0, 1]
#' @keywords internal
.prop_entropy <- function(mat) {
  k <- ncol(mat)
  if (k < 2L) return(rep(0, nrow(mat)))
  ent <- apply(mat, 1, function(p) {
    p <- p[p > 0]
    if (length(p) == 0) return(0)
    -sum(p * log(p))
  })
  as.numeric(ent / log(k))
}

#' Coerce Whatever a Deconvolution Backend Returned Into a Matrix
#' @keywords internal
.extract_prop_matrix <- function(res, method) {
  if (is.matrix(res) || methods::is(res, "Matrix") || is.data.frame(res)) {
    return(as.matrix(res))
  }

  if (is.list(res)) {
    candidates <- c("mat", "prop_new", "Est.prop.weighted", "Est.prop.allgene",
                    "Est.prop", "weights", "proportions")
    for (nm in candidates) {
      if (!is.null(res[[nm]])) {
        return(as.matrix(res[[nm]]))
      }
    }
    # Fall back to the first matrix-like element.
    for (el in res) {
      if (is.matrix(el) || methods::is(el, "Matrix") || is.data.frame(el)) {
        return(as.matrix(el))
      }
    }
  }

  stop(
    "Could not extract a spot x celltype proportion matrix from the ", method,
    " result. Inspect the raw output stored in obj@misc$deconvolution_raw.",
    call. = FALSE
  )
}

# ============================================================================
# TOP MARKER EXTRACTION
# ============================================================================

#' Extract Top Markers from DEG Results
#'
#' Extract top marker genes per cluster from the output of \code{\link{st_deg}()}
#' or \code{Seurat::FindAllMarkers()}. The result is a long-format data.frame
#' containing the top \code{top_n} markers per cluster after p-value and
#' log fold-change filtering.
#'
#' @param markers Data frame containing DEG marker results. Must include the
#'   cluster, gene, p-value, and log fold-change columns named by the
#'   \code{*_col} arguments.
#' @param top_n Numeric. Number of top markers per cluster (ranked by
#'   log fold-change). Default: \code{21}.
#' @param cluster_col Character. Cluster column name. Default: \code{"cluster"}.
#' @param gene_col Character. Gene column name. Default: \code{"gene"}. If not
#'   present, row names are promoted to this column.
#' @param p_adj_col Character. Adjusted p-value column. Default: \code{"p_val_adj"}.
#' @param p_adj_cutoff Numeric or NULL. Adjusted p-value cutoff. Default: 0.05.
#'   Set to \code{NULL} to skip p-value filtering.
#' @param logfc_col Character or NULL. Log fold-change column. If \code{NULL},
#'   auto-detects from \code{avg_log2FC} / \code{avg_logFC}.
#' @param logfc_threshold Numeric. Minimum log fold-change. Default: 0.
#' @param only_pos Logical. Whether to keep only positive markers. Default: \code{TRUE}.
#'
#' @return Data frame with the top \code{top_n} markers per cluster.
#'
#' @seealso \code{\link{st_deg}}, \code{Seurat::FindAllMarkers},
#'   \code{\link{plot_marker_dotplot}}, \code{\link{plot_marker_heatmap}},
#'   \code{\link{plot_spatial_markers}}
#'
#' @examples
#' \dontrun{
#' top21 <- get_top_markers(st_markers, top_n = 21)
#' top5  <- get_top_markers(st_markers, top_n = 5, p_adj_cutoff = 0.05)
#' }
#'
#' @export
get_top_markers <- function(markers,
                            top_n           = 21,
                            cluster_col     = "cluster",
                            gene_col        = "gene",
                            p_adj_col       = "p_val_adj",
                            p_adj_cutoff    = 0.05,
                            logfc_col       = NULL,
                            logfc_threshold = 0,
                            only_pos        = TRUE) {
  if (!is.data.frame(markers)) {
    stop("markers must be a data frame returned by st_deg() or Seurat::FindAllMarkers().", call. = FALSE)
  }

  if (!(cluster_col %in% colnames(markers))) {
    stop("cluster_col '", cluster_col, "' not found in markers.", call. = FALSE)
  }

  if (!(gene_col %in% colnames(markers))) {
    markers[[gene_col]] <- rownames(markers)
  }

  if (is.null(logfc_col)) {
    candidates <- c("avg_log2FC", "avg_logFC", "avg_log2fc", "avg_logfc")
    logfc_col  <- candidates[candidates %in% colnames(markers)][1]
  }

  if (length(logfc_col) == 0 || is.na(logfc_col) || !(logfc_col %in% colnames(markers))) {
    stop("No log fold-change column found. Expected avg_log2FC or avg_logFC.", call. = FALSE)
  }

  df <- markers

  if (!is.null(p_adj_cutoff) && p_adj_col %in% colnames(df)) {
    df <- df[!is.na(df[[p_adj_col]]) & df[[p_adj_col]] <= p_adj_cutoff, , drop = FALSE]
  }

  if (isTRUE(only_pos)) {
    df <- df[!is.na(df[[logfc_col]]) & df[[logfc_col]] > 0, , drop = FALSE]
  }

  if (!is.null(logfc_threshold) && logfc_threshold > 0) {
    df <- df[!is.na(df[[logfc_col]]) & df[[logfc_col]] >= logfc_threshold, , drop = FALSE]
  }

  if (nrow(df) == 0) {
    stop("No markers left after filtering. Try increasing p_adj_cutoff or setting only_pos = FALSE.", call. = FALSE)
  }

  clusters <- .sort_cluster_levels(df[[cluster_col]])

  top_list <- lapply(clusters, function(cl) {
    sub <- df[as.character(df[[cluster_col]]) == cl, , drop = FALSE]
    sub <- sub[order(sub[[logfc_col]], decreasing = TRUE, na.last = NA), , drop = FALSE]
    head(sub, top_n)
  })

  top_df <- do.call(rbind, top_list)
  rownames(top_df) <- NULL

  top_df
}

#' Extract Top Expressed Genes per Cluster
#'
#' Rank genes by mean normalized expression within each cluster (or other
#' metadata group). Unlike \code{\link{get_top_markers}()}, this does not use
#' differential expression or log fold-change — it returns the most highly
#' expressed genes in each group.
#'
#' @param obj Seurat object.
#' @param group_by Character. Metadata column defining groups. Default:
#'   \code{"seurat_clusters"}.
#' @param assay Character or NULL. Assay to use. Default: default assay.
#' @param layer Character. Expression layer (default \code{"data"}).
#' @param top_n Numeric. Number of top genes per group. Default: \code{5}.
#' @param min_pct Numeric. Minimum fraction of cells/spots in the group that
#'   must express the gene (expression > 0). Default: \code{0} (no filter).
#' @param output Either \code{"data.frame"} (long format with \code{cluster},
#'   \code{gene}, \code{avg_expr}) or \code{"list"} (named list of gene vectors,
#'   ready for \code{\link{plot_marker_dotplot}}).
#'
#' @return Data frame or named list of top expressed genes per group.
#'
#' @seealso \code{\link{get_top_markers}}, \code{\link{plot_marker_dotplot}},
#'   \code{\link{plot_marker_heatmap}}
#'
#' @examples
#' \dontrun{
#' top5_expr <- get_top_expressed(st_processed, top_n = 5)
#' top5_list <- get_top_expressed(st_processed, top_n = 5, output = "list")
#' plot_marker_dotplot(st_processed, top5_list)
#' }
#'
#' @export
get_top_expressed <- function(obj,
                              group_by = "seurat_clusters",
                              assay    = NULL,
                              layer    = "data",
                              top_n    = 5,
                              min_pct  = 0,
                              output   = c("data.frame", "list")) {
  .validate_seurat(obj)
  .safe_require("Seurat", "get_top_expressed")
  output <- match.arg(output)

  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("group_by '", group_by, "' not found in obj@meta.data.", call. = FALSE)
  }

  expr_mat <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = layer),
    error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = layer)
  )

  groups   <- as.character(obj@meta.data[[group_by]])
  clusters <- .sort_cluster_levels(groups)

  top_list <- lapply(clusters, function(cl) {
    idx     <- which(groups == cl)
    sub_mat <- expr_mat[, idx, drop = FALSE]

    if (nrow(sub_mat) == 0L || ncol(sub_mat) == 0L) {
      return(data.frame(
        cluster  = character(0),
        gene     = character(0),
        avg_expr = numeric(0),
        stringsAsFactors = FALSE
      ))
    }

    avg_expr <- Matrix::rowMeans(sub_mat)

    if (min_pct > 0) {
      pct_expr <- Matrix::rowMeans(sub_mat > 0)
      keep     <- pct_expr >= min_pct
      avg_expr <- avg_expr[keep]
    }

    if (length(avg_expr) == 0L) {
      return(data.frame(
        cluster  = character(0),
        gene     = character(0),
        avg_expr = numeric(0),
        stringsAsFactors = FALSE
      ))
    }

    ord   <- order(avg_expr, decreasing = TRUE, na.last = NA)
    genes <- names(avg_expr)[ord][seq_len(min(top_n, length(avg_expr)))]

    data.frame(
      cluster  = cl,
      gene     = genes,
      avg_expr = unname(avg_expr[genes]),
      stringsAsFactors = FALSE
    )
  })

  top_df <- do.call(rbind, top_list)
  rownames(top_df) <- NULL

  if (nrow(top_df) == 0L) {
    stop("No expressed genes found. Check assay/layer or relax min_pct.", call. = FALSE)
  }

  if (output == "list") {
    grp <- split(as.character(top_df$gene), as.character(top_df$cluster))
    return(lapply(grp, unique))
  }

  top_df
}

#' Build SPOTlight Marker Table (\code{mgs}) From a scRNA-seq Reference
#'
#' Runs \code{Seurat::FindAllMarkers} on the reference and returns a
#' data.frame with columns \code{gene}, \code{cluster}, \code{weight}
#' (avg log2FC) as required by \code{SPOTlight::SPOTlight}.
#'
#' @param sc_ref Seurat reference.
#' @param sc_labels Metadata column with cell-type labels.
#' @param assay Assay name or NULL.
#' @param top_n Markers kept per cell type. Default 100.
#' @param min_pct,logfc_threshold FindAllMarkers filters.
#' @keywords internal
.spotlight_build_mgs <- function(sc_ref,
                                 sc_labels,
                                 assay           = NULL,
                                 top_n           = 100,
                                 min_pct         = 0.1,
                                 logfc_threshold = 0.25) {
  .safe_require("Seurat", ".spotlight_build_mgs")
  if (is.null(assay)) assay <- Seurat::DefaultAssay(sc_ref)

  .msg("Computing marker genes (mgs) from sc_ref for SPOTlight...")
  markers <- Seurat::FindAllMarkers(
    sc_ref,
    assay          = assay,
    group.by       = sc_labels,
    test.use       = "wilcox",
    min.pct        = min_pct,
    logfc.threshold = logfc_threshold,
    only.pos       = TRUE,
    verbose        = getOption("SpaOmni.verbose", TRUE)
  )

  if (is.null(markers) || !is.data.frame(markers) || nrow(markers) == 0L) {
    stop(
      "Could not compute marker genes for SPOTlight. ",
      "Pass a precomputed mgs data.frame via st_deconvolute(..., mgs = ...).",
      call. = FALSE
    )
  }

  if (!("gene" %in% colnames(markers))) {
    markers$gene <- rownames(markers)
  }
  if (!("cluster" %in% colnames(markers))) {
    stop("FindAllMarkers result is missing a 'cluster' column.", call. = FALSE)
  }

  logfc_col <- c("avg_log2FC", "avg_logFC")
  logfc_col <- logfc_col[logfc_col %in% colnames(markers)][1]
  if (is.na(logfc_col)) {
    stop("FindAllMarkers result has no avg_log2FC / avg_logFC column.",
         call. = FALSE)
  }

  if (!is.null(top_n) && is.finite(top_n) && top_n > 0) {
    markers <- get_top_markers(
      markers,
      top_n           = as.integer(top_n),
      p_adj_cutoff    = 0.05,
      logfc_threshold = 0,
      only_pos        = TRUE
    )
  }

  mgs <- data.frame(
    gene    = as.character(markers$gene),
    cluster = as.character(markers$cluster),
    weight  = as.numeric(markers[[logfc_col]]),
    stringsAsFactors = FALSE
  )
  mgs <- mgs[is.finite(mgs$weight) & mgs$weight > 0 & nzchar(mgs$gene), ,
             drop = FALSE]
  mgs <- mgs[!duplicated(mgs[, c("gene", "cluster"), drop = FALSE]), ,
             drop = FALSE]

  if (nrow(mgs) == 0L) {
    stop("No positive-weight markers left after filtering for SPOTlight mgs.",
         call. = FALSE)
  }

  .msg("SPOTlight mgs: ", nrow(mgs), " markers across ",
       length(unique(mgs$cluster)), " cell types")
  mgs
}

# ============================================================================
# METHOD 1 (PRIMARY): DECONVOLUTION-BASED ANNOTATION
# ============================================================================

#' Deconvolute Spatial Transcriptomics Spots (Primary Annotation Method)
#'
#' Estimates the cell type composition of every spot from a matched single-cell
#' reference. This is SpaOmni's primary annotation route for spot-based spatial
#' transcriptomics, where a single spot typically captures several cells and a
#' hard one-label-per-spot assignment would be biologically wrong.
#'
#' @param obj Seurat object with spatial transcriptomics spots.
#' @param sc_ref Seurat object with single-cell reference data.
#' @param sc_labels Character. Metadata column in \code{sc_ref} with cell type labels.
#' @param method \code{"SPOTlight"} (NMF regression, default), \code{"RCTD"}
#'   (Poisson maximum likelihood, \pkg{spacexr}), or \code{"MuSiC"}
#'   (weighted non-negative least squares).
#' @param ... Forwarded to the underlying deconvolution function
#'   (e.g. \code{doublet_mode} for RCTD). For SPOTlight, pass \code{mgs} to
#'   supply a precomputed marker table; otherwise SpaOmni builds \code{mgs}
#'   automatically from \code{sc_ref} via \code{FindAllMarkers}.
#'
#' @return Seurat object with:
#' \itemize{
#'   \item \code{obj@misc$proportions_matrix} — spot x celltype proportions (rows sum to 1);
#'   \item \code{obj@misc$deconvolution_method} — method name;
#'   \item \code{obj@misc$deconvolution_cell_types} — column ordering;
#'   \item \code{obj@misc$deconvolution_raw} — untouched backend output;
#'   \item \code{obj@misc$spotlight_mgs} — marker table used for SPOTlight (if applicable);
#'   \item \code{obj@meta.data$dominant_celltype} — argmax per spot;
#'   \item \code{obj@meta.data$deconv_score} — proportion of the dominant type (spot purity, 0-1);
#'   \item \code{obj@meta.data$deconv_entropy} — Shannon entropy of the spot mixture, scaled 0-1;
#'   \item \code{obj@meta.data$predicted.id} / \code{prediction.score.max} —
#'         aliases of \code{dominant_celltype} / \code{deconv_score}.
#' }
#'
#' @details
#' Backend requirements:
#' \itemize{
#'   \item \code{SPOTlight} — \pkg{SPOTlight}; seeded NMF on log-normalised data.
#'         Requires a marker table \code{mgs} (gene / cluster / weight). If not
#'         supplied, SpaOmni computes it from the reference automatically.
#'   \item \code{RCTD} — \pkg{spacexr}; needs raw counts and x/y coordinates in
#'         \code{obj@meta.data}. Run in \code{doublet_mode = "full"} by default
#'         so that every spot receives a full composition vector.
#'   \item \code{MuSiC} — \pkg{MuSiC}; treats every spot as a small bulk sample.
#' }
#' Rows of the returned matrix are re-normalised to sum to exactly 1 and aligned
#' with \code{colnames(obj)}.
#'
#' @seealso \code{\link{plot_st_deconv_spatial}},
#'   \code{\link{plot_st_deconv_scatterpie}},
#'   \code{\link{annotate_celltypes}},
#'   \code{\link{plot_annotated_umap}},
#'   \code{\link{plot_spatial_distribution}}
#'
#' @examples
#' \dontrun{
#' st_obj <- st_deconvolute(st_obj, sc_ref = sc_ref,
#'                          sc_labels = "cell_type", method = "SPOTlight")
#' head(st_obj@misc$proportions_matrix)
#'
#' plot_st_deconv_spatial(st_obj, save_path = "fig/deconv_spatial.pdf")
#' plot_st_deconv_scatterpie(st_obj, save_path = "fig/deconv_pie.pdf")
#' }
#'
#' @export
st_deconvolute <- function(obj, sc_ref, sc_labels,
                           method = c("SPOTlight", "RCTD", "MuSiC"), ...) {
  .validate_seurat(obj)
  .validate_seurat(sc_ref)
  .safe_require("Seurat", "st_deconvolute")
  method <- match.arg(method)

  if (!(sc_labels %in% colnames(sc_ref@meta.data))) {
    stop("sc_labels '", sc_labels, "' not found in reference metadata", call. = FALSE)
  }

  ref_labels <- as.character(sc_ref@meta.data[[sc_labels]])
  keep_ref   <- !is.na(ref_labels) & nzchar(ref_labels)
  if (!all(keep_ref)) {
    .msg("warn", sum(!keep_ref), " reference cell(s) have no label and are dropped.")
    sc_ref     <- sc_ref[, keep_ref]
    ref_labels <- ref_labels[keep_ref]
  }

  cell_types <- unique(ref_labels)
  if (length(cell_types) < 2L) {
    stop("The reference must contain at least 2 cell types.", call. = FALSE)
  }

  .msg("=== Deconvolution (", method, ") ===")
  .msg("Deconvoluting ", ncol(obj), " spots using ", method,
       " with ", length(cell_types), " reference cell types")

  st_assay <- Seurat::DefaultAssay(obj)
  sc_assay <- Seurat::DefaultAssay(sc_ref)
  # RCTD and MuSiC are count models (Poisson / NB); they must not be handed
  # SCTransform's corrected counts, which are expected counts at median depth.
  st_counts_assay <- .raw_counts_assay(obj,    context = paste0("st_deconvolute(", method, ")"))
  sc_counts_assay <- .raw_counts_assay(sc_ref, context = paste0("st_deconvolute(", method, ") reference"))
  raw_res  <- NULL
  spotlight_mgs <- NULL

  if (method == "SPOTlight") {
    .check_package("SPOTlight", "st_deconvolute with method='SPOTlight'")

    sc_counts <- .get_st_assay_data(sc_ref, assay = sc_assay, layer = "data")
    st_counts <- .get_st_assay_data(obj,    assay = st_assay, layer = "data")

    common_genes <- intersect(rownames(sc_counts), rownames(st_counts))
    if (length(common_genes) == 0L) {
      stop("No genes shared between the spatial object and the reference. ",
           "Check gene ID type (symbol vs Ensembl) and species.", call. = FALSE)
    }
    if (length(common_genes) < 1000L) {
      warning("Only ", length(common_genes),
              " genes in common between spots and reference.", call. = FALSE)
    }
    sc_counts <- sc_counts[common_genes, , drop = FALSE]
    st_counts <- st_counts[common_genes, , drop = FALSE]

    extra <- list(...)
    if (!is.null(extra$mgs)) {
      .msg("Using user-supplied mgs for SPOTlight")
      spotlight_mgs <- extra$mgs
      extra$mgs <- NULL
    } else {
      spotlight_mgs <- .spotlight_build_mgs(
        sc_ref, sc_labels = sc_labels, assay = sc_assay
      )
    }

    if (!is.data.frame(spotlight_mgs)) {
      stop("mgs must be a data.frame with gene / cluster / weight columns.",
           call. = FALSE)
    }
    need_cols <- c("gene", "cluster", "weight")
    # Allow alternate column names if gene_id/group_id/weight_id passed
    gene_id   <- if (!is.null(extra$gene_id))   extra$gene_id   else "gene"
    group_id  <- if (!is.null(extra$group_id))  extra$group_id  else "cluster"
    weight_id <- if (!is.null(extra$weight_id)) extra$weight_id else "weight"
    rename_map <- c(gene = gene_id, cluster = group_id, weight = weight_id)
    for (nm in names(rename_map)) {
      src <- rename_map[[nm]]
      if (!(nm %in% colnames(spotlight_mgs)) && src %in% colnames(spotlight_mgs)) {
        spotlight_mgs[[nm]] <- spotlight_mgs[[src]]
      }
    }
    if (!all(need_cols %in% colnames(spotlight_mgs))) {
      stop("mgs must contain columns: gene, cluster, weight ",
           "(or set gene_id / group_id / weight_id).", call. = FALSE)
    }

    spotlight_mgs$gene    <- as.character(spotlight_mgs$gene)
    spotlight_mgs$cluster <- as.character(spotlight_mgs$cluster)
    spotlight_mgs$weight  <- as.numeric(spotlight_mgs$weight)
    spotlight_mgs <- spotlight_mgs[
      spotlight_mgs$gene %in% common_genes &
        is.finite(spotlight_mgs$weight) &
        spotlight_mgs$weight > 0,
      ,
      drop = FALSE
    ]
    if (nrow(spotlight_mgs) == 0L) {
      stop("No mgs markers overlap the genes shared by spots and reference.",
           call. = FALSE)
    }

    .msg("Running SPOTlight NMF deconvolution...")
    .set_seed()
    call_args <- c(
      list(
        x      = sc_counts,
        y      = st_counts,
        groups = ref_labels,
        mgs    = spotlight_mgs
      ),
      extra
    )
    raw_res <- do.call(SPOTlight::SPOTlight, call_args)
    prop_matrix <- .extract_prop_matrix(raw_res, method)
    if (is.null(rownames(prop_matrix)) && nrow(prop_matrix) == ncol(st_counts)) {
      rownames(prop_matrix) <- colnames(st_counts)
    }

  } else if (method == "RCTD") {
    .check_package("spacexr", "st_deconvolute with method='RCTD'")

    sc_counts <- .get_st_assay_data(sc_ref, assay = sc_counts_assay, layer = "counts")
    st_counts <- .get_st_assay_data(obj,    assay = st_counts_assay, layer = "counts")

    obj    <- .ensure_spatial_xy(obj)
    .validate_coords(obj)
    coords <- data.frame(
      x = as.numeric(obj@meta.data$x),
      y = as.numeric(obj@meta.data$y),
      row.names = colnames(obj)
    )

    ref_factor <- factor(ref_labels)
    names(ref_factor) <- colnames(sc_ref)

    .msg("Building spacexr Reference / SpatialRNA objects...")
    reference <- spacexr::Reference(
      counts     = sc_counts,
      cell_types = ref_factor,
      nUMI       = Matrix::colSums(sc_counts)
    )
    puck <- spacexr::SpatialRNA(
      coords = coords,
      counts = st_counts,
      nUMI   = Matrix::colSums(st_counts)
    )

    .msg("Running RCTD deconvolution...")
    rctd_args <- list(spatialRNA = puck, reference = reference, max_cores = 1)
    extra     <- list(...)
    run_args  <- extra[names(extra) %in% c("doublet_mode")]
    rctd_args <- utils::modifyList(rctd_args, extra[!names(extra) %in% c("doublet_mode")])

    rctd    <- do.call(spacexr::create.RCTD, rctd_args)
    rctd    <- do.call(spacexr::run.RCTD,
                       c(list(RCTD = rctd), if (length(run_args)) run_args else list(doublet_mode = "full")))
    raw_res <- rctd

    weights <- rctd@results$weights
    prop_matrix <- tryCatch(
      as.matrix(spacexr::normalize_weights(weights)),
      error = function(e) as.matrix(weights)
    )

  } else if (method == "MuSiC") {
    .check_package("MuSiC", "st_deconvolute with method='MuSiC'")
    .check_package("SingleCellExperiment", "st_deconvolute with method='MuSiC'")
    .check_package("SummarizedExperiment", "st_deconvolute with method='MuSiC'")

    .msg("Converting the reference to SingleCellExperiment...")
    sc_sce <- Seurat::as.SingleCellExperiment(sc_ref)
    SummarizedExperiment::colData(sc_sce)$spaomni_celltype <- ref_labels
    SummarizedExperiment::colData(sc_sce)$spaomni_sample   <- "ref"

    bulk_mtx <- as.matrix(.get_st_assay_data(obj, assay = st_counts_assay, layer = "counts"))

    .msg("Running MuSiC deconvolution...")
    raw_res <- MuSiC::music_prop(
      bulk.mtx = bulk_mtx,
      sc.sce   = sc_sce,
      clusters = "spaomni_celltype",
      samples  = "spaomni_sample",
      ...
    )
    prop_matrix <- .extract_prop_matrix(raw_res, method)
  }

  prop_matrix <- as.matrix(prop_matrix)
  storage.mode(prop_matrix) <- "double"

  if (is.null(colnames(prop_matrix))) {
    stop("The ", method, " result has no cell type column names.", call. = FALSE)
  }

  # --- Align rows with the object's spots ------------------------------------
  cells <- colnames(obj)
  if (!is.null(rownames(prop_matrix))) {
    shared <- intersect(cells, rownames(prop_matrix))
    if (length(shared) == 0L) {
      stop("Deconvolution output row names do not match any spot barcode.", call. = FALSE)
    }
    if (length(shared) < length(cells)) {
      .msg("warn", length(cells) - length(shared),
           " spot(s) were not deconvoluted (filtered by the backend) and get NA.")
      pad <- matrix(NA_real_, nrow = length(setdiff(cells, shared)), ncol = ncol(prop_matrix),
                    dimnames = list(setdiff(cells, shared), colnames(prop_matrix)))
      prop_matrix <- rbind(prop_matrix[shared, , drop = FALSE], pad)
    }
    prop_matrix <- prop_matrix[cells, , drop = FALSE]
  } else if (nrow(prop_matrix) == length(cells)) {
    rownames(prop_matrix) <- cells
  } else {
    stop("Deconvolution returned ", nrow(prop_matrix), " rows for ",
         length(cells), " spots.", call. = FALSE)
  }

  ok <- stats::complete.cases(prop_matrix)
  if (!any(ok)) {
    stop("Every spot has a missing proportion vector; the ", method,
         " run produced no usable result.", call. = FALSE)
  }
  prop_matrix[ok, ] <- .normalize_prop_rows(prop_matrix[ok, , drop = FALSE])

  dominant <- rep(NA_character_, nrow(prop_matrix))
  purity   <- rep(NA_real_, nrow(prop_matrix))
  entropy  <- rep(NA_real_, nrow(prop_matrix))

  dominant[ok] <- colnames(prop_matrix)[max.col(prop_matrix[ok, , drop = FALSE], ties.method = "first")]
  purity[ok]   <- apply(prop_matrix[ok, , drop = FALSE], 1, max)
  entropy[ok]  <- .prop_entropy(prop_matrix[ok, , drop = FALSE])

  obj@misc$proportions_matrix       <- prop_matrix
  obj@misc$deconvolution_method     <- method
  obj@misc$deconvolution_cell_types <- colnames(prop_matrix)
  obj@misc$deconvolution_raw        <- raw_res
  if (!is.null(spotlight_mgs)) {
    obj@misc$spotlight_mgs <- spotlight_mgs
  }

  obj@meta.data$dominant_celltype    <- dominant
  obj@meta.data$deconv_score         <- purity
  obj@meta.data$deconv_entropy       <- entropy
  # Aliases so the generic confidence plots keep their default arguments.
  obj@meta.data$predicted.id         <- dominant
  obj@meta.data$prediction.score.max <- purity

  .msg("Deconvolution complete. Proportions matrix stored in misc$proportions_matrix")
  .msg("Mean spot purity: ", round(mean(purity, na.rm = TRUE), 3),
       " | mean mixing entropy: ", round(mean(entropy, na.rm = TRUE), 3))

  obj
}

#' Spatial Maps of Deconvolution Proportions
#'
#' One publication-ready spatial panel per cell type, coloured by its estimated
#' proportion. All panels share a common 0-1 colour scale so that abundances are
#' directly comparable across cell types.
#'
#' @param obj Seurat object processed by \code{\link{st_deconvolute}()}.
#' @param celltypes Character vector or NULL. Cell types to draw. \code{NULL}
#'   draws every cell type in the deconvolution result.
#' @param coords_cols Character vector of x/y coordinate columns.
#'   Default \code{c("x", "y")}.
#' @param point_size Numeric. Spot size. Default 1.
#' @param ncol Numeric or NULL. Panels per row. \code{NULL} picks a near-square
#'   layout.
#' @param common_scale Logical. Share one colour scale across panels
#'   (recommended for figures: panel-wise scales make a cell type present at 2\%
#'   look identical to one present at 60\%). The shared scale runs from 0 to the
#'   largest proportion observed in any panel, not to 1. Default \code{TRUE}.
#' @param trim Numeric in \code{[0, 0.5)}. Winsorise the upper tail at this
#'   quantile. Applied to the shared maximum when \code{common_scale = TRUE} and
#'   per panel otherwise. Default 0.
#' @param save_path Character or NULL. File to write (pdf / png / tiff).
#'
#' @return A \code{patchwork} object.
#'
#' @seealso \code{\link{st_deconvolute}}, \code{\link{plot_st_deconv_scatterpie}}
#'
#' @examples
#' \dontrun{
#' plot_st_deconv_spatial(st_obj, ncol = 4,
#'                        save_path = "fig/deconv_spatial.pdf")
#' plot_st_deconv_spatial(st_obj, celltypes = c("Tumor", "T cells"))
#' }
#'
#' @export
plot_st_deconv_spatial <- function(obj,
                                   celltypes    = NULL,
                                   coords_cols  = c("x", "y"),
                                   point_size = NULL,
                                   ncol         = NULL,
                                   common_scale = TRUE,
                                   trim         = 0,
                                   save_path    = NULL) {
  .validate_seurat(obj)
  pt_auto <- is.null(point_size)
  point_size <- .resolve_pt_size(point_size, ncol(obj), base = 1)
  .safe_require(c("ggplot2", "patchwork"), "plot_st_deconv_spatial")

  props <- .get_deconv_props(obj, celltypes = celltypes)
  obj   <- .ensure_spatial_xy(obj)

  if (!all(coords_cols %in% colnames(obj@meta.data))) {
    stop("Spatial coordinate columns not found in obj@meta.data: ",
         paste(coords_cols, collapse = ", "), call. = FALSE)
  }

  coords <- obj@meta.data[rownames(props), coords_cols, drop = FALSE]
  ramp   <- .anno_ramp_prop()
  types  <- colnames(props)

  # A shared scale is what makes the panels comparable, but it does not have to
  # run to 1. Whether any spot is near-pure depends on the reference: with a
  # fine-grained one no cell type may exceed ~0.3, and anchoring the ramp at 1
  # then spends two thirds of it on values that cannot occur, leaving every
  # panel uniformly near-white. Share the observed maximum instead -- still one
  # scale, still comparable, but the ramp covers the range the data occupy.
  # `trim` pulls the shared upper bound in when a handful of near-pure spots
  # would otherwise pin it; values above are squished, not dropped.
  limits <- NULL
  if (isTRUE(common_scale)) {
    upper <- if (trim > 0) {
      stats::quantile(as.numeric(as.matrix(props)), 1 - trim, na.rm = TRUE)
    } else {
      max(as.numeric(as.matrix(props)), na.rm = TRUE)
    }
    limits <- c(0, max(upper, .Machine$double.eps))
  }

  if (is.null(ncol)) {
    ncol <- max(1L, min(4L, ceiling(sqrt(length(types)))))
  }
  ncol <- max(1L, min(as.integer(ncol), length(types)))

  xs <- as.numeric(coords[[coords_cols[1]]])
  ys <- as.numeric(coords[[coords_cols[2]]])
  # Small multiples: the panel is a fraction of a full map, so size the canvas
  # and the dots from the panel, not from the whole figure.
  panel_in <- if (ncol >= 4L) 2.6 else if (ncol == 3L) 3 else 3.6
  leg_in <- if (isTRUE(common_scale)) 1.2 else 0
  canvas <- .spatial_facet_canvas(xs, ys, n_panels = length(types), ncol = ncol,
                                  legend_in = leg_in, panel_in = panel_in,
                                  extra_h = 0.9, strip_h = 0.32)
  if (isTRUE(pt_auto)) {
    point_size <- .auto_pt_size_xy(xs, ys, width_in = panel_in)
  }
  # Without a shared bar every panel carries its own; give each one the room.
  if (!isTRUE(common_scale)) {
    canvas[["width"]] <- canvas[["width"]] + ncol * 0.9
  }
  n_draw <- length(xs) * length(types)
  base_sz <- .spaomni_opt("base_size")

  plots <- lapply(types, function(ct) {
    value <- as.numeric(props[, ct])
    lim   <- limits
    if (is.null(lim)) {
      upper <- if (trim > 0) stats::quantile(value, 1 - trim, na.rm = TRUE) else max(value, na.rm = TRUE)
      lim   <- c(0, max(upper, .Machine$double.eps))
      value <- pmin(value, lim[2])
    }

    plot_df <- data.frame(x = xs, y = ys, value = value)
    plot_df <- plot_df[stats::complete.cases(plot_df), , drop = FALSE]
    plot_df <- plot_df[order(plot_df$value), , drop = FALSE]  # high-abundance spots on top

    ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$value)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = point_size, shape = 16, stroke = 0),
        n_draw
      ) +
      ggplot2::scale_colour_gradientn(
        colours = ramp,
        limits  = lim,
        oob     = scales::squish,
        name    = "Proportion",
        guide   = .colourbar(barheight = if (isTRUE(common_scale)) 8 else 4)
      ) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::labs(title = ct) +
      .anno_theme_spatial() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = base_sz - 1, face = "bold",
                                           margin = ggplot2::margin(b = 2)),
        plot.margin = ggplot2::margin(3, 4, 3, 4)
      )
  })
  names(plots) <- types

  p <- patchwork::wrap_plots(plots, ncol = ncol)
  if (isTRUE(common_scale)) {
    p <- p + patchwork::plot_layout(guides = "collect")
  }
  p <- p + patchwork::plot_annotation(
    title    = "Spot-level cell type composition",
    subtitle = sprintf("Deconvolution: %s; %d cell types, %s; %s",
                       obj@misc$deconvolution_method %||% "unknown",
                       length(types),
                       .count_label(nrow(props), .obs_unit(obj)),
                       if (isTRUE(common_scale)) "one shared colour scale"
                       else "each panel on its own scale"),
    theme    = theme_spaomni()
  )

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}


#' Spatial Scatterpie of Deconvolution Proportions
#'
#' The canonical deconvolution figure: one pie chart per spot, drawn at its
#' tissue coordinates, with wedge sizes equal to the estimated cell type
#' proportions. Pie radius is derived from the median nearest-neighbour distance
#' so neighbouring spots tile the tissue without overlapping.
#'
#' @param obj Seurat object processed by \code{\link{st_deconvolute}()}.
#' @param celltypes Character vector or NULL. Cell types to show. \code{NULL}
#'   keeps the \code{max_celltypes} most abundant and collapses the rest into
#'   \code{"Other"}.
#' @param coords_cols Character vector of x/y coordinate columns.
#' @param max_celltypes Integer. Maximum number of wedges before collapsing into
#'   \code{"Other"}. Default 12 (more than that is unreadable in print).
#' @param max_pies Integer or NULL. Maximum number of pies to draw. When the
#'   object has more spots than this, spots are pooled onto a regular grid and
#'   each bin is drawn as one pie of the mean composition. Default 800; set
#'   \code{NULL} to force one pie per spot.
#' @param radius Numeric or NULL. Pie radius in coordinate units. \code{NULL}
#'   estimates it from the spot lattice (or from the grid pitch when pooled).
#' @param radius_scale Numeric. Multiplier applied to the estimated radius.
#'   Default 1.
#' @param colors Named character vector or NULL. Cell type colours.
#' @param border_color Character or NA. Wedge outline colour. Default \code{NA}.
#' @param save_path Character or NULL.
#'
#' @return ggplot2 object.
#'
#' @details
#' Requires the \pkg{scatterpie} package.
#'
#' @examples
#' \dontrun{
#' plot_st_deconv_scatterpie(st_obj, max_celltypes = 8,
#'                           save_path = "fig/deconv_scatterpie.pdf")
#' }
#'
#' @export
plot_st_deconv_scatterpie <- function(obj,
                                      celltypes     = NULL,
                                      coords_cols   = c("x", "y"),
                                      max_celltypes = 12,
                                      max_pies      = 800,
                                      radius        = NULL,
                                      radius_scale  = 1,
                                      colors        = NULL,
                                      border_color  = NA,
                                      save_path     = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_st_deconv_scatterpie")

  if (!requireNamespace("scatterpie", quietly = TRUE)) {
    stop(
      "Package 'scatterpie' is required for plot_st_deconv_scatterpie(). ",
      "Install it with install.packages('scatterpie').",
      call. = FALSE
    )
  }

  props <- .get_deconv_props(obj, celltypes = celltypes,
                             max_celltypes = if (is.null(celltypes)) max_celltypes else NULL,
                             collapse_other = is.null(celltypes))
  props <- .normalize_prop_rows(props)

  obj <- .ensure_spatial_xy(obj)
  if (!all(coords_cols %in% colnames(obj@meta.data))) {
    stop("Spatial coordinate columns not found in obj@meta.data: ",
         paste(coords_cols, collapse = ", "), call. = FALSE)
  }

  coords <- obj@meta.data[rownames(props), coords_cols, drop = FALSE]
  types  <- colnames(props)

  plot_df <- data.frame(
    x = as.numeric(coords[[coords_cols[1]]]),
    y = as.numeric(coords[[coords_cols[2]]]),
    stringsAsFactors = FALSE
  )
  plot_df <- cbind(plot_df, as.data.frame(props))
  colnames(plot_df) <- c("x", "y", types)
  plot_df <- plot_df[stats::complete.cases(plot_df), , drop = FALSE]

  if (nrow(plot_df) == 0L) {
    stop("No spot has both coordinates and a deconvolution result.", call. = FALSE)
  }

  # A pie is only readable if it is at least a few millimetres across. A whole
  # Visium-HD-scale section drawn one pie per spot puts ~29000 glyphs on a
  # 7-inch canvas, each about two pixels wide: the wedges alias down to a single
  # arbitrary colour and the figure becomes a worse version of the cell-type
  # map, showing composition nowhere. Above `max_pies`, spots are pooled onto a
  # regular grid and each bin gets one pie of the mean composition, which is the
  # quantity the glyph can actually resolve.
  n_spots <- nrow(plot_df)
  binned <- FALSE
  if (!is.null(max_pies) && is.finite(max_pies) && n_spots > max_pies) {
    x_span <- diff(range(plot_df$x)); y_span <- diff(range(plot_df$y))
    aspect <- if (y_span > 0) x_span / y_span else 1
    n_x <- max(1L, round(sqrt(max_pies * aspect)))
    n_y <- max(1L, ceiling(max_pies / n_x))
    # +1 breakpoint per axis; `include.lowest` keeps the leftmost spot in bin 1.
    bx <- cut(plot_df$x, breaks = n_x, labels = FALSE, include.lowest = TRUE)
    by <- cut(plot_df$y, breaks = n_y, labels = FALSE, include.lowest = TRUE)
    key <- paste(bx, by, sep = "_")
    agg <- stats::aggregate(plot_df[, types, drop = FALSE], by = list(bin = key),
                            FUN = mean, na.rm = TRUE)
    centres <- stats::aggregate(plot_df[, c("x", "y")], by = list(bin = key),
                                FUN = mean, na.rm = TRUE)
    n_pooled <- as.integer(table(key)[agg$bin])
    plot_df <- data.frame(x = centres$x[match(agg$bin, centres$bin)],
                          y = centres$y[match(agg$bin, centres$bin)],
                          stringsAsFactors = FALSE)
    plot_df <- cbind(plot_df, agg[, types, drop = FALSE])
    plot_df$n_spots <- n_pooled
    # Pitch, not nearest-neighbour distance: the pies now sit on the grid.
    pitch <- min(if (n_x > 1L) x_span / n_x else x_span,
                 if (n_y > 1L) y_span / n_y else y_span)
    if (is.null(radius)) radius <- pitch * 0.45
    binned <- TRUE
  }

  if (is.null(radius)) {
    radius <- .anno_spot_radius(plot_df[, c("x", "y")], frac = 0.5)
  }
  radius <- radius * radius_scale
  plot_df$radius <- radius

  if (is.null(colors)) {
    # Name-keyed, registry-aware colours: the same cell type is the same colour
    # here as on the cell-type map, and "Other" is the neutral grey.
    colors <- .palette_for_levels(types)
  } else {
    missing_ct <- setdiff(types, names(colors))
    if (length(missing_ct) > 0) {
      stop("Missing colors for: ", paste(missing_ct, collapse = ", "), call. = FALSE)
    }
    colors <- colors[types]
  }

  # Escape column names so scatterpie's NSE handles spaces / dashes safely.
  safe_names <- make.names(types, unique = TRUE)
  names(colors) <- safe_names
  colnames(plot_df)[match(types, colnames(plot_df))] <- safe_names

  leg_in <- .legend_width_in(types, ncol = .legend_ncol(length(types)),
                             title = "Cell type")
  canvas <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = leg_in,
                            panel_in = 6.2, max_panel_h = 7)

  p <- ggplot2::ggplot() +
    scatterpie::geom_scatterpie(
      # scatterpie resolves the x/y/r mapping by deparsing it and looking the
      # result up as a column name, so the `.data` pronoun cannot be used here
      # (it would search for a column literally called ".data$x").
      ggplot2::aes(x = x, y = y, r = radius),
      data      = plot_df,
      cols      = safe_names,
      color     = border_color,
      linewidth = 0.05
    ) +
    ggplot2::scale_fill_manual(values = colors, breaks = safe_names,
                               labels = types, name = "Cell type") +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.015)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.015)) +
    ggplot2::labs(
      title    = "Spot composition (scatterpie)",
      subtitle = paste0("Deconvolution: ", obj@misc$deconvolution_method %||% "unknown",
                        "; ", .count_label(n_spots, .obs_unit(obj)), ", ",
                        length(types), " cell types",
                        if (binned)
                          sprintf("\nPooled into %s grid bins (median %d %s per bin)",
                                  format(nrow(plot_df), big.mark = ","),
                                  as.integer(stats::median(plot_df$n_spots)),
                                  .plural(.obs_unit(obj), 2))
                        else "")
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(
      ncol = .legend_ncol(length(types)),
      override.aes = list(colour = NA)
    )) +
    .anno_theme_spatial()

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]] + if (binned) 0.2 else 0)
  p
}


#' Annotate Cell Types Manually by Cluster
#'
#' Applies a user-supplied cluster-to-celltype dictionary to all cells/spots in
#' a clustered Seurat object. Use after reviewing markers with
#' \code{\link{st_deg}()} and the \code{plot_marker_*} helpers. The annotation
#' is written to \code{obj@meta.data$celltype} (or whatever
#' \code{celltype_column} resolves to).
#'
#' @param obj Clustered Seurat object.
#' @param cluster_ids Vector of cluster IDs (typically integers).
#' @param celltype_labels Character vector of cell type labels. Length must
#'   equal \code{length(cluster_ids)}.
#' @param cluster_column Character. Metadata column containing cluster IDs.
#'   Default: \code{"seurat_clusters"}.
#' @param celltype_column Character. Output metadata column. Default: \code{"celltype"}.
#' @param unknown_label Character. Label for clusters not present in the
#'   mapping. Default: \code{"Unknown"}.
#'
#' @return Seurat object with \code{celltype_column} added to metadata.
#'
#' @seealso \code{\link{st_deconvolute}},
#'   \code{\link{plot_annotated_umap}}, \code{\link{plot_spatial_distribution}}
#'
#' @examples
#' \dontrun{
#' cluster_ids     <- c(0, 1, 2)
#' celltype_labels <- c("T cells", "B cells", "Macrophages")
#' st_obj <- annotate_celltypes(
#'   st_obj,
#'   cluster_ids     = cluster_ids,
#'   celltype_labels = celltype_labels,
#'   cluster_column  = "seurat_clusters"
#' )
#' table(st_obj$celltype)
#' }
#'
#' @export
annotate_celltypes <- function(obj,
                               cluster_ids,
                               celltype_labels,
                               cluster_column = "seurat_clusters",
                               celltype_column = "celltype",
                               unknown_label = "Unknown") {
  .validate_seurat(obj)

  if (!(cluster_column %in% colnames(obj@meta.data))) {
    stop("cluster_column '", cluster_column, "' not found in obj@meta.data.", call. = FALSE)
  }

  if (length(cluster_ids) != length(celltype_labels)) {
    stop("cluster_ids and celltype_labels must have the same length.", call. = FALSE)
  }

  cluster_map    <- stats::setNames(as.character(celltype_labels), as.character(cluster_ids))
  cluster_values <- as.character(obj@meta.data[[cluster_column]])
  celltypes      <- cluster_map[cluster_values]
  celltypes[is.na(celltypes)] <- unknown_label

  obj@meta.data[[celltype_column]] <- unname(celltypes)

  unmapped <- setdiff(unique(cluster_values), names(cluster_map))
  if (length(unmapped) > 0) {
    .msg("warn", length(unmapped), " cluster(s) had no mapping and became '",
         unknown_label, "': ", paste(unmapped, collapse = ", "))
  }

  .msg("Added cell type annotation to obj@meta.data$", celltype_column)
  .msg("Cell types: ", paste(sort(unique(obj@meta.data[[celltype_column]])), collapse = ", "))

  obj
}


#' Dot Plot of Top Marker Expression
#'
#' Creates a bubble dot plot showing average marker expression and percent
#' expressed across clusters or other metadata groups. When a DEG data.frame
#' is passed, markers are split by cluster automatically so the dot plot is
#' faceted per cluster.
#'
#' @param obj Seurat object.
#' @param markers Character vector, named marker list, or DEG data.frame
#'   (same forms accepted by \code{\link{plot_marker_dotplot}} /
#'   \code{\link{plot_marker_heatmap}}).
#' @param assay Character or NULL. Assay to use.
#' @param group_by Character. Metadata column for grouping. Default:
#'   \code{"seurat_clusters"}.
#' @param top_n Numeric. Markers per cluster (DEG input only). Default: 3.
#' @param p_adj_cutoff Numeric or NULL. Adjusted p-value cutoff (DEG input only).
#' @param logfc_threshold Numeric. Minimum log fold-change (DEG input only).
#' @param only_pos Logical. Keep only positive markers (DEG input only).
#' @param cluster_col Character. Cluster column name (DEG input only).
#' @param gene_col Character. Gene column name (DEG input only).
#' @param dot_scale Numeric. Maximum dot size. Default: 6.
#' @param expr_colors Character vector. Continuous color ramp for average
#'   expression.
#' @param save_path Character or NULL.
#' @param save_width Numeric or NULL. Plot width (in). Auto-calculated if NULL.
#' @param save_height Numeric or NULL. Plot height (in). Auto-calculated if NULL.
#'
#' @return ggplot2 object.
#'
#' @examples
#' \dontrun{
#' # Direct from DEG table — automatic per-cluster facets
#' plot_marker_dotplot(st_obj, st_markers, top_n = 3,
#'                     save_path = "top_deg_dotplot.png")
#' }
#'
#' @export
plot_marker_dotplot <- function(obj,
                                markers,
                                assay           = NULL,
                                group_by        = "seurat_clusters",
                                top_n           = 3,
                                p_adj_cutoff    = 0.05,
                                logfc_threshold = 0,
                                only_pos        = TRUE,
                                cluster_col     = "cluster",
                                gene_col        = "gene",
                                dot_scale       = 6,
                                expr_colors     = c("#2166AC", "#F7F7F7", "#B2182B"),
                                save_path       = NULL,
                                save_width      = NULL,
                                save_height     = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_marker_dotplot")

  if (is.null(assay)) assay <- Seurat::DefaultAssay(obj)

  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("group_by '", group_by, "' not found in obj@meta.data.", call. = FALSE)
  }

  # DEG data.frame -> list (facet per cluster). vector / list pass through.
  markers <- .coerce_markers(
    obj, markers,
    output = if (is.data.frame(markers) || is.list(markers)) "list" else "vector",
    assay = assay,
    top_n = top_n, p_adj_cutoff = p_adj_cutoff,
    logfc_threshold = logfc_threshold, only_pos = only_pos,
    cluster_col = cluster_col, gene_col = gene_col
  )

  if (is.list(markers)) {
    # A list keyed by cluster ids arrives in whatever order the caller built it
    # (often 0, 1, 10, 11, ..., 2); show the facets in the same natural order as
    # the rows so the block diagonal stays a diagonal.
    grp_vals <- unique(as.character(obj@meta.data[[group_by]]))
    if (!is.null(names(markers)) && all(names(markers) %in% grp_vals)) {
      markers <- markers[.plot_level_order(names(markers))]
    }
    used <- character(0)
    for (i in seq_along(markers)) {
      markers[[i]] <- markers[[i]][!markers[[i]] %in% used]
      used <- c(used, markers[[i]])
    }
    markers <- markers[lengths(markers) > 0]
  }

  feature_count <- if (is.list(markers)) {
    length(unique(unlist(markers, use.names = FALSE)))
  } else {
    length(markers)
  }

  old_assay <- Seurat::DefaultAssay(obj)
  on.exit(Seurat::DefaultAssay(obj) <- old_assay, add = TRUE)
  Seurat::DefaultAssay(obj) <- assay

  default_cols <- missing(expr_colors)
  expr_ramp <- if (default_cols) .div_ramp_colours else expr_colors

  p <- Seurat::DotPlot(
    obj,
    features  = markers,
    assay     = assay,
    group.by  = group_by,
    dot.scale = dot_scale
  ) +
    # DotPlot's colour is expression scaled across groups, so 0 is "average for
    # this gene" -- the value a diverging ramp's white midpoint should mark.
    ggplot2::scale_color_gradientn(
      colors = grDevices::colorRampPalette(expr_ramp)(256),
      rescaler = function(x, to = c(0, 1), from = range(x, na.rm = TRUE)) {
        scales::rescale_mid(x, to = to, from = from, mid = 0)
      }
    ) +
    ggplot2::scale_size(range = c(0, dot_scale), name = "Percent\nexpressed",
                        labels = function(x) paste0(round(x), "%")) +
    # A discrete y axis draws its first group at the bottom while the gene
    # blocks run left to right, so the block diagonal came out as an
    # anti-diagonal. Reversing the rows puts the first group top-left.
    ggplot2::scale_y_discrete(limits = rev) +
    ggplot2::labs(
      title    = "Marker expression across clusters",
      subtitle = sprintf("%d %s, grouped by %s", feature_count,
                         .plural("gene", feature_count),
                         .lower_first(.pretty_label(group_by))),
      # The subtitle already names the grouping and every tick is one of its
      # levels; a raw column name as the axis title says it a third time.
      x = NULL, y = NULL
    ) +
    # Seurat's DotPlot sets both legend titles through guides(), which outranks
    # scale(name = ) and labs() alike -- the scale titles set above never
    # reached the figure, which shipped with Seurat's Title Case defaults.
    ggplot2::guides(
      size  = ggplot2::guide_legend(title = "Percent\nexpressed", order = 1,
                                    override.aes = list(colour = "grey30")),
      color = .colourbar(barheight = 5)
    ) +
    ggplot2::labs(colour = "Average\nexpression\n(z-score)") +
    .anno_theme() +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1,
                                              face = "italic"),
      strip.text      = ggplot2::element_text(size = .spaomni_opt("base_size") - 2),
      strip.clip      = "off",
      panel.spacing.x = grid::unit(2, "pt"),
      legend.position = "right"
    )

  # Size the canvas from the content: a fixed pitch per gene column and per
  # group row keeps the dots round and the labels at their theme size, instead
  # of scaling the type with an ever larger canvas.
  grp_lv <- unique(as.character(obj@meta.data[[group_by]]))
  grp_lv <- grp_lv[!is.na(grp_lv)]
  n_grp <- length(grp_lv)
  n_facets <- if (is.list(markers)) length(markers) else 1L
  gene_names <- if (is.list(markers)) unlist(markers, use.names = FALSE) else markers
  width  <- if (is.null(save_width)) {
    0.25 * feature_count + 0.05 * n_facets + .text_width_in(grp_lv) + 2.2
  } else save_width
  height <- if (is.null(save_height)) {
    0.27 * n_grp + 0.71 * .text_width_in(gene_names) + 1.5 +
      (if (n_facets > 1L) 0.3 else 0)
  } else save_height
  width <- max(5, width)
  height <- max(3.8, height)

  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p
}


#' Marker Heatmap
#'
#' Creates a heatmap of average marker expression per cluster.
#' Accepts a DEG data.frame directly (top markers per cluster are extracted
#' internally), or a pre-curated vector / list.
#'
#' @details
#' If the \pkg{pheatmap} package is installed, a \code{pheatmap} object is
#' returned (and optionally written to disk via grid graphics). Otherwise a
#' ggplot2 tile heatmap is returned as fallback. Z-scored values use a symmetric
#' diverging scale centred on zero so that enrichment and depletion are equally
#' readable in print.
#'
#' @param obj Seurat object.
#' @param top_markers Character vector, marker list, or DEG data.frame.
#' @param assay Character or NULL. Assay to use.
#' @param group_by Character. Metadata column for grouping. Default:
#'   \code{"seurat_clusters"}.
#' @param layer Character. Data layer used for averaging (default \code{"data"}).
#' @param scale_rows Logical. Z-score each marker across clusters. Default \code{TRUE}.
#' @param top_n Numeric. Markers per cluster (DEG input only). Default: 3.
#' @param p_adj_cutoff Numeric or NULL. Adjusted p-value cutoff (DEG input only).
#' @param logfc_threshold Numeric. Minimum log fold-change (DEG input only).
#' @param only_pos Logical. Keep only positive markers (DEG input only).
#' @param save_path Character or NULL.
#'
#' @return \code{pheatmap} object (preferred) or ggplot2 fallback.
#'
#' @examples
#' \dontrun{
#' plot_marker_heatmap(st_obj, st_markers, top_n = 3,
#'                     save_path = "marker_heatmap.png")
#' }
#'
#' @export
plot_marker_heatmap <- function(obj,
                                top_markers,
                                assay           = NULL,
                                group_by        = "seurat_clusters",
                                layer           = "data",
                                scale_rows      = TRUE,
                                top_n           = 3,
                                p_adj_cutoff    = 0.05,
                                logfc_threshold = 0,
                                only_pos        = TRUE,
                                save_path       = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_marker_heatmap")

  if (is.null(assay)) assay <- Seurat::DefaultAssay(obj)

  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("group_by '", group_by, "' not found in obj@meta.data.", call. = FALSE)
  }

  genes <- .coerce_markers(
    obj, top_markers, output = "vector", assay = assay,
    top_n = top_n, p_adj_cutoff = p_adj_cutoff,
    logfc_threshold = logfc_threshold, only_pos = only_pos
  )

  expr <- .get_st_assay_data(obj, assay = assay, layer = layer)

  missing_genes <- setdiff(genes, rownames(expr))
  if (length(missing_genes) > 0) {
    stop("Markers not found in expression matrix: ", paste(missing_genes, collapse = ", "), call. = FALSE)
  }

  expr <- expr[genes, , drop = FALSE]

  clusters <- as.character(obj@meta.data[[group_by]])
  keep     <- !is.na(clusters)
  expr     <- expr[, keep, drop = FALSE]
  clusters <- clusters[keep]
  cluster_levels <- .plot_level_order(clusters)

  .cluster_row_means <- function(mat, cell_idx) {
    sub <- mat[, cell_idx, drop = FALSE]
    if (requireNamespace("Matrix", quietly = TRUE) && methods::is(sub, "Matrix")) {
      return(Matrix::rowMeans(sub))
    }
    rowMeans(as.matrix(sub))
  }

  mat <- sapply(cluster_levels, function(cl) {
    .cluster_row_means(expr, which(clusters == cl))
  })
  mat <- as.matrix(mat)
  rownames(mat) <- genes
  # "Cluster_0" printed an identifier; numeric groups read better as
  # "Cluster 0", named groups (cell types) as themselves.
  colnames(mat) <- if (all(grepl("^[0-9]+$", cluster_levels))) {
    paste("Cluster", cluster_levels)
  } else {
    cluster_levels
  }

  if (isTRUE(scale_rows)) {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }

  heat_cols <- if (isTRUE(scale_rows)) .anno_ramp_div(100) else .anno_ramp_expr(100)

  # Colour scale only: z-scores are capped at +/-2 (values beyond take the end
  # colour) so a single outlier cluster does not wash every other tile out to
  # white. Clustering below uses the uncapped matrix.
  z_cap <- 2
  breaks <- NULL
  mat_col <- mat
  if (isTRUE(scale_rows)) {
    breaks  <- seq(-z_cap, z_cap, length.out = length(heat_cols) + 1)
    mat_col <- pmin(pmax(mat, -z_cap), z_cap)
  }
  main_title <- if (isTRUE(scale_rows)) {
    sprintf("Marker heatmap (row z-score, capped at \u00b1%g)", z_cap)
  } else {
    "Marker heatmap (mean expression)"
  }

  # Near-square tiles at a fixed pitch; the canvas follows the matrix instead
  # of the matrix being stretched to a fixed canvas.
  cell_pt <- 12
  row_lab_in <- .text_width_in(rownames(mat), 8)
  col_lab_in <- .text_width_in(colnames(mat), 9)
  tree_pt <- 36
  width  <- (ncol(mat) * cell_pt + tree_pt) / 72 + row_lab_in + 1.3
  width  <- max(width, .text_width_in(main_title, 11) + 0.6)
  height <- (nrow(mat) * cell_pt + tree_pt) / 72 + 0.71 * col_lab_in + 0.9

  if (requireNamespace("pheatmap", quietly = TRUE)) {
    hc_rows <- if (nrow(mat) > 2L) stats::hclust(stats::dist(mat), "ward.D2") else FALSE
    hc_cols <- if (ncol(mat) > 2L) stats::hclust(stats::dist(t(mat)), "ward.D2") else FALSE
    p <- pheatmap::pheatmap(
      mat_col,
      color             = heat_cols,
      breaks            = breaks,
      cluster_rows      = hc_rows,
      cluster_cols      = hc_cols,
      treeheight_row    = tree_pt,
      treeheight_col    = tree_pt,
      border_color      = "white",
      cellwidth         = cell_pt,
      cellheight        = cell_pt,
      fontsize          = 9,
      fontsize_row      = 8,
      fontsize_col      = 9,
      angle_col         = 45,
      main              = main_title,
      silent            = TRUE
    )
    p <- .save_plot_if_requested(p, save_path, width = width, height = height)
    return(p)
  }

  plot_df <- as.data.frame(as.table(mat_col), stringsAsFactors = FALSE)
  colnames(plot_df) <- c("Marker", "Cluster", "Expression")
  plot_df$Marker  <- factor(plot_df$Marker,  levels = rev(rownames(mat)))
  plot_df$Cluster <- factor(plot_df$Cluster, levels = colnames(mat))

  fill_scale <- if (isTRUE(scale_rows)) {
    ggplot2::scale_fill_gradientn(colours = heat_cols, limits = c(-z_cap, z_cap),
                                  oob = scales::squish,
                                  name = sprintf("z-score\n(capped \u00b1%g)", z_cap),
                                  guide = .colourbar())
  } else {
    ggplot2::scale_fill_gradientn(colours = heat_cols, name = "Mean\nexpression",
                                  guide = .colourbar())
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$Cluster, y = .data$Marker,
                                             fill = .data$Expression)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    fill_scale +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = if (isTRUE(scale_rows)) "Marker heatmap (row z-score)" else "Marker heatmap",
      x = NULL, y = NULL
    ) +
    .anno_theme() +
    ggplot2::theme(
      axis.ticks  = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      axis.text.y = ggplot2::element_text(size = 8, face = "italic")
    )

  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p
}



#' Visualize Marker Expression in Spatial Coordinates
#'
#' Creates spatial coordinate plots for selected markers.
#'
#' @param obj Seurat object with x/y coordinates in metadata.
#' @param markers Character vector, named marker list, or DEG data.frame.
#'   Ignored when \code{features} is supplied.
#' @param features Character vector or NULL. If provided, these genes are
#'   plotted directly (no \code{top_n} / DEG filtering).
#' @param assay Character or NULL. Assay to use.
#' @param top_n Numeric. Markers per cluster when \code{markers} is a DEG
#'   data.frame. Default: 3.
#' @param max_genes Numeric. Cap on total unique genes after automatic
#'   selection. Default: 15. Ignored when \code{features} is supplied.
#' @param p_adj_cutoff Numeric or NULL. Adjusted p-value cutoff (DEG input only).
#' @param logfc_threshold Numeric. Minimum log fold-change (DEG input only).
#' @param only_pos Logical. Keep only positive markers (DEG input only).
#' @param coords_cols Character vector of x/y coordinate columns. Default
#'   \code{c("x", "y")}.
#' @param point_size Numeric. Point size. Default 1.2.
#' @param ncol Numeric. Number of panels per row. Default: 3.
#' @param save_path Character or NULL.
#'
#' @return A \code{patchwork} object combining per-marker spatial panels.
#'
#' @examples
#' \dontrun{
#' plot_spatial_markers(st_obj, st_markers, top_n = 3)
#' plot_spatial_markers(st_obj, features = c("CD3D", "CD19", "CD68"))
#' }
#'
#' @export
plot_spatial_markers <- function(obj,
                                 markers         = NULL,
                                 features        = NULL,
                                 assay           = NULL,
                                 top_n           = 3,
                                 max_genes       = 15,
                                 p_adj_cutoff    = 0.05,
                                 logfc_threshold = 0,
                                 only_pos        = TRUE,
                                 coords_cols     = c("x", "y"),
                                 point_size = NULL,
                                 ncol            = 3,
                                 save_path       = NULL) {
  .validate_seurat(obj)
  pt_auto <- is.null(point_size)
  point_size <- .resolve_pt_size(point_size, ncol(obj), base = 1.2)
  .safe_require(c("Seurat", "ggplot2", "patchwork"), "plot_spatial_markers")

  if (!all(coords_cols %in% colnames(obj@meta.data))) {
    stop("Spatial coordinate columns not found in obj@meta.data: ",
         paste(coords_cols, collapse = ", "), call. = FALSE)
  }

  if (is.null(assay)) assay <- Seurat::DefaultAssay(obj)

  if (!is.null(features)) {
    gene_vec <- .validate_marker_features(obj, features, assay = assay)
  } else {
    if (is.null(markers)) {
      stop("Provide either 'markers' or 'features'.", call. = FALSE)
    }
    gene_vec <- .coerce_markers(
      obj, markers, output = "vector", assay = assay,
      top_n = top_n, p_adj_cutoff = p_adj_cutoff,
      logfc_threshold = logfc_threshold, only_pos = only_pos
    )
    if (!is.null(max_genes) && is.finite(max_genes) && max_genes > 0 &&
        length(gene_vec) > max_genes) {
      gene_vec <- gene_vec[seq_len(as.integer(max_genes))]
    }
  }

  if (length(gene_vec) == 0L) {
    stop("No valid genes to plot.", call. = FALSE)
  }

  expr   <- .get_st_assay_data(obj, assay = assay, layer = "data")
  coords <- obj@meta.data[, coords_cols, drop = FALSE]
  # One-sided quantity: the package's sequential in-situ ramp, whose light-grey
  # low end shows the tissue outline without competing with the signal.
  ramp <- .insitu_ramp()

  ncol <- max(1L, min(as.integer(ncol), length(gene_vec)))
  xs <- as.numeric(coords[[coords_cols[1]]])
  ys <- as.numeric(coords[[coords_cols[2]]])
  asp <- diff(range(ys, na.rm = TRUE)) / diff(range(xs, na.rm = TRUE))
  if (!is.finite(asp) || asp <= 0) asp <- 1
  panel_in <- if (ncol >= 4L) 2.6 else if (ncol == 3L) 3 else 3.6
  if (panel_in * asp > 4) panel_in <- 4 / asp
  bar_in <- 0.75
  if (isTRUE(pt_auto)) {
    point_size <- .auto_pt_size_xy(xs, ys, width_in = panel_in)
  }
  base_sz <- .spaomni_opt("base_size")
  n_draw <- length(xs) * length(gene_vec)

  plots <- lapply(gene_vec, function(marker) {
    plot_df <- data.frame(
      x          = xs,
      y          = ys,
      expression = as.numeric(expr[marker, , drop = TRUE])
    )
    plot_df <- plot_df[stats::complete.cases(plot_df), , drop = FALSE]
    plot_df <- plot_df[order(plot_df$expression), , drop = FALSE]

    ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$x, y = .data$y,
                                          colour = .data$expression)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = point_size, shape = 16, stroke = 0),
        n_draw
      ) +
      ggplot2::scale_colour_gradientn(
        colours = ramp,
        na.value = "grey85",
        name = NULL,
        guide = .colourbar(barheight = max(3, 3.6 * panel_in * asp / 2.4),
                           barwidth = 0.5)
      ) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::labs(title = marker) +
      .anno_theme_spatial() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold.italic", size = base_sz - 1,
                                           margin = ggplot2::margin(b = 2)),
        legend.box.spacing = grid::unit(3, "pt"),
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        plot.margin = ggplot2::margin(3, 5, 3, 3)
      )
  })
  names(plots) <- gene_vec

  p <- patchwork::wrap_plots(plots, ncol = ncol) +
    patchwork::plot_annotation(
      title = "Marker gene expression in situ",
      subtitle = sprintf("%d %s, %s\nNormalised expression; each panel on its own colour scale",
                         length(gene_vec), .plural("gene", length(gene_vec)),
                         .count_label(ncol(obj), .obs_unit(obj))),
      theme = theme_spaomni())

  n_row  <- ceiling(length(gene_vec) / ncol)
  # coord_equal() locks each panel to the tissue's own aspect ratio, so the
  # height follows the section's shape; each column also carries its own bar.
  width  <- ncol * (panel_in + bar_in) + 0.3
  width  <- max(width, 5.2)
  height <- n_row * (panel_in * asp + 0.32) + 1.15
  p <- .save_plot_if_requested(p, save_path, width = width, height = height)

  p
}


# ============================================================================
# ANNOTATED RESULT VISUALIZATION
# ============================================================================

#' Annotated UMAP
#'
#' UMAP scatter plot colored by cell type annotation.
#'
#' @param obj Seurat object with celltype metadata.
#' @param celltype_column Character. Cell type metadata column. Default: \code{"celltype"}.
#' @param point_size Numeric. Point size. Default: 0.6.
#' @param label Logical. Whether to label groups on the plot.
#' @param label_size Numeric. Label size.
#' @param colors Character vector or NULL. See \code{\link{.resolve_celltype_colors}}.
#' @param save_path Character or NULL.
#'
#' @return ggplot2 object.
#'
#' @seealso \code{\link{plot_spatial_distribution}}
#'
#' @examples
#' \dontrun{
#' plot_annotated_umap(st_obj, celltype_column = "celltype",
#'                     save_path = "umap_by_celltype.png")
#' }
#'
#' @export
plot_annotated_umap <- function(obj,
                                celltype_column = "celltype",
                                point_size = NULL,
                                label           = TRUE,
                                label_size      = 4,
                                colors          = NULL,
                                save_path       = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_annotated_umap")

  if (!("umap" %in% names(obj@reductions))) {
    stop("UMAP not found. Run dimensional reduction first.", call. = FALSE)
  }
  if (!(celltype_column %in% colnames(obj@meta.data))) {
    stop("celltype_column '", celltype_column, "' not found in obj@meta.data.", call. = FALSE)
  }

  colors <- .resolve_celltype_colors(obj, celltype_column, colors)
  n_cells <- sum(!is.na(obj@meta.data[[celltype_column]]))

  res <- .st_embedding_plot(obj, "umap", group = obj@meta.data[[celltype_column]],
                            colors = colors, pt.size = point_size,
                            label = label, label.size = label_size,
                            legend_title = "Cell type", axis_prefix = "UMAP")
  p <- res$plot +
    ggplot2::labs(
      title    = "UMAP by cell type",
      subtitle = sprintf("%s, %d cell types",
                         .count_label(n_cells, .obs_unit(obj)), length(colors))
    )

  p <- .save_plot_if_requested(p, save_path, width = res$canvas[["width"]],
                               height = res$canvas[["height"]])
  p
}


#' Spatial Distribution of Annotated Cell Types
#'
#' Visualizes annotated cell types on spatial tissue images or x/y coordinates.
#'
#' @param obj Seurat object with cell type metadata.
#' @param celltype_column Character. Metadata column for cell type labels.
#' @param coords_cols Character vector of x/y coordinate columns.
#' @param point_size Numeric or NULL. Spatial point size. When \code{NULL}
#'   (default) the x/y scatter path uses \code{.auto_pt_size_xy()} — the same
#'   tissue-tiling rule as \code{\link{plot_sp_annotation_spatial}} — so ST and
#'   SP annotation spatials match. With a Seurat tissue image,
#'   \code{SpatialDimPlot}'s \code{pt.size.factor} still uses a count-based
#'   default (\code{base = 2.8}).
#' @param alpha Numeric. Point transparency for the x/y scatter path (0–1).
#'   Default: 0.9, matching \code{\link{plot_sp_annotation_spatial}}.
#' @param colors Character vector or NULL.
#' @param label Logical. Whether to draw cell type labels on spots. Default
#'   \code{FALSE}; cell types are shown in the side legend only.
#' @param label_size Numeric. Label text size when \code{label = TRUE}.
#' @param image.alpha Numeric. H&E image transparency for \code{SpatialDimPlot}
#'   (0–1). Default: 1.
#' @param save_path Character or NULL.
#'
#' @return ggplot2 object.
#'
#' @details
#' When Seurat spatial images are available (e.g. Visium), uses
#' \code{SpatialDimPlot} to overlay colored spots on the tissue H&E image.
#' Otherwise falls back to an x/y scatter plot without a tissue background.
#'
#' @examples
#' \dontrun{
#' plot_spatial_distribution(st_obj, celltype_column = "celltype", label = FALSE)
#' }
#'
#' @export
plot_spatial_distribution <- function(obj,
                                      celltype_column = "celltype",
                                      coords_cols = c("x", "y"),
                                      point_size = NULL,
                                      alpha = 0.9,
                                      colors = NULL,
                                      label = FALSE,
                                      label_size = 4,
                                      image.alpha = 0.8,
                                      save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_spatial_distribution")

  if (!(celltype_column %in% colnames(obj@meta.data))) {
    stop("celltype_column '", celltype_column, "' not found in obj@meta.data.", call. = FALSE)
  }

  colors <- .resolve_celltype_colors(obj, celltype_column, colors)

  # SpatialDimPlot uses a different size scale (pt.size.factor). Keep a
  # count-based default there; the x/y scatter path below matches SP plots via
  # .auto_pt_size_xy so ST and SP annotation spatials share the same sizing.
  point_size_img <- .resolve_pt_size(point_size, ncol(obj), base = 2.8)

  if (length(Seurat::Images(obj)) > 0) {
    spatial_args <- list(
      object         = obj,
      group.by       = celltype_column,
      cols           = colors,
      pt.size.factor = point_size_img,
      label          = label,
      image.alpha    = image.alpha
    )
    if (isTRUE(label)) {
      spatial_args$label.size <- label_size
      spatial_args$label.box  <- TRUE
      spatial_args$repel      <- TRUE
    }

    p <- tryCatch(
      {
        do.call(Seurat::SpatialDimPlot, spatial_args) +
          ggplot2::labs(
            title = sprintf("%s in situ", .pretty_label(celltype_column)),
            fill  = "Cell type"
          ) +
          ggplot2::guides(fill = ggplot2::guide_legend(
            ncol = .legend_ncol(length(colors)),
            override.aes = list(size = 3, alpha = 1)
          )) +
          ggplot2::theme(
            plot.title      = ggplot2::element_text(face = "bold", hjust = 0,
                                                    size = .spaomni_opt("base_size") + 1),
            legend.title    = ggplot2::element_text(size = .spaomni_opt("base_size") - 0.5),
            legend.text     = ggplot2::element_text(size = .spaomni_opt("base_size") - 1.5),
            legend.position = "right"
          )
      },
      error = function(e) NULL
    )

    if (!is.null(p)) {
      cv <- .st_image_canvas(obj, names(colors), "Cell type")
      p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                                   height = cv[["height"]])
      return(p)
    }
  }

  if (!all(coords_cols %in% colnames(obj@meta.data))) {
    stop("Spatial coordinate columns not found in obj@meta.data: ", paste(coords_cols, collapse = ", "), call. = FALSE)
  }

  plot_df <- data.frame(
    x = as.numeric(obj@meta.data[[coords_cols[1]]]),
    y = as.numeric(obj@meta.data[[coords_cols[2]]]),
    celltype = as.character(obj@meta.data[[celltype_column]]),
    stringsAsFactors = FALSE
  )
  plot_df <- plot_df[stats::complete.cases(plot_df), , drop = FALSE]
  if (nrow(plot_df) == 0L) {
    stop("No spot has both coordinates and a '", celltype_column, "' value.", call. = FALSE)
  }
  plot_df$celltype <- factor(plot_df$celltype, levels = names(colors))

  # Draw rare cell types last so a small population is not buried under the
  # majority it sits in.
  ord <- order(match(plot_df$celltype,
                     names(sort(table(plot_df$celltype), decreasing = TRUE))))
  plot_df <- plot_df[ord, , drop = FALSE]

  leg_in <- .legend_width_in(names(colors), ncol = .legend_ncol(length(colors)),
                             title = "Cell type")
  canvas <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = leg_in)

  # Same rule as plot_sp_annotation_spatial(): size to the tissue tiling, not
  # cell count alone; alpha defaults to 0.9 on both.
  point_size <- if (is.null(point_size)) {
    .auto_pt_size_xy(plot_df$x, plot_df$y,
                     width_in = canvas[["width"]] - leg_in - 0.35)
  } else {
    .resolve_pt_size(point_size, nrow(plot_df))
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$x, y = .data$y,
                                             colour = .data$celltype)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = point_size, alpha = alpha, shape = 16, stroke = 0),
      nrow(plot_df)
    ) +
    ggplot2::scale_colour_manual(values = colors, drop = FALSE) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(
      title    = sprintf("%s in situ", .pretty_label(celltype_column)),
      subtitle = sprintf("%s, %d cell types",
                         .count_label(nrow(plot_df), .obs_unit(obj)),
                         length(colors)),
      colour   = "Cell type"
    ) +
    ggplot2::guides(colour = .discrete_legend(length(colors))) +
    .anno_theme_spatial()

  if (isTRUE(label)) {
    label_df <- stats::aggregate(
      cbind(x, y) ~ celltype,
      data = plot_df,
      FUN = stats::median
    )
    # Dark fills need white text, light fills dark text.
    rgb_mat <- grDevices::col2rgb(colors[as.character(label_df$celltype)]) / 255
    lum <- 0.2126 * rgb_mat[1, ] + 0.7152 * rgb_mat[2, ] + 0.0722 * rgb_mat[3, ]
    label_df$txt_col <- ifelse(lum < 0.55, "white", "grey10")

    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_label_repel(
        data = label_df,
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$celltype,
                     fill = .data$celltype),
        colour = label_df$txt_col, size = label_size, show.legend = FALSE,
        label.size = 0.2, box.padding = 0.3, min.segment.length = 0.2,
        segment.colour = "grey40", segment.size = 0.25,
        max.overlaps = Inf, seed = 42
      ) +
        ggplot2::scale_fill_manual(values = colors, guide = "none")
    } else {
      p <- p +
        ggplot2::geom_label(
          data = label_df,
          ggplot2::aes(x = .data$x, y = .data$y, label = .data$celltype,
                       fill = .data$celltype),
          colour = label_df$txt_col, size = label_size, show.legend = FALSE,
          label.size = 0.2
        ) +
        ggplot2::scale_fill_manual(values = colors, guide = "none")
    }
  }

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])

  return(p)
}



#' Bar Chart of Cell Type Proportions
#'
#' Shows the percentage or count of each cell type across all spots/cells. If
#' \code{sample_by} is provided, proportions are computed per sample and
#' displayed via \code{facet_wrap}.
#'
#' @param obj Seurat object.
#' @param group_by Character. Cell type metadata column.
#' @param sample_by Character or NULL. Optional sample grouping column.
#' @param save_path Character or NULL.
#' @return ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_celltype_proportion(st_obj, group_by = "celltype")
#' }
#' @export
plot_st_celltype_proportion <- function(obj, group_by = "cell_type",
                                        sample_by = NULL, save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("ggplot2"), "plot_st_celltype_proportion")
  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("Column '", group_by, "' not found in metadata", call. = FALSE)
  }
  if (!is.null(sample_by) && !(sample_by %in% colnames(obj@meta.data))) {
    stop("Sample column '", sample_by, "' not found in metadata", call. = FALSE)
  }

  if (is.null(sample_by)) {
    counts <- table(obj@meta.data[[group_by]])
    plot_data <- data.frame(
      CellType   = names(counts),
      Count      = as.numeric(counts),
      Proportion = as.numeric(counts) / sum(counts) * 100,
      stringsAsFactors = FALSE
    )
  } else {
    sample_type_table <- table(obj@meta.data[[sample_by]], obj@meta.data[[group_by]])
    plot_data <- as.data.frame.table(sample_type_table, stringsAsFactors = FALSE)
    colnames(plot_data) <- c("Sample", "CellType", "Count")
    # Percentages within each sample, not across the whole table.
    plot_data$Proportion <- stats::ave(
      plot_data$Count, plot_data$Sample,
      FUN = function(v) if (sum(v) == 0) rep(0, length(v)) else v / sum(v) * 100
    )
  }

  lvls   <- unique(plot_data$CellType[order(-plot_data$Proportion)])
  # Name-keyed colours, so a cell type has the same colour here as on every
  # map and UMAP (a positional palette over the abundance order did not).
  colors <- .group_colors(obj@meta.data[[group_by]])
  colors <- colors[names(colors) %in% lvls]
  base_sz <- .spaomni_opt("base_size")
  lab_in <- .text_width_in(lvls, base_sz - 1.5)

  if (is.null(sample_by)) {
    plot_data$CellType <- factor(plot_data$CellType,
                                 levels = plot_data$CellType[order(-plot_data$Proportion)])
    n_ct <- nrow(plot_data)

    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data$CellType, y = .data$Proportion,
                                      fill = .data$CellType)) +
      ggplot2::geom_col(width = 0.75) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", .data$Proportion)),
                         vjust = -0.45, size = if (n_ct > 18) 2.5 else 2.8,
                         colour = "grey20") +
      ggplot2::scale_fill_manual(values = colors, guide = "none") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
      ggplot2::labs(
        title    = "Cell type proportions",
        subtitle = sprintf("%s, %d cell types; bar labels in %%",
                           .count_label(sum(plot_data$Count), .obs_unit(obj)),
                           n_ct),
        x = NULL, y = "Proportion (%)"
      ) +
      .anno_theme(border = FALSE) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1,
                                                         vjust = 1),
                     legend.position = "none")

    width  <- max(5.2, 0.36 * n_ct + 1.6)
    height <- 3.8 + 0.71 * lab_in
  } else {
    plot_data$CellType <- factor(plot_data$CellType, levels = lvls)
    n_smp <- length(unique(plot_data$Sample))
    ncol_f <- min(n_smp, max(1L, floor(11 / max(2.4, 0.22 * length(lvls) + 0.6))))
    nrow_f <- ceiling(n_smp / ncol_f)

    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = .data$CellType, y = .data$Proportion,
                                      fill = .data$CellType)) +
      ggplot2::geom_col(width = 0.75) +
      ggplot2::facet_wrap(~ Sample, ncol = ncol_f) +
      ggplot2::scale_fill_manual(values = colors, name = "Cell type") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
      ggplot2::labs(
        title    = "Cell type proportions by sample",
        subtitle = sprintf("Percentages within each %s",
                           .lower_first(.pretty_label(sample_by))),
        x = NULL, y = "Proportion (%)"
      ) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = .legend_ncol(length(lvls)))) +
      .anno_theme(border = FALSE) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1,
                                                         vjust = 1),
                     legend.position = "right")

    leg_in <- .legend_width_in(lvls, ncol = .legend_ncol(length(lvls)),
                               title = "Cell type")
    width  <- min(16, ncol_f * max(2.4, 0.22 * length(lvls) + 0.6) + leg_in + 0.8)
    height <- nrow_f * (2.4 + 0.71 * lab_in + 0.3) + 0.9
  }

  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p
}


