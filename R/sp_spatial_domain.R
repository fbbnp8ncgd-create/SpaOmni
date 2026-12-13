#' Spatial Proteomics Domain Analysis Module
#'
#' Functions for identifying and analyzing protein spatial domains in spatial
#' proteomics data. All functions are assay-adaptive (\code{assay = NULL} uses
#' \code{Seurat::DefaultAssay(obj)}) and use standardized \code{x}/\code{y}
#' coordinates.
#'
#' @name sp_spatial_domain
#' @importFrom igraph E V cluster_louvain graph_from_data_frame layout_with_fr membership
#' @importFrom ggplot2 aes element_text geom_bar geom_point geom_segment geom_text geom_tile ggplot labs scale_size_continuous stat_density2d theme theme_void
#' @importFrom stats reorder
NULL

# ============================================================================
# Internal: 2D polygon area (convex hull + shoelace)
# ============================================================================

#' @keywords internal
.polygon_area_2d <- function(xy) {
  xy <- as.matrix(xy)
  if (nrow(xy) < 3) return(0)
  # Convex hull vertex indices in order (base grDevices::chull).
  h <- grDevices::chull(xy[, 1], xy[, 2])
  if (length(h) < 3) return(0)
  x <- xy[h, 1]
  y <- xy[h, 2]
  n <- length(x)
  # Shoelace formula.
  0.5 * abs(sum(x * y[c(2:n, 1)] - x[c(2:n, 1)] * y))
}

# ============================================================================
# Internal: memory-efficient spatial kNN graph (O(n*k), not O(n^2))
# ============================================================================

#' Spatial kNN neighbor indices (rows of coord matrix, self excluded)
#' @keywords internal
.sp_spatial_knn_idx <- function(coords, k, fn_name = "sp_spatial_domain") {
  coord_mat <- as.matrix(coords[, c("x", "y"), drop = FALSE])
  mode(coord_mat) <- "numeric"
  n_cells <- nrow(coord_mat)
  k_use <- min(as.integer(k), n_cells - 1L)
  if (k_use < 1L) {
    stop("Need at least 2 cells for a spatial kNN graph.", call. = FALSE)
  }

  bad <- !is.finite(coord_mat[, 1]) | !is.finite(coord_mat[, 2])
  if (any(bad)) {
    stop(
      fn_name, ": ", sum(bad), " cell(s) have missing spatial coordinates. ",
      "Populate obj@meta.data$x/obj@meta.data$y (or X/Y, imagecol/imagerow). ",
      "If x/y are partially missing, copy values from alternate coordinate columns.",
      call. = FALSE
    )
  }

  fast_threshold <- 500L
  if (n_cells >= fast_threshold) {
    if (requireNamespace("FNN", quietly = TRUE)) {
      nn <- FNN::get.knn(coord_mat, k = k_use, algorithm = "kd_tree")
      return(nn$nn.index)
    }
    if (requireNamespace("RANN", quietly = TRUE)) {
      res <- RANN::nn2(coord_mat, coord_mat, k = k_use + 1L)
      return(res$nn.idx[, seq_len(k_use), drop = FALSE])
    }
    stop(
      "Package 'FNN' or 'RANN' is required for ", fn_name, " with ",
      n_cells, " cells (avoids O(n^2) distance matrices). ",
      "Install with: install.packages('FNN')",
      call. = FALSE
    )
  }

  dist_spatial <- as.matrix(stats::dist(coord_mat))
  t(apply(dist_spatial, 1, function(d) order(d)[2:(k_use + 1L)]))
}

#' Cosine similarity on kNN edges only (avoids full n x n similarity matrix)
#' @keywords internal
.sp_cosine_knn_edge_weights <- function(expr_scaled, knn_idx) {
  n_cells <- nrow(expr_scaled)
  k <- ncol(knn_idx)
  cell_norm <- sqrt(rowSums(expr_scaled^2))
  cell_norm[cell_norm == 0] <- 1

  i_idx <- rep(seq_len(n_cells), each = k)
  j_idx <- as.vector(t(knn_idx))

  dot_ij <- rowSums(expr_scaled[i_idx, , drop = FALSE] *
                    expr_scaled[j_idx, , drop = FALSE])
  pmax(dot_ij / (cell_norm[i_idx] * cell_norm[j_idx]), 0.01)
}

#' Weighted spatial kNN edges for Louvain clustering
#' @keywords internal
.sp_build_weighted_spatial_edges <- function(coords, expr_scaled, k, cells) {
  knn_idx <- .sp_spatial_knn_idx(coords, k)
  k_use <- ncol(knn_idx)
  n_cells <- length(cells)
  w <- .sp_cosine_knn_edge_weights(expr_scaled, knn_idx)

  i_idx <- rep(seq_len(n_cells), each = k_use)
  j_idx <- as.vector(t(knn_idx))

  data.frame(
    from = cells[i_idx],
    to = cells[j_idx],
    weight = as.numeric(w),
    stringsAsFactors = FALSE
  )
}

# ============================================================================
# 1. sp_spatial_domain - Identify protein spatial domains
# ============================================================================

#' Identify Protein Spatial Domains
#'
#' Discover spatial domains from protein expression and spatial proximity. A
#' spatial k-nearest-neighbor graph is built and its edges weighted by
#' protein-expression (cosine) similarity between cells, then clustered.
#'
#' For datasets with 500+ cells, spatial kNN uses \pkg{FNN} or \pkg{RANN}
#' (suggested dependencies) to avoid O(n^2) distance matrices. For very
#' large CODEX-scale objects, \code{method = "kmeans_spatial"} is also
#' available and does not build a spatial graph.
#'
#' @param obj Seurat object with spatial coordinates and protein expression data.
#' @param n_domains Number of domains (used by "kmeans_spatial"; auto = 5 if NULL).
#' @param resolution Resolution parameter for Louvain clustering (used only when
#'   supported by the installed igraph).
#' @param method "louvain_spatial" (default) or "kmeans_spatial".
#' @param k Number of nearest neighbors for the spatial graph.
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#' @param seed Random seed. Default: 42.
#'
#' @return Seurat object with "sp_domain" added to metadata.
#'
#' @examples
#' \dontrun{
#' obj <- sp_spatial_domain(obj, method = "louvain_spatial", k = 10)
#' table(obj$sp_domain)
#' }
#'
#' @export
sp_spatial_domain <- function(obj,
                              n_domains = NULL,
                              resolution = 0.8,
                              method = c("louvain_spatial", "kmeans_spatial"),
                              k = 10,
                              assay = NULL,
                              seed = 42) {
  .validate_seurat(obj)
  method <- match.arg(method)
  .validate_sp_coords(obj)
  obj <- .ensure_spatial_xy(obj)
  assay <- .resolve_sp_assay(obj, assay)
  .set_seed(seed)

  .msg("Identifying spatial protein domains...")

  n_cells <- ncol(obj)
  cells <- colnames(obj)
  if (k >= n_cells) {
    stop("'k' (", k, ") must be smaller than the number of cells (", n_cells,
         ").", call. = FALSE)
  }

  coords <- .get_spatial_coords(obj)[, c("x", "y")]

  # Expression: .get_sp_expression returns features x cells; transpose so that
  # rows are cells and columns are features before computing cell-cell
  # expression similarity.
  expr_fc <- as.matrix(.get_sp_expression(obj, assay = assay))
  expr_cf <- t(expr_fc)                       # cells x features

  expr_scaled <- scale(expr_cf)               # center/scale each feature
  expr_scaled[is.na(expr_scaled)] <- 0

  if (method == "louvain_spatial") {
    if (n_cells >= 500L) {
      .msg("Building spatial k-NN graph (fast path for ", n_cells, " cells)...")
    } else {
      .msg("Building spatial k-NN graph...")
    }
    edge_df <- .sp_build_weighted_spatial_edges(coords, expr_scaled, k, cells)

    .msg("Running Louvain clustering...")
    graph <- igraph::graph_from_data_frame(edge_df[, c("from", "to")],
                                           directed = FALSE,
                                           vertices = data.frame(name = cells))
    igraph::E(graph)$weight <- edge_df$weight
    # Only pass resolution if this igraph version's cluster_louvain accepts it.
    if ("resolution" %in% names(formals(igraph::cluster_louvain))) {
      clusters <- igraph::cluster_louvain(graph, weights = igraph::E(graph)$weight,
                                            resolution = resolution)
    } else {
      .msg("Installed igraph::cluster_louvain() has no 'resolution'; ignoring it.")
      clusters <- igraph::cluster_louvain(graph, weights = igraph::E(graph)$weight)
    }
    memb <- igraph::membership(clusters)
    domains <- as.integer(memb[cells])
    names(domains) <- cells
  } else {
    .msg("Running k-means clustering...")
    if (is.null(n_domains)) n_domains <- 5
    n_domains <- min(n_domains, n_cells)
    # stats::kmeans() defaults to iter.max = 10, which on tens of thousands of
    # segmented cells split into a couple of dozen domains stops the Lloyd
    # iterations while points are still moving between centres. Every sibling
    # k-means in the package raises the cap; this one had been left at the
    # default.
    km <- stats::kmeans(expr_scaled, centers = n_domains, nstart = 10,
                        iter.max = 100)
    domains <- km$cluster
    names(domains) <- cells
  }

  dom_vec <- domains[cells]
  obj$sp_domain <- factor(dom_vec, levels = .sort_cluster_levels(dom_vec))

  .msg(paste0("Identified ", nlevels(obj$sp_domain), " spatial domains"))

  obj <- .record_sp_step(obj, "sp_spatial_domain",
                         list(assay = assay, method = method, k = k,
                              resolution = resolution, n_domains = n_domains))
  obj
}

# ============================================================================
# 2. sp_domain_markers - Find protein markers per domain
# ============================================================================

#' Find Protein Markers for Spatial Domains (Exploratory)
#'
#' Identify candidate proteins characterizing each spatial domain via a
#' one-vs-rest screen (exploratory marker discovery, not formal differential
#' expression).
#'
#' @param obj Seurat object with spatial domains identified.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#' @param test Statistical test passed to \code{Seurat::FindMarkers}.
#' @param top_n Number of top markers to return per domain.
#'
#' @return Data frame of exploratory markers with columns including protein,
#'   domain and avg_log2FC.
#'
#' @examples
#' \dontrun{
#' markers <- sp_domain_markers(obj, top_n = 10)
#' }
#'
#' @export
sp_domain_markers <- function(obj,
                              domain_col = "sp_domain",
                              assay = NULL,
                              test = "wilcox",
                              top_n = 10) {
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, domain_col, "domain_col")

  .msg("Finding domain marker proteins (exploratory)...")

  domains <- unique(obj@meta.data[[domain_col]])
  all_markers <- list()

  Seurat::Idents(obj) <- domain_col
  for (domain in domains) {
    markers <- tryCatch(
      Seurat::FindMarkers(obj, ident.1 = domain, assay = assay, test.use = test,
                          logfc.threshold = 0, min.pct = 0, only.pos = FALSE),
      error = function(e) {
        .msg("Could not compute markers for domain ", domain, ": ",
             conditionMessage(e))
        NULL
      }
    )
    if (!is.null(markers) && nrow(markers) > 0) {
      markers$protein <- rownames(markers)
      markers$domain <- domain
      markers <- markers[order(markers$avg_log2FC, decreasing = TRUE), ]
      all_markers[[as.character(domain)]] <- utils::head(markers, top_n)
    }
  }

  result_df <- do.call(rbind, all_markers)
  if (!is.null(result_df)) rownames(result_df) <- NULL
  .msg(paste0("Found markers for ", length(all_markers), " domains"))
  result_df
}

# ============================================================================
# 3. sp_domain_stats - Domain statistics
# ============================================================================

#' Compute Spatial Domain Statistics
#'
#' Calculate domain-level statistics: cell counts, 2D spatial area (convex hull
#' area via the shoelace formula) and cell density.
#'
#' @param obj Seurat object with spatial domains.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#'
#' @return Data frame with columns: domain, n_cells, area, density.
#'
#' @examples
#' \dontrun{
#' stats <- sp_domain_stats(obj)
#' }
#'
#' @export
sp_domain_stats <- function(obj, domain_col = "sp_domain") {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  .validate_meta_col(obj, domain_col, "domain_col")

  .msg("Computing domain statistics...")

  coords <- .get_spatial_coords(obj)[, c("x", "y")]
  domains <- obj@meta.data[[domain_col]]

  stats_list <- list()
  for (domain in unique(domains)) {
    idx <- which(domains == domain)
    domain_coords <- coords[idx, , drop = FALSE]
    n_cells <- length(idx)

    area <- if (n_cells >= 3) .polygon_area_2d(domain_coords) else 0
    density <- if (!is.na(area) && area > 0) n_cells / area else NA_real_

    stats_list[[as.character(domain)]] <- data.frame(
      domain = domain, n_cells = n_cells, area = area, density = density,
      stringsAsFactors = FALSE
    )
  }

  result_df <- do.call(rbind, stats_list)
  rownames(result_df) <- NULL
  .msg(paste0("Statistics for ", nrow(result_df), " domains computed"))
  result_df
}

# ============================================================================
# 4. plot_sp_domain_spatial - Spatial distribution
# ============================================================================

#' Plot Spatial Domain Distribution
#'
#' Visualize spatial domains using \code{x}/\code{y} coordinates.
#'
#' @param obj Seurat object with spatial domains.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#' @param pt.size Numeric or NULL. Point size. When NULL (default) the size is
#'   derived from the number of cells so that dense single-cell sections stay
#'   legible instead of collapsing into invisible dust.
#' @param alpha Point transparency (default: 0.9).
#' @param colors Named character vector of colors, or NULL for auto palette.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_sp_domain_spatial(obj)
#' }
#'
#' @export
plot_sp_domain_spatial <- function(obj, domain_col = "sp_domain", pt.size = NULL,
                                   alpha = 0.9, colors = NULL, save_path = NULL) {
  .plot_xy_discrete_st_style(
    obj = obj,
    group_by = domain_col,
    # The helper writes "SP domain in situ"; the old string put the raw column
    # name in the title of a publication figure.
    title = NULL,
    pt.size = pt.size,
    alpha = alpha,
    colors = colors,
    save_path = save_path
  )
}

# ============================================================================
# 5. plot_sp_domain_umap - Domain on UMAP
# ============================================================================

#' Plot Domains on UMAP
#'
#' @param obj Seurat object with spatial domains and a UMAP reduction.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#' @param pt.size Point size. If NULL (default), uses \code{0.6} for small
#'   objects and \code{1.5} when there are 100,000+ cells (Seurat raster mode
#'   uses pixel units and needs larger values for visible colors).
#' @param label Whether to label domains (default: \code{FALSE}).
#' @param label.size Label size when \code{label = TRUE}.
#' @param assay Assay to use for reduction lookup. If NULL, the default assay.
#' @param reduction Character or NULL. Reduction name; auto-detected if NULL.
#' @param colors Named character vector of colors, or NULL for auto palette.
#' @param raster Logical or NULL. Passed to \code{Seurat::DimPlot}; \code{NULL}
#'   lets Seurat auto-enable rasterization above 100,000 cells.
#' @param raster.dpi Numeric vector of length 2 passed to \code{Seurat::DimPlot}
#'   when rasterization is enabled (default: \code{c(2048, 2048)}).
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_sp_domain_umap(obj)
#' }
#'
#' @export
plot_sp_domain_umap <- function(obj, domain_col = "sp_domain", pt.size = NULL,
                                label = FALSE, label.size = 3,
                                assay = NULL, reduction = NULL, colors = NULL,
                                raster = NULL, raster.dpi = c(2048, 2048),
                                save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 0.3)
  .safe_require("Seurat", "plot_sp_domain_umap")
  .safe_require("ggplot2", "plot_sp_domain_umap")
  .validate_meta_col(obj, domain_col, "domain_col")

  red <- .sp_pick_reduction(obj, "umap", assay = assay, reduction = reduction)
  colors <- .resolve_spaomni_colors(obj, domain_col, colors)

  if (is.null(pt.size)) {
    pt.size <- if (ncol(obj) > 100000L) 1.5 else 0.6
  }

  dimplot_args <- list(
    object = obj,
    reduction = red,
    group.by = domain_col,
    pt.size = pt.size,
    label = label,
    label.size = label.size,
    cols = colors,
    raster.dpi = raster.dpi
  )
  if (!is.null(raster)) {
    dimplot_args$raster <- raster
  }

  p <- do.call(Seurat::DimPlot, dimplot_args) +
    ggplot2::labs(
      # "UMAP" is the method, not the finding; and DimPlot labels the axes with
      # the reduction key ("SPUMAP_1"), which is a Seurat internal.
      title = sprintf("%s on the UMAP", .pretty_label(domain_col)),
      subtitle = sprintf("%s in %d %s", .count_label(ncol(obj), .obs_unit(obj)),
                         length(colors),
                         .plural(.lower_first(.pretty_label(domain_col)),
                                 length(colors))),
      x = "UMAP 1", y = "UMAP 2", color = .pretty_label(domain_col)) +
    ggplot2::guides(colour = .discrete_legend(length(colors))) +
    .theme_embedding()

  cv <- .embedding_canvas(names(colors))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}

# ============================================================================
# 6. plot_sp_domain_boundary - Domain boundaries
# ============================================================================

#' Plot Spatial Domain Boundaries
#'
#' Highlight the cells that sit on the interface between spatial domains. Each
#' cell's \code{k} nearest spatial neighbours are inspected and the fraction
#' carrying a different domain label becomes its boundary score; cells scoring
#' at or above \code{boundary_threshold} are drawn as outlined points on top of
#' the domain map.
#'
#' This replaces an earlier 2D kernel-density version. Per-domain
#' \code{stat_density2d()} contours failed to close for every small or
#' spatially fragmented domain ("Zero contours were generated"), so the figure
#' showed smooth blobs for a handful of large domains and nothing at all for
#' the rest -- density is not a boundary.
#'
#' @param obj Seurat object with spatial domains.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#' @param k Integer. Number of spatial neighbours used to decide whether a cell
#'   lies on a domain interface (default: 12).
#' @param boundary_threshold Numeric in (0, 1]. Minimum fraction of differing
#'   neighbours for a cell to count as a boundary cell (default: 0.35).
#' @param pt.size Point size (default: scaled to the number of cells).
#' @param colors Named colour vector for the domains, or NULL to use the
#'   SpaOmni palette.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot2 object. The boundary score of every cell is attached as the
#'   \code{"boundary_score"} attribute, in \code{colnames(obj)} order.
#'
#' @examples
#' \dontrun{
#' plot_sp_domain_boundary(obj)
#' }
#'
#' @export
plot_sp_domain_boundary <- function(obj, domain_col = "sp_domain",
                                    k = 12,
                                    boundary_threshold = 0.35,
                                    pt.size = NULL,
                                    colors = NULL, save_path = NULL) {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  .safe_require("ggplot2", "plot_sp_domain_boundary")
  .validate_meta_col(obj, domain_col, "domain_col")

  if (!is.numeric(boundary_threshold) || length(boundary_threshold) != 1L ||
      boundary_threshold <= 0 || boundary_threshold > 1) {
    stop("boundary_threshold must be a single number in (0, 1].", call. = FALSE)
  }

  colors <- .resolve_spaomni_colors(obj, domain_col, colors)

  domain <- obj@meta.data[[domain_col]]
  domain <- factor(domain, levels = .plot_level_order(domain))
  coord_mat <- as.matrix(obj@meta.data[, c("x", "y")])

  nn <- .st_spatial_knn_mat(coord_mat, k = k,
                            fn_name = "plot_sp_domain_boundary")
  codes <- as.integer(domain)
  # Neighbour labels, same shape as the index matrix; NA domains never match,
  # so they neither create nor suppress a boundary.
  nb_codes <- matrix(codes[nn$idx], nrow = nrow(nn$idx))
  differs <- nb_codes != codes
  boundary_score <- rowMeans(differs, na.rm = TRUE)
  boundary_score[is.na(boundary_score)] <- 0

  plot_df <- data.frame(x = coord_mat[, 1], y = coord_mat[, 2],
                        domain = domain, score = boundary_score)
  edge_df <- plot_df[plot_df$score >= boundary_threshold, , drop = FALSE]

  # Sized from the extent of the section, not from the cell count: at 22,000
  # cells the count-based rule returned 0.57, and the domain fill underneath
  # the rings came out as pale dust with no readable colour.
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_df$x, plot_df$y)
  } else {
    .resolve_pt_size(pt.size, nrow(plot_df), base = 1)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$domain),
                        size = pt.size * 1.15, alpha = 0.85, stroke = 0) +
    ggplot2::scale_colour_manual(values = colors, drop = FALSE,
                                 na.value = "grey85") +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = sprintf("%s interfaces", .pretty_label(domain_col)),
      # Kept short: a full sentence describing the rule runs off the canvas.
      subtitle = sprintf(
        "Rings: %s cells (%.1f%%) with >=%.0f%% of %d neighbours in another domain",
        format(nrow(edge_df), big.mark = ","),
        100 * nrow(edge_df) / nrow(plot_df),
        100 * boundary_threshold, ncol(nn$idx)),
      x = NULL, y = NULL,
      colour = .pretty_label(domain_col)
    ) +
    .theme_st_spatial() +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 3, alpha = 1)))

  if (nrow(edge_df) > 0L) {
    # Drawn as unfilled rings so the underlying domain colour still reads
    # through and the interface is legible at print size.
    p <- p + ggplot2::geom_point(
      data = edge_df, shape = 21, fill = NA, colour = "grey15",
      size = pt.size * 1.5, stroke = 0.28)
  } else {
    .msg("warn", "No cell has >= ", round(100 * boundary_threshold),
         "% of its neighbours in another domain; no interface is drawn. ",
         "Lower boundary_threshold or increase k.")
  }

  attr(p, "boundary_score") <- stats::setNames(boundary_score, colnames(obj))
  p <- .save_plot_if_requested(p, save_path, width = 7.5, height = 6.5)
  p
}

# ============================================================================
# 7. plot_sp_domain_marker_heatmap - Marker heatmap
# ============================================================================

#' Plot Domain Marker Heatmap
#'
#' Visualize marker proteins across spatial domains. When \code{obj} is
#' supplied, average scaled expression is shown for each marker protein in
#' every domain (complete grid, no blank tiles). When \code{obj} is
#' \code{NULL}, only the per-domain \code{avg_log2FC} values from
#' \code{markers_df} are plotted and most tiles will be empty.
#'
#' @param markers_df Data frame from \code{sp_domain_markers()}.
#' @param obj Seurat object used to compute average expression across domains.
#'   Recommended for publication-ready heatmaps.
#' @param domain_col Column name for domains in \code{markers_df} (default: "domain").
#' @param obj_domain_col Metadata column with domain labels in \code{obj}
#'   (default: \code{"sp_domain"}).
#' @param top_n Number of top markers per domain to include. If \code{NULL},
#'   inferred from \code{markers_df}.
#' @param assay Assay to use when \code{obj} is supplied. If NULL, the default assay.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot2 object.
#'
#' @examples
#' \dontrun{
#' markers <- sp_domain_markers(obj)
#' plot_sp_domain_marker_heatmap(markers, obj = obj)
#' }
#'
#' @export
plot_sp_domain_marker_heatmap <- function(markers_df,
                                          obj = NULL,
                                          domain_col = "domain",
                                          obj_domain_col = "sp_domain",
                                          top_n = NULL,
                                          assay = NULL,
                                          save_path = NULL) {
  if (!is.data.frame(markers_df)) {
    stop("'markers_df' must be a data frame.", call. = FALSE)
  }
  if (!all(c("protein", domain_col, "avg_log2FC") %in% colnames(markers_df))) {
    stop("'markers_df' must contain 'protein', the domain column, and ",
         "'avg_log2FC'.", call. = FALSE)
  }
  .safe_require("ggplot2", "plot_sp_domain_marker_heatmap")

  if (!is.null(obj)) {
    .validate_seurat(obj)
    .safe_require("Seurat", "plot_sp_domain_marker_heatmap")
    .validate_meta_col(obj, obj_domain_col, "obj_domain_col")
    assay <- .resolve_sp_assay(obj, assay)

    if (is.null(top_n)) {
      top_n <- max(table(markers_df[[domain_col]]), na.rm = TRUE)
    }

    domain_levels <- .plot_level_order(markers_df[[domain_col]])
    top_proteins_list <- lapply(domain_levels, function(d) {
      sub <- markers_df[markers_df[[domain_col]] == d, , drop = FALSE]
      sub <- sub[order(sub$avg_log2FC, decreasing = TRUE), , drop = FALSE]
      utils::head(sub$protein, top_n)
    })
    top_proteins <- unique(unlist(top_proteins_list, use.names = FALSE))
    top_proteins <- top_proteins[!is.na(top_proteins) & nzchar(top_proteins)]

    expr_mat <- as.matrix(.get_sp_expression(obj, features = top_proteins,
                                             assay = assay, layer = "data"))
    top_proteins <- intersect(top_proteins, rownames(expr_mat))
    if (length(top_proteins) == 0L) {
      stop("No marker proteins found in assay '", assay, "'.", call. = FALSE)
    }

    obj_domains <- obj@meta.data[[obj_domain_col]]
    obj_domain_levels <- .plot_level_order(obj_domains)
    domain_expr <- matrix(0, nrow = length(top_proteins),
                          ncol = length(obj_domain_levels))
    rownames(domain_expr) <- top_proteins
    colnames(domain_expr) <- obj_domain_levels

    for (d in obj_domain_levels) {
      idx <- which(obj_domains == d)
      if (length(idx) > 0L) {
        domain_expr[, d] <- rowMeans(expr_mat[top_proteins, idx, drop = FALSE])
      }
    }

    domain_expr_scaled <- t(scale(t(domain_expr)))
    domain_expr_scaled[is.na(domain_expr_scaled)] <- 0

    heatmap_data <- data.frame(
      protein = rep(top_proteins, times = length(obj_domain_levels)),
      domain = rep(obj_domain_levels, each = length(top_proteins)),
      value = as.vector(domain_expr_scaled),
      stringsAsFactors = FALSE
    )
    # Rows in the order the marker table happened to be built in show no
    # structure; ordering each protein by the domain it peaks in gives the
    # diagonal a reader looks for in a marker heatmap.
    peak <- apply(domain_expr_scaled, 1, which.max)
    protein_order <- top_proteins[order(peak, -apply(domain_expr_scaled, 1, max))]

    heatmap_data$protein <- factor(heatmap_data$protein, levels = protein_order)
    heatmap_data$domain <- factor(heatmap_data$domain, levels = obj_domain_levels)
    # "Scaled expr" is a variable name, not a quantity: say which way the
    # scaling ran, because a z-score across domains and a z-score across
    # proteins are different figures.
    fill_label <- "Mean expression\n(z-score across domains)"
  } else {
    heatmap_data <- markers_df[, c("protein", domain_col, "avg_log2FC")]
    colnames(heatmap_data) <- c("protein", "domain", "value")
    heatmap_data <- heatmap_data[order(heatmap_data$domain,
                                       heatmap_data$value,
                                       decreasing = TRUE), , drop = FALSE]
    heatmap_data$protein <- factor(heatmap_data$protein,
                                  levels = unique(heatmap_data$protein))
    heatmap_data$domain <- factor(heatmap_data$domain,
                                  levels = unique(heatmap_data$domain))
    fill_label <- "Enrichment\n(log2 fold change)"
  }

  # The adjacency network, the area bars and the boundary map all call these
  # D1..Dn; a heatmap axis reading 1..28 is a second vocabulary for the same
  # domains.
  dom_lv <- levels(heatmap_data$domain)
  short_lab <- stats::setNames(.short_node_labels(dom_lv, "D"), dom_lv)
  n_dom <- length(dom_lv)
  n_prot <- nlevels(heatmap_data$protein)

  if (is.null(obj)) {
    # log2FC: symmetric so that "up in this domain" and "down in this domain"
    # are the same distance from white.
    m <- max(abs(heatmap_data$value), na.rm = TRUE)
    if (!is.finite(m) || m <= 0) m <- 1
    lim <- c(-m, m)
  } else {
    lim <- c(-2, 2)
    fill_label <- paste0(fill_label, "\ncapped at +/-2")
  }

  p <- ggplot2::ggplot(heatmap_data,
                       ggplot2::aes(x = .data$domain,
                                    y = .data$protein,
                                    fill = .data$value)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.2) +
    ggplot2::scale_x_discrete(labels = short_lab, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    # Fixed at +/-2 and squished, like every other z-scored heatmap in the
    # package: left free, one domain with a z of 4 compressed everything else
    # into a uniform pale band, and the panel carried no visible signal.
    scale_fill_spaomni_c(limits = lim, oob = scales::squish,
                         breaks = if (identical(lim, c(-2, 2))) c(-2, -1, 0, 1, 2)
                                  else ggplot2::waiver()) +
    ggplot2::coord_fixed() +
    ggplot2::guides(fill = .colourbar()) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
                   axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(
      title = "Marker proteins by spatial domain",
      subtitle = sprintf("%d %s across %d %s", n_prot, .plural("protein", n_prot),
                         n_dom, .plural("domain", n_dom)),
      x = NULL, y = NULL, fill = fill_label)

  # Sized to the tile grid rather than to the default 7x5 canvas: a 16 x 28
  # matrix in a square frame gave tiles three times wider than they were tall.
  # coord_fixed() makes the tiles square, so size the canvas from the tile
  # pitch (0.24 in) plus the label and legend margins.
  tile_in <- 0.24
  lab_in <- .text_width_in(levels(heatmap_data$protein))
  p <- .save_plot_if_requested(p, save_path,
    width = max(5, n_dom * tile_in + lab_in + 2.4),
    height = max(3.8, n_prot * tile_in + 1.9))
  p
}

# ============================================================================
# 8. plot_sp_domain_area - Domain area bar chart
# ============================================================================

#' Plot Spatial Domain Area
#'
#' Visualize domain size (2D convex-hull area) as a bar chart.
#'
#' @param obj Seurat object with spatial domains.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#' @param save_path Character or NULL. File path to save the plot.
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'
#' @return ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_sp_domain_area(obj)
#' }
#'
#' @export
plot_sp_domain_area <- function(obj, domain_col = "sp_domain", colors = NULL,
                                save_path = NULL) {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  .safe_require("ggplot2", "plot_sp_domain_area")

  stats_df <- sp_domain_stats(obj, domain_col = domain_col)
  stats_df$domain <- factor(stats_df$domain,
                            levels = .plot_level_order(stats_df$domain))
  colors <- .resolve_spaomni_colors(obj, domain_col, colors)

  # The adjacency network labels the same domains D1..Dn; two panels of one
  # figure calling domain 7 "7" and "D7" is a needless second vocabulary.
  short_lab <- .short_node_labels(levels(stats_df$domain), "D")
  names(short_lab) <- levels(stats_df$domain)
  stats_df$domain <- stats::reorder(stats_df$domain, -stats_df$area)
  n_dom <- nrow(stats_df)
  # Many domains: horizontal bars, so the canvas grows downwards with the
  # number of domains instead of becoming a 12-inch strip of thin columns.
  horizontal <- n_dom > 12
  if (horizontal) {
    stats_df$domain <- factor(stats_df$domain, levels = rev(levels(stats_df$domain)))
  }

  p <- ggplot2::ggplot(stats_df,
                       ggplot2::aes(x = .data$domain, y = .data$area,
                                    fill = .data$domain)) +
    ggplot2::geom_col(colour = "grey30", linewidth = 0.25, width = 0.78) +
    ggplot2::scale_x_discrete(labels = short_lab) +
    # 6e+05 is a computer's way of writing a number; the axis is measuring an
    # area a reader is meant to compare by eye.
    ggplot2::scale_y_continuous(
      labels = scales::label_number(scale_cut = scales::cut_short_scale()),
      expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    .theme_st_classic() +
    (if (horizontal) ggplot2::coord_flip() else
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))) +
    ggplot2::labs(
      title = sprintf("%s area", .pretty_label(domain_col)),
      subtitle = sprintf("%d %s, largest first; convex hull of the member cells",
                         nrow(stats_df),
                         .plural(.lower_first(.pretty_label(domain_col)),
                                 nrow(stats_df))),
      x = NULL, y = "Area (coordinate units squared)")

  if (horizontal) {
    w <- 6.2
    h <- .discrete_axis_height(n_dom, per_row = 0.24, base = 1.7, max = 11)
  } else {
    w <- max(5.5, 0.38 * n_dom + 2.6)
    h <- 4.8
  }
  p <- .save_plot_if_requested(p, save_path, width = w, height = h)
  p
}

# ============================================================================
# 10. plot_sp_domain_adjacency - Domain adjacency network
# ============================================================================

#' Plot Domain Adjacency Network
#'
#' Visualize spatial adjacency between domains as a network. Edge width reflects
#' the number of adjacent cross-domain cell pairs (frequency retained).
#'
#' @param obj Seurat object with spatial domains.
#' @param domain_col Metadata column with domain assignments (default: "sp_domain").
#' @param k Number of spatial nearest neighbors per cell (default: 5).
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot2 object, or NULL if no adjacencies are found.
#'
#' @examples
#' \dontrun{
#' plot_sp_domain_adjacency(obj)
#' }
#'
#' @export
plot_sp_domain_adjacency <- function(obj, domain_col = "sp_domain", k = 5,
                                     save_path = NULL) {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  .check_package("igraph")
  .safe_require("ggplot2", "plot_sp_domain_adjacency")
  .validate_meta_col(obj, domain_col, "domain_col")

  coords <- .get_spatial_coords(obj)[, c("x", "y")]
  domains <- as.character(obj@meta.data[[domain_col]])
  n_cells <- ncol(obj)
  k <- min(k, n_cells - 1)

  knn_idx <- .sp_spatial_knn_idx(coords, k, fn_name = "plot_sp_domain_adjacency")

  # Retain contact frequency: accumulate every cross-domain adjacent pair.
  pair_counts <- list()
  for (i in seq_len(n_cells)) {
    neighbors <- knn_idx[i, ]
    for (j in neighbors) {
      d1 <- domains[i]; d2 <- domains[j]
      if (d1 != d2) {
        pair <- paste(sort(c(d1, d2)), collapse = "_")
        pair_counts[[pair]] <- (pair_counts[[pair]] %||% 0) + 1
      }
    }
  }

  if (length(pair_counts) == 0) {
    .msg("No domain adjacencies found")
    return(NULL)
  }

  edge_pairs <- strsplit(names(pair_counts), "_")
  edge_df <- data.frame(
    from = vapply(edge_pairs, `[[`, character(1), 1),
    to = vapply(edge_pairs, `[[`, character(1), 2),
    weight = as.numeric(unlist(pair_counts)),
    stringsAsFactors = FALSE
  )

  n_spots_by_domain <- table(factor(domains, levels = .plot_level_order(domains)))
  p <- .plot_domain_adjacency_network(
    edge_df,
    n_spots_by_domain,
    title = "Spatial domain adjacency",
    unit = "cell"
  )

  p <- .save_plot_if_requested(p, save_path, width = 7.5, height = 6.2)
  p
}
