#' Spatial Proteomics Annotation Module for SpaOmni
#' @description
#' Handles protein marker annotation for spatial proteomics data including
#' cell type assignment, visualization, and composition analysis. All functions
#' are assay-adaptive (\code{assay = NULL} uses \code{Seurat::DefaultAssay}).
#'
#' @name sp_annotation
#' @keywords internal
NULL


#' Annotate Cell Types Using Protein Marker Panel
#'
#' @description
#' Annotate cell types using known protein marker panels. Marker scores are
#' computed either per cluster (\code{level = "cluster"}) or per cell
#' (\code{level = "cell"}), and each unit is assigned the highest-scoring cell
#' type. Units whose best type has fewer than \code{min_markers_found} markers
#' present, or a non-positive score, are labelled \code{unknown_label}.
#'
#' @param obj A Seurat object with protein expression data.
#' @param markers A named list mapping cell types to character vectors of
#'   protein markers.
#' @param group_by Character. Metadata column for cluster-level annotation
#'   (default: "seurat_clusters"). Ignored when \code{level = "cell"}.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param level Character. "cell" or "cluster" (default: "cluster").
#' @param min_markers_found Integer. Minimum markers of a cell type that must be
#'   present in the assay for that type to be assignable (default: 1).
#' @param unknown_label Character. Label for unassignable units (default:
#'   "Unknown").
#'
#' @details
#' Results are stored in metadata columns \code{sp_cell_type},
#' \code{sp_cell_type_score} (best marker score) and
#' \code{sp_cell_type_confidence} (gap between best and runner-up, normalized).
#'
#' @return Seurat object with annotation metadata columns added.
#'
#' @seealso [sp_annotate_panel()]
#'
#' @examples
#' \dontrun{
#' markers <- list(T_cell = c("CD3D", "CD3E"), B_cell = c("CD19", "MS4A1"))
#' obj <- sp_annotate_markers(obj, markers, level = "cluster")
#' }
#'
#' @export
sp_annotate_markers <- function(obj, markers, group_by = "seurat_clusters",
                                assay = NULL, level = c("cluster", "cell"),
                                min_markers_found = 1L, unknown_label = "Unknown") {
  .validate_seurat(obj)
  level <- match.arg(level)
  assay <- .resolve_sp_assay(obj, assay)

  if (!is.list(markers) || is.null(names(markers)) || any(!nzchar(names(markers)))) {
    stop("'markers' must be a named list of protein-marker vectors.",
         call. = FALSE)
  }

  expr <- .get_sp_expression(obj, assay = assay)

  # Restrict each cell type's markers to those present in the assay.
  avail_markers <- lapply(markers, function(m) intersect(m, rownames(expr)))
  n_found <- vapply(avail_markers, length, integer(1))
  usable <- names(avail_markers)[n_found >= min_markers_found]

  all_markers <- unique(unlist(markers))
  missing <- setdiff(all_markers, rownames(expr))
  if (length(missing) > 0) {
    warning("Markers not found in assay '", assay, "': ",
            paste(missing, collapse = ", "), call. = FALSE)
  }
  if (length(usable) == 0) {
    stop("No cell type has at least min_markers_found (", min_markers_found,
         ") markers present in assay '", assay, "'.", call. = FALSE)
  }

  # score_unit: mean marker expression per cell type over a set of cell columns.
  score_types <- function(cell_idx) {
    vapply(usable, function(ct) {
      m <- avail_markers[[ct]]
      mean(as.matrix(expr[m, cell_idx, drop = FALSE]))
    }, numeric(1))
  }

  assign_from_scores <- function(sc) {
    ord <- order(sc, decreasing = TRUE)
    best <- sc[ord[1]]
    second <- if (length(sc) > 1) sc[ord[2]] else 0
    label <- if (is.finite(best) && best > 0) names(sc)[ord[1]] else unknown_label
    conf <- if (is.finite(best) && best > 0) {
      (best - second) / (abs(best) + 1e-8)
    } else 0
    list(label = label, score = ifelse(is.finite(best), best, NA_real_),
         confidence = conf)
  }

  n_cells <- ncol(obj)
  labels <- character(n_cells)
  scores <- numeric(n_cells)
  confs  <- numeric(n_cells)

  if (level == "cluster") {
    .validate_meta_col(obj, group_by, "group_by")
    groups <- as.character(obj@meta.data[[group_by]])
    for (g in unique(groups)) {
      idx <- which(groups == g)
      res <- assign_from_scores(score_types(idx))
      labels[idx] <- res$label
      scores[idx] <- res$score
      confs[idx]  <- res$confidence
    }
  } else {
    for (i in seq_len(n_cells)) {
      res <- assign_from_scores(score_types(i))
      labels[i] <- res$label
      scores[i] <- res$score
      confs[i]  <- res$confidence
    }
  }

  obj@meta.data$sp_cell_type            <- labels
  obj@meta.data$sp_cell_type_score      <- scores
  obj@meta.data$sp_cell_type_confidence <- confs

  .msg("Annotated ", sum(labels != unknown_label), "/", n_cells,
       " cells (level = ", level, ", assay = ", assay, ")")

  obj <- .record_sp_step(obj, "sp_annotate_markers",
                         list(assay = assay, level = level, group_by = group_by,
                              min_markers_found = min_markers_found))
  obj
}


#' Annotate Using Panel Information (Weighted Marker Score)
#'
#' @description
#' Assign cell types to clusters using panel annotation information. For each
#' cluster and candidate cell type, a weighted marker score is computed as the
#' mean expression of the cell type's marker proteins (optionally weighted by a
#' \code{weight} column in \code{panel_info}); the highest-scoring type is
#' assigned. This replaces the earlier frequency-of-expressed-proteins heuristic.
#'
#' @param obj A Seurat object with protein expression data.
#' @param panel_info Data frame with columns \code{protein}, \code{cell_type}
#'   (and optionally \code{target}, \code{weight}).
#' @param group_by Character. Cluster column (default: "seurat_clusters").
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#'
#' @return Seurat object with a \code{sp_cell_type} metadata column.
#'
#' @seealso [sp_annotate_markers()]
#'
#' @examples
#' \dontrun{
#' panel_info <- data.frame(
#'   protein   = c("CD3D", "CD3E", "CD19", "MS4A1"),
#'   cell_type = c("T_cell", "T_cell", "B_cell", "B_cell")
#' )
#' obj <- sp_annotate_panel(obj, panel_info)
#' }
#'
#' @export
sp_annotate_panel <- function(obj, panel_info, group_by = "seurat_clusters",
                              assay = NULL) {
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)

  required_cols <- c("protein", "cell_type")
  if (!is.data.frame(panel_info) ||
      !all(required_cols %in% colnames(panel_info))) {
    stop("'panel_info' must be a data frame with columns: ",
         paste(required_cols, collapse = ", "), ".", call. = FALSE)
  }
  .validate_meta_col(obj, group_by, "group_by")

  expr <- .get_sp_expression(obj, assay = assay)

  panel_info$protein <- as.character(panel_info$protein)
  panel_info$cell_type <- as.character(panel_info$cell_type)
  weight <- if ("weight" %in% colnames(panel_info)) {
    as.numeric(panel_info$weight)
  } else rep(1, nrow(panel_info))
  if (any(weight < 0, na.rm = TRUE)) {
    stop("panel_info$weight must be non-negative.", call. = FALSE)
  }

  # Build per-cell-type weighted marker sets restricted to assay features.
  cell_types <- unique(panel_info$cell_type)
  type_markers <- lapply(cell_types, function(ct) {
    rows <- panel_info$cell_type == ct & panel_info$protein %in% rownames(expr)
    list(proteins = panel_info$protein[rows], weights = weight[rows])
  })
  names(type_markers) <- cell_types
  usable <- cell_types[vapply(type_markers, function(x) length(x$proteins) > 0,
                              logical(1))]
  if (length(usable) == 0) {
    stop("None of the panel_info proteins are present in assay '", assay, "'.",
         call. = FALSE)
  }

  clusters <- as.character(obj@meta.data[[group_by]])
  assignment <- setNames(rep(NA_character_, length(unique(clusters))),
                         unique(clusters))

  for (cl in names(assignment)) {
    idx <- which(clusters == cl)
    sc <- vapply(usable, function(ct) {
      tm <- type_markers[[ct]]
      w <- tm$weights
      if (sum(w) == 0) w <- rep(1, length(w))
      m <- as.matrix(expr[tm$proteins, idx, drop = FALSE])
      # weighted mean of per-protein mean expression
      stats::weighted.mean(Matrix::rowMeans(m), w = w)
    }, numeric(1))
    if (any(is.finite(sc)) && max(sc, na.rm = TRUE) > 0) {
      assignment[cl] <- names(sc)[which.max(sc)]
    }
  }

  obj@meta.data$sp_cell_type <- assignment[clusters]
  .msg("Panel annotation complete for ", sum(!is.na(assignment)), " clusters")

  obj <- .record_sp_step(obj, "sp_annotate_panel",
                         list(assay = assay, group_by = group_by))
  obj
}


# Shared expression gradient used across SP marker plots (matches ST module).
#' @keywords internal
.sp_cluster_mean_matrix <- function(obj, features, group_by, assay = NULL,
                                   layer = "data") {
  assay <- .resolve_sp_assay(obj, assay)
  expr <- .get_sp_expression(obj, features = features, assay = assay, layer = layer)
  features <- rownames(expr)

  clusters <- as.character(obj@meta.data[[group_by]])
  keep <- !is.na(clusters)
  expr <- expr[, keep, drop = FALSE]
  clusters <- clusters[keep]
  cluster_levels <- .sort_cluster_levels(clusters)

  mat <- sapply(cluster_levels, function(cl) {
    idx <- which(clusters == cl)
    Matrix::rowMeans(expr[, idx, drop = FALSE])
  })
  mat <- as.matrix(mat)
  rownames(mat) <- features
  colnames(mat) <- paste0("Cluster_", cluster_levels)
  mat
}


#' Violin Plot of Protein Markers
#'
#' @param obj A Seurat object with protein expression data.
#' @param markers Character vector, named list, or DEG data.frame.
#' @param group_by Character. Metadata column for grouping.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param top_n Numeric. Markers per cluster for DEG input.
#' @param p_adj_cutoff,logfc_threshold,only_pos Filtering for DEG input.
#' @param ncol Numeric or NULL. Panels per row. The default, \code{NULL},
#'   stacks the markers in a single column so that all of them share one group
#'   axis; give a number only if you want a grid of independent panels.
#' @param pt.size Numeric. Point size overlay (default 0, i.e. no points).
#' @param save_path Character or NULL. File path to save the plot.
#' @param features Character vector of features to plot directly, bypassing marker selection. If \code{NULL} (default), features come from \code{markers}.
#'
#' @return A ggplot object.
#'
#' @seealso [plot_sp_marker_violin()], [plot_sp_marker_heatmap()]
#'
#' @examples
#' \dontrun{
#' plot_sp_marker_violin(obj, sp_markers, top_n = 2, pt.size = 0, ncol = 3)
#' }
#'
#' @export
plot_sp_marker_violin <- function(obj,
                                  markers = NULL,
                                  features = NULL,
                                  group_by = "seurat_clusters",
                                  assay = NULL,
                                  top_n = 5,
                                  p_adj_cutoff = 0.05,
                                  logfc_threshold = 0,
                                  only_pos = TRUE,
                                  ncol = NULL,
                                  pt.size = 0,
                                  save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_sp_marker_violin")
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, group_by, "group_by")

  input <- if (!is.null(markers)) markers else features
  if (is.null(input)) {
    stop("Must provide 'markers' (DEG table, list, or vector).", call. = FALSE)
  }

  plot_features <- .coerce_markers(
    obj, input, output = "vector", assay = assay,
    top_n = top_n, p_adj_cutoff = p_adj_cutoff,
    logfc_threshold = logfc_threshold, only_pos = only_pos
  )

  # Seurat::VlnPlot() draws one free-standing panel per marker, each carrying
  # its own copy of the group axis. With fifteen markers and seventeen clusters
  # that is 255 tick labels at 6 pt, and the axis title reads "Identity" -- a
  # Seurat internal, not a variable a reader knows. Build the stacked violin
  # directly: one row per marker, one shared group axis at the foot.
  expr <- .get_sp_expression(obj, features = plot_features, assay = assay)
  plot_features <- rownames(expr)
  grp <- as.character(obj@meta.data[[group_by]])
  keep <- !is.na(grp)
  expr <- expr[, keep, drop = FALSE]
  grp <- grp[keep]
  if (!length(grp)) {
    stop("No cell carries a value in '", group_by, "'.", call. = FALSE)
  }

  plot_data <- data.frame(
    group = factor(grp, levels = .plot_level_order(grp)),
    feature = factor(rep(plot_features, each = length(grp)),
                     levels = plot_features),
    expression = as.numeric(t(as.matrix(expr))),
    stringsAsFactors = FALSE
  )
  n_grp <- nlevels(plot_data$group)
  n_feat <- length(plot_features)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$group, y = .data$expression,
                                               fill = .data$group)) +
    ggplot2::geom_violin(scale = "width", width = 0.9, linewidth = 0.2,
                         colour = "grey30", trim = TRUE)

  if (is.numeric(pt.size) && length(pt.size) == 1L && pt.size > 0) {
    p <- p + .maybe_rasterise(
      ggplot2::geom_jitter(width = 0.2, size = pt.size, alpha = 0.15,
                           colour = "grey20", shape = 16, stroke = 0),
      nrow(plot_data))
  }

  stacked <- is.null(ncol) || ncol <= 1
  p <- p +
    scale_fill_spaomni(guide = "none") +
    ggplot2::labs(
      title = sprintf("Marker expression by %s",
                      .lower_first(.pretty_label(group_by))),
      subtitle = sprintf("%s, %d %s, %d %s; violins scaled to equal width",
                         .count_label(length(grp), .obs_unit(obj)),
                         n_grp, .plural("group", n_grp),
                         n_feat, .plural("marker", n_feat)),
      x = .pretty_label(group_by),
      y = sprintf("%s expression", .pretty_label(assay))
    ) +
    theme_spaomni() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())

  if (stacked) {
    # Strips on the right and no y tick labels: at half an inch a row there is
    # no space for a scale, and the comparison the figure is for is across
    # groups within a marker, not across markers.
    p <- p +
      ggplot2::facet_grid(feature ~ ., scales = "free_y", switch = "y") +
      ggplot2::scale_y_continuous(breaks = NULL, expand = ggplot2::expansion(mult = c(0, 0.05))) +
      ggplot2::theme(
        strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, size = 9),
        strip.placement = "outside",
        panel.spacing.y = grid::unit(1.5, "pt"),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
      )
    width <- max(6.5, 0.32 * n_grp + 3)
    height <- max(4.5, 0.52 * n_feat + 1.8)
  } else {
    ncol <- min(as.integer(ncol), n_feat)
    p <- p +
      ggplot2::facet_wrap(~feature, ncol = ncol, scales = "free_y") +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1,
                                                         vjust = 1, size = 8),
                     strip.text = ggplot2::element_text(face = "bold"))
    # Each panel carries its own group axis: give every group ~0.17 in so the
    # rotated labels do not collide, and keep panels at least 2.4 in wide.
    panel_w <- max(2.4, 0.17 * n_grp + 0.6)
    width <- ncol * panel_w + 1
    height <- 2.1 * ceiling(n_feat / ncol) + 1.3
  }

  .save_annotation_plot(p, save_path, width = width, height = height)
  p
}


#' Heatmap of Protein Markers
#'
#' Cluster-averaged protein expression heatmap (pheatmap when available).
#' Accepts DEG data.frame, marker list, or character vector.
#'
#' @param obj A Seurat object with protein expression data.
#' @param markers Character vector, named list, or DEG data.frame.
#' @param group_by Character. Metadata column for grouping.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param layer Character. Expression layer (default \code{"data"}).
#' @param scale_rows Logical. Z-score each protein across clusters.
#' @param top_n Numeric. Markers per cluster for DEG / list input.
#' @param p_adj_cutoff,logfc_threshold,only_pos Filtering for DEG input.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return pheatmap object (preferred) or ggplot2 fallback.
#'
#' @seealso [plot_sp_marker_heatmap()], [plot_sp_marker_violin()]
#'
#' @examples
#' \dontrun{
#' plot_sp_marker_heatmap(obj, sp_markers, top_n = 5)
#' }
#'
#' @export
plot_sp_marker_heatmap <- function(obj,
                                   markers,
                                   group_by = "seurat_clusters",
                                   assay = NULL,
                                   layer = "data",
                                   scale_rows = TRUE,
                                   top_n = 5,
                                   p_adj_cutoff = 0.05,
                                   logfc_threshold = 0,
                                   only_pos = TRUE,
                                   save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_sp_marker_heatmap")
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, group_by, "group_by")

  features <- .coerce_markers(
    obj, markers, output = "vector", assay = assay,
    top_n = top_n, p_adj_cutoff = p_adj_cutoff,
    logfc_threshold = logfc_threshold, only_pos = only_pos
  )

  mat <- .sp_cluster_mean_matrix(obj, features, group_by, assay = assay, layer = layer)

  if (isTRUE(scale_rows)) {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }

  # Square cells of fixed size; the canvas follows the matrix so tiles never
  # stretch into bars and labels keep their printed size.
  cell_pt <- 16
  lab_w_in <- .text_width_in(rownames(mat), 9)
  col_lab_in <- .text_width_in(colnames(mat), 9) * 0.75
  width <- ncol(mat) * cell_pt / 72 + lab_w_in + 0.6 + 1.2 + 0.4
  height <- nrow(mat) * cell_pt / 72 + col_lab_in + 0.55 + 0.9
  n_cols <- 100L
  heat_cols <- .div_ramp(n_cols)
  heat_breaks <- if (isTRUE(scale_rows)) seq(-2, 2, length.out = n_cols + 1L) else NULL

  if (requireNamespace("pheatmap", quietly = TRUE)) {
    pheatmap_args <- list(
      mat = mat,
      color = if (isTRUE(scale_rows)) heat_cols else .insitu_ramp(n_cols),
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      border_color = "white",
      cellwidth = cell_pt,
      cellheight = cell_pt,
      treeheight_row = 25,
      treeheight_col = 25,
      fontsize = 9,
      fontsize_row = 9,
      fontsize_col = 9,
      angle_col = 45,
      legend_breaks = if (isTRUE(scale_rows)) -2:2 else NA,
      main = paste0(
        "Protein markers by ", .lower_first(.pretty_label(group_by)),
        if (isTRUE(scale_rows)) " (row z-score, capped at \u00b12)"
        else " (mean expression)"),
      silent = TRUE
    )
    if (!is.null(heat_breaks)) pheatmap_args$breaks <- heat_breaks
    if (!isTRUE(scale_rows)) pheatmap_args$legend_breaks <- NULL
    p <- do.call(pheatmap::pheatmap, pheatmap_args)
    width <- max(width, .text_width_in(pheatmap_args$main, 10.5) + 0.6)
    p <- .save_plot_if_requested(p, save_path, width = width, height = height)
    return(p)
  }

  plot_df <- as.data.frame(as.table(mat))
  colnames(plot_df) <- c("Protein", "Cluster", "Expression")

  fill_scale <- if (isTRUE(scale_rows)) {
    scale_fill_spaomni_c(limits = c(-2, 2), oob = scales::squish)
  } else {
    ggplot2::scale_fill_gradientn(colours = .insitu_ramp())
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$Cluster, y = .data$Protein,
                                             fill = .data$Expression)) +
    ggplot2::geom_tile() +
    fill_scale +
    ggplot2::labs(
      title = sprintf("Protein markers by %s",
                      .lower_first(.pretty_label(group_by))),
      subtitle = if (isTRUE(scale_rows)) "Row z-scored mean expression"
                 else "Mean expression",
      x = NULL, y = NULL,
      fill = if (isTRUE(scale_rows)) "z-score" else "Expression") +
    .theme_st_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )

  .save_annotation_plot(p, save_path, width = width, height = height)
  p
}


#' Spatial Maps of Protein Expression
#'
#' @description
#' Spatial visualisation of protein expression using \code{x}/\code{y}
#' coordinates and ggplot (does not rely on \code{Seurat::SpatialFeaturePlot}).
#' Accepts DEG data.frame, marker list, or character vector.
#'
#' @param obj A Seurat object with spatial coordinates.
#' @param markers Character vector, named list, or DEG data.frame.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param top_n Numeric. Markers per cluster for DEG input.
#' @param p_adj_cutoff,logfc_threshold,only_pos Filtering for DEG input.
#' @param pt.size Numeric or NULL. Point size; derived from the extent of the
#'   section when NULL.
#' @param ncol Integer. Facet columns.
#' @param save_path Character or NULL. File path to save the plot.
#' @param features Character vector of features to plot directly, bypassing marker selection. If \code{NULL} (default), features come from \code{markers}.
#'
#' @return A ggplot object: one facet per protein on a shared colour scale.
#'
#' @seealso [plot_sp_annotation_spatial()], [plot_sp_protein_spatial()]
#'
#' @examples
#' \dontrun{
#' plot_sp_protein_expression_spatial(obj, sp_markers, top_n = 2, ncol = 3)
#' }
#'
#' @export
plot_sp_protein_expression_spatial <- function(obj,
                                                markers = NULL,
                                                features = NULL,
                                                assay = NULL,
                                                top_n = 2,
                                                p_adj_cutoff = 0.05,
                                                logfc_threshold = 0,
                                                only_pos = TRUE,
                                                pt.size = NULL,
                                                ncol = 3,
                                                save_path = NULL) {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  assay <- .resolve_sp_assay(obj, assay)

  input <- if (!is.null(markers)) markers else features
  if (is.null(input)) {
    stop("Must provide 'markers' (DEG table, list, or vector).", call. = FALSE)
  }

  features <- .coerce_markers(
    obj, input, output = "vector", assay = assay,
    top_n = top_n, p_adj_cutoff = p_adj_cutoff,
    logfc_threshold = logfc_threshold, only_pos = only_pos
  )

  # This used to assemble its own patchwork of panels, each with a private
  # colour bar on its own range -- so a pale panel and a dark panel could be
  # showing the same expression, and the reader could not compare across
  # markers, which is the only reason to put them side by side. Hand the
  # coerced feature list to the one function that draws this properly.
  plot_sp_protein_spatial(obj, features = features, pt.size = pt.size,
                          ncol = ncol, assay = assay, save_path = save_path)
}


#' Spatial Maps of Annotated Cell Types
#'
#' @description
#' Spatial visualisation of annotated cell types using \code{x}/\code{y}
#' coordinates and ggplot (does not rely on \code{Seurat::SpatialDimPlot}).
#'
#' @param obj A Seurat object with spatial coordinates and cell type annotation.
#' @param group_by Character. Cell type column (default: "sp_cell_type").
#' @param pt.size Numeric or NULL. Point size. When NULL (default) the size is
#'   derived from the number of cells so that dense single-cell sections stay
#'   legible instead of collapsing into invisible dust.
#' @param save_path Character or NULL. File path to save the plot.
#' @param alpha Numeric in [0, 1]. Point opacity (default: 0.9).
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'
#' @return A ggplot2 object.
#'
#' @seealso [plot_sp_protein_expression_spatial()]
#'
#' @examples
#' \dontrun{
#' plot_sp_annotation_spatial(obj, group_by = "sp_cell_type")
#' }
#'
#' @export
plot_sp_annotation_spatial <- function(obj, group_by = "sp_cell_type",
                                       pt.size = NULL, alpha = 0.9,
                                       colors = NULL, save_path = NULL) {
  .plot_xy_discrete_st_style(
    obj = obj,
    group_by = group_by,
    # NULL, not "Spatial Distribution - sp_cell_type": the helper builds a title
    # from the column name that reads as English rather than as a variable.
    title = NULL,
    pt.size = pt.size,
    alpha = alpha,
    colors = colors,
    save_path = save_path
  )
}


#' Cell Type Proportion Bar Chart
#'
#' @param obj A Seurat object with cell type annotations.
#' @param group_by Character. Cell type column (default: "sp_cell_type").
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 bar chart.
#'
#' @seealso [plot_sp_composition_stack()]
#'
#' @examples
#' \dontrun{
#' plot_sp_celltype_proportion(obj, group_by = "sp_cell_type")
#' }
#'
#' @export
plot_sp_celltype_proportion <- function(obj, group_by = "sp_cell_type",
                                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_sp_celltype_proportion")
  .validate_meta_col(obj, group_by, "group_by")

  cell_types <- as.character(obj@meta.data[[group_by]])
  cell_types <- cell_types[!is.na(cell_types)]
  if (!length(cell_types)) {
    stop("No cell carries a value in '", group_by, "'.", call. = FALSE)
  }
  tab <- table(cell_types)
  prop_data <- data.frame(
    cell_type = names(tab),
    proportion = as.numeric(tab) / sum(tab),
    count = as.numeric(tab),
    stringsAsFactors = FALSE
  )
  prop_data <- prop_data[order(-prop_data$count), ]
  prop_data$cell_type <- factor(prop_data$cell_type, levels = prop_data$cell_type)

  p <- ggplot2::ggplot(prop_data,
                       ggplot2::aes(x = .data$cell_type,
                                    y = .data$proportion,
                                    fill = .data$cell_type)) +
    ggplot2::geom_col(width = 0.75) +
    # The bar heights are the whole content of the figure and they are shares;
    # a reader should not have to convert 0.12 into "12%" in their head.
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", 100 * .data$proportion)),
                       vjust = -0.4, size = 3, colour = "grey25") +
    ggplot2::scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0, 0.10))) +
    # Keyed on the level names, so a cell type is the same colour here as in
    # the composition and alluvial panels beside it.
    ggplot2::scale_fill_manual(values = .group_colors(cell_types), guide = "none") +
    theme_spaomni() +
    ggplot2::labs(
      title = sprintf("%s composition", .pretty_label(group_by)),
      subtitle = sprintf("%s in %d %s",
                         .count_label(length(cell_types), .obs_unit(obj)),
                         nrow(prop_data),
                         .plural(.lower_first(.pretty_label(group_by)),
                                 nrow(prop_data))),
      x = NULL, y = "Share of cells") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1),
                   panel.grid.major.x = ggplot2::element_blank())

  p <- .save_plot_if_requested(p, save_path,
                          width = max(6, 0.7 * nrow(prop_data) + 3), height = 5)
  p
}


#' Stacked Composition Bar Chart
#'
#' @param obj A Seurat object with cell type annotations.
#' @param group_by Character. Cell type column (default: "sp_cell_type").
#' @param split_by Character. Column to split bars by (default: "seurat_clusters").
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 stacked bar chart.
#'
#' @seealso [plot_sp_celltype_proportion()], [plot_sp_annotation_alluvial()]
#'
#' @examples
#' \dontrun{
#' plot_sp_composition_stack(obj, group_by = "sp_cell_type",
#'                           split_by = "seurat_clusters")
#' }
#'
#' @export
plot_sp_composition_stack <- function(obj, group_by = "sp_cell_type",
                                      split_by = "seurat_clusters",
                                      save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_sp_composition_stack")
  .validate_meta_col(obj, group_by, "group_by")
  .validate_meta_col(obj, split_by, "split_by")

  comp_table <- table(obj@meta.data[[split_by]], obj@meta.data[[group_by]])
  comp_df <- as.data.frame(comp_table, stringsAsFactors = FALSE)
  colnames(comp_df) <- c(split_by, group_by, "Count")
  # Proportion within each split group.
  comp_df <- do.call(rbind, lapply(
    split(comp_df, comp_df[[split_by]]),
    function(d) { d$Proportion <- d$Count / sum(d$Count); d }
  ))
  rownames(comp_df) <- NULL

  # Cluster ids are numbers stored as text: left alone, the axis runs
  # 0, 1, 10, 11, ... 2, 3, which no reader expects.
  split_lv <- .plot_level_order(comp_df[[split_by]])
  comp_df[[split_by]] <- factor(comp_df[[split_by]], levels = split_lv)
  comp_df[[group_by]] <- factor(comp_df[[group_by]],
                                levels = names(.group_colors(comp_df[[group_by]])))

  n_split <- length(split_lv)
  split_n <- tapply(comp_df$Count, comp_df[[split_by]], sum)
  # One line, rotated: stacked two-line labels ran into their neighbours as
  # soon as the counts reached four digits ("(2,298)(2,295)(2,280)").
  axis_lab <- stats::setNames(
    sprintf("%s (%s)", split_lv,
            format(as.integer(split_n[split_lv]), big.mark = ",", trim = TRUE)),
    split_lv)

  p <- ggplot2::ggplot(comp_df,
                       ggplot2::aes(x = .data[[split_by]], y = .data$Proportion,
                                    fill = .data[[group_by]])) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::scale_x_discrete(labels = axis_lab) +
    ggplot2::scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::scale_fill_manual(values = .group_colors(comp_df[[group_by]]),
                               name = .pretty_label(group_by)) +
    theme_spaomni() +
    ggplot2::labs(
      title = sprintf("%s composition by %s",
                      .pretty_label(group_by),
                      .lower_first(.pretty_label(split_by))),
      # A label that is already plural produced "17 Seurat clusters(s)"; say
      # "groups" and let the title name the variable.
      subtitle = sprintf("%s in %d %s; the count beside each label is its size",
                         .count_label(sum(comp_df$Count), .obs_unit(obj)),
                         n_split, .plural("group", n_split)),
      x = NULL, y = "Share of cells") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid.major.x = ggplot2::element_blank())

  p <- .save_plot_if_requested(p, save_path,
                          width = max(7, 0.38 * n_split + 3.2), height = 5.6)
  p
}


#' Alluvial Plot of Cluster to Cell Type Mapping
#'
#' @param obj A Seurat object with clusters and cell type annotations.
#' @param from Character. Source metadata column (default: "seurat_clusters").
#' @param to Character. Target metadata column (default: "sp_cell_type").
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 alluvial plot.
#'
#' @seealso [plot_sp_composition_stack()]
#'
#' @examples
#' \dontrun{
#' plot_sp_annotation_alluvial(obj, from = "seurat_clusters", to = "sp_cell_type")
#' }
#'
#' @export
plot_sp_annotation_alluvial <- function(obj, from = "seurat_clusters",
                                        to = "sp_cell_type", save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_sp_annotation_alluvial")
  .safe_require("ggalluvial", "plot_sp_annotation_alluvial")
  .validate_meta_col(obj, from, "from")
  .validate_meta_col(obj, to, "to")

  flow_df <- as.data.frame(table(obj@meta.data[[from]], obj@meta.data[[to]]),
                           stringsAsFactors = FALSE)
  colnames(flow_df) <- c("Source", "Target", "Freq")

  p <- .alluvial_flow_plot(
    flow_df, left = "Source", right = "Target", count = "Freq",
    left_lab = .pretty_label(from), right_lab = .pretty_label(to),
    fill_by = "Target", fill_lab = .pretty_label(to),
    # Same colour key as the proportion and composition panels: the ribbons and
    # the bars are describing the same cell types.
    colors = .group_colors(flow_df$Target),
    title = sprintf("%s mapped to %s", .pretty_label(from),
                    .lower_first(.pretty_label(to))),
    subtitle = paste0("Ribbon width is the number of cells (n = ",
                      format(sum(flow_df$Freq), big.mark = ","), ")")
  )

  sz <- attr(p, "spaomni_size")
  p <- .save_plot_if_requested(p, save_path, width = sz[1], height = sz[2])
  p
}

