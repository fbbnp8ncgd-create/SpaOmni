# ============================================================================
# SpaOmni trajectory module
#
# Stable integration of two external trajectory backends:
#   * Slingshot (cluster-based principal curves over a reduction)
#   * Monocle3  (principal-graph pseudotime, native cell_data_set conversion)
#
# All results are stored under, and namespaced by `output_prefix` so that
# multiple runs (different roots, lineages, reductions) never overwrite each
# other:
#   obj@misc$spaomni$trajectory$slingshot[[output_prefix]]
#   obj@misc$spaomni$trajectory$monocle3[[output_prefix]]
# ============================================================================

# ----------------------------------------------------------------------------
# Storage helpers
# ----------------------------------------------------------------------------

#' Ensure the misc$spaomni$trajectory slot exists for a backend
#'
#' @param obj A Seurat object
#' @param method Backend name ("slingshot" or "monocle3")
#' @param output_prefix Result namespace (kept for symmetry / future use)
#' @return The Seurat object with the nested list slot initialised
#' @keywords internal
.ensure_spaomni_trajectory_slot <- function(obj, method, output_prefix = NULL) {
  if (is.null(obj@misc$spaomni)) {
    obj@misc$spaomni <- list()
  }
  if (is.null(obj@misc$spaomni$trajectory)) {
    obj@misc$spaomni$trajectory <- list()
  }
  if (is.null(obj@misc$spaomni$trajectory[[method]])) {
    obj@misc$spaomni$trajectory[[method]] <- list()
  }
  obj
}

#' Store a trajectory result list under a backend / prefix
#'
#' @param obj A Seurat object
#' @param method Backend name ("slingshot" or "monocle3")
#' @param output_prefix Result namespace
#' @param result_list Named list with backend results
#' @return The Seurat object with the result stored
#' @keywords internal
.store_trajectory_result <- function(obj, method, output_prefix, result_list) {
  obj <- .ensure_spaomni_trajectory_slot(obj, method, output_prefix)
  obj@misc$spaomni$trajectory[[method]][[output_prefix]] <- result_list
  obj
}

#' Retrieve a stored trajectory result list
#'
#' @param obj A Seurat object
#' @param method Backend name ("slingshot" or "monocle3")
#' @param output_prefix Result namespace
#' @return The stored result list, or \code{NULL} if absent
#' @keywords internal
.get_trajectory_result <- function(obj, method, output_prefix) {
  if (is.null(obj@misc$spaomni) || is.null(obj@misc$spaomni$trajectory)) {
    return(NULL)
  }
  method_results <- obj@misc$spaomni$trajectory[[method]]
  if (is.null(method_results)) {
    return(NULL)
  }
  # New nested structure keyed by output_prefix.
  if (!is.null(method_results[[output_prefix]])) {
    return(method_results[[output_prefix]])
  }
  # Backward compatibility: legacy flat structure stored the result list
  # directly under the backend name.
  if (!is.null(method_results$pseudotime_col)) {
    return(method_results)
  }
  NULL
}

#' Detect the (x, y) coordinate columns of a spatial coordinate table
#'
#' Supports the common SpaOmni / Seurat conventions. Returns the columns in
#' (x, y) order.
#'
#' @param coords A data.frame / matrix of coordinates
#' @return Length-2 character vector of column names, or \code{NULL}
#' @keywords internal
.coord_xy_cols <- function(coords) {
  cn <- colnames(coords)
  if (is.null(cn)) {
    return(NULL)
  }
  candidates <- list(
    c("x", "y"),
    c("spatial_1", "spatial_2"),
    c("imagecol", "imagerow"),
    c("imagerow", "imagecol")
  )
  for (pair in candidates) {
    if (all(pair %in% cn)) {
      return(pair)
    }
  }
  if (length(cn) >= 2L) {
    return(cn[1:2])
  }
  NULL
}

# ----------------------------------------------------------------------------
# Slingshot backend
# ----------------------------------------------------------------------------

#' Slingshot Trajectory Analysis (backend)
#'
#' Run Slingshot trajectory inference on a Seurat object using a specified
#' dimension reduction. By default, inference uses PCA (dims \code{1:10}), which
#' is more stable than UMAP for trajectory fitting. Pseudotime is estimated per
#' lineage and, when multiple lineages are detected, each cell is assigned to
#' its primary (highest-weight) lineage.
#'
#' @param obj A Seurat object with dimension reductions.
#' @param cluster_col Metadata column with cluster assignments
#'   (default \code{"seurat_clusters"}).
#' @param reduction Dimension reduction for Slingshot inference
#'   (default \code{"pca"}).
#' @param dims Reduction dimensions passed to Slingshot (default \code{1:10}).
#'   Only these dimensions are used; the full embedding is never passed.
#' @param start_cluster Cluster id used as the trajectory start
#'   (\code{start.clus}), or \code{NULL}.
#' @param end_clusters Cluster id(s) used as trajectory end(s)
#'   (\code{end.clus}), or \code{NULL}.
#' @param output_prefix Result namespace and metadata column prefix
#'   (default \code{"slingshot"}).
#' @param min_cells_per_cluster Minimum cells required to keep a cluster
#'   (default \code{5}).
#' @param smoother Curve smoother passed to Slingshot (default
#'   \code{"smooth.spline"}).
#' @param stretch Slingshot \code{stretch} parameter (default \code{2}).
#' @param approx_points Slingshot \code{approx_points} parameter
#'   (default \code{150}).
#' @param overwrite Overwrite an existing result for \code{output_prefix}
#'   (default \code{FALSE}).
#' @param seed Random seed for reproducibility (default \code{123}).
#'
#' @return The Seurat object with per-lineage and primary-lineage pseudotime in
#'   metadata (\code{<output_prefix>_pseudotime}, \code{<output_prefix>_lineage_i},
#'   \code{<output_prefix>_primary_lineage}) and full results in
#'   \code{obj@misc$spaomni$trajectory$slingshot[[output_prefix]]}. Cells not
#'   used during inference receive \code{NA} pseudotime.
#' @export
#' @examples
#' \dontrun{
#' obj <- st_trajectory_slingshot(obj, cluster_col = "seurat_clusters",
#'                                start_cluster = "0")
#' }
st_trajectory_slingshot <- function(obj,
                                     cluster_col = "seurat_clusters",
                                     reduction = "pca",
                                     dims = 1:10,
                                     start_cluster = NULL,
                                     end_clusters = NULL,
                                     output_prefix = "slingshot",
                                     min_cells_per_cluster = 5L,
                                     smoother = "smooth.spline",
                                     stretch = 2,
                                     approx_points = 150,
                                     overwrite = FALSE,
                                     seed = 123) {
  .check_package("slingshot")
  .validate_seurat(obj)

  if (!cluster_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", cluster_col, "' not found in metadata"), call. = FALSE)
  }

  if (!reduction %in% names(obj@reductions)) {
    stop(paste0("Reduction '", reduction, "' not found"), call. = FALSE)
  }

  min_cells_per_cluster <- as.integer(min_cells_per_cluster)
  if (length(min_cells_per_cluster) != 1L || is.na(min_cells_per_cluster) ||
      min_cells_per_cluster < 1L) {
    stop("min_cells_per_cluster must be a positive integer", call. = FALSE)
  }

  existing <- .get_trajectory_result(obj, "slingshot", output_prefix)
  if (!is.null(existing) && !isTRUE(overwrite)) {
    .msg(
      "info",
      paste0(
        "Slingshot result for output_prefix '", output_prefix,
        "' already exists; set overwrite = TRUE to replace it."
      )
    )
    return(.sync_pseudotime_from_misc(obj, paste0(output_prefix, "_pseudotime")))
  }

  pseudotime_col <- paste0(output_prefix, "_pseudotime")
  primary_lineage_col <- paste0(output_prefix, "_primary_lineage")

  tryCatch({
    set.seed(seed)

    all_cells <- colnames(obj)
    embed <- Seurat::Embeddings(obj, reduction = reduction)
    if (is.null(rownames(embed))) {
      rownames(embed) <- all_cells
    }

    dims <- as.integer(dims)
    if (any(is.na(dims)) || any(dims < 1L) || max(dims) > ncol(embed)) {
      .msg(
        "error",
        paste0(
          "Invalid dims for reduction '", reduction, "' (",
          ncol(embed), " dimensions available)"
        )
      )
      return(obj)
    }
    coords <- embed[, dims, drop = FALSE]

    clusters <- obj@meta.data[[cluster_col]]
    names(clusters) <- all_cells
    clusters_chr <- as.character(clusters)
    names(clusters_chr) <- all_cells

    # 1. Drop cells with NA / empty cluster labels.
    used <- !is.na(clusters_chr) & nzchar(trimws(clusters_chr))
    n_na_cluster <- sum(!used)
    if (n_na_cluster > 0L) {
      .msg("info", paste("Excluded", n_na_cluster,
                         "cell(s) with NA/empty", cluster_col))
    }

    # 2. Drop cells with non-finite coordinates.
    coords_finite <- rowSums(!is.finite(coords)) == 0L
    names(coords_finite) <- rownames(coords)
    n_bad_coords <- sum(used & !coords_finite[all_cells], na.rm = TRUE)
    if (n_bad_coords > 0L) {
      used <- used & coords_finite[all_cells]
      .msg("info", paste("Excluded", n_bad_coords,
                         "cell(s) with NA/Inf", reduction, "coordinates"))
    }

    if (!any(used)) {
      stop("No cells remain after removing invalid labels and embeddings", call. = FALSE)
    }

    # 3. Drop clusters with too few cells.
    cluster_counts <- table(clusters_chr[used])
    keep_clusters <- names(cluster_counts)[cluster_counts >= min_cells_per_cluster]
    n_small_clusters <- sum(cluster_counts < min_cells_per_cluster)
    if (n_small_clusters > 0L) {
      n_small_cells <- sum(cluster_counts[cluster_counts < min_cells_per_cluster])
      used <- used & clusters_chr %in% keep_clusters
      .msg(
        "info",
        paste(
          "Excluded", n_small_cells, "cell(s) from", n_small_clusters,
          "cluster(s) with fewer than", min_cells_per_cluster, "cells"
        )
      )
    }

    remaining_clusters <- sort(unique(clusters_chr[used]))
    if (length(remaining_clusters) < 2L) {
      .msg(
        "error",
        paste0(
          "At least 2 clusters are required after filtering; found ",
          length(remaining_clusters)
        )
      )
      return(obj)
    }

    if (!is.null(start_cluster) &&
        !as.character(start_cluster) %in% remaining_clusters) {
      .msg(
        "error",
        paste0(
          "start_cluster '", start_cluster,
          "' is not among retained clusters: ",
          paste(remaining_clusters, collapse = ", ")
        )
      )
      return(obj)
    }

    if (!is.null(end_clusters)) {
      missing_end <- setdiff(as.character(end_clusters), remaining_clusters)
      if (length(missing_end) > 0L) {
        .msg(
          "error",
          paste0(
            "end_clusters not among retained clusters: ",
            paste(missing_end, collapse = ", "),
            ". Available: ", paste(remaining_clusters, collapse = ", ")
          )
        )
        return(obj)
      }
    }

    used_cells <- all_cells[used]
    coords_sub <- coords[used_cells, , drop = FALSE]
    clusters_sub <- clusters_chr[used_cells]

    sling_result <- slingshot::slingshot(
      data = coords_sub,
      clusterLabels = clusters_sub,
      start.clus = start_cluster,
      end.clus = end_clusters,
      smoother = smoother,
      stretch = stretch,
      approx_points = approx_points
    )

    pseudotimes <- slingshot::slingPseudotime(sling_result)
    curve_weights <- tryCatch(
      slingshot::slingCurveWeights(sling_result),
      error = function(e) NULL
    )
    n_lineages <- ncol(pseudotimes)

    # Per-lineage pseudotime columns.
    lineage_cols <- character(n_lineages)
    for (i in seq_len(n_lineages)) {
      col_name <- paste0(output_prefix, "_lineage_", i)
      lineage_vals <- rep(NA_real_, length(all_cells))
      names(lineage_vals) <- all_cells
      vals <- pseudotimes[, i]
      vals[!is.finite(vals)] <- NA_real_
      lineage_vals[rownames(pseudotimes)] <- vals
      obj@meta.data[[col_name]] <- lineage_vals
      lineage_cols[i] <- col_name
    }

    # Primary lineage + summary pseudotime.
    primary <- .slingshot_primary_lineage(pseudotimes, curve_weights)

    full_pt <- rep(NA_real_, length(all_cells))
    names(full_pt) <- all_cells
    full_pt[names(primary$pseudotime)] <- primary$pseudotime
    obj@meta.data[[pseudotime_col]] <- full_pt

    full_primary <- rep(NA_integer_, length(all_cells))
    names(full_primary) <- all_cells
    full_primary[names(primary$lineage)] <- primary$lineage
    obj@meta.data[[primary_lineage_col]] <- full_primary

    result_list <- list(
      result = sling_result,
      curves = slingshot::slingCurves(sling_result),
      pseudotime = full_pt,
      curve_weights = curve_weights,
      pseudotime_col = pseudotime_col,
      lineage_cols = lineage_cols,
      primary_lineage_col = primary_lineage_col,
      cluster_col = cluster_col,
      reduction = reduction,
      dims = dims,
      start_cluster = start_cluster,
      end_clusters = end_clusters,
      min_cells_per_cluster = min_cells_per_cluster,
      cells_used = used_cells,
      cells_excluded = setdiff(all_cells, used_cells),
      clusters_used = remaining_clusters,
      clusters_excluded = setdiff(
        sort(unique(clusters_chr[!is.na(clusters_chr) & nzchar(clusters_chr)])),
        remaining_clusters
      )
    )
    obj <- .store_trajectory_result(obj, "slingshot", output_prefix, result_list)

    .msg(
      "success",
      paste(
        "Slingshot analysis complete:",
        n_lineages, "lineage(s) detected using",
        length(used_cells), "cell(s) across",
        length(remaining_clusters), "cluster(s)"
      )
    )
    return(obj)

  }, error = function(e) {
    stop(paste("Slingshot failed:", conditionMessage(e)), call. = FALSE)
  })
}

#' Slingshot Trajectory Analysis (compatibility wrapper)
#'
#' Backward-compatible wrapper around \code{\link{st_trajectory_slingshot}}.
#' Produces the \code{slingshot_pseudotime} metadata column.
#'
#' @inheritParams st_trajectory_slingshot
#' @param ... Additional arguments passed to \code{\link{st_trajectory_slingshot}}.
#' @return See \code{\link{st_trajectory_slingshot}}.
#' @export
#' @examples
#' \dontrun{
#' obj <- st_pseudotime_slingshot(obj, cluster_col = "seurat_clusters")
#' }
st_pseudotime_slingshot <- function(obj, cluster_col = "seurat_clusters",
                                     start_cluster = NULL, end_clusters = NULL,
                                     reduction = "pca",
                                     min_cells_per_cluster = 5L,
                                     output_prefix = "slingshot", ...) {
  st_trajectory_slingshot(
    obj,
    cluster_col = cluster_col,
    reduction = reduction,
    start_cluster = start_cluster,
    end_clusters = end_clusters,
    output_prefix = output_prefix,
    min_cells_per_cluster = min_cells_per_cluster,
    ...
  )
}

# ----------------------------------------------------------------------------
# Monocle3 backend
# ----------------------------------------------------------------------------

#' Monocle3 Trajectory Analysis (backend)
#'
#' Run Monocle3 trajectory inference on a Seurat object. The object is
#' converted to a \code{cell_data_set} with monocle3's own constructor, so no
#' SeuratWrappers install is needed. A root must be supplied explicitly; the
#' root is never guessed automatically.
#'
#' @param obj A Seurat object with normalized expression data.
#' @param cluster_col Metadata column with cluster assignments
#'   (default \code{"seurat_clusters"}).
#' @param root_cells Cell names (or indices) used as trajectory root.
#' @param root_cluster Cluster id whose cells are used as trajectory root.
#' @param root_pr_nodes Principal-graph node(s) used as trajectory root.
#' @param output_prefix Result namespace and metadata column prefix
#'   (default \code{"monocle3"}).
#' @param num_dim Number of dimensions for \code{preprocess_cds}
#'   (default \code{50}).
#' @param use_partition Passed to \code{learn_graph} (default \code{TRUE}).
#' @param overwrite Overwrite an existing result for \code{output_prefix}
#'   (default \code{FALSE}).
#' @param seed Random seed for reproducibility (default \code{123}).
#'
#' @return The Seurat object with \code{<output_prefix>_pseudotime} in metadata
#'   and full results in \code{obj@misc$spaomni$trajectory$monocle3[[output_prefix]]}.
#'
#' @details Root priority is \code{root_pr_nodes > root_cells > root_cluster}.
#'   Pseudotime is extracted with \code{monocle3::pseudotime()}.
#' @export
#' @examples
#' \dontrun{
#' obj <- st_trajectory_monocle3(obj, root_cluster = "0")
#' }
st_trajectory_monocle3 <- function(obj,
                                    cluster_col = "seurat_clusters",
                                    root_cells = NULL,
                                    root_cluster = NULL,
                                    root_pr_nodes = NULL,
                                    output_prefix = "monocle3",
                                    num_dim = 50,
                                    use_partition = TRUE,
                                    overwrite = FALSE,
                                    seed = 123) {
  .check_package("monocle3")
  .validate_seurat(obj)

  if (!cluster_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", cluster_col, "' not found in metadata"), call. = FALSE)
  }

  # 1. A root must be supplied explicitly; never guess.
  if (is.null(root_cells) && is.null(root_cluster) && is.null(root_pr_nodes)) {
    stop("Must provide one of root_cells, root_cluster, or root_pr_nodes", call. = FALSE)
  }

  if (!is.null(root_cluster)) {
    cluster_vals <- as.character(obj@meta.data[[cluster_col]])
    if (!as.character(root_cluster) %in% cluster_vals) {
      avail <- sort(unique(cluster_vals[!is.na(cluster_vals)]))
      .msg(
        "error",
        paste0(
          "root_cluster '", root_cluster, "' not found in '", cluster_col,
          "'. Available: ", paste(avail, collapse = ", ")
        )
      )
      return(obj)
    }
  }

  existing <- .get_trajectory_result(obj, "monocle3", output_prefix)
  if (!is.null(existing) && !isTRUE(overwrite)) {
    .msg(
      "info",
      paste0(
        "Monocle3 result for output_prefix '", output_prefix,
        "' already exists; set overwrite = TRUE to replace it."
      )
    )
    return(.sync_pseudotime_from_misc(obj, paste0(output_prefix, "_pseudotime")))
  }

  pseudotime_col <- paste0(output_prefix, "_pseudotime")

  tryCatch({
    set.seed(seed)

    # 3. Convert Seurat to cell_data_set. SeuratWrappers would do this, but it
    #    requires R >= 4.4 and is not installable here, so the conversion is done
    #    against monocle3's own constructor instead.
    suppressMessages({
      cds <- .seurat_to_cds(obj)
    })

    # 4. Preprocess / 5. reduce / 6. cluster + learn graph (version-safe).
    if (.monocle3_needs_preprocess(cds)) {
      cds <- monocle3::preprocess_cds(cds, num_dim = num_dim)
    }
    if (!.monocle3_has_reduction(cds, "UMAP")) {
      cds <- monocle3::reduce_dimension(cds, reduction_method = "UMAP")
    }
    cds <- monocle3::cluster_cells(cds)
    cds <- monocle3::learn_graph(cds, use_partition = use_partition)

    # 2. Root priority: root_pr_nodes > root_cells > root_cluster.
    resolved_root_cells <- NULL
    if (!is.null(root_pr_nodes)) {
      cds <- monocle3::order_cells(cds, root_pr_nodes = root_pr_nodes)
    } else if (!is.null(root_cells)) {
      if (is.numeric(root_cells)) {
        root_cells <- colnames(cds)[root_cells]
      }
      resolved_root_cells <- intersect(root_cells, colnames(cds))
      if (length(resolved_root_cells) == 0L) {
        stop(
          "No root_cells found after Seurat/Monocle3 barcode alignment.",
          call. = FALSE
        )
      }
      cds <- monocle3::order_cells(cds, root_cells = resolved_root_cells)
    } else {
      # 7. root_cluster: take cells of that cluster, aligned to cds barcodes.
      resolved_root_cells <- intersect(
        colnames(obj)[as.character(obj@meta.data[[cluster_col]]) ==
                        as.character(root_cluster)],
        colnames(cds)
      )
      if (length(resolved_root_cells) == 0L) {
        stop(
          "No cells found in root_cluster '", root_cluster,
          "' after Seurat/Monocle3 barcode alignment.",
          call. = FALSE
        )
      }
      cds <- monocle3::order_cells(cds, root_cells = resolved_root_cells)
    }

    # 8. Extract pseudotime via monocle3::pseudotime(), not cds$pseudotime.
    pt <- .align_pseudotime_vector(
      colnames(obj),
      monocle3::pseudotime(cds),
      fallback_names = colnames(cds)
    )
    obj@meta.data[[pseudotime_col]] <- pt

    # With use_partition = TRUE, monocle3 learns one graph per partition and
    # cells outside the root's partition are unreachable, so they get no
    # pseudotime. Silence here reads as a bug in the wrapper, so say how many
    # cells that is and what changes it.
    n_na <- sum(!is.finite(pt))
    if (n_na > 0L) {
      .msg("info", sprintf(
        paste0("%d of %d cell(s) (%.1f%%) have no pseudotime: they lie outside ",
               "the root's principal-graph partition. Set use_partition = FALSE ",
               "to learn a single graph over all cells."),
        n_na, length(pt), 100 * n_na / length(pt)))
    }

    result_list <- list(
      cds = cds,
      pseudotime = pt,
      pseudotime_col = pseudotime_col,
      cluster_col = cluster_col,
      root_cells = if (is.null(resolved_root_cells)) root_cells else resolved_root_cells,
      root_cluster = root_cluster,
      root_pr_nodes = root_pr_nodes,
      num_dim = num_dim,
      use_partition = use_partition
    )
    obj <- .store_trajectory_result(obj, "monocle3", output_prefix, result_list)

    .msg("success", "Monocle3 trajectory analysis complete")
    return(obj)

  }, error = function(e) {
    stop(paste("Monocle3 failed:", conditionMessage(e)), call. = FALSE)
  })
}

#' Monocle3 Trajectory Analysis (compatibility wrapper)
#'
#' Backward-compatible wrapper around \code{\link{st_trajectory_monocle3}}.
#' Produces the \code{monocle3_pseudotime} metadata column.
#'
#' @inheritParams st_trajectory_monocle3
#' @param ... Additional arguments passed to \code{\link{st_trajectory_monocle3}}.
#' @return See \code{\link{st_trajectory_monocle3}}.
#' @export
#' @examples
#' \dontrun{
#' obj <- st_pseudotime_monocle(obj, cluster_col = "seurat_clusters",
#'                               root_cluster = "0")
#' }
st_pseudotime_monocle <- function(obj, cluster_col = "seurat_clusters",
                                   root_cells = NULL, root_cluster = NULL,
                                   root_pr_nodes = NULL,
                                   output_prefix = "monocle3", ...) {
  st_trajectory_monocle3(
    obj,
    cluster_col = cluster_col,
    root_cells = root_cells,
    root_cluster = root_cluster,
    root_pr_nodes = root_pr_nodes,
    output_prefix = output_prefix,
    ...
  )
}

# ----------------------------------------------------------------------------
# Unified entry point
# ----------------------------------------------------------------------------

#' Unified Trajectory Inference Entry Point
#'
#' Dispatch to a trajectory backend. Both Slingshot and Monocle3 are external
#' tools wrapped here for stable integration; this function only routes to the
#' corresponding backend and does not implement any new algorithm.
#'
#' @param obj A Seurat object.
#' @param method Backend to use: \code{"slingshot"} or \code{"monocle3"}.
#' @param ... Arguments forwarded to the selected backend
#'   (\code{\link{st_trajectory_slingshot}} or
#'   \code{\link{st_trajectory_monocle3}}).
#' @return The Seurat object returned by the selected backend.
#' @export
#' @examples
#' \dontrun{
#' obj <- st_trajectory(obj, method = "slingshot", start_cluster = "0")
#' obj <- st_trajectory(obj, method = "monocle3", root_cluster = "0")
#' }
st_trajectory <- function(obj, method = c("slingshot", "monocle3"), ...) {
  method <- match.arg(method)
  if (method == "slingshot") {
    return(st_trajectory_slingshot(obj, ...))
  }
  st_trajectory_monocle3(obj, ...)
}

# ----------------------------------------------------------------------------
# Internal helpers
# ----------------------------------------------------------------------------

#' Convert a Seurat object to a monocle3 cell_data_set
#'
#' SeuratWrappers::as.cell_data_set() needs R >= 4.4, which this toolchain does
#' not provide, so the same conversion is done here against monocle3's own
#' constructor. Existing UMAP/tSNE embeddings are carried over so monocle3 does
#' not recompute a reduction the object already has; PCA is deliberately left
#' out so that preprocess_cds() still runs and populates the auxiliary slots
#' learn_graph() depends on.
#' @keywords internal
.seurat_to_cds <- function(obj) {
  # monocle3 fits a size-factor / NB model on the count matrix, so it needs the
  # observed UMIs rather than SCTransform's depth-corrected counts.
  assay <- .raw_counts_assay(obj, context = "monocle3 conversion")
  counts <- tryCatch(
    suppressWarnings(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts")),
    error = function(e) NULL)
  if (is.null(counts) || nrow(counts) == 0L || ncol(counts) == 0L) {
    counts <- tryCatch(
      suppressWarnings(SeuratObject::GetAssayData(obj, assay = assay, layer = "data")),
      error = function(e) NULL)
  }
  if (is.null(counts) || nrow(counts) == 0L || ncol(counts) == 0L) {
    stop("Assay '", assay, "' has neither a 'counts' nor a 'data' layer to ",
         "build a cell_data_set from.", call. = FALSE)
  }

  cell_meta <- obj[[]]
  cell_meta <- cell_meta[colnames(counts), , drop = FALSE]
  # monocle3 requires a gene_short_name column and plots break without it.
  gene_meta <- data.frame(gene_short_name = rownames(counts),
                          row.names = rownames(counts),
                          stringsAsFactors = FALSE)

  cds <- monocle3::new_cell_data_set(counts,
                                     cell_metadata = cell_meta,
                                     gene_metadata = gene_meta)

  reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character())
  for (nm in intersect(c("umap", "tsne"), tolower(reds))) {
    src <- reds[tolower(reds) == nm][1]
    emb <- tryCatch(SeuratObject::Embeddings(obj, reduction = src),
                    error = function(e) NULL)
    if (is.null(emb) || !all(colnames(cds) %in% rownames(emb))) next
    SingleCellExperiment::reducedDims(cds)[[if (nm == "umap") "UMAP" else "tSNE"]] <-
      emb[colnames(cds), , drop = FALSE]
  }
  cds
}

#' Check whether a Monocle3 CDS still needs preprocessing
#' @keywords internal
.monocle3_needs_preprocess <- function(cds) {
  if (!.monocle3_has_reduction(cds, "PCA")) {
    return(TRUE)
  }

  for (slot_name in c("preprocess_params", "preprocess_aux")) {
    if (!slot_name %in% methods::slotNames(cds)) {
      next
    }
    aux <- methods::slot(cds, slot_name)
    if (is.list(aux) && !is.null(aux$norm_method)) {
      return(FALSE)
    }
  }

  FALSE
}

#' Check whether a Monocle3 CDS has a named reduced dimension
#' @keywords internal
.monocle3_has_reduction <- function(cds, reduction) {
  reduc_names <- tryCatch(
    SingleCellExperiment::reducedDimNames(cds),
    error = function(e) character()
  )
  toupper(reduction) %in% toupper(reduc_names)
}

#' Align a named pseudotime vector to Seurat cell barcodes
#' @keywords internal
.align_pseudotime_vector <- function(cells, pseudotime,
                                      fallback_names = NULL) {
  pt <- as.numeric(pseudotime)
  if (is.null(names(pt)) && !is.null(names(pseudotime))) {
    names(pt) <- names(pseudotime)
  }
  if (is.null(names(pt)) && !is.null(fallback_names)) {
    if (length(fallback_names) == length(pt)) {
      names(pt) <- fallback_names
    }
  }
  if (is.null(names(pt)) && length(pt) == length(cells)) {
    names(pt) <- cells
  }

  pt[!is.finite(pt)] <- NA_real_
  out <- rep(NA_real_, length(cells))
  names(out) <- cells
  if (!is.null(names(pt))) {
    matched <- intersect(cells, names(pt))
    out[matched] <- pt[matched]
  }
  out
}

#' Copy pseudotime from misc$spaomni$trajectory into metadata when missing
#'
#' Searches the nested (and legacy flat) trajectory structures for a stored
#' result whose \code{pseudotime_col} matches the requested column.
#' @keywords internal
.sync_pseudotime_from_misc <- function(obj, pseudotime_col) {
  if (pseudotime_col %in% colnames(obj@meta.data)) {
    return(obj)
  }
  traj <- obj@misc$spaomni$trajectory
  if (is.null(traj)) {
    return(obj)
  }

  for (method in names(traj)) {
    method_results <- traj[[method]]
    if (!is.list(method_results)) {
      next
    }
    # Support both new nested-by-prefix and legacy flat structures.
    candidates <- if (!is.null(method_results$pseudotime_col)) {
      list(method_results)
    } else {
      method_results
    }
    for (res in candidates) {
      if (!is.list(res) || is.null(res$pseudotime_col)) {
        next
      }
      if (!identical(res$pseudotime_col, pseudotime_col)) {
        next
      }
      if (!is.null(res$pseudotime)) {
        obj@meta.data[[pseudotime_col]] <- .align_pseudotime_vector(
          colnames(obj), res$pseudotime,
          fallback_names = names(res$pseudotime)
        )
        return(obj)
      }
      if (identical(method, "monocle3") && !is.null(res$cds)) {
        obj@meta.data[[pseudotime_col]] <- .align_pseudotime_vector(
          colnames(obj),
          monocle3::pseudotime(res$cds),
          fallback_names = colnames(res$cds)
        )
        return(obj)
      }
    }
  }
  obj
}

#' @keywords internal
.available_pseudotime_cols <- function(obj) {
  grep("pseudotime", colnames(obj@meta.data), value = TRUE, ignore.case = TRUE)
}

#' Pick each cell's primary Slingshot lineage and its pseudotime
#'
#' Uses curve weights (when available) to choose the dominant lineage; falls
#' back to the first finite lineage value otherwise.
#'
#' @param pseudotimes Matrix from \code{slingPseudotime()}
#' @param weights Matrix from \code{slingCurveWeights()}, or \code{NULL}
#' @return List with \code{pseudotime} (named numeric) and \code{lineage}
#'   (named integer of the primary lineage index)
#' @keywords internal
.slingshot_primary_lineage <- function(pseudotimes, weights = NULL) {
  if (is.null(pseudotimes) || nrow(pseudotimes) == 0L) {
    return(list(pseudotime = numeric(0), lineage = integer(0)))
  }

  n_lineages <- ncol(pseudotimes)
  cell_ids <- rownames(pseudotimes)

  if (n_lineages == 1L) {
    pt <- pseudotimes[, 1L]
    pt[!is.finite(pt)] <- NA_real_
    lineage <- ifelse(is.na(pt), NA_integer_, 1L)
    return(list(
      pseudotime = stats::setNames(as.numeric(pt), cell_ids),
      lineage = stats::setNames(as.integer(lineage), cell_ids)
    ))
  }

  if (is.null(weights) || ncol(weights) != n_lineages ||
      nrow(weights) != nrow(pseudotimes)) {
    weights <- matrix(
      1 / n_lineages,
      nrow = nrow(pseudotimes), ncol = n_lineages,
      dimnames = dimnames(pseudotimes)
    )
  }

  primary <- max.col(weights, ties.method = "first")
  pt <- numeric(nrow(pseudotimes))
  lin <- integer(nrow(pseudotimes))
  for (i in seq_len(nrow(pseudotimes))) {
    val <- pseudotimes[i, primary[i]]
    if (is.finite(val)) {
      pt[i] <- as.numeric(val)
      lin[i] <- primary[i]
    } else {
      finite_idx <- which(is.finite(pseudotimes[i, ]))
      if (length(finite_idx) == 0L) {
        pt[i] <- NA_real_
        lin[i] <- NA_integer_
      } else {
        pt[i] <- as.numeric(pseudotimes[i, finite_idx[1L]])
        lin[i] <- finite_idx[1L]
      }
    }
  }
  list(
    pseudotime = stats::setNames(pt, cell_ids),
    lineage = stats::setNames(as.integer(lin), cell_ids)
  )
}

#' Assign pseudotime bins with approximately equal cell counts
#'
#' Uses quantile breaks; when many pseudotime values tie (collapsing the
#' quantile breaks below the requested resolution) it falls back to rank-based
#' binning so that each bin still holds roughly equal numbers of cells.
#' @keywords internal
.pseudotime_equal_count_bins <- function(pseudotime, n_bins) {
  pt <- as.numeric(pseudotime)
  names(pt) <- names(pseudotime)
  valid <- is.finite(pt)
  nv <- sum(valid)

  out <- rep(NA_integer_, length(pt))
  if (nv == 0L) {
    return(out)
  }

  n_bins <- min(as.integer(n_bins), nv)
  if (n_bins < 1L) {
    return(out)
  }

  probs <- seq(0, 1, length.out = n_bins + 1L)
  breaks <- unique(stats::quantile(pt[valid], probs = probs, na.rm = TRUE))

  if (length(breaks) >= n_bins + 1L) {
    out[valid] <- cut(
      pt[valid],
      breaks = breaks,
      include.lowest = TRUE,
      labels = FALSE
    )
  } else {
    # Duplicate pseudotime values collapse quantile breaks; fall back to
    # rank-based binning so each bin still holds ~equal cell counts.
    r <- rank(pt[valid], ties.method = "first")
    out[valid] <- as.integer(pmin(ceiling(r / (nv / n_bins)), n_bins))
  }
  as.integer(out)
}

# ----------------------------------------------------------------------------
# Trajectory-associated genes
# ----------------------------------------------------------------------------

#' Find Genes Associated with Pseudotime
#'
#' Identify genes whose expression varies along a pseudotime trajectory using
#' either correlation or a generalized additive model (GAM). Only a bounded set
#' of candidate genes is densified, so the full expression matrix is never
#' converted to a dense matrix.
#'
#' @param obj A Seurat object with pseudotime in metadata.
#' @param pseudotime_col Metadata column with pseudotime values.
#' @param n_genes Number of top genes to return.
#' @param method \code{"correlation"} or \code{"gam"}.
#' @param assay Assay to use (default \code{NULL}, i.e. the default assay).
#' @param genes Candidate genes. If \code{NULL}, uses
#'   \code{Seurat::VariableFeatures(obj)} when available, otherwise the
#'   top \code{max_genes} mean-expressed genes.
#' @param max_genes Maximum number of candidate genes to test (default
#'   \code{3000}).
#' @param layer Expression layer to use (default \code{"data"}).
#'
#' @return Data frame with columns \code{gene}, \code{correlation},
#'   \code{abs_correlation}, \code{pvalue}, \code{padj}, \code{method}
#'   (correlation mode); GAM mode returns \code{gene}, \code{pvalue},
#'   \code{padj}, \code{method} (plus \code{smoothness}). Sorted by
#'   \code{padj} then \code{pvalue}.
#' @export
#' @examples
#' \dontrun{
#' traj_genes <- st_trajectory_genes(obj, pseudotime_col = "slingshot_pseudotime")
#' }
st_trajectory_genes <- function(obj, pseudotime_col = "slingshot_pseudotime",
                                n_genes = 100, method = "correlation",
                                assay = NULL, genes = NULL,
                                max_genes = 3000, layer = "data") {
  .validate_seurat(obj)
  obj <- .sync_pseudotime_from_misc(obj, pseudotime_col)

  if (!pseudotime_col %in% colnames(obj@meta.data)) {
    avail <- .available_pseudotime_cols(obj)
    stop(
      "Column '", pseudotime_col, "' not found in metadata. ",
      if (length(avail) > 0L) {
        paste0("Available pseudotime columns: ", paste(avail, collapse = ", "), ". ")
      } else {
        "No pseudotime columns found. "
      },
      "Run st_trajectory() (slingshot/monocle3) first.",
      call. = FALSE
    )
  }

  pseudotime <- obj@meta.data[[pseudotime_col]]
  valid_cells <- !is.na(pseudotime)

  if (sum(valid_cells) < 10L) {
    stop(
      "Not enough cells with valid pseudotime in '", pseudotime_col,
      "' (found ", sum(valid_cells), "). Re-run trajectory inference.",
      call. = FALSE
    )
  }

  pseudotime <- pseudotime[valid_cells]
  expr_data <- .get_st_assay_data(obj, assay = assay, layer = layer)
  all_genes <- rownames(expr_data)

  # Select candidate genes WITHOUT densifying the full matrix.
  if (is.null(genes)) {
    vf <- tryCatch(Seurat::VariableFeatures(obj), error = function(e) character())
    vf <- intersect(vf, all_genes)
    if (length(vf) > 0L) {
      candidate <- vf
    } else {
      gene_means <- Matrix::rowMeans(expr_data)
      candidate <- names(sort(gene_means, decreasing = TRUE))
    }
  } else {
    candidate <- intersect(genes, all_genes)
  }

  if (length(candidate) == 0L) {
    stop("None of the candidate genes were found in expression data.",
         call. = FALSE)
  }
  if (length(candidate) > max_genes) {
    candidate <- candidate[seq_len(max_genes)]
  }

  # Only the candidate genes / valid cells are densified.
  expr_matrix <- as.matrix(expr_data[candidate, valid_cells, drop = FALSE])

  tryCatch({
    if (method == "gam") {
      .check_package("mgcv")

      # Skip constant genes (GAM cannot fit them meaningfully).
      gene_sd <- apply(expr_matrix, 1, stats::sd)
      keep <- is.finite(gene_sd) & gene_sd > 0
      expr_matrix <- expr_matrix[keep, , drop = FALSE]
      if (nrow(expr_matrix) == 0L) {
        stop("All candidate genes are constant across valid cells.", call. = FALSE)
      }

      stat_mat <- apply(expr_matrix, 1, function(gene_expr) {
        tryCatch({
          fit <- mgcv::gam(gene_expr ~ s(pseudotime, bs = "cs"))
          c(pvalue = summary(fit)$s.table[1, 4], smoothness = fit$gcv.ubre)
        }, error = function(e) {
          c(pvalue = 1, smoothness = NA_real_)
        })
      })

      results <- as.data.frame(t(stat_mat))
      results$gene <- rownames(results)
      results$padj <- stats::p.adjust(results$pvalue, method = "BH")
      results$method <- "gam"
      results <- results[!is.na(results$pvalue), ]
      results <- results[order(results$padj, results$pvalue), ]
      results <- results[, c("gene", "pvalue", "padj", "method", "smoothness")]

    } else if (method == "correlation") {
      # Skip constant genes (cor.test errors / undefined on zero variance).
      gene_sd <- apply(expr_matrix, 1, stats::sd)
      keep <- is.finite(gene_sd) & gene_sd > 0
      expr_matrix <- expr_matrix[keep, , drop = FALSE]
      if (nrow(expr_matrix) == 0L) {
        stop("All candidate genes are constant across valid cells.", call. = FALSE)
      }

      cors <- apply(expr_matrix, 1, function(x) {
        stats::cor.test(x, pseudotime, method = "pearson")
      })

      pvalues <- vapply(cors, function(x) x$p.value, numeric(1))
      correlations <- vapply(cors, function(x) as.numeric(x$estimate), numeric(1))

      results <- data.frame(
        gene = names(pvalues),
        correlation = correlations,
        abs_correlation = abs(correlations),
        pvalue = pvalues,
        padj = stats::p.adjust(pvalues, method = "BH"),
        method = "correlation",
        row.names = NULL,
        stringsAsFactors = FALSE
      )
      results <- results[order(results$padj, results$pvalue), ]
    } else {
      stop("method must be 'correlation' or 'gam'", call. = FALSE)
    }

    results <- utils::head(results, n_genes)
    .msg("success", paste("Found", nrow(results), "trajectory-associated genes"))
    return(results)

  }, error = function(e) {
    stop("Gene analysis failed: ", conditionMessage(e), call. = FALSE)
  })
}

# ============================================================================
# TRAJECTORY PLOTS
# ============================================================================

#' Publication theme for trajectory plots
#'
#' @param base_size Base font size
#' @return A ggplot2 theme object
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point() +
#'   theme_spaomni_traj()
#' @export
theme_spaomni_traj <- function(base_size = 12) {
  # Since 1.0.0 the trajectory theme is the house theme (thin frame, flush-left
  # titles, one font hierarchy), so trajectory panels match every other figure.
  theme_spaomni(base_size = base_size, border = TRUE)
}

#' Sequential ramp for pseudotime / latent time
#'
#' viridis "D" without its brightest yellow end: perceptually uniform and
#' colour-blind safe, but no longer the saturated plasma ramp.
#' @noRd
.pseudotime_ramp <- function(n = 256L) {
  if (requireNamespace("viridisLite", quietly = TRUE)) {
    viridisLite::viridis(n, begin = 0.05, end = 0.9)
  } else {
    grDevices::colorRampPalette(c("#440154", "#3B528B", "#21908C", "#5DC863",
                                  "#C2DF23"))(n)
  }
}

#' Save a publication-quality ggplot
#' @keywords internal
.save_traj_plot <- function(p, save_path = NULL, width = 5.5, height = 4.8, dpi = NULL) {
  # Routed through the shared exporter: device from the extension, extra
  # formats, recorded canvas; dpi defaults to the session option (300).
  .save_plot_if_requested(p, save_path, width = width, height = height, dpi = dpi)
}

#' Slingshot UMAP with pseudotime and trajectory curves
#'
#' Cells are coloured by pseudotime; Slingshot principal curves are overlaid
#' after re-ordering each curve by its \code{$ord} index, which prevents the
#' "tangled black ball" artefact caused by plotting unordered curve points.
#'
#' @param obj A Seurat object with Slingshot results.
#' @param output_prefix Result namespace used to locate stored curves
#'   (default \code{"slingshot"}).
#' @param pseudotime_col Pseudotime metadata column. If \code{NULL}, derived as
#'   \code{paste0(output_prefix, "_pseudotime")}.
#' @param reduction Dimension reduction for plotting. If \code{NULL}, uses the
#'   \code{reduction} stored in the Slingshot result (default inference:
#'   \code{"pca"}); falls back to \code{"umap"}.
#' @param pt.size Point size.
#' @param curve_width Width of trajectory curves.
#' @param curve_colors Colours per lineage (default: SpaOmni palette).
#' @param arrow_length Arrow-head length in cm.
#' @param save_path Optional file path to save the plot.
#' @return ggplot2 object.
#' @examples
#' \dontrun{
#' obj <- st_trajectory_slingshot(obj, cluster_col = "seurat_clusters",
#'                                start_cluster = "0")
#' plot_st_slingshot_umap(obj, output_prefix = "slingshot")
#' }
#' @export
plot_st_slingshot_umap <- function(obj,
                                    output_prefix = "slingshot",
                                    pseudotime_col = NULL,
                                    reduction = NULL,
                                    pt.size = NULL,
                                    curve_width = 1.0,
                                    curve_colors = NULL,
                                    arrow_length = 0.25,
                                    save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.2)

  if (is.null(pseudotime_col)) {
    pseudotime_col <- paste0(output_prefix, "_pseudotime")
  }

  traj <- .get_trajectory_result(obj, "slingshot", output_prefix)
  if (is.null(reduction)) {
    reduction <- if (!is.null(traj$reduction)) traj$reduction else "umap"
  }

  if (!pseudotime_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", pseudotime_col, "' not found in metadata"), call. = FALSE)
  }

  if (!reduction %in% names(obj@reductions)) {
    stop(paste0("Reduction '", reduction, "' not found"), call. = FALSE)
  }

  embed <- Seurat::Embeddings(obj, reduction = reduction)
  red_lab <- switch(tolower(reduction), tsne = "t-SNE", pca = "PC",
                    toupper(reduction))
  plot_df <- data.frame(
    x = embed[, 1],
    y = embed[, 2],
    pseudotime = obj@meta.data[[pseudotime_col]]
  )

  # coord_equal() is right for a UMAP but wrecks a PCA, where PC1 usually spans
  # several times PC2 and the panel collapses into a strip in a mostly blank
  # canvas. Keep it only while the embedding is roughly isotropic.
  span_x <- diff(range(plot_df$x, na.rm = TRUE))
  span_y <- diff(range(plot_df$y, na.rm = TRUE))
  asp <- if (isTRUE(span_x > 0)) span_y / span_x else 1
  keep_equal <- is.finite(asp) && asp >= 0.4 && asp <= 2.5
  # Panel ~5 in on its long side, plus the colour bar.
  traj_w <- if (keep_equal && asp > 1) 5 / asp + 1.6 else 6.6
  traj_h <- if (keep_equal) min(5, 5 * asp) + 1.1 else 5.4

  p <- ggplot2::ggplot(plot_df,
                       ggplot2::aes(x = .data$x, y = .data$y,
                                    colour = .data$pseudotime)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.85),
      nrow(plot_df)) +
    ggplot2::scale_color_gradientn(colours = .pseudotime_ramp(), na.value = "grey88",
                                   name = "Pseudotime") +
    ggplot2::guides(colour = .colourbar()) +
    theme_spaomni_traj() +
    ggplot2::labs(
      title = "Slingshot trajectory",
      # colnames(embed) are Seurat's reduction keys ("PC_1"), not axis titles.
      x = paste(red_lab, "1"),
      y = paste(red_lab, "2")
    )

  # Locate curves: new nested slot -> legacy flat slot -> legacy misc slot.
  curves <- if (!is.null(traj) && !is.null(traj$curves)) {
    traj$curves
  } else if (!is.null(obj@misc$spaomni$trajectory$slingshot$curves)) {
    obj@misc$spaomni$trajectory$slingshot$curves
  } else if ("slingshot_curves" %in% names(obj@misc)) {
    obj@misc$slingshot_curves
  } else {
    NULL
  }

  if (is.null(curves)) {
    warning("No Slingshot curves found; plotting pseudotime points only.",
            call. = FALSE)
    p <- p + ggplot2::labs(subtitle = sprintf(
      "%s cells; no lineage curves stored", format(nrow(plot_df), big.mark = ",")))
    if (keep_equal) p <- p + ggplot2::coord_equal()
    return(.save_traj_plot(p, save_path, width = traj_w, height = traj_h))
  }

  infer_reduc <- if (!is.null(traj$reduction)) traj$reduction else reduction
  if (!identical(reduction, infer_reduc)) {
    warning(
      "Plot reduction '", reduction,
      "' differs from Slingshot inference reduction '", infer_reduc,
      "'; trajectory curves may not align with points.",
      call. = FALSE
    )
  }

  n_lineages <- length(curves)
  if (is.null(curve_colors)) {
    curve_colors <- spaomni_colors(n_lineages)
  } else {
    curve_colors <- rep(curve_colors, length.out = n_lineages)
  }

  # Every lineage is drawn in a different colour but the point scale already
  # owns the colour aesthetic, so the lineages are identified by a label at the
  # arrow tip rather than by a second, unbuildable legend.
  tip_df <- data.frame(x = numeric(0), y = numeric(0), lineage = character(0))
  lineage_names <- names(curves)
  if (is.null(lineage_names) || any(!nzchar(lineage_names))) {
    lineage_names <- paste0("L", seq_len(n_lineages))
  }

  for (i in seq_len(n_lineages)) {
    ord <- curves[[i]]$ord
    s <- curves[[i]]$s
    # Re-order curve points along the trajectory before drawing.
    curve_data <- if (!is.null(ord)) {
      s[ord, , drop = FALSE]
    } else {
      s
    }
    curve_df <- data.frame(x = curve_data[, 1], y = curve_data[, 2])
    n_pts <- nrow(curve_df)
    line_col <- curve_colors[i]

    p <- p +
      ggplot2::geom_path(
        data = curve_df,
        ggplot2::aes(x = x, y = y),
        inherit.aes = FALSE,
        color = line_col,
        linewidth = curve_width,
        lineend = "round"
      )

    if (n_pts >= 2L) {
      p <- p +
        ggplot2::geom_segment(
          data = data.frame(
            x = curve_df$x[n_pts - 1L],
            y = curve_df$y[n_pts - 1L],
            xend = curve_df$x[n_pts],
            yend = curve_df$y[n_pts]
          ),
          ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
          inherit.aes = FALSE,
          color = line_col,
          linewidth = curve_width,
          lineend = "round",
          arrow = ggplot2::arrow(
            length = ggplot2::unit(arrow_length, "cm"),
            type = "closed"
          )
        )
      tip_df <- rbind(tip_df, data.frame(
        x = curve_df$x[n_pts], y = curve_df$y[n_pts],
        lineage = lineage_names[i], stringsAsFactors = FALSE))
    }
  }

  if (nrow(tip_df) > 0 && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data = tip_df,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$lineage),
      inherit.aes = FALSE, size = 3.2, fontface = "bold", colour = "grey15",
      bg.color = "white", bg.r = 0.12, min.segment.length = 0,
      segment.colour = "grey50", segment.size = 0.3, max.overlaps = Inf,
      seed = 42)
  }

  p <- p + ggplot2::labs(subtitle = sprintf(
    "%s, %d %s; arrowheads mark lineage ends",
    .count_label(nrow(plot_df), .obs_unit(obj)), n_lineages,
    .plural("lineage", n_lineages)))
  if (keep_equal) p <- p + ggplot2::coord_equal()

  return(.save_traj_plot(p, save_path, width = traj_w, height = traj_h))
}

#' Spatial pseudotime map (publication style)
#'
#' @param obj A Seurat object with spatial coordinates and pseudotime.
#' @param pseudotime_col Pseudotime metadata column.
#' @param pt.size Point size.
#' @param image_name Name of the spatial image to use.
#' @param save_path Optional file path to save the plot.
#' @return ggplot2 object.
#' @examples
#' \dontrun{
#' obj <- st_pseudotime_slingshot(obj, cluster_col = "seurat_clusters")
#' plot_st_spatial_pseudotime(obj, pseudotime_col = "slingshot_pseudotime")
#' }
#' @export
plot_st_spatial_pseudotime <- function(obj,
                                        pseudotime_col = "slingshot_pseudotime",
                                        pt.size = NULL,
                                        image_name = NULL,
                                        save_path = NULL) {
  .validate_seurat(obj)

  if (!pseudotime_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", pseudotime_col, "' not found in metadata"), call. = FALSE)
  }

  coords <- .get_spatial_coords(obj, image = image_name)
  if (is.null(coords) || nrow(coords) == 0) {
    stop("No spatial coordinates found", call. = FALSE)
  }

  xy_cols <- .coord_xy_cols(coords)
  if (is.null(xy_cols)) {
    stop("Could not detect spatial coordinate columns", call. = FALSE)
  }

  cells <- colnames(obj)
  coord_cells <- if (!is.null(rownames(coords))) rownames(coords) else cells
  plot_df <- data.frame(
    x = coords[[xy_cols[1]]],
    y = coords[[xy_cols[2]]],
    pseudotime = obj@meta.data[[pseudotime_col]][match(coord_cells, cells)]
  )

  # Draw the early cells first so the late ones are not hidden underneath, and
  # use the shared spatial theme rather than the trajectory theme, whose panel
  # border boxes the tissue in for no reason.
  n_na <- sum(is.na(plot_df$pseudotime))
  plot_df <- plot_df[order(plot_df$pseudotime, na.last = FALSE), , drop = FALSE]
  cv <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = 1.2)
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_df$x, plot_df$y, width_in = cv[["width"]] - 1.55)
  } else {
    .resolve_pt_size(pt.size, nrow(plot_df), base = 2.5)
  }

  p <- ggplot2::ggplot(plot_df,
                       ggplot2::aes(x = .data$x, y = .data$y,
                                    colour = .data$pseudotime)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.9),
      nrow(plot_df)) +
    ggplot2::scale_color_gradientn(colours = .pseudotime_ramp(), na.value = "grey88",
                                   name = "Pseudotime") +
    ggplot2::guides(colour = .colourbar()) +
    ggplot2::coord_fixed(expand = FALSE) +
    theme_spaomni_spatial() +
    ggplot2::labs(
      title = "Spatial distribution of pseudotime",
      subtitle = sprintf("%s%s",
                         .count_label(nrow(plot_df) - n_na, .obs_unit(obj)),
                         if (n_na > 0)
                           sprintf("; %s without a pseudotime (grey)",
                                   format(n_na, big.mark = ","))
                         else ""),
      x = NULL, y = NULL
    )

  return(.save_traj_plot(p, save_path, width = cv[["width"]],
                         height = cv[["height"]]))
}

#' Pseudotime gene heatmap (publication style)
#'
#' Only the user-supplied genes are extracted and densified; the full
#' expression matrix is never converted to a dense matrix.
#'
#' @param obj A Seurat object with pseudotime and expression data.
#' @param genes Genes to plot.
#' @param pseudotime_col Pseudotime metadata column.
#' @param assay Assay to use (default \code{NULL}, default assay).
#' @param layer Expression layer (default \code{"data"}).
#' @param n_bins Number of equal-count pseudotime bins (default \code{30}).
#' @param scale_row Whether to scale rows.
#' @param save_path Optional file path to save the plot.
#' @return pheatmap object.
#' @examples
#' \dontrun{
#' traj_genes <- st_trajectory_genes(obj,
#'                                   pseudotime_col = "slingshot_pseudotime")
#' plot_st_pseudotime_heatmap(obj, genes = head(traj_genes$gene, 40),
#'                            pseudotime_col = "slingshot_pseudotime")
#' }
#' @export
plot_st_pseudotime_heatmap <- function(obj,
                                        genes,
                                        pseudotime_col = "slingshot_pseudotime",
                                        assay = NULL,
                                        layer = "data",
                                        n_bins = 30,
                                        scale_row = TRUE,
                                        save_path = NULL) {
  .check_package("pheatmap")
  .validate_seurat(obj)

  if (!pseudotime_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", pseudotime_col, "' not found in metadata"), call. = FALSE)
  }

  expr <- .get_st_assay_data(obj, assay = assay, layer = layer)
  genes <- genes[genes %in% rownames(expr)]
  if (length(genes) == 0) {
    stop("None of the selected genes were found in expression data", call. = FALSE)
  }

  pt <- obj@meta.data[[pseudotime_col]]
  valid <- !is.na(pt)

  # Subset to selected genes / valid cells BEFORE densifying.
  expr_mat <- as.matrix(expr[genes, valid, drop = FALSE])
  pt_valid <- pt[valid]
  cell_names <- names(pt_valid)
  if (is.null(cell_names)) {
    cell_names <- colnames(expr_mat)
  }

  bins <- .pseudotime_equal_count_bins(
    stats::setNames(pt_valid, cell_names),
    n_bins = n_bins
  )
  n_bins_use <- suppressWarnings(max(bins, na.rm = TRUE))
  if (!is.finite(n_bins_use) || n_bins_use < 1L) {
    stop("Could not assign equal-count pseudotime bins", call. = FALSE)
  }

  bin_mat <- vapply(seq_len(n_bins_use), function(b) {
    idx <- which(bins == b)
    if (length(idx) == 0L) {
      rep(NA_real_, nrow(expr_mat))
    } else {
      rowMeans(expr_mat[, idx, drop = FALSE], na.rm = TRUE)
    }
  }, numeric(nrow(expr_mat)))

  if (is.null(dim(bin_mat))) {
    bin_mat <- matrix(bin_mat, nrow = nrow(expr_mat))
  }
  rownames(bin_mat) <- genes
  colnames(bin_mat) <- paste0("Bin", seq_len(n_bins_use))

  if (scale_row) {
    bin_mat <- t(scale(t(bin_mat)))
    bin_mat[is.na(bin_mat)] <- 0
  }

  bin_centers <- vapply(seq_len(n_bins_use), function(b) {
    stats::median(pt_valid[bins == b], na.rm = TRUE)
  }, numeric(1))
  ann_col <- data.frame(Pseudotime = bin_centers)
  rownames(ann_col) <- colnames(bin_mat)

  # pheatmap's default annotation palette is a blocky green ramp that reads as a
  # discrete scale; pseudotime is continuous, so it gets an explicit ramp.
  # Same ramp as the pseudotime maps, so "early" and "late" look alike in
  # every trajectory figure.
  ann_colors <- list(Pseudotime = .pseudotime_ramp(100))

  # Row z-scores on a symmetric, capped RdBu scale: white is 0. An uncapped
  # scale put white wherever the range happened to centre (here z = 2) and
  # painted every average bin blue.
  n_col <- 100L
  cell_w <- max(6, min(12, 300 / n_bins_use))
  cell_h <- 10
  ph_args <- list(
    mat = bin_mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_colnames = FALSE,
    border_color = NA,
    cellwidth = cell_w,
    cellheight = cell_h,
    treeheight_row = 25,
    fontsize_row = 8,
    fontsize = 9,
    color = if (scale_row) .div_ramp(n_col) else .insitu_ramp(n_col),
    # pheatmap centres the title over the matrix and never widens the canvas
    # for it, so a single long line is clipped on the left: two short lines.
    main = sprintf("Gene programs along pseudotime\n%d genes, %d bins%s",
                   nrow(bin_mat), n_bins_use,
                   if (scale_row) "; row z-score capped at \u00b12" else ""),
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    # The colour bar is already labelled "Pseudotime" in the legend.
    annotation_names_col = FALSE,
    silent = TRUE
  )
  if (scale_row) {
    ph_args$breaks <- seq(-2, 2, length.out = n_col + 1L)
    ph_args$legend_breaks <- -2:2
  }

  p <- do.call(pheatmap::pheatmap, ph_args)
  title_in <- .text_width_in(strsplit(ph_args$main, "\n")[[1]], 10.5)
  width <- max(n_bins_use * cell_w / 72, title_in + 0.2) +
    .text_width_in(genes, 8) + 2.6
  height <- nrow(bin_mat) * cell_h / 72 + 1.9
  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p
}

#' Stacked composition of cell states along pseudotime
#'
#' Shows how group proportions change across equal-count pseudotime bins. The
#' y-axis is a fraction (not a raw count); when there are many groups, only the
#' top \code{top_n_groups} are shown and the rest are merged into "Other".
#'
#' @param obj A Seurat object with pseudotime and cell annotations.
#' @param pseudotime_col Pseudotime metadata column.
#' @param group_by Metadata column for cell grouping.
#' @param n_bins Number of equal-count pseudotime bins (default \code{6}).
#' @param top_n_groups If not \code{NULL}, keep only the top N groups and merge
#'   the rest into "Other".
#' @param save_path Optional file path to save the plot.
#' @return ggplot2 object.
#' @export
#' @examples
#' \dontrun{
#' plot_st_trajectory_composition(obj, group_by = "celltype", n_bins = 6)
#' }
plot_st_trajectory_composition <- function(obj,
                                           pseudotime_col = "slingshot_pseudotime",
                                           group_by = "celltype",
                                           n_bins = 6,
                                           top_n_groups = NULL,
                                           save_path = NULL) {
  .validate_seurat(obj)

  if (!pseudotime_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", pseudotime_col, "' not found in metadata"), call. = FALSE)
  }

  if (!group_by %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", group_by, "' not found in metadata"), call. = FALSE)
  }

  pt <- obj@meta.data[[pseudotime_col]]
  group <- obj@meta.data[[group_by]]
  valid <- !is.na(pt) & !is.na(group)

  if (sum(valid) == 0L) {
    stop("No valid cells with both pseudotime and group labels", call. = FALSE)
  }

  pt_valid <- pt[valid]
  group_valid <- as.character(group[valid])
  cell_names <- names(pt_valid)
  if (is.null(cell_names)) {
    cell_names <- rownames(obj@meta.data)[valid]
  }

  # Optionally collapse rare groups into "Other".
  group_levels <- NULL
  if (!is.null(top_n_groups)) {
    freq <- sort(table(group_valid), decreasing = TRUE)
    if (length(freq) > top_n_groups) {
      keep <- names(freq)[seq_len(top_n_groups)]
      group_valid[!group_valid %in% keep] <- "Other"
      group_levels <- c(keep, "Other")
    }
  }

  bins <- .pseudotime_equal_count_bins(
    stats::setNames(as.numeric(pt_valid), cell_names),
    n_bins = n_bins
  )
  n_bins_use <- suppressWarnings(max(bins, na.rm = TRUE))
  if (!is.finite(n_bins_use) || n_bins_use < 1L) {
    stop("Could not assign equal-count pseudotime bins", call. = FALSE)
  }

  bin_labels <- paste0("Bin ", seq_len(n_bins_use))
  bins_factor <- factor(bin_labels[bins], levels = bin_labels)
  group_factor <- if (is.null(group_levels)) {
    factor(group_valid)
  } else {
    factor(group_valid, levels = group_levels)
  }

  tab <- prop.table(table(bins_factor, group_factor), margin = 1)
  plot_df <- as.data.frame(tab)
  colnames(plot_df) <- c("pseudotime_bin", "group", "fraction")

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = pseudotime_bin, y = fraction, fill = group)) +
    ggplot2::geom_col(width = 0.85, color = "white", linewidth = 0.2) +
    ggplot2::scale_y_continuous(labels = scales::percent_format()) +
    scale_fill_spaomni() +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::guides(fill = .discrete_legend(nlevels(plot_df$group))) +
    theme_spaomni(border = FALSE) +
    ggplot2::labs(
      title = "Cell-state composition across pseudotime",
      subtitle = sprintf("%s in %d equal-count bins",
                         .count_label(length(pt_valid), .obs_unit(obj)), n_bins_use),
      x = "Pseudotime bin",
      # "cells/spots" is a hedge in the source, not a label: the object knows
      # which one it holds.
      y = sprintf("Fraction of %s", .plural(.obs_unit(obj), 2)),
      fill = .pretty_label(group_by)
    )

  leg_in <- .legend_width_in(levels(plot_df$group),
                             ncol = .legend_ncol(nlevels(plot_df$group)),
                             title = .pretty_label(group_by))
  return(.save_traj_plot(p, save_path, width = 0.55 * n_bins_use + 2.4 + leg_in,
                         height = 5.2))
}

#' Alluvial plot of cell-state composition along pseudotime (legacy / optional)
#'
#' Sankey-style view of how group proportions shift across equal-count
#' pseudotime bins. This is a \emph{legacy / optional} visualization: it does
#' not represent real cell-to-cell transitions, only composition shifts, so
#' \code{\link{plot_st_trajectory_composition}} is preferred as the main figure.
#'
#' @param obj A Seurat object with pseudotime and cell annotations.
#' @param pseudotime_col Pseudotime metadata column.
#' @param group_by Metadata column for cell grouping.
#' @param n_bins Number of equal-count pseudotime bins.
#' @param save_path Optional file path to save the plot.
#' @return ggplot2 object (alluvial diagram).
#' @export
#' @examples
#' \dontrun{
#' plot_st_trajectory_alluvial(obj, group_by = "celltype", n_bins = 5)
#' }
plot_st_trajectory_alluvial <- function(obj, pseudotime_col = "slingshot_pseudotime",
                                        group_by = "celltype", n_bins = 5,
                                        save_path = NULL) {
  .check_package("ggalluvial")
  .validate_seurat(obj)

  if (!pseudotime_col %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", pseudotime_col, "' not found in metadata"), call. = FALSE)
  }

  if (!group_by %in% colnames(obj@meta.data)) {
    stop(paste0("Column '", group_by, "' not found in metadata"), call. = FALSE)
  }

  pseudotime <- obj@meta.data[[pseudotime_col]]
  group <- obj@meta.data[[group_by]]
  valid_cells <- !is.na(pseudotime) & !is.na(group)
  if (sum(valid_cells) == 0L) {
    stop("No valid cells with both pseudotime and group labels", call. = FALSE)
  }

  pt_valid <- pseudotime[valid_cells]
  group_valid <- group[valid_cells]
  cell_names <- names(pt_valid)
  if (is.null(cell_names)) {
    cell_names <- rownames(obj@meta.data)[valid_cells]
  }

  # Equal-count bins (consistent with the other composition plots).
  bins <- .pseudotime_equal_count_bins(
    stats::setNames(as.numeric(pt_valid), cell_names),
    n_bins = n_bins
  )
  n_bins_use <- suppressWarnings(max(bins, na.rm = TRUE))
  if (!is.finite(n_bins_use) || n_bins_use < 1L) {
    stop("Could not assign equal-count pseudotime bins", call. = FALSE)
  }
  bin_labels <- paste0("Bin ", seq_len(n_bins_use))

  alluvial_df <- data.frame(
    pseudotime_bin = factor(bin_labels[bins], levels = bin_labels),
    group = group_valid
  )

  alluvial_counts <- alluvial_df %>%
    dplyr::group_by(pseudotime_bin, group) %>%
    dplyr::summarize(count = dplyr::n(), .groups = "drop")

  p <- ggplot2::ggplot(alluvial_counts, ggplot2::aes(
    x = pseudotime_bin, stratum = group, alluvium = group, y = count, fill = group
  )) +
    ggalluvial::geom_alluvium(alpha = 0.65) +
    # The default stratum is a wide, thick-bordered box that buries the flows.
    ggalluvial::geom_stratum(width = 0.3, colour = "grey30", linewidth = 0.25) +
    scale_fill_spaomni() +
    ggplot2::scale_y_continuous(labels = scales::label_comma(),
                                expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::guides(fill = .discrete_legend(length(unique(alluvial_counts$group)))) +
    theme_spaomni() +
    ggplot2::labs(
      # Deliberately distinct from plot_st_trajectory_composition()'s title:
      # the two figures often sit side by side.
      title = "Cell-state flow across pseudotime",
      subtitle = paste0("Ribbons are composition shifts between bins,\n",
                        "not cell-to-cell transitions"),
      x = "Pseudotime bin",
      y = sprintf("Number of %s", .plural(.obs_unit(obj), 2)),
      fill = .pretty_label(group_by)
    )

  leg_in <- .legend_width_in(unique(as.character(alluvial_counts$group)),
                             ncol = .legend_ncol(length(unique(alluvial_counts$group))),
                             title = .pretty_label(group_by))
  p <- .save_plot_if_requested(p, save_path,
                               width = 0.9 * n_bins_use + 2.6 + leg_in, height = 5.2)
  p
}
