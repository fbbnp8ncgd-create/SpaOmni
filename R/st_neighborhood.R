#' Spatial Neighborhood Analysis Module for SpaOmni
#'
#' Functions for analyzing cellular neighborhoods, interactions, and enrichment
#' in spatial transcriptomics data.
#'
#' @name st_neighborhood
#' @keywords internal
NULL

#' Align spot labels to spatial network row indices (1..n_spots)
#' @keywords internal
.st_network_spot_meta <- function(obj, group_by, network) {
  if (!group_by %in% colnames(obj@meta.data)) {
    stop("Invalid group_by column", call. = FALSE)
  }
  n_spots <- max(c(network$from, network$to), na.rm = TRUE)
  coords <- .get_spatial_coords(obj)
  spot_ids <- rownames(coords)
  if (is.null(spot_ids) || length(spot_ids) < n_spots) {
    spot_ids <- colnames(obj)
  }
  if (length(spot_ids) < n_spots) {
    stop(
      "Spatial network indices do not match object spots (",
      n_spots, " network nodes vs ", length(spot_ids), " spots).",
      call. = FALSE
    )
  }
  spot_ids <- spot_ids[seq_len(n_spots)]
  labels <- obj@meta.data[spot_ids, group_by, drop = TRUE]
  if (length(labels) != n_spots) {
    stop(
      "Could not align spatial network to metadata for '", group_by, "'.",
      call. = FALSE
    )
  }
  list(spot_ids = spot_ids, labels = labels, n_spots = n_spots)
}

#' Build Spatial Neighbor Network
#'
#' Constructs a spatial neighbor graph based on spatial coordinates using either
#' k-nearest neighbors or radius-based methods. Stores the edge list in the
#' Seurat object's misc slot.
#'
#' @param obj A Seurat object with spatial coordinates
#' @param method Character, either "knn" or "radius" for neighbor selection
#' @param k Integer, number of nearest neighbors (default: 6)
#' @param radius Numeric, radius for neighbor selection in "radius" method
#'
#' @return Seurat object with spatial_network edge list stored in misc$spatial_network
#'
#' @details
#' The spatial network is stored as a data.frame with columns:
#' - from: source spot index
#' - to: target neighbor spot index
#' - distance: Euclidean distance between spots
#'
#' @examples
#' \dontrun{
#' library(Seurat)
#' obj <- st_build_spatial_network(visium_obj, method = "knn", k = 6)
#' head(obj@misc$spatial_network)
#' }
#'
#' @export
st_build_spatial_network <- function(obj, method = c("knn", "radius"), k = 6, radius = NULL) {
  method <- match.arg(method)

  # Validation
  obj <- .validate_seurat(obj)
  coords <- .get_spatial_coords(obj)

  if (is.null(coords) || nrow(coords) == 0) {
    stop("No spatial coordinates found", call. = FALSE)
  }

  coord_mat <- as.matrix(coords[, c("x", "y"), drop = FALSE])
  n_spots <- nrow(coord_mat)
  fn_name <- "st_build_spatial_network"

  if (method == "knn") {
    if (k >= n_spots) {
      .msg("warn", paste("k =", k, "exceeds number of spots"))
      k <- n_spots - 1
    }

    knn <- .st_spatial_knn_mat(coord_mat, k = k, fn_name = fn_name)
    # Building one data.frame per spot and rbind()-ing them is O(n^2) in both
    # time and allocation: on 1.9 x 10^5 cells that is 1.9 x 10^5 data.frames
    # and the call does not return. The edge list is a plain column-major
    # unrolling of the kNN index matrix, so build it in one shot. Row order is
    # unchanged (spot 1's k edges, then spot 2's, ...).
    k_use <- ncol(knn$idx)
    ord <- as.vector(t(matrix(seq_len(n_spots * k_use), nrow = n_spots)))
    edges_df <- data.frame(
      from = rep(seq_len(n_spots), times = k_use)[ord],
      to = as.vector(knn$idx)[ord],
      distance = as.vector(knn$dist)[ord],
      stringsAsFactors = FALSE
    )

  } else if (method == "radius") {
    if (is.null(radius)) {
      # A radius equal to the *mean* nearest-neighbour distance leaves roughly
      # half the spots with no neighbour at all. 1.5x the median spacing
      # captures the first ring of a hex/square grid (next ring at ~1.73x)
      # and a comparable local neighbourhood on single-cell platforms.
      nn1 <- .st_spatial_knn_mat(coord_mat, k = 1L, fn_name = fn_name)
      radius <- 1.5 * stats::median(nn1$dist)
      .msg(paste("Auto-estimated radius:", round(radius, 3)))
    }

    edges_df <- .st_spatial_radius_edges(coord_mat, radius = radius, fn_name = fn_name)

    isolated <- n_spots - length(unique(edges_df$from))
    if (isolated > 0) {
      .msg("warn", isolated, " of ", n_spots,
           " spots have no neighbour within radius ", signif(radius, 4))
    }
  }
  rownames(edges_df) <- NULL

  if (nrow(edges_df) == 0) {
    .msg("warn", "No spatial neighbors found with current parameters")
  }

  obj@misc$spatial_network <- edges_df
  .msg(paste("Built spatial network with", nrow(edges_df), "edges"))

  return(obj)
}


#' Calculate Neighborhood Cell Type Composition
#'
#' For each spot, calculates the proportion of each cell type in its spatial
#' neighborhood. Results stored as a matrix in misc slot.
#'
#' @param obj A Seurat object with spatial network and metadata
#' @param group_by Character, metadata column for cell type classification
#' @param network data.frame edge list (from spatial_network). If NULL, builds new network
#'
#' @return Seurat object with neighborhood composition matrix in misc$neighbor_composition
#'
#' @details
#' Returns a matrix where rows are spots and columns are cell types. Each entry
#' is the proportion of neighbors of that cell type (including the spot itself).
#'
#' @examples
#' \dontrun{
#' obj <- st_neighborhood_composition(obj, group_by = "cell_type")
#' composition_matrix <- obj@misc$neighbor_composition
#' }
#'
#' @export
st_neighborhood_composition <- function(obj, group_by = "cell_type", network = NULL) {
  obj <- .validate_seurat(obj)

  if (!group_by %in% colnames(obj@meta.data)) {
    stop(paste("Column", group_by, "not found in metadata"), call. = FALSE)
  }

  # Get or build network
  if (is.null(network)) {
    if (is.null(obj@misc$spatial_network)) {
      obj <- st_build_spatial_network(obj)
    }
    network <- obj@misc$spatial_network
  }

  meta <- .st_network_spot_meta(obj, group_by, network)
  n_spots <- meta$n_spots
  spot_ids <- meta$spot_ids
  labels <- meta$labels
  cell_types <- sort(unique(labels))
  cell_types <- cell_types[!is.na(cell_types)]

  # One linear scan of the whole edge list per spot is O(n_spots x n_edges):
  # 1.9 x 10^5 spots against 1.1 x 10^6 edges is 2 x 10^11 comparisons. The
  # counts are a contingency table of (spot, neighbour type) over the edge list
  # plus the spot itself, so accumulate them in a single pass with tabulate().
  # Identical result, including the self-contribution.
  type_code <- match(labels, cell_types)
  from_i <- c(seq_len(n_spots), network$from)          # self + every edge
  to_code <- c(type_code, type_code[network$to])
  ok <- !is.na(from_i) & !is.na(to_code)
  composition <- matrix(
    tabulate((to_code[ok] - 1L) * n_spots + from_i[ok],
             nbins = n_spots * length(cell_types)),
    nrow = n_spots, ncol = length(cell_types),
    dimnames = list(spot_ids, cell_types))
  storage.mode(composition) <- "double"

  # Convert to proportions
  composition <- composition / rowSums(composition)
  composition[is.na(composition)] <- 0

  obj@misc$neighbor_composition <- composition
  .msg(paste("Computed neighborhood composition for", nrow(composition), "spots"))

  return(obj)
}


#' Neighborhood Cell Type Enrichment Test
#'
#' Performs permutation-based enrichment testing to identify cell type pairs
#' that co-localize more (or less) than expected by chance.
#'
#' @param obj A Seurat object with spatial network
#' @param group_by Character, metadata column for cell type classification
#' @param network data.frame edge list (from spatial_network). If NULL, builds new network
#' @param n_perm Integer, number of permutations for enrichment test (default: 1000)
#' @param seed Integer, random seed for the label permutations. \code{NULL}
#'   (the default) uses \code{getOption("SpaOmni.seed", 42)}, so the z-scores
#'   and p-values below are reproducible across runs.
#'
#' @return List with elements:
#' - enrichment_score: matrix of z-scores for each cell type pair
#' - p_values: matrix of p-values
#' - observed: observed interaction counts
#' - expected: expected interaction counts under null
#'
#' @details
#' For each permutation, cell type labels are shuffled randomly and interaction
#' counts are recomputed. Z-scores indicate enrichment (positive) or depletion
#' (negative) relative to the null distribution.
#'
#' @examples
#' \dontrun{
#' enrich_result <- st_neighborhood_enrichment(obj, group_by = "cell_type", n_perm = 1000)
#' enrich_result$enrichment_score
#' }
#'
#' @export
st_neighborhood_enrichment <- function(obj, group_by = "cell_type", network = NULL,
                                       n_perm = 1000, seed = NULL) {
  obj <- .validate_seurat(obj)
  # The null distribution comes from shuffled labels; without a fixed seed the
  # z-scores and p-values moved between runs of the same object.
  .set_seed(seed)

  if (!group_by %in% colnames(obj@meta.data)) {
    stop("Invalid group_by column")
  }

  # Get or build network
  if (is.null(network)) {
    if (is.null(obj@misc$spatial_network)) {
      obj <- st_build_spatial_network(obj)
    }
    network <- obj@misc$spatial_network
  }

  meta <- .st_network_spot_meta(obj, group_by, network)
  labels <- meta$labels
  cell_types <- sort(unique(labels))
  cell_types <- cell_types[!is.na(cell_types)]

  # An R-level loop over every edge, repeated for every permutation, is
  # n_perm x n_edges iterations: 1000 x 1.1 x 10^6 does not finish. Count the
  # (type_from, type_to) contingency table with tabulate() on integer codes
  # instead - one pass per permutation, same table, same null (a global
  # relabelling of the cells, graph held fixed).
  n_types <- length(cell_types)
  code <- match(labels, cell_types)
  from_idx <- network$from
  to_idx <- network$to

  edge_table <- function(cd) {
    a <- cd[from_idx]
    b <- cd[to_idx]
    ok <- !is.na(a) & !is.na(b)
    matrix(tabulate((b[ok] - 1L) * n_types + a[ok], nbins = n_types * n_types),
           nrow = n_types, ncol = n_types,
           dimnames = list(cell_types, cell_types))
  }

  observed <- edge_table(code)
  storage.mode(observed) <- "double"

  # Permutation test
  perm_counts <- array(
    0,
    dim = c(n_types, n_types, n_perm),
    dimnames = list(cell_types, cell_types, NULL)
  )

  for (perm in seq_len(n_perm)) {
    perm_counts[, , perm] <- edge_table(sample(code))

    if (perm %% 100 == 0) {
      .msg(paste("Completed", perm, "/", n_perm, "permutations"))
    }
  }

  # Compute z-scores
  expected <- apply(perm_counts, 1:2, mean)
  sd_perm <- apply(perm_counts, 1:2, stats::sd)

  enrichment_score <- (observed - expected) / (sd_perm + 1e-6)
  enrichment_score[is.na(enrichment_score)] <- 0
  dimnames(enrichment_score) <- list(cell_types, cell_types)

  # Compute p-values (two-tailed)
  p_values <- matrix(1, nrow = length(cell_types), ncol = length(cell_types))
  rownames(p_values) <- colnames(p_values) <- cell_types

  for (i in seq_along(cell_types)) {
    for (j in seq_along(cell_types)) {
      perm_dist <- perm_counts[i, j, ]
      obs_val <- observed[i, j]
      p_values[i, j] <- mean(abs(perm_dist - mean(perm_dist)) >= abs(obs_val - mean(perm_dist)))
    }
  }

  result <- list(
    enrichment_score = enrichment_score,
    p_values = p_values,
    observed = observed,
    expected = expected
  )

  obj@misc$enrichment_result <- result
  .msg("Neighborhood enrichment test completed")

  return(obj)
}


#' Calculate Cell-Cell Interaction Frequencies
#'
#' Counts observed and expected cell-cell interaction frequencies from the
#' spatial neighborhood network.
#'
#' @param obj A Seurat object with spatial network
#' @param group_by Character, metadata column for cell type classification
#' @param network data.frame edge list (from spatial_network). If NULL, builds new network
#'
#' @return List with elements:
#' - observed: observed interaction count matrix
#' - expected: expected interaction count matrix under random distribution
#' - oe_ratio: observed/expected ratio matrix
#'
#' @details
#' Expected interactions calculated as (n_edges * prop_A * prop_B) where prop_A
#' and prop_B are the proportions of each cell type.
#'
#' @examples
#' \dontrun{
#' interaction_result <- st_neighborhood_interaction(obj, group_by = "cell_type")
#' interaction_result$oe_ratio
#' }
#'
#' @export
st_neighborhood_interaction <- function(obj, group_by = "cell_type", network = NULL) {
  obj <- .validate_seurat(obj)

  if (!group_by %in% colnames(obj@meta.data)) {
    stop("Column '", group_by, "' not found in obj@meta.data.", call. = FALSE)
  }

  # Get or build network
  if (is.null(network)) {
    if (is.null(obj@misc$spatial_network)) {
      obj <- st_build_spatial_network(obj)
    }
    network <- obj@misc$spatial_network
  }

  meta <- .st_network_spot_meta(obj, group_by, network)
  labels <- meta$labels
  cell_types <- sort(unique(labels))
  cell_types <- cell_types[!is.na(cell_types)]

  # Same contingency table as the per-edge loop, counted in one pass so that
  # networks with ~10^6 edges stay tractable.
  n_types <- length(cell_types)
  code <- match(labels, cell_types)
  a <- code[network$from]
  b <- code[network$to]
  ok <- !is.na(a) & !is.na(b)
  observed <- matrix(
    tabulate((b[ok] - 1L) * n_types + a[ok], nbins = n_types * n_types),
    nrow = n_types, ncol = n_types,
    dimnames = list(cell_types, cell_types)
  )
  storage.mode(observed) <- "double"

  # Compute expected interactions
  type_counts <- table(labels)
  type_props <- as.numeric(type_counts) / ncol(obj)
  n_edges <- nrow(network)

  expected <- matrix(0, nrow = length(cell_types), ncol = length(cell_types))
  for (i in seq_along(cell_types)) {
    for (j in seq_along(cell_types)) {
      expected[i, j] <- n_edges * type_props[i] * type_props[j]
    }
  }
  rownames(expected) <- colnames(expected) <- cell_types

  # Compute O/E ratio
  oe_ratio <- observed / (expected + 1)

  result <- list(
    observed = observed,
    expected = expected,
    oe_ratio = oe_ratio
  )

  obj@misc$interaction_result <- result
  .msg("Computed cell-cell interaction frequencies")

  return(obj)
}


#' Plot Neighbor Graph Colored by Cell Type
#'
#' Visualizes the spatial neighbor network with nodes colored by cell type.
#'
#' @param obj A Seurat object with spatial network and metadata
#' @param group_by Character, metadata column for coloring (default: "cell_type")
#' @param pt.size Numeric, point size for nodes (default: 1.5)
#' @param pt.alpha Numeric, point transparency (default: 0.8)
#' @param show_edges Logical, whether to draw edges (default: TRUE)
#' @param edge_alpha Numeric, edge transparency (default: 0.35)
#' @param edge_color Character, edge color (default: "grey35")
#' @param edge_linewidth Numeric, edge line width (default: 0.25)
#' @param edges_on_top Logical. Draw edges above points so kNN links remain
#'   visible on dense spot arrays (default: TRUE)
#' @param max_spots Integer or NULL. Above this many spots the figure is
#'   cropped to a centred window holding roughly \code{max_spots} spots
#'   (default: 2000). See Details. \code{NULL} draws the whole section.
#' @param zoom Numeric \code{c(xmin, xmax, ymin, ymax)} or NULL. Explicit
#'   window to draw, overriding \code{max_spots}.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#' @details
#' Drawing a 30,000-spot kNN graph in full produces a solid mat of ink in
#' which neither the nodes, the edges nor the cell-type colours are
#' resolvable, so the default is to crop rather than to draw everything.
#' Cropping (not subsampling) is used because removing spots at random would
#' also remove the edges that make the figure a graph.
#'
#' @examples
#' \dontrun{
#' plot_st_neighbor_graph(obj, group_by = "celltype", edge_alpha = 0.4)
#' # whole section, no crop
#' plot_st_neighbor_graph(obj, group_by = "celltype", max_spots = NULL)
#' }
#'
#' @export
plot_st_neighbor_graph <- function(obj, group_by = "cell_type", pt.size = NULL,
                        pt.alpha = 0.8, show_edges = TRUE,
                        edge_alpha = 0.35, edge_color = "grey35",
                        edge_linewidth = 0.25, edges_on_top = TRUE,
                        max_spots = 2000, zoom = NULL,
                        save_path = NULL) {
  obj <- .validate_seurat(obj)
  coords <- .get_spatial_coords(obj)

  if (is.null(obj@misc$spatial_network)) {
    obj <- st_build_spatial_network(obj)
  }

  if (!group_by %in% colnames(obj@meta.data)) {
    stop("Column '", group_by, "' not found in obj@meta.data.", call. = FALSE)
  }

  network <- obj@misc$spatial_network
  n_total <- nrow(coords)

  # Choose the window to draw.
  if (!is.null(zoom)) {
    if (length(zoom) != 4L || !is.numeric(zoom)) {
      stop("zoom must be numeric c(xmin, xmax, ymin, ymax).", call. = FALSE)
    }
    keep_idx <- which(coords[, 1] >= zoom[1] & coords[, 1] <= zoom[2] &
                      coords[, 2] >= zoom[3] & coords[, 2] <= zoom[4])
  } else if (!is.null(max_spots) && n_total > max_spots) {
    # Square-root scaling of the side length keeps the window roughly
    # max_spots spots wherever the section's density is uniform.
    frac   <- sqrt(max_spots / n_total)
    ctr    <- c(stats::median(coords[, 1]), stats::median(coords[, 2]))
    half_x <- frac * diff(range(coords[, 1])) / 2
    half_y <- frac * diff(range(coords[, 2])) / 2
    keep_idx <- which(abs(coords[, 1] - ctr[1]) <= half_x &
                      abs(coords[, 2] - ctr[2]) <= half_y)
  } else {
    keep_idx <- seq_len(n_total)
  }

  if (length(keep_idx) < 2L) {
    stop("The requested window contains ", length(keep_idx),
         " spot(s); widen zoom or raise max_spots.", call. = FALSE)
  }
  cropped <- length(keep_idx) < n_total

  plot_df <- as.data.frame(coords[keep_idx, 1:2, drop = FALSE])
  colnames(plot_df) <- c("x", "y")
  grp <- obj@meta.data[[group_by]][keep_idx]
  plot_df$group <- factor(grp, levels = .display_levels(grp))
  grp_cols <- .group_colors(grp)
  n_lv <- length(grp_cols)
  leg_in <- .legend_width_in(names(grp_cols), ncol = .legend_ncol(n_lv),
                             title = .pretty_label(group_by))
  canvas <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = leg_in,
                            panel_in = 5.4)
  # Point size is set from what is actually drawn, not from the whole object:
  # a node a little over half the mean spot spacing leaves room for the edges
  # between neighbours while its colour stays readable.
  pt.size <- if (is.null(pt.size)) {
    max(0.4, 0.6 * .auto_pt_size_xy(plot_df$x, plot_df$y,
                                    width_in = canvas[["width"]] - leg_in - 0.35))
  } else {
    .resolve_pt_size(pt.size, length(keep_idx), base = 1.5)
  }


  edge_coords <- NULL
  if (show_edges) {
    in_window <- network$from %in% keep_idx & network$to %in% keep_idx
    edge_coords <- data.frame(
      x0 = coords[network$from[in_window], 1],
      y0 = coords[network$from[in_window], 2],
      x1 = coords[network$to[in_window], 1],
      y1 = coords[network$to[in_window], 2]
    )
    if (nrow(edge_coords) == 0L) show_edges <- FALSE
  }

  edge_layer <- function() {
    ggplot2::geom_segment(
      data = edge_coords,
      ggplot2::aes(x = .data$x0, y = .data$y0,
                   xend = .data$x1, yend = .data$y1),
      color = edge_color, alpha = edge_alpha, linewidth = edge_linewidth,
      inherit.aes = FALSE
    )
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$x, y = .data$y,
                                             color = .data$group))

  if (show_edges && !edges_on_top) {
    p <- p + edge_layer()
  }

  p <- p + ggplot2::geom_point(size = pt.size, alpha = pt.alpha, shape = 16,
                               stroke = 0)

  if (show_edges && edges_on_top) {
    p <- p + edge_layer()
  }

  subtitle <- if (cropped) {
    sprintf("Centred crop: %s of %s spots, %s edges",
            format(length(keep_idx), big.mark = ","),
            format(n_total, big.mark = ","),
            format(if (show_edges) nrow(edge_coords) else 0L, big.mark = ","))
  } else {
    sprintf("%s spots, %s edges", format(length(keep_idx), big.mark = ","),
            format(if (show_edges) nrow(edge_coords) else 0L, big.mark = ","))
  }

  p <- p +
    ggplot2::scale_color_manual(values = grp_cols, drop = TRUE) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.015)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.015)) +
    theme_spaomni_spatial() +
    ggplot2::guides(color = .discrete_legend(n_lv)) +
    ggplot2::labs(title = "Spatial neighbour graph", subtitle = subtitle,
                  x = NULL, y = NULL, color = .pretty_label(group_by))

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}


#' Plot Stacked Bar Chart of Neighborhood Composition
#'
#' Displays neighborhood cell type composition as stacked bars, grouped by
#' cluster or another metadata variable.
#'
#' @param obj A Seurat object with neighborhood composition
#' @param group_by Character, metadata column for composition (default: "cell_type")
#' @param cluster_by Character, metadata column for grouping bars (default: "seurat_clusters")
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#' @examples
#' \dontrun{
#' plot_st_neighbor_composition_stack(obj, group_by = "cell_type", cluster_by = "seurat_clusters")
#' }
#'
#' @export
plot_st_neighbor_composition_stack <- function(obj, group_by = "cell_type", cluster_by = "seurat_clusters",
                        save_path = NULL) {
  obj <- .validate_seurat(obj)

  if (!cluster_by %in% colnames(obj@meta.data)) {
    stop(
      "Column '", cluster_by, "' not found in obj@meta.data. ",
      "For spatial domains, run st_spatial_domain() first (vignette 04).",
      call. = FALSE
    )
  }

  if (is.null(obj@misc$neighbor_composition)) {
    obj <- st_neighborhood_composition(obj, group_by = group_by)
  }

  composition <- obj@misc$neighbor_composition
  spot_ids <- rownames(composition)
  if (is.null(spot_ids) || !length(spot_ids)) {
    spot_ids <- colnames(obj)[seq_len(nrow(composition))]
  }
  if (length(spot_ids) != nrow(composition)) {
    stop(
      "neighbor_composition rows do not match object spots. ",
      "Clear obj@misc$neighbor_composition and rerun st_neighborhood_composition().",
      call. = FALSE
    )
  }

  cluster_vals <- obj@meta.data[spot_ids, cluster_by, drop = TRUE]
  if (length(cluster_vals) != length(spot_ids)) {
    stop(
      "Could not align neighbor_composition to metadata for '", cluster_by, "'. ",
      "Check that colnames(obj) match rownames(obj@meta.data).",
      call. = FALSE
    )
  }

  plot_df <- data.frame(
    cluster = rep(cluster_vals, times = ncol(composition)),
    cell_type = rep(colnames(composition), each = nrow(composition)),
    proportion = as.vector(composition),
    stringsAsFactors = FALSE
  )
  plot_df <- plot_df[is.finite(plot_df$proportion) & !is.na(plot_df$cluster), , drop = FALSE]
  if (!nrow(plot_df)) {
    stop("No neighborhood composition data to plot.", call. = FALSE)
  }

  plot_df <- aggregate(proportion ~ cluster + cell_type, plot_df, mean)
  plot_df$cluster <- factor(as.character(plot_df$cluster),
                            levels = .display_levels(cluster_vals))
  ct_cols <- .group_colors(plot_df$cell_type)
  plot_df$cell_type <- factor(plot_df$cell_type, levels = names(ct_cols))
  n_bar <- nlevels(droplevels(plot_df$cluster))
  n_ct <- length(ct_cols)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$cluster, y = .data$proportion,
                                             fill = .data$cell_type)) +
    ggplot2::geom_col(width = 0.8, colour = "white", linewidth = 0.15) +
    ggplot2::scale_fill_manual(values = ct_cols) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.02)),
                                labels = scales::percent_format(accuracy = 1)) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = .legend_ncol(n_ct))) +
    .theme_st_classic() +
    ggplot2::labs(
      # The title used to interpolate the raw column name, which then appeared a
      # third time next to the identical x-axis title and legend title. Say what
      # the bars are instead, and let the axes name the columns.
      # British spelling throughout, to match the companion heatmap and the rest
      # of the figure set.
      title = "Neighbourhood cell type composition",
      subtitle = sprintf(
        "Mean composition of each spot's spatial neighbourhood, grouped by its own %s",
        .lower_first(.pretty_label(cluster_by))),
      # Every tick is already a group name, and the legend heading repeats it.
      x = NULL, y = "Mean neighbourhood share", fill = .pretty_label(group_by)
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1,
                                                       vjust = 1))

  lab_in <- .text_width_in(levels(plot_df$cluster))
  leg_in <- .legend_width_in(names(ct_cols), ncol = .legend_ncol(n_ct),
                             title = .pretty_label(group_by))
  sub_in <- .text_width_in(p$labels$subtitle, .spaomni_opt("base_size") - 1) + 0.4
  p <- .save_plot_if_requested(p, save_path,
                               width = max(sub_in, 0.42 * n_bar + leg_in + 1.2),
                               height = 4.2 + 0.71 * lab_in)
  p
}


#' Canvas and style for a square cell-type x cell-type heatmap
#'
#' Fixed tile pitch (so tiles stay square and labels keep their theme size),
#' plus room for the rotated column labels, the row labels and the colour bar.
#' @param row_labels,col_labels Axis labels.
#' @param pitch Inches per tile.
#' @param legend_in Inches for the colour bar and its title.
#' @param subtitle Subtitle text (the canvas is widened to hold its longest line).
#' @return Named numeric c(width, height).
#' @keywords internal
#' @noRd
.nb_heatmap_canvas <- function(row_labels, col_labels, pitch = 0.3,
                               legend_in = 1.2, subtitle = NULL) {
  base <- .spaomni_opt("base_size")
  row_in <- .text_width_in(row_labels)
  col_in <- .text_width_in(col_labels)
  w <- length(col_labels) * pitch + row_in + 0.45 + legend_in + 0.35
  if (!is.null(subtitle)) {
    w <- max(w, .text_width_in(subtitle, base - 1) + 0.5)
  }
  h <- length(row_labels) * pitch + 0.71 * col_in + 0.45 + 1.1 +
    (if (!is.null(subtitle) && grepl("\n", subtitle)) 0.2 else 0)
  c(width = w, height = h)
}

#' Shared look of the neighbourhood heatmaps: frame, no ticks, angled columns
#' @keywords internal
#' @noRd
.nb_heatmap_theme <- function() {
  theme_spaomni() +
    ggplot2::theme(axis.ticks = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1,
                                                       vjust = 1),
                   panel.grid = ggplot2::element_blank())
}


#' Plot Neighborhood Composition Heatmap
#'
#' Heatmap showing average neighborhood composition for each cell type.
#'
#' @param obj A Seurat object with neighborhood composition
#' @param group_by Character, metadata column for composition (default: "cell_type")
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object (heatmap)
#'
#' @examples
#' \dontrun{
#' plot_st_neighbor_composition_heatmap(obj, group_by = "cell_type")
#' }
#'
#' @export
plot_st_neighbor_composition_heatmap <- function(obj, group_by = "cell_type",
                        save_path = NULL) {
  obj <- .validate_seurat(obj)

  if (is.null(obj@misc$neighbor_composition)) {
    obj <- st_neighborhood_composition(obj, group_by = group_by)
  }

  composition <- obj@misc$neighbor_composition
  cell_types <- obj@meta.data[[group_by]]

  # Compute mean composition for each cell type
  heatmap_data <- matrix(0, nrow = length(unique(cell_types)), ncol = ncol(composition))
  rownames(heatmap_data) <- sort(unique(cell_types))
  colnames(heatmap_data) <- colnames(composition)

  for (ct in rownames(heatmap_data)) {
    idx <- cell_types == ct
    if (sum(idx) > 0) {
      heatmap_data[ct, ] <- colMeans(composition[idx, , drop = FALSE])
    }
  }

  # Convert to long format
  plot_df <- as.data.frame.table(heatmap_data)
  colnames(plot_df) <- c("cell_type", "neighbor_type", "proportion")
  plot_df$proportion <- as.numeric(plot_df$proportion)

  n_type <- nrow(heatmap_data)
  # Dark tiles need white text; computed here rather than inside aes(), where
  # referencing the data frame by name is deprecated tidy-eval.
  plot_df$dark <- plot_df$proportion > 0.55 * max(plot_df$proportion, na.rm = TRUE)
  # Display order on both axes (natural sort, Unknown/Other last); rows are
  # reversed so the self-neighbourhood diagonal runs top-left to bottom-right.
  row_lv <- .plot_level_order(rownames(heatmap_data))
  col_lv <- .plot_level_order(colnames(heatmap_data))
  plot_df$cell_type <- factor(as.character(plot_df$cell_type), levels = rev(row_lv))
  plot_df$neighbor_type <- factor(as.character(plot_df$neighbor_type), levels = col_lv)

  sub_txt <- "Each row is one cell type's mean neighbourhood; rows sum to 1"
  # Tiles carry their value, so they need a little more room than a colour-only
  # heatmap; the label never drops below the 7 pt floor.
  pitch <- if (n_type > 20) 0.34 else 0.4
  canvas <- .nb_heatmap_canvas(row_lv, col_lv, pitch = pitch, legend_in = 1.2,
                               subtitle = sub_txt)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$neighbor_type,
                                             y = .data$cell_type,
                                             fill = .data$proportion)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    # Rows sum to 1, so the reader is comparing shares within a row; printing
    # the number beside the colour removes the guesswork on the mid tones.
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", .data$proportion),
                   colour = .data$dark),
      size = 2.5, show.legend = FALSE) +
    # A share is one-sided: the sequential in-situ ramp, from 0 to the largest
    # observed share.
    ggplot2::scale_fill_gradientn(colours = .insitu_ramp(),
                                  limits = c(0, max(plot_df$proportion, na.rm = TRUE)),
                                  labels = scales::number_format(accuracy = 0.01),
                                  guide = .colourbar()) +
    ggplot2::scale_colour_manual(values = c("FALSE" = "grey20", "TRUE" = "white")) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "Average neighbourhood composition",
      subtitle = sub_txt,
      x = "Neighbour cell type", y = "Cell type", fill = "Proportion"
    ) +
    .nb_heatmap_theme()

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}


#' Plot Enrichment Heatmap
#'
#' Heatmap visualization of cell type pair enrichment z-scores.
#'
#' @param obj A Seurat object with enrichment results
#' @param enrichment_result List result from st_neighborhood_enrichment (optional)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object (heatmap)
#'
#' @examples
#' \dontrun{
#' plot_st_enrichment_heatmap(obj)
#' }
#'
#' @export
plot_st_enrichment_heatmap <- function(obj, enrichment_result = NULL,
                        save_path = NULL) {
  obj <- .validate_seurat(obj)

  if (is.null(enrichment_result)) {
    if (is.null(obj@misc$enrichment_result)) {
      obj <- st_neighborhood_enrichment(obj, n_perm = 1000)
    }
    enrichment_result <- obj@misc$enrichment_result
  }

  scores <- enrichment_result$enrichment_score

  # Convert to long format
  plot_df <- as.data.frame.table(scores)
  colnames(plot_df) <- c("from", "to", "score")
  plot_df$score <- as.numeric(plot_df$score)

  # A permutation z-score at 29,000 spots reaches into the hundreds for the
  # strongest pair, and on a linear ramp spanning that range every other pair
  # collapsed to white -- the figure showed one red tile and nothing else. Cap
  # the colour scale at a robust quantile and squish the outliers into the end
  # colour, which is standard for this kind of map, and say so in the subtitle.
  finite_scores <- abs(plot_df$score[is.finite(plot_df$score)])
  lim <- stats::quantile(finite_scores, 0.90, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- max(c(finite_scores, 3), na.rm = TRUE)
  lim <- max(lim, 3)
  n_capped <- sum(finite_scores > lim)
  n_type <- length(unique(plot_df$from))
  # ggplot puts the first factor level at the bottom of a discrete y axis, so
  # the matrix came out flipped against its own column order. Reverse it, so the
  # diagonal runs top-left to bottom-right as in the printed matrix.
  row_lv <- .plot_level_order(plot_df$from)
  col_lv <- .plot_level_order(plot_df$to)
  plot_df$from <- factor(as.character(plot_df$from), levels = rev(row_lv))
  plot_df$to <- factor(as.character(plot_df$to), levels = col_lv)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$to, y = .data$from,
                                             fill = .data$score)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    # Package RdBu ramp, symmetric about 0, so "as often as chance" is white.
    scale_fill_spaomni_c(limits = c(-lim, lim), oob = scales::squish,
                         guide = .colourbar()) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .nb_heatmap_theme() +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "Neighbourhood enrichment z-scores",
      subtitle = sprintf(
        "Permutation z-score of co-occurrence; 0 = chance%s",
        if (n_capped > 0)
          # Kept on its own line: at 9 cell types the one-line version ran off
          # the right edge of the canvas.
          sprintf("\nScale capped at +/-%.0f; %d %s exceed it", lim, n_capped,
                  .plural("pair", n_capped))
        else ""),
      x = "To cell type", y = "From cell type",
      fill = if (n_capped > 0) sprintf("Z-score\n(capped\n\u00b1%.0f)", lim) else "Z-score"
    )

  canvas <- .nb_heatmap_canvas(row_lv, col_lv, pitch = 0.3, legend_in = 1.1,
                               subtitle = p$labels$subtitle)
  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}


#' Plot Observed/Expected Ratio Heatmap
#'
#' Heatmap of observed/expected cell type interaction ratios.
#'
#' @param obj A Seurat object with interaction results
#' @param interaction_result List result from st_neighborhood_interaction (optional)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object (heatmap)
#'
#' @examples
#' \dontrun{
#' plot_st_oe_ratio_heatmap(obj)
#' }
#'
#' @export
plot_st_oe_ratio_heatmap <- function(obj, interaction_result = NULL,
                        save_path = NULL) {
  obj <- .validate_seurat(obj)

  if (is.null(interaction_result)) {
    if (is.null(obj@misc$interaction_result)) {
      obj <- st_neighborhood_interaction(obj)
    }
    interaction_result <- obj@misc$interaction_result
  }

  oe_ratio <- interaction_result$oe_ratio

  # The point of a log2 O/E heatmap is that zero means "exactly as expected",
  # so the white midpoint of the diverging ramp marks the null. The transform
  # here was log2(O/E + 1), which sends O/E = 1 to +1 and O/E = 0 to 0: no pair
  # could ever be negative, every tile read as enriched, and the axis still
  # claimed to be log2(O/E). Take the plain log2 and floor the fully-depleted
  # pairs (O/E = 0, i.e. log2 = -Inf) at the most extreme finite value so they
  # colour as the strongest depletion rather than dropping out as NA.
  oe_ratio_log <- log2(oe_ratio)
  finite_vals <- oe_ratio_log[is.finite(oe_ratio_log)]
  floor_val <- if (length(finite_vals)) min(finite_vals) else -1
  oe_ratio_log[!is.finite(oe_ratio_log) & oe_ratio == 0] <- floor_val

  # Convert to long format
  plot_df <- as.data.frame.table(oe_ratio_log)
  colnames(plot_df) <- c("from", "to", "log2_oe_ratio")
  plot_df$log2_oe_ratio <- as.numeric(plot_df$log2_oe_ratio)

  # Symmetric limits so a two-fold enrichment and a two-fold depletion are the
  # same distance from white; gradient2's midpoint alone does not guarantee it.
  lim <- max(abs(plot_df$log2_oe_ratio), na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1
  # Same orientation as the other neighbourhood heatmaps: rows top to bottom
  # in display order, so the diagonal runs top-left to bottom-right.
  row_lv <- .plot_level_order(plot_df$from)
  col_lv <- .plot_level_order(plot_df$to)
  plot_df$from <- factor(as.character(plot_df$from), levels = rev(row_lv))
  plot_df$to <- factor(as.character(plot_df$to), levels = col_lv)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$to, y = .data$from,
                                             fill = .data$log2_oe_ratio)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    scale_fill_spaomni_c(limits = c(-lim, lim), guide = .colourbar()) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .nb_heatmap_theme() +
    ggplot2::labs(
      title = "Cell-cell interaction O/E ratio",
      subtitle = "Positive = observed more often than expected under random mixing",
      x = "To cell type", y = "From cell type",
      fill = expression(log[2] ~ (O/E))
    ) +
    ggplot2::coord_equal()

  canvas <- .nb_heatmap_canvas(row_lv, col_lv, pitch = 0.3, legend_in = 1.1,
                               subtitle = p$labels$subtitle)
  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}


#' Plot Spatial Entropy Map
#'
#' Visualizes Shannon entropy of cell type composition in local neighborhoods.
#' Higher entropy indicates more mixed neighborhoods.
#'
#' @param obj A Seurat object with spatial data
#' @param group_by Character, metadata column for cell type (default: "cell_type")
#' @param k Integer, number of nearest neighbours defining the local
#'   neighbourhood (default: 12). A neighbour count is used rather than a fixed
#'   radius so the function behaves the same on Visium spot grids and on
#'   single-cell imaging data, whose coordinate scales differ by orders of
#'   magnitude.
#' @param pt.size Numeric or NULL. Point size; \code{NULL} scales to cell count.
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object (spatial map colored by entropy)
#'
#' @details
#' Shannon entropy is computed for each spot from the cell-type proportions of
#' its \code{k} nearest spatial neighbours (the spot itself included). Higher
#' values indicate more heterogeneous neighbourhoods; near-zero values mark
#' homogeneous cores such as tumour nests.
#'
#' @examples
#' \dontrun{
#' plot_st_spatial_entropy(obj, group_by = "cell_type", k = 12)
#' }
#'
#' @export
plot_st_spatial_entropy <- function(obj, group_by = "cell_type", k = 12,
                        pt.size = NULL,
                        save_path = NULL) {
  obj <- .validate_seurat(obj)
  .validate_meta_col(obj, group_by, "group_by")
  pt_auto <- is.null(pt.size)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.6)

  coords <- .get_spatial_coords(obj)
  coord_mat <- as.matrix(coords[, c("x", "y"), drop = FALSE])
  n_spots <- nrow(coord_mat)

  # kNN via kd-tree: a full n x n distance matrix is ~7.6 GB at 30k cells.
  k_used <- min(k, n_spots - 1L)
  nn <- .st_spatial_knn_mat(coord_mat, k = k_used,
                            fn_name = "plot_st_spatial_entropy")
  idx <- cbind(seq_len(n_spots), nn$idx)   # include the spot itself

  labels <- as.character(obj@meta.data[rownames(coords), group_by])
  lev <- sort(unique(labels[!is.na(labels)]))
  codes <- matrix(match(labels[as.vector(idx)], lev),
                  nrow = n_spots, ncol = ncol(idx))

  # per-row category counts -> proportions -> Shannon entropy
  counts <- matrix(0L, nrow = n_spots, ncol = length(lev))
  for (j in seq_len(ncol(codes))) {
    ok <- !is.na(codes[, j])
    counts[cbind(which(ok), codes[ok, j])] <- counts[cbind(which(ok), codes[ok, j])] + 1L
  }
  totals <- rowSums(counts)
  totals[totals == 0] <- 1
  props <- counts / totals
  entropy <- -rowSums(ifelse(props > 0, props * log(props), 0))

  plot_df <- data.frame(x = coord_mat[, 1], y = coord_mat[, 2], entropy = entropy)
  leg_in <- 1.4
  canvas <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = leg_in)
  if (isTRUE(pt_auto)) {
    pt.size <- .auto_pt_size_xy(plot_df$x, plot_df$y,
                                width_in = canvas[["width"]] - leg_in - 0.35)
  }
  # Most-mixed neighbourhoods last, so they are not hidden under the
  # homogeneous cores around them.
  plot_df <- plot_df[order(plot_df$entropy), , drop = FALSE]

  # Anchor the ramp on the theoretical maximum, log(n types), rather than on the
  # observed range: "how mixed is mixed" is only interpretable against the
  # ceiling, and it keeps two sections with different observed maxima comparable.
  max_ent <- log(max(length(lev), 2L))

  p <- ggplot2::ggplot(plot_df,
                       ggplot2::aes(x = .data$x, y = .data$y,
                                    color = .data$entropy)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.95, shape = 16, stroke = 0),
      n_spots
    ) +
    # Entropy is sequential and bounded below by 0; nothing about it makes the
    # midpoint special, so a diverging ramp (white at mid-range) would make
    # moderately mixed neighbourhoods vanish on a white panel. Use the package's
    # one-sided in-situ ramp (light grey = one type only, wine = fully mixed),
    # anchored at the theoretical maximum.
    ggplot2::scale_color_gradientn(colours = .insitu_ramp(),
                                   limits = c(0, max_ent),
                                   na.value = "grey85",
                                   guide = .colourbar()) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    theme_spaomni_spatial() +
    ggplot2::labs(
      title = "Local cell type mixing",
      # One line ran past the right edge of the canvas and was clipped mid-word.
      subtitle = sprintf(
        "Shannon entropy of %s among each spot's %d nearest neighbours\n0 = one type only; %.2f = all %d types equally present",
        .lower_first(.pretty_label(group_by)), k_used, max_ent, length(lev)
      ),
      x = NULL, y = NULL,
      color = "Shannon\nentropy\n(nats)"
    )

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}
