#' Run scVelo RNA Velocity Analysis
#'
#' Compute RNA velocity using scVelo via reticulate integration.
#' Estimates velocity by comparing spliced and unspliced transcript ratios.
#'
#' @param obj A Seurat object with spliced/unspliced counts (from velocyto or bustools)
#' @param loom_file Optional path to a velocyto .loom file to use instead of Seurat object
#' @param mode Velocity estimation mode: "stochastic", "dynamical", or "deterministic"
#' @param assay Assay to use for counts. Default: auto-detect (\code{Spatial}, \code{SCT}, or \code{RNA})
#' @param n_top_genes Number of top genes to use for velocity estimation
#' @param copy Whether to return a copy (default: TRUE)
#'
#' @return Seurat object with velocity information stored in misc slot
#' @export
#' @examples
#' \dontrun{
#' obj <- st_run_scvelo(obj, mode = "stochastic")
#' }
st_run_scvelo <- function(obj, loom_file = NULL, mode = "stochastic",
                          assay = NULL, n_top_genes = 2000, copy = TRUE) {
  .check_package("reticulate")
  .validate_seurat(obj)

  tryCatch({
    # Import scVelo
    scvelo <- reticulate::import("scvelo", delay_load = TRUE)
    anndata <- reticulate::import("anndata", delay_load = TRUE)
    pandas <- reticulate::import("pandas", delay_load = TRUE)
    numpy <- reticulate::import("numpy", delay_load = TRUE)

    # Load from loom file or Seurat object
    if (!is.null(loom_file)) {
      if (!file.exists(loom_file)) {
        stop(paste0("Loom file not found: ", loom_file), call. = FALSE)
      }

      .msg("info", "Loading loom file...")
      adata <- scvelo$read_loom(loom_file)

    } else {
      # Convert Seurat to AnnData
      .msg("info", "Converting Seurat to AnnData...")

      assay_use <- .velocity_assay(obj, assay = assay, layer = "counts")
      .msg("info", paste("Using assay:", assay_use))

      X <- as.matrix(Seurat::GetAssayData(obj, assay = assay_use, layer = "counts"))

      # RNA velocity requires measured spliced and unspliced counts.
      # Report missing count layers and the expected input format.
      if (!all(c("spliced", "unspliced") %in% names(obj@assays))) {
        stop(paste0("RNA velocity requires 'spliced' and 'unspliced' assays, which were ",
                    "not found. Generate them with velocyto or kallisto|bustools and add ",
                    "them to the object (or pass a velocyto .loom file via 'loom_file=')."), call. = FALSE)
      }
      spliced <- as.matrix(Seurat::GetAssayData(obj, assay = "spliced", layer = "counts"))
      unspliced <- as.matrix(Seurat::GetAssayData(obj, assay = "unspliced", layer = "counts"))

      # Create AnnData object
      adata <- anndata$AnnData(X = X)
      adata$layers[["spliced"]] <- spliced
      adata$layers[["unspliced"]] <- unspliced

      # Add metadata
      obs_df <- obj@meta.data
      adata$obs <- pandas$DataFrame(obs_df)

      # Add embeddings
      if ("umap" %in% names(obj@reductions)) {
        umap_embed <- Seurat::Embeddings(obj, reduction = "umap")
        adata$obsm[["X_umap"]] <- umap_embed
      }

      if ("pca" %in% names(obj@reductions)) {
        pca_embed <- Seurat::Embeddings(obj, reduction = "pca")
        adata$obsm[["X_pca"]] <- pca_embed
      }

      # Add variable names
      adata$var_names <- rownames(X)
    }

    # Preprocessing
    .msg("info", "Running scVelo preprocessing...")
    scvelo$pp$filter_and_normalize(adata, min_counts = 5L, min_cells = 5L)
    scvelo$pp$moments(adata, n_pcs = 30L, n_neighbors = 30L)

    # Estimate velocity based on mode
    .msg("info", paste("Estimating velocity with mode:", mode))

    if (mode == "stochastic") {
      scvelo$tl$velocity(adata, mode = "stochastic")
    } else if (mode == "dynamical") {
      scvelo$tl$recover_dynamics(adata, n_jobs = 1L)
      scvelo$tl$velocity(adata, mode = "dynamical")
    } else if (mode == "deterministic") {
      scvelo$tl$velocity(adata, mode = "deterministic")
    }

    # Compute velocity graph
    .msg("info", "Computing velocity graph...")
    scvelo$tl$velocity_graph(adata)

    # Extract results and store in Seurat object
    .msg("info", "Transferring results to Seurat object...")

    # Latent time if available
    if (!is.null(adata$obs[["latent_time"]])) {
      latent_time <- reticulate::py_to_r(adata$obs[["latent_time"]])
      obj@meta.data$latent_time <- as.numeric(latent_time)
    }

    # Velocity confidence
    if (!is.null(adata$obs[["velocity_confidence"]])) {
      velocity_conf <- reticulate::py_to_r(adata$obs[["velocity_confidence"]])
      obj@meta.data$velocity_confidence <- as.numeric(velocity_conf)
    }

    # Velocity length
    if (!is.null(adata$obs[["velocity_length"]])) {
      velocity_len <- reticulate::py_to_r(adata$obs[["velocity_length"]])
      obj@meta.data$velocity_length <- as.numeric(velocity_len)
    }

    # Store velocity vectors if available
    if ("velocity" %in% names(adata$obsm)) {
      velocity_matrix <- reticulate::py_to_r(adata$obsm[["velocity"]])
      obj@misc$velocity_matrix <- velocity_matrix
    }

    # Store velocity graph
    if ("velocity_graph" %in% names(adata$obsp)) {
      velocity_graph <- reticulate::py_to_r(adata$obsp[["velocity_graph"]])
      obj@misc$velocity_graph <- velocity_graph
    }

    # Store full AnnData for later use
    obj@misc$scvelo_adata <- adata

    .msg("success", "scVelo analysis complete")
    return(obj)

  }, error = function(e) {
    stop(paste("scVelo failed:", conditionMessage(e)), call. = FALSE)
  })
}

#' Extract Top Velocity Genes
#'
#' Identify genes with strongest velocity signals (high velocity genes).
#'
#' @param velocity_result AnnData object from scVelo or Seurat object with scVelo results
#' @param top_n Number of top genes to return
#'
#' @return Character vector of gene names
#' @export
#' @examples
#' \dontrun{
#' vel_genes <- st_velocity_genes(velocity_result, top_n = 50)
#' }
st_velocity_genes <- function(velocity_result, top_n = 50) {
  tryCatch({
    # Handle both AnnData objects and Seurat objects
    if (inherits(velocity_result, "Seurat")) {
      if (!("scvelo_adata" %in% names(velocity_result@misc))) {
        stop("No scVelo results are stored in this object (misc$scvelo_adata ",
             "is absent). Velocity genes are a by-product of st_run_scvelo(), ",
             "which itself needs measured 'spliced' and 'unspliced' assays; a ",
             "targeted panel or a standard 3' library does not provide them. ",
             "Run st_run_scvelo() on a velocyto/kallisto-quantified object ",
             "first.", call. = FALSE)
      }
      adata <- velocity_result@misc$scvelo_adata
    } else {
      adata <- velocity_result
    }

    # Check for velocity_genes in var
    if ("velocity_genes" %in% names(adata$var)) {
      vel_genes <- reticulate::py_to_r(adata$var[["velocity_genes"]])
      vel_genes_idx <- which(vel_genes)
      gene_names <- reticulate::py_to_r(adata$var_names)[vel_genes_idx]
      return(head(gene_names, top_n))
    }

    # Alternative: get genes with high velocity variance
    if ("velocity" %in% names(adata$layers)) {
      numpy <- reticulate::import("numpy")
      velocity_mat <- reticulate::py_to_r(adata$layers[["velocity"]])
      velocity_vars <- apply(velocity_mat, 2, var, na.rm = TRUE)
      top_genes_idx <- order(velocity_vars, decreasing = TRUE)[seq_len(top_n)]
      gene_names <- reticulate::py_to_r(adata$var_names)
      return(gene_names[top_genes_idx])
    }

    .msg("warning", "Could not extract velocity genes")
    return(NULL)

  }, error = function(e) {
    stop(paste("Velocity gene extraction failed:", conditionMessage(e)), call. = FALSE)
    return(NULL)
  })
}

#' Plot Velocity Stream on UMAP
#'
#' Visualize velocity vectors as a streamline plot on UMAP.
#'
#' @param obj A Seurat object with velocity results
#' @param velocity_result Optional AnnData object from scVelo
#' @param reduction Dimension reduction to plot
#' @param pt.size Point size for cells
#' @param arrow_scale Scale factor for velocity arrows
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#' @export
#' @examples
#' \dontrun{
#' plot_st_velocity_stream(obj, reduction = "umap")
#' }
plot_st_velocity_stream <- function(obj, velocity_result = NULL, reduction = "umap",
                                     pt.size = NULL, arrow_scale = 1,
                        save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)

  if (!reduction %in% names(obj@reductions)) {
    stop(paste0("Reduction '", reduction, "' not found"), call. = FALSE)
  }

  p_out__ <- tryCatch({
    # Get velocity matrix
    if (is.null(velocity_result)) {
      if ("velocity_matrix" %in% names(obj@misc)) {
        velocity_mat <- obj@misc$velocity_matrix
      } else if ("scvelo_adata" %in% names(obj@misc)) {
        adata <- obj@misc$scvelo_adata
        velocity_mat <- reticulate::py_to_r(adata$obsm[["velocity"]])
      } else {
        stop("No velocity matrix is stored in this object (misc$velocity_matrix ",
             "and misc$scvelo_adata are both absent). Pass velocity_result = ",
             "st_run_scvelo(obj), which requires measured 'spliced' and ",
             "'unspliced' assays.", call. = FALSE)
      }
    } else {
      velocity_mat <- reticulate::py_to_r(velocity_result$obsm[["velocity"]])
    }

    # Get embedding
    embed <- Seurat::Embeddings(obj, reduction = reduction)
    red_lab <- if (tolower(reduction) == "tsne") "t-SNE" else toupper(reduction)

    # Create dataframe for plotting
    plot_data <- data.frame(
      x = embed[, 1],
      y = embed[, 2],
      dx = velocity_mat[, 1] * arrow_scale,
      dy = velocity_mat[, 2] * arrow_scale
    )

    ggplot2::ggplot(plot_data, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_point(size = pt.size, alpha = 0.7, colour = "grey75",
                          shape = 16, stroke = 0) +
      ggplot2::geom_segment(
        ggplot2::aes(xend = x + dx, yend = y + dy),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.1, "cm"), type = "closed"),
        alpha = 0.6,
        linewidth = 0.3,
        colour = "#B8413F"
      ) +
      .theme_embedding() +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = sprintf("RNA velocity on the %s", red_lab),
        subtitle = sprintf("%s; arrows are extrapolated one step ahead",
                           .count_label(nrow(plot_data), .obs_unit(obj))),
        x = paste(red_lab, "1"),
        y = paste(red_lab, "2")
      )

  }, error = function(e) {
    stop(paste("Stream plot failed:", conditionMessage(e)), call. = FALSE)
    return(NULL)
  })
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 6, height = 6)
  p_out__

}

#' Plot Velocity Arrows on UMAP
#'
#' Simplified arrow plot showing velocity direction and magnitude.
#'
#' @param obj A Seurat object with velocity results
#' @param velocity_result Optional AnnData object from scVelo
#' @param reduction Dimension reduction to plot
#' @param arrow_scale Scale factor for arrows
#' @param min_cells Minimum cells to aggregate into grid cells
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#' @export
#' @examples
#' \dontrun{
#' plot_st_velocity_arrow(obj, arrow_scale = 1)
#' }
plot_st_velocity_arrow <- function(obj, velocity_result = NULL, reduction = "umap",
                                    arrow_scale = 1, min_cells = 1,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!reduction %in% names(obj@reductions)) {
    stop(paste0("Reduction '", reduction, "' not found"), call. = FALSE)
  }

  p_out__ <- tryCatch({
    # Get velocity matrix
    if (is.null(velocity_result)) {
      if ("velocity_matrix" %in% names(obj@misc)) {
        velocity_mat <- obj@misc$velocity_matrix
      } else {
        stop("No velocity matrix is stored in this object (misc$velocity_matrix ",
             "and misc$scvelo_adata are both absent). Pass velocity_result = ",
             "st_run_scvelo(obj), which requires measured 'spliced' and ",
             "'unspliced' assays.", call. = FALSE)
      }
    } else {
      velocity_mat <- reticulate::py_to_r(velocity_result$obsm[["velocity"]])
    }

    # Get embedding
    embed <- Seurat::Embeddings(obj, reduction = reduction)
    red_lab <- if (tolower(reduction) == "tsne") "t-SNE" else toupper(reduction)

    # Create grid aggregation
    n_grid <- 20
    x_breaks <- seq(min(embed[, 1]), max(embed[, 1]), length.out = n_grid)
    y_breaks <- seq(min(embed[, 2]), max(embed[, 2]), length.out = n_grid)

    x_bin <- cut(embed[, 1], breaks = x_breaks, labels = FALSE)
    y_bin <- cut(embed[, 2], breaks = y_breaks, labels = FALSE)

    grid_data <- data.frame(
      x = embed[, 1],
      y = embed[, 2],
      dx = velocity_mat[, 1],
      dy = velocity_mat[, 2],
      x_bin = x_bin,
      y_bin = y_bin
    )

    # Aggregate by grid
    aggregated <- grid_data %>%
      dplyr::group_by(x_bin, y_bin) %>%
      dplyr::summarize(
        x = mean(x, na.rm = TRUE),
        y = mean(y, na.rm = TRUE),
        dx = mean(dx, na.rm = TRUE),
        dy = mean(dy, na.rm = TRUE),
        n_cells = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::filter(n_cells >= min_cells)

    aggregated$dx <- aggregated$dx * arrow_scale
    aggregated$dy <- aggregated$dy * arrow_scale

    ggplot2::ggplot(aggregated, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_point(size = 2.2, alpha = 0.8, colour = "grey70",
                          shape = 16, stroke = 0) +
      ggplot2::geom_segment(
        ggplot2::aes(xend = x + dx, yend = y + dy),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm"), type = "closed"),
        alpha = 0.85,
        linewidth = 0.45,
        colour = "#2E4C7E"
      ) +
      .theme_embedding() +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = sprintf("RNA velocity, grid averaged, on the %s", red_lab),
        subtitle = sprintf("%d grid %s with at least %d %s",
                           nrow(aggregated), .plural("cell", nrow(aggregated)),
                           min_cells, .plural(.obs_unit(obj), min_cells)),
        x = paste(red_lab, "1"),
        y = paste(red_lab, "2")
      )

  }, error = function(e) {
    stop(paste("Arrow plot failed:", conditionMessage(e)), call. = FALSE)
    return(NULL)
  })
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 6, height = 6)
  p_out__

}

#' Plot Latent Time on UMAP
#'
#' Visualize estimated latent time (pseudotime from velocity) on UMAP.
#'
#' @param obj A Seurat object with latent_time in metadata
#' @param latent_time_col Column name containing latent time values
#' @param pt.size Point size
#' @param reduction Dimension reduction to plot
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#' @export
#' @examples
#' \dontrun{
#' plot_st_latent_time_umap(obj, latent_time_col = "latent_time")
#' }
plot_st_latent_time_umap <- function(obj, latent_time_col = "latent_time",
                                      pt.size = NULL, reduction = "umap",
                        save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)

  if (!latent_time_col %in% colnames(obj@meta.data)) {
    stop("Column '", latent_time_col, "' is not in the metadata. scVelo's ",
         "latent time is written there by st_run_scvelo(mode = \"dynamical\"), ",
         "which requires measured 'spliced' and 'unspliced' assays. For a ",
         "trajectory from expression alone use st_trajectory_slingshot() or ",
         "st_trajectory_monocle3() and plot_st_spatial_pseudotime().",
         call. = FALSE)
  }

  if (!reduction %in% names(obj@reductions)) {
    stop(paste0("Reduction '", reduction, "' not found"), call. = FALSE)
  }

  embed <- Seurat::Embeddings(obj, reduction = reduction)
  metadata <- obj@meta.data
  # Seurat's embedding columns are keys ("umap_1"), not axis titles.
  red_lab <- if (tolower(reduction) == "tsne") "t-SNE" else toupper(reduction)

  plot_data <- data.frame(
    x = embed[, 1],
    y = embed[, 2],
    latent_time = metadata[[latent_time_col]]
  )

  plot_data <- plot_data[order(plot_data$latent_time, na.last = FALSE), , drop = FALSE]
  p_out__ <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x, y = y, color = latent_time)) +
    ggplot2::geom_point(size = pt.size, alpha = 0.9, shape = 16, stroke = 0) +
    # Latent time runs from 0 to 1 with no meaningful midpoint: the same
    # sequential ramp as the pseudotime panels, which measure the same thing.
    ggplot2::scale_color_gradientn(colours = .pseudotime_ramp(), na.value = "grey88",
                                   name = "Latent time") +
    ggplot2::guides(colour = .colourbar()) +
    .theme_embedding() +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = sprintf("Latent time on the %s", red_lab),
      subtitle = .count_label(nrow(plot_data), .obs_unit(obj)),
      x = paste(red_lab, "1"),
      y = paste(red_lab, "2")
    )
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 6.6, height = 5.8)
  p_out__
}

#' Plot Latent Time on Spatial Coordinates
#'
#' Visualize latent time on spatial coordinates of tissue.
#'
#' @param obj A Seurat object with spatial coordinates and latent_time
#' @param latent_time_col Column name containing latent time values
#' @param pt.size Point size
#' @param image_name Name of the spatial image
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#' @export
#' @examples
#' \dontrun{
#' plot_st_latent_time_spatial(obj, latent_time_col = "latent_time")
#' }
plot_st_latent_time_spatial <- function(obj, latent_time_col = "latent_time",
                                         pt.size = NULL, image_name = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!latent_time_col %in% colnames(obj@meta.data)) {
    stop("Column '", latent_time_col, "' is not in the metadata. scVelo's ",
         "latent time is written there by st_run_scvelo(mode = \"dynamical\"), ",
         "which requires measured 'spliced' and 'unspliced' assays. For a ",
         "trajectory from expression alone use st_trajectory_slingshot() or ",
         "st_trajectory_monocle3() and plot_st_spatial_pseudotime().",
         call. = FALSE)
  }

  coords <- .get_spatial_coords(obj, image = image_name)
  if (is.null(coords)) {
    stop("Could not retrieve spatial coordinates", call. = FALSE)
  }

  plot_data <- data.frame(
    x = coords[, 1],
    y = coords[, 2],
    latent_time = obj@meta.data[[latent_time_col]]
  )

  cv <- .spatial_canvas(plot_data$x, plot_data$y, legend_in = 1.2)
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_data$x, plot_data$y, width_in = cv[["width"]] - 1.55)
  } else {
    .resolve_pt_size(pt.size, nrow(plot_data), base = 2)
  }
  plot_data <- plot_data[order(plot_data$latent_time, na.last = FALSE), , drop = FALSE]
  p_out__ <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x, y = y, color = latent_time)) +
    ggplot2::geom_point(size = pt.size, alpha = 0.95, shape = 16, stroke = 0) +
    ggplot2::scale_color_gradientn(colours = .pseudotime_ramp(), na.value = "grey88",
                                   name = "Latent time") +
    ggplot2::guides(colour = .colourbar()) +
    theme_spaomni_spatial() +
    ggplot2::coord_fixed(expand = FALSE) +
    ggplot2::labs(
      title = "Latent time across the tissue",
      subtitle = .count_label(nrow(plot_data), .obs_unit(obj)),
      # A tissue section has no meaningful origin or units, so numbered axes
      # only add clutter; the panel is the map.
      x = NULL, y = NULL
    )

  # Size the canvas to the section, or a tall tissue gets letterboxed into a
  # landscape frame with white margins either side.
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = cv[["width"]],
                                     height = cv[["height"]])
  p_out__
}

#' Plot Velocity Confidence
#'
#' Visualize confidence scores of velocity estimates on UMAP.
#' Higher confidence indicates more reliable velocity vectors.
#'
#' @param obj A Seurat object with velocity_confidence in metadata
#' @param confidence_col Column name containing confidence values
#' @param pt.size Point size
#' @param reduction Dimension reduction to plot
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#' @export
#' @examples
#' \dontrun{
#' plot_st_velocity_confidence(obj, confidence_col = "velocity_confidence")
#' }
plot_st_velocity_confidence <- function(obj, confidence_col = "velocity_confidence",
                                         pt.size = NULL, reduction = "umap",
                        save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)

  if (!confidence_col %in% colnames(obj@meta.data)) {
    stop("Column '", confidence_col, "' is not in the metadata. Velocity ",
         "confidence is written there by st_run_scvelo(), which requires ",
         "measured 'spliced' and 'unspliced' assays.", call. = FALSE)
  }

  if (!reduction %in% names(obj@reductions)) {
    stop(paste0("Reduction '", reduction, "' not found"), call. = FALSE)
  }

  embed <- Seurat::Embeddings(obj, reduction = reduction)
  metadata <- obj@meta.data
  red_lab <- if (tolower(reduction) == "tsne") "t-SNE" else toupper(reduction)

  plot_data <- data.frame(
    x = embed[, 1],
    y = embed[, 2],
    confidence = metadata[[confidence_col]]
  )

  plot_data <- plot_data[order(plot_data$confidence, na.last = FALSE), , drop = FALSE]
  p_out__ <- ggplot2::ggplot(plot_data, ggplot2::aes(x = x, y = y, color = confidence)) +
    ggplot2::geom_point(size = pt.size, alpha = 0.9, shape = 16, stroke = 0) +
    # Confidence is a 0-1 score with no neutral midpoint: one-sided sequential
    # ramp, as for every other score in the package.
    ggplot2::scale_color_gradientn(colours = .insitu_ramp(), na.value = "grey88",
                                   name = "Confidence") +
    ggplot2::guides(colour = .colourbar()) +
    .theme_embedding() +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = sprintf("Velocity confidence on the %s", red_lab),
      subtitle = .count_label(nrow(plot_data), .obs_unit(obj)),
      x = paste(red_lab, "1"),
      y = paste(red_lab, "2")
    )
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 6.6, height = 5.8)
  p_out__
}

#' Plot Gene Phase Portrait
#'
#' Phase portrait showing relationship between spliced and unspliced counts
#' for a specific gene, colored by latent time or velocity magnitude.
#'
#' @param obj A Seurat object with spliced/unspliced assays
#' @param gene Gene name to plot
#' @param velocity_result Optional AnnData object from scVelo
#' @param color_by "latent_time" or "velocity_magnitude"
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#' @export
#' @examples
#' \dontrun{
#' plot_st_gene_phase(obj, gene = "GENE1")
#' }
plot_st_gene_phase <- function(obj, gene, velocity_result = NULL,
                                color_by = "latent_time",
                        save_path = NULL) {
  .validate_seurat(obj)

  # A phase portrait is only meaningful with measured spliced/unspliced counts;
  # never synthesise an unspliced layer.
  if (!all(c("spliced", "unspliced") %in% names(obj@assays))) {
    stop("plot_st_gene_phase() requires 'spliced' and 'unspliced' assays ",
         "(from velocyto or kallisto|bustools).",
         call. = FALSE)
  }
  spliced <- as.numeric(Seurat::GetAssayData(obj, assay = "spliced", layer = "counts")[gene, ])
  unspliced <- as.numeric(Seurat::GetAssayData(obj, assay = "unspliced", layer = "counts")[gene, ])

  # Get color variable
  if (color_by == "latent_time" && "latent_time" %in% colnames(obj@meta.data)) {
    color_var <- obj@meta.data$latent_time
  } else if (color_by == "velocity_magnitude" && "velocity_length" %in% colnames(obj@meta.data)) {
    color_var <- obj@meta.data$velocity_length
  } else {
    color_var <- NULL
  }

  plot_data <- data.frame(
    spliced = spliced,
    unspliced = unspliced,
    color = color_var
  )

  if (is.null(color_var)) {
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = spliced, y = unspliced)) +
      ggplot2::geom_point(size = 1.6, alpha = 0.6, colour = "#4C72B0",
                          shape = 16, stroke = 0)
  } else {
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = spliced, y = unspliced, color = color)) +
      ggplot2::geom_point(size = 1.6, alpha = 0.7, shape = 16, stroke = 0) +
      # latent time / velocity length are one-sided: sequential, not diverging
      ggplot2::scale_color_gradientn(colours = .pseudotime_ramp()) +
      ggplot2::guides(colour = .colourbar())
  }

  p <- p +
    ggplot2::geom_smooth(method = "loess", color = "grey20", linewidth = 0.7,
                         fill = NA, se = FALSE) +
    theme_spaomni() +
    # Counts reach five figures for abundant genes, where an unseparated
    # "12000" has to be read digit by digit.
    ggplot2::scale_x_continuous(labels = scales::label_comma()) +
    ggplot2::scale_y_continuous(labels = scales::label_comma()) +
    ggplot2::labs(
      title = sprintf("Phase portrait of %s", gene),
      subtitle = .count_label(nrow(plot_data), .obs_unit(obj)),
      x = "Spliced counts",
      y = "Unspliced counts",
      color = .pretty_label(color_by)
    )

  p <- .save_plot_if_requested(p, save_path, width = 6.4, height = 5.2)
  p
}

#' Heatmap of Velocity Genes Ordered by Latent Time
#'
#' Show expression patterns of high-velocity genes ordered by latent time,
#' revealing temporal gene regulation dynamics.
#'
#' @param obj A Seurat object with velocity analysis results
#' @param velocity_result Optional AnnData object from scVelo
#' @param top_n Number of top velocity genes to display
#' @param assay Assay to use for expression data
#' @param n_bins Number of latent time bins for aggregation
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return pheatmap object
#' @export
#' @examples
#' \dontrun{
#' plot_st_velocity_heatmap(obj, top_n = 50)
#' }
plot_st_velocity_heatmap <- function(obj, velocity_result = NULL, top_n = 50,
                                      assay = NULL, n_bins = 20,
                        save_path = NULL) {
  .check_package("pheatmap")
  .validate_seurat(obj)

  # Get velocity genes
  vel_genes <- st_velocity_genes(obj, top_n = top_n)

  if (is.null(vel_genes) || length(vel_genes) == 0L) {
    stop("No velocity genes could be extracted; st_run_scvelo() has not been ",
         "run on this object. It requires measured 'spliced' and 'unspliced' ",
         "assays.", call. = FALSE)
  }

  if (!"latent_time" %in% colnames(obj@meta.data)) {
    stop("No 'latent_time' column in the metadata. It is written by ",
         "st_run_scvelo(mode = \"dynamical\"), which requires measured ",
         "'spliced' and 'unspliced' assays.", call. = FALSE)
  }

  # Get expression data
  assay <- .velocity_assay(obj, assay = assay, layer = "data")
  expr_data <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
  genes_present <- vel_genes[vel_genes %in% rownames(expr_data)]

  if (length(genes_present) == 0) {
    stop("None of the velocity genes found in expression data", call. = FALSE)
  }

  expr_matrix <- as.matrix(expr_data[genes_present, ])
  latent_time <- obj@meta.data$latent_time

  # Order cells by latent time
  cell_order <- order(latent_time, na.last = NA)
  expr_matrix <- expr_matrix[, cell_order]
  latent_time_sorted <- latent_time[cell_order]

  # Bin latent time
  bins <- cut(latent_time_sorted, breaks = n_bins, labels = FALSE)

  # Aggregate by bin
  heatmap_data <- data.frame(
    gene = rep(rownames(expr_matrix), n_bins),
    bin = rep(seq_len(n_bins), each = nrow(expr_matrix)),
    expr = NA
  )

  for (i in seq_len(nrow(expr_matrix))) {
    for (b in seq_len(n_bins)) {
      mask <- bins == b
      if (sum(mask, na.rm = TRUE) > 0) {
        heatmap_data$expr[(i - 1) * n_bins + b] <- mean(expr_matrix[i, mask], na.rm = TRUE)
      }
    }
  }

  heatmap_wide <- reshape2::acast(heatmap_data, gene ~ bin, value.var = "expr")

  # Scale rows
  heatmap_wide_scaled <- t(scale(t(heatmap_wide)))

  heatmap_wide_scaled[is.na(heatmap_wide_scaled)] <- 0
  n_g <- nrow(heatmap_wide_scaled)
  p_out__ <- pheatmap::pheatmap(
    heatmap_wide_scaled,
    main = sprintf("Velocity genes along latent time\n%d genes, %d bins; row z-score capped at \u00b12",
                   n_g, n_bins),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_colnames = FALSE,
    border_color = NA,
    cellwidth = 12, cellheight = 10,
    treeheight_row = 25,
    fontsize = 9, fontsize_row = 8,
    color = .div_ramp(100),
    breaks = seq(-2, 2, length.out = 101),
    legend_breaks = -2:2,
    silent = TRUE
  )
  p_out__ <- .save_plot_if_requested(
    p_out__, save_path,
    width = max(n_bins * 12 / 72, 3.4) + .text_width_in(rownames(heatmap_wide_scaled), 8) + 2.4,
    height = n_g * 10 / 72 + 1.9)
  p_out__

}

#' Resolve assay for velocity analysis on spatial objects
#' @keywords internal
.velocity_assay <- function(obj, assay = NULL, layer = "counts") {
  if (!is.null(assay)) {
    if (!(assay %in% names(obj@assays))) {
      stop("Assay '", assay, "' not found in object.", call. = FALSE)
    }
    return(assay)
  }

  candidates <- unique(c(
    Seurat::DefaultAssay(obj),
    "Spatial",
    "SCT",
    "RNA",
    names(obj@assays)
  ))
  candidates <- candidates[candidates %in% names(obj@assays)]

  # Velocity is a ratio of unspliced to spliced COUNTS.  SCTransform's counts
  # layer holds expected counts at median depth, not observed UMIs, so when a
  # count layer is what we are after any SCT assay is demoted behind the raw
  # ones -- even if it is the active assay after st_normalize(method = "SCT").
  if (identical(layer, "counts")) {
    is_sct <- vapply(candidates,
                     function(a) inherits(obj@assays[[a]], "SCTAssay"),
                     logical(1))
    candidates <- c(candidates[!is_sct], candidates[is_sct])
  }

  for (candidate in candidates) {
    ok <- tryCatch({
      mat <- Seurat::GetAssayData(obj, assay = candidate, layer = layer)
      nrow(mat) > 0L && ncol(mat) > 0L
    }, error = function(e) {
      tryCatch({
        mat <- Seurat::GetAssayData(obj, assay = candidate, slot = layer)
        nrow(mat) > 0L && ncol(mat) > 0L
      }, error = function(e2) {
        FALSE
      })
    })
    if (isTRUE(ok)) {
      return(candidate)
    }
  }

  stop(
    "No assay with layer '", layer, "' found. Available assays: ",
    paste(names(obj@assays), collapse = ", "),
    call. = FALSE
  )
}
