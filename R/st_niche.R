#' Spatial Niche Analysis Module for SpaOmni
#'
#' Functions for defining, characterizing, and visualizing spatial niches in
#' spatial transcriptomics data. Niches are identified with multi-scale graph
#' diffusion (MSGD) of cell-type composition and transcriptional programs.
#'
#' @importFrom Seurat FindAllMarkers FindMarkers Idents DefaultAssay GetAssayData
#' @importFrom dplyr %>% arrange group_by summarise top_n ungroup
#' @importFrom Matrix colSums rowSums rowMeans Diagonal sparseMatrix t
#' @importFrom igraph graph_from_adjacency_matrix cluster_leiden
#' @importFrom stats dist hclust cutree kmeans prcomp var median quantile
#' @importFrom ggplot2 ggplot geom_point geom_tile facet_wrap theme_void theme element_text
#' @importFrom patchwork wrap_plots
#' @importFrom data.table as.data.table
#' @name st_niche
#' @keywords internal
NULL

#' Define Spatial Niches (Multi-Scale Graph Diffusion)
#'
#' Defines spatial niches using the Multi-Scale Graph-Diffusion (MSGD) algorithm.
#' Cell-type composition and a transcriptional-program embedding are diffused
#' over the spatial kNN graph at multiple scales, fused, clustered, and written
#' to metadata together with soft-membership confidence and interface scores.
#'
#' @param obj A Seurat object with spatial coordinates
#' @param group_by Character, metadata column for cell type classification
#' @param k Integer, number of nearest neighbors for the spatial kNN graph (default: 15)
#' @param n_niches Integer or NULL, number of niches; if NULL, auto-detected (default: NULL)
#' @param method Character, clustering method: "kmeans" or "leiden"
#' @param resolution Numeric, resolution for Leiden clustering (default: 0.5)
#' @param scales Integer vector, diffusion step counts (default: c(1, 3, 6))
#' @param alpha Numeric in (0, 1], lazy random-walk diffusion rate (default: 0.5)
#' @param comp_weight Numeric in [0, 1], weight of composition vs transcription (default: 0.5)
#' @param use_expression Logical, include the transcriptional channel (default: TRUE)
#' @param composition Matrix or NULL, optional cells x cell-type proportion matrix
#' @param n_programs Integer, PCA dimensions for the transcriptional channel (default: 20)
#' @param reduce_dims Integer or NULL, PCA dimensions before clustering (default: 30)
#' @param assay Character or NULL, assay for the transcriptional channel
#' @param soft_bandwidth Character. Softmax bandwidth for the
#'   \code{niche_confidence} / \code{niche_interface} columns. \code{"local"}
#'   (default) scales each cell by its own nearest-centre distance;
#'   \code{"global"} reproduces the pre-1.0.1 single median bandwidth, which
#'   saturates to near-uniform membership on high-dimensional embeddings.
#' @param seed Integer, random seed (default: 42)
#'
#' @return Seurat object with niche labels stored in metadata:
#' - spatial_niche: discrete niche assignment
#' - niche_confidence: max soft-membership probability
#' - niche_interface: membership entropy (high = transition zone)
#' The fused embedding is stored in \code{obj@misc$msgd_embedding}.
#'
#' @details
#' MSGD builds a spatial kNN graph, diffuses composition and expression features
#' at multiple scales, fuses the channels, and clusters the resulting embedding.
#' High \code{niche_interface} values highlight boundaries between niches.
#'
#' @examples
#' \dontrun{
#' st_obj <- st_define_niche(st_obj, group_by = "cell_type", k = 15,
#'                           scales = c(1, 3, 6), comp_weight = 0.5)
#' table(st_obj$spatial_niche)
#' }
#'
#' @export
st_define_niche <- function(obj,
                           group_by = "cell_type",
                           k = 15,
                           n_niches = NULL,
                           method = c("kmeans", "leiden"),
                           resolution = 0.5,
                           scales = c(1, 3, 6),
                           alpha = 0.5,
                           comp_weight = 0.5,
                           use_expression = TRUE,
                           composition = NULL,
                           n_programs = 20,
                           reduce_dims = 30,
                           assay = NULL,
                           soft_bandwidth = c("local", "global"),
                           seed = 42) {

  method <- match.arg(method)
  soft_bandwidth <- match.arg(soft_bandwidth)

  .validate_seurat(obj)
  .check_package("Matrix")
  .check_package("FNN")
  .set_seed(seed)
  .msg("Defining spatial niches (MSGD: multi-scale graph diffusion)...")

  # Spatial coordinates + diffusion operator P = D^{-1} A
  coords <- as.matrix(.get_spatial_coords(obj)[, c("x", "y")])
  n_cells <- nrow(coords)
  .msg(paste("Building spatial kNN graph with k =", k))
  P <- .niche_diffusion_operator(coords, k = k)

  # Channel 1: cell-type composition (or supplied deconvolution proportions)
  if (!is.null(composition)) {
    if (nrow(composition) != n_cells) {
      stop("`composition` must have one row per cell (n = ", n_cells, ")", call. = FALSE)
    }
    C <- as.matrix(composition)
  } else {
    if (!group_by %in% colnames(obj@meta.data)) {
      stop(paste("Column", group_by, "not found in metadata"), call. = FALSE)
    }
    C <- .niche_onehot(obj@meta.data[[group_by]])
  }

  # Channel 2: continuous transcriptional-program embedding
  T_mat <- if (use_expression) .niche_program_embedding(obj, assay = assay,
                                                        n_programs = n_programs) else NULL

  # Multi-scale graph diffusion of each channel
  .msg("Diffusing channels over scales: ", paste(scales, collapse = ", "))
  C_ms <- .niche_multiscale(P, C, scales, alpha = alpha)
  T_ms <- if (!is.null(T_mat)) .niche_multiscale(P, T_mat, scales, alpha = alpha) else NULL

  # Fuse channels and optionally compress
  emb <- .niche_fuse(C_ms, T_ms, comp_weight = comp_weight)
  if (!is.null(reduce_dims) && reduce_dims < ncol(emb)) {
    emb <- stats::prcomp(emb, center = TRUE, scale. = FALSE, rank. = reduce_dims)$x
  }

  # Cluster into niches
  .msg(paste("Clustering niches with method =", method))
  if (method == "kmeans") {
    if (is.null(n_niches)) {
      n_niches <- .auto_detect_niches(emb)
      .msg(paste("Auto-detected", n_niches, "niches"))
    }
    km <- stats::kmeans(emb, centers = n_niches, nstart = 10, iter.max = 50)
    niche_labels <- km$cluster
    centers <- km$centers
  } else {
    niche_labels <- .niche_cluster_leiden(emb, k = k, resolution = resolution)
    centers <- .niche_centroids(emb, niche_labels)
  }

  # Soft membership + interface (transition-zone) score
  soft <- .niche_soft_membership(emb, centers, bandwidth = soft_bandwidth)

  obj$spatial_niche    <- paste0("Niche_", niche_labels)
  obj$niche_confidence <- soft$confidence
  obj$niche_interface  <- soft$entropy
  obj@misc$msgd_embedding <- emb

  .msg(paste("Identified", length(unique(niche_labels)), "niches"))
  return(obj)
}


#' Find Niche RNA Markers
#'
#' Identifies RNA marker genes for each spatial niche using differential
#' expression testing between niches.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param assay Character or NULL, assay for differential expression
#' @param test Character, statistical test: "wilcox", "t", "bimod", etc.
#' @param top_n Integer or NULL. Number of top markers per niche to return.
#'   \code{NULL} (or \code{Inf}) returns the whole tested table, which is what
#'   \code{\link{plot_st_niche_rna_volcano}} needs.
#' @param only_pos Logical. Keep only genes enriched in the niche (default
#'   \code{TRUE}). Set \code{FALSE} for a two-sided table.
#' @param logfc_threshold Numeric. Minimum absolute log2 fold change tested
#'   (default 0.25). Use 0 to test every gene.
#' @param min_pct Numeric. Minimum detection rate in either group (default 0.1).
#' @param return_thresh Numeric. Genes with a raw p-value above this are not
#'   returned at all (Seurat's \code{return.thresh}, default 0.01). Set to 1 to
#'   keep the non-significant genes, which a volcano plot needs -- otherwise its
#'   grey cloud is truncated and the figure overstates how much is significant.
#'
#' @return Data frame of niche RNA marker genes
#'
#' @details
#' Uses \code{Seurat::FindAllMarkers()} with \code{group.by = niche_col}.
#' Results include standard Seurat DE columns such as \code{gene}, \code{cluster},
#' \code{avg_log2FC}, and \code{p_val_adj}.
#'
#' The defaults return a marker table: one-sided and pre-filtered. A volcano
#' plot needs the opposite -- every gene, both directions, no fold-change floor.
#'
#' @examples
#' \dontrun{
#' markers <- st_niche_markers(st_obj, niche_col = "spatial_niche")
#' head(markers)
#'
#' # Full two-sided table for a volcano plot
#' de <- st_niche_markers(st_obj, top_n = NULL, only_pos = FALSE,
#'                        logfc_threshold = 0, min_pct = 0.01)
#' }
#'
#' @export
st_niche_markers <- function(obj,
                            niche_col = "spatial_niche",
                            assay = NULL,
                            test = "wilcox",
                            top_n = 10,
                            only_pos = TRUE,
                            logfc_threshold = 0.25,
                            min_pct = 0.1,
                            return_thresh = 0.01) {

  .validate_seurat(obj)

  if (!niche_col %in% colnames(obj@meta.data)) {
    stop(paste("Column", niche_col, "not found in metadata"))
  }

  .msg("Finding niche RNA markers...")

  assay_use <- if (!is.null(assay)) assay else Seurat::DefaultAssay(obj)
  if (!is.null(assay)) {
    # `DefaultAssay<-` is a different object from `DefaultAssay` and is not in
    # the package's importFrom list, so the unqualified replacement form only
    # resolved when the caller happened to have Seurat attached.
    Seurat::DefaultAssay(obj) <- assay
  }

  .warn_sct_de(obj, assay_use, "st_niche_markers")

  markers <- Seurat::FindAllMarkers(
    obj,
    assay = assay_use,
    group.by = niche_col,
    test.use = test,
    only.pos = only_pos,
    min.pct = min_pct,
    logfc.threshold = logfc_threshold,
    return.thresh = return_thresh,
    verbose = FALSE
  )

  if (nrow(markers) == 0) {
    warning("No niche markers found", call. = FALSE)
    return(data.frame())
  }

  # Seurat v5 returns 'group' instead of 'cluster'
  if ("group" %in% colnames(markers) && !"cluster" %in% colnames(markers)) {
    markers$cluster <- markers$group
  }

  # top_n = NULL/Inf means "the whole tested table", which is what a volcano
  # needs; dplyr::top_n() would otherwise silently truncate it.
  if (is.null(top_n) || !is.finite(top_n)) {
    .msg("Found ", nrow(markers), " total markers")
    return(as.data.frame(markers[order(markers$cluster, -markers$avg_log2FC), ,
                                 drop = FALSE]))
  }

  markers_top <- markers %>%
    dplyr::group_by(cluster) %>%
    dplyr::top_n(n = top_n, wt = avg_log2FC) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(cluster, dplyr::desc(avg_log2FC))

  .msg("Found ", nrow(markers), " total markers")

  as.data.frame(markers_top)
}


#' Pathway / Signature Analysis per Niche
#'
#' Compute pathway/signature enrichment scores for each niche. If a list of gene
#' sets is supplied (or GSVA is installed with such sets) GSVA is used; otherwise
#' a dependency-light, always-runnable approach is taken: niche transcriptional
#' signatures are derived from niche markers and scored as the mean z-scored
#' expression of each signature across the cells of every niche.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param pathway_db Character, scoring backend: "GSVA" (used only if installed) or "GO"/
#'   "KEGG" (kept for interface compatibility; both fall back to signature
#'   scoring when the corresponding databases are unavailable).
#' @param species Character, species for pathway annotation: "human" or "mouse"
#' @param gene_sets List or NULL, named list of gene sets; if NULL, niche-marker signatures are used
#' @param top_n Integer, number of top markers per niche when deriving signatures (default: 25)
#' @param per_cell Logical. Score every cell individually and average the
#'   scores per niche, instead of scoring the per-niche pseudobulk profile.
#'   Only useful if the per-cell score distribution matters; see Details.
#'
#' @return Matrix of pathway or signature scores with niches as columns
#'
#' @details
#' When GSVA is installed and \code{pathway_db = "GSVA"}, gene-set scores are
#' computed with \code{GSVA::gsva()}. Otherwise, mean z-scored expression of
#' niche-marker signatures is used as a lightweight fallback.
#'
#' Scoring is done on the pseudobulk profile of each niche. The function only
#' ever returns per-niche means, and GSVA on 30,000 individual spots takes
#' hours and a 4+ GB dense matrix to produce a number that is then averaged
#' away. \code{per_cell = TRUE} restores the old behaviour for small objects.
#'
#' @examples
#' \dontrun{
#' pathway_scores <- st_niche_pathway(st_obj, niche_col = "spatial_niche")
#' head(pathway_scores)
#' }
#' @export
st_niche_pathway <- function(obj,
                            niche_col = "spatial_niche",
                            pathway_db = c("GSVA", "GO", "KEGG"),
                            species = "human",
                            gene_sets = NULL,
                            top_n = 25,
                            per_cell = FALSE) {

  pathway_db <- match.arg(pathway_db)
  .validate_seurat(obj)

  if (!niche_col %in% colnames(obj@meta.data)) {
    stop(paste("Column", niche_col, "not found in metadata"), call. = FALSE)
  }
  .msg(paste("Computing", pathway_db, "pathway/signature scores per niche..."))

  expr_mat <- GetAssayData(obj, layer = "data")
  niche_ids <- obj@meta.data[[niche_col]]
  niches <- .sort_cluster_levels(niche_ids)

  # Build gene sets: supplied, else niche-marker signatures
  if (is.null(gene_sets)) {
    markers <- tryCatch(
      st_niche_markers(obj, niche_col = niche_col, top_n = top_n),
      error = function(e) NULL)
    if (is.null(markers) || nrow(markers) == 0) {
      stop("Could not derive niche signatures; please supply `gene_sets`.", call. = FALSE)
    }
    gene_sets <- split(as.character(markers$gene), markers$cluster)
    names(gene_sets) <- paste0("Sig_", names(gene_sets))
  }
  gene_sets <- lapply(gene_sets, function(g) intersect(g, rownames(expr_mat)))
  gene_sets <- gene_sets[vapply(gene_sets, length, integer(1)) >= 3]
  if (length(gene_sets) == 0) {
    stop("No gene set has >= 3 genes present in the data.", call. = FALSE)
  }

  use_gsva <- (pathway_db == "GSVA") && requireNamespace("GSVA", quietly = TRUE)

  if (use_gsva) {
    if (per_cell) {
      scores <- .run_gsva(as.matrix(expr_mat), gene_sets,
                          method = "gsva", verbose = FALSE)
      pathway_by_niche <- sapply(niches, function(nv) {
        rowMeans(scores[, niche_ids == nv, drop = FALSE])
      })
    } else {
      # Pseudobulk first: GSVA's per-sample cost is what made this function
      # take hours on a full section, and its rank statistic is more stable on
      # an averaged profile than on a single sparse spot.
      pseudobulk <- vapply(niches, function(nv) {
        Matrix::rowMeans(expr_mat[, niche_ids == nv, drop = FALSE])
      }, numeric(nrow(expr_mat)))
      colnames(pseudobulk) <- niches
      if (ncol(pseudobulk) < 3L) {
        stop("GSVA needs at least 3 niches to rank pathways against each ",
             "other; found ", ncol(pseudobulk),
             ". Use per_cell = TRUE or pathway_db = \"GO\".", call. = FALSE)
      }
      .msg("Scoring ", length(gene_sets), " gene sets on the pseudobulk ",
           "profile of ", ncol(pseudobulk), " niches")
      pathway_by_niche <- .run_gsva(pseudobulk, gene_sets,
                                    method = "gsva", verbose = FALSE)
    }
  } else {
    if (pathway_db == "GSVA") {
      .msg("warn", "GSVA not installed - using mean signature scoring")
    }
    # Only genes that appear in a gene set need scaling. Scaling the whole
    # assay built a dense genes-by-cells copy (>4 GB on a full section) to
    # score a few hundred signature genes.
    genes_use <- unique(unlist(gene_sets, use.names = FALSE))
    scaled <- t(scale(t(as.matrix(expr_mat[genes_use, , drop = FALSE]))))
    scaled[is.na(scaled)] <- 0
    pathway_by_niche <- vapply(niches, function(nv) {
      cells <- which(niche_ids == nv)
      vapply(gene_sets, function(g) mean(scaled[g, cells, drop = FALSE]),
             numeric(1))
    }, numeric(length(gene_sets)))
  }

  pathway_by_niche <- as.matrix(pathway_by_niche)
  colnames(pathway_by_niche) <- niches
  .msg(paste("Computed", nrow(pathway_by_niche), "pathway/signature scores"))
  return(pathway_by_niche)
}


#' Cell-Cell Interaction Analysis per Niche
#'
#' Scores ligand-receptor interactions between spatial niches using a simple
#' co-expression model or CellChat when available.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param method Character, interaction method: "CellChat" or "simple"
#' @param group_by Character, metadata column for cell type classification
#'
#' @return Data frame of niche-level ligand-receptor interaction scores
#'
#' @details
#' The simple method scores each ligand-receptor pair as the product of mean
#' ligand expression in the source niche and mean receptor expression in the
#' target niche. CellChat is used when installed; otherwise the simple method
#' is applied automatically.
#'
#' @examples
#' \dontrun{
#' niche_interactions <- st_niche_interaction(st_obj, method = "simple",
#'                                            group_by = "cell_type")
#' head(niche_interactions)
#' }
#' @export
st_niche_interaction <- function(obj,
                               niche_col = "spatial_niche",
                               method = c("CellChat", "simple"),
                               group_by = "cell_type") {

  method <- match.arg(method)

  .validate_seurat(obj)

  .msg(paste("Computing niche interactions using", method, "..."))

  if (method == "CellChat" && requireNamespace("CellChat", quietly = TRUE)) {
    interaction_result <- .run_cellchat_niche(obj, niche_col, group_by)
    attr(interaction_result, "method") <- "CellChat"
  } else {
    if (method == "CellChat") {
      warning("method = 'CellChat' was requested but the CellChat package is not ",
              "installed; niche interactions were scored with the simple ",
              "ligand-receptor co-expression method over a small built-in LR list. ",
              "These are NOT CellChat inferences. Install CellChat, or call with ",
              "method = 'simple' explicitly. See attr(result, 'method').",
              call. = FALSE)
      .msg("warn", "CellChat not installed - falling back to simple LR scoring")
    }
    # Simple ligand-receptor co-expression scoring between niches
    interaction_result <- .compute_simple_interactions(obj, niche_col, group_by)
    attr(interaction_result, "method") <-
      if (method == "CellChat") "simple_lr_fallback" else "simple_lr"
  }

  .msg("Cell interaction analysis complete")

  return(interaction_result)
}


#' Compute Niche Similarity
#'
#' Calculates pairwise similarity between niches based on cell-type composition.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param group_by Character, metadata column for cell type classification
#'
#' @return Symmetric similarity matrix between niches
#'
#' @details
#' For each niche, cell-type proportions are computed and pairwise Jaccard
#' similarity is returned as a symmetric matrix with niche labels as
#' row and column names.
#'
#' @examples
#' \dontrun{
#' niche_sim <- st_niche_similarity(st_obj, group_by = "cell_type")
#' niche_sim
#' }
#' @export
st_niche_similarity <- function(obj,
                              niche_col = "spatial_niche",
                              group_by = "cell_type") {

  .validate_seurat(obj)

  .msg("Computing niche similarity matrix...")

  niches <- unique(obj@meta.data[[niche_col]])
  n_niches <- length(niches)

  # Get composition matrix for each niche
  composition_list <- list()

  for (niche in niches) {
    niche_cells <- which(obj@meta.data[[niche_col]] == niche)
    cell_types_in_niche <- obj@meta.data[[group_by]][niche_cells]

    composition <- table(cell_types_in_niche)
    composition <- composition / sum(composition)  # Normalize

    composition_list[[niche]] <- composition
  }

  # Compute pairwise Jaccard similarity
  similarity_matrix <- matrix(0, nrow = n_niches, ncol = n_niches)
  rownames(similarity_matrix) <- colnames(similarity_matrix) <- niches

  for (i in seq_len(n_niches)) {
    for (j in seq_len(n_niches)) {
      comp_i <- composition_list[[i]]
      comp_j <- composition_list[[j]]

      # Get all cell types
      all_types <- union(names(comp_i), names(comp_j))

      # Pad with zeros
      comp_i_full <- comp_i[all_types]
      comp_j_full <- comp_j[all_types]
      comp_i_full[is.na(comp_i_full)] <- 0
      comp_j_full[is.na(comp_j_full)] <- 0

      # Jaccard similarity
      intersection <- sum(pmin(comp_i_full, comp_j_full))
      union_val <- sum(pmax(comp_i_full, comp_j_full))
      similarity_matrix[i, j] <- intersection / union_val
    }
  }

  .msg("Niche similarity matrix computed")

  return(similarity_matrix)
}


#' Plot Spatial Niche Distribution
#'
#' Visualize spatial niches on tissue coordinates. When Seurat spatial images are
#' available (e.g. Visium), overlays niche-colored spots on the H&E image via
#' \code{SpatialDimPlot}; otherwise falls back to an x/y scatter plot.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param pt.size Point size (or \code{pt.size.factor} for \code{SpatialDimPlot})
#' @param label Logical. Whether to draw niche labels on spots. Default
#'   \code{FALSE}; niches are shown in the side legend only.
#' @param image.alpha Numeric. H&E image transparency for \code{SpatialDimPlot}
#'   (0–1). Default: 1.
#' @param colors Character vector or NULL. Discrete colors for niches.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_spatial(st_obj)
#' print(p)
#' plot_st_niche_spatial(st_obj, label = FALSE, image.alpha = 1,
#'                       save_path = "out/plot_st_niche_spatial.png")
#' }
#' @export
plot_st_niche_spatial <- function(obj,
                                 niche_col = "spatial_niche",
                                 pt.size = NULL,
                                 label = FALSE,
                                 image.alpha = 1,
                                 colors = NULL,
                                 save_path = NULL) {

  .validate_seurat(obj)
  user_pt_size <- pt.size
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_niche_spatial")

  if (!(niche_col %in% colnames(obj@meta.data))) {
    stop("Column '", niche_col, "' not found in metadata", call. = FALSE)
  }

  colors <- .resolve_spaomni_colors(obj, niche_col, colors)

  if (length(Seurat::Images(obj)) > 0) {
    spatial_args <- list(
      object         = obj,
      group.by       = niche_col,
      cols           = colors,
      pt.size.factor = pt.size,
      label          = label,
      image.alpha    = image.alpha
    )

    p <- tryCatch(
      {
        do.call(Seurat::SpatialDimPlot, spatial_args) +
          ggplot2::labs(
            title    = "Spatial niche distribution",
            subtitle = local({
              k <- length(unique(obj@meta.data[[niche_col]]))
              sprintf("%d %s across %s", k, .plural("niche", k),
                      .count_label(ncol(obj), .obs_unit(obj)))
            }),
            fill     = "Niche"
          ) +
          ggplot2::theme(
            legend.position = "right"
          )
      },
      error = function(e) NULL
    )

    if (!is.null(p)) {
      xy <- tryCatch(.get_spatial_coords(obj), error = function(e) NULL)
      leg <- .legend_width_in(names(colors), title = "Niche")
      cv <- if (!is.null(xy) && nrow(xy) > 1L) {
        .spatial_canvas(xy[[1]], xy[[2]], legend_in = leg)
      } else {
        c(width = 5.6 + leg, height = 6)
      }
      p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                                   height = cv[["height"]])
      return(p)
    }
  }

  coords <- .get_spatial_coords(obj)
  niche <- as.character(obj@meta.data[[niche_col]])
  keep <- !is.na(niche)
  plot_data <- data.frame(
    x     = coords$x[keep],
    y     = coords$y[keep],
    niche = factor(niche[keep], levels = names(colors))
  )
  plot_data$niche <- droplevels(plot_data$niche)

  # Canvas from the section's own aspect ratio plus the legend it carries; the
  # dots are sized to the tissue (one mean spot spacing) unless the caller set
  # pt.size, so the bare scatter tiles the section instead of reading as dust.
  n_lv <- nlevels(plot_data$niche)
  leg_in <- .legend_width_in(levels(plot_data$niche), ncol = .legend_ncol(n_lv),
                             title = "Niche")
  cv <- .spatial_canvas(plot_data$x, plot_data$y, legend_in = leg_in)
  pt.size <- if (is.null(user_pt_size)) {
    .auto_pt_size_xy(plot_data$x, plot_data$y,
                     width_in = cv[["width"]] - leg_in - 0.35)
  } else {
    .resolve_pt_size(user_pt_size, nrow(plot_data))
  }
  # Rare niches last, so a small niche is not buried under the large ones.
  ord <- order(match(plot_data$niche,
                     names(sort(table(plot_data$niche), decreasing = TRUE))))
  plot_data <- plot_data[ord, , drop = FALSE]

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$x, y = .data$y,
                                    colour = .data$niche)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.95),
      nrow(plot_data)) +
    ggplot2::scale_colour_manual(values = colors, name = "Niche", drop = TRUE) +
    # The plotted points are sub-pixel at 29k spots; the legend keys have to be
    # sized independently or the reader cannot match a colour to a niche.
    ggplot2::guides(colour = .discrete_legend(n_lv)) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    theme_spaomni_spatial() +
    ggplot2::labs(
      title    = "Spatial niche distribution",
      subtitle = sprintf("%d %s across %s", n_lv, .plural("niche", n_lv),
                         .count_label(nrow(plot_data), .obs_unit(obj))),
      x = NULL, y = NULL)

  if (isTRUE(label)) {
    p <- .add_group_labels(p, plot_data, "x", "y", "niche", size = 3)
  }

  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}


#' Compare Niches with Spatial Domains
#'
#' Side-by-side comparison of spatial niches and domains with confusion matrix.
#'
#' @param obj A Seurat object with spatial_niche and spatial_domain metadata
#' @param niche_col Character, metadata column for niche labels
#' @param domain_col Character, metadata column for spatial domain labels
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A patchwork object combining spatial niche/domain maps and overlap heatmap
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_domain_compare(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_domain_compare <- function(obj,
                                        niche_col = "spatial_niche",
                                        domain_col = "spatial_domain",
                        save_path = NULL) {

  .validate_seurat(obj)
  .check_package("patchwork")

  if (!domain_col %in% colnames(obj@meta.data)) {
    stop(paste("Column", domain_col, "not found in metadata"))
  }

  coords <- .get_spatial_coords(obj)

  # Domain and niche ids are stored as character, so table() and the discrete
  # scales order them lexicographically -- 1, 10, 11, ..., 2, 20 -- and print the
  # raw id, which on the heatmap axis reads nothing like the "D7"/"N3" used by
  # every other module-04/06 figure. Relabel both through the shared helpers so
  # the order is numeric and one domain has one name across the report.
  dom_prep <- .prepare_domain_d_labels(obj@meta.data[[domain_col]])

  niche_raw <- as.character(obj@meta.data[[niche_col]])
  # Same colours as every other niche figure: resolved on the niche column of
  # the object, then carried over to the short "N1".."Nn" labels.
  niche_full_cols <- .resolve_spaomni_colors(obj, niche_col)
  niche_levels <- names(niche_full_cols)
  niche_lab <- .short_node_labels(niche_levels, "N")
  niches <- factor(niche_lab[match(niche_raw, niche_levels)], levels = niche_lab)
  niche_cols <- stats::setNames(unname(niche_full_cols), niche_lab)

  x <- coords[, 1]
  y <- coords[, 2]
  n_dom <- length(dom_prep$levels)
  n_niche <- length(niche_lab)

  # Two maps side by side, each at the section's own aspect ratio, with the
  # niche-domain overlap heatmap underneath on near-square tiles.
  map_w <- 4.6
  dx <- diff(range(x, na.rm = TRUE)); dy <- diff(range(y, na.rm = TRUE))
  asp <- if (is.finite(dx) && is.finite(dy) && dx > 0 && dy > 0) dy / dx else 1
  map_h <- min(max(map_w * asp, 2.4), 6)
  if (map_w * asp > 6) map_w <- 6 / asp
  leg_n <- .legend_width_in(niche_lab, ncol = .legend_ncol(n_niche), title = "Niche")
  leg_d <- .legend_width_in(levels(dom_prep$labels), ncol = .legend_ncol(n_dom),
                            title = "Domain")
  pt_size <- .auto_pt_size_xy(x, y, width_in = map_w)

  map_panel <- function(lab, cols, title, legend_title) {
    df <- data.frame(x = x, y = y, label = lab)
    df <- df[!is.na(df$label), , drop = FALSE]
    n_k <- length(cols)
    ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                     colour = .data$label)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = pt_size, shape = 16, stroke = 0, alpha = 0.95),
        nrow(df)) +
      ggplot2::scale_colour_manual(values = cols, name = legend_title) +
      ggplot2::guides(colour = .discrete_legend(n_k)) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      theme_spaomni_spatial() +
      ggplot2::labs(title = title, x = NULL, y = NULL)
  }

  p_niche <- map_panel(niches, niche_cols, "Spatial niches", "Niche")
  p_domain <- map_panel(dom_prep$labels, dom_prep$colors, "Spatial domains",
                        "Domain")

  # Confusion matrix as a ggplot tile heatmap (composes with patchwork)
  confusion_mat <- table(niches, dom_prep$labels)
  confusion_norm <- confusion_mat / rowSums(confusion_mat)
  confusion_df <- as.data.frame(confusion_norm)
  colnames(confusion_df) <- c("niche", "domain", "proportion")
  # First niche on top, like the legend beside the map.
  confusion_df$niche <- factor(as.character(confusion_df$niche),
                               levels = rev(niche_lab))

  p_heatmap <- ggplot2::ggplot(confusion_df,
                               ggplot2::aes(x = .data$domain, y = .data$niche,
                                            fill = .data$proportion)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.3) +
    # Rows sum to 1, so this is "what share of niche N sits in domain D" -- not a
    # symmetric overlap. A share is sequential, not diverging: there is no null
    # value for a white midpoint to mark. Sequential in-situ ramp over the
    # observed range.
    ggplot2::scale_fill_gradientn(
      colours = .insitu_ramp(),
      limits = c(0, max(confusion_df$proportion, na.rm = TRUE)),
      labels = scales::percent_format(accuracy = 1),
      name = "Share of\nniche",
      guide = .colourbar(barheight = 5)
    ) +
    ggplot2::coord_equal(expand = FALSE) +
    theme_spaomni() +
    ggplot2::theme(axis.ticks = ggplot2::element_blank(),
                   axis.text.x = if (n_dom > 12) {
                     ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)
                   } else {
                     ggplot2::element_text()
                   }) +
    ggplot2::labs(
      title = "Niche-domain overlap",
      subtitle = "Each row sums to 100%: where the spots of one niche fall across domains",
      x = "Domain", y = "Niche"
    )

  # Heatmap tiles of ~0.34 in; its block height follows the niche count.
  tile <- max(0.22, min(0.34, 7.5 / max(n_dom, 1)))
  hm_h <- n_niche * tile + 1.6
  width <- max(2 * (map_w + 0.15) + leg_n + leg_d + 0.6,
               n_dom * tile + 2.6)
  combined <- (p_niche | p_domain) / p_heatmap +
    patchwork::plot_layout(heights = c(map_h + 0.4, hm_h))

  combined <- .save_plot_if_requested(combined, save_path, width = width,
                                      height = map_h + hm_h + 0.9)
  combined
}


#' Plot Niche Cellular Composition
#'
#' Stacked bar plot showing cell type composition of each niche.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param group_by Character, metadata column for cell type classification (typically cell_type)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_composition(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_composition <- function(obj,
                                    niche_col = "spatial_niche",
                                    group_by = "cell_type",
                        save_path = NULL) {

  .validate_seurat(obj)

  niches <- unique(obj@meta.data[[niche_col]])
  composition_list <- list()

  for (niche in niches) {
    niche_cells <- which(obj@meta.data[[niche_col]] == niche)
    cell_types <- obj@meta.data[[group_by]][niche_cells]

    composition <- table(cell_types)
    composition_pct <- composition / sum(composition) * 100

    composition_list[[niche]] <- data.frame(
      niche = niche,
      cell_type = names(composition_pct),
      percentage = as.numeric(composition_pct),
      count = as.numeric(composition)
    )
  }

  plot_data <- do.call(rbind, composition_list)
  rownames(plot_data) <- NULL

  # Niches in natural order (Niche_2 before Niche_10); cell types keep the
  # colour they have in every other figure.
  niche_lv <- .display_levels(obj@meta.data[[niche_col]])
  ct_cols <- .resolve_spaomni_colors(obj, group_by)
  plot_data$niche <- factor(as.character(plot_data$niche),
                            levels = niche_lv[niche_lv %in% plot_data$niche])
  plot_data$cell_type <- factor(as.character(plot_data$cell_type),
                                levels = names(ct_cols))
  n_niche <- nlevels(plot_data$niche)
  n_ct <- length(ct_cols)
  rotate <- n_niche > 6 || max(nchar(levels(plot_data$niche))) > 8

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$niche,
                                               y = .data$percentage,
                                               fill = .data$cell_type)) +
    ggplot2::geom_col(width = 0.8, colour = "white", linewidth = 0.15) +
    ggplot2::scale_fill_manual(values = ct_cols, drop = TRUE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.01)),
                                breaks = seq(0, 100, 25)) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = .legend_ncol(n_ct))) +
    theme_spaomni(border = FALSE) +
    ggplot2::theme(axis.text.x = if (rotate) {
      ggplot2::element_text(angle = 45, hjust = 1)
    } else {
      ggplot2::element_text()
    }) +
    ggplot2::labs(title = "Niche cellular composition",
                  subtitle = sprintf("Share of %s per niche",
                                     .plural(.obs_unit(obj), 2)),
                  x = NULL, y = "Percentage (%)",
                  fill = .pretty_label(group_by))

  leg_in <- .legend_width_in(names(ct_cols), ncol = .legend_ncol(n_ct),
                             title = .pretty_label(group_by))
  p <- .save_plot_if_requested(p, save_path,
                               width = max(5, 0.5 * n_niche + 1.6 + leg_in),
                               height = max(4.6, min(7, 0.24 * n_ct + 1.6)))
  p}


#' Plot Niche-to-CellType Alluvial Flow
#'
#' Alluvial/sankey plot showing flow from niches to cell types.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param group_by Character, metadata column for cell type classification
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_alluvial(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_alluvial <- function(obj,
                                 niche_col = "spatial_niche",
                                 group_by = "cell_type",
                        save_path = NULL) {

  .validate_seurat(obj)
  .check_package("ggalluvial")

  # Create alluvial data
  alluvial_data <- data.frame(
    niche = obj@meta.data[[niche_col]],
    cell_type = obj@meta.data[[group_by]]
  )

  alluvial_summary <- as.data.frame(
    table(alluvial_data$niche, alluvial_data$cell_type),
    stringsAsFactors = FALSE
  )
  colnames(alluvial_summary) <- c("niche", "cell_type", "count")

  p <- .alluvial_flow_plot(
    alluvial_summary, left = "niche", right = "cell_type", count = "count",
    # The axis and legend headings are read by a person, not by R: the raw
    # column names printed "spatial_niche" and "celltype" under the strata.
    left_lab = .pretty_label(niche_col), right_lab = .pretty_label(group_by),
    fill_by = "cell_type",
    colors = .resolve_spaomni_colors(obj, group_by),
    # ST rows are Visium spots, not segmented cells.
    y_lab = sprintf("%s count", tools::toTitleCase(.obs_unit(obj))),
    fill_lab = .pretty_label(group_by),
    title = "Niche to cell type flow",
    subtitle = sprintf("Ribbon width is the number of %s (n = %s)",
                       .plural(.obs_unit(obj), 2),
                       format(sum(alluvial_summary$count), big.mark = ","))
  )
  # 16 cell types on the right axis: the legend repeats every stratum name, so
  # keep it in one column and give the canvas its width.
  n_ct <- length(unique(alluvial_summary$cell_type[alluvial_summary$count > 0]))
  p <- p + ggplot2::guides(fill = ggplot2::guide_legend(ncol = .legend_ncol(n_ct)))

  sz <- attr(p, "spaomni_size")
  leg_in <- .legend_width_in(unique(alluvial_summary$cell_type),
                             ncol = .legend_ncol(n_ct),
                             title = .pretty_label(group_by))
  p <- .save_plot_if_requested(p, save_path, width = max(sz[1], 5 + leg_in),
                               height = min(sz[2], 7.5))
  p
}


#' Volcano Plot for Niche RNA Markers
#'
#' Volcano plot showing log2 fold change vs p-value for niche RNA markers.
#'
#' @param markers_df Data frame of differential-expression results, as returned
#'   by \code{\link{st_niche_markers}}. A volcano only says something if the
#'   table holds the whole tested gene set, so call it with
#'   \code{only_pos = FALSE}, \code{logfc_threshold = 0} and \code{top_n = NULL};
#'   a table of top positive markers is drawn, but the figure is then a
#'   one-sided excerpt and says so in its subtitle.
#' @param niche_id Character, niche label to plot
#' @param logfc_threshold Numeric, log2 fold-change threshold
#' @param pval_threshold Numeric, adjusted p-value threshold
#' @param label_n Integer. Number of genes to label per direction, ranked by
#'   \code{|log2FC| * -log10(p_adj)}. Set to 0 for no labels.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#' @details
#' Wilcoxon p-values for a well-separated gene at 30,000 spots underflow to
#' exactly 0, and \code{-log10(0)} is \code{Inf}, which ggplot2 silently drops.
#' Such genes are drawn as open triangles on a capped top row rather than
#' discarded, and the caption reports how many were capped.
#'
#' @examples
#' \dontrun{
#' de <- st_niche_markers(st_obj, top_n = NULL, only_pos = FALSE,
#'                        logfc_threshold = 0)
#' p <- plot_st_niche_rna_volcano(de, niche_id = "Niche_1")
#' print(p)
#' }
#' @export
plot_st_niche_rna_volcano <- function(markers_df,
                                    niche_id,
                                    logfc_threshold = 0.5,
                                    pval_threshold = 0.05,
                                    label_n = 10,
                        save_path = NULL) {

  if (!is.data.frame(markers_df) || nrow(markers_df) == 0L) {
    stop("markers_df must be a non-empty data frame of DE results.", call. = FALSE)
  }
  cluster_col <- if ("cluster" %in% colnames(markers_df)) "cluster" else "group"
  if (!cluster_col %in% colnames(markers_df) ||
      !all(c("avg_log2FC", "p_val_adj") %in% colnames(markers_df))) {
    stop("markers_df must have 'cluster', 'avg_log2FC' and 'p_val_adj' columns.",
         call. = FALSE)
  }

  # Filter for specific niche
  d <- markers_df[as.character(markers_df[[cluster_col]]) ==
                    as.character(niche_id), , drop = FALSE]
  if (nrow(d) == 0L) {
    stop("No rows for niche '", niche_id, "' in markers_df. Available: ",
         paste(unique(as.character(markers_df[[cluster_col]])), collapse = ", "),
         call. = FALSE)
  }
  if (!"gene" %in% colnames(d)) d$gene <- rownames(d)
  d <- d[is.finite(d$avg_log2FC) & !is.na(d$p_val_adj), , drop = FALSE]

  # A Wilcoxon p-value at 29k spots underflows to exactly 0 for any well
  # separated gene, and -log10(0) = Inf, which ggplot drops without a word --
  # that is what turned this figure into a single flat row of points. Cap the
  # underflowed genes just above the largest representable value and mark them.
  padj <- d$p_val_adj
  d$capped <- padj <= 0
  y_finite <- -log10(padj[!d$capped])
  y_max <- if (length(y_finite)) max(y_finite, na.rm = TRUE) else 0
  if (!is.finite(y_max) || y_max <= 0) y_max <- -log10(pval_threshold) * 2
  y_cap <- y_max * 1.06
  d$log10_padj <- ifelse(d$capped, y_cap, -log10(padj))

  d$direction <- ifelse(
    d$p_val_adj >= pval_threshold |
      abs(d$avg_log2FC) <= logfc_threshold, "Not significant",
    ifelse(d$avg_log2FC > 0, "Up in niche", "Down in niche"))
  d$direction <- factor(d$direction,
                        levels = c("Up in niche", "Down in niche",
                                   "Not significant"))
  cols <- c("Up in niche" = "#B2182B", "Down in niche" = "#2166AC",
            "Not significant" = "grey75")

  n_up <- sum(d$direction == "Up in niche")
  n_dn <- sum(d$direction == "Down in niche")
  one_sided <- n_dn == 0L && min(d$avg_log2FC, na.rm = TRUE) >= 0

  # Symmetric x limits that always contain both dashed thresholds, so the
  # reference lines can never fall outside the drawn range.
  x_lim <- max(abs(d$avg_log2FC), logfc_threshold * 1.6, na.rm = TRUE) * 1.05
  x_lim <- c(if (one_sided) -logfc_threshold * 1.6 else -x_lim, x_lim)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$avg_log2FC,
                                       y = .data$log10_padj)) +
    ggplot2::geom_hline(yintercept = -log10(pval_threshold), linetype = "dashed",
                        colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = c(-logfc_threshold, logfc_threshold),
                        linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    .maybe_rasterise(
      ggplot2::geom_point(
        data = d[!d$capped, , drop = FALSE],
        ggplot2::aes(colour = .data$direction),
        size = 1.4, alpha = 0.75, shape = 16, stroke = 0),
      sum(!d$capped)) +
    ggplot2::scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    ggplot2::scale_x_continuous(limits = x_lim) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.1))) +
    theme_spaomni() +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank())

  if (any(d$capped)) {
    p <- p + ggplot2::geom_point(
      data = d[d$capped, , drop = FALSE],
      ggplot2::aes(colour = .data$direction),
      size = 1.5, alpha = 0.6, shape = 2, stroke = 0.35, show.legend = FALSE)
  }

  # Label the genes a reader would actually want named: strongest on both axes.
  if (label_n > 0 && requireNamespace("ggrepel", quietly = TRUE)) {
    d$rank_score <- abs(d$avg_log2FC) * d$log10_padj
    sig <- d[d$direction != "Not significant", , drop = FALSE]
    lab <- do.call(rbind, lapply(split(sig, droplevels(sig$direction)), function(s) {
      utils::head(s[order(-s$rank_score), , drop = FALSE], label_n)
    }))
    if (!is.null(lab) && nrow(lab) > 0) {
      p <- p + ggrepel::geom_text_repel(
        data = lab, ggplot2::aes(label = .data$gene),
        size = 3, fontface = "italic", colour = "grey15",
        max.overlaps = Inf, min.segment.length = 0.2,
        segment.colour = "grey60", segment.size = 0.3,
        box.padding = 0.35, seed = 42)
    }
  }

  # The PNG device draws an ASCII pipe as a bare upright, so "|log2FC|" reads as
  # "Ilog2FCI"; spell the absolute value out instead.
  caption <- sprintf(
    "Dashed: abs(log2FC) = %.2g, p_adj = %.2g. %d up, %d down of %d %s tested.",
    logfc_threshold, pval_threshold, n_up, n_dn, nrow(d),
    .plural("gene", nrow(d)))
  if (any(d$capped)) {
    caption <- paste0(caption, sprintf(
      "\n%d %s with p_adj below double precision drawn as open triangles at y = %.0f.",
      sum(d$capped), .plural("gene", sum(d$capped)), y_cap))
  }
  if (one_sided) {
    caption <- paste0(caption,
      "\nInput holds up-regulated markers only; the left half is empty by construction.")
  }

  p <- p + ggplot2::labs(
    title = paste("Niche RNA markers -", niche_id),
    subtitle = sprintf("%s vs all other niches, Wilcoxon test", niche_id),
    x = "log2(fold change)",
    y = "-log10(adjusted p-value)",
    caption = caption)

  return(.save_plot_if_requested(p, save_path, width = 7.2, height = 6.4))
}


#' Heatmap of Top RNA Markers per Niche
#'
#' Display expression heatmap of top RNA marker genes across niches.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param markers_df Data frame from st_niche_markers()
#' @param niche_col Character, metadata column for niche labels
#' @param top_n Integer, number of top markers per niche
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ComplexHeatmap heatmap object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_rna_heatmap(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_rna_heatmap <- function(obj,
                                    markers_df,
                                    niche_col = "spatial_niche",
                                    top_n = 5,
                        save_path = NULL) {

  .validate_seurat(obj)
  .check_package("ComplexHeatmap")

  # Get top markers per niche
  top_markers <- markers_df %>%
    dplyr::group_by(cluster) %>%
    dplyr::top_n(n = top_n, wt = avg_log2FC) %>%
    dplyr::ungroup()

  unique_genes <- unique(top_markers$gene)

  # Get expression matrix
  expr_mat <- GetAssayData(obj, layer = "data")
  expr_subset <- expr_mat[unique_genes, , drop = FALSE]
  expr_scaled <- t(scale(t(as.matrix(expr_subset))))

  # Average expression per niche. unique() returns the niches in whatever order
  # the cells happen to sit in, so the columns came out as N3, N1, N5...
  niches <- .plot_level_order(obj@meta.data[[niche_col]])
  expr_by_niche <- sapply(niches, function(niche) {
    niche_cells <- which(as.character(obj@meta.data[[niche_col]]) == niche)
    rowMeans(expr_scaled[, niche_cells, drop = FALSE])
  })
  # Niche means of per-spot z-scores still differ by an order of magnitude
  # (small exclusive niches hit ~3–4; large ones sit near 0.5), so a shared
  # colour bar leaves most niches near white. Re-standardise each gene across
  # niches — same semantics as plot_st_niche_rna_dotplot().
  expr_by_niche <- t(scale(t(expr_by_niche)))
  expr_by_niche[!is.finite(expr_by_niche)] <- 0

  # A z-score is symmetric about zero, so it needs a diverging ramp centred
  # there; the default rainbow made "average" look like a category of its own.
  # Clamping at +/-2 stops one outlier gene washing the rest of the panel flat.
  # Tiles are sized in inches (rows ~0.2 in so 8 pt gene names fit, columns no
  # more than 1.4x wider) instead of stretching to whatever canvas is left.
  n_row <- nrow(expr_by_niche)
  n_col <- ncol(expr_by_niche)
  cell_h <- if (n_row > 60) 0.15 else 0.2
  cell_w <- max(cell_h, min(0.28, 4.5 / n_col))
  row_fs <- if (n_row > 60) 7 else 8
  # Cap the colour scale (not the data) at the 98th percentile of |value|,
  # never above 2, and say so.
  z_cap <- stats::quantile(abs(expr_by_niche), 0.98, na.rm = TRUE)
  z_cap <- round(min(2, max(0.5, z_cap)), 1)
  niche_cols <- .resolve_spaomni_colors(obj, niche_col)[niches]
  # ComplexHeatmap centres the title on the matrix body, so a title wider than
  # the body runs off the left edge of the canvas: wrap it to the body width.
  ht_title <- sprintf("Marker expression across %s",
                      .plural(.lower_first(.pretty_label(niche_col)), n_col))
  body_chars <- floor((n_col * cell_w + 0.6) * 72 / (0.55 * 12))
  ht_title <- paste(strwrap(ht_title, width = max(14, body_chars)),
                    collapse = "\n")
  top_ann <- ComplexHeatmap::HeatmapAnnotation(
    Niche = niches, col = list(Niche = niche_cols),
    show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = grid::unit(2.5, "mm"))
  h <- ComplexHeatmap::Heatmap(
    expr_by_niche,
    name = sprintf("Z across niches\n(colour capped\nat -%s, %s)", z_cap, z_cap),
    col = circlize::colorRamp2(seq(-z_cap, z_cap, length.out = 11),
                               .div_ramp_colours),
    rect_gp = grid::gpar(col = "white", lwd = 0.4),
    width = grid::unit(n_col * cell_w, "in"),
    height = grid::unit(n_row * cell_h, "in"),
    top_annotation = top_ann,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = grid::gpar(fontsize = row_fs, fontface = "italic"),
    column_names_gp = grid::gpar(fontsize = 9),
    column_names_rot = 45,
    column_title = ht_title,
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8),
      at = signif(seq(-z_cap, z_cap, length.out = 5), 2),
      legend_height = grid::unit(2.5, "cm")
    )
  )

  row_in <- .text_width_in(rownames(expr_by_niche), row_fs)
  col_in <- .text_width_in(colnames(expr_by_niche), 9) * 0.72
  n_title <- length(strsplit(ht_title, "\n", fixed = TRUE)[[1]])
  h <- .save_plot_if_requested(
    h, save_path,
    width  = n_col * cell_w + row_in + 1.9,
    height = n_row * cell_h + col_in + 0.75 + 0.22 * n_title
  )
  h}


#' Dot Plot of RNA Markers
#'
#' Dot plot showing expression and detection frequency of RNA markers across niches.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param features Character vector, gene features to plot
#' @param niche_col Character, metadata column for niche labels
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_rna_dotplot(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_rna_dotplot <- function(obj,
                                    features,
                                    niche_col = "spatial_niche",
                        save_path = NULL) {

  .validate_seurat(obj)

  niches <- unique(obj@meta.data[[niche_col]])
  expr_mat <- GetAssayData(obj, layer = "data")

  dot_data <- list()

  for (niche in niches) {
    niche_cells <- which(obj@meta.data[[niche_col]] == niche)
    niche_expr <- expr_mat[features, niche_cells, drop = FALSE]

    for (feature in features) {
      feature_expr <- niche_expr[feature, ]

      dot_data[[paste(niche, feature, sep = "_")]] <- data.frame(
        niche = niche,
        gene = feature,
        mean_expr = mean(feature_expr),
        pct_expr = sum(feature_expr > 0) / length(feature_expr) * 100
      )
    }
  }

  plot_data <- do.call(rbind, dot_data)
  rownames(plot_data) <- NULL
  plot_data$niche <- factor(as.character(plot_data$niche),
                            levels = .display_levels(obj@meta.data[[niche_col]]))
  plot_data$niche <- droplevels(plot_data$niche)
  # Genes top-down in the order given (markers usually come grouped by niche,
  # which turns the panel into a readable block diagonal).
  plot_data$gene <- factor(plot_data$gene, levels = rev(unique(features)))

  # The raw mean was drawn on the diverging blue-white-red ramp, which puts white
  # at the middle of the *pooled* range across all genes. Genes differ in absolute
  # level by an order of magnitude, so that midpoint tracked the handful of highly
  # expressed genes and left every other dot the same blue: the figure compared
  # genes to each other, which is not a question a dot plot answers. Scale each
  # gene across niches instead, so the hue means "high or low for this gene
  # relative to the other niches" and the white midpoint is a real null.
  plot_data$expr_z <- stats::ave(
    plot_data$mean_expr, plot_data$gene,
    FUN = function(v) {
      s <- stats::sd(v)
      if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s
    }
  )

  z_lim <- max(abs(plot_data$expr_z), na.rm = TRUE)
  if (!is.finite(z_lim) || z_lim <= 0) z_lim <- 1
  n_gene <- nlevels(plot_data$gene)
  n_niche <- nlevels(plot_data$niche)
  rotate <- n_niche > 5 || max(nchar(levels(plot_data$niche))) > 6

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$niche, y = .data$gene,
                                    size = .data$pct_expr, color = .data$expr_z)) +
    ggplot2::geom_point(alpha = 0.95, stroke = 0) +
    scale_color_spaomni_c(limits = c(-z_lim, z_lim), oob = scales::squish,
                          guide = .colourbar(barheight = 5)) +
    ggplot2::scale_size_continuous(
      name = sprintf("%% of %s\nexpressing", .plural(.obs_unit(obj), 2)),
      range = c(0.6, 6)) +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = if (rotate) ggplot2::element_text(angle = 45, hjust = 1)
                    else ggplot2::element_text(),
      # Gene symbols are set in italic throughout the journal literature, and
      # the rest of this package's marker panels already do.
      axis.text.y = ggplot2::element_text(face = "italic")) +
    ggplot2::labs(
      title = "RNA marker expression across niches",
      subtitle = "Colour: mean expression z-scored across niches\nSize: detection rate",
      # Every tick on either axis is already a niche or a gene name.
      x = NULL, y = NULL,
      color = "Mean expression\n(z-score)"
    )

  gene_in <- .text_width_in(levels(plot_data$gene))
  p <- .save_plot_if_requested(p, save_path,
                               width = max(5.2, 0.42 * n_niche + gene_in + 2.6),
                               height = .discrete_axis_height(n_gene, per_row = 0.27,
                                                              base = 2.3, max = 14))
  p
}


#' Spatial Expression of RNA Markers
#'
#' Visualize expression of RNA markers in spatial coordinates across niches.
#'
#' @param obj A Seurat object with spatial coordinates
#' @param features Character vector, gene features to plot
#' @param pt.size Point size
#' @param ncol Integer, number of facet columns
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_rna_spatial(st_obj)
#' print(p)
#' # Save with white background
#' plot_st_niche_rna_spatial(st_obj, save_path = "out/plot_st_niche_rna_spatial.png")
#' }
#' @export
plot_st_niche_rna_spatial <- function(obj,
                                    features,
                                    pt.size = NULL,
                                    ncol = NULL,
                        save_path = NULL) {

  .validate_seurat(obj)
  user_pt <- pt.size
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)

  coords <- .get_spatial_coords(obj)
  expr_mat <- GetAssayData(obj, layer = "data")

  plot_data_list <- list()

  for (feature in features) {
    if (!feature %in% rownames(expr_mat)) {
      warning(paste("Feature", feature, "not found"))
      next
    }

    plot_data_list[[feature]] <- data.frame(
      x = coords[, 1],
      y = coords[, 2],
      expr = as.numeric(expr_mat[feature, ]),
      feature = feature
    )
  }

  if (length(plot_data_list) == 0L) {
    stop("None of the requested features are present in the assay.", call. = FALSE)
  }
  feat_kept <- names(plot_data_list)

  if (is.null(ncol)) {
    ncol <- ceiling(sqrt(length(feat_kept)))
  }
  ncol <- min(ncol, length(feat_kept))

  # Normalised expression is non-negative with no meaningful centre: the
  # sequential in-situ ramp (light grey = not detected), shared with the other
  # expression maps of the package.
  ramp <- .insitu_ramp()

  # Per-panel canvas from the section's aspect ratio; each panel carries its
  # own colour bar because the scales are free.
  x_all <- plot_data_list[[1]]$x
  y_all <- plot_data_list[[1]]$y
  dx <- diff(range(x_all, na.rm = TRUE)); dy <- diff(range(y_all, na.rm = TRUE))
  asp <- if (is.finite(dx) && is.finite(dy) && dx > 0 && dy > 0) dy / dx else 1
  panel_w <- if (ncol >= 3) 3.0 else 3.4
  if (panel_w * asp > 4.2) panel_w <- 4.2 / asp
  if (is.null(user_pt)) {
    pt.size <- .auto_pt_size_xy(x_all, y_all, width_in = panel_w)
  }

  # One shared scale hides everything but the most-expressed gene: markers of
  # different niches differ several-fold in dynamic range. Free scale per panel,
  # stated in the subtitle.
  panels <- lapply(feat_kept, function(feature) {
    df <- plot_data_list[[feature]]
    # Draw the expressing spots last so they are not buried under the zeros.
    df <- df[order(df$expr), , drop = FALSE]
    ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                     colour = .data$expr)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0), nrow(df)) +
      ggplot2::scale_colour_gradientn(colours = ramp, na.value = "grey85",
                                      name = "Expr.",
                                      guide = .colourbar(barheight = 4.5,
                                                         barwidth = 0.5)) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::labs(title = feature, x = NULL, y = NULL) +
      theme_spaomni_spatial() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold.italic", hjust = 0.5,
                                           size = .spaomni_opt("base_size")),
        plot.title.position = "panel")
  })

  p <- patchwork::wrap_plots(panels, ncol = ncol) +
    patchwork::plot_annotation(
      title = "Niche RNA markers in situ",
      subtitle = sprintf("%d %s, %s; each panel on its own scale",
                         length(feat_kept), .plural("gene", length(feat_kept)),
                         .count_label(ncol(obj), .obs_unit(obj))),
      theme = theme_spaomni())

  n_row <- ceiling(length(feat_kept) / ncol)
  width <- ncol * (panel_w + 0.95) + 0.3
  height <- n_row * (panel_w * asp + 0.45) + 0.9

  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p}


#' GSVA Pathway Score Heatmap
#'
#' Display heatmap of GSVA pathway scores across niches.
#'
#' @param pathway_result Matrix from st_niche_pathway() with method="GSVA"
#' @param niche_col Character, name of the niche grouping used for the columns;
#'   reported in the figure title.
#' @param top_n Integer, number of top pathways to display
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ComplexHeatmap heatmap object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_gsva_heatmap(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_gsva_heatmap <- function(pathway_result,
                                     niche_col = "spatial_niche",
                                     top_n = 10,
                        save_path = NULL) {

  .check_package("ComplexHeatmap")
  pathway_result <- as.matrix(pathway_result)

  # sort() drops NA, so a pathway that is constant or unscored shortens the
  # ranking and 1:top_n then indexes past its end. Rank only what varies.
  pathway_vars <- apply(pathway_result, 1, stats::var, na.rm = TRUE)
  informative <- names(pathway_vars)[is.finite(pathway_vars) & pathway_vars > 0]
  if (length(informative) == 0L) {
    stop("Every pathway has the same score in all niches; nothing to plot.",
         call. = FALSE)
  }
  ranked <- sort(pathway_vars[informative], decreasing = TRUE)
  top_pathways <- names(ranked)[seq_len(min(top_n, length(ranked)))]
  pathway_subset <- pathway_result[top_pathways, , drop = FALSE]

  # ComplexHeatmap's default ramp is pure blue/white/red at the 1st/99th
  # percentiles: three saturated primaries that no other heatmap in this package
  # uses, and limits that shift with whichever pathways happen to be in the top
  # n. Use the package's RdBu diverging palette on limits symmetric about 0 --
  # a GSVA score is signed and centred, so 0 is a real null and must be white.
  .check_package("circlize")
  lim <- max(abs(pathway_subset), na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1
  col_fun <- circlize::colorRamp2(seq(-lim, lim, length.out = 11),
                                  .div_ramp_colours)
  n_row <- nrow(pathway_subset)
  n_col <- ncol(pathway_subset)
  # Near-square tiles sized in inches, so the matrix does not stretch to the
  # canvas: 8 niches x 8 pathways is a compact block, not a wide banner.
  cell <- if (max(n_row, n_col) > 30) 0.2 else 0.3
  row_lab <- .wrap_axis_labels(rownames(pathway_subset), width = 40)
  rownames(pathway_subset) <- row_lab

  h <- ComplexHeatmap::Heatmap(
    pathway_subset,
    name = "GSVA score",
    col = col_fun,
    width = grid::unit(n_col * cell, "in"),
    height = grid::unit(n_row * cell, "in"),
    row_dend_width = grid::unit(8, "mm"),
    # `column_title` is the only slot ComplexHeatmap puts above the matrix, so
    # spending it on the word "Niches" left the figure with no title at all.
    # Name the figure there and the axis in `column_title` at the bottom.
    column_title = paste(strwrap(sprintf(
      "Pathway activity across %s",
      .plural(.lower_first(.pretty_label(niche_col)), ncol(pathway_subset))),
      width = max(14, floor((n_col * cell + 1) * 72 / (0.55 * 12)))),
      collapse = "\n"),
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    # Every row is labelled with a pathway name; a "Pathway" axis title only
    # repeats them.
    row_title = NULL,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_gp = grid::gpar(fontsize = 8.5),
    column_names_gp = grid::gpar(fontsize = 9),
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.4),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8),
      at = signif(seq(-lim, lim, length.out = 5), 2),
      legend_height = grid::unit(2.5, "cm")
    )
  )

  row_in <- .text_width_in(row_lab, 8.5)
  col_in <- .text_width_in(colnames(pathway_subset), 9) * 0.72
  h <- .save_plot_if_requested(h, save_path,
                               width = n_col * cell + row_in + 2.2,
                               height = n_row * cell + col_in + 1.2)
  h
}


#' Enrichment Analysis Bubble Plot
#'
#' Bubble plot of GO/KEGG pathway enrichment results per niche.
#'
#' @param enrichment_result Either the pathway-by-niche score matrix returned by
#'   \code{\link{st_niche_pathway}}, or a long data frame of enrichment results
#'   with columns \code{niche}, \code{description}, \code{log10_padj} and
#'   \code{fold_enrichment}.
#' @param top_n Integer, number of top pathways to display per niche
#' @param split_by_niche Logical, facet the bubbles by niche. Ignored for a
#'   score matrix, where the niches are already the x axis.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#' @details
#' The function used to assume the long enrichment data frame, but the only
#' producer in the package -- \code{st_niche_pathway()} -- returns a score
#' matrix, so every in-package call failed with "no applicable method for
#' 'group_by' applied to an object of class matrix". Both shapes are accepted
#' now.
#'
#' @examples
#' \dontrun{
#' scores <- st_niche_pathway(st_obj)
#' p <- plot_st_niche_enrichment_bubble(scores)
#' print(p)
#' }
#' @export
plot_st_niche_enrichment_bubble <- function(enrichment_result,
                                          top_n = 10,
                                          split_by_niche = TRUE,
                        save_path = NULL) {
  .safe_require("ggplot2", "plot_st_niche_enrichment_bubble")

  if (is.matrix(enrichment_result) ||
      methods::is(enrichment_result, "Matrix")) {
    mat <- as.matrix(enrichment_result)
    if (is.null(rownames(mat))) {
      rownames(mat) <- paste0("Set_", seq_len(nrow(mat)))
    }
    # Keep the pathways that separate the niches most strongly.
    row_vars <- apply(mat, 1, stats::var, na.rm = TRUE)
    keep <- names(row_vars)[is.finite(row_vars) & row_vars > 0]
    if (length(keep) == 0L) {
      stop("Every pathway scores the same in all niches; nothing to plot.",
           call. = FALSE)
    }
    ranked <- sort(row_vars[keep], decreasing = TRUE)
    mat <- mat[names(ranked)[seq_len(min(top_n, length(ranked)))], ,
               drop = FALSE]

    long <- expand.grid(description = rownames(mat), niche = colnames(mat),
                        stringsAsFactors = FALSE)
    long$score <- as.vector(mat)
    long$niche <- factor(long$niche,
                         levels = .plot_level_order(colnames(mat)))
    # Row order follows the pathway dendrogram so related sets sit together.
    ord <- if (nrow(mat) > 2L) {
      rownames(mat)[stats::hclust(stats::dist(mat))$order]
    } else {
      rownames(mat)
    }
    long$description <- factor(long$description, levels = rev(ord))

    p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$niche,
                                            y = .data$description)) +
      ggplot2::geom_point(ggplot2::aes(size = abs(.data$score),
                                       colour = .data$score), stroke = 0) +
      # Every other diverging figure in the package is on RdBu, symmetric about
      # 0. The size legend read "|Score|", whose pipes the PNG device draws as
      # bare uprights ("IScoreI"); spell it out.
      scale_color_spaomni_c(
        limits = c(-1, 1) * max(abs(long$score), na.rm = TRUE),
        name = "Score", guide = .colourbar(barheight = 4.5)) +
      ggplot2::scale_size_continuous(name = "Absolute\nscore", range = c(0.6, 7)) +
      ggplot2::guides(size = ggplot2::guide_legend(order = 2)) +
      theme_spaomni() +
      ggplot2::theme(
        axis.text.x = if (ncol(mat) > 5)
          ggplot2::element_text(angle = 45, hjust = 1) else ggplot2::element_text()) +
      ggplot2::labs(title = "Pathway / signature scores per niche",
                    subtitle = paste0("Colour is the score (0 = no enrichment); ",
                                      "size is its magnitude regardless of sign"),
                    x = "Niche", y = "Gene set")

    lab_in <- .text_width_in(rownames(mat))
    p <- .save_plot_if_requested(
      p, save_path,
      width  = max(5.5, 0.45 * ncol(mat) + lab_in + 2.6),
      height = .discrete_axis_height(nrow(mat), per_row = 0.32, base = 2.6))
    return(p)
  }

  needed <- c("niche", "description", "log10_padj", "fold_enrichment")
  missing_cols <- setdiff(needed, colnames(enrichment_result))
  if (length(missing_cols) > 0) {
    stop("enrichment_result must be a score matrix or a data frame with ",
         "columns ", paste(needed, collapse = ", "), "; missing: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  enrich_data <- enrichment_result %>%
    dplyr::group_by(.data$niche) %>%
    dplyr::slice_max(order_by = .data$log10_padj, n = top_n,
                     with_ties = FALSE) %>%
    dplyr::ungroup()

  p <- ggplot2::ggplot(enrich_data,
                       ggplot2::aes(x = .data$niche, y = .data$description,
                                    size = .data$log10_padj,
                                    color = .data$fold_enrichment)) +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::scale_colour_gradientn(colours = .insitu_ramp(),
                                    name = "Fold\nenrichment",
                                    guide = .colourbar(barheight = 4.5)) +
    ggplot2::scale_size_continuous(
      name = expression(-log[10] ~ italic(P)[adj]), range = c(1.5, 7)) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(
      title = "Pathway enrichment per niche",
      subtitle = sprintf("Top %d %s per niche", top_n,
                         .plural("pathway", top_n)),
      # Both axes are labelled tick by tick; naming them again adds nothing.
      x = NULL, y = NULL)

  if (split_by_niche) {
    p <- p + ggplot2::facet_wrap(~niche, scales = "free_y")
  }

  n_terms <- length(unique(enrich_data$description))
  n_niche <- length(unique(enrich_data$niche))
  lab_in <- min(3.2, .text_width_in(enrich_data$description))
  n_fc <- ceiling(sqrt(n_niche))
  p <- .save_plot_if_requested(p, save_path,
    width  = if (split_by_niche) min(16, n_fc * (lab_in + 1.4) + 1.8)
             else max(6, 0.4 * n_niche + lab_in + 2.6),
    height = if (split_by_niche) min(16, ceiling(n_niche / n_fc) *
                                       (0.28 * top_n + 1.2) + 1.4)
             else .discrete_axis_height(n_terms, per_row = 0.3, base = 2.4,
                                        max = 14))
  p
}


#' Niche Similarity Heatmap
#'
#' Display heatmap of similarity scores between niches.
#'
#' @param similarity_matrix Matrix from st_niche_similarity()
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ComplexHeatmap heatmap object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_similarity_heatmap(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_similarity_heatmap <- function(similarity_matrix,
                        save_path = NULL) {

  .check_package("ComplexHeatmap")
  .check_package("circlize")

  if (!is.matrix(similarity_matrix) || nrow(similarity_matrix) < 2L) {
    stop("'similarity_matrix' must be a matrix with at least two niches.",
         call. = FALSE)
  }

  n <- nrow(similarity_matrix)
  # Composition similarity lives on [0, 1] with no null in the middle, so
  # ComplexHeatmap's default blue-white-red ramp painted the mid-similarity
  # pairs white and made them read as "unrelated". Sequential instead, and
  # pinned to the full [0, 1] rather than the matrix's own range: the diagonal
  # is 1 by construction, so a range-scaled ramp let a quantity that carries no
  # information set the top of the scale. Same ramp as the SP counterpart
  # plot_sp_niche_similarity_heatmap(), so the two are read the same way.
  col_fun <- circlize::colorRamp2(c(0, 0.5, 1),
                                  c("grey96", "#F4A582", "#B2182B"))

  # Square cells sized in inches; the numbers inside them need ~0.45 in.
  cell <- if (n <= 12) 0.5 else max(0.22, 6 / n)
  lab_fs <- if (cell >= 0.3) 9 else 7.5
  h <- ComplexHeatmap::Heatmap(
    similarity_matrix,
    name = "Jaccard\nsimilarity",
    col = col_fun,
    width = grid::unit(n * cell, "in"),
    height = grid::unit(n * cell, "in"),
    column_title = "Niche composition similarity",
    column_title_gp = grid::gpar(fontsize = 13, fontface = "bold"),
    # No row title: every row is already named "Niche_n", so an axis title
    # reading "Niche" just repeats them.
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_dend_width = grid::unit(10, "mm"),
    column_dend_height = grid::unit(10, "mm"),
    row_names_gp = grid::gpar(fontsize = lab_fs),
    column_names_gp = grid::gpar(fontsize = lab_fs),
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.6),
    # A number in every cell: at this size the reader is comparing 8 values and
    # should not have to eyeball them off a colourbar. A fixed dark number is a
    # smudge on the saturated cells, so pick the ink per cell.
    cell_fun = function(j, i, x, y, w, hh, fill) {
      v <- similarity_matrix[i, j]
      if (is.finite(v)) {
        if (cell >= 0.3) {
          grid::grid.text(sprintf("%.2f", v), x, y,
                          gp = grid::gpar(fontsize = if (cell >= 0.45) 8 else 7,
                                          col = if (v > 0.7) "white" else "grey15"))
        }
      }
    },
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8),
      at = c(0, 0.25, 0.5, 0.75, 1))
  )

  lab_in <- .text_width_in(rownames(similarity_matrix), lab_fs)
  h <- .save_plot_if_requested(h, save_path,
                               width = n * cell + lab_in + 0.5 + 1.5,
                               height = n * cell + 0.72 * lab_in + 0.5 + 0.9)
  h
}


#' Spatial Niche Adjacency Network
#'
#' Network plot showing spatial adjacency between niches.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param k Integer. Number of spatial nearest neighbors per spot (default: 10).
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object, or \code{NULL} if no adjacencies are found.
#'
#' @details
#' Node area is proportional to the number of spots in the niche; edge width and
#' colour encode how many spot-to-spot contacts join the two niches.
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_adjacency_network(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_adjacency_network <- function(obj,
                                          niche_col = "spatial_niche",
                                          k = 10,
                        save_path = NULL) {

  .validate_seurat(obj)
  .check_package("igraph")
  .validate_meta_col(obj, niche_col, "niche_col")

  coords <- .get_spatial_coords(obj)
  niches <- as.character(obj@meta.data[[niche_col]])

  # Find adjacent niches (spatial proximity)
  niche_adjacency <- .compute_niche_adjacency(coords, niches, k = k)

  # The previous version handed the raw adjacency matrix to ggraph and mapped
  # `weight` straight onto edge width with no scale. Those weights are contact
  # counts -- tens of thousands of them for a 29k-spot section -- so ggraph read
  # them as millimetres and drew every edge as a black band wider than the panel.
  # The whole figure came out black, node labels included. Reuse the domain
  # network renderer, which bounds edge width, colours the edges by count and
  # sizes the nodes by niche abundance.
  keep <- upper.tri(niche_adjacency) & niche_adjacency > 0
  if (!any(keep)) {
    .msg("warn", "No niche adjacencies found")
    return(NULL)
  }
  idx <- which(keep, arr.ind = TRUE)
  lv <- rownames(niche_adjacency)
  edge_df <- data.frame(
    from = lv[idx[, "row"]],
    to = lv[idx[, "col"]],
    # The matrix is built from a kNN graph that is not symmetric, so a pair is
    # counted once from each side and only the two together are the contact
    # count. Add the mirrored cell rather than dropping it with the lower
    # triangle.
    weight = as.numeric(niche_adjacency[idx] + t(niche_adjacency)[idx]),
    stringsAsFactors = FALSE
  )

  n_spots_by_niche <- table(factor(niches, levels = lv))
  p <- .plot_domain_adjacency_network(
    edge_df, n_spots_by_niche,
    title = "Niche adjacency network",
    prefix = "N",
    node_legend_title = "Niche"
  )

  return(.save_plot_if_requested(p, save_path))
}


#' Ligand-Receptor Interaction Bubble Plot
#'
#' Bubble plot of ligand-receptor interactions between niches.
#'
#' @param interaction_result Data frame, niche interaction scores from st_niche_interaction()
#' @param top_n Integer, number of top interactions to display
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_lr_bubble(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_lr_bubble <- function(interaction_result,
                                   top_n = 20,
                        save_path = NULL) {

  # Get top interactions
  top_inter <- interaction_result %>%
    dplyr::arrange(dplyr::desc(interaction_score)) %>%
    utils::head(top_n)

  top_inter$pair_name <- paste(top_inter$ligand, top_inter$receptor, sep = " -> ")
  # Colours keyed on every niche in the result, not only the targets that made
  # the top n, so Niche_5 has the same colour here as on the tissue map.
  all_niches <- c(as.character(interaction_result$source_niche),
                  as.character(interaction_result$target_niche))
  niche_cols <- .group_colors(all_niches)
  top_inter$source_niche <- factor(as.character(top_inter$source_niche),
                                   levels = names(niche_cols))
  top_inter$target_niche <- factor(as.character(top_inter$target_niche),
                                   levels = names(niche_cols))
  top_inter$source_niche <- droplevels(top_inter$source_niche)
  top_inter$target_niche <- droplevels(top_inter$target_niche)
  # Pairs top-down by their strongest score.
  pair_max <- tapply(top_inter$interaction_score, top_inter$pair_name, max)
  top_inter$pair_name <- factor(top_inter$pair_name,
                                levels = rev(names(sort(pair_max, decreasing = TRUE))))

  # target_niche was mapped to colour only, so every target sharing a
  # (source, L-R pair) cell drew a bubble at the same x/y: the largest became a
  # ring around the next, and anything smaller than the smallest visible ring was
  # hidden outright. The figure showed three points where the data had six. Give
  # the target its own panel so each interaction occupies its own position; each
  # panel only spans the senders it actually has, so the panels stay compact.
  # One row of panels per target niche, each only as tall as the pairs it holds,
  # with horizontal strip labels: a column of panels per target either clipped
  # the strip text of single-sender panels or ran to a 13 in wide canvas.
  n_rows <- sum(vapply(split(as.character(top_inter$pair_name),
                             top_inter$target_niche),
                       function(v) length(unique(v)), integer(1)))
  n_panel <- nlevels(top_inter$target_niche)
  n_src <- nlevels(top_inter$source_niche)
  p <- ggplot2::ggplot(top_inter,
                       ggplot2::aes(x = .data$source_niche, y = .data$pair_name,
                                    size = .data$interaction_score,
                                    color = .data$target_niche)) +
    ggplot2::geom_point(alpha = 0.95, stroke = 0) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$target_niche),
                        scales = "free_y", space = "free_y") +
    ggplot2::scale_color_manual(values = niche_cols, guide = "none") +
    ggplot2::scale_size_continuous(name = "Interaction\nscore", range = c(1.8, 6.5)) +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
      panel.spacing = ggplot2::unit(3, "pt")
    ) +
    ggplot2::labs(
      title = "Ligand-receptor interactions between niches",
      subtitle = sprintf("Top %d pairs by interaction score;\none panel per target (receiving) niche",
                         nrow(top_inter)),
      x = "Source (sending) niche", y = NULL
    )

  lab_in <- .text_width_in(levels(top_inter$pair_name))
  strip_in <- .text_width_in(levels(top_inter$target_niche),
                             .spaomni_opt("base_size") - 1) + 0.15
  x_in <- .text_width_in(levels(top_inter$source_niche)) * 0.72
  p <- .save_plot_if_requested(
    p, save_path,
    width = max(5.5, 0.38 * n_src + lab_in + strip_in + 1.9),
    height = min(14, 0.3 * n_rows + 0.06 * n_panel + x_in + 2.0))
  p
}


#' Cell Interaction Chord Diagram
#'
#' Chord diagram showing cell-cell interactions between niches.
#'
#' @param interaction_result Data frame, niche interaction scores
#' @param min_frac Numeric in [0, 1). Drop niche pairs whose summed interaction
#'   score is below this fraction of the strongest pair's (default: 0.1). The
#'   threshold keeps the diagram legible; set to 0 to draw every pair.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return Invisibly returns \code{NULL}; the chord diagram is drawn on the active
#'   graphics device (or saved when \code{save_path} is set).
#'
#' @details
#' Ribbon width is the interaction score summed over all ligand-receptor pairs
#' linking the two niches, and the sector axes are in those same units.
#'
#' @examples
#' \dontrun{
#' plot_st_niche_interaction_chord(niche_interactions)
#' }
#' @export
plot_st_niche_interaction_chord <- function(interaction_result,
                        min_frac = 0.1,
                        save_path = NULL) {

  .check_package("circlize")

  if (is.null(interaction_result) || nrow(interaction_result) == 0) {
    warning("Empty interaction results.", call. = FALSE)
    return(invisible(NULL))
  }

  req_cols <- c("source_niche", "target_niche", "interaction_score")
  if (!all(req_cols %in% colnames(interaction_result))) {
    stop(
      "interaction_result must contain columns: ",
      paste(req_cols, collapse = ", "),
      call. = FALSE
    )
  }

  agg <- stats::aggregate(
    interaction_score ~ source_niche + target_niche,
    data = interaction_result,
    FUN = sum,
    na.rm = TRUE
  )
  agg$source_niche <- as.character(agg$source_niche)
  agg$target_niche <- as.character(agg$target_niche)
  agg <- agg[
    !is.na(agg$source_niche) & !is.na(agg$target_niche) &
      nzchar(agg$source_niche) & nzchar(agg$target_niche) &
      is.finite(agg$interaction_score) & agg$interaction_score > 0,
    ,
    drop = FALSE
  ]

  if (nrow(agg) == 0) {
    warning("No interactions to display in chord diagram.", call. = FALSE)
    return(invisible(NULL))
  }

  # chordDiagram draws a numeric axis on every sector, so the ribbon values have
  # to be in units a reader can name. Rescaling the score to 0-10 and plotting
  # that -- as this did -- left eight sectors ringed with tick labels running to
  # 90 that stood for nothing at all. Keep the summed interaction score and only
  # use the rescaling to define the display threshold.
  max_val <- max(agg$interaction_score, na.rm = TRUE)
  min_score <- min_frac * max_val
  agg <- agg[agg$interaction_score >= min_score, , drop = FALSE]

  if (nrow(agg) == 0) {
    warning("No interactions above display threshold.", call. = FALSE)
    return(invisible(NULL))
  }
  agg$value <- agg$interaction_score

  # Colours keyed on every niche in the input, so a niche keeps its map colour
  # even when the threshold removes some of the others.
  grid_col <- .group_colors(c(as.character(interaction_result$source_niche),
                              as.character(interaction_result$target_niche)))
  grid_col <- grid_col[names(grid_col) %in% c(agg$source_niche, agg$target_niche)]

  link_df <- data.frame(
    from  = agg$source_niche,
    to    = agg$target_niche,
    value = agg$value,
    stringsAsFactors = FALSE
  )

  # The units of the sector axes are named in the caption, and the threshold
  # that removed weak pairs is stated, so the figure stands on its own.
  .spaomni_chord(
    link_df, grid_col,
    title = "Niche-to-niche signalling",
    caption = sprintf(paste0(
      "Ribbon width and sector axes: interaction score summed over ",
      "ligand-receptor pairs; arrows point from sender to receiver. ",
      "Pairs below %g%% of the strongest omitted."), 100 * min_frac),
    save_path = save_path)

  invisible(NULL)
}


#' Draw a directional chord diagram in the SpaOmni house style
#'
#' Shared by \code{plot_st_niche_interaction_chord()} and
#' \code{plot_st_comm_chord()}. Sector names are drawn radially in their own
#' track (never on top of each other, whatever the sector widths), sector axes
#' only on sectors wide enough to hold them, ribbons at 65\% opacity, title flush
#' left and the caption wrapped to the canvas width. Text is at least 7.5 pt.
#' Drawn on the current device when \code{save_path} is \code{NULL}, otherwise
#' written through \code{.spaomni_save_base_plot()}.
#'
#' @param x Matrix (rows send to columns) or data frame \code{from, to, value}.
#' @param grid_col Named colours, in display order, one per sector.
#' @return The canvas \code{c(width, height)}, invisibly.
#' @noRd
.spaomni_chord <- function(x, grid_col, title, caption = NULL,
                           save_path = NULL, axis = TRUE) {
  .check_package("circlize")
  sectors <- if (is.matrix(x)) union(rownames(x), colnames(x)) else
    unique(c(as.character(x[[1]]), as.character(x[[2]])))
  sectors <- c(names(grid_col)[names(grid_col) %in% sectors],
               setdiff(sectors, names(grid_col)))
  grid_col <- grid_col[sectors]

  base_pt <- .spaomni_opt("base_size")
  lab_pt <- base_pt - 1.5
  axis_pt <- 7.5
  label_in <- .text_width_in(sectors, lab_pt)
  side <- max(6.5, min(10, 5 + 2 * label_in))
  width <- side
  height <- side + 0.5

  draw <- function() {
    dev_in <- grDevices::dev.size("in")
    pt_dev <- graphics::par("ps")
    if (!is.finite(pt_dev) || pt_dev <= 0) pt_dev <- 12
    cap_lines <- if (is.null(caption)) character(0) else {
      chars <- floor((dev_in[1] - 0.4) * 72 / (0.5 * (base_pt - 2)))
      strwrap(caption, width = max(40, chars))
    }
    cap_cex <- (base_pt - 2) / pt_dev
    op <- graphics::par(mar = c(0, 0, 0, 0),
                        oma = c(0.6 + 1.15 * length(cap_lines) * cap_cex, 0.3,
                                2.2 * (base_pt + 1) / pt_dev, 0.3),
                        xpd = NA)
    on.exit(graphics::par(op), add = TRUE)
    on.exit(circlize::circos.clear(), add = TRUE)
    csi <- graphics::par("csi")
    oma_in <- graphics::par("omi")
    r_in <- min(dev_in[1] - oma_in[2] - oma_in[4],
                dev_in[2] - oma_in[1] - oma_in[3]) / 2
    axis_in <- if (isTRUE(axis)) 0.2 else 0.04
    h_lab <- min(0.4, (label_in + axis_in + 0.1) / r_in)
    circlize::circos.clear()
    circlize::circos.par(start.degree = 90, gap.degree = 2.5,
                         track.margin = c(0.004, 0.004),
                         cell.padding = c(0, 0, 0, 0),
                         points.overflow.warning = FALSE)
    circlize::chordDiagram(
      x, order = sectors, grid.col = grid_col, transparency = 0.35,
      directional = 1, direction.type = c("diffHeight", "arrows"),
      link.arr.type = "big.arrow", link.sort = TRUE,
      link.largest.ontop = TRUE,
      annotationTrack = "grid", annotationTrackHeight = 0.045,
      preAllocateTracks = list(track.height = h_lab))
    lab_cex <- lab_pt / pt_dev
    off_frac <- axis_in / (h_lab * r_in)
    circlize::circos.track(track.index = 1, bg.border = NA,
      panel.fun = function(xx, yy) {
        xlim <- circlize::get.cell.meta.data("xlim")
        ylim <- circlize::get.cell.meta.data("ylim")
        circlize::circos.text(
          mean(xlim), ylim[1] + off_frac * diff(ylim),
          circlize::get.cell.meta.data("sector.index"),
          facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5),
          cex = lab_cex)
      })
    if (isTRUE(axis)) {
      circlize::circos.track(track.index = 2, bg.border = NA,
        panel.fun = function(xx, yy) {
          xlim <- circlize::get.cell.meta.data("xlim")
          deg <- abs(diff(circlize::get.cell.meta.data("xplot")))
          if (deg < 16) return(invisible(NULL))
          br <- pretty(c(0, xlim[2]), n = max(2, floor(deg / 20)))
          br <- br[br >= xlim[1] & br <= xlim[2]]
          if (length(br) < 2L) return(invisible(NULL))
          circlize::circos.axis(
            h = "top", major.at = br,
            labels = format(br, big.mark = ",", trim = TRUE),
            minor.ticks = 0, labels.cex = axis_pt / pt_dev,
            labels.niceFacing = TRUE, lwd = 0.6,
            major.tick.length = circlize::mm_y(0.8))
        })
    }
    graphics::mtext(title, side = 3, outer = TRUE, adj = 0, at = 0.02,
                    line = 0.55 * (base_pt + 1) / pt_dev,
                    cex = (base_pt + 1) / pt_dev, font = 2)
    for (i in seq_along(cap_lines)) {
      graphics::mtext(cap_lines[i], side = 1, outer = TRUE, adj = 0, at = 0.02,
                      line = 0.1 + (i - 1) * 1.15 * cap_cex,
                      cex = cap_cex, col = "grey30")
    }
    invisible(NULL)
  }

  if (is.null(save_path)) {
    draw()
  } else {
    .spaomni_save_base_plot(draw, save_path, width = width, height = height)
  }
  invisible(c(width = width, height = height))
}


#' Radar Plot of Niche Characteristics
#'
#' Radar/spider plot comparing characteristics across niches.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param features Characteristics to plot (gene expression or metadata)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_radar(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_radar <- function(obj,
                              niche_col = "spatial_niche",
                              features,
                        save_path = NULL) {

  .validate_seurat(obj)
  .check_package("ggradar")
  .validate_meta_col(obj, niche_col, "niche_col")

  niches <- .plot_level_order(obj@meta.data[[niche_col]])
  expr_mat <- SeuratObject::GetAssayData(obj, layer = "data")

  features <- unique(as.character(features))
  missing_f <- setdiff(features, rownames(expr_mat))
  if (length(missing_f) > 0) {
    .msg("warn", "Feature(s) not in the assay and skipped: ",
         paste(missing_f, collapse = ", "))
    features <- setdiff(features, missing_f)
  }
  if (length(features) < 3L) {
    stop("A radar chart needs at least 3 features present in the assay; ",
         length(features), " remain.", call. = FALSE)
  }

  # features x niches
  mean_expr <- vapply(niches, function(nv) {
    cells <- which(obj@meta.data[[niche_col]] == nv)
    Matrix::rowMeans(expr_mat[features, cells, drop = FALSE])
  }, numeric(length(features)))
  dimnames(mean_expr) <- list(features, niches)

  # ggradar draws every axis on a shared [0, 1] grid, so each feature is
  # min-max scaled across niches. The previous code used scale(), whose
  # z-scores are negative by construction, and ggradar rejected them with
  # "'plot.data' contains value(s) < centre.y".
  lo   <- apply(mean_expr, 1, min)
  span <- apply(mean_expr, 1, max) - lo
  flat <- span <= .Machine$double.eps
  if (any(flat)) {
    .msg("warn", "Dropping ", sum(flat), " feature(s) with identical mean ",
         "expression in every niche: ", paste(features[flat], collapse = ", "))
    mean_expr <- mean_expr[!flat, , drop = FALSE]
    lo <- lo[!flat]; span <- span[!flat]
  }
  if (nrow(mean_expr) < 3L) {
    stop("Fewer than 3 features vary across niches; a radar chart would be ",
         "degenerate.", call. = FALSE)
  }

  radar_data <- data.frame(niche = niches,
                           t((mean_expr - lo) / span),
                           check.names = FALSE, stringsAsFactors = FALSE)

  # Niche colours from the object, so each niche keeps its map colour.
  niche_cols <- .resolve_spaomni_colors(obj, niche_col)[niches]
  bs <- .spaomni_opt("base_size")
  p <- ggradar::ggradar(
    radar_data,
    group.line.width = 0.8,
    group.point.size = 2,
    group.colours = unname(niche_cols),
    background.circle.colour = "white",
    axis.line.colour = "grey80",
    gridline.min.colour = "grey70",
    gridline.mid.colour = "grey70",
    gridline.max.colour = "grey70",
    axis.label.size = (bs - 1.5) / ggplot2::.pt,
    grid.label.size = (bs - 2.5) / ggplot2::.pt,
    legend.title = .pretty_label(niche_col),
    legend.text.size = bs - 1.5,
    legend.position = "right",
    line.alpha = 0.9, point.alpha = 0.95
  ) +
    # ggradar's own plot.title is rendered at a fixed, very large size and ran
    # off the canvas; set it through the normal theme instead.
    ggplot2::labs(title = "Niche marker profiles",
                  subtitle = "Mean expression per niche, min-max scaled across niches") +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(size = bs + 1, face = "bold",
                                            hjust = 0),
      plot.subtitle = ggplot2::element_text(size = bs - 1, colour = "grey30",
                                            hjust = 0),
      plot.title.position = "plot",
      legend.title  = ggplot2::element_text(size = bs - 0.5),
      legend.text   = ggplot2::element_text(size = bs - 1.5),
      legend.key.size = grid::unit(bs * 1.05, "pt"),
      plot.margin = ggplot2::margin(8, 10, 8, 8))

  # The radar itself is square; the canvas adds the legend and the room the
  # outermost gene names need on either side.
  leg_in <- .legend_width_in(niches, title = .pretty_label(niche_col)) + 0.4
  lab_in <- .text_width_in(rownames(mean_expr), bs - 1.5)
  p <- .save_plot_if_requested(p, save_path,
                               width = 5.2 + 2 * lab_in * 0.5 + leg_in,
                               height = 5.8)
  p
}


#' Comprehensive Niche Summary Figure
#'
#' Multi-panel summary figure combining spatial distribution, composition, and markers.
#'
#' @param obj A Seurat object with spatial_niche metadata
#' @param niche_col Character, metadata column for niche labels
#' @param group_by Character, metadata column for cell type classification
#' @param pt.size Point size for the spatial panel. If \code{NULL} (default) it
#'   is scaled to the number of cells.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A patchwork multi-panel figure
#'
#'
#' @examples
#' \dontrun{
#' p <- plot_st_niche_summary(st_obj)
#' print(p)
#' }
#' @export
plot_st_niche_summary <- function(obj,
                                niche_col = "spatial_niche",
                                group_by = "cell_type",
                                pt.size = NULL,
                        save_path = NULL) {

  .validate_seurat(obj)
  .check_package("patchwork")
  user_pt <- pt.size

  # Panel geometry: the map keeps the section's aspect ratio in a ~5.4 in wide
  # slot; the size bars sit beside it and the composition bars span the width.
  coords <- .get_spatial_coords(obj)
  dx <- diff(range(coords$x, na.rm = TRUE)); dy <- diff(range(coords$y, na.rm = TRUE))
  asp <- if (is.finite(dx) && is.finite(dy) && dx > 0 && dy > 0) dy / dx else 1
  map_w <- 5.4
  map_h <- min(max(map_w * asp, 2.6), 6)
  if (map_w * asp > 6) map_w <- 6 / asp
  if (is.null(user_pt)) {
    pt.size <- .auto_pt_size_xy(coords$x, coords$y, width_in = map_w)
  }

  niche_cols <- .resolve_spaomni_colors(obj, niche_col)
  ct_cols <- .resolve_spaomni_colors(obj, group_by)

  # The counts are already in the figure-level subtitle below.
  p1 <- plot_st_niche_spatial(obj, niche_col = niche_col, pt.size = pt.size) +
    ggplot2::labs(subtitle = NULL)
  # Every tick is already named "Niche_n", so an "Niche" axis title under them
  # is ink that says nothing.
  p2 <- plot_st_niche_composition(obj, niche_col = niche_col, group_by = group_by) +
    ggplot2::labs(x = NULL, subtitle = NULL)

  # Niche size
  niche_counts <- table(obj@meta.data[[niche_col]])
  size_df <- data.frame(niche = names(niche_counts),
                        count = as.numeric(niche_counts),
                        stringsAsFactors = FALSE)
  size_df$niche <- factor(size_df$niche, levels = names(niche_cols))
  size_df <- size_df[!is.na(size_df$niche), , drop = FALSE]
  p3 <- ggplot2::ggplot(size_df,
               ggplot2::aes(x = .data$niche, y = .data$count,
                            fill = .data$niche)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_text(ggplot2::aes(label = format(.data$count, big.mark = ",")),
                       vjust = -0.4, size = 2.7, colour = "grey25") +
    # Thousands separators, to match the number printed over each bar.
    ggplot2::scale_y_continuous(labels = scales::label_comma(),
                                expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::scale_fill_manual(values = niche_cols, guide = "none") +
    theme_spaomni(border = FALSE) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(title = "Niche sizes", x = NULL,
                  y = sprintf("Number of %s", .plural(.obs_unit(obj), 2)))

  # Combine plots. The spatial panel carries the niche legend, the composition
  # panel the cell-type legend; collected on the right.
  n_ct <- length(ct_cols)
  leg_in <- max(.legend_width_in(names(ct_cols), ncol = .legend_ncol(n_ct),
                                 title = .pretty_label(group_by)),
                .legend_width_in(names(niche_cols), title = "Niche"))
  comp_h <- 4
  combined <- (p1 + p3 + patchwork::plot_layout(widths = c(map_w, 3.4))) / p2 +
    patchwork::plot_layout(guides = "collect", heights = c(map_h + 0.4, comp_h)) +
    patchwork::plot_annotation(
      title = "Spatial niche summary",
      subtitle = local({
        k <- length(unique(obj@meta.data[[niche_col]]))
        g <- length(unique(obj@meta.data[[group_by]]))
        sprintf("%d %s, %s, %d %s", k, .plural("niche", k),
                .count_label(ncol(obj), .obs_unit(obj)),
                g, .plural("cell type", g))
      }),
      theme = theme_spaomni())

  combined <- .save_plot_if_requested(combined, save_path,
                                      width = map_w + 3.4 + leg_in + 0.9,
                                      height = map_h + comp_h + 1.6)
  combined
}


#' Build the random-walk transition operator \eqn{P = D^{-1} A} from spatial coords.
#' The lazy combination with `alpha` is applied per step in .niche_multiscale().
#' @keywords internal
.niche_diffusion_operator <- function(coords, k = 15) {
  .check_package("FNN")
  n <- nrow(coords)
  nn <- FNN::get.knn(coords, k = min(k, n - 1), algorithm = "kd_tree")
  idx <- nn$nn.index
  i_vec <- rep(seq_len(n), times = ncol(idx))
  j_vec <- as.vector(idx)
  A <- Matrix::sparseMatrix(i = c(i_vec, j_vec), j = c(j_vec, i_vec),
                            x = 1, dims = c(n, n))
  A@x[A@x > 1] <- 1
  deg <- Matrix::rowSums(A)
  deg[deg == 0] <- 1
  Matrix::Diagonal(x = 1 / deg) %*% A
}

#' One-hot encode a categorical vector into a cells x types matrix
#' @keywords internal
.niche_onehot <- function(labels) {
  labels <- as.character(labels)
  types <- .sort_cluster_levels(labels)
  M <- matrix(0, nrow = length(labels), ncol = length(types))
  colnames(M) <- types
  M[cbind(seq_along(labels), match(labels, types))] <- 1
  M
}

#' Transcriptional-program embedding (PCA) for the expression channel
#' @keywords internal
.niche_program_embedding <- function(obj, assay = NULL, n_programs = 20) {
  .safe_require("Seurat")
  if ("pca" %in% names(obj@reductions)) {
    emb <- Seurat::Embeddings(obj, "pca")
    # Asking for more programs than the stored PCA has components is a silent
    # no-op otherwise: n_programs = 30 and 50 return the same 30 columns, so a
    # sweep over that range looks (wrongly) like insensitivity.
    if (n_programs > ncol(emb)) {
      warning("st_define_niche(): n_programs = ", n_programs, " exceeds the ",
              ncol(emb), " components available in reduction 'pca'; using ",
              ncol(emb), ". Re-run st_dimred(npcs = ", n_programs,
              ") first if more transcriptional programs are wanted.",
              call. = FALSE)
    }
    return(emb[, seq_len(min(n_programs, ncol(emb))), drop = FALSE])
  }
  if (is.null(assay)) assay <- Seurat::DefaultAssay(obj)
  expr <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
  hvg <- tryCatch(Seurat::VariableFeatures(obj), error = function(e) character(0))
  if (length(hvg) < 50) {
    gene_var <- apply(as.matrix(expr), 1, stats::var)
    hvg <- names(sort(gene_var, decreasing = TRUE))[seq_len(min(2000, nrow(expr)))]
  }
  hvg <- intersect(hvg, rownames(expr))
  mat <- t(as.matrix(expr[hvg, , drop = FALSE]))
  stats::prcomp(mat, center = TRUE, scale. = FALSE,
                rank. = min(n_programs, ncol(mat) - 1))$x
}

#' Diffuse a feature matrix over P at the requested scales and concatenate.
#' Each step is the lazy random walk X <- (1-alpha)X + alpha*(P X), whose t-step
#' composition approximates the graph heat kernel exp(-tL).
#' @keywords internal
.niche_multiscale <- function(P, X, scales, alpha = 0.5) {
  scales <- sort(unique(scales))
  base_names <- colnames(X)
  if (is.null(base_names)) base_names <- paste0("f", seq_len(ncol(X)))
  out <- vector("list", length(scales))
  Xc <- X
  step <- 0
  for (s in seq_along(scales)) {
    while (step < scales[s]) {
      Xc <- (1 - alpha) * Xc + alpha * (P %*% Xc)
      step <- step + 1
    }
    snap <- as.matrix(Xc)
    colnames(snap) <- paste0(base_names, "_t", scales[s])
    out[[s]] <- snap
  }
  do.call(cbind, out)
}

#' Standardize and weight-fuse the composition + transcriptional blocks
#' @keywords internal
.niche_fuse <- function(C_ms, T_ms, comp_weight = 0.5) {
  z <- function(m) { m <- scale(m); m[is.na(m)] <- 0; m }
  Cz <- z(C_ms)
  if (is.null(T_ms)) return(Cz)
  Tz <- z(T_ms)
  cbind(sqrt(comp_weight) * Cz, sqrt(1 - comp_weight) * Tz)
}

#' Elbow-method automatic niche count on an embedding
#' @keywords internal
.auto_detect_niches <- function(emb, k_max = 10) {
  k_max <- min(k_max, nrow(emb) - 1)
  wss <- sapply(2:k_max, function(k) {
    stats::kmeans(emb, centers = k, nstart = 5, iter.max = 30)$tot.withinss
  })
  elbow <- which.max(diff(diff(wss))) + 2
  max(3, elbow)
}

#' Centroid matrix for a labelling
#' @keywords internal
.niche_centroids <- function(emb, labels) {
  ul <- sort(unique(labels))
  centers <- t(sapply(ul, function(l) colMeans(emb[labels == l, , drop = FALSE])))
  rownames(centers) <- as.character(ul)
  centers
}

#' Soft membership (softmax over -distance^2) and its Shannon-entropy interface score
#' @keywords internal
.niche_soft_membership <- function(emb, centers, bandwidth = c("local", "global")) {
  bandwidth <- match.arg(bandwidth)
  d2 <- matrix(0, nrow = nrow(emb), ncol = nrow(centers))
  for (j in seq_len(nrow(centers))) {
    d2[, j] <- rowSums(sweep(emb, 2, centers[j, ], "-")^2)
  }

  # A single global bandwidth is the median of ALL cell-to-centre distances,
  # which in a high-dimensional fused embedding is far larger than the spread
  # between centres.  Every softmax then flattens to near-uniform: on the
  # evaluation sample the interface entropy saturated at 98.8% of its log(K)
  # ceiling with an IQR of 0.011, i.e. the column carried no information at all.
  # The self-tuning alternative scales each cell by its own nearest-centre
  # distance (Zelnik-Manor & Perona's local scaling), which is what gives the
  # confidence/interface columns usable dynamic range.
  if (bandwidth == "local") {
    sigma2 <- apply(d2, 1, min)
    pos <- sigma2[sigma2 > 0]
    floor_val <- if (length(pos)) stats::quantile(pos, 0.01, names = FALSE) else 1
    if (!is.finite(floor_val) || floor_val <= 0) floor_val <- 1
    sigma2[!is.finite(sigma2) | sigma2 <= 0] <- floor_val
    logits <- -d2 / (2 * sigma2)
  } else {
    sigma2 <- stats::median(d2[d2 > 0])
    if (!is.finite(sigma2) || sigma2 == 0) sigma2 <- 1
    logits <- -d2 / (2 * sigma2)
  }

  logits <- logits - apply(logits, 1, max)
  expv <- exp(logits)
  memb <- expv / rowSums(expv)
  list(membership = memb,
       confidence = apply(memb, 1, max),
       entropy = -rowSums(ifelse(memb > 0, memb * log(memb), 0)))
}

#' Leiden clustering on a feature-space kNN graph of the embedding
#' @keywords internal
.niche_cluster_leiden <- function(emb, k = 15, resolution = 0.5) {
  .check_package("FNN")
  .check_package("igraph")
  n <- nrow(emb)
  nn <- FNN::get.knn(emb, k = min(k, n - 1), algorithm = "kd_tree")
  i_vec <- rep(seq_len(n), times = ncol(nn$nn.index))
  j_vec <- as.vector(nn$nn.index)
  A <- Matrix::sparseMatrix(i = c(i_vec, j_vec), j = c(j_vec, i_vec),
                            x = 1, dims = c(n, n))
  A@x[A@x > 1] <- 1
  g <- igraph::graph_from_adjacency_matrix(A, mode = "undirected")
  # `resolution_parameter` is the deprecated spelling in igraph >= 2.0; use
  # whichever name this build exposes.
  leiden_args <- list(g, objective_function = "modularity")
  res_arg <- intersect(c("resolution", "resolution_parameter"),
                       names(formals(igraph::cluster_leiden)))
  if (length(res_arg) > 0L) leiden_args[[res_arg[1L]]] <- resolution
  do.call(igraph::cluster_leiden, leiden_args)$membership
}


#' Built-in ligand-receptor pairs used by the simple interaction scorer
#' @keywords internal
.niche_lr_pairs <- function() {
  data.frame(
    ligand   = c("TGFB1", "VEGFA", "CXCL12", "CCL19", "PDGFB", "IL6",
                 "TNF", "CD274", "LGALS9", "ICAM1", "WNT5A", "JAG1"),
    receptor = c("TGFBR1", "FLT1", "CXCR4", "CCR7", "PDGFRB", "IL6R",
                 "TNFRSF1A", "PDCD1", "HAVCR2", "ITGAL", "FZD1", "NOTCH1"),
    stringsAsFactors = FALSE
  )
}

#' Simple ligand-receptor co-expression scoring between niches.
#' Score(L,R,src,tgt) = mean(ligand in src) * mean(receptor in tgt).
#' @keywords internal
.compute_simple_interactions <- function(obj, niche_col, group_by) {
  expr <- GetAssayData(obj, layer = "data")
  lr <- .niche_lr_pairs()
  lr <- lr[lr$ligand %in% rownames(expr) & lr$receptor %in% rownames(expr), , drop = FALSE]
  if (nrow(lr) == 0) {
    .msg("warn", "No built-in LR pair found in the data; returning empty result")
    return(data.frame(ligand = character(), receptor = character(),
                      source_niche = character(), target_niche = character(),
                      interaction_score = numeric()))
  }
  niches <- .sort_cluster_levels(obj@meta.data[[niche_col]])
  niche_ids <- obj@meta.data[[niche_col]]

  mean_by_niche <- function(gene) {
    vapply(niches, function(nv) mean(expr[gene, niche_ids == nv]), numeric(1))
  }
  lig_means <- t(vapply(lr$ligand, mean_by_niche, numeric(length(niches))))
  rec_means <- t(vapply(lr$receptor, mean_by_niche, numeric(length(niches))))
  colnames(lig_means) <- colnames(rec_means) <- niches

  res <- list()
  for (p in seq_len(nrow(lr))) {
    for (src in niches) {
      for (tgt in niches) {
        score <- lig_means[p, src] * rec_means[p, tgt]
        if (score > 0) {
          res[[length(res) + 1]] <- data.frame(
            ligand = lr$ligand[p], receptor = lr$receptor[p],
            source_niche = src, target_niche = tgt,
            interaction_score = score, stringsAsFactors = FALSE)
        }
      }
    }
  }
  do.call(rbind, res)
}

#' Run CellChat for niches (best-effort; falls back to simple scoring).
#' @keywords internal
.run_cellchat_niche <- function(obj, niche_col, group_by) {
  tryCatch({
    .msg("warn", "CellChat detected, but niche-level CellChat is heavy; using simple LR scoring")
    .compute_simple_interactions(obj, niche_col, group_by)
  }, error = function(e) .compute_simple_interactions(obj, niche_col, group_by))
}

#' Compute spatial niche-to-niche adjacency counts from a kNN graph
#' @keywords internal
.compute_niche_adjacency <- function(coords, niches, k = 10) {
  .check_package("FNN")
  coords <- as.matrix(coords[, c("x", "y")])
  niches <- as.character(niches)
  unique_niches <- .sort_cluster_levels(niches)
  n_niches <- length(unique_niches)

  adjacency <- matrix(0, nrow = n_niches, ncol = n_niches,
                      dimnames = list(unique_niches, unique_niches))
  nn <- FNN::get.knn(coords, k = min(k, nrow(coords) - 1), algorithm = "kd_tree")
  idx <- nn$nn.index

  # The double loop is n_cells x k R-level iterations (1.9 x 10^6 here); count
  # the same off-diagonal pairs with tabulate() in one pass instead.
  code <- match(niches, unique_niches)
  a <- rep(code, times = ncol(idx))
  b <- code[as.vector(idx)]
  keep <- !is.na(a) & !is.na(b) & a != b
  adjacency[] <- tabulate((b[keep] - 1L) * n_niches + a[keep],
                          nbins = n_niches * n_niches)
  adjacency
}
