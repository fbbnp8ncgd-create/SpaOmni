#' Spatial Proteomics Niche Analysis Module (Cellular-Contact & Functional-State)
#' @description Core functions for analyzing protein-based spatial niches in
#'   spatial proteomics data. The niche-definition engine (\code{sp_define_niche})
#'   uses the Cellular-Contact & functional-state (CCX) algorithm: a Delaunay
#'   cell-contact graph fusing neighborhood cell-type composition, neighborhood
#'   functional marker-state, and second-order co-occurrence motifs, plus a
#'   tissue mixing index. See the package vignette for the rationale.
#' @importFrom Matrix Diagonal rowSums rowMeans sparseMatrix t
#' @importFrom stats kmeans quantile median
#' @name sp_niche
#' @keywords internal
NULL

# ============================================================================
# ANALYSIS FUNCTIONS
# ============================================================================

#' Define Spatial Protein Niches (Cellular-Contact & Functional-State)
#'
#' Identify spatial proteomics niches with the CCX algorithm. Instead of a
#' fixed-k composition histogram, CCX builds a Delaunay cell-contact graph
#' (reflecting real juxtacrine neighborhoods, adaptive to local cell density)
#' and fuses three channels: neighborhood cell-type composition, neighborhood
#' functional marker-state (mean protein intensity of the surrounding cells),
#' and second-order cell-type co-occurrence motifs. It also stores a per-cell
#' tissue mixing index (heterotypic contact ratio).
#'
#' The interface is backward compatible: the original arguments
#' (\code{group_by, k, n_niches, method, assay}) keep their meaning and the
#' result is still written to \code{sp_niche}. New arguments are optional.
#'
#' @param obj A Seurat object with spatial coordinates and protein expression data
#' @param group_by Column in metadata defining cell type annotations (default: "sp_cell_type")
#' @param k Number of nearest neighbors when \code{graph = "knn"} (default: 15)
#' @param n_niches Number of niches to identify. If NULL, determined automatically (default: NULL)
#' @param method Clustering method: "kmeans" or "leiden" (default: "kmeans")
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)};
#'   compatible with Akoya/CODEX/IMC/MIBI/Protein assays.
#' @param graph Contact-graph type: "delaunay" (recommended) or "knn"
#'   (default: "delaunay").
#' @param max_dist Numeric or NULL. Prune contact edges longer than this. If
#'   NULL, uses the 95th percentile of Delaunay edge lengths.
#' @param markers Character vector of functional markers for the state channel.
#'   If NULL, uses all features of \code{assay}.
#' @param use_motifs Logical. Include the second-order co-occurrence motif
#'   channel (default: TRUE).
#' @param comp_weight,state_weight,motif_weight Relative channel weights,
#'   re-normalized internally (defaults 0.4 / 0.4 / 0.2).
#' @param resolution Resolution for Leiden clustering (default: 0.5).
#' @param seed Random seed (default: 42).
#'
#' @return Seurat object with "sp_niche" added to metadata, plus
#'   \code{niche_mixing} (heterotypic contact ratio). The fused embedding is
#'   stored in \code{obj@misc$ccx_embedding} and the contact graph in
#'   \code{obj@misc$ccx_graph}.
#'
#' @export
#' @examples
#' \dontrun{
#' obj <- sp_define_niche(obj, group_by = "sp_cell_type", method = "kmeans")
#' obj <- sp_define_niche(obj, group_by = "phenotype", graph = "delaunay")
#' }
sp_define_niche <- function(obj, group_by = "sp_cell_type", k = 15, n_niches = NULL,
                            method = c("kmeans", "leiden"), assay = NULL,
                            graph = c("delaunay", "knn"), max_dist = NULL,
                            markers = NULL, use_motifs = TRUE,
                            comp_weight = 0.4, state_weight = 0.4, motif_weight = 0.2,
                            resolution = 0.5, seed = 42) {
  method <- match.arg(method)
  graph <- match.arg(graph)
  .validate_seurat(obj)
  .check_package("Matrix")
  .set_seed(seed)

  # `k` only enters the kNN graph.  Under the default Delaunay contact graph it
  # is inert -- k = 6 and k = 50 give bit-identical output -- and users have no
  # way to notice they are tuning a dead parameter, so say so.
  if (!missing(k) && identical(graph, "delaunay")) {
    warning("sp_define_niche(): `k` is ignored when graph = 'delaunay' (the ",
            "contact graph has no neighbour count to set). Pass ",
            "graph = 'knn' to make `k` take effect, or drop the argument.",
            call. = FALSE)
  }

  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, group_by, "group_by")
  .validate_sp_coords(obj)

  # Parameter checks (fail loudly, never silently).
  if (!is.numeric(k) || length(k) != 1 || k < 1 || k >= ncol(obj)) {
    stop("'k' must be a single integer with 1 <= k < ncol(obj) (", ncol(obj),
         ").", call. = FALSE)
  }
  w <- c(comp_weight, state_weight, motif_weight)
  if (any(w < 0)) stop("Channel weights must be non-negative.", call. = FALSE)
  if (sum(w) <= 0) {
    stop("At least one of comp_weight/state_weight/motif_weight must be > 0.",
         call. = FALSE)
  }
  .msg("Defining spatial protein niches (CCX: contact + functional state)...")

  coords <- as.matrix(.get_spatial_coords(obj)[, c("x", "y")])

  # Contact graph (Delaunay, distance-pruned) + neighbor-averaging operator
  .msg(paste("Building", graph, "contact graph"))
  A <- .ccx_contact_graph(coords, graph = graph, k = k, max_dist = max_dist)
  Nrow <- .ccx_row_normalize(A)

  cell_types <- as.character(obj@meta.data[[group_by]])
  M <- .niche_onehot(cell_types)

  # Channel 1: neighborhood composition
  comp <- as.matrix(Nrow %*% M)
  colnames(comp) <- paste0("comp_", colnames(M))

  # Channel 2: neighborhood functional marker-state
  prot <- .get_sp_expression(obj, assay = assay, layer = "data")
  if (is.null(markers)) markers <- rownames(prot)
  markers <- intersect(markers, rownames(prot))
  if (length(markers) == 0) {
    stop("No valid functional markers found in assay '", assay,
         "'. Provide 'markers' present in the assay.", call. = FALSE)
  }
  state <- as.matrix(Nrow %*% Matrix::t(prot[markers, , drop = FALSE]))
  colnames(state) <- paste0("state_", markers)

  # Channel 3: second-order co-occurrence motifs
  motif <- if (use_motifs) .ccx_motif_features(A, M) else NULL

  # Per-cell mixing index
  obj$niche_mixing <- .ccx_mixing_index(A, cell_types)

  # Fuse channels and cluster
  emb <- .ccx_fuse(comp, state, motif, w = c(comp_weight, state_weight, motif_weight))

  if (method == "kmeans") {
    if (is.null(n_niches)) {
      n_niches <- .auto_detect_niches(emb)
      .msg(paste("Auto-detected", n_niches, "niches"))
    }
    niches <- stats::kmeans(emb, centers = n_niches, nstart = 10, iter.max = 50)$cluster
  } else {
    niches <- .niche_cluster_leiden(emb, k = k, resolution = resolution)
  }

  obj@meta.data$sp_niche <- paste0("Niche_", niches)
  obj@misc$ccx_embedding <- emb
  obj@misc$ccx_graph <- A

  # Persist the full CCX configuration for reproducibility.
  obj@misc$sp_niche <- list(
    assay      = assay,
    group_by   = group_by,
    graph      = graph,
    k          = k,
    max_dist   = max_dist,
    method     = method,
    resolution = resolution,
    weights    = c(comp = comp_weight, state = state_weight, motif = motif_weight),
    use_motifs = use_motifs,
    markers    = markers,
    seed       = seed,
    embedding  = emb,
    graph_adj  = A
  )

  .msg(paste("Defined", length(unique(niches)), "spatial protein niches; median mixing =",
             round(stats::median(obj$niche_mixing), 3)), type = "success")

  return(obj)
}

#' Find Spatial Niche Protein Markers (Exploratory)
#'
#' Identify candidate protein markers that distinguish each spatial niche via a
#' one-vs-rest screen. This is an \emph{exploratory marker discovery} step, not
#' formal differential expression; validate hits with a dedicated statistical
#' workflow before reporting.
#'
#' @param obj A Seurat object with sp_niche metadata
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#' @param test Statistical test: "wilcox", "t", or "negbinom" (default: "wilcox")
#' @param top_n Number of top markers to return per niche (default: 10)
#'
#' @return List with marker proteins per niche
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' markers <- sp_niche_markers(sp_obj)
#' head(markers)
#' }
#' @export
sp_niche_markers <- function(obj, niche_col = "sp_niche", assay = NULL,
                            test = "wilcox", top_n = 10) {
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, niche_col, "niche_col")

  obj <- Seurat::SetIdent(obj, value = niche_col)

  niches <- unique(obj@meta.data[[niche_col]])
  markers_list <- list()

  for (niche in niches) {
    tryCatch({
      markers <- Seurat::FindMarkers(obj, ident.1 = niche, assay = assay,
                                    test.use = test, min.pct = 0.1)

      if (nrow(markers) > 0) {
        markers <- markers[order(markers$avg_log2FC, decreasing = TRUE), ]
        markers_list[[niche]] <- head(markers, top_n)
      }
    }, error = function(e) {
      .msg("warn", paste("Could not compute markers for", niche))
    })
  }

  .msg(paste("Identified markers for", length(markers_list), "niches"))
  return(markers_list)
}

#' Pathway Analysis per Spatial Niche
#'
#' Performs genuine GO over-representation analysis on the protein markers of
#' each spatial niche via \code{\link{sp_enrichment_go}}
#' (\code{clusterProfiler::enrichGO}). For every niche, the niche marker
#' proteins (from \code{sp_niche_markers}) are mapped to genes and tested for
#' GO term enrichment.
#'
#' @param obj A Seurat object with sp_niche metadata
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param species Species for pathway mapping: "human" or "mouse" (default: "human")
#' @param ont GO ontology to test: "BP", "CC", "MF" or "ALL" (default: "BP")
#' @param pvalue_cutoff Adjusted p-value cutoff for enrichment (default: 0.05)
#' @param top_n Number of marker proteins per niche to use (default: 50)
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#'
#' @return Named list (one element per niche). Each element is a list with:
#'   \code{proteins} (marker proteins tested), \code{n_markers},
#'   \code{enrichment} (the \code{enrichResult} object, or NULL if none),
#'   and \code{table} (a tidy data.frame of enriched terms with columns
#'   ID, Description, pvalue, p.adjust, Count).
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' enrich <- sp_niche_pathway(sp_obj)
#' enrich[[1]]$table
#' }
#' @export
sp_niche_pathway <- function(obj, niche_col = "sp_niche", species = "human",
                             ont = "BP", pvalue_cutoff = 0.05, top_n = 50,
                             assay = NULL) {
  .validate_seurat(obj)
  .check_package("clusterProfiler", "sp_niche_pathway")
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, niche_col, "niche_col")

  # Get niche markers (proteins) and run real GO enrichment per niche
  markers <- sp_niche_markers(obj, niche_col = niche_col, assay = assay,
                              top_n = top_n)

  pathway_results <- list()
  niches <- unique(obj@meta.data[[niche_col]])

  for (niche in niches) {
    if (!niche %in% names(markers)) next

    marker_proteins <- rownames(markers[[niche]])
    if (length(marker_proteins) == 0) next

    enr <- tryCatch(
      sp_enrichment_go(
        protein_list = marker_proteins,
        species      = species,
        ont          = ont,
        pvalueCutoff = pvalue_cutoff,
        # IMC / CODEX panels are small; alias mapping recovers most antibodies,
        # but niche marker subsets can still be <5 mappable genes.
        min_mapped   = 3
      ),
      error = function(e) {
        .msg("warn", paste0("GO enrichment failed for niche '", niche, "': ",
                    conditionMessage(e)))
        NULL
      }
    )

    enr_tbl <- if (!is.null(enr) && nrow(as.data.frame(enr)) > 0) {
      df <- as.data.frame(enr)
      keep <- intersect(c("ID", "Description", "pvalue", "p.adjust", "Count"),
                        colnames(df))
      df[, keep, drop = FALSE]
    } else {
      data.frame(ID = character(), Description = character(),
                 pvalue = numeric(), p.adjust = numeric(), Count = integer(),
                 stringsAsFactors = FALSE)
    }

    pathway_results[[niche]] <- list(
      proteins   = marker_proteins,
      n_markers  = length(marker_proteins),
      enrichment = enr,
      table      = enr_tbl
    )
  }

  .msg(paste("Computed GO enrichment for", length(pathway_results), "niches"))
  return(pathway_results)
}

#' Compute Spatial Niche Similarity
#'
#' Calculate similarity between niches based on cell type composition or protein expression.
#' Returns a symmetric similarity matrix for niche-to-niche comparisons.
#'
#' @param obj A Seurat object with sp_niche metadata
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param group_by Cell type column for composition-based similarity (default: "sp_cell_type")
#'
#' @return Symmetric matrix of niche-to-niche similarities
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' sim_mat <- sp_niche_similarity(sp_obj)
#' print(sim_mat)
#' }
#' @export
sp_niche_similarity <- function(obj, niche_col = "sp_niche", group_by = "sp_cell_type") {
  .validate_seurat(obj)
  .validate_meta_col(obj, niche_col, "niche_col")
  .validate_meta_col(obj, group_by, "group_by")

  niches <- unique(obj@meta.data[[niche_col]])
  n_niches <- length(niches)

  # Build composition vectors for each niche
  composition_list <- list()

  for (niche in niches) {
    cells_in_niche <- which(obj@meta.data[[niche_col]] == niche)
    types_in_niche <- obj@meta.data[cells_in_niche, group_by]

    type_counts <- table(types_in_niche)
    type_props <- as.numeric(type_counts) / length(types_in_niche)
    names(type_props) <- names(type_counts)

    composition_list[[niche]] <- type_props
  }

  # Compute pairwise Jaccard similarities
  similarity_matrix <- matrix(0, nrow = n_niches, ncol = n_niches)
  rownames(similarity_matrix) <- niches
  colnames(similarity_matrix) <- niches

  for (i in seq_len(n_niches)) {
    for (j in seq_len(n_niches)) {
      v1 <- composition_list[[i]]
      v2 <- composition_list[[j]]
      all_types <- unique(c(names(v1), names(v2)))

      v1_full <- setNames(rep(0, length(all_types)), all_types)
      v2_full <- setNames(rep(0, length(all_types)), all_types)
      v1_full[names(v1)] <- v1
      v2_full[names(v2)] <- v2

      intersection <- sum(pmin(v1_full, v2_full))
      union <- sum(pmax(v1_full, v2_full))
      similarity_matrix[i, j] <- if (union > 0) intersection / union else 0
    }
  }

  .msg("Computed niche similarity matrix")
  return(similarity_matrix)
}

# ============================================================================
# PLOT FUNCTIONS
# ============================================================================

#' Plot Spatial Niche Map
#'
#' Visualize niche assignments on spatial coordinates with color-coded regions.
#' Shows spatial distribution and heterogeneity of niches.
#'
#' @param obj A Seurat object with sp_niche and spatial coordinates
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param pt.size Numeric or NULL. Point size. When NULL (default) the size is
#'   derived from the number of cells so that dense single-cell sections stay
#'   legible instead of collapsing into invisible dust.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#' @param alpha Numeric in [0, 1]. Point opacity (default: 0.9).
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object of spatial niche map
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_spatial(sp_obj)
#' print(p)
#' # Save with white background
#' plot_sp_niche_spatial(sp_obj, save_path = "out/plot_sp_niche_spatial.png")
#' }
#' @export
plot_sp_niche_spatial <- function(obj, niche_col = "sp_niche", pt.size = NULL,
                                  alpha = 0.9, colors = NULL,
                                  save_path = NULL) {
  .plot_xy_discrete_st_style(
    obj = obj,
    group_by = niche_col,
    # NULL, not "Spatial Distribution - sp_niche": the helper builds "SP niche
    # in situ" from the column name, which reads as English rather than as the
    # name of a metadata field.
    title = NULL,
    pt.size = pt.size,
    alpha = alpha,
    colors = colors,
    save_path = save_path
  )
}

#' Plot Niche UMAP
#'
#' Visualize niches in UMAP space using protein expression coordinates.
#' Shows niche identity in reduced dimensional space.
#'
#' @param obj A Seurat object with sp_niche and UMAP reduction
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param pt.size Point size (default: 1.5)
#' @param assay Assay to use for reduction lookup. If NULL, the default assay.
#' @param reduction Character or NULL. Reduction name; auto-detected if NULL.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object of UMAP plot
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_umap(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_umap <- function(obj, niche_col = "sp_niche", pt.size = NULL,
                               assay = NULL, reduction = NULL, colors = NULL,
                               save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)
  .safe_require("Seurat", "plot_sp_niche_umap")
  .safe_require("ggplot2", "plot_sp_niche_umap")
  .validate_meta_col(obj, niche_col, "niche_col")

  red <- .sp_pick_reduction(obj, "umap", assay = assay, reduction = reduction)
  colors <- .resolve_spaomni_colors(obj, niche_col, colors)

  p <- Seurat::DimPlot(
    obj,
    reduction = red,
    group.by = niche_col,
    pt.size = pt.size,
    cols = colors
  ) +
    ggplot2::labs(
      # "UMAP" is the method, not the finding; and DimPlot labels the axes with
      # the reduction key ("SPUMAP_1"), which is a Seurat internal.
      title = sprintf("%s on the UMAP", .pretty_label(niche_col)),
      subtitle = sprintf("%s in %d %s", .count_label(ncol(obj), .obs_unit(obj)),
                         length(colors),
                         .plural(.lower_first(.pretty_label(niche_col)),
                                 length(colors))),
      x = "UMAP 1", y = "UMAP 2", color = .pretty_label(niche_col)) +
    ggplot2::guides(colour = .discrete_legend(length(colors))) +
    .theme_embedding()

  cv <- .embedding_canvas(names(colors))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}

#' Plot Niche Composition
#'
#' Stacked bar plot showing cell type composition within each niche.
#' Visualizes the cellular heterogeneity of niches.
#'
#' @param obj A Seurat object with sp_niche and cell type metadata
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param group_by Cell type column (default: "sp_cell_type")
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object of stacked bar plot
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_composition(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_composition <- function(obj, niche_col = "sp_niche",
                                      group_by = "sp_cell_type",
                                      colors = NULL, save_path = NULL) {
  .validate_seurat(obj)
  .validate_meta_col(obj, niche_col, "niche_col")
  .validate_meta_col(obj, group_by, "group_by")

  # Keyed on the sorted level names so a cell type keeps its colour across the
  # composition bars, the alluvial and the spatial map of the same run.
  if (is.null(colors)) colors <- .group_colors(obj@meta.data[[group_by]])

  composition_table <- table(obj@meta.data[[niche_col]], obj@meta.data[[group_by]])
  composition_df <- as.data.frame.table(composition_table)
  colnames(composition_df) <- c("niche", "cell_type", "count")

  composition_df <- dplyr::ungroup(
    dplyr::mutate(
      dplyr::group_by(composition_df, niche),
      prop = count / sum(count)
    )
  )

  niche_lv <- .plot_level_order(composition_df$niche)
  composition_df$niche <- factor(composition_df$niche, levels = niche_lv)
  composition_df$cell_type <- factor(composition_df$cell_type,
                                     levels = names(colors))

  # A niche built from 229 cells and one built from 5,000 make bars of the same
  # height; the size has to be on the axis or the reader over-reads the small one.
  niche_n <- tapply(composition_df$count, composition_df$niche, sum)
  axis_lab <- stats::setNames(
    sprintf("%s (%s)", niche_lv,
            format(as.integer(niche_n[niche_lv]), big.mark = ",", trim = TRUE)),
    niche_lv)

  p <- ggplot2::ggplot(composition_df,
                       ggplot2::aes(x = .data$niche, y = .data$prop,
                                    fill = .data$cell_type)) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::scale_x_discrete(labels = axis_lab) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::scale_fill_manual(values = colors, name = .pretty_label(group_by)) +
    .theme_st_classic() +
    ggplot2::labs(
      title = sprintf("%s composition of each %s", .pretty_label(group_by),
                      .lower_first(.pretty_label(niche_col))),
      subtitle = sprintf(
        "%s in %d %s; the count beside each label is its size",
        .count_label(sum(composition_df$count), .obs_unit(obj)),
        length(niche_lv), .plural("niche", length(niche_lv))),
      x = NULL, y = "Share of cells") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid.major.x = ggplot2::element_blank())

  p <- .save_plot_if_requested(p, save_path,
                          width = max(6.5, 0.45 * length(niche_lv) + 3.4),
                          height = 5.4)
  p
}

#' Plot Niche Alluvial Flow
#'
#' Alluvial diagram showing flows between cell types and niches.
#' Reveals how cell types distribute across niches.
#'
#' @param obj A Seurat object with sp_niche and cell type metadata
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param group_by Cell type column (default: "sp_cell_type")
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object of alluvial plot
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_alluvial(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_alluvial <- function(obj, niche_col = "sp_niche",
                                   group_by = "sp_cell_type", colors = NULL,
                                   save_path = NULL) {
  .validate_seurat(obj)
  .check_package("ggalluvial")
  .validate_meta_col(obj, niche_col, "niche_col")
  .validate_meta_col(obj, group_by, "group_by")

  colors <- .resolve_spaomni_colors(obj, niche_col, colors)

  flow_df <- as.data.frame(
    table(obj@meta.data[[group_by]], obj@meta.data[[niche_col]]),
    stringsAsFactors = FALSE
  )
  colnames(flow_df) <- c("cell_type", "niche", "count")

  p <- .alluvial_flow_plot(
    flow_df, left = "cell_type", right = "niche", count = "count",
    left_lab = .pretty_label(group_by), right_lab = .pretty_label(niche_col),
    fill_by = "niche",
    colors = colors, fill_lab = .pretty_label(niche_col),
    title = "Cell type to niche flow",
    subtitle = paste0("Ribbon width is the number of cells (n = ",
                      format(sum(flow_df$count), big.mark = ","), ")")
  )

  sz <- attr(p, "spaomni_size")
  return(.save_plot_if_requested(p, save_path, width = sz[1], height = sz[2]))
}

#' Plot Niche Protein Violin
#'
#' Violin plots of protein expression across niches.
#' Shows marker protein distributions within and across niches.
#'
#' @param obj A Seurat object with sp_niche and protein expression
#' @param features Protein features to plot
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object of violin plot
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_protein_violin(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_protein_violin <- function(obj, features, niche_col = "sp_niche",
                                         assay = NULL, colors = NULL,
                                         save_path = NULL) {
  .validate_seurat(obj)
  .validate_meta_col(obj, niche_col, "niche_col")

  colors <- .resolve_spaomni_colors(obj, niche_col, colors)
  assay <- .resolve_sp_assay(obj, assay)

  expr_data <- .get_sp_expression(obj, features, assay)
  # .get_sp_expression() returns rows in assay order; the caller listed the
  # panel in the order they mean it to be read.
  feats <- rownames(expr_data)
  feats <- c(intersect(as.character(features), feats), setdiff(feats, features))
  expr_data <- expr_data[feats, , drop = FALSE]
  n_cells <- ncol(expr_data)

  niche_lv <- .plot_level_order(obj@meta.data[[niche_col]])
  plot_data <- data.frame(
    niche = factor(rep(as.character(obj@meta.data[[niche_col]]),
                       times = length(feats)), levels = niche_lv),
    feature = factor(rep(feats, each = n_cells), levels = feats),
    expression = as.vector(t(as.matrix(expr_data)))
  )
  plot_data <- plot_data[!is.na(plot_data$niche), , drop = FALSE]

  n_feat <- length(feats)
  ncol_facet <- min(n_feat, if (n_feat <= 4L) n_feat else ceiling(sqrt(n_feat)))

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$niche, y = .data$expression,
                                               fill = .data$niche)) +
    # scale = "width": with unequal niche sizes the default area scaling made a
    # 229-cell niche a sliver next to a 5,000-cell one, which is a statement
    # about how many cells there are, not about how they express the protein.
    ggplot2::geom_violin(scale = "width", width = 0.85, alpha = 0.85,
                         linewidth = 0.2, colour = "grey30", trim = TRUE) +
    ggplot2::stat_summary(fun = stats::median, geom = "point", size = 0.9,
                          colour = "grey15") +
    ggplot2::facet_wrap(~feature, ncol = ncol_facet, scales = "free_y") +
    # The x axis already names every niche; a legend repeating it in the same
    # order is a second copy of the same labels.
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    .theme_st_classic() +
    ggplot2::labs(
      title = sprintf("Protein expression by %s",
                      .lower_first(.pretty_label(niche_col))),
      subtitle = sprintf(
        "%s in %d %s; violins scaled to equal width, dot is the median",
        .count_label(n_cells, .obs_unit(obj)),
        length(niche_lv), .plural("niche", length(niche_lv))),
      x = .pretty_label(niche_col),
      y = sprintf("%s expression", .pretty_label(assay))) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid.major.x = ggplot2::element_blank())

  p <- .save_plot_if_requested(p, save_path,
    width = max(7, (0.22 * length(niche_lv) + 1.6) * ncol_facet + 0.8),
    height = max(4.2, 2.1 * ceiling(n_feat / ncol_facet) + 1.4))
  p
}

#' Plot Niche Protein Heatmap
#'
#' Heatmap of protein markers across niches.
#' Shows average protein expression patterns per niche.
#'
#' @param obj A Seurat object with sp_niche and protein data
#' @param features Protein features to include. If NULL, uses top markers (default: NULL)
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#' @param top_n Number of top markers per niche if features=NULL (default: 10)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ComplexHeatmap object
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_protein_heatmap(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_protein_heatmap <- function(obj, features = NULL, niche_col = "sp_niche",
                                          assay = NULL, top_n = 10,
                        save_path = NULL) {
  .validate_seurat(obj)
  .check_package("ComplexHeatmap")
  .validate_meta_col(obj, niche_col, "niche_col")
  assay <- .resolve_sp_assay(obj, assay)

  if (is.null(features)) {
    markers <- sp_niche_markers(obj, niche_col = niche_col, assay = assay, top_n = top_n)
    features <- unique(unlist(lapply(markers, rownames)))
  }

  niches <- .plot_level_order(obj@meta.data[[niche_col]])

  # .get_sp_expression returns features x cells
  expr_data <- .get_sp_expression(obj, features, assay)
  feats <- rownames(expr_data)

  # Compute mean expression per niche
  heatmap_data <- matrix(0, nrow = length(feats), ncol = length(niches))
  rownames(heatmap_data) <- feats
  colnames(heatmap_data) <- niches

  for (niche in niches) {
    niche_cells <- which(obj@meta.data[[niche_col]] == niche)
    heatmap_data[, niche] <- Matrix::rowMeans(expr_data[, niche_cells, drop = FALSE], na.rm = TRUE)
  }

  # Z-score across niches per protein (row-wise)
  heatmap_data <- t(scale(t(heatmap_data)))
  heatmap_data[is.na(heatmap_data)] <- 0

  # The package's RdBu ramp, fixed at +/-2, rather than ComplexHeatmap's
  # default: the default rescales to each matrix, so two heatmaps of the same
  # run could show the same z-score in different colours.
  .check_package("circlize")
  n_prot <- nrow(heatmap_data)
  n_niche <- ncol(heatmap_data)
  col_fun <- circlize::colorRamp2(c(-2, 0, 2),
                                  c("#2166AC", "#F7F7F7", "#B2182B"))

  p <- ComplexHeatmap::Heatmap(
    heatmap_data,
    name = "Mean expression\n(z-score across niches)",
    col = col_fun,
    column_title = "Protein expression by niche",
    column_title_gp = grid::gpar(fontsize = 13, fontface = "bold"),
    row_title = sprintf("%d %s", n_prot, .plural("protein", n_prot)),
    row_title_gp = grid::gpar(fontsize = 11),
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_dend_width = grid::unit(10, "mm"),
    column_dend_height = grid::unit(10, "mm"),
    row_names_gp = grid::gpar(fontsize = max(7, min(9.5, 420 / n_prot))),
    column_names_gp = grid::gpar(fontsize = max(7.5, min(10, 220 / n_niche))),
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.4),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8),
      at = c(-2, -1, 0, 1, 2)
    )
  )

  p <- .save_plot_if_requested(p, save_path,
                          width  = max(6.5, 0.30 * n_niche + 4.2),
                          height = max(5, 0.2 * n_prot + 2))
  p
}

#' Plot Pathway Enrichment Heatmap
#'
#' Heatmap of GO term enrichment across niches from \code{sp_niche_pathway()}.
#' Rows are enriched GO terms (the union of the top terms per niche) and columns
#' are niches; cell colour encodes enrichment significance as
#' \eqn{-\log_{10}(\text{adjusted } p)} (0 where a term is not enriched in a
#' niche).
#'
#' @param pathway_result Result from \code{sp_niche_pathway()}.
#' @param top_n Number of top terms per niche to include (default: 10).
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ComplexHeatmap object
#'
#'
#' @examples
#' \dontrun{
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' pw <- sp_niche_pathway(sp_obj)
#' p <- plot_sp_niche_pathway_heatmap(pw)
#' print(p)
#' }
#' @export
plot_sp_niche_pathway_heatmap <- function(pathway_result, top_n = 10,
                        save_path = NULL) {
  .check_package("ComplexHeatmap")

  niches <- names(pathway_result)

  # Collect the top enriched GO terms per niche
  term_tbls <- lapply(niches, function(niche) {
    tbl <- pathway_result[[niche]]$table
    if (is.null(tbl) || nrow(tbl) == 0) return(NULL)
    tbl <- tbl[order(tbl$p.adjust), , drop = FALSE]
    head(tbl, top_n)
  })
  names(term_tbls) <- niches

  if (all(vapply(term_tbls, is.null, logical(1)))) {
    stop("No enriched GO terms found in any niche; nothing to plot. ",
         "Re-run sp_niche_pathway() (a relaxed pvalue_cutoff may help).",
         call. = FALSE)
  }

  # Union of terms, keeping a readable label
  label_map <- unique(do.call(rbind, lapply(term_tbls, function(t)
    if (is.null(t)) NULL else t[, c("ID", "Description"), drop = FALSE])))
  term_ids <- label_map$ID
  term_labels <- ifelse(is.na(label_map$Description) | label_map$Description == "",
                        label_map$ID, label_map$Description)
  # GO descriptions run long enough to be clipped by the device
  # ("...adaptive immune response based on somatic re"), which loses exactly the
  # words that distinguish one term from its parent. Wrap onto two lines and
  # elide the remainder rather than letting the margin cut mid-word.
  term_labels <- .wrap_axis_labels(term_labels, width = 44, max_lines = 2)

  # Build -log10(p.adjust) matrix: terms x niches
  heatmap_mat <- matrix(0, nrow = length(term_ids), ncol = length(niches),
                        dimnames = list(term_labels, niches))
  for (niche in niches) {
    tbl <- term_tbls[[niche]]
    if (is.null(tbl)) next
    idx <- match(tbl$ID, term_ids)
    heatmap_mat[idx, niche] <- -log10(pmax(tbl$p.adjust, .Machine$double.xmin))
  }

  # A term absent from a niche's top table is scored 0. On the default
  # blue-white-red ramp those zeros come out saturated blue -- the loudest
  # colour on the figure -- and read as depletion, which the statistic cannot
  # show: -log10(p.adj) is one-sided. A sequential ramp from near-white keeps
  # "not enriched" quiet and reserves ink for the signal.
  .check_package("circlize")
  ceiling_val <- max(heatmap_mat, na.rm = TRUE)
  if (!is.finite(ceiling_val) || ceiling_val <= 0) ceiling_val <- 1
  col_fun <- circlize::colorRamp2(
    c(0, ceiling_val / 2, ceiling_val),
    c("grey96", "#F4A582", "#B2182B")
  )

  p <- ComplexHeatmap::Heatmap(
    heatmap_mat,
    name            = "-log10(p.adj)",
    col             = col_fun,
    # Every column is labelled with a niche and every row with a term, so
    # "Niches" and "GO terms" only said it twice; give the panel a heading that
    # says what the figure is instead.
    column_title    = "GO enrichment across niches",
    column_title_gp = grid::gpar(fontsize = 13, fontface = "bold"),
    row_title       = NULL,
    cluster_columns = TRUE,
    cluster_rows    = TRUE,
    row_names_gp    = grid::gpar(fontsize = 8.5),
    column_names_gp = grid::gpar(fontsize = 9.5),
    column_names_rot = 45,
    row_dend_width  = grid::unit(8, "mm"),
    column_dend_height = grid::unit(8, "mm"),
    # Fixed cell size: the canvas below is derived from it, so cells stay
    # close to square whatever the number of terms and niches.
    width           = grid::unit(ncol(heatmap_mat) * 0.38, "in"),
    height          = grid::unit(nrow(heatmap_mat) * 0.28, "in"),
    rect_gp         = grid::gpar(col = "white", lwd = 0.4),
    heatmap_legend_param = list(
      # "-log10(p.adj)" is how the quantity is typed into code; on a figure it
      # is set with a subscript and an italic P, as every journal prints it.
      title     = expression(-log[10] ~ italic(P)[adj]),
      title_gp  = grid::gpar(fontsize = 10, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8),
      at        = pretty(c(0, ceiling_val), n = 4)
    )
  )

  # The default 7x5 canvas squeezed a 17-term matrix into rows a couple of
  # millimetres tall, with the term names running off the edge.
  return(.save_plot_if_requested(
    p, save_path,
    width  = max(6, 0.38 * ncol(heatmap_mat) +
                   .text_width_in(rownames(heatmap_mat), 8.5) + 2.4),
    height = max(4, 0.28 * nrow(heatmap_mat) + 2.2)))
}

#' Plot Niche Similarity Heatmap
#'
#' Heatmap of pairwise niche similarities computed from sp_niche_similarity().
#' Shows which niches are most similar in composition.
#'
#' @param similarity_matrix Matrix from sp_niche_similarity()
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ComplexHeatmap object
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_similarity_heatmap(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_similarity_heatmap <- function(similarity_matrix,
                        save_path = NULL) {
  .check_package("ComplexHeatmap")
  .check_package("circlize")
  if (!is.matrix(similarity_matrix) || nrow(similarity_matrix) < 2L) {
    stop("'similarity_matrix' must be a matrix with at least two niches.",
         call. = FALSE)
  }

  n <- nrow(similarity_matrix)
  # sp_niche_similarity() returns a Jaccard index on composition vectors: it
  # lives in [0, 1] and cannot be negative, so the default blue-white-red ramp
  # would put a midpoint where the quantity has none and paint low similarity
  # as if it were the opposite of high. Sequential, fixed to the full range, so
  # two runs are comparable.
  col_fun <- circlize::colorRamp2(c(0, 0.5, 1),
                                  c("grey96", "#F4A582", "#B2182B"))
  # A fixed black number is a smudge on the dark cells; pick per cell.
  cell_fs <- max(5, min(9, 90 / n))

  p <- ComplexHeatmap::Heatmap(
    similarity_matrix,
    name = "Jaccard\nsimilarity",
    col = col_fun,
    column_title = "Compositional similarity between niches",
    column_title_gp = grid::gpar(fontsize = 13, fontface = "bold"),
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_dend_width = grid::unit(10, "mm"),
    column_dend_height = grid::unit(10, "mm"),
    row_names_gp = grid::gpar(fontsize = max(7.5, min(10, 220 / n))),
    column_names_gp = grid::gpar(fontsize = max(7.5, min(10, 220 / n))),
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.6),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8),
      at = c(0, 0.25, 0.5, 0.75, 1)
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      val <- similarity_matrix[i, j]
      grid::grid.text(sprintf("%.2f", val), x, y,
                      gp = grid::gpar(fontsize = cell_fs,
                                      col = if (val > 0.7) "white" else "grey15"))
    }
  )

  p <- .save_plot_if_requested(p, save_path,
                          width  = max(5.5, 0.45 * n + 3),
                          height = max(4.5, 0.45 * n + 2))
  p
}

#' Plot Niche Adjacency Network
#'
#' Network graph showing spatial adjacency between niches.
#' Edges represent neighboring niche regions in space.
#'
#' @param obj A Seurat object with sp_niche and spatial coordinates
#' @param niche_col Column name with niche assignments (default: "sp_niche")
#' @param k Number of spatial nearest neighbors per cell (default: 10).
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object of network plot
#'
#'
#' @examples
#' \dontrun{
#' # SP object with spatial proteomics data and niche labels
#' sp_obj <- load_sp_data("path/to/sp_data")
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' p <- plot_sp_niche_adjacency_network(sp_obj)
#' print(p)
#' }
#' @export
plot_sp_niche_adjacency_network <- function(obj, niche_col = "sp_niche",
                        k = 10, save_path = NULL) {
  .validate_seurat(obj)
  .check_package("igraph")
  .check_package("ggraph")
  .check_package("FNN")
  .validate_meta_col(obj, niche_col, "niche_col")

  coords <- as.matrix(.get_spatial_coords(obj)[, c("x", "y")])

  niches <- as.character(obj@meta.data[[niche_col]])
  n_cells <- ncol(obj)

  # Find adjacent niches using kNN (k capped at n_cells - 1).
  k <- min(k, n_cells - 1)
  nn <- FNN::get.knn(coords, k = k, algorithm = "kd_tree")

  # Accumulate every heterotypic contact, retaining its frequency (do NOT
  # deduplicate before tabulating - each adjacent cell pair is a real contact).
  src <- niches[rep(seq_len(n_cells), times = k)]
  nbr <- niches[as.vector(nn$nn.index)]
  keep <- src != nbr
  if (!any(keep)) {
    .msg("warn", "No heterotypic niche adjacencies found")
    return(NULL)
  }
  pair_key <- apply(cbind(src[keep], nbr[keep]), 1, function(z)
    paste(sort(z), collapse = " "))
  edge_counts <- table(pair_key)

  parts <- strsplit(names(edge_counts), " ")
  adjacency_pairs <- data.frame(
    from = vapply(parts, `[[`, character(1), 1),
    to = vapply(parts, `[[`, character(1), 2),
    weight = as.numeric(edge_counts),
    stringsAsFactors = FALSE
  )

  # `weight` is a contact count in the thousands. Mapped onto edge width with no
  # scale -- as this did -- ggraph reads it as millimetres and paints the panel
  # black; every node was also one undifferentiated steelblue dot, so the figure
  # said nothing about which niche was which or how big it was. Use the shared
  # renderer, which bounds edge width, colours edges by count and sizes nodes by
  # niche abundance.
  n_cells_by_niche <- table(factor(niches, levels = .plot_level_order(niches)))
  p <- .plot_domain_adjacency_network(
    adjacency_pairs, n_cells_by_niche,
    title = "Niche adjacency network",
    prefix = "N",
    node_legend_title = "Niche",
    # The renderer defaults to "spot" for Visium; a proteomics panel is
    # segmented cells, and the subtitle said "spot count" over cell counts.
    unit = "cell"
  )

  return(.save_plot_if_requested(p, save_path))
}

# ============================================================================
# CCX FUNCTIONAL-STATE ANALYSIS & VISUALIZATION
# ============================================================================

#' Functional-State Signature per Niche
#'
#' Summarise, for each CCX niche, its cell-type composition, mean functional
#' marker-state, and mixing index - enabling annotation such as
#' "PD-L1-high suppressive macrophage niche" vs "PD-L1-low".
#'
#' @param obj A Seurat object after \code{sp_define_niche()}.
#' @param niche_col Niche label column (default: "sp_niche").
#' @param group_by Cell-type column (default: "sp_cell_type").
#' @param assay Assay to use. If NULL (default), uses \code{Seurat::DefaultAssay(obj)}.
#' @param markers Functional markers to summarise. If NULL, uses all features.
#'
#' @return List with \code{composition} (cell-type x niche), \code{state}
#'   (marker x niche), and \code{mixing} (mean mixing index per niche).
#'
#' @examples
#' \dontrun{
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' sig <- sp_niche_state(sp_obj)
#' sig$state
#' }
#' @export
sp_niche_state <- function(obj, niche_col = "sp_niche", group_by = "sp_cell_type",
                           assay = NULL, markers = NULL) {
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, niche_col, "niche_col")
  .validate_meta_col(obj, group_by, "group_by")

  niches <- .sort_cluster_levels(obj@meta.data[[niche_col]])
  cell_types <- as.character(obj@meta.data[[group_by]])
  type_levels <- sort(unique(cell_types))

  prot <- .get_sp_expression(obj, assay = assay, layer = "data")
  if (is.null(markers)) markers <- rownames(prot)
  markers <- intersect(markers, rownames(prot))
  if (length(markers) == 0) {
    stop("No valid markers found in assay '", assay, "'.", call. = FALSE)
  }

  composition <- sapply(niches, function(nv) {
    idx <- which(obj@meta.data[[niche_col]] == nv)
    tab <- table(factor(cell_types[idx], levels = type_levels))
    as.numeric(tab) / sum(tab)
  })
  rownames(composition) <- type_levels

  state <- sapply(niches, function(nv) {
    idx <- which(obj@meta.data[[niche_col]] == nv)
    Matrix::rowMeans(prot[markers, idx, drop = FALSE])
  })
  state <- as.matrix(state)
  rownames(state) <- markers

  mixing <- sapply(niches, function(nv) {
    idx <- which(obj@meta.data[[niche_col]] == nv)
    mean(obj$niche_mixing[idx], na.rm = TRUE)
  })

  .msg(paste("Summarised", length(niches), "niches"))
  list(composition = composition, state = state, mixing = mixing)
}

#' Plot Niche Functional-State Heatmap
#'
#' Heatmap of mean functional marker intensity across CCX niches - reveals
#' niches that share composition but differ in activation state.
#'
#' @param state_result List from \code{sp_niche_state()} or its \code{$state} matrix.
#' @param scale_rows Logical. Z-score each marker across niches (default: TRUE).
#' @param save_path Character or NULL. File path to save the plot.
#' @return ComplexHeatmap object.
#'
#' @examples
#' \dontrun{
#' sig <- sp_niche_state(sp_obj)
#' plot_sp_niche_state_heatmap(sig, save_path = "out/state.png")
#' }
#' @export
plot_sp_niche_state_heatmap <- function(state_result, scale_rows = TRUE,
                        save_path = NULL) {
  .check_package("ComplexHeatmap")

  mat <- if (is.list(state_result)) state_result$state else state_result
  mat <- as.matrix(mat)
  if (scale_rows) {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }

  .check_package("circlize")
  n_marker <- nrow(mat)
  n_niche <- ncol(mat)
  # ComplexHeatmap's default ramp for this matrix ran to saturated blue at the
  # low end, so "slightly below average" and "the lowest value in the matrix"
  # were both the loudest colour on the figure. The package RdBu ramp, fixed at
  # +/-2 for a z-score and symmetric around the mean otherwise.
  col_fun <- if (scale_rows) {
    circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B"))
  } else {
    mid <- stats::median(mat, na.rm = TRUE)
    half <- max(abs(range(mat, na.rm = TRUE) - mid))
    if (!is.finite(half) || half <= 0) half <- 1
    circlize::colorRamp2(c(mid - half, mid, mid + half),
                         c("#2166AC", "#F7F7F7", "#B2182B"))
  }

  p <- ComplexHeatmap::Heatmap(
    mat,
    name = if (scale_rows) "Mean intensity\n(z-score across niches)" else "Mean intensity",
    col = col_fun,
    row_title = sprintf("%d functional %s", n_marker, .plural("marker", n_marker)),
    row_title_gp = grid::gpar(fontsize = 11),
    column_title = "Functional state of each niche",
    column_title_gp = grid::gpar(fontsize = 13, fontface = "bold"),
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_dend_width = grid::unit(10, "mm"),
    column_dend_height = grid::unit(10, "mm"),
    row_names_gp = grid::gpar(fontsize = max(7, min(9.5, 420 / n_marker))),
    column_names_gp = grid::gpar(fontsize = max(7.5, min(10, 220 / n_niche))),
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.4),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8)
    )
  )

  p <- .save_plot_if_requested(p, save_path,
                          width  = max(6.5, 0.30 * n_niche + 4.2),
                          height = max(5, 0.2 * n_marker + 2))
  p
}

#' Plot Niche Mixing Index Map
#'
#' Spatial map coloured by the heterotypic contact ratio, distinguishing
#' well-mixed immune-infiltrated regions from segregated compartments.
#'
#' @param obj A Seurat object after \code{sp_define_niche()}.
#' @param mixing_col Mixing-index column (default: "niche_mixing").
#' @param pt.size Point size (default: 1.5).
#' @param save_path Character or NULL. File path to save the plot.
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' sp_obj <- sp_define_niche(sp_obj, group_by = "phenotype")
#' plot_sp_niche_mixing(sp_obj, save_path = "out/mixing.png")
#' }
#' @export
plot_sp_niche_mixing <- function(obj, mixing_col = "niche_mixing", pt.size = NULL,
                                 save_path = NULL) {
  .validate_seurat(obj)
  .check_package("ggplot2")

  if (!mixing_col %in% colnames(obj@meta.data)) {
    stop(paste("Column", mixing_col,
               "not found. Run sp_define_niche() first."), call. = FALSE)
  }

  .plot_xy_continuous_st_style(
    obj = obj,
    value = obj@meta.data[[mixing_col]],
    # "CCX" is the internal name of the contact-analysis module, not something
    # a reader of the figure has any way to know; and the colour bar needs to
    # say what a high value means, because "mixing index" alone does not.
    title = "Heterotypic contact in situ",
    pt.size = pt.size,
    color_label = "Share of contacts\nwith another cell type",
    save_path = save_path
  )
}

# ============================================================================
# CCX HELPER FUNCTIONS
# ============================================================================

#' Build a contact graph: distance-pruned Delaunay, or kNN fallback
#' @keywords internal
.ccx_contact_graph <- function(coords, graph = "delaunay", k = 15, max_dist = NULL) {
  n <- nrow(coords)
  if (graph == "delaunay") {
    edges <- .ccx_delaunay_edges(coords)
    if (is.null(edges)) {
      .msg("warn", "Delaunay unavailable (install 'geometry' or 'deldir'); using kNN")
      graph <- "knn"
    } else {
      d <- sqrt(rowSums((coords[edges[, 1], , drop = FALSE] -
                         coords[edges[, 2], , drop = FALSE])^2))
      thr <- if (is.null(max_dist)) stats::quantile(d, 0.95) else max_dist
      edges <- edges[d <= thr, , drop = FALSE]
      A <- Matrix::sparseMatrix(i = c(edges[, 1], edges[, 2]),
                                j = c(edges[, 2], edges[, 1]),
                                x = 1, dims = c(n, n))
      A@x[A@x > 1] <- 1
      return(A)
    }
  }
  .check_package("FNN")
  nn <- FNN::get.knn(coords, k = min(k, n - 1), algorithm = "kd_tree")
  i_vec <- rep(seq_len(n), times = ncol(nn$nn.index))
  j_vec <- as.vector(nn$nn.index)
  A <- Matrix::sparseMatrix(i = c(i_vec, j_vec), j = c(j_vec, i_vec),
                            x = 1, dims = c(n, n))
  A@x[A@x > 1] <- 1
  A
}

#' Delaunay edge list (uses geometry, falls back to deldir)
#' @keywords internal
.ccx_delaunay_edges <- function(coords) {
  if (requireNamespace("geometry", quietly = TRUE)) {
    tri <- geometry::delaunayn(coords, options = "QJ")
    e <- rbind(tri[, c(1, 2)], tri[, c(2, 3)], tri[, c(1, 3)])
    return(unique(t(apply(e, 1, sort))))
  }
  if (requireNamespace("deldir", quietly = TRUE)) {
    dd <- deldir::deldir(coords[, 1], coords[, 2])
    e <- as.matrix(dd$delsgs[, c("ind1", "ind2")])
    return(unique(t(apply(e, 1, sort))))
  }
  NULL
}

#' Row-normalized neighbor-averaging operator from adjacency
#' @keywords internal
.ccx_row_normalize <- function(A) {
  deg <- Matrix::rowSums(A)
  deg[deg == 0] <- 1
  Matrix::Diagonal(x = 1 / deg) %*% A
}

#' Second-order co-occurrence motif features per cell.
#' Outer product of the neighbor type-count vector (upper triangle incl.
#' diagonal): a cheap proxy for which cell-type pairs co-localize.
#' @keywords internal
.ccx_motif_features <- function(A, M) {
  counts <- as.matrix(A %*% M)
  ntypes <- ncol(M)
  ut <- which(upper.tri(matrix(0, ntypes, ntypes), diag = TRUE), arr.ind = TRUE)
  motif <- matrix(0, nrow = nrow(counts), ncol = nrow(ut))
  for (p in seq_len(nrow(ut))) {
    motif[, p] <- counts[, ut[p, 1]] * counts[, ut[p, 2]]
  }
  colnames(motif) <- paste0("motif_", colnames(M)[ut[, 1]], ".", colnames(M)[ut[, 2]])
  rs <- rowSums(motif); rs[rs == 0] <- 1
  motif / rs
}

#' Heterotypic contact ratio per cell (mixing index)
#' @keywords internal
.ccx_mixing_index <- function(A, cell_types) {
  cell_types <- as.character(cell_types)
  A <- methods::as(A, "TsparseMatrix")
  same <- cell_types[A@i + 1L] == cell_types[A@j + 1L]
  n <- length(cell_types)
  deg <- tabulate(A@i + 1L, nbins = n)
  hetero <- tabulate((A@i + 1L)[!same], nbins = n)
  ifelse(deg > 0, hetero / deg, 0)
}

#' Standardize and weight-fuse the available channels
#' @keywords internal
.ccx_fuse <- function(comp, state, motif, w = c(0.4, 0.4, 0.2)) {
  z <- function(m) { m <- scale(as.matrix(m)); m[is.na(m)] <- 0; m }
  blocks <- list(comp = comp, state = state, motif = motif)
  present <- !vapply(blocks, is.null, logical(1))
  w <- w[present]; w <- w / sum(w)
  blocks <- blocks[present]
  fused <- mapply(function(b, wi) sqrt(wi) * z(b), blocks, w, SIMPLIFY = FALSE)
  do.call(cbind, fused)
}
