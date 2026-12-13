#' Spatial Domain Analysis Module for Spatial Transcriptomics
#'
#' @description
#' Functions for identifying spatial domains in spatial transcriptomics data using
#' clustering methods tailored for spatial information (BayesSpace, SpaGCN, Louvain).
#' Includes domain characterization, visualization, and quality assessment.
#'
#' @name st_spatial_domain
#' @keywords internal
NULL

# ============================================================================
# DOMAIN IDENTIFICATION FUNCTIONS
# ============================================================================

#' Identify Spatial Domains in Spatial Transcriptomics Data
#'
#' Identifies spatial domains using one of four methods. \code{"BayesSpace"} and
#' \code{"SpaGCN"} genuinely invoke the corresponding external tools (BayesSpace
#' via Bioconductor; SpaGCN via a Python environment through \pkg{reticulate});
#' if a required dependency is unavailable the call fails with an informative
#' error rather than silently substituting another algorithm.
#' \code{"louvain_spatial"} (the default) and \code{"kmeans_spatial"} are
#' self-contained methods that cluster a joint embedding of spatial coordinates
#' and expression/PCA features and therefore have no external dependencies.
#'
#' @param obj Seurat object with spatial coordinates.
#' @param method Character. One of \code{"BayesSpace"}, \code{"SpaGCN"},
#'   \code{"louvain_spatial"}, or \code{"kmeans_spatial"}.
#' @param n_domains Integer or NULL. Target number of domains. When NULL it is
#'   auto-estimated; it is required by BayesSpace/SpaGCN and the k-means method.
#' @param resolution Numeric. Resolution parameter for \code{louvain_spatial}.
#' @param platform Character. Spatial technology platform (e.g. "Visium"),
#'   forwarded to BayesSpace/SpaGCN.
#' @param seed Integer or NULL. Random seed.
#' @param k Integer. Number of nearest neighbors for \code{louvain_spatial}.
#' @param spatial_weight Numeric >= 0. Relative weight of geometry against
#'   expression when building the joint feature space used by
#'   \code{louvain_spatial} and \code{kmeans_spatial}. The coordinate block is
#'   rescaled to carry the same total variance as the molecular block, so
#'   \code{1} (default) weights the two equally, \code{0} ignores geometry
#'   (equivalent to a plain expression clustering) and values above 1 give
#'   spatially smoother, more contiguous domains.
#' @param assay Character or NULL. Assay to use if PCA is unavailable.
#'
#' @return Seurat object with \code{spatial_domain} added to metadata.
#'
#' @examples
#' \dontrun{
#' st_obj <- st_spatial_domain(st_obj, method = "louvain_spatial", resolution = 0.8)
#' table(st_obj$spatial_domain)
#' }
#'
#' @export
st_spatial_domain <- function(obj,
                              method = c("louvain_spatial", "BayesSpace", "SpaGCN", "kmeans_spatial"),
                              n_domains = NULL,
                              resolution = 0.8,
                              platform = "Visium",
                              seed = NULL,
                              k = 10,
                              spatial_weight = 1,
                              assay = NULL) {
  .validate_seurat(obj)
  .validate_coords(obj)

  method <- match.arg(method)

  if (!is.numeric(spatial_weight) || length(spatial_weight) != 1L ||
      !is.finite(spatial_weight) || spatial_weight < 0) {
    stop("`spatial_weight` must be a single non-negative number.", call. = FALSE)
  }

  if (is.null(seed)) {
    seed <- getOption("SpaOmni.seed", 42)
  }
  .set_seed(seed)

  .msg("Identifying spatial domains using method: ", method)

  # n_domains only drives the centroid-based methods; louvain_spatial is
  # governed by `resolution`, so do not advertise an estimate it never uses.
  needs_n_domains <- method %in% c("kmeans_spatial", "BayesSpace", "SpaGCN")
  if (is.null(n_domains) && needs_n_domains) {
    n_domains <- max(3, round(sqrt(ncol(obj)) / 2))
    .msg("Auto-estimated domains: ", n_domains)
  }

  domains <- NULL

  # BayesSpace / SpaGCN genuinely invoke the external tools. If the required
  # package (or Python environment) is unavailable, or the method itself fails,
  # the error is surfaced to the user -- SpaOmni never silently substitutes a
  # different algorithm under the BayesSpace/SpaGCN name. For an in-package
  # alternative use method = "louvain_spatial" or "kmeans_spatial".
  if (method %in% c("BayesSpace", "SpaGCN")) {
    obj <- if (method == "BayesSpace") {
      .st_spatial_domain_bayesspace(obj, n_domains, platform, seed = seed)
    } else {
      .st_spatial_domain_spagcn(obj, n_domains, platform, seed = seed)
    }

    if (!("spatial_domain" %in% colnames(obj@meta.data))) {
      stop(method, " did not return spatial domain labels.", call. = FALSE)
    }
    obj$spatial_domain <- factor(
      obj$spatial_domain,
      levels = .sort_cluster_levels(obj$spatial_domain)
    )
    .msg("Domain identification complete. Found ",
         nlevels(obj$spatial_domain), " spatial domains")
    return(obj)
  }

  # Built here rather than above so that the BayesSpace/SpaGCN branch, which
  # never touches it, does not pay for a 30k x 2000 scale().
  feature_mat <- .st_domain_features(obj, spatial_weight = spatial_weight,
                                     assay = assay)

  if (method == "louvain_spatial") {
    # Louvain derives the number of communities from `resolution`; a requested
    # `n_domains` cannot be honoured and was previously dropped in silence, so
    # users would tune it and get the same partition every time.
    if (!is.null(n_domains)) {
      warning("st_spatial_domain(): `n_domains` is ignored by ",
              "method = 'louvain_spatial', whose cluster count is set by ",
              "`resolution` instead. Use method = 'kmeans_spatial' (or ",
              "'BayesSpace'/'SpaGCN') to request an exact number of domains.",
              call. = FALSE)
    }
    # No silent substitution: if Louvain cannot run, say so rather than
    # returning k-means results under the louvain_spatial name.
    domains <- local({
        if (!requireNamespace("igraph", quietly = TRUE)) {
          stop("Package 'igraph' is required for louvain_spatial.", call. = FALSE)
        }

        k_use <- min(k, ncol(obj) - 1)

        # kNN in the joint (coordinate + expression) space via a kd-tree.
        # A full stats::dist() matrix is O(n^2): 7.6 GB at 30k cells, so it is
        # unusable for single-cell-resolution platforms.
        nn <- .st_spatial_knn_mat(feature_mat, k = k_use,
                                  fn_name = "st_spatial_domain(louvain_spatial)")
        knn_idx <- nn$idx
        knn_dist <- nn$dist

        n_cells <- nrow(feature_mat)
        edge_df <- data.frame(
          from = rep(seq_len(n_cells), times = k_use),
          to = as.vector(knn_idx),
          weight = 1 / (as.vector(knn_dist) + 1e-6),
          stringsAsFactors = FALSE
        )

        graph <- igraph::graph_from_data_frame(edge_df, directed = FALSE,
                                               vertices = seq_len(n_cells))

        # igraph names this argument `resolution`; only very old builds used
        # `resolution_parameter`. Probing for the wrong name silently dropped
        # the resolution and returned the same partition at every setting.
        louvain_args <- list(graph, weights = igraph::E(graph)$weight)
        res_arg <- intersect(c("resolution", "resolution_parameter"),
                             names(formals(igraph::cluster_louvain)))
        if (length(res_arg) > 0L) {
          louvain_args[[res_arg[1L]]] <- resolution
        } else {
          warning("This igraph build does not expose a resolution argument for ",
                  "cluster_louvain(); `resolution` is ignored.", call. = FALSE)
        }
        cl <- do.call(igraph::cluster_louvain, louvain_args)

        as.character(igraph::membership(cl))
    })
  }

  if (method == "kmeans_spatial") {
    km <- stats::kmeans(
      feature_mat,
      centers = n_domains,
      nstart = 25,
      iter.max = 100
    )
    domains <- as.character(km$cluster)
  }

  if (length(domains) != ncol(obj)) {
    stop(
      "Length of spatial domains does not match number of spots/cells: ",
      length(domains), " vs ", ncol(obj),
      call. = FALSE
    )
  }

  names(domains) <- colnames(obj)
  obj$spatial_domain <- factor(
    domains,
    levels = .sort_cluster_levels(domains)
  )

  # Every method writes the same `spatial_domain` column, so a figure drawn from
  # the result had no way to say which algorithm produced it -- the louvain map
  # and the k-means map came out with identical titles. Record it.
  obj@misc$spatial_domain_method <- method

  .msg("Domain identification complete. Found ",
       nlevels(obj$spatial_domain), " spatial domains")

  return(obj)
}

#' Resolve integer array (row/col) coordinates required by BayesSpace
#'
#' BayesSpace builds its neighbour structure from integer array indices. When a
#' Visium image with genuine \code{row}/\code{col} indices is present they are
#' used directly; otherwise an integer lattice is derived from the x/y
#' coordinates by mapping each distinct value to its rank. The derivation is
#' reported via \code{.msg()} so the behaviour is never silent.
#'
#' @param obj Seurat object
#' @param platform Either "Visium" or "ST".
#' @return List with integer vectors \code{row} and \code{col}.
#' @keywords internal
.bayesspace_array_coords <- function(obj, platform = "Visium") {
  for (img_name in names(obj@images)) {
    img <- obj@images[[img_name]]
    if ("coordinates" %in% methods::slotNames(class(img))) {
      cd <- tryCatch(img@coordinates, error = function(e) NULL)
      if (!is.null(cd) && all(c("row", "col") %in% colnames(cd))) {
        common <- intersect(colnames(obj), rownames(cd))
        if (length(common) == ncol(obj)) {
          cd <- cd[colnames(obj), , drop = FALSE]
          return(list(
            row = as.integer(round(cd$row)),
            col = as.integer(round(cd$col))
          ))
        }
      }
    }
  }

  coords <- .get_spatial_coords(obj)
  coords <- coords[colnames(obj), c("x", "y"), drop = FALSE]
  .msg("No genuine array indices found; deriving an integer lattice from x/y ",
       "coordinates for the BayesSpace neighbour structure.")
  list(
    row = as.integer(match(coords$y, sort(unique(coords$y)))),
    col = as.integer(match(coords$x, sort(unique(coords$x))))
  )
}

#' BayesSpace Spatial Domain Identification
#'
#' Runs the genuine BayesSpace Bayesian spatial clustering model
#' (\code{spatialPreprocess} followed by \code{spatialCluster}). If the
#' \pkg{BayesSpace} / \pkg{SingleCellExperiment} packages are not installed the
#' call fails with an informative error -- no substitute algorithm is run.
#'
#' @param obj Seurat object with a raw \code{counts} layer.
#' @param n_domains Number of domains (if NULL, auto-estimate).
#' @param platform Platform name ("Visium" maps to BayesSpace "Visium",
#'   anything else to the square-lattice "ST" geometry).
#' @param n_pcs Number of principal components for the BayesSpace model.
#' @param n_hvgs Number of highly variable genes used by \code{spatialPreprocess}.
#' @param nrep,burn_in MCMC iterations and burn-in for \code{spatialCluster}.
#' @param gamma Smoothing parameter; defaults to 3 (Visium) or 2 (ST) per the
#'   BayesSpace recommendations when NULL.
#' @param seed Random seed for reproducibility.
#'
#' @return Seurat object with \code{spatial_domain} metadata.
#'
#' @keywords internal
.st_spatial_domain_bayesspace <- function(obj, n_domains, platform,
                                          n_pcs = 15, n_hvgs = 2000,
                                          nrep = 1000, burn_in = 100,
                                          gamma = NULL, seed = NULL) {
  .check_package("BayesSpace", "st_spatial_domain (method = 'BayesSpace')")
  .check_package("SingleCellExperiment", "st_spatial_domain (method = 'BayesSpace')")

  if (is.null(n_domains)) {
    n_domains <- max(2, floor(sqrt(ncol(obj)) / 2))
    .msg("Auto-estimated domains: ", n_domains)
  }

  bs_platform <- if (grepl("visium", platform, ignore.case = TRUE)) "Visium" else "ST"

  # Integer array coordinates required by the BayesSpace neighbour model
  arr <- .bayesspace_array_coords(obj, platform = bs_platform)

  # BayesSpace operates on raw counts via a SingleCellExperiment.  After
  # st_normalize(method = "SCT") the default assay is SCT, whose counts layer
  # holds model-corrected counts, so the raw assay has to be resolved
  # explicitly rather than taken from DefaultAssay().
  counts_assay <- .raw_counts_assay(obj, context = "BayesSpace")
  counts <- Seurat::GetAssayData(obj, assay = counts_assay, layer = "counts")
  if (nrow(counts) == 0L || ncol(counts) == 0L) {
    stop("BayesSpace requires a raw 'counts' layer, which is empty or missing.",
         call. = FALSE)
  }

  col_data <- S4Vectors::DataFrame(
    row = arr$row,
    col = arr$col,
    row.names = colnames(obj)
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays  = list(counts = counts),
    colData = col_data
  )

  if (is.null(seed)) seed <- getOption("SpaOmni.seed", 42)
  set.seed(seed)

  n_pcs <- max(2, min(n_pcs, ncol(obj) - 1L, nrow(counts) - 1L))
  sce <- BayesSpace::spatialPreprocess(
    sce,
    platform      = bs_platform,
    n.PCs         = n_pcs,
    n.HVGs        = min(n_hvgs, nrow(counts)),
    log.normalize = TRUE
  )

  if (is.null(gamma)) gamma <- if (bs_platform == "Visium") 3 else 2
  sce <- BayesSpace::spatialCluster(
    sce,
    q           = n_domains,
    platform    = bs_platform,
    d           = n_pcs,
    init.method = "mclust",
    model       = "t",
    gamma       = gamma,
    nrep        = nrep,
    burn.in     = burn_in,
    save.chain  = FALSE
  )

  labels <- as.character(SingleCellExperiment::colData(sce)$spatial.cluster)
  if (length(labels) != ncol(obj)) {
    stop("BayesSpace returned ", length(labels), " labels for ", ncol(obj),
         " spots.", call. = FALSE)
  }

  obj$spatial_domain <- paste0("Domain_", labels)
  obj
}

#' SpaGCN Spatial Domain Identification
#'
#' Runs the genuine SpaGCN graph convolutional spatial clustering through
#' \pkg{reticulate}. Requires a Python environment with \code{SpaGCN},
#' \code{scanpy} and \code{anndata}; if these are unavailable the call fails
#' with an informative error directing the user to configure reticulate or to
#' use \code{method = "louvain_spatial"} -- no substitute algorithm is run.
#'
#' @param obj Seurat object with a raw \code{counts} layer.
#' @param n_domains Target number of domains (if NULL, auto-estimate).
#' @param platform Platform name (informational).
#' @param p Target proportion of total expression contributed by neighbours,
#'   used by SpaGCN to search the characteristic length-scale \code{l}.
#' @param seed Random seed for reproducibility.
#'
#' @return Seurat object with \code{spatial_domain} metadata.
#'
#' @keywords internal
.st_spatial_domain_spagcn <- function(obj, n_domains, platform,
                                      p = 0.5, seed = NULL) {
  .check_package("reticulate", "st_spatial_domain (method = 'SpaGCN')")

  required_py <- c("SpaGCN", "scanpy", "anndata", "numpy")
  missing_py <- required_py[!vapply(required_py, reticulate::py_module_available, logical(1))]
  if (length(missing_py) > 0) {
    stop(
      "SpaGCN requires the Python module(s) {", paste(missing_py, collapse = ", "),
      "}, not available in the active reticulate environment.\n",
      "Configure a suitable Python env, e.g.:\n",
      "  reticulate::use_condaenv('spagcn')   # or use_virtualenv()\n",
      "  # in that env: pip install SpaGCN scanpy anndata torch\n",
      "Alternatively use method = 'louvain_spatial' for in-package spatial clustering.",
      call. = FALSE
    )
  }

  if (is.null(seed)) seed <- getOption("SpaOmni.seed", 42)
  if (is.null(n_domains)) {
    n_domains <- max(2, floor(sqrt(ncol(obj)) / 2))
    .msg("Auto-estimated domains: ", n_domains)
  }

  spg     <- reticulate::import("SpaGCN", delay_load = TRUE)
  sc      <- reticulate::import("scanpy", delay_load = TRUE)
  anndata <- reticulate::import("anndata", delay_load = TRUE)
  np      <- reticulate::import("numpy", delay_load = TRUE)

  coords <- .get_spatial_coords(obj)
  coords <- coords[colnames(obj), c("x", "y"), drop = FALSE]
  x_pixel <- as.numeric(coords$x)
  y_pixel <- as.numeric(coords$y)

  # see the BayesSpace branch: DefaultAssay() is SCT after SCT normalisation
  counts_assay <- .raw_counts_assay(obj, context = "SpaGCN")
  counts <- Seurat::GetAssayData(obj, assay = counts_assay, layer = "counts")
  if (nrow(counts) == 0L) {
    stop("SpaGCN requires a raw 'counts' layer, which is empty or missing.",
         call. = FALSE)
  }

  # AnnData with cells x genes (raw counts)
  adata <- anndata$AnnData(
    X   = np$array(as.matrix(Matrix::t(counts))),
    obs = data.frame(row.names = colnames(obj)),
    var = data.frame(row.names = rownames(counts))
  )

  # Spatial adjacency without histology
  adj <- spg$calculate_adj_matrix(x = x_pixel, y = y_pixel, histology = FALSE)

  # SpaGCN preprocessing (expects log-normalized data)
  spg$prefilter_genes(adata, min_cells = 3L)
  spg$prefilter_specialgenes(adata)
  sc$pp$normalize_per_cell(adata)
  sc$pp$log1p(adata)

  # Characteristic length-scale and resolution targeting n_domains
  l <- spg$search_l(p, adj, start = 0.01, end = 1000, tol = 0.01, max_run = 100L)
  res <- spg$search_res(
    adata, adj, l,
    target_num = as.integer(n_domains),
    start = 0.7, step = 0.1, tol = 5e-3, lr = 0.05, max_epochs = 20L,
    r_seed = as.integer(seed), t_seed = as.integer(seed), n_seed = as.integer(seed)
  )

  reticulate::py_set_seed(as.integer(seed))
  clf <- spg$SpaGCN()
  clf$set_l(l)
  clf$train(adata, adj, init_spa = TRUE, init = "louvain", res = res,
            tol = 5e-3, lr = 0.05, max_epochs = 200L)
  pred <- clf$predict()
  y_pred <- as.integer(reticulate::py_to_r(pred[[1]]))

  # Align labels back to all spots (SpaGCN does not drop cells, but guard anyway)
  obs_names <- as.character(reticulate::py_to_r(adata$obs_names$tolist()))
  labels <- rep(NA_character_, ncol(obj))
  names(labels) <- colnames(obj)
  labels[obs_names] <- as.character(y_pred)
  if (anyNA(labels)) {
    .msg("SpaGCN returned labels for ", sum(!is.na(labels)), " of ", ncol(obj),
         " spots; remaining spots set to 'Unassigned'.")
    labels[is.na(labels)] <- "Unassigned"
  }

  obj$spatial_domain <- ifelse(labels == "Unassigned", labels, paste0("Domain_", labels))
  obj
}

#' Find Marker Genes for Spatial Domains
#'
#' Identifies marker genes that distinguish spatial domains using differential
#' expression analysis. Returns top markers per domain.
#'
#' @param obj Seurat object with spatial_domain metadata
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param test Character. Statistical test for marker detection.
#'   Default: "wilcox" (Wilcoxon rank-sum test)
#' @param top_n Integer. Number of top markers per domain to return.
#'   Default: 10
#' @param assay Character. Assay to use. If NULL, uses default assay.
#'
#' @return Data frame with columns: gene, domain, avg_log2FC, p_val, p_val_adj
#'
#' @details
#' Uses Seurat's FindAllMarkers function with specified statistical test.
#' Results are filtered by adjusted p-value < 0.05 and sorted by log2 fold change.
#'
#' @examples
#' \dontrun{
#' markers_df <- st_domain_markers(st_obj, domain_col = "spatial_domain", top_n = 10)
#' head(markers_df)
#' }
#'
#' @export
st_domain_markers <- function(obj,
                             domain_col = "spatial_domain",
                             test = "wilcox",
                             top_n = 10,
                             assay = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_domain_markers")

  if (!(domain_col %in% colnames(obj@meta.data))) {
    stop("Column '", domain_col, "' not found in metadata", call. = FALSE)
  }

  .msg("Finding markers for ", length(unique(obj@meta.data[[domain_col]])),
       " spatial domains using ", test, " test")

  # Set identity to domains
  Seurat::Idents(obj) <- obj@meta.data[[domain_col]]

  .warn_sct_de(obj, assay, "st_domain_markers")

  # Find markers
  markers <- Seurat::FindAllMarkers(
    obj,
    assay = assay,
    test.use = test,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25
  )

  # Filter and arrange
  markers <- markers[markers$p_val_adj < 0.05, ]

  if (nrow(markers) == 0) {
    warning("No significant markers found", call. = FALSE)
    return(data.frame())
  }

  # Get top N per domain
  markers_list <- lapply(unique(markers$cluster), function(domain) {
    domain_markers <- markers[markers$cluster == domain, ]
    domain_markers <- domain_markers[order(domain_markers$avg_log2FC, decreasing = TRUE), ]
    head(domain_markers, top_n)
  })

  markers_top <- do.call(rbind, markers_list)
  rownames(markers_top) <- NULL

  .msg("Identified ", nrow(markers_top), " total markers across domains")

  markers_top
}

#' Calculate Spatial Domain Statistics
#'
#' Computes summary statistics for spatial domains including size (number of spots),
#' area estimates, and basic composition metrics.
#'
#' @param obj Seurat object with spatial coordinates and domain labels
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#'
#' @return Data frame with columns:
#'   - domain: Domain identifier
#'   - n_spots: Number of spots in domain
#'   - percent_spots: Percentage of total spots
#'   - mean_x, mean_y: Centroid coordinates
#'   - area_estimate: Approximate area (convex hull area)
#'
#' @details
#' Area is estimated using the convex hull of domain spot coordinates.
#' This provides a rough estimate of spatial extent for each domain.
#'
#' @examples
#' \dontrun{
#' domain_stats <- st_domain_stats(st_obj)
#' print(domain_stats)
#' }
#'
#' @export
st_domain_stats <- function(obj, domain_col = "spatial_domain") {
  .validate_seurat(obj)
  .validate_coords(obj)

  coords <- .get_spatial_coords(obj)
  domains <- obj@meta.data[[domain_col]]

  if (is.null(domains)) {
    stop("Column '", domain_col, "' not found in metadata", call. = FALSE)
  }

  unique_domains <- unique(domains)
  n_domains <- length(unique_domains)

  stats_list <- lapply(unique_domains, function(domain) {
    domain_idx <- which(domains == domain)
    domain_coords <- coords[domain_idx, c("x", "y")]

    n_spots <- length(domain_idx)
    percent <- 100 * n_spots / nrow(coords)
    mean_x <- mean(domain_coords$x)
    mean_y <- mean(domain_coords$y)

    # Estimate area using convex hull
    area <- 0
    if (n_spots >= 3) {
      tryCatch(
        {
          hull_idx <- grDevices::chull(domain_coords$x, domain_coords$y)
          hull_coords <- domain_coords[hull_idx, ]
          # Shoelace formula for polygon area
          x <- hull_coords$x
          y <- hull_coords$y
          area <- abs(sum(x[-1] * y[-length(y)] - x[-length(x)] * y[-1])) / 2
        },
        error = function(e) {
          area <<- 0
        }
      )
    }

    data.frame(
      domain = domain,
      n_spots = n_spots,
      percent_spots = percent,
      mean_x = mean_x,
      mean_y = mean_y,
      area_estimate = area
    )
  })

  stats_df <- do.call(rbind, stats_list)
  rownames(stats_df) <- NULL

  .msg("Computed statistics for ", n_domains, " spatial domains")

  stats_df
}

# ============================================================================
# VISUALIZATION FUNCTIONS
# ============================================================================

#' Map spatial domain labels to D1, D2, ...
#'
#' @param domains Domain label vector.
#' @param colors Optional named color vector keyed by original domain labels.
#' @return List with \code{labels}, \code{colors}, and \code{levels}.
#' @keywords internal
.prepare_domain_d_labels <- function(domains, colors = NULL) {
  # Two bugs lived in these three lines. sort() on the character ids orders 26
  # numeric domains lexicographically -- 1, 10, 11, ... 2, 20 -- and the label
  # was then taken from the *position* in that order, so domain 15 was drawn as
  # "D7". Meanwhile plot_st_domain_dotplot() built its label from the id itself,
  # so its D7 really was domain 7 and the two figures in the same module
  # disagreed about which domain was which. Sort numerically and name each
  # domain after its own id, so "D7" means domain 7 everywhere.
  domain_levels <- unique(as.character(domains))
  domain_levels <- domain_levels[!is.na(domain_levels)]
  domain_levels <- .natural_sort(domain_levels)
  d_labels <- if (all(grepl("^[0-9]+$", domain_levels))) {
    paste0("D", domain_levels)
  } else {
    # Non-numeric ids (e.g. "Stroma") already read as names; leave them alone
    # rather than replacing them with an index that means nothing.
    domain_levels
  }
  name_map <- stats::setNames(d_labels, domain_levels)

  if (is.null(colors)) {
    # Name-keyed and registry-aware, the same rule as .resolve_spaomni_colors(),
    # so a domain has one colour across the map, the UMAP and the bar chart.
    colors <- .palette_for_levels(domain_levels)
  }
  colors_d <- stats::setNames(unname(colors[domain_levels]), d_labels)

  relabeled <- factor(name_map[as.character(domains)], levels = d_labels)
  list(
    labels = relabeled,
    colors = colors_d,
    levels = domain_levels
  )
}

#' Plot Spatial Domain Labels on Tissue Coordinates
#'
#' Visualizes spatial domain assignments overlaid on tissue coordinates.
#' When Seurat spatial images are available, uses \code{SpatialDimPlot} to show
#' the tissue background (H&E) with domain-colored spots. Otherwise falls back
#' to an x/y coordinate scatter plot.
#'
#' @param obj Seurat object with spatial coordinates and domain labels
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param pt.size Numeric. Point size factor for \code{SpatialDimPlot}, or point
#'   size for coordinate fallback. Default: 2
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 or patchwork plot object
#'
#' @examples
#' \dontrun{
#' plot_st_domain_spatial(st_obj)
#' }
#'
#' @export
plot_st_domain_spatial <- function(obj,
                                  domain_col = "spatial_domain",
                                  pt.size = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  pt_auto <- is.null(pt.size)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_domain_spatial")

  if (!(domain_col %in% colnames(obj@meta.data))) {
    stop("Column '", domain_col, "' not found in metadata", call. = FALSE)
  }

  colors_orig <- .resolve_spaomni_colors(obj, domain_col)
  domains <- obj@meta.data[[domain_col]]
  domain_prep <- .prepare_domain_d_labels(domains, colors = colors_orig)

  # Name the algorithm and the domain count, so the louvain map and the k-means
  # map of the same tissue are told apart by the figure rather than by the file
  # name. st_spatial_domain() records the method; a hand-built column has none.
  n_dom <- length(unique(stats::na.omit(as.character(domains))))
  method_used <- obj@misc$spatial_domain_method
  # "louvain_spatial, 26 domains, 29018 spots" put a function argument and an
  # unseparated five-figure count on the figure; say the method in words and
  # separate the thousands.
  n_lab <- sprintf("%d %s, %s", n_dom, .plural("domain", n_dom),
                   .count_label(ncol(obj), .obs_unit(obj)))
  subtitle <- if (!is.null(method_used) && nzchar(method_used)) {
    sprintf("%s (%s)", n_lab, .method_label(method_used))
  } else {
    n_lab
  }

  if (length(Seurat::Images(obj)) > 0) {
    tmp_col <- ".spaomni_domain_n"
    had_tmp <- tmp_col %in% colnames(obj@meta.data)
    tmp_backup <- if (had_tmp) obj@meta.data[[tmp_col]] else NULL
    obj@meta.data[[tmp_col]] <- domain_prep$labels
    on.exit({
      if (had_tmp) {
        obj@meta.data[[tmp_col]] <- tmp_backup
      } else {
        obj@meta.data[[tmp_col]] <- NULL
      }
    }, add = TRUE)

    p <- tryCatch(
      {
        Seurat::SpatialDimPlot(
          obj,
          group.by = tmp_col,
          pt.size.factor = pt.size,
          cols = domain_prep$colors
        ) +
          ggplot2::labs(title = "Spatial domain assignment", subtitle = subtitle)
      },
      error = function(e) NULL
    )

    if (!is.null(p)) {
      cv <- .st_image_canvas(obj, names(domain_prep$colors), "Domain")
      p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                                   height = cv[["height"]])
      return(p)
    }
  }

  .validate_coords(obj)
  coords <- .get_spatial_coords(obj)

  plot_data <- data.frame(
    x = coords$x,
    y = coords$y,
    domain = domain_prep$labels
  )
  plot_data <- plot_data[!is.na(plot_data$domain), , drop = FALSE]
  # Small domains last, so they are not buried under the large ones.
  ord <- order(match(plot_data$domain,
                     names(sort(table(plot_data$domain), decreasing = TRUE))))
  plot_data <- plot_data[ord, , drop = FALSE]

  n_lv <- length(domain_prep$colors)
  leg_in <- .legend_width_in(names(domain_prep$colors), ncol = .legend_ncol(n_lv),
                             title = "Domain")
  canvas <- .spatial_canvas(plot_data$x, plot_data$y, legend_in = leg_in)
  if (isTRUE(pt_auto)) {
    pt.size <- .auto_pt_size_xy(plot_data$x, plot_data$y,
                                width_in = canvas[["width"]] - leg_in - 0.35)
  }

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$x, y = .data$y,
                                               color = .data$domain)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.95, shape = 16, stroke = 0),
      nrow(plot_data)
    ) +
    ggplot2::scale_color_manual(values = domain_prep$colors, drop = FALSE) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(
      title = "Spatial domain assignment",
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      color = "Domain"
    ) +
    ggplot2::guides(color = .discrete_legend(n_lv)) +
    theme_spaomni_spatial()

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}

#' Plot Spatial Domains on a Reduction
#'
#' Visualizes spatial domain labels on a 2D reduction (e.g., UMAP, tSNE).
#'
#' @param obj Seurat object with spatial domain labels and 2D reduction
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param reduction Character. Reduction to use. Default: "umap"
#' @param pt.size Numeric. Point size. Default: 1.5
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#'
#' @examples
#' \dontrun{
#' plot_st_domain_umap(st_obj, reduction = "umap")
#' }
#'
#' @export
plot_st_domain_umap <- function(obj,
                                domain_col = "spatial_domain",
                                reduction = "umap",
                                pt.size = NULL,
                                save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", "plot_st_domain_umap")
  .safe_require("ggplot2", "plot_st_domain_umap")

  if (!(reduction %in% names(obj@reductions))) {
    stop("Reduction '", reduction, "' not found in object", call. = FALSE)
  }

  if (!(domain_col %in% colnames(obj@meta.data))) {
    stop("Column '", domain_col, "' not found in metadata", call. = FALSE)
  }

  domains <- obj@meta.data[[domain_col]]
  domain_prep <- .prepare_domain_d_labels(
    domains, colors = .resolve_spaomni_colors(obj, domain_col))

  n_dom <- length(domain_prep$colors)
  red_lab <- if (tolower(reduction) == "tsne") "t-SNE" else toupper(reduction)

  # The reduction's own column names ("umap_1") are a Seurat internal.
  res <- .st_embedding_plot(obj, reduction, group = as.character(domain_prep$labels),
                            colors = domain_prep$colors, pt.size = pt.size,
                            base = 0.7, legend_title = "Domain",
                            axis_prefix = red_lab)
  p <- res$plot +
    ggplot2::labs(
      title = sprintf("Spatial domains on the %s", red_lab),
      subtitle = sprintf("%s in %d %s",
                         .count_label(sum(!is.na(domain_prep$labels)), .obs_unit(obj)),
                         n_dom, .plural("domain", n_dom))
    )

  p <- .save_plot_if_requested(p, save_path, width = res$canvas[["width"]],
                               height = res$canvas[["height"]])
  p
}

#' Heatmap of Domain Marker Genes
#'
#' Creates a heatmap showing expression of top marker genes for each spatial domain.
#' Useful for visualizing domain-specific gene expression patterns.
#'
#' @param obj Seurat object with gene expression
#' @param markers_df Data frame from st_domain_markers() or similar structure
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param top_n Integer. Number of top markers per domain to include in heatmap.
#'   Default: 5
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A plot object (from pheatmap or ComplexHeatmap)
#'
#' @details
#' Creates a heatmap with domains as columns and top marker genes as rows.
#' Expression is averaged per domain and scaled for visualization.
#'
#' @examples
#' \dontrun{
#' markers_df <- st_domain_markers(st_obj)
#' plot_st_domain_marker_heatmap(st_obj, markers_df, top_n = 5)
#' }
#'
#' @export
plot_st_domain_marker_heatmap <- function(obj,
                                         markers_df,
                                         domain_col = "spatial_domain",
                                         top_n = 5,
                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", "plot_st_domain_marker_heatmap")

  if (nrow(markers_df) == 0) {
    stop("markers_df is empty", call. = FALSE)
  }

  domains <- obj@meta.data[[domain_col]]
  expr_mat <- Seurat::GetAssayData(obj, layer = "data")
  domain_levels <- .plot_level_order(unique(as.character(domains)))

  # Get top N per domain
  top_genes_list <- lapply(domain_levels, function(domain) {
    domain_markers <- markers_df[markers_df$cluster == domain, ]
    if (nrow(domain_markers) == 0) {
      return(character())
    }
    domain_markers <- domain_markers[order(domain_markers$avg_log2FC, decreasing = TRUE), ]
    head(domain_markers$gene, top_n)
  })

  # Genes absent from the assay used to leave an all-zero row, which then z-scored
  # into a fake uniform band. Drop them instead.
  top_genes <- unique(unlist(top_genes_list))
  top_genes <- intersect(top_genes, rownames(expr_mat))
  if (length(top_genes) < 2L) {
    stop("Fewer than 2 of the requested marker genes are present in the assay.",
         call. = FALSE)
  }

  # Get expression for top genes, average per domain
  domain_expr_mat <- vapply(domain_levels, function(domain) {
    idx <- which(as.character(domains) == domain)
    Matrix::rowMeans(expr_mat[top_genes, idx, drop = FALSE])
  }, numeric(length(top_genes)))
  domain_expr_mat <- matrix(domain_expr_mat, nrow = length(top_genes),
                            dimnames = list(top_genes, domain_levels))

  # Scale for visualization
  domain_expr_scaled <- t(scale(t(domain_expr_mat)))
  domain_expr_scaled[!is.finite(domain_expr_scaled)] <- 0

  # Columns were labelled with the bare domain ids ("1".."26") while every other
  # module-04 figure calls them D1..D26. Relabel through the shared helper.
  colnames(domain_expr_scaled) <- as.character(
    .prepare_domain_d_labels(factor(domain_levels, levels = domain_levels))$labels)

  # pheatmap has no legend title, so the figure never said what the colours were;
  # and at a fixed fontsize of 10 the 57 gene names overlapped into each other at
  # the top of the panel. Use ComplexHeatmap on the package's RdBu ramp, like
  # every other heatmap here, with the row font scaled to the gene count.
  .check_package("ComplexHeatmap")
  .check_package("circlize")
  n_gene <- nrow(domain_expr_scaled)
  n_dom <- ncol(domain_expr_scaled)
  # Package RdBu ramp, symmetric about 0; colorRamp2 holds the end colour beyond
  # +/-2, so the cap is a colour-scale cap only and is stated on the legend.
  col_fun <- circlize::colorRamp2(seq(-2, 2, length.out = length(.div_ramp_colours)),
                                  .div_ramp_colours)

  # Near-square tiles at a fixed pitch; the canvas is built around the matrix.
  cell_in <- 0.2
  row_font <- 8
  title_txt <- "Domain marker gene expression"
  row_title_txt <- sprintf("Top %d %s per domain", top_n, .plural("marker", top_n))

  hm <- ComplexHeatmap::Heatmap(
    domain_expr_scaled,
    # The name doubles as a grid viewport name, which must stay ASCII; the
    # printed legend title is set separately below.
    name = "domain_marker_z",
    col = col_fun,
    rect_gp = grid::gpar(col = "white", lwd = 0.6),
    width = grid::unit(n_dom * cell_in, "in"),
    height = grid::unit(n_gene * cell_in, "in"),
    column_title = title_txt,
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    row_title = row_title_txt,
    row_title_gp = grid::gpar(fontsize = 10),
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_dend = TRUE,
    row_dend_width = grid::unit(8, "mm"),
    row_names_gp = grid::gpar(fontsize = row_font, fontface = "italic"),
    column_names_gp = grid::gpar(fontsize = 9),
    column_names_rot = 45,
    heatmap_legend_param = list(
      title = "Mean expression\n(z-score,\ncapped \u00b12)",
      title_gp = grid::gpar(fontsize = 9),
      labels_gp = grid::gpar(fontsize = 8),
      at = c(-2, -1, 0, 1, 2),
      legend_height = grid::unit(2.6, "cm"),
      grid_width = grid::unit(0.35, "cm")
    )
  )

  row_lab_in <- .text_width_in(rownames(domain_expr_scaled), row_font)
  col_lab_in <- .text_width_in(colnames(domain_expr_scaled), 9)
  body_w <- n_dom * cell_in + row_lab_in + 8 / 25.4 + 0.3 + 1.3
  width  <- max(body_w, .text_width_in(title_txt, 12) + 2.2) + 0.3
  height <- max(n_gene * cell_in, .text_width_in(row_title_txt, 10)) +
    0.71 * col_lab_in + 0.85
  hm <- .save_plot_if_requested(hm, save_path, width = width, height = height)
  hm
}


#' DotPlot of Gene Expression Across Spatial Domains
#'
#' Creates a dot plot showing average expression and percent expressed
#' for selected genes across spatial domains. Colour is the mean expression
#' of each gene z-scored across domains (same semantics as
#' \code{\link{plot_st_niche_rna_dotplot}}); size is the detection rate.
#'
#' @param obj Seurat object
#' @param features Character vector or named list. Genes to plot. A named list
#'   is flattened in list order (useful when markers are grouped by domain).
#' @param assay Character or NULL. Assay to use. If NULL, uses default assay.
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param dot_scale Numeric. Maximum dot size. Default: 6.
#' @param expr_colors Character vector. Colors for the diverging expression
#'   gradient (low / mid / high, or a longer ramp). Default: package RdBu ramp.
#' @param save_path Character or NULL. File path to save the plot.
#' @param save_width Numeric or NULL. Width for saved plot.
#' @param save_height Numeric or NULL. Height for saved plot.
#'
#' @return ggplot2 plot object
#'
#' @examples
#' \dontrun{
#' genes <- c("Gene1", "Gene2", "Gene3")
#' plot_st_domain_dotplot(st_obj, features = genes)
#' }
#'
#' @export
plot_st_domain_dotplot <- function(obj,
                                   features,
                                   assay       = NULL,
                                   domain_col  = "spatial_domain",
                                   dot_scale   = 6,
                                   expr_colors = c("#2166AC", "#F7F7F7", "#B2182B"),
                                   save_path   = NULL,
                                   save_width  = NULL,
                                   save_height = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_domain_dotplot")

  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  if (!(domain_col %in% colnames(obj@meta.data))) {
    stop("domain_col '", domain_col, "' not found in obj@meta.data.", call. = FALSE)
  }

  # Named lists (e.g. one element per domain) are accepted for convenience and
  # flattened in list order so a top-per-domain marker pick stays block-diagonal.
  if (is.list(features)) {
    features <- unique(unlist(lapply(features, function(x) {
      .validate_features(obj, x, assay = assay)
    }), use.names = FALSE))
  } else {
    features <- .validate_features(obj, features, assay = assay)
  }
  if (length(features) == 0L) {
    stop("No valid features to plot.", call. = FALSE)
  }

  # Convert domain labels only for visualization:
  # 1, 2, 3 ... or Domain_1, Domain_2 ... -> D1, D2, D3 ...
  # "D" for domain, matching plot_st_domain_spatial() and plot_st_domain_area();
  # this function used to prefix "N", so the same domain was called N7 here and
  # D7 on the map beside it, and "N" reads as the niche label used by the
  # neighbourhood module. Original obj[[domain_col]] is not changed.
  domain_raw <- obj@meta.data[[domain_col]]
  domain_chr <- as.character(domain_raw)
  domain_clean <- gsub("^Domain[_\\s-]*", "", domain_chr, ignore.case = TRUE)

  level_df <- unique(data.frame(
    raw = domain_chr,
    clean = domain_clean,
    stringsAsFactors = FALSE
  ))

  if (all(grepl("^[0-9]+$", level_df$clean))) {
    level_df <- level_df[order(as.numeric(level_df$clean)), , drop = FALSE]
  }

  domain_plot <- ifelse(
    grepl("^[0-9]+$", domain_clean),
    paste0("D", domain_clean),
    domain_chr
  )

  domain_levels <- ifelse(
    grepl("^[0-9]+$", level_df$clean),
    paste0("D", level_df$clean),
    level_df$raw
  )
  domain_levels <- unique(domain_levels)

  expr_mat <- .get_expression(obj, features, assay = assay, slot = "data")
  features <- rownames(expr_mat)

  # Build mean / percent per domain x gene, then z-score each gene across
  # domains. Seurat::DotPlot also scales across groups, but feeding it
  # head(markers$gene, k) (markers ordered by domain) paints one or two rows
  # red and leaves the rest white; the scaling itself is fine once every domain
  # contributes markers. Computing the panel ourselves keeps the colour
  # semantics identical to plot_st_niche_rna_dotplot() and puts genes on the
  # y-axis so a top-per-domain gene list reads as a block diagonal.
  spot_domain <- factor(domain_plot, levels = domain_levels)
  keep <- !is.na(spot_domain)
  spot_domain <- droplevels(spot_domain[keep])
  expr_mat <- expr_mat[, keep, drop = FALSE]

  domains <- levels(spot_domain)
  n_domains <- length(domains)
  n_gene <- length(features)

  mean_mat <- matrix(NA_real_, nrow = n_gene, ncol = n_domains,
                     dimnames = list(features, domains))
  pct_mat  <- matrix(NA_real_, nrow = n_gene, ncol = n_domains,
                     dimnames = list(features, domains))

  for (d in domains) {
    idx <- which(spot_domain == d)
    sub <- expr_mat[, idx, drop = FALSE]
    mean_mat[, d] <- Matrix::rowMeans(sub)
    pct_mat[, d]  <- Matrix::rowMeans(sub > 0) * 100
  }

  plot_data <- data.frame(
    domain    = factor(rep(domains, each = n_gene), levels = domains),
    gene      = factor(rep(features, times = n_domains),
                       levels = rev(unique(features))),
    mean_expr = as.vector(mean_mat),
    pct_expr  = as.vector(pct_mat),
    stringsAsFactors = FALSE
  )

  plot_data$expr_z <- stats::ave(
    plot_data$mean_expr, plot_data$gene,
    FUN = function(v) {
      s <- stats::sd(v)
      if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s
    }
  )

  z_lim <- max(abs(plot_data$expr_z), na.rm = TRUE)
  if (!is.finite(z_lim) || z_lim <= 0) z_lim <- 1

  expr_ramp <- if (missing(expr_colors)) .div_ramp_colours else expr_colors
  rotate <- n_domains > 5L || max(nchar(domains)) > 6L

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$domain, y = .data$gene,
                 size = .data$pct_expr, color = .data$expr_z)
  ) +
    ggplot2::geom_point(alpha = 0.95, stroke = 0) +
    ggplot2::scale_color_gradientn(
      colours = expr_ramp,
      limits  = c(-z_lim, z_lim),
      oob     = scales::squish,
      guide   = .colourbar(barheight = 5)
    ) +
    ggplot2::scale_size_continuous(
      name  = sprintf("%% of %s\nexpressing", .plural(.obs_unit(obj), 2)),
      range = c(0.6, dot_scale)
    ) +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = if (rotate) ggplot2::element_text(angle = 45, hjust = 1)
                    else ggplot2::element_text(),
      axis.text.y = ggplot2::element_text(face = "italic"),
      legend.position = "right"
    ) +
    ggplot2::labs(
      title = "Gene expression across spatial domains",
      subtitle = paste0(
        sprintf("%d %s across %d %s", n_gene, .plural("gene", n_gene),
                n_domains, .plural("domain", n_domains)),
        "\nColour: mean expression z-scored across domains; size: detection rate"
      ),
      x = NULL, y = NULL,
      color = "Mean expression\n(z-score)"
    )

  gene_in <- .text_width_in(levels(plot_data$gene))
  width <- if (is.null(save_width)) {
    max(5.2, 0.42 * n_domains + gene_in + 2.6)
  } else {
    save_width
  }
  height <- if (is.null(save_height)) {
    .discrete_axis_height(n_gene, per_row = 0.27, base = 2.3, max = 14)
  } else {
    save_height
  }

  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p
}

#' Plot Gene Expression on Spatial Coordinates
#'
#' Visualizes expression of selected genes overlaid on tissue coordinates.
#' Creates a subplot for each gene with continuous color scale.
#'
#' @param obj Seurat object with spatial coordinates
#' @param features Character vector. Genes to plot
#' @param pt.size Numeric. Point size. Default: 2
#' @param ncol Integer. Number of columns in subplot grid. If NULL, auto-determined.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return patchwork or ggplot2 plot object
#'
#' @examples
#' \dontrun{
#' genes <- c("Gene1", "Gene2", "Gene3", "Gene4")
#' plot_st_domain_expression(st_obj, features = genes, ncol = 2)
#' }
#'
#' @export
plot_st_domain_expression <- function(obj,
                                     features,
                                     pt.size = NULL,
                                     ncol = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  pt_auto <- is.null(pt.size)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)
  .validate_coords(obj)
  .safe_require("ggplot2", "plot_st_domain_expression")

  features <- .validate_features(obj, features)

  coords <- .get_spatial_coords(obj)
  expr_mat <- Seurat::GetAssayData(obj, layer = "data")

  # Auto-determine ncol
  if (is.null(ncol)) {
    ncol <- ceiling(sqrt(length(features)))
  }
  ncol <- max(1L, min(as.integer(ncol), length(features)))

  n_spots <- ncol(obj)
  asp <- diff(range(coords$y, na.rm = TRUE)) / diff(range(coords$x, na.rm = TRUE))
  if (!is.finite(asp) || asp <= 0) asp <- 1
  panel_in <- if (ncol >= 4L) 2.6 else if (ncol == 3L) 3 else 3.6
  if (panel_in * asp > 4.2) panel_in <- 4.2 / asp
  bar_in <- 0.75
  if (isTRUE(pt_auto)) {
    pt.size <- .auto_pt_size_xy(coords$x, coords$y, width_in = panel_in)
  }
  base_sz <- .spaomni_opt("base_size")

  # Create subplot for each gene
  plot_list <- lapply(features, function(gene) {
    plot_data <- data.frame(
      x = coords$x,
      y = coords$y,
      expr = as.numeric(expr_mat[gene, ])
    )
    # Draw the highest-expressing spots last so signal is not hidden under the
    # grey background of zero-count spots.
    plot_data <- plot_data[order(plot_data$expr), , drop = FALSE]

    ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$x, y = .data$y,
                                            color = .data$expr)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = pt.size, alpha = 0.95, shape = 16, stroke = 0),
        n_spots * length(features)
      ) +
      # The package's sequential expression ramp, whose lightness decreases
      # monotonically, so the same gene reads the same way here as on every
      # other expression panel.
      ggplot2::scale_color_gradientn(
        colours = .anno_ramp_expr(),
        name = NULL,
        guide = .colourbar(barheight = max(3, 3.6 * panel_in * asp / 2.4),
                           barwidth = 0.5)
      ) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::labs(title = gene, x = NULL, y = NULL) +
      theme_spaomni_spatial() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold.italic", size = base_sz - 1,
                                           margin = ggplot2::margin(b = 2)),
        legend.box.spacing = grid::unit(3, "pt"),
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        plot.margin = ggplot2::margin(3, 5, 3, 3)
      )
  })

  # Combine plots. `return()` inside tryCatch() would exit the function before
  # the plot is ever written, so assign and fall through instead.
  p_out <- if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(plot_list, ncol = ncol) +
      patchwork::plot_annotation(
        title = "Gene expression in situ",
        subtitle = sprintf("%d %s, %s\nNormalised expression; each panel on its own colour scale",
                           length(features), .plural("gene", length(features)),
                           .count_label(n_spots, .obs_unit(obj))),
        theme = theme_spaomni())
  } else {
    warning("Package 'patchwork' is not installed; returning the first panel ",
            "only. Install it to combine ", length(plot_list), " panels.",
            call. = FALSE)
    plot_list[[1]]
  }

  n_row <- ceiling(length(plot_list) / ncol)
  p_out <- .save_plot_if_requested(p_out, save_path,
                                   width = max(5.2, ncol * (panel_in + bar_in) + 0.3),
                                   height = n_row * (panel_in * asp + 0.32) + 1.15)
  p_out
}


#' Bar Chart of Domain Sizes
#'
#' Visualizes the number of spots (or estimated area) per spatial domain.
#'
#' @param obj Seurat object with spatial domain labels
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#'
#' @examples
#' \dontrun{
#' plot_st_domain_area(st_obj)
#' }
#'
#' @export
plot_st_domain_area <- function(obj, domain_col = "spatial_domain",
                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_st_domain_area")

  domain_stats <- st_domain_stats(obj, domain_col)

  # Every other module-04 figure calls the domains D1...Dn; this one printed the
  # raw ids ("23", "13", "2", ...), so the largest domain had no name in common
  # with itself on the map beside it. Relabel through the shared helper.
  dom_prep <- .prepare_domain_d_labels(domain_stats$domain)
  domain_stats$domain_label <- as.character(dom_prep$labels)
  domain_stats <- domain_stats[order(-domain_stats$n_spots), , drop = FALSE]
  domain_stats$domain_label <- factor(domain_stats$domain_label,
                                      levels = domain_stats$domain_label)

  total <- sum(domain_stats$n_spots)
  n_dom <- nrow(domain_stats)
  # Each bar in its domain's map colour, so the chart and the map beside it
  # are read with one key.
  dom_cols <- dom_prep$colors
  if (is.null(names(dom_cols)) ||
      !all(levels(domain_stats$domain_label) %in% names(dom_cols))) {
    dom_cols <- .palette_for_levels(levels(domain_stats$domain_label))
  }

  p <- ggplot2::ggplot(domain_stats,
                       ggplot2::aes(x = .data$domain_label, y = .data$n_spots,
                                    fill = .data$domain_label)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_text(ggplot2::aes(label = scales::comma(.data$n_spots)),
                       vjust = -0.45,
                       # 26 bars at size 3.5 collided into each other ("1635" ran
                       # into "1624"); scale the count labels to the bar count.
                       size = if (n_dom > 20) 2.5 else 2.9, colour = "grey20") +
    ggplot2::scale_fill_manual(values = dom_cols, guide = "none") +
    # Head-room for the tallest bar's own label, which used to sit on the frame.
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08)),
                                labels = scales::comma) +
    ggplot2::labs(
      title = "Spatial domain sizes",
      subtitle = sprintf("%d domains, %s spots total; ordered by size",
                         n_dom, format(total, big.mark = ",")),
      x = "Spatial domain",
      y = "Number of spots"
    ) +
    theme_spaomni(border = FALSE) +
    ggplot2::theme(
      axis.text.x = if (n_dom > 12) {
        ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
      } else {
        ggplot2::element_text()
      }
    )

  p <- .save_plot_if_requested(p, save_path,
                               width = max(5, 0.34 * n_dom + 1.8), height = 4.4)
  p
}

#' Short node labels for adjacency networks
#'
#' @param levels Character vector of node ids, already ordered.
#' @param prefix Single letter to prepend to the numeric part of each id.
#' @return Character vector of labels, one per level.
#' @keywords internal
.short_node_labels <- function(levels, prefix = "D") {
  # paste0(prefix, seq_along(levels)) names a node after its *rank*, so a gap in
  # the ids -- or a level dropped for having no adjacencies -- silently shifts
  # every label after it, and the network's "D7" stops being the map's "D7".
  # Take the number out of the id itself instead.
  ids <- as.character(levels)
  num <- sub("^[^0-9]*([0-9]+)$", "\\1", ids)
  if (all(grepl("^[0-9]+$", num))) paste0(prefix, num) else ids
}

#' Edge colour ramp for adjacency networks: cool grey (few contacts) to wine
#' @keywords internal
#' @noRd
.adjacency_edge_ramp <- c("#C3C8D4", "#EFAE7F", "#DD7558", "#B8413F", "#7E1E2E")

#' Network theme: the house typography on a blank, axis-free panel
#' @keywords internal
#' @noRd
.network_theme <- function() {
  theme_spaomni(border = FALSE) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      legend.position = "right"
    )
}

#' Render a styled domain adjacency network (shared by ST/SP plotters)
#'
#' @param edge_df Data frame with \code{from}, \code{to} and \code{weight}.
#' @param n_spots_by_domain Named counts used to size the nodes.
#' @param title Plot title.
#' @param seed Seed for the force-directed layout.
#' @param prefix Letter prefix for the short node labels ("D" for domains,
#'   "N" for niches).
#' @param node_legend_title Word for the node entity, used in the subtitle
#'   ("Domain", "Niche"). The node colours themselves get no legend: every node
#'   already carries its own label, so a 28-key colour legend beside them takes
#'   a third of the canvas to repeat what the reader can read off the graph.
#' @param unit Word for what the node sizes count ("spot", "cell").
#' @keywords internal
.plot_domain_adjacency_network <- function(edge_df,
                                          n_spots_by_domain,
                                          title = "Spatial domain adjacency",
                                          seed = 42L,
                                          prefix = "D",
                                          node_legend_title = "Domain",
                                          unit = "spot") {
  domain_levels <- .plot_level_order(unique(c(edge_df$from, edge_df$to)))
  # Name-keyed colours, matching the map and the UMAP of the same domains.
  colors <- .palette_for_levels(domain_levels)

  short_lab <- .short_node_labels(domain_levels, prefix)
  names(short_lab) <- domain_levels

  n_spots <- as.integer(n_spots_by_domain[domain_levels])
  n_spots[is.na(n_spots)] <- 1L
  # The smallest node has to be able to hold its own label: at a fixed floor of
  # 5 a three-character id like "D28" was drawn wider than the circle under it
  # and spilled onto the edges. A point of `size` s is roughly 0.66 * s mm
  # across on these devices, and a character of `text_size` t is about 0.62 * t
  # mm wide.
  text_size <- 3.2
  lab_mm <- 0.62 * text_size * max(nchar(short_lab))
  size_rng <- c(max(5, lab_mm / 0.66 + 1), 0)
  size_rng[2] <- size_rng[1] * 1.7
  if (length(unique(n_spots)) > 1L) {
    node_size <- size_rng[1] + (n_spots - min(n_spots)) /
      (max(n_spots) - min(n_spots)) * diff(size_rng)
  } else {
    node_size <- rep(mean(size_rng), length(domain_levels))
  }
  domain_labels <- factor(
    unname(short_lab[domain_levels]),
    levels = short_lab
  )
  colors_legend <- stats::setNames(colors, unname(short_lab[domain_levels]))

  # A fixed dark label is unreadable on the dark bands of the palette -- "D19"
  # in grey15 on a navy node is a smudge. Pick per node from the fill's
  # relative luminance (Rec. 709).
  rgb_mat <- grDevices::col2rgb(colors) / 255
  lum <- 0.2126 * rgb_mat[1, ] + 0.7152 * rgb_mat[2, ] + 0.0722 * rgb_mat[3, ]
  label_colors <- ifelse(lum < 0.5, "white", "grey10")

  if (requireNamespace("ggraph", quietly = TRUE)) {
    g <- igraph::graph_from_data_frame(
      edge_df[, c("from", "to", "weight")],
      directed = FALSE,
      vertices = data.frame(
        name = domain_levels,
        domain_label = domain_labels,
        size = node_size,
        label = as.character(domain_labels),
        label_colour = unname(label_colors),
        stringsAsFactors = FALSE
      )
    )

    set.seed(seed)
    lay <- igraph::layout_with_fr(g)

    p <- ggraph::ggraph(g, layout = lay) +
      ggraph::geom_edge_arc(
        ggplot2::aes(
          width = .data$weight,
          colour = .data$weight,
          alpha = .data$weight
        ),
        strength = 0.15,
        lineend = "round"
      ) +
      ggraph::geom_node_point(
        ggplot2::aes(size = .data$size, fill = .data$domain_label),
        shape = 21,
        colour = "white",
        stroke = 0.7
      ) +
      ggraph::geom_node_text(
        ggplot2::aes(label = .data$label, colour = .data$label_colour),
        size = text_size,
        fontface = "bold",
        show.legend = FALSE
      ) +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_fill_manual(
        values = colors_legend,
        breaks = levels(domain_labels),
        guide = "none"
      ) +
      ggplot2::scale_size_identity() +
      ggraph::scale_edge_width_continuous(range = c(0.5, 2.8), guide = "none") +
      ggraph::scale_edge_colour_gradientn(
        name = "Adjacency count",
        colours = .adjacency_edge_ramp,
        guide = ggplot2::guide_legend(
          override.aes = list(linewidth = 2.5, alpha = 1),
          order = 1
        )
      ) +
      ggraph::scale_edge_alpha_continuous(range = c(0.45, 0.85), guide = "none") +
      # A force-directed layout regularly puts a node on the convex hull of the
      # coordinates, and theme_void's default zero expansion then clips its label
      # against the panel edge. Pad the panel instead of moving the node.
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.09)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.09)) +
      .network_theme() +
      ggplot2::labs(
        title = title,
        # Node area was a free-floating aesthetic with nothing to read it
        # against; say what it means rather than adding a second legend.
        subtitle = sprintf("%d %s; node size is the %s count (%s to %s)",
                           length(domain_levels),
                           .plural(tolower(node_legend_title),
                                   length(domain_levels)),
                           unit,
                           format(min(n_spots), big.mark = ","),
                           format(max(n_spots), big.mark = ",")))

    return(p)
  }

  # ggplot2 fallback when ggraph is unavailable
  g <- igraph::graph_from_data_frame(edge_df[, c("from", "to")], directed = FALSE)
  igraph::E(g)$weight <- edge_df$weight
  set.seed(seed)
  layout <- igraph::layout_with_fr(g)
  node_df <- data.frame(
    domain = domain_levels,
    domain_label = domain_labels,
    x = layout[match(domain_levels, names(igraph::V(g))), 1],
    y = layout[match(domain_levels, names(igraph::V(g))), 2],
    size = node_size,
    label = as.character(domain_labels),
    label_colour = unname(label_colors),
    stringsAsFactors = FALSE
  )
  edge_plot_df <- data.frame(
    x = node_df$x[match(edge_df$from, node_df$domain)],
    y = node_df$y[match(edge_df$from, node_df$domain)],
    xend = node_df$x[match(edge_df$to, node_df$domain)],
    yend = node_df$y[match(edge_df$to, node_df$domain)],
    weight = edge_df$weight,
    stringsAsFactors = FALSE
  )

  wt_rng <- range(edge_df$weight)
  edge_plot_df$edge_col <- grDevices::colorRampPalette(.adjacency_edge_ramp)(100)[
    pmax(1L, pmin(100L, round((edge_plot_df$weight - wt_rng[1]) /
                                 max(1, diff(wt_rng)) * 99 + 1)))
  ]

  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edge_plot_df,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend, linewidth = .data$weight, colour = .data$edge_col),
      alpha = 0.75,
      lineend = "round"
    ) +
    ggplot2::geom_point(
      data = node_df,
      ggplot2::aes(x = .data$x, y = .data$y, size = .data$size, fill = .data$domain_label),
      shape = 21,
      colour = "white",
      stroke = 0.7
    ) +
    ggplot2::geom_text(
      data = node_df,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                   colour = .data$label_colour),
      size = text_size,
      fontface = "bold",
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = colors_legend,
      breaks = levels(domain_labels),
      guide = "none"
    ) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_linewidth_continuous(name = "Adjacency count", range = c(0.5, 2.8)) +
    .network_theme() +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("%d %s; node size is the %s count (%s to %s)",
                         length(domain_levels),
                         .plural(tolower(node_legend_title),
                                 length(domain_levels)), unit,
                         format(min(n_spots), big.mark = ","),
                         format(max(n_spots), big.mark = ",")))
}

#' Network Graph of Domain Adjacency
#'
#' Creates a network visualization showing which spatial domains are adjacent to each other
#' based on spatial proximity. Edge thickness represents frequency of adjacency.
#'
#' @param obj Seurat object with spatial coordinates and domain labels
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param k Integer. Number of spatial nearest neighbors per spot (default: 6).
#'   For datasets with >= 500 spots, \pkg{FNN} or \pkg{RANN} is used to avoid
#'   building an O(n^2) distance matrix.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 plot object, or \code{NULL} if no adjacencies are found.
#'
#' @details
#' Two domains are considered adjacent if spots from one domain are spatial neighbors
#' (via kNN) of spots from another domain. Edge width reflects how many adjacencies exist.
#'
#' @examples
#' \dontrun{
#' plot_st_domain_adjacency(st_obj)
#' }
#'
#' @export
plot_st_domain_adjacency <- function(obj, domain_col = "spatial_domain", k = 6,
                        save_path = NULL) {
  .validate_seurat(obj)
  .validate_coords(obj)
  .safe_require(c("igraph", "ggplot2"), "plot_st_domain_adjacency")
  .validate_meta_col(obj, domain_col, "domain_col")

  coords <- .get_spatial_coords(obj)[, c("x", "y")]
  domains <- as.character(obj@meta.data[[domain_col]])
  n_cells <- ncol(obj)
  k <- min(k, n_cells - 1L)

  knn_idx <- .st_spatial_knn_idx(coords, k, fn_name = "plot_st_domain_adjacency")

  pair_counts <- list()
  for (i in seq_len(n_cells)) {
    neighbors <- knn_idx[i, ]
    for (j in neighbors) {
      d1 <- domains[i]
      d2 <- domains[j]
      if (d1 != d2) {
        pair <- paste(sort(c(d1, d2)), collapse = "_")
        pair_counts[[pair]] <- (if (is.null(pair_counts[[pair]])) 0L else pair_counts[[pair]]) + 1L
      }
    }
  }

  if (length(pair_counts) == 0L) {
    warning("No domain adjacencies found", call. = FALSE)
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
  p <- .plot_domain_adjacency_network(edge_df, n_spots_by_domain)

  # Square-ish panel for the force layout plus the edge-colour key.
  p <- .save_plot_if_requested(p, save_path, width = 7, height = 6.2)
  p
}

#' Silhouette Plot for Domain Quality Assessment
#'
#' Computes silhouette coefficients to assess domain cohesion and separation quality.
#' Higher silhouette scores indicate better-defined domains.
#'
#' @param obj Seurat object with domain labels
#' @param domain_col Character. Metadata column containing domain labels.
#'   Default: "spatial_domain"
#' @param reduction Character. Space in which the silhouette is computed.
#'   \code{"joint"} (default) reuses the balanced coordinate + expression space
#'   the domains were clustered in. Any reduction name present in the object
#'   (e.g. \code{"pca"}) scores in that reduction instead, which ignores the
#'   geometry half of the domain definition and drives every width negative.
#' @param spatial_weight Numeric. Relative weight of the coordinate block when
#'   \code{reduction = "joint"}; pass the value used for clustering. Default: 1.
#' @param max_cells Integer. Upper bound on the number of spots entering the
#'   silhouette computation. Above this the spots are subsampled in a
#'   domain-stratified way, because \code{cluster::silhouette()} needs a full
#'   n x n distance matrix. Default: 5000.
#' @param seed Integer or NULL. Random seed for the subsample.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A plot object showing silhouette scores
#'
#' @details
#' Silhouette coefficient ranges from -1 to 1:
#' - Values > 0.5: Well-separated domains
#' - Values 0-0.5: Overlapping domains
#' - Values < 0: Potential misclassification
#'
#' @examples
#' \dontrun{
#' plot_st_domain_silhouette(st_obj)
#' }
#'
#' @export
plot_st_domain_silhouette <- function(obj,
                                     domain_col = "spatial_domain",
                                     reduction = "joint",
                                     spatial_weight = 1,
                                     max_cells = 5000,
                                     seed = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("cluster", "plot_st_domain_silhouette")
  .safe_require("ggplot2", "plot_st_domain_silhouette")

  if (!domain_col %in% colnames(obj@meta.data)) {
    stop("Column '", domain_col, "' not found in obj@meta.data. Run ",
         "st_spatial_domain() first.", call. = FALSE)
  }
  domains <- obj@meta.data[[domain_col]]

  # Get the embedding used for the distance calculation
  if (identical(reduction, "joint")) {
    coords_use <- .st_domain_features(obj, spatial_weight = spatial_weight)
  } else if (reduction %in% names(obj@reductions)) {
    emb <- Seurat::Embeddings(obj, reduction = reduction)
    coords_use <- emb[, seq_len(min(10, ncol(emb))), drop = FALSE]
  } else {
    .validate_coords(obj)
    spatial_coords <- .get_spatial_coords(obj)
    coords_use <- as.matrix(spatial_coords[, c("x", "y")])
  }

  # cluster::silhouette() needs a full n x n distance matrix, which is O(n^2):
  # 30k spots would already be 3.4 GB. Silhouette width is a distributional
  # statistic, so a domain-stratified subsample estimates it to well within
  # plotting precision at a fraction of the cost.
  .set_seed(if (is.null(seed)) getOption("SpaOmni.seed", 42) else seed)
  keep <- seq_len(nrow(coords_use))
  if (nrow(coords_use) > max_cells) {
    frac <- max_cells / nrow(coords_use)
    keep <- unlist(lapply(split(seq_len(nrow(coords_use)), as.character(domains)),
                          function(i) {
                            if (length(i) <= 2L) return(i)
                            sample(i, max(2L, round(length(i) * frac)))
                          }), use.names = FALSE)
    keep <- sort(keep)
    .msg("Silhouette on a stratified subsample of ", length(keep), "/",
         nrow(coords_use), " spots")
  }

  dom_keep <- droplevels(factor(domains[keep]))
  if (nlevels(dom_keep) < 2L) {
    stop("Silhouette width needs at least 2 domains; found ",
         nlevels(dom_keep), ".", call. = FALSE)
  }

  dist_mat <- stats::dist(coords_use[keep, , drop = FALSE])
  sil <- cluster::silhouette(as.integer(dom_keep), dist_mat)

  # Classic silhouette layout: bars grouped by domain, descending within each
  # group. `sil` rows stay in input order, so the domain labels must not be
  # reordered independently of the widths.
  # Legend bare "1".."26" here against "D1".."D26" on every other module-04
  # figure made the reader translate between two naming schemes for one set of
  # domains. Use the shared D labels.
  dom_prep <- .prepare_domain_d_labels(dom_keep)
  plot_data <- data.frame(
    silhouette = as.numeric(sil[, "sil_width"]),
    domain = dom_prep$labels,
    stringsAsFactors = FALSE
  )
  plot_data <- plot_data[order(plot_data$domain, -plot_data$silhouette), ]
  plot_data$spot <- seq_len(nrow(plot_data))

  cols <- dom_prep$colors
  overall <- mean(plot_data$silhouette)

  # A 26-key colour legend asks the reader to match 26 near-identical hues to 26
  # unlabelled bands, which is not a readable figure. Put each domain's name on
  # the axis beside its own block -- the classic silhouette layout -- with its
  # mean width, and drop the legend entirely.
  blocks <- lapply(split(plot_data, plot_data$domain), function(d) {
    if (nrow(d) == 0L) return(NULL)
    data.frame(domain = as.character(d$domain[1]),
               mid = mean(range(d$spot)),
               mean_sil = mean(d$silhouette),
               stringsAsFactors = FALSE)
  })
  blocks <- do.call(rbind, blocks)
  blocks$label <- sprintf("%s (%.2f)", blocks$domain, blocks$mean_sil)
  # Block height is proportional to domain size, so the smallest domains occupy
  # a band a pixel or two tall and their labels printed on top of each other.
  # Label what there is room for; the unlabelled bands are too thin to read off
  # the figure anyway and their widths are in st_domain_stats().
  share <- vapply(split(plot_data$spot, plot_data$domain), length, integer(1)) /
           nrow(plot_data)
  blocks$labelled <- share[blocks$domain] >= 0.02
  blocks$label[!blocks$labelled] <- ""

  p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = spot, y = silhouette, fill = domain, colour = domain)
    ) +
    .maybe_rasterise(ggplot2::geom_col(width = 1), nrow(plot_data)) +
    # The overall mean is named in the subtitle rather than printed on the
    # panel, where it sat on top of the first domain's bars.
    ggplot2::geom_hline(yintercept = overall, linetype = "dashed",
                        colour = "grey20", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    # Reversed so D1 sits at the top after coord_flip, the reading order every
    # other module-04 figure uses.
    # Only break where there is a label, so the suppressed domains do not leave
    # bare ticks that read as a rendering fault.
    ggplot2::scale_x_reverse(breaks = blocks$mid[blocks$labelled],
                             labels = blocks$label[blocks$labelled],
                             expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "Domain silhouette widths",
      subtitle = sprintf("%d domains, %s (%s space); dashed line = mean %.3f\nLabel: domain (mean width)%s",
                         nlevels(dom_keep),
                         .count_label(nrow(plot_data), "spot"),
                         reduction, overall,
                         if (all(blocks$labelled)) ""
                         else "; domains under 2% of spots unlabelled"),
      x = NULL, y = "Silhouette width"
    ) +
    theme_spaomni() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank())

  p <- .save_plot_if_requested(p, save_path,
                               width = 6.6,
                               height = max(4.8, 0.3 * nlevels(dom_keep) + 2.6))
  p
}

#' Resolution Scan for Optimal Domain Number
#'
#' Tests multiple resolution parameters and computes silhouette scores
#' to help identify the optimal number of spatial domains.
#'
#' @param obj Seurat object with spatial coordinates
#' @param resolutions Numeric vector. Resolution values to test.
#'   Default: seq(0.2, 2, 0.2)
#' @param reduction Character. Space in which domain separation is scored.
#'   \code{"joint"} (default) reuses the balanced coordinate + expression space
#'   the domains are clustered in, which is the only space in which the
#'   silhouette is a fair criterion. Any reduction name in the object (e.g.
#'   \code{"pca"}) scores in that reduction instead, ignoring geometry.
#' @param dims Integer vector. Dimensions to use when \code{reduction} names a
#'   reduction in the object. Default: 1:30
#' @param k Integer. Number of nearest neighbours passed to
#'   \code{st_spatial_domain()} at each resolution. Default: 10.
#' @param spatial_weight Numeric. Passed to \code{st_spatial_domain()}; see
#'   there for the definition. Default: 1.
#' @param max_cells Integer. Upper bound on the number of spots used to score
#'   each resolution. One fixed subsample is shared across all resolutions so
#'   the silhouette values remain comparable. Default: 5000.
#' @param seed Integer or NULL. Random seed for the subsample and for
#'   clustering.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return Invisibly, a data frame with columns: resolution, n_domains,
#'   mean_silhouette, sd_silhouette, se_silhouette. The scan plot is drawn and, when
#'   \code{save_path} is given, written to disk.
#'
#' @details
#' Higher mean silhouette scores indicate better domain separation.
#' Use this function to guide the choice of resolution parameter for Louvain clustering.
#'
#' @examples
#' \dontrun{
#' scan_results <- plot_st_domain_resolution_scan(st_obj, resolutions = seq(0.2, 2, 0.2))
#' print(scan_results)
#' }
#'
#' @export
plot_st_domain_resolution_scan <- function(obj,
                                          resolutions = seq(0.2, 2, 0.2),
                                          reduction = "joint",
                                          dims = 1:30,
                                          k = 10,
                                          spatial_weight = 1,
                                          max_cells = 5000,
                                          seed = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  .validate_coords(obj)
  .safe_require("cluster", "plot_st_domain_resolution_scan")
  .safe_require("ggplot2", "plot_st_domain_resolution_scan")

  .msg("Scanning ", length(resolutions), " resolution values")

  # Embedding used to score domain separation. The default scores in the same
  # joint coordinate + expression space the domains are built in; scoring in
  # PCA alone makes every silhouette negative, because half of what defines a
  # spatial domain is invisible to it.
  if (identical(reduction, "joint")) {
    coords_use <- .st_domain_features(obj, spatial_weight = spatial_weight)
  } else if (reduction %in% names(obj@reductions)) {
    emb <- Seurat::Embeddings(obj, reduction = reduction)
    dims_use <- intersect(dims, seq_len(ncol(emb)))
    coords_use <- emb[, dims_use, drop = FALSE]
  } else {
    coords_use <- as.matrix(.get_spatial_coords(obj)[, c("x", "y")])
  }

  # One shared, fixed subsample across all resolutions: the full distance
  # matrix is O(n^2) (3.4 GB at 30k spots), and reusing the same spots keeps
  # the silhouette values comparable between resolutions.
  .set_seed(if (is.null(seed)) getOption("SpaOmni.seed", 42) else seed)
  keep <- seq_len(nrow(coords_use))
  if (nrow(coords_use) > max_cells) {
    keep <- sort(sample(keep, max_cells))
    .msg("Scoring on a fixed subsample of ", max_cells, "/",
         nrow(coords_use), " spots")
  }
  dist_mat <- stats::dist(coords_use[keep, , drop = FALSE])

  results_list <- lapply(resolutions, function(res) {
    fail <- data.frame(resolution = res, n_domains = NA_integer_,
                       mean_silhouette = NA_real_, sd_silhouette = NA_real_,
                       se_silhouette = NA_real_)
    tryCatch(
      {
        obj_temp <- st_spatial_domain(obj,
          method = "louvain_spatial",
          resolution = res,
          k = k,
          spatial_weight = spatial_weight,
          seed = seed
        )

        domains <- droplevels(factor(obj_temp$spatial_domain[keep]))
        if (nlevels(domains) < 2L) return(fail)

        sil <- cluster::silhouette(as.integer(domains), dist_mat)

        widths <- sil[, "sil_width"]
        data.frame(
          resolution = res,
          n_domains = nlevels(droplevels(factor(obj_temp$spatial_domain))),
          mean_silhouette = mean(widths),
          sd_silhouette = stats::sd(widths),
          se_silhouette = stats::sd(widths) / sqrt(length(widths))
        )
      },
      error = function(e) {
        warning("Resolution ", res, " failed: ", conditionMessage(e), call. = FALSE)
        fail
      }
    )
  })

  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL

  plot_df <- results_df[stats::complete.cases(results_df), , drop = FALSE]
  if (nrow(plot_df) == 0L) {
    stop("Every resolution in the scan failed; no scan plot can be drawn.",
         call. = FALSE)
  }
  best <- plot_df$resolution[which.max(plot_df$mean_silhouette)]

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = resolution, y = mean_silhouette)) +
    ggplot2::geom_vline(xintercept = best, linetype = "dashed",
                        colour = "#B2182B", linewidth = 0.4) +
    # +/- 1 standard error of the mean, not +/- 1 sd. Per-spot silhouette
    # widths always span most of [-1, 1], so an sd ribbon swamps the curve and
    # says nothing about how precisely each resolution is scored.
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = mean_silhouette - se_silhouette,
                   ymax = mean_silhouette + se_silhouette),
      fill = spaomni_palette[1], alpha = 0.2
    ) +
    ggplot2::geom_line(colour = spaomni_palette[1], linewidth = 0.8) +
    ggplot2::geom_point(colour = spaomni_palette[1], size = 2.4) +
    ggplot2::geom_label(
      ggplot2::aes(label = n_domains),
      vjust = -0.7, size = 3, colour = "grey25",
      fill = "white", label.size = 0, label.padding = grid::unit(0.08, "lines")
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.08, 0.16))) +
    ggplot2::scale_x_continuous(breaks = plot_df$resolution) +
    ggplot2::labs(
      title = "Resolution scan for spatial domains",
      subtitle = paste0("Labels = domain count; ribbon = \u00b11 SE\n",
                        "Dashed line = best mean silhouette (resolution ", best,
                        "; ", .count_label(length(keep), "spot"), ")"),
      x = "Louvain resolution",
      y = "Mean silhouette width"
    ) +
    theme_spaomni()

  p <- .save_plot_if_requested(p, save_path, width = 6.4, height = 4.8)

  invisible(results_df)
}



# Joint coordinate + molecular feature space -----------------------------------
#
# Shared by st_spatial_domain() (clustering) and
# plot_st_domain_resolution_scan() (scoring). Scoring domains in a *different*
# space from the one they were built in is what produced uniformly negative
# silhouette widths: the domains are compact in the joint space by
# construction, and PCA-only distances simply cannot see the geometry half of
# the criterion.
#
# @param obj Seurat object with spatial coordinates.
# @param spatial_weight Numeric >= 0. Relative weight of the coordinate block.
# @param assay Character or NULL. Only used when no PCA reduction is present.
# @param n_pcs Integer. PCs to take when a PCA reduction is present.
# @param n_genes Integer. Variable features to fall back on otherwise.
# @return A numeric matrix, one row per cell, coordinates first.
# @noRd
.st_domain_features <- function(obj, spatial_weight = 1, assay = NULL,
                                n_pcs = 20, n_genes = 2000) {
  coords <- .get_spatial_coords(obj)

  if (is.null(coords) || nrow(coords) == 0) {
    stop("No spatial coordinates found in object.", call. = FALSE)
  }

  coords <- as.data.frame(coords)

  if (!all(c("x", "y") %in% colnames(coords))) {
    stop("Spatial coordinates must contain columns 'x' and 'y'.", call. = FALSE)
  }

  if (!is.null(rownames(coords)) && all(colnames(obj) %in% rownames(coords))) {
    coords <- coords[colnames(obj), c("x", "y"), drop = FALSE]
  } else {
    coords <- coords[, c("x", "y"), drop = FALSE]
  }

  if (nrow(coords) != ncol(obj)) {
    stop(
      "Number of spatial coordinates does not match number of spots/cells: ",
      nrow(coords), " vs ", ncol(obj),
      call. = FALSE
    )
  }

  coords_scaled <- scale(coords)
  coords_scaled[is.na(coords_scaled)] <- 0

  if ("pca" %in% names(obj@reductions)) {
    emb <- Seurat::Embeddings(obj, reduction = "pca")
    emb <- emb[colnames(obj), seq_len(min(n_pcs, ncol(emb))), drop = FALSE]
    mol_scaled <- scale(emb)
  } else {
    if (is.null(assay)) {
      assay <- Seurat::DefaultAssay(obj)
    }

    expr <- tryCatch(
      Seurat::GetAssayData(obj, assay = assay, layer = "data"),
      error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = "data")
    )

    if (nrow(expr) == 0 || ncol(expr) == 0) {
      expr <- tryCatch(
        Seurat::GetAssayData(obj, assay = assay, layer = "counts"),
        error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = "counts")
      )
    }

    features <- Seurat::VariableFeatures(obj)
    if (length(features) == 0) {
      features <- rownames(expr)
    }
    features <- intersect(features, rownames(expr))
    features <- utils::head(features, n_genes)

    mol_scaled <- scale(t(as.matrix(expr[features, , drop = FALSE])))
  }
  mol_scaled[is.na(mol_scaled)] <- 0

  # Balance the two blocks. Two coordinate columns against 20 (PCA) or 2000
  # (gene) molecular columns would contribute a vanishing share of the joint
  # distance, collapsing "spatial domain" into a plain expression cluster.
  # Rescaling the coordinate block to carry the same total variance as the
  # molecular block turns `spatial_weight` into an interpretable trade-off:
  # 1 = geometry and expression weighted equally, 0 = ignore geometry,
  # > 1 = spatially smoother, more contiguous domains.
  coord_w <- spatial_weight * sqrt(ncol(mol_scaled) / ncol(coords_scaled))
  feature_mat <- as.matrix(cbind(coords_scaled * coord_w, mol_scaled))
  feature_mat[!is.finite(feature_mat)] <- 0
  feature_mat
}
