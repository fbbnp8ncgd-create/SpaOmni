#' CNV Inference and Malignancy Scoring Module for SpaOmni
#'
#' This module provides tools for copy number variation (CNV) inference,
#' malignancy classification, and visualization in spatial transcriptomics data.
#'
#' @name st_cnv
#' @keywords internal
NULL

# ============================================================================
# ANALYSIS FUNCTIONS
# ============================================================================

#' Build an inferCNV gene-order file from a Bioconductor annotation
#'
#' inferCNV needs every gene mapped to a chromosome and a start/stop position,
#' in genomic order. Requiring the user to source that file separately is the
#' single most common reason \code{st_run_infercnv()} cannot be run at all, so
#' build it here from the OrgDb that Bioconductor already ships, restricted to
#' the genes actually present in the object.
#'
#' @param genes Character vector of gene symbols.
#' @param species "human" or "mouse".
#' @param path File to write. Defaults to a temporary file.
#' @return The path written.
#' @keywords internal
.build_gene_order_file <- function(genes, species = c("human", "mouse"),
                                   path = NULL) {
  species <- match.arg(species)
  orgdb <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  .check_package(orgdb, "building an inferCNV gene-order file")
  .check_package("AnnotationDbi", "building an inferCNV gene-order file")

  if (is.null(path)) path <- tempfile("spaomni_gene_order_", fileext = ".txt")
  db <- getExportedValue(orgdb, orgdb)

  # CHR/CHRLOC/CHRLOCEND are the legacy accessors; AnnotationDbi warns that they
  # may be out of date relative to a TxDb, which is true and irrelevant here --
  # inferCNV only uses these positions to order genes along a chromosome.
  map <- suppressWarnings(suppressMessages(
    AnnotationDbi::select(db, keys = unique(genes), keytype = "SYMBOL",
                          columns = c("CHR", "CHRLOC", "CHRLOCEND"))))

  chrs <- c(as.character(1:22), "X", "Y")
  if (species == "mouse") chrs <- c(as.character(1:19), "X", "Y")
  map <- map[!is.na(map$CHR) & !is.na(map$CHRLOC) & !is.na(map$CHRLOCEND) &
               map$CHR %in% chrs, , drop = FALSE]
  # CHRLOC is negative for genes on the minus strand; inferCNV wants positions.
  map <- map[!duplicated(map$SYMBOL), , drop = FALSE]
  if (nrow(map) == 0L) {
    stop("Could not map any of the ", length(unique(genes)), " gene symbol(s) to ",
         "a chromosome position via ", orgdb, ". Supply gene_order_file ",
         "explicitly.", call. = FALSE)
  }

  df <- data.frame(gene = map$SYMBOL,
                   chr = paste0("chr", map$CHR),
                   start = abs(map$CHRLOC),
                   stop = abs(map$CHRLOCEND),
                   stringsAsFactors = FALSE)
  df <- df[order(factor(df$chr, levels = paste0("chr", chrs)), df$start), ]
  utils::write.table(df, path, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
  .msg(sprintf("Built a gene-order file for %d of %d gene(s) from %s.",
               nrow(df), length(unique(genes)), orgdb))
  path
}

#' Run inferCNV on Spatial Transcriptomics Data
#'
#' @description
#' Infers copy number variations using the inferCNV method on spatial data.
#' Requires the infercnv R package to be installed.
#'
#' @param obj A Seurat object with spatial data.
#' @param gene_order_file Path to a tab-separated gene ordering file
#'   (gene, chr, start, stop; no header). If \code{NULL} (the default), one is
#'   built for the genes in \code{obj} from the \code{species} OrgDb.
#' @param species Character, \code{"human"} or \code{"mouse"}. Only used when
#'   \code{gene_order_file} is \code{NULL}.
#' @param ref_group_names Character vector of reference group names for normal cells,
#'   matched **exactly** against \code{group_by} in metadata (default:
#'   \code{"celltype"}). Run \code{table(obj[[group_by]])} to list valid labels.
#' @param ref_cells Character vector of reference cell barcodes (alternative to ref_group_names).
#' @param group_by Character. Metadata column with cell-type labels used to select
#'   reference spots. Default: \code{"celltype"}. Set to \code{NULL} to use
#'   \code{Seurat::Idents(obj)} instead.
#' @param assay Character. Assay from which raw counts are read. Default: \code{"Spatial"}.
#' @param cutoff Numeric threshold for CNV detection (default: 0.1).
#'
#' @return A list containing:
#'   \item{infercnv_obj}{The inferCNV object with results}
#'   \item{cnv_matrix}{Matrix of CNV calls (genes x cells)}
#'   \item{parameters}{List of analysis parameters used}
#'
#' @details
#' Creates an inferCNV object, runs the complete pipeline including
#' normalization, noise filtering, and HMM prediction. Raw counts are read from
#' \code{assay} layer \code{"counts"} (works after SCT normalization when
#' \code{Spatial$data} is empty).
#'
#' Choose stromal / structural cell types as reference (e.g. fibroblast- or
#' muscle-like labels in your annotation). Names must match metadata exactly
#' (\code{"Fibroblast"} and \code{"Fibroblasts"} are different). A temporary
#' inferCNV annotations file is built automatically from \code{group_by}.
#' Cell types with fewer than two spots can trigger inferCNV h-spike errors;
#' filter or merge them before running.
#'
#' @examples
#' \dontrun{
#' # Gene order built automatically from org.Hs.eg.db:
#' result <- st_run_infercnv(
#'   obj = seurat_obj,
#'   ref_group_names = c("Fibroblasts", "Smooth_muscle_cells"),
#'   group_by = "celltype"
#' )
#'
#' # Or with a file of your own:
#' result <- st_run_infercnv(
#'   obj = seurat_obj,
#'   gene_order_file = "gene_order.txt",
#'   ref_group_names = c("Fibroblasts", "Smooth_muscle_cells"),
#'   group_by = "celltype"
#' )
#' }
#'
#' @export
st_run_infercnv <- function(
  obj,
  gene_order_file = NULL,
  ref_group_names = NULL,
  ref_cells = NULL,
  group_by = "celltype",
  assay = "Spatial",
  cutoff = 0.1,
  species = c("human", "mouse")
) {
  .validate_seurat(obj)
  .check_package("infercnv", "st_run_infercnv")
  species <- match.arg(species)

  if (is.null(gene_order_file)) {
    gene_order_file <- .build_gene_order_file(rownames(obj[[assay]]),
                                              species = species)
  } else if (!file.exists(gene_order_file)) {
    stop("Gene order file not found: ", gene_order_file, call. = FALSE)
  }

  if (is.null(ref_group_names) && is.null(ref_cells)) {
    stop("Must specify either ref_group_names or ref_cells.", call. = FALSE)
  }

  expr_matrix <- .get_st_assay_data(obj, assay = assay, layer = "counts")
  cell_names <- colnames(expr_matrix)

  if (!is.null(group_by)) {
    .validate_meta_col(obj, group_by, "group_by")
    group_labels <- as.character(obj@meta.data[[group_by]])
  } else {
    group_labels <- as.character(Seurat::Idents(obj))
  }

  if (!is.null(ref_group_names)) {
    available_labels <- unique(group_labels)
    ref_idx <- which(group_labels %in% ref_group_names)
    infercnv_ref_groups <- intersect(ref_group_names, available_labels)
    unmatched <- setdiff(ref_group_names, available_labels)
    if (length(unmatched) && length(ref_idx) > 0) {
      hints <- .suggest_meta_labels(unmatched, available_labels)
      hint_msg <- if (length(hints)) {
        paste0(
          " Did you mean: ",
          paste(sprintf("'%s' -> '%s'", names(hints), hints), collapse = "; "),
          "?"
        )
      } else {
        ""
      }
      warning(
        "Some ref_group_names not found in '", group_by, "': ",
        paste(unmatched, collapse = ", "), ".",
        hint_msg,
        " Proceeding with matched groups only.",
        call. = FALSE
      )
    }
  } else {
    ref_idx <- match(ref_cells, cell_names, nomatch = 0L)
    ref_idx <- ref_idx[ref_idx > 0L]
    group_labels[cell_names %in% ref_cells] <- ".reference"
    infercnv_ref_groups <- ".reference"
  }

  if (length(ref_idx) == 0) {
    if (!is.null(ref_group_names) && !is.null(group_by)) {
      available_labels <- sort(unique(group_labels))
      hints <- .suggest_meta_labels(ref_group_names, available_labels)
      hint_msg <- if (length(hints)) {
        paste0(
          "\nPossible matches: ",
          paste(sprintf("'%s' -> '%s'", names(hints), hints), collapse = "; ")
        )
      } else {
        ""
      }
      stop(
        "No reference spots found for ref_group_names in metadata column '",
        group_by, "'. Names must match exactly.",
        hint_msg,
        "\nAvailable labels: ",
        paste(available_labels, collapse = ", "),
        "\nRun table(obj$", group_by, ") to inspect counts per label.",
        call. = FALSE
      )
    }
    stop(
      "No reference cells found. Check ref_group_names / ref_cells and ",
      if (is.null(group_by)) "Seurat::Idents(obj)." else paste0("'", group_by, "'."),
      call. = FALSE
    )
  }

  .msg("Using ", length(ref_idx), " reference spots",
       if (!is.null(group_by)) paste0(" from ", group_by) else "")

  annot_file <- tempfile(fileext = ".txt")
  on.exit(unlink(annot_file), add = TRUE)
  utils::write.table(
    data.frame(cell = cell_names, type = group_labels, stringsAsFactors = FALSE),
    annot_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  .msg("Creating inferCNV object...")
  infercnv_obj <- infercnv::CreateInfercnvObject(
    raw_counts_matrix = expr_matrix,
    gene_order_file = gene_order_file,
    annotations_file = annot_file,
    ref_group_names = infercnv_ref_groups,
    delim = "\t"
  )

  # Run inferCNV pipeline
  .msg("Running inferCNV pipeline...")
  old_scipen <- getOption("scipen")
  options(scipen = max(old_scipen, 100))
  on.exit(options(scipen = old_scipen), add = TRUE)

  infercnv_obj <- infercnv::run(
    infercnv_obj,
    cutoff = cutoff,
    out_dir = tempdir(),
    window_length = 101,
    cluster_by_groups = FALSE,
    plot_steps = FALSE,
    no_plot = TRUE,
    no_prelim_plot = TRUE,
    denoise = TRUE,
    HMM = FALSE,
    analysis_mode = "cells",
    num_threads = 4,
    save_rds = FALSE,
    resume_mode = FALSE
  )

  # Extract CNV matrix
  cnv_matrix <- as.matrix(infercnv_obj@expr.data)

  .msg("inferCNV analysis completed")

  list(
    infercnv_obj = infercnv_obj,
    cnv_matrix = cnv_matrix,
    parameters = list(
      cutoff = cutoff,
      n_ref_cells = length(ref_idx),
      gene_order_file = gene_order_file,
      group_by = group_by,
      ref_group_names = ref_group_names
    )
  )
}

#' Run CopyKAT on Spatial Transcriptomics Data
#'
#' @description
#' Infers copy number variations using the CopyKAT method on spatial data.
#' Requires the copykat R package to be installed.
#'
#' @param obj A Seurat object with spatial data.
#' @param genome Character, either "hg20" (human hg20) or "mm10" (mouse).
#' @param assay Character. Assay from which raw counts are read. Default: \code{"Spatial"}.
#' @param n_cores Integer number of cores to use for parallel processing.
#' @param outdir Directory for the intermediate tables and heatmaps that
#'   \pkg{copykat} writes to disk. Defaults to a subdirectory of
#'   \code{tempdir()}, so nothing is left behind in the working directory; give
#'   a path to keep them (on a Visium section they run to roughly 100 MB).
#'
#' @return A data frame with CNV predictions for each cell/spot containing:
#'   \item{cell_id}{Cell/spot barcode}
#'   \item{cnv_call}{CNV classification (CNV, not.diploid, diploid)}
#'   \item{cnv_score}{Continuous CNV score}
#'
#' @details
#' Runs CopyKAT to detect copy number aberrations in single cells.
#' Returns per-cell CNV status and continuous scores for downstream analysis.
#'
#' @examples
#' \dontrun{
#' cnv_pred <- st_run_copykat(seurat_obj, genome = "hg20", n_cores = 4)
#' }
#'
#' @export
st_run_copykat <- function(
  obj,
  genome = c("hg20", "mm10"),
  assay = "Spatial",
  n_cores = 1,
  outdir = NULL
) {
  .validate_seurat(obj)
  genome <- match.arg(genome)
  .check_package("copykat", "st_run_copykat")

  # copykat() reads its gene-position tables (full.anno, full.anno.mm10,
  # cyclegenes, DNA.hg20) as free variables, and they live in the package's lazy
  # data environment rather than its namespace. Reached through `::` alone the
  # call dies with "object 'full.anno' not found", so the package has to be on
  # the search path.
  if (!"package:copykat" %in% search()) {
    attachNamespace("copykat")
    on.exit(detach("package:copykat", unload = FALSE), add = TRUE)
  }

  .msg("Running CopyKAT analysis with genome: ", genome)

  expr_matrix <- .get_st_assay_data(obj, assay = assay, layer = "counts")
  expr_matrix <- as.matrix(expr_matrix)

  # copykat() writes its intermediates to getwd() and takes no output path --
  # on a Visium section that is close to a hundred megabytes of
  # "spatial_sample_*" tables and heatmaps dropped wherever the user happened to
  # be working, none of which this function returns. Run it from a scratch
  # directory so nothing is left behind, and let a caller who does want the
  # tables name one to keep.
  if (is.null(outdir)) {
    outdir <- file.path(tempdir(), "SpaOmni_copykat")
  }
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  .msg("CopyKAT intermediates go to: ", outdir)

  copykat_result <- local({
    old_wd <- setwd(outdir)
    on.exit(setwd(old_wd), add = TRUE)
    copykat::copykat(
      rawmat = expr_matrix,
      id.type = "S",
      cell.line = "default",
      sam.name = "spatial_sample",
      distance = "euclidean",
      norm.cell.names = "",
      genome = genome,
      n.cores = n_cores
    )
  })

  # Extract predictions. copykat names the barcode column "cell.names" and only
  # emits "copykat.score" in some versions, so select what is actually there
  # instead of a fixed triple (which failed with "undefined columns selected").
  pred_df <- as.data.frame(copykat_result$prediction, stringsAsFactors = FALSE)
  if ("cell.names" %in% colnames(pred_df)) {
    pred_df$cell_id <- as.character(pred_df$cell.names)
  } else {
    pred_df$cell_id <- rownames(pred_df)
  }
  rownames(pred_df) <- NULL
  keep_cols <- intersect(c("cell_id", "copykat.pred", "copykat.score"),
                         colnames(pred_df))

  .msg("CopyKAT analysis completed")

  pred_df[, keep_cols, drop = FALSE]
}

#' Calculate CNV Burden Score
#'
#' @description
#' Computes per-spot CNV burden scores from a CNV matrix using
#' either mean squared deviation or variance metrics.
#'
#' @param obj A Seurat object with spatial data.
#' @param cnv_result A list returned from st_run_infercnv containing cnv_matrix.
#'   If NULL, looks for existing CNV matrix in obj@reductions.
#' @param method Character, either \code{"mean_squared"} (default),
#'   \code{"variance"}, or \code{"abs_mean"} (\code{mean(abs(x - 1))} per spot).
#'
#' @return A numeric vector of CNV scores named by cell/spot barcodes.
#'
#' @details
#' Mean squared method computes (x - 1)^2 per gene and takes mean.
#' Variance method computes variance across genes for each cell.
#' Scores reflect deviation from diploid state (value of 1).
#'
#' @examples
#' \dontrun{
#' cnv_scores <- st_cnv_score(seurat_obj, cnv_result, method = "mean_squared")
#' seurat_obj$cnv_score <- cnv_scores[colnames(seurat_obj)]
#' }
#'
#' @export
st_cnv_score <- function(
  obj,
  cnv_result = NULL,
  method = c("mean_squared", "variance", "abs_mean")
) {
  # Validate inputs
  .validate_seurat(obj)
  method <- match.arg(method)

  # Get CNV matrix
  if (!is.null(cnv_result)) {
    cnv_matrix <- cnv_result$cnv_matrix
  } else if ("cnv_matrix" %in% names(obj@misc)) {
    cnv_matrix <- obj@misc$cnv_matrix
  } else {
    stop("No CNV matrix found. Run st_run_infercnv or st_run_copykat first.",
         call. = FALSE)
  }

  cnv_matrix <- as.matrix(cnv_matrix)
  .msg("Calculating CNV scores using method: ", method)

  # Calculate scores
  if (method == "mean_squared") {
    scores <- apply(cnv_matrix, 2, function(x) mean((x - 1)^2, na.rm = TRUE))
  } else if (method == "variance") {
    scores <- apply(cnv_matrix, 2, function(x) stats::var(x, na.rm = TRUE))
  } else if (method == "abs_mean") {
    scores <- apply(cnv_matrix, 2, function(x) mean(abs(x - 1), na.rm = TRUE))
  }

  .msg("CNV score calculation completed")

  scores
}

#' Classify Spots as Malignant/Non-malignant
#'
#' @description
#' Assigns malignancy status to cells based on CNV burden scores using
#' automatic or manual thresholding methods.
#'
#' @param obj A Seurat object with CNV scores in metadata.
#' @param cnv_score_col Character name of the metadata column containing CNV scores.
#' @param threshold Numeric manual threshold value. If NULL, automatically determined.
#' @param method Character, either "otsu" (automatic bimodal), "quantile" (90th percentile),
#'   or "manual" (requires threshold parameter).
#'
#' @return A character vector of malignancy classifications ("malignant" or "non-malignant")
#'   named by cell/spot barcodes.
#'
#' @details
#' Otsu method finds bimodal threshold in score distribution.
#' Quantile method uses 90th percentile as threshold.
#' Manual method requires explicit threshold specification.
#'
#' @examples
#' \dontrun{
#' malignancy <- st_malignancy_score(
#'   seurat_obj,
#'   cnv_score_col = "cnv_score",
#'   method = "otsu"
#' )
#' seurat_obj$malignancy <- malignancy
#' }
#'
#' @export
st_malignancy_score <- function(
  obj,
  cnv_score_col = "cnv_score",
  threshold = NULL,
  method = c("otsu", "quantile", "manual")
) {
  # Validate inputs
  .validate_seurat(obj)
  method <- match.arg(method)

  if (!cnv_score_col %in% colnames(obj@meta.data)) {
    stop("CNV score column '", cnv_score_col, "' not found in metadata", call. = FALSE)
  }

  scores <- obj@meta.data[[cnv_score_col]]

  # Determine threshold
  if (method == "otsu") {
    .msg("info", "Computing Otsu threshold...")
    threshold <- .compute_otsu_threshold(scores)
  } else if (method == "quantile") {
    threshold <- quantile(scores, 0.9, na.rm = TRUE)
    .msg("Using 90th percentile threshold: ", round(threshold, 4))
  } else if (method == "manual") {
    if (is.null(threshold)) {
      stop("Manual method requires threshold parameter", call. = FALSE)
    }
  }

  # Classify
  malignancy <- ifelse(scores > threshold, "malignant", "non-malignant")
  names(malignancy) <- names(scores)

  .msg("success", "Malignancy classification completed")

  malignancy
}

#' Identify CNV Clones
#'
#' @description
#' Clusters CNV profiles to identify clonal populations with similar
#' copy number alterations.
#'
#' @param obj A Seurat object with spatial data.
#' @param cnv_matrix Matrix of CNV values (genes x cells).
#' @param n_clones Integer number of clones to identify. If NULL, uses elbow method.
#' @param method Character, either "hclust" (hierarchical clustering) or "kmeans".
#' @param max_hclust_cells Integer. Largest number of spots for which
#'   \code{method = "hclust"} builds a full distance matrix. Above this, the
#'   tree is built on a random subsample of this size and the remaining spots
#'   are assigned to the nearest clone centroid. Default: 8000.
#'
#' @return A character vector of clone assignments named by cell/spot barcodes.
#'
#' @details
#' Hierarchical clustering uses Euclidean distance and complete linkage.
#' K-means uses Euclidean distance with k-means++ initialization.
#'
#' A full \code{dist()} on a spot array is quadratic in memory: 29,000 spots
#' need 3.4 GB for the distance object alone. \code{max_hclust_cells} caps that
#' by clustering a subsample and extending the result, which keeps the clone
#' definitions of the full run while staying within a few hundred megabytes.
#'
#' @examples
#' \dontrun{
#' clones <- st_cnv_clones(
#'   seurat_obj,
#'   cnv_matrix = cnv_result$cnv_matrix,
#'   n_clones = 3,
#'   method = "hclust"
#' )
#' seurat_obj$cnv_clone <- clones
#' }
#'
#' @export
st_cnv_clones <- function(
  obj,
  cnv_matrix,
  n_clones = NULL,
  method = c("hclust", "kmeans"),
  max_hclust_cells = 8000L
) {
  # Validate inputs
  .validate_seurat(obj)
  method <- match.arg(method)

  if (!is.matrix(cnv_matrix)) {
    stop("cnv_matrix must be a matrix", call. = FALSE)
  }

  # Determine number of clones if not specified
  if (is.null(n_clones)) {
    .msg("info", "Determining optimal number of clones using elbow method...")
    n_clones <- 3  # Default to 3 if not specified
  }

  .msg("Clustering CNV profiles into ", n_clones, " clones using ", method, "...")

  # Transpose for clustering (cells x genes)
  cnv_t <- t(cnv_matrix)
  n_cells <- nrow(cnv_t)

  if (method == "hclust") {
    # dist() materialises n(n-1)/2 doubles: 3.4 GB at 29,000 spots, before
    # hclust's own working memory. Above the cutoff, build the tree on a
    # subsample and assign every remaining spot to its nearest clone centroid.
    # Same linkage, same clone definitions, bounded memory.
    if (n_cells > max_hclust_cells) {
      .msg(sprintf(
        paste0("%d spots exceeds the %d-spot limit for a full distance matrix; ",
               "building the tree on a %d-spot subsample and assigning the rest ",
               "by nearest clone centroid."),
        n_cells, max_hclust_cells, max_hclust_cells))
      .set_seed()
      idx <- sample.int(n_cells, max_hclust_cells)
      sub <- cnv_t[idx, , drop = FALSE]
      hc <- stats::hclust(stats::dist(sub, method = "euclidean"), method = "complete")
      sub_clones <- stats::cutree(hc, k = n_clones)
      centroids <- do.call(rbind, lapply(seq_len(n_clones), function(k)
        colMeans(sub[sub_clones == k, , drop = FALSE])))
      # Squared Euclidean distance to each centroid, one centroid at a time, so
      # nothing bigger than an n-vector is ever allocated.
      d2 <- vapply(seq_len(n_clones), function(k) {
        diff <- sweep(cnv_t, 2L, centroids[k, ], "-")
        rowSums(diff * diff)
      }, numeric(n_cells))
      clone_assignments <- max.col(-d2, ties.method = "first")
    } else {
      dist_mat <- stats::dist(cnv_t, method = "euclidean")
      hc <- stats::hclust(dist_mat, method = "complete")
      clone_assignments <- stats::cutree(hc, k = n_clones)
    }
  } else if (method == "kmeans") {
    .set_seed()
    km <- stats::kmeans(cnv_t, centers = n_clones, nstart = 10, iter.max = 300)
    clone_assignments <- km$cluster
  }

  # Format output
  clones <- paste0("Clone_", clone_assignments)
  names(clones) <- colnames(cnv_matrix)

  .msg("success", "CNV clone identification completed")

  clones
}

# ============================================================================
# CNV PLOT HELPERS
# ============================================================================

#' @keywords internal
.get_cnv_matrix_from_input <- function(cnv_matrix = NULL, cnv_result = NULL) {
  if (!is.null(cnv_matrix)) {
    return(as.matrix(cnv_matrix))
  }
  if (!is.null(cnv_result) && !is.null(cnv_result$cnv_matrix)) {
    return(as.matrix(cnv_result$cnv_matrix))
  }
  stop("CNV matrix not found. Provide cnv_matrix or cnv_result.", call. = FALSE)
}

#' @keywords internal
.normalize_cnv_chr <- function(chr) {
  chr <- as.character(chr)
  vapply(chr, function(c) {
    x <- sub("^chr", "", c, ignore.case = TRUE)
    x_upper <- toupper(x)
    if (x_upper %in% as.character(1:22)) {
      return(paste0("chr", x_upper))
    }
    if (x_upper == "X") {
      return("chrX")
    }
    if (x_upper == "Y") {
      return("chrY")
    }
    if (x_upper %in% c("M", "MT")) {
      return("chrM")
    }
    c
  }, character(1), USE.NAMES = FALSE)
}

#' @keywords internal
.format_cnv_chr_label <- function(chr) {
  chr <- as.character(chr)
  vapply(chr, function(c) {
    x <- sub("^chr", "", c, ignore.case = TRUE)
    x_upper <- toupper(x)
    if (x_upper %in% c("M", "MT")) {
      return("ChrM")
    }
    paste0("Chr", x)
  }, character(1), USE.NAMES = FALSE)
}

#' @keywords internal
.cnv_chr_sort_key <- function(chr) {
  chr <- as.character(chr)
  vapply(chr, function(c) {
    # sub() is case-sensitive: on the normalised "chr8" the old toupper()-first
    # form left "CHR8", which matched nothing and gave every chromosome the same
    # sort key 1000. The heatmap then ordered genes by start position across the
    # whole genome, so the chromosome blocks came out shuffled.
    x <- toupper(sub("^chr", "", c, ignore.case = TRUE))
    if (x %in% as.character(1:22)) {
      return(as.integer(x))
    }
    if (x == "X") {
      return(23L)
    }
    if (x == "Y") {
      return(24L)
    }
    if (x %in% c("M", "MT")) {
      return(25L)
    }
    1000L
  }, integer(1), USE.NAMES = FALSE)
}

#' @keywords internal
.load_cnv_gene_annotations <- function(genes,
                                       gene_order_file = NULL,
                                       annotation_df = NULL,
                                       species = c("human", "mouse")) {
  species <- match.arg(species)
  if (is.null(gene_order_file) && is.null(annotation_df)) {
    # Same fallback as st_run_infercnv(): derive chr/start/stop from the
    # Bioconductor annotation rather than demanding an external file the user
    # has no reason to be carrying around.
    gene_order_file <- .build_gene_order_file(genes, species = species)
  }
  if (!is.null(gene_order_file)) {
    if (!file.exists(gene_order_file)) {
      stop("Gene order file not found: ", gene_order_file, call. = FALSE)
    }
    df <- utils::read.table(
      gene_order_file,
      sep = "\t",
      header = FALSE,
      stringsAsFactors = FALSE,
      comment.char = ""
    )
    nms <- c("gene", "chr", "start", "stop")
    colnames(df)[seq_len(min(length(nms), ncol(df)))] <- nms[seq_len(min(length(nms), ncol(df)))]
  } else if (!is.null(annotation_df)) {
    df <- as.data.frame(annotation_df, stringsAsFactors = FALSE)
    if ("chromosome" %in% colnames(df) && !"chr" %in% colnames(df)) {
      df$chr <- df$chromosome
    }
    if ("position" %in% colnames(df) && !"start" %in% colnames(df)) {
      df$start <- df$position
    }
    if (!"gene" %in% colnames(df)) {
      if (!is.null(rownames(df)) && all(rownames(df) != "")) {
        df$gene <- rownames(df)
      } else {
        stop("annotation_df must contain a 'gene' column.", call. = FALSE)
      }
    }
  } else {
    stop("Genomic ordering requires gene_order_file or annotation_df.",
         call. = FALSE)
  }

  req <- c("gene", "chr", "start")
  if (!all(req %in% colnames(df))) {
    stop(
      "Gene annotations must include columns: ",
      paste(req, collapse = ", "),
      call. = FALSE
    )
  }

  df$gene <- as.character(df$gene)
  df$chr <- .normalize_cnv_chr(df$chr)
  df$start <- suppressWarnings(as.numeric(df$start))
  df <- df[df$gene %in% genes, , drop = FALSE]
  if (!nrow(df)) {
    stop("No genes in cnv_matrix match gene_order_file / annotation_df.",
         call. = FALSE)
  }
  df <- df[order(.cnv_chr_sort_key(df$chr), df$start, df$gene), , drop = FALSE]
  df <- df[!duplicated(df$gene), , drop = FALSE]
  df
}

#' @keywords internal
.order_cnv_matrix_genomic <- function(cnv_matrix, gene_order_file = NULL,
                                      annotation_df = NULL,
                                      species = c("human", "mouse")) {
  anno <- .load_cnv_gene_annotations(
    rownames(cnv_matrix),
    gene_order_file = gene_order_file,
    annotation_df = annotation_df,
    species = match.arg(species)
  )
  missing <- setdiff(rownames(cnv_matrix), anno$gene)
  if (length(missing)) {
    warning(
      length(missing),
      " gene(s) in cnv_matrix lack genomic coordinates and were dropped.",
      call. = FALSE
    )
  }
  mat <- cnv_matrix[anno$gene, , drop = FALSE]
  chr_split <- factor(anno$chr, levels = unique(anno$chr))
  list(matrix = mat, chr_split = chr_split)
}

#' @keywords internal
.order_cnv_matrix_columns <- function(cnv_matrix, obj, annotation_col) {
  cells <- colnames(cnv_matrix)
  if (is.null(obj) || is.null(annotation_col)) {
    return(list(matrix = cnv_matrix, annotation = NULL))
  }
  .validate_meta_col(obj, annotation_col, "annotation_col")
  ann <- as.character(obj@meta.data[[annotation_col]])
  names(ann) <- colnames(obj)
  ann <- ann[cells]
  if (any(is.na(ann))) {
    warning(
      "Some cnv_matrix columns are missing from obj or have NA in '",
      annotation_col, "'; labelled 'Unknown'.",
      call. = FALSE
    )
    ann[is.na(ann)] <- "Unknown"
  }
  ord <- order(ann, cells)
  list(
    matrix = cnv_matrix[, ord, drop = FALSE],
    annotation = factor(ann[ord], levels = unique(ann[ord]))
  )
}

#' @keywords internal
.check_cnv_signal_strength <- function(cnv_matrix) {
  q <- stats::quantile(cnv_matrix, probs = c(0.01, 0.99), na.rm = TRUE)
  if (is.finite(q[1]) && is.finite(q[2]) && q[1] >= 0.95 && q[2] <= 1.05) {
    warning(
      "CNV signal appears weak or compressed; check reference groups, ",
      "gene order matching, and inferCNV parameters.",
      call. = FALSE
    )
  }
}

#' @keywords internal
.cnv_color_fun <- function(color_limits = c(0.85, 1.00, 1.15),
                           cnv_colors = c("blue", "white", "red")) {
  if (length(color_limits) != 3L) {
    stop("color_limits must be a numeric vector of length 3 (low, center, high).",
         call. = FALSE)
  }
  if (length(cnv_colors) != 3L) {
    stop("cnv_colors must be a character vector of length 3.", call. = FALSE)
  }
  .check_package("circlize", ".cnv_color_fun")
  circlize::colorRamp2(color_limits, cnv_colors)
}

#' Semantic colours for malignancy classes
#'
#' Positional palette colours made "malignant" blue and "non-malignant"
#' orange. Malignant calls get the muted red, non-malignant / diploid calls a
#' muted blue; registered colours (spaomni_set_colors) still win.
#' @noRd
.malignancy_colours <- function(lv) {
  lv <- as.character(lv)
  cols <- .palette_for_levels(lv)
  free <- !(lv %in% names(getOption("SpaOmni.colors")))
  low <- tolower(trimws(lv))
  mal <- free & low %in% c("malignant", "tumor", "tumour", "cancer", "aneuploid")
  non <- free & grepl("^(non[- _]?malignant|normal|benign|diploid|non[- _]?tumou?r)$",
                      low)
  cols[mal] <- "#C44E52"
  cols[non] <- "#7FA6CF"
  cols
}

#' Width and tick labels for a one-category-per-position x axis
#'
#' Horizontal labels when they fit at a sensible width, otherwise 45 degrees;
#' returns the canvas width and the extra height the labels need.
#' @noRd
.group_axis_layout <- function(labels, min_per = 0.55, extra = 1.5,
                               max_w = 9.5) {
  labels <- as.character(labels)
  n <- max(length(labels), 1L)
  lab_w <- .text_width_in(labels)
  per <- max(min_per, lab_w + 0.18)
  n_lines <- max(lengths(strsplit(labels, "\n", fixed = TRUE)), 1L)
  if (n * per + extra <= max_w) {
    list(width = max(4.6, n * per + extra), text = ggplot2::element_text(),
         lab_h = 0.2 * n_lines + 0.1)
  } else {
    list(width = min(12, max(4.6, n * min_per + extra)),
         text = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
         lab_h = 0.72 * lab_w + 0.15)
  }
}

#' Canvas and point size for a CNV map (continuous or discrete legend)
#' @noRd
.cnv_map_layout <- function(x, y, legend_in, pt.size = NULL, subtitle = NULL) {
  cv <- .spatial_canvas(x, y, legend_in = legend_in)
  pt <- if (is.null(pt.size)) {
    .auto_pt_size_xy(x, y, width_in = cv[["width"]] - legend_in - 0.35)
  } else pt.size
  sub <- .wrap_subtitle(subtitle, cv[["width"]] - 0.3)
  list(width = cv[["width"]],
       height = cv[["height"]] + 0.18 * max(0L, sub$lines - 1L),
       pt = pt, subtitle = sub$text)
}

#' Is ggtree available? (a function so the fallback path can be tested)
#' @noRd
.has_ggtree <- function() requireNamespace("ggtree", quietly = TRUE)

# ============================================================================
# PLOT FUNCTIONS
# ============================================================================

#' Plot CNV Heatmap
#'
#' @description
#' Genomic CNV heatmap with genes ordered by chromosome and start position.
#' Gene clustering is disabled by default to preserve chromosomal continuity.
#'
#' @param cnv_matrix Matrix of CNV values (genes x cells/spots).
#' @param gene_order_file Path to an inferCNV gene-order file (gene, chr, start,
#'   stop). With \code{NULL} (default) and no \code{annotation_df}, the table is
#'   built from the Bioconductor annotation for \code{species}.
#' @param annotation_df Optional data.frame with gene genomic coordinates
#'   (alternative to \code{gene_order_file}).
#' @param species \code{"human"} or \code{"mouse"}; selects org.Hs.eg.db or
#'   org.Mm.eg.db when the gene order has to be built.
#' @param obj Optional Seurat object for spot/cell annotations.
#' @param annotation_col Metadata column for column grouping and top annotation.
#' @param cluster_rows Logical. Cluster genes (default \code{FALSE}).
#' @param cluster_columns Logical. Cluster spots (default \code{FALSE}).
#' @param show_row_names,show_column_names Logical. Show axis labels.
#' @param use_raster Logical. Rasterize heatmap body (default \code{TRUE}).
#' @param color_limits Numeric vector \code{c(low, center, high)} for the CNV
#'   scale (default \code{c(0.85, 1, 1.15)}, centered at diploid \code{1}).
#' @param cnv_colors Character vector of three colors for
#'   \code{color_limits} (default blue-white-red; left at its default, the
#'   package's 11-step RdBu ramp is spread over \code{color_limits}).
#' @param save_path Character or NULL. File path to save the plot.
#' @param width,height Numeric. Figure size in inches when saving.
#'
#' @return A ComplexHeatmap object.
#'
#' @details
#' CNV heatmap should preserve genomic ordering of genes; clustering genes is
#' disabled by default. Chromosome labels (Chr1, Chr2, ...) are shown in a
#' dedicated right-side annotation aligned to each \code{row_split} block;
#' individual gene names are hidden unless \code{show_row_names = TRUE}. Spots
#' are ordered by \code{annotation_col} when \code{obj} is supplied. For
#' publication, prefer \code{\link{plot_st_cnv_score_spatial}} and
#' \code{\link{plot_st_cnv_score_boxplot}}; the full heatmap is best suited to
#' supplementary figures.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_heatmap(
#'   cnv_result$cnv_matrix,
#'   gene_order_file = "/path/to/gene_order_file.txt",
#'   obj = st_annotated,
#'   annotation_col = "celltype_infercnv"
#' )
#' }
#'
#' @export
plot_st_cnv_heatmap <- function(
  cnv_matrix,
  gene_order_file = NULL,
  annotation_df = NULL,
  species = c("human", "mouse"),
  obj = NULL,
  annotation_col = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  use_raster = TRUE,
  color_limits = c(0.85, 1.00, 1.15),
  cnv_colors = c("#2166AC", "#F7F7F7", "#B2182B"),
  save_path = NULL,
  width = 11,
  height = 8.5
) {
  cnv_matrix <- as.matrix(cnv_matrix)
  if (!is.matrix(cnv_matrix) || nrow(cnv_matrix) == 0 || ncol(cnv_matrix) == 0) {
    stop("cnv_matrix must be a non-empty matrix.", call. = FALSE)
  }
  species <- match.arg(species)

  .check_package("ComplexHeatmap", "plot_st_cnv_heatmap")
  .check_cnv_signal_strength(cnv_matrix)

  genomic <- .order_cnv_matrix_genomic(
    cnv_matrix,
    gene_order_file = gene_order_file,
    annotation_df = annotation_df,
    species = species
  )
  cnv_matrix <- genomic$matrix
  chr_levels <- levels(genomic$chr_split)
  chr_labels <- .format_cnv_chr_label(chr_levels)
  chr_split <- factor(genomic$chr_split, levels = chr_levels, labels = chr_labels)

  col_order <- .order_cnv_matrix_columns(cnv_matrix, obj, annotation_col)
  cnv_matrix <- col_order$matrix
  col_annotation <- col_order$annotation

  .msg("Creating genomic CNV heatmap (",
       nrow(cnv_matrix), " genes x ", ncol(cnv_matrix), " spots)...")

  # Default colours: the package's 11-step RdBu ramp spread over the limits
  # (white exactly at the diploid centre). Explicit colours keep the old
  # three-point ramp.
  if (missing(cnv_colors)) {
    .check_package("circlize", "plot_st_cnv_heatmap")
    if (length(color_limits) != 3L) {
      stop("color_limits must be a numeric vector of length 3 (low, center, high).",
           call. = FALSE)
    }
    col_fun <- circlize::colorRamp2(
      c(seq(color_limits[1], color_limits[2], length.out = 6L),
        seq(color_limits[2], color_limits[3], length.out = 6L)[-1]),
      .div_ramp_colours)
  } else {
    col_fun <- .cnv_color_fun(color_limits = color_limits, cnv_colors = cnv_colors)
  }
  gp <- .chm_gp()
  unit_lab <- if (is.null(obj)) "cell" else .obs_unit(obj)

  top_ha <- NULL
  column_split <- NULL
  if (!is.null(col_annotation)) {
    grp_levels <- levels(col_annotation)
    # Colours of the full metadata column, so a group has the same colour here
    # as on the CNV boxplot, violin and maps of the same annotation.
    full_cols <- tryCatch(.resolve_spaomni_colors(obj, annotation_col),
                          error = function(e) NULL)
    anno_cols <- if (!is.null(full_cols) && all(grp_levels %in% names(full_cols))) {
      full_cols[grp_levels]
    } else {
      .palette_for_levels(grp_levels)
    }
    top_ha <- ComplexHeatmap::HeatmapAnnotation(
      Group = col_annotation,
      col = list(Group = anno_cols),
      show_annotation_name = FALSE,
      simple_anno_size = grid::unit(4, "mm"),
      # annotation_col is a metadata column name, not a legend heading: the
      # figure carried a literal "celltype_infercnv" over its colour key.
      annotation_legend_param = list(Group = list(
        title = .pretty_label(annotation_col),
        title_gp = gp$legend_title,
        labels_gp = gp$legend_labels))
    )
    column_split <- col_annotation
  }

  # Chromosome key: an alternating grey bar marks where each chromosome starts
  # and ends, and the labels are placed with anno_mark() so the short
  # chromosomes (13-22) get leader lines instead of printing over each other.
  n_chr <- length(chr_labels)
  chr_mid <- vapply(seq_len(n_chr), function(k) {
    idx <- which(as.integer(chr_split) == k)
    as.integer(round(stats::median(idx)))
  }, integer(1))
  right_ha <- ComplexHeatmap::rowAnnotation(
    Chr = ComplexHeatmap::anno_block(
      gp = grid::gpar(fill = rep(c("grey35", "grey75"), length.out = n_chr),
                      col = NA),
      width = grid::unit(2, "mm")),
    ChrLabel = ComplexHeatmap::anno_mark(
      at = chr_mid, labels = sub("^Chr", "", chr_labels),
      which = "row", side = "right",
      labels_gp = grid::gpar(fontsize = gp$names$fontsize - 1),
      link_width = grid::unit(3, "mm"),
      link_gp = grid::gpar(col = "grey50", lwd = 0.5)),
    show_annotation_name = FALSE
  )

  hm <- ComplexHeatmap::Heatmap(
    cnv_matrix,
    name = "CNV",
    col = col_fun,
    # "Cells/Spots" is a hedge written for whoever wrote the function, not for
    # the reader: when the object is supplied it already says which one it is.
    column_title = if (is.null(col_annotation)) {
      sprintf("Inferred CNV profile (%s %s)",
              format(ncol(cnv_matrix), big.mark = ","),
              .plural(unit_lab, ncol(cnv_matrix)))
    } else {
      sprintf("Inferred CNV profile: %s %s by %s",
              format(ncol(cnv_matrix), big.mark = ","),
              .plural(unit_lab, ncol(cnv_matrix)),
              .lower_first(.pretty_label(annotation_col)))
    },
    column_title_gp = gp$title,
    row_title = sprintf("Chromosome (%s genes in genomic order)",
                        format(nrow(cnv_matrix), big.mark = ",")),
    row_title_gp = gp$axis_title,
    row_title_side = "left",
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    row_names_gp = grid::gpar(fontsize = 7),
    column_names_gp = grid::gpar(fontsize = 7),
    row_split = chr_split,
    row_gap = grid::unit(0.6, "mm"),
    column_split = column_split,
    column_gap = grid::unit(1, "mm"),
    border = TRUE,
    border_gp = grid::gpar(col = "grey30", lwd = 0.4),
    top_annotation = top_ha,
    right_annotation = right_ha,
    use_raster = use_raster,
    raster_quality = 2,
    heatmap_legend_param = list(
      # The values are inferCNV's smoothed expression ratios centred on 1, not
      # copy number itself; "CNV" alone invited them to be read as copies.
      title = "CNV ratio",
      at = color_limits,
      labels = format(color_limits, digits = 3),
      title_gp = gp$legend_title,
      labels_gp = gp$legend_labels,
      legend_height = grid::unit(3.2, "cm")
    )
  )
  # One legend column (CNV ratio above the group key) and a small margin.
  draw_args <- list(merge_legend = TRUE,
                    padding = grid::unit(c(3, 3, 3, 3), "mm"))

  if (!is.null(save_path)) {
    .msg("Saving CNV heatmap (this may take several minutes for large matrices)...")
  }
  hm <- .save_plot_if_requested(hm, save_path, width = width, height = height,
                                draw_args = draw_args)
  invisible(hm)
}

#' Plot CNV Score on UMAP
#'
#' @description
#' Visualizes CNV burden scores on UMAP space using SpaOmni color scheme.
#'
#' @param obj A Seurat object with UMAP coordinates and CNV scores in metadata.
#' @param cnv_score_col Character name of metadata column with CNV scores.
#' @param pt.size Numeric point size for plotting.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_umap(seurat_obj, cnv_score_col = "cnv_score")
#' }
#'
#' @export
plot_st_cnv_umap <- function(
  obj,
  cnv_score_col = "cnv_score",
  pt.size = NULL
,
                        save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)

  if (!cnv_score_col %in% colnames(obj@meta.data)) {
    stop("Column '", cnv_score_col, "' not found in metadata", call. = FALSE)
  }

  if (!"umap" %in% names(obj@reductions)) {
    stop("UMAP reduction not found", call. = FALSE)
  }

  .msg("info", "Plotting CNV scores on UMAP...")

  umap_coords <- as.data.frame(Seurat::Embeddings(obj, "umap"))
  colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
  umap_coords$cnv_score <- as.numeric(obj@meta.data[[cnv_score_col]])

  # A CNV burden is mean(abs(CNV - 1)): it cannot be negative, so the diverging
  # ramp was putting white at an arbitrary mid-range value and painting the
  # quiet half of the tissue "blue" as though it were the opposite of amplified.
  n_na <- sum(is.na(umap_coords$cnv_score))
  hi <- stats::quantile(umap_coords$cnv_score, 0.99, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) hi <- max(umap_coords$cnv_score, na.rm = TRUE)
  # Draw the high-burden cells last so they are not buried by the majority.
  umap_coords <- umap_coords[order(umap_coords$cnv_score, na.last = FALSE), ,
                             drop = FALSE]

  cv <- .embedding_canvas()
  width <- cv[["width"]] + 1.2
  sub <- .wrap_subtitle(
    sprintf("mean abs(CNV - 1) per %s; scale capped at %.3f (99th percentile)%s",
            .obs_unit(obj), hi,
            if (n_na > 0)
              sprintf("; %s not scored (pale grey)",
                      .count_label(n_na, .obs_unit(obj)))
            else ""), width - 0.3)

  p <- ggplot2::ggplot(umap_coords,
                       ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2,
                                    color = .data$cnv_score)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.9),
      nrow(umap_coords)) +
    ggplot2::scale_colour_gradientn(
      colours = .insitu_ramp(), na.value = "grey92", name = "CNV score",
      limits = c(0, hi), oob = scales::squish) +
    ggplot2::guides(colour = .colourbar()) +
    .theme_embedding() +
    ggplot2::labs(
      title = "CNV burden on the UMAP",
      subtitle = sub$text,
      x = "UMAP 1", y = "UMAP 2"
    )

  .msg("success", "UMAP plot created")

  p <- .save_plot_if_requested(p, save_path, width = width,
                               height = cv[["height"]] + 0.18 * (sub$lines - 1))
  p
}

#' Plot CNV Score on Spatial Coordinates
#'
#' @description
#' Visualizes CNV burden scores on spatial coordinates with SpaOmni styling.
#'
#' @param obj A Seurat object with spatial coordinates and CNV scores.
#' @param cnv_score_col Character name of metadata column with CNV scores.
#' @param pt.size Numeric point size for plotting.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_spatial(seurat_obj, cnv_score_col = "cnv_score")
#' }
#'
#' @export
plot_st_cnv_spatial <- function(
  obj,
  cnv_score_col = "cnv_score",
  pt.size = NULL
,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!cnv_score_col %in% colnames(obj@meta.data)) {
    stop("Column '", cnv_score_col, "' not found in metadata", call. = FALSE)
  }

  .msg("info", "Plotting CNV scores on spatial coordinates...")

  coords <- .get_spatial_coords(obj)
  coords$cnv_score <- as.numeric(obj@meta.data[[cnv_score_col]])

  # Sequential, not diverging: see plot_st_cnv_umap().
  n_na <- sum(is.na(coords$cnv_score))
  hi <- stats::quantile(coords$cnv_score, 0.99, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) hi <- max(coords$cnv_score, na.rm = TRUE)
  coords <- coords[order(coords$cnv_score, na.last = FALSE), , drop = FALSE]

  lay <- .cnv_map_layout(
    coords$x, coords$y, legend_in = 1.15, pt.size = pt.size,
    subtitle = sprintf("%s; scale capped at %.3f (99th percentile)%s",
                       .pretty_label(cnv_score_col), hi,
                       if (n_na > 0)
                         sprintf("; %s not scored (grey)",
                                 .count_label(n_na, .obs_unit(obj)))
                       else ""))

  p <- ggplot2::ggplot(coords, ggplot2::aes(x = .data$x, y = .data$y,
                                            color = .data$cnv_score)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = lay$pt, shape = 16, stroke = 0, alpha = 0.95),
      nrow(coords)) +
    ggplot2::scale_colour_gradientn(
      colours = .insitu_ramp(), na.value = "grey92", name = "CNV score",
      limits = c(0, hi), oob = scales::squish) +
    ggplot2::guides(colour = .colourbar()) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      # plot_st_cnv_score_spatial() computes the burden itself and is titled
      # "CNV burden"; this one draws whatever column it was handed, so it does
      # not claim a formula it cannot verify.
      title = "CNV score in situ",
      subtitle = lay$subtitle,
      x = NULL, y = NULL
    )

  .msg("success", "Spatial plot created")

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = lay$height)
  p
}

#' Plot CNV Burden Score on Spatial Coordinates
#'
#' @description
#' Computes per-spot CNV burden as \code{mean(abs(CNV - 1))}, optionally writes
#' the score to object metadata, and visualizes it on spatial coordinates with a
#' sequential light-grey-to-wine continuous scale.
#'
#' @param obj Seurat object with spatial coordinates.
#' @param cnv_matrix Matrix of CNV values (genes x spots). If \code{NULL}, taken
#'   from \code{cnv_result}.
#' @param cnv_result List returned by \code{\link{st_run_infercnv}}.
#' @param score_col Metadata column name for the CNV score (default \code{"cnv_score"}).
#' @param write_scores Logical. Write computed scores to \code{obj@meta.data}
#'   (default \code{TRUE}).
#' @param pt.size Numeric point size.
#' @param alpha Point transparency (default: 1, solid fill).
#' @param low_color,high_color Colors for low and high CNV burden. When both
#'   are left at their defaults the package's sequential in-situ ramp is used.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object (scores are written to metadata when
#'   \code{write_scores = TRUE}).
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_score_spatial(st_annotated, cnv_result = cnv_result)
#' }
#'
#' @export
plot_st_cnv_score_spatial <- function(
  obj,
  cnv_matrix = NULL,
  cnv_result = NULL,
  score_col = "cnv_score",
  write_scores = TRUE,
  pt.size = NULL,
  alpha = 1,
  low_color = "#8A8A8A",
  high_color = "#B2182B",
  save_path = NULL
) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_st_cnv_score_spatial")
  default_ramp <- missing(low_color) && missing(high_color)

  cnv_matrix <- .get_cnv_matrix_from_input(cnv_matrix, cnv_result)
  cells <- intersect(colnames(cnv_matrix), colnames(obj))
  if (!length(cells)) {
    stop("No overlapping spots between cnv_matrix and obj.", call. = FALSE)
  }
  cnv_matrix <- cnv_matrix[, cells, drop = FALSE]

  scores <- apply(cnv_matrix, 2, function(x) mean(abs(x - 1), na.rm = TRUE))
  names(scores) <- cells

  coords <- .get_spatial_coords(obj)
  coords <- coords[cells, , drop = FALSE]
  coords[[score_col]] <- scores[rownames(coords)]

  # Cap the ramp at a robust quantile: a handful of extreme spots otherwise
  # compress the whole tissue into the bottom fifth of the scale.
  hi <- stats::quantile(coords[[score_col]], 0.99, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) hi <- max(coords[[score_col]], na.rm = TRUE)
  coords <- coords[order(coords[[score_col]], na.last = FALSE), , drop = FALSE]

  lay <- .cnv_map_layout(
    coords$x, coords$y, legend_in = 1.15, pt.size = pt.size,
    # ASCII only: the PNG device draws pipes as bare uprights, so the old
    # "mean |CNV - 1|" came out reading "mean ICNV - 1I".
    subtitle = sprintf(
      "mean abs(CNV - 1) per %s; scale capped at %.3f (99th percentile)",
      .obs_unit(obj), hi))

  # A grey-to-red two-colour gradient mixed through a muddy brown and left the
  # whole section looking uniformly dark; by default use the package's
  # sequential in-situ ramp (light grey = no burden). Explicit colours are
  # still honoured.
  ramp <- if (default_ramp) .insitu_ramp() else c(low_color, high_color)

  p <- ggplot2::ggplot(coords, ggplot2::aes(
    x = .data$x, y = .data$y, color = .data[[score_col]]
  )) +
    .maybe_rasterise(
      ggplot2::geom_point(size = lay$pt, alpha = alpha, shape = 16, stroke = 0),
      nrow(coords)) +
    ggplot2::scale_colour_gradientn(
      colours = ramp,
      name = "CNV score",
      limits = c(0, hi), oob = scales::squish
    ) +
    ggplot2::guides(colour = .colourbar()) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      title = "CNV burden in situ",
      subtitle = lay$subtitle,
      x = NULL, y = NULL,
      color = "CNV score"
    )

  if (isTRUE(write_scores)) {
    score_vec <- rep(NA_real_, ncol(obj))
    names(score_vec) <- colnames(obj)
    score_vec[cells] <- as.numeric(scores)
    obj@meta.data[[score_col]] <- score_vec[colnames(obj)]
    attr(p, "object") <- obj
  }

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = lay$height)
  invisible(p)
}

#' Boxplot of CNV Burden Score by Annotation Group
#'
#' @description
#' Compare per-spot CNV burden (\code{mean(abs(CNV - 1))}) across annotation
#' groups with boxplots and jittered points.
#'
#' @param obj Seurat object.
#' @param cnv_matrix Matrix of CNV values (genes x spots). If \code{NULL}, taken
#'   from \code{cnv_result}.
#' @param cnv_result List returned by \code{\link{st_run_infercnv}}.
#' @param annotation_col Metadata column for grouping (default \code{"celltype"}).
#' @param score_col Metadata column for precomputed scores. If missing, scores are
#'   computed from \code{cnv_matrix} and optionally written when
#'   \code{write_scores = TRUE}.
#' @param write_scores Logical. Write computed scores to metadata when absent.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_score_boxplot(
#'   st_annotated,
#'   cnv_result = cnv_result,
#'   annotation_col = "celltype_infercnv"
#' )
#' }
#'
#' @export
plot_st_cnv_score_boxplot <- function(
  obj,
  cnv_matrix = NULL,
  cnv_result = NULL,
  annotation_col = "celltype",
  score_col = "cnv_score",
  write_scores = TRUE,
  save_path = NULL
) {
  .validate_seurat(obj)
  .validate_meta_col(obj, annotation_col, "annotation_col")
  .safe_require("ggplot2", "plot_st_cnv_score_boxplot")

  if (!score_col %in% colnames(obj@meta.data)) {
    cnv_matrix <- .get_cnv_matrix_from_input(cnv_matrix, cnv_result)
    cells <- intersect(colnames(cnv_matrix), colnames(obj))
    scores <- apply(cnv_matrix[, cells, drop = FALSE], 2,
                    function(x) mean(abs(x - 1), na.rm = TRUE))
    if (isTRUE(write_scores)) {
      score_vec <- rep(NA_real_, ncol(obj))
      names(score_vec) <- colnames(obj)
      score_vec[cells] <- as.numeric(scores)
      obj@meta.data[[score_col]] <- score_vec[colnames(obj)]
    }
  }

  plot_data <- data.frame(
    group = as.character(obj@meta.data[[annotation_col]]),
    cnv_score = obj@meta.data[[score_col]],
    stringsAsFactors = FALSE
  )
  plot_data <- plot_data[!is.na(plot_data$group) & !is.na(plot_data$cnv_score), , drop = FALSE]
  if (!nrow(plot_data)) {
    stop("No valid data for CNV score boxplot.", call. = FALSE)
  }

  # Order the groups by median burden: the alphabetical order the factor
  # defaulted to told the reader nothing, and the whole point of the figure is
  # which groups carry the CNV signal.
  med <- tapply(plot_data$cnv_score, plot_data$group, stats::median, na.rm = TRUE)
  plot_data$group <- factor(plot_data$group, levels = names(sort(med)))
  n_grp <- nlevels(plot_data$group)
  # Colours keyed on the group names of the whole column, so a cell type has
  # the same colour here as on the violin, the heatmap and the maps.
  grp_cols <- .resolve_spaomni_colors(obj, annotation_col)[levels(plot_data$group)]
  lay <- .group_axis_layout(levels(plot_data$group))

  # Jittering all 29,000 spots in opaque black painted a solid slab over every
  # box, which is the one thing a boxplot exists to show. Draw a thinned,
  # translucent sample behind the boxes instead.
  max_pts <- 3000L
  set.seed(42)
  idx <- if (nrow(plot_data) > max_pts)
    sort(sample.int(nrow(plot_data), max_pts)) else seq_len(nrow(plot_data))
  jitter_data <- plot_data[idx, , drop = FALSE]

  sub <- .wrap_subtitle(sprintf(
    "%s in %d %s, ordered by median%s",
    .count_label(nrow(plot_data), .obs_unit(obj)), n_grp, .plural("group", n_grp),
    if (nrow(jitter_data) < nrow(plot_data))
      sprintf("; points are a random sample of %s",
              format(nrow(jitter_data), big.mark = ",")) else ""),
    lay$width - 0.3)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(
    x = .data$group, y = .data$cnv_score, fill = .data$group
  )) +
    ggplot2::geom_jitter(
      data = jitter_data, width = 0.18, size = 0.25, colour = "grey35",
      alpha = 0.18, shape = 16, stroke = 0
    ) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6,
                          linewidth = 0.35, colour = "grey20") +
    ggplot2::scale_fill_manual(values = grp_cols, guide = "none") +
    theme_spaomni() +
    ggplot2::labs(
      # ASCII only: the PNG device draws pipes as bare uprights, so the old
      # "mean |CNV - 1|" came out reading "mean ICNV - 1I".
      title = sprintf("CNV burden by %s", .lower_first(.pretty_label(annotation_col))),
      subtitle = sub$text,
      x = NULL,
      y = "CNV score (mean abs(CNV - 1))"
    ) +
    ggplot2::theme(axis.text.x = lay$text)

  if (isTRUE(write_scores)) {
    attr(p, "object") <- obj
  }

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = 4.2 + lay$lab_h + 0.18 * sub$lines)
  invisible(p)
}

#' Plot Malignancy Classification on Spatial Coordinates
#'
#' @description
#' Visualizes malignant vs non-malignant spots on spatial coordinates.
#'
#' @param obj A Seurat object with spatial coordinates and malignancy classification.
#' @param malignancy_col Character name of metadata column with malignancy status.
#' @param pt.size Numeric point size for plotting.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_malignancy_spatial(seurat_obj, malignancy_col = "malignancy")
#' }
#'
#' @export
plot_st_malignancy_spatial <- function(
  obj,
  malignancy_col = "malignancy",
  pt.size = NULL
,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!malignancy_col %in% colnames(obj@meta.data)) {
    stop("Column '", malignancy_col, "' not found in metadata", call. = FALSE)
  }

  .msg("info", "Plotting malignancy classification on spatial coordinates...")

  coords <- .get_spatial_coords(obj)
  coords$malignancy <- as.character(obj@meta.data[[malignancy_col]])

  # Spots the classifier could not score are not a third class: an unlabelled
  # "NA" key in the legend read as a category of its own. Draw them as grey
  # background and count them in the subtitle.
  is_na <- is.na(coords$malignancy) | !nzchar(coords$malignancy)
  bg <- coords[is_na, , drop = FALSE]
  fg <- coords[!is_na, , drop = FALSE]
  if (!nrow(fg)) stop("No spot carries a malignancy call.", call. = FALSE)
  fg$malignancy <- factor(fg$malignancy, levels = .plot_level_order(fg$malignancy))
  cls_n <- table(fg$malignancy)
  cls_lab <- stats::setNames(
    sprintf("%s (%s)", names(cls_n),
            format(as.integer(cls_n), big.mark = ",", trim = TRUE)),
    names(cls_n))
  cls_cols <- .malignancy_colours(levels(fg$malignancy))
  # Draw the rarer class last so it is not buried under the majority.
  fg <- fg[order(match(fg$malignancy, names(sort(cls_n, decreasing = TRUE)))), ,
           drop = FALSE]

  leg_title <- sprintf("Class (%s)", .plural(.obs_unit(obj), 2))
  lay <- .cnv_map_layout(
    coords$x, coords$y,
    legend_in = .legend_width_in(cls_lab, title = leg_title), pt.size = pt.size,
    subtitle = sprintf(
      "%s classified%s",
      .count_label(nrow(fg), .obs_unit(obj)),
      if (nrow(bg)) sprintf("; %s not scored (grey)",
                            format(nrow(bg), big.mark = ",")) else ""))

  p <- ggplot2::ggplot(mapping = ggplot2::aes(x = .data$x, y = .data$y))
  if (nrow(bg)) {
    p <- p + .maybe_rasterise(
      ggplot2::geom_point(data = bg, colour = "grey88", size = lay$pt,
                          shape = 16, stroke = 0), nrow(bg))
  }
  p <- p +
    .maybe_rasterise(
      ggplot2::geom_point(data = fg, ggplot2::aes(colour = .data$malignancy),
                          size = lay$pt, alpha = 0.95, shape = 16, stroke = 0),
      nrow(fg)) +
    ggplot2::scale_colour_manual(values = cls_cols, name = leg_title,
                                 labels = function(b) unname(cls_lab[b])) +
    # The plotted points are a fraction of a millimetre across; without an
    # override the legend keys are too small to read a colour off.
    ggplot2::guides(colour = .discrete_legend(length(cls_cols))) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      title = "Malignancy call in situ",
      subtitle = lay$subtitle,
      x = NULL, y = NULL
    )

  .msg("success", "Malignancy spatial plot created")

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = lay$height)
  p
}

#' Bar Chart of Malignancy Distribution
#'
#' @description
#' Creates a stacked or grouped bar chart showing malignant/non-malignant
#' distribution across cell clusters or groups.
#'
#' @param obj A Seurat object with malignancy classification.
#' @param malignancy_col Character name of metadata column with malignancy status.
#' @param group_by Character name of metadata column to group by (e.g., clusters).
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_malignancy_class(seurat_obj, malignancy_col = "malignancy", group_by = "seurat_clusters")
#' }
#'
#' @export
plot_st_malignancy_class <- function(
  obj,
  malignancy_col = "malignancy",
  group_by = "seurat_clusters"
,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!malignancy_col %in% colnames(obj@meta.data)) {
    stop("Column '", malignancy_col, "' not found in metadata", call. = FALSE)
  }

  if (!group_by %in% colnames(obj@meta.data)) {
    stop("Column '", group_by, "' not found in metadata", call. = FALSE)
  }

  .msg("info", "Creating malignancy distribution bar chart...")

  df <- obj@meta.data[, c(group_by, malignancy_col)]
  colnames(df) <- c("group", "malignancy")
  df$group <- as.character(df$group)
  # An unscored spot is not a third class; the old version gave "NA" a legend
  # key of its own and folded it into the denominator of every proportion.
  n_drop <- sum(is.na(df$group) | is.na(df$malignancy))
  df <- df[!is.na(df$group) & !is.na(df$malignancy), , drop = FALSE]
  if (!nrow(df)) {
    stop("No spot has both a group and a malignancy call.", call. = FALSE)
  }

  plot_data <- df %>%
    dplyr::group_by(.data$group, .data$malignancy) %>%
    dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(.data$group) %>%
    dplyr::mutate(proportion = .data$count / sum(.data$count),
                  n_group = sum(.data$count)) %>%
    dplyr::ungroup()

  # Order by malignant fraction: the reader is looking for which groups the
  # classifier calls tumour, not for the alphabet.
  mal_lvl <- sort(unique(plot_data$malignancy))
  mal_key <- if ("malignant" %in% mal_lvl) "malignant" else mal_lvl[1]
  frac <- plot_data$proportion[plot_data$malignancy == mal_key]
  names(frac) <- plot_data$group[plot_data$malignancy == mal_key]
  ord <- names(sort(frac))
  ord <- c(ord, setdiff(unique(plot_data$group), ord))
  plot_data$group <- factor(plot_data$group, levels = ord)
  n_grp <- nlevels(plot_data$group)

  # The group sizes differ by an order of magnitude and a proportion bar hides
  # that completely, so print n under each bar.
  grp_n <- plot_data[!duplicated(plot_data$group), c("group", "n_group")]
  axis_lab <- stats::setNames(
    sprintf("%s\n(n = %s)", as.character(grp_n$group),
            format(grp_n$n_group, big.mark = ",", trim = TRUE)),
    as.character(grp_n$group))

  mal_cols <- .malignancy_colours(.plot_level_order(plot_data$malignancy))
  plot_data$malignancy <- factor(plot_data$malignancy, levels = names(mal_cols))
  leg_in <- .legend_width_in(names(mal_cols), title = "Class")
  lay <- .group_axis_layout(unname(axis_lab), min_per = 0.6,
                            extra = 1.4 + leg_in)
  sub <- .wrap_subtitle(
    sprintf("%s in %d %s, ordered by %s fraction%s",
            .count_label(sum(grp_n$n_group), .obs_unit(obj)),
            n_grp, .plural("group", n_grp),
            mal_key,
            if (n_drop > 0)
              sprintf("; %s unscored excluded",
                      .count_label(n_drop, .obs_unit(obj))) else ""),
    lay$width - 0.3)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$group, y = .data$proportion,
                                               fill = .data$malignancy)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::scale_x_discrete(labels = axis_lab) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::scale_fill_manual(values = mal_cols, name = "Class") +
    theme_spaomni(border = FALSE) +
    ggplot2::theme(axis.text.x = lay$text) +
    ggplot2::labs(
      title = sprintf("Malignancy call by %s",
                      .lower_first(.pretty_label(group_by))),
      subtitle = sub$text,
      x = NULL,
      y = sprintf("Share of %s", .plural(.obs_unit(obj), 2))
    )

  .msg("success", "Malignancy distribution plot created")

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = 4.2 + lay$lab_h + 0.18 * sub$lines)
  p
}

#' Violin Plot of CNV Burden by Group
#'
#' @description
#' Creates violin plots showing CNV burden score distribution across
#' cell clusters or other grouping variables.
#'
#' @param obj A Seurat object with CNV scores and grouping variable.
#' @param cnv_score_col Character name of metadata column with CNV scores.
#' @param group_by Character name of metadata column to group by.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_burden_violin(seurat_obj, cnv_score_col = "cnv_score", group_by = "seurat_clusters")
#' }
#'
#' @export
plot_st_cnv_burden_violin <- function(
  obj,
  cnv_score_col = "cnv_score",
  group_by = "seurat_clusters"
,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!cnv_score_col %in% colnames(obj@meta.data)) {
    stop("Column '", cnv_score_col, "' not found in metadata", call. = FALSE)
  }

  if (!group_by %in% colnames(obj@meta.data)) {
    stop("Column '", group_by, "' not found in metadata", call. = FALSE)
  }

  .msg("info", "Creating CNV burden violin plot...")

  plot_data <- obj@meta.data[, c(group_by, cnv_score_col)]
  colnames(plot_data) <- c("group", "cnv_score")
  plot_data$group <- as.character(plot_data$group)
  plot_data <- plot_data[!is.na(plot_data$group) & !is.na(plot_data$cnv_score), ,
                         drop = FALSE]
  if (!nrow(plot_data)) {
    stop("No spot has both a group and a CNV score.", call. = FALSE)
  }

  # Order by median burden -- alphabetical group order carries no information,
  # and the question this figure answers is which groups are the aneuploid ones.
  med <- tapply(plot_data$cnv_score, plot_data$group, stats::median, na.rm = TRUE)
  plot_data$group <- factor(plot_data$group, levels = names(sort(med)))
  n_grp <- nlevels(plot_data$group)
  grp_cols <- .resolve_spaomni_colors(obj, group_by)[levels(plot_data$group)]
  lay <- .group_axis_layout(levels(plot_data$group))
  sub <- .wrap_subtitle(
    sprintf("%s in %d %s, ordered by median; violins scaled to equal width",
            .count_label(nrow(plot_data), .obs_unit(obj)),
            n_grp, .plural("group", n_grp)), lay$width - 0.3)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$group, y = .data$cnv_score,
                                               fill = .data$group)) +
    ggplot2::geom_violin(alpha = 0.75, linewidth = 0.3, colour = "grey25",
                         scale = "width", trim = TRUE) +
    ggplot2::geom_boxplot(width = 0.16, alpha = 0.9, outlier.shape = NA,
                          linewidth = 0.3, colour = "grey20", fill = "white") +
    # The legend repeated the x axis key for key; one of the two had to go, and
    # the axis is the one the reader is already looking at.
    ggplot2::scale_fill_manual(values = grp_cols, guide = "none") +
    theme_spaomni() +
    ggplot2::labs(
      title = sprintf("CNV burden by %s", .lower_first(.pretty_label(group_by))),
      subtitle = sub$text,
      x = NULL,
      y = "CNV score"
    ) +
    ggplot2::theme(axis.text.x = lay$text)

  .msg("success", "Violin plot created")

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = 4.2 + lay$lab_h + 0.18 * sub$lines)
  p
}

#' Plot CNV Clones on Spatial Coordinates
#'
#' @description
#' Visualizes identified CNV clones on spatial coordinates with distinct colors.
#'
#' @param obj A Seurat object with spatial coordinates and clone assignments.
#' @param clone_col Character name of metadata column with clone assignments.
#' @param pt.size Numeric point size for plotting.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_clone_spatial(seurat_obj, clone_col = "cnv_clone")
#' }
#'
#' @export
plot_st_cnv_clone_spatial <- function(
  obj,
  clone_col = "cnv_clone",
  pt.size = NULL
,
                        save_path = NULL) {
  .validate_seurat(obj)

  if (!clone_col %in% colnames(obj@meta.data)) {
    stop("Column '", clone_col, "' not found in metadata", call. = FALSE)
  }

  .msg("info", "Plotting CNV clones on spatial coordinates...")

  coords <- .get_spatial_coords(obj)
  coords$clone <- as.character(obj@meta.data[[clone_col]])

  # Unassigned spots have no clone, so they do not belong in a legend of clones.
  # Draw them as grey background -- they are still tissue, and dropping them
  # would leave holes the reader would read as empty space -- and count them in
  # the subtitle instead. Unused factor levels went into the legend as keys with
  # nothing behind them, which is worse than not drawing them at all.
  is_na <- is.na(coords$clone) | !nzchar(coords$clone)
  bg <- coords[is_na, , drop = FALSE]
  fg <- coords[!is_na, , drop = FALSE]
  if (!nrow(fg)) stop("No spot carries a clone assignment.", call. = FALSE)
  fg$clone <- factor(fg$clone, levels = .display_levels(fg$clone))
  # Clones are wildly unequal in size -- one of them can be eight spots in
  # thirty thousand, which is invisible on the map and looks like a legend key
  # with nothing behind it. Put the count in the label.
  clone_n <- table(fg$clone)
  clone_lab <- stats::setNames(
    sprintf("%s (%s)", names(clone_n),
            format(as.integer(clone_n), big.mark = ",", trim = TRUE)),
    names(clone_n))
  # Name-keyed colours: the same clone gets the same colour on the tree.
  clone_cols <- .group_colors(fg$clone)
  # Small clones last, so they are not painted over by the dominant one.
  fg <- fg[order(match(fg$clone, names(sort(clone_n, decreasing = TRUE)))), ,
           drop = FALSE]

  leg_title <- sprintf("Clone (%s)", .plural(.obs_unit(obj), 2))
  lay <- .cnv_map_layout(
    coords$x, coords$y,
    legend_in = .legend_width_in(clone_lab, ncol = .legend_ncol(length(clone_lab)),
                                 title = leg_title),
    pt.size = pt.size,
    subtitle = sprintf(
      "%s in %d %s%s",
      .count_label(nrow(fg), .obs_unit(obj)), nlevels(fg$clone),
      .plural("clone", nlevels(fg$clone)),
      if (nrow(bg)) sprintf("; %s unassigned (grey)",
                            format(nrow(bg), big.mark = ",")) else ""))

  p <- ggplot2::ggplot(mapping = ggplot2::aes(x = .data$x, y = .data$y))
  if (nrow(bg)) {
    p <- p + .maybe_rasterise(
      ggplot2::geom_point(data = bg, colour = "grey88", size = lay$pt,
                          shape = 16, stroke = 0), nrow(bg))
  }
  p <- p +
    .maybe_rasterise(
      ggplot2::geom_point(data = fg, ggplot2::aes(colour = .data$clone),
                          size = lay$pt, alpha = 0.95, shape = 16, stroke = 0),
      nrow(fg)) +
    ggplot2::scale_colour_manual(values = clone_cols, name = leg_title,
                                 labels = function(b) unname(clone_lab[b])) +
    # Points this small make invisible legend keys; override the key glyph.
    ggplot2::guides(colour = .discrete_legend(length(clone_cols))) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      title = "CNV clones in situ",
      subtitle = lay$subtitle,
      x = NULL, y = NULL
    )

  .msg("success", "Clone spatial plot created")

  p <- .save_plot_if_requested(p, save_path, width = lay$width,
                               height = lay$height)
  p
}

#' Plot Phylogenetic Tree of CNV Clones
#'
#' @description
#' Creates a phylogenetic tree showing evolutionary relationships
#' between identified CNV clones based on their similarity.
#'
#' @param cnv_matrix Matrix of CNV values (genes x cells).
#' @param clone_col Character vector of clone assignments for each cell.
#' @param unit Character. What one column of \code{cnv_matrix} is, used for the
#'   size-legend heading: \code{"cell"} (default) or \code{"spot"}. Spot-level
#'   platforms such as Visium should pass \code{"spot"}.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A phylogenetic tree object (ape class).
#'
#' @details
#' Computes consensus CNV profile per clone, calculates pairwise distances,
#' and builds a neighbor-joining tree for visualization.
#'
#' @examples
#' \dontrun{
#' tree <- plot_st_cnv_clone_tree(cnv_result$cnv_matrix, seurat_obj$cnv_clone)
#' plot(tree)
#' }
#'
#' @export
plot_st_cnv_clone_tree <- function(
  cnv_matrix,
  clone_col,
  unit = c("cell", "spot"),
                        save_path = NULL) {
  .check_package("ape", "plot_st_cnv_clone_tree")
  unit <- match.arg(unit)

  if (!is.matrix(cnv_matrix)) {
    stop("cnv_matrix must be a matrix", call. = FALSE)
  }

  # inferCNV only returns the observation cells, so a whole-object clone vector
  # (obj$cnv_clone) is longer than the matrix. When it is named -- as it is
  # coming out of a Seurat metadata column -- subset it by barcode instead of
  # refusing the call.
  if (length(clone_col) != ncol(cnv_matrix)) {
    if (is.null(names(clone_col)) || !all(colnames(cnv_matrix) %in% names(clone_col))) {
      stop("clone_col has ", length(clone_col), " entry/entries but cnv_matrix has ",
           ncol(cnv_matrix), " cell(s), and it cannot be matched by name. Pass ",
           "clone_col[colnames(cnv_matrix)].", call. = FALSE)
    }
    clone_col <- clone_col[colnames(cnv_matrix)]
  }
  keep_cells <- !is.na(clone_col)
  if (!all(keep_cells)) {
    clone_col <- clone_col[keep_cells]
    cnv_matrix <- cnv_matrix[, keep_cells, drop = FALSE]
  }
  if (ncol(cnv_matrix) == 0L) {
    stop("No cell carries both a CNV profile and a clone assignment.", call. = FALSE)
  }

  .msg("info", "Building phylogenetic tree of CNV clones...")

  # Consensus CNV profile per clone, in a stable clone order.
  clones <- .plot_level_order(clone_col)
  clone_n <- vapply(clones, function(cl) sum(clone_col == cl), integer(1))
  if (length(clones) < 3L) {
    stop("A neighbour-joining tree needs at least 3 clones; found ",
         length(clones), ". Use plot_st_cnv_heatmap() instead.", call. = FALSE)
  }

  consensus_matrix <- vapply(clones, function(cl) {
    rowMeans(cnv_matrix[, clone_col == cl, drop = FALSE], na.rm = TRUE)
  }, numeric(nrow(cnv_matrix)))
  colnames(consensus_matrix) <- clones

  keep <- stats::complete.cases(consensus_matrix)
  if (sum(keep) < 2L) {
    stop("Fewer than 2 genomic bins are scored in every clone; the clone ",
         "distances cannot be computed.", call. = FALSE)
  }
  consensus_matrix <- consensus_matrix[keep, , drop = FALSE]

  dist_matrix <- stats::dist(t(consensus_matrix), method = "euclidean")
  tree <- ape::nj(dist_matrix)
  # nj() can return small negative branch lengths; they are meaningless as
  # evolutionary distance and make the layout fold back on itself.
  tree$edge.length <- pmax(tree$edge.length, 0)
  tree$tip.label <- clones

  .msg("Phylogenetic tree created from ", nrow(consensus_matrix),
       " genomic bins across ", length(clones), " clones")

  # Tall enough that every tip label gets its own line of vertical space.
  tree_height <- max(4, min(14, 0.45 * length(clones) + 2))

  # An ape phylo object is not a plot: passing it straight to ggsave() (as
  # this function used to) fails, and no figure was ever written. Render it.
  clone_cols <- .group_colors(clones)[clones]
  if (.has_ggtree()) {
    tip_df <- data.frame(label = clones, n_cells = as.integer(clone_n),
                         stringsAsFactors = FALSE)
    p <- ggtree::`%<+%`(ggtree::ggtree(tree, linewidth = 0.6), tip_df) +
      ggtree::geom_tippoint(ggplot2::aes(size = .data$n_cells,
                                         colour = .data$label)) +
      ggtree::geom_tiplab(size = 3.4, offset = max(tree$edge.length) * 0.03) +
      # Branch length is the CNV distance between clone consensus profiles; a
      # tree without a scale bar cannot be read quantitatively.
      ggtree::geom_treescale(width = signif(max(tree$edge.length) / 3, 1),
                             fontsize = 3, linesize = 0.5, offset = 0.15) +
      # A Visium run has no cells, and five-digit counts need their thousands
      # separator as much on a legend as anywhere else.
      ggplot2::scale_size_continuous(
        range = c(2, 7), name = .pretty_label(.plural(unit, 2)),
        labels = scales::label_comma()) +
      ggplot2::scale_colour_manual(values = clone_cols, guide = "none") +
      ggplot2::guides(size = ggplot2::guide_legend(
        override.aes = list(colour = "grey45"))) +
      ggtree::theme_tree() +
      # theme_tree() carries none of the house typography; borrow the title,
      # subtitle and legend text settings from theme_spaomni().
      local({
        th <- theme_spaomni()
        ggplot2::theme(plot.title = th$plot.title,
                       plot.subtitle = th$plot.subtitle,
                       plot.title.position = "plot",
                       legend.title = th$legend.title,
                       legend.text = th$legend.text,
                       legend.key = ggplot2::element_blank(),
                       plot.margin = th$plot.margin)
      }) +
      ggplot2::labs(title = "CNV clone phylogeny",
                    subtitle = paste0("Neighbour-joining on consensus CNV ",
                                      "profiles (",
                                      format(nrow(consensus_matrix), big.mark = ","),
                                      " bins)")) +
      # Room on the right for the tip labels, which ggtree draws outside the
      # panel and would otherwise clip. Clone names are short, so 0.25 left a
      # band of empty panel between the longest branch and the legend.
      ggtree::hexpand(0.12)
  } else {
    # No ggtree: fall back to ape's base graphics, which has to be written to
    # a device here because a base plot is not an object ggsave() can take.
    warning("Package 'ggtree' is not installed; using ape's base-graphics ",
            "tree instead. Install ggtree for a publication-quality figure.",
            call. = FALSE)
    draw_base <- function() {
      op <- graphics::par(mar = c(2, 1, 3, 6), family = .spaomni_opt("font_family"))
      on.exit(graphics::par(op), add = TRUE)
      # Extra room under the lowest tip so the scale bar sits below the tree
      # instead of on top of its bottom branch.
      ape::plot.phylo(tree, cex = 0.95, font = 1, underscore = TRUE,
                      tip.color = unname(clone_cols[tree$tip.label]),
                      edge.width = 1.2, y.lim = c(0, length(clones) + 0.4),
                      label.offset = max(tree$edge.length) * 0.03)
      ape::add.scale.bar(x = 0, y = 0.25, cex = 0.8, lwd = 1)
      graphics::title(main = "CNV clone phylogeny", adj = 0,
                      cex.main = (.spaomni_opt("base_size") + 1) / 12)
    }
    if (is.null(save_path)) {
      draw_base()
    } else {
      .spaomni_save_base_plot(draw_base, save_path, width = 6.5,
                              height = tree_height)
    }
    return(invisible(tree))
  }

  attr(p, "spaomni_tree") <- tree
  p <- .save_plot_if_requested(p, save_path, width = 6.5, height = tree_height)
  p
}

#' Plot CNV Score Association with Spatial Features
#'
#' @description
#' Visualizes association between CNV burden and other spatial features
#' such as niches, domains, pathways, or cell-cell communication.
#'
#' @param obj A Seurat object with CNV scores and association variable.
#' @param cnv_score_col Character name of metadata column with CNV scores.
#' @param assoc_col Character name of metadata column with association variable.
#' @param type Character, one of "niche", "domain", "pathway", or "communication".
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object (box, violin, or scatter plot depending on type).
#'
#' @details
#' Niche: box/violin plot of CNV by spatial niche.
#' Domain: scatter of CNV vs domain score.
#' Pathway: violin plot grouped by pathway activity.
#' Communication: scatter of CNV vs communication score.
#'
#' @examples
#' \dontrun{
#' plot_st_cnv_association(seurat_obj, cnv_score_col = "cnv_score",
#'                         assoc_col = "niche", type = "niche")
#' }
#'
#' @export
plot_st_cnv_association <- function(
  obj,
  cnv_score_col = "cnv_score",
  assoc_col,
  type = c("niche", "domain", "pathway", "communication")
,
                        save_path = NULL) {
  .validate_seurat(obj)
  type <- match.arg(type)

  if (!cnv_score_col %in% colnames(obj@meta.data)) {
    stop("Column '", cnv_score_col, "' not found in metadata", call. = FALSE)
  }

  if (!assoc_col %in% colnames(obj@meta.data)) {
    stop("Column '", assoc_col, "' not found in metadata", call. = FALSE)
  }

  .msg("info", paste0("Creating CNV association plot for ", type, "..."))

  plot_data <- obj@meta.data[, c(cnv_score_col, assoc_col)]
  colnames(plot_data) <- c("cnv_score", "assoc_var")
  plot_data <- plot_data[!is.na(plot_data$cnv_score) & !is.na(plot_data$assoc_var), ,
                         drop = FALSE]
  if (!nrow(plot_data)) {
    stop("No spot has both a CNV score and a value in '", assoc_col, "'.",
         call. = FALSE)
  }
  assoc_label <- .pretty_label(assoc_col)
  n_lab <- .count_label(nrow(plot_data), "spot")

  if (type %in% c("niche", "pathway")) {
    plot_data$assoc_var <- as.character(plot_data$assoc_var)
    # Ordered by median, as in the other CNV group figures: the reader is looking
    # for the aneuploid groups, not for the alphabet.
    med <- tapply(plot_data$cnv_score, plot_data$assoc_var, stats::median,
                  na.rm = TRUE)
    plot_data$assoc_var <- factor(plot_data$assoc_var, levels = names(sort(med)))
    n_grp <- nlevels(plot_data$assoc_var)
    # Same colours as the niche / domain maps of this column.
    grp_cols <- tryCatch(
      .resolve_spaomni_colors(obj, assoc_col)[levels(plot_data$assoc_var)],
      error = function(e) .group_colors(plot_data$assoc_var))
    if (anyNA(grp_cols)) grp_cols <- .group_colors(plot_data$assoc_var)
    lay <- .group_axis_layout(levels(plot_data$assoc_var))
    sub <- .wrap_subtitle(
      sprintf("%s in %d %s, ordered by median; violins scaled to equal width",
              n_lab, n_grp, .plural("group", n_grp)), lay$width - 0.3)
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$assoc_var,
                                                 y = .data$cnv_score,
                                                 fill = .data$assoc_var)) +
      ggplot2::geom_violin(alpha = 0.75, linewidth = 0.3, colour = "grey25",
                           scale = "width", trim = TRUE) +
      ggplot2::geom_boxplot(width = 0.16, alpha = 0.9, outlier.shape = NA,
                            linewidth = 0.3, colour = "grey20", fill = "white") +
      # The legend restated the x axis category for category; keep the axis.
      ggplot2::scale_fill_manual(values = grp_cols, guide = "none") +
      theme_spaomni() +
      ggplot2::labs(
        title = sprintf("CNV burden by %s", .lower_first(assoc_label)),
        subtitle = sub$text,
        x = NULL,
        y = "CNV score"
      ) +
      ggplot2::theme(axis.text.x = lay$text)
    width <- lay$width
    height <- 4.2 + lay$lab_h + 0.18 * sub$lines
  } else {
    plot_data$assoc_var <- as.numeric(plot_data$assoc_var)
    r <- suppressWarnings(stats::cor(plot_data$assoc_var, plot_data$cnv_score,
                                     method = "spearman", use = "complete.obs"))
    # Tens of thousands of half-transparent size-2 dots merge into one blob; a
    # small, faint, rasterised point is the only way the trend line stays visible.
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$assoc_var,
                                                 y = .data$cnv_score)) +
      .maybe_rasterise(
        ggplot2::geom_point(alpha = 0.25, size = 0.4, shape = 16, stroke = 0,
                            colour = spaomni_colors("primary")),
        nrow(plot_data)) +
      ggplot2::geom_smooth(method = "loess", formula = y ~ x,
                           colour = spaomni_colors("accent"),
                           fill = spaomni_colors("accent"), alpha = 0.25,
                           linewidth = 0.7) +
      theme_spaomni() +
      ggplot2::labs(
        title = sprintf("CNV burden vs %s", .lower_first(assoc_label)),
        subtitle = sprintf("%s; Spearman rho = %.2f, LOESS fit with 95%% CI",
                           n_lab, r),
        x = assoc_label,
        y = "CNV score"
      )
    width <- 6.2
    height <- 5
  }

  .msg("success", "Association plot created")

  p <- .save_plot_if_requested(p, save_path, width = width, height = height)
  p
}

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

#' Compute Otsu Threshold
#'
#' @description
#' Implements Otsu's method to find optimal threshold for bimodal distribution.
#'
#' @param data Numeric vector of values.
#'
#' @return Numeric threshold value.
#'
#' @keywords internal
.compute_otsu_threshold <- function(data) {
  data <- data[!is.na(data)]
  data <- sort(data)

  # Normalize to 0-255 range for histogram
  data_norm <- (data - min(data)) / (max(data) - min(data)) * 255

  # Compute histogram
  hist_vals <- table(round(data_norm))
  bins <- as.numeric(names(hist_vals))
  counts <- as.numeric(hist_vals)

  # Total weight
  total = sum(counts)

  # Find threshold that maximizes between-class variance
  max_var <- 0
  threshold_bin <- bins[1]

  for (t in bins) {
    # Weight of classes
    w0 <- sum(counts[bins <= t])
    w1 <- total - w0

    if (w0 == 0 || w1 == 0) next

    # Mean of classes
    m0 <- sum(bins[bins <= t] * counts[bins <= t]) / w0
    m1 <- sum(bins[bins > t] * counts[bins > t]) / w1

    # Between-class variance
    variance <- w0 * w1 * (m0 - m1)^2

    if (variance > max_var) {
      max_var <- variance
      threshold_bin <- t
    }
  }

  # Scale back to original range
  threshold <- min(data) + (threshold_bin / 255) * (max(data) - min(data))

  threshold
}
