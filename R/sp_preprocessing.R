#' Spatial Proteomics Preprocessing Module for SpaOmni
#'
#' @description
#' This module provides functions for preprocessing spatial proteomics data,
#' including data loading, protein expression matrices, cell coordinates,
#' marker panels, and segmentation data. Supports CSV, TSV, and Seurat RDS
#' input formats. Compatible with Akoya, CODEX, IMC, MIBI and Protein assays:
#' all functions are assay-adaptive (\code{assay = NULL} uses
#' \code{Seurat::DefaultAssay(obj)}). Separate from ST preprocessing workflows.
#'
#' @name sp_preprocessing
#' @keywords internal
NULL

# ============================================================================
# DATA INPUT
# ============================================================================

#' Load Spatial Proteomics Data
#'
#' @description
#' Unified data loading function for spatial proteomics data. Supports CSV,
#' TSV, and Seurat RDS input formats. Returns a Seurat object with the
#' requested \code{assay} and spatial coordinates stored in metadata as
#' \code{x} / \code{y}.
#'
#' When loading a Seurat RDS saved with an older Seurat / SeuratObject, the
#' loader detects outdated FOV image slots and runs
#' \code{Seurat::UpdateSeuratObject()} (or drops invalid images if metadata
#' already has \code{x}/\code{y}) so downstream subsetting such as
#' \code{sp_filter()} works on both old and new RDS files.
#'
#' All cell-level inputs (protein matrix, coordinates, metadata, segmentation)
#' are aligned strictly by cell ID, never by row position.
#'
#' @param file Character. Path to the input file. Required unless
#'   \code{protein_matrix} and \code{coords} are provided directly.
#' @param format Character. Input format: "auto", "csv", "tsv" or "seurat".
#' @param coords Character or data.frame. Path to a CSV/TSV file with spatial
#'   coordinates, or a data.frame. Coordinate columns follow the convention
#'   \code{x = imagecol/col/x}, \code{y = imagerow/row/y}. Required for
#'   CSV/TSV/matrix inputs; optional for RDS (overrides embedded coords).
#' @param protein_matrix Matrix or data.frame. Optional pre-loaded protein
#'   expression matrix (cells as rows, proteins as columns). If provided,
#'   \code{file} is ignored.
#' @param panel_info Data frame. Optional panel information (protein metadata).
#'   Stored in \code{obj@misc$panel_info}.
#' @param segmentation Data frame. Optional cell segmentation data (row names
#'   must be cell IDs). Aligned into metadata by cell ID.
#' @param meta Data frame. Optional additional cell metadata (row names must be
#'   cell IDs).
#' @param assay Character. Name of the assay to create. Default: "Protein".
#'   Use e.g. "Akoya", "CODEX", "IMC" or "MIBI" for those platforms.
#' @param cell_id_col Character or NULL. Name of the column in \code{coords}
#'   (or \code{meta}) holding cell IDs. If NULL, row names are used.
#' @param x_col,y_col Character or NULL. Explicit coordinate column names in
#'   \code{coords}. When NULL they are auto-detected (imagecol/col/x and
#'   imagerow/row/y respectively).
#' @param strict Logical. If TRUE (default), every cell must be present across
#'   all cell-level inputs; mismatches raise an error. If FALSE, inputs are
#'   aligned on the shared cell IDs with a warning.
#'
#' @return Seurat object with protein expression in \code{assay}, spatial
#'   coordinates (x, y) in metadata, optional panel info in
#'   \code{obj@misc$panel_info} and segmentation columns in metadata.
#'
#' @examples
#' \dontrun{
#' sp_obj <- load_sp_data("protein_expression.csv", coords = "coordinates.csv")
#' sp_obj <- load_sp_data(protein_matrix = prot_mat, coords = coord_df,
#'                        assay = "Akoya", panel_info = panel_df)
#' }
#'
#' @export
load_sp_data <- function(file = NULL,
                         format = "auto",
                         coords = NULL,
                         protein_matrix = NULL,
                         panel_info = NULL,
                         segmentation = NULL,
                         meta = NULL,
                         assay = "Protein",
                         cell_id_col = NULL,
                         x_col = NULL,
                         y_col = NULL,
                         strict = TRUE) {
  .safe_require("Seurat", "load_sp_data")

  # -------------------------------------------------------------------
  # Case 1: protein_matrix + coords provided directly
  # -------------------------------------------------------------------
  if (!is.null(protein_matrix)) {
    obj <- .load_sp_from_matrix(
      protein_matrix = protein_matrix,
      coords = coords,
      panel_info = panel_info,
      segmentation = segmentation,
      meta = meta,
      assay = assay,
      cell_id_col = cell_id_col,
      x_col = x_col,
      y_col = y_col,
      strict = strict
    )
    return(obj)
  }

  if (is.null(file)) {
    stop("Either 'file' or 'protein_matrix' must be provided.", call. = FALSE)
  }
  if (!file.exists(file)) {
    stop("File not found: ", file, call. = FALSE)
  }

  if (format == "auto") {
    format <- .detect_sp_format(file)
    .msg("Auto-detected format: ", format)
  }
  format <- match.arg(format, choices = c("csv", "tsv", "seurat"))

  obj <- switch(format,
    "csv"    = .load_sp_delim(file, coords = coords, sep = ",", assay = assay,
                              cell_id_col = cell_id_col, x_col = x_col,
                              y_col = y_col, strict = strict),
    "tsv"    = .load_sp_delim(file, coords = coords, sep = "\t", assay = assay,
                              cell_id_col = cell_id_col, x_col = x_col,
                              y_col = y_col, strict = strict),
    "seurat" = .load_sp_seurat(file, assay = assay, x_col = x_col, y_col = y_col),
    stop("Unsupported format: ", format, call. = FALSE)
  )

  # Override / merge coordinates if supplied (for seurat format)
  if (!is.null(coords) && format == "seurat") {
    coords_df <- .parse_sp_coords(coords, cell_id_col = cell_id_col,
                                  x_col = x_col, y_col = y_col)
    coords_al <- .assert_cell_alignment(colnames(obj), coords_df,
                                        what = "coordinates", strict = strict)
    obj@meta.data[rownames(coords_al), "x"] <- coords_al$x
    obj@meta.data[rownames(coords_al), "y"] <- coords_al$y
    .msg("Overrode coordinates for ", nrow(coords_al), " cells")
  }

  # Store panel_info, segmentation, and extra metadata (aligned by cell ID)
  if (!is.null(panel_info)) {
    if (!is.data.frame(panel_info)) {
      stop("'panel_info' must be a data frame.", call. = FALSE)
    }
    obj@misc$panel_info <- panel_info
  }
  if (!is.null(segmentation)) {
    obj <- .merge_cell_meta(obj, segmentation, what = "segmentation",
                            strict = strict)
  }
  if (!is.null(meta)) {
    obj <- .merge_cell_meta(obj, meta, what = "meta", strict = strict)
  }

  .msg("Loaded SP data: ", nrow(obj), " proteins, ", ncol(obj), " cells")
  obj
}


# ---------------------------------------------------------------------------
# Internal: SP format auto-detection
# ---------------------------------------------------------------------------

#' @keywords internal
.detect_sp_format <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "gz") {
    ext <- tolower(tools::file_ext(sub("\\.gz$", "", path)))
  }
  switch(ext,
    "csv" = "csv",
    "tsv" = "tsv",
    "rds" = "seurat",
    stop("Cannot auto-detect SP format from extension '.", ext,
         "'. Please specify 'format' explicitly.", call. = FALSE)
  )
}


# ---------------------------------------------------------------------------
# Internal: parse SP coordinates (cell-id aware, direction-correct)
# ---------------------------------------------------------------------------

#' @keywords internal
.parse_sp_coords <- function(coords, cell_id_col = NULL, x_col = NULL,
                             y_col = NULL) {
  if (is.character(coords) && length(coords) == 1) {
    if (!file.exists(coords)) {
      stop("Coordinates file not found: ", coords, call. = FALSE)
    }
    ext <- tolower(tools::file_ext(coords))
    if (ext == "gz") ext <- tolower(tools::file_ext(sub("\\.gz$", "", coords)))
    sep <- if (ext == "tsv") "\t" else ","
    coords <- utils::read.csv(coords, sep = sep, check.names = FALSE,
                              stringsAsFactors = FALSE)
  }

  if (is.matrix(coords)) coords <- as.data.frame(coords)
  if (!is.data.frame(coords)) {
    stop("'coords' must be a data.frame, matrix, or file path.", call. = FALSE)
  }

  # Determine cell IDs: an explicit column, existing row names, else error if
  # neither x/y detection nor IDs are possible.
  if (!is.null(cell_id_col)) {
    if (!cell_id_col %in% colnames(coords)) {
      stop("cell_id_col '", cell_id_col, "' not found in coordinates.",
           call. = FALSE)
    }
    rownames(coords) <- as.character(coords[[cell_id_col]])
  } else if (is.null(rownames(coords)) ||
             identical(rownames(coords), as.character(seq_len(nrow(coords))))) {
    # First column may be an unnamed cell-ID column (common in CSV exports).
    first <- coords[[1]]
    if (is.character(first) || is.factor(first)) {
      rownames(coords) <- as.character(first)
      coords <- coords[, -1, drop = FALSE]
    }
  }

  xy <- .resolve_xy_cols(coords, x_col = x_col, y_col = y_col)
  xy
}


# ---------------------------------------------------------------------------
# Internal: merge a per-cell metadata table by cell ID
# ---------------------------------------------------------------------------

#' @keywords internal
.merge_cell_meta <- function(obj, tab, what = "metadata", strict = TRUE) {
  if (!is.data.frame(tab)) {
    stop("'", what, "' must be a data frame.", call. = FALSE)
  }
  tab_al <- .assert_cell_alignment(colnames(obj), tab, what = what,
                                   strict = strict)
  new_cols <- setdiff(colnames(tab_al), colnames(obj@meta.data))
  if (length(new_cols) > 0) {
    obj@meta.data[rownames(tab_al), new_cols] <- tab_al[, new_cols, drop = FALSE]
  }
  obj
}


# ---------------------------------------------------------------------------
# Internal: load from pre-loaded protein matrix
# ---------------------------------------------------------------------------

#' @keywords internal
.load_sp_from_matrix <- function(protein_matrix, coords, panel_info = NULL,
                                 segmentation = NULL, meta = NULL,
                                 assay = "Protein", cell_id_col = NULL,
                                 x_col = NULL, y_col = NULL, strict = TRUE) {
  if (!is.matrix(protein_matrix) && !is.data.frame(protein_matrix)) {
    stop("'protein_matrix' must be a matrix or data.frame.", call. = FALSE)
  }
  protein_matrix <- as.matrix(protein_matrix)

  if (is.null(coords)) {
    stop("'coords' is required when loading from a protein matrix.",
         call. = FALSE)
  }
  coords_df <- .parse_sp_coords(coords, cell_id_col = cell_id_col,
                                x_col = x_col, y_col = y_col)

  # Establish cell IDs on the protein matrix (rows = cells).
  if (is.null(rownames(protein_matrix))) {
    if (nrow(protein_matrix) == nrow(coords_df) &&
        !is.null(rownames(coords_df))) {
      warning("protein_matrix has no row names; assigning cell IDs from ",
              "coordinates by position (last-resort alignment).", call. = FALSE)
      rownames(protein_matrix) <- rownames(coords_df)
    } else {
      stop("protein_matrix has no row names (cell IDs) and cannot be aligned ",
           "to coordinates by cell ID.", call. = FALSE)
    }
  }

  # Align coordinates to the matrix cells strictly by ID.
  coords_al <- .assert_cell_alignment(rownames(protein_matrix), coords_df,
                                      what = "coordinates", strict = strict)
  cells <- rownames(coords_al)
  protein_matrix <- protein_matrix[cells, , drop = FALSE]

  if (is.null(colnames(protein_matrix))) {
    colnames(protein_matrix) <- paste0("Protein_", seq_len(ncol(protein_matrix)))
  }

  # Transpose to features x cells for Seurat.
  counts_t <- Matrix::Matrix(t(protein_matrix), sparse = TRUE)

  obj <- Seurat::CreateSeuratObject(counts = counts_t, assay = assay)

  obj@meta.data$x <- coords_al[colnames(obj), "x"]
  obj@meta.data$y <- coords_al[colnames(obj), "y"]

  if (!is.null(panel_info)) {
    if (!is.data.frame(panel_info)) {
      stop("'panel_info' must be a data frame.", call. = FALSE)
    }
    obj@misc$panel_info <- panel_info
  }
  if (!is.null(meta)) {
    obj <- .merge_cell_meta(obj, meta, what = "meta", strict = strict)
  }
  if (!is.null(segmentation)) {
    obj <- .merge_cell_meta(obj, segmentation, what = "segmentation",
                            strict = strict)
  }

  .msg("Created SP Seurat object (", assay, ") with ", nrow(obj),
       " proteins and ", ncol(obj), " cells")
  obj
}


# ---------------------------------------------------------------------------
# Internal: SP CSV / TSV loader
# ---------------------------------------------------------------------------

#' @keywords internal
.load_sp_delim <- function(file, coords, sep = ",", assay = "Protein",
                           cell_id_col = NULL, x_col = NULL, y_col = NULL,
                           strict = TRUE) {
  prot_df <- utils::read.csv(file, sep = sep, row.names = 1,
                             check.names = FALSE, stringsAsFactors = FALSE)

  if (is.null(coords)) {
    stop("'coords' is required when loading from CSV/TSV files.", call. = FALSE)
  }

  obj <- .load_sp_from_matrix(
    protein_matrix = as.matrix(prot_df),
    coords = coords,
    assay = assay,
    cell_id_col = cell_id_col,
    x_col = x_col,
    y_col = y_col,
    strict = strict
  )

  .msg("Loaded SP delimited data from: ", file)
  obj
}


# ---------------------------------------------------------------------------
# Internal: SP Seurat RDS loader
# ---------------------------------------------------------------------------

#' @keywords internal
.load_sp_seurat <- function(file, assay = "Protein", x_col = NULL, y_col = NULL) {
  obj <- readRDS(file)

  if (!methods::is(obj, "Seurat")) {
    stop("RDS file does not contain a Seurat object.", call. = FALSE)
  }

  # Old RDS + newer SeuratObject: FOV may lack required slots; upgrade (or
  # strip images) before any subsetting / GetTissueCoordinates.
  obj <- .upgrade_seurat_object(obj, context = "load_sp_data")

  # Resolve the assay explicitly: use it if present, otherwise fall back to the
  # object's default assay with an informative message (never silently skip).
  if (assay %in% names(obj@assays)) {
    Seurat::DefaultAssay(obj) <- assay
  } else {
    def <- Seurat::DefaultAssay(obj)
    .msg("Assay '", assay, "' not found in RDS; using default assay '", def,
         "'. Available: ", paste(names(obj@assays), collapse = ", "))
  }

  # Try to extract coordinates from images if x/y are absent.
  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    img_names <- Seurat::Images(obj)
    if (length(img_names) > 0) {
      tryCatch({
        tc <- Seurat::GetTissueCoordinates(obj, image = img_names[1])
        if (!is.null(tc) && nrow(tc) > 0) {
          xy <- .resolve_xy_cols(as.data.frame(tc), x_col = x_col, y_col = y_col)
          common <- intersect(colnames(obj), rownames(xy))
          if (length(common) > 0) {
            obj@meta.data[common, "x"] <- xy[common, "x"]
            obj@meta.data[common, "y"] <- xy[common, "y"]
          }
        }
      }, error = function(e) {
        .msg("Note: could not extract spatial coordinates from RDS images: ",
             conditionMessage(e))
      })
    }
  }

  obj <- .ensure_spatial_xy(obj)

  .msg("Loaded SP Seurat RDS from: ", file)
  obj
}


# ============================================================================
# LEGACY COMPATIBILITY
# ============================================================================

#' Read Spatial Proteomics Data (Legacy)
#'
#' @description
#' Legacy wrapper around \code{\link{load_sp_data}} for backward compatibility.
#' New code should use \code{load_sp_data()} instead.
#'
#' @param protein_matrix Numeric matrix with cells as rows and proteins as columns.
#' @param coords Data frame with spatial coordinates (see \code{load_sp_data}).
#' @param panel_info Optional panel data frame.
#' @param segmentation Optional segmentation data frame (row names = cell IDs).
#' @param meta Optional cell metadata (row names = cell IDs).
#' @param assay Character. Assay name. Default: "Protein".
#'
#' @return Seurat object with the requested assay and spatial metadata.
#'
#' @examples
#' \dontrun{
#' obj <- sp_read_data(prot_mat, coord_df)
#' }
#'
#' @export
sp_read_data <- function(protein_matrix, coords, panel_info = NULL,
                         segmentation = NULL, meta = NULL, assay = "Protein") {
  load_sp_data(
    protein_matrix = protein_matrix,
    coords = coords,
    panel_info = panel_info,
    segmentation = segmentation,
    meta = meta,
    assay = assay
  )
}


#' Quality Control for Spatial Proteomics
#'
#' @description
#' Calculate assay-adaptive QC metrics for protein expression data, including
#' total counts (\code{nCount_<assay>}), number of proteins detected
#' (\code{nFeature_<assay>}) and, when segmentation area is available, protein
#' counts per unit area.
#'
#' @param obj Seurat object with a spatial proteomics assay.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param min_counts Minimum protein count threshold (for reporting only).
#' @param max_counts Maximum protein count threshold (for reporting only).
#' @param min_proteins Minimum number of proteins detected (for reporting only).
#' @param max_proteins Maximum number of proteins detected (for reporting only).
#'
#' @return Seurat object with QC metrics added to metadata.
#'
#' @examples
#' \dontrun{
#' obj <- sp_qc(obj, assay = "Akoya", min_counts = 100, min_proteins = 5)
#' }
#'
#' @export
sp_qc <- function(obj, assay = NULL, min_counts = 100, max_counts = NULL,
                  min_proteins = 5, max_proteins = NULL) {
  .validate_seurat(obj)
  qc <- .sp_qc_cols(obj, assay)

  protein_data <- .get_sp_expression(obj, assay = qc$assay, layer = "counts")
  protein_counts <- Matrix::colSums(protein_data)
  proteins_detected <- Matrix::colSums(protein_data > 0)

  obj@meta.data[[qc$count]]   <- protein_counts[colnames(obj)]
  obj@meta.data[[qc$feature]] <- proteins_detected[colnames(obj)]

  if ("area" %in% colnames(obj@meta.data)) {
    obj@meta.data$protein_per_area <-
      obj@meta.data[[qc$count]] / obj@meta.data$area
  }

  .msg("QC metrics calculated for assay '", qc$assay, "':")
  .msg("  ", qc$count, ": range ", round(min(protein_counts)), " - ",
       round(max(protein_counts)))
  .msg("  ", qc$feature, ": range ", round(min(proteins_detected)), " - ",
       round(max(proteins_detected)))

  if (!is.null(min_counts)) {
    n_below <- sum(protein_counts < min_counts)
    if (n_below > 0) .msg("  Cells below min_counts threshold: ", n_below)
  }
  if (!is.null(min_proteins)) {
    n_below <- sum(proteins_detected < min_proteins)
    if (n_below > 0) .msg("  Cells below min_proteins threshold: ", n_below)
  }

  obj <- .record_sp_step(obj, "sp_qc", list(
    assay = qc$assay, min_counts = min_counts, max_counts = max_counts,
    min_proteins = min_proteins, max_proteins = max_proteins
  ))
  obj
}


#' Filter Spatial Proteomics Data
#'
#' @description
#' Filter cells using assay-specific QC metrics
#' (\code{nCount_<assay>} / \code{nFeature_<assay>}) and optional cell area.
#' Automatically upgrades outdated Seurat / FOV objects (same bridge as
#' \code{load_sp_data}) before subsetting, so RDS files from older Seurat
#' versions can be filtered without a manual \code{UpdateSeuratObject()} call.
#'
#' @param obj Seurat object with a spatial proteomics assay.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param min_counts Minimum protein count.
#' @param max_counts Maximum protein count.
#' @param min_proteins Minimum proteins detected.
#' @param max_proteins Maximum proteins detected.
#' @param min_area Minimum cell area.
#' @param max_area Maximum cell area.
#'
#' @return Filtered Seurat object.
#'
#' @examples
#' \dontrun{
#' obj <- sp_filter(obj, assay = "Akoya", min_counts = 100, min_proteins = 5)
#' }
#'
#' @export
sp_filter <- function(obj, assay = NULL, min_counts = 100, max_counts = NULL,
                      min_proteins = 5, max_proteins = NULL,
                      min_area = NULL, max_area = NULL) {
  .validate_seurat(obj)
  # Safety net for objects not loaded via load_sp_data (e.g. readRDS directly).
  obj <- .upgrade_seurat_object(obj, context = "sp_filter")
  qc <- .sp_qc_cols(obj, assay)

  if (!all(c(qc$count, qc$feature) %in% colnames(obj@meta.data))) {
    obj <- sp_qc(obj, assay = qc$assay)
  }

  n_before <- ncol(obj)
  keep <- rep(TRUE, ncol(obj))

  if (!is.null(min_counts))   keep <- keep & obj@meta.data[[qc$count]]   >= min_counts
  if (!is.null(max_counts))   keep <- keep & obj@meta.data[[qc$count]]   <= max_counts
  if (!is.null(min_proteins)) keep <- keep & obj@meta.data[[qc$feature]] >= min_proteins
  if (!is.null(max_proteins)) keep <- keep & obj@meta.data[[qc$feature]] <= max_proteins

  if (!is.null(min_area)) {
    if (!"area" %in% colnames(obj@meta.data)) {
      stop("min_area was supplied but no 'area' column exists in metadata.",
           call. = FALSE)
    }
    keep <- keep & obj@meta.data$area >= min_area
  }
  if (!is.null(max_area)) {
    if (!"area" %in% colnames(obj@meta.data)) {
      stop("max_area was supplied but no 'area' column exists in metadata.",
           call. = FALSE)
    }
    keep <- keep & obj@meta.data$area <= max_area
  }

  keep[is.na(keep)] <- FALSE
  obj <- tryCatch(
    obj[, keep],
    error = function(e) {
      # Last-resort: subsetting can still fail on FOV even after a soft probe.
      obj2 <- .upgrade_seurat_object(obj, context = "sp_filter subset")
      obj2[, keep]
    }
  )
  .msg("Filtered out ", n_before - ncol(obj), " cells. Kept ", ncol(obj),
       " cells")

  obj <- .record_sp_step(obj, "sp_filter", list(
    assay = qc$assay, min_counts = min_counts, max_counts = max_counts,
    min_proteins = min_proteins, max_proteins = max_proteins,
    min_area = min_area, max_area = max_area, n_kept = ncol(obj)
  ))
  obj
}


#' Normalize Spatial Proteomics Data
#'
#' @description
#' Apply normalization to protein expression data. The default is arcsinh with
#' a cofactor of 5, the standard transform for antibody-based spatial
#' proteomics; "log", "zscore" and "CLR" are also supported.
#'
#' @param obj Seurat object with a spatial proteomics assay.
#' @param method Normalization method: "arcsinh" (default), "log", "zscore" or
#'   "CLR".
#' @param cofactor Cofactor for arcsinh transformation. Default: 5.
#' @param assay Character or NULL. Assay to normalize. If NULL, the default assay.
#'
#' @return Seurat object with normalized data in the assay's "data" layer.
#'
#' @examples
#' \dontrun{
#' obj <- sp_normalize(obj)                       # arcsinh, cofactor 5
#' obj <- sp_normalize(obj, method = "CLR")
#' }
#'
#' @export
sp_normalize <- function(obj, method = c("arcsinh", "log", "zscore", "CLR"),
                         cofactor = 5, assay = NULL) {
  .validate_seurat(obj)
  method <- match.arg(method)
  assay <- .resolve_sp_assay(obj, assay)

  protein_data <- .get_sp_expression(obj, assay = assay, layer = "counts")

  if (method == "CLR") {
    log_data <- log1p(protein_data)
    geom_mean <- exp(Matrix::rowMeans(log_data))
    norm_data <- log_data - log(geom_mean)
  } else if (method == "log") {
    norm_data <- log1p(protein_data)
  } else if (method == "zscore") {
    norm_data <- as.matrix(protein_data)
    for (i in seq_len(nrow(norm_data))) {
      mean_val <- mean(norm_data[i, ])
      sd_val <- stats::sd(norm_data[i, ])
      if (sd_val > 0) norm_data[i, ] <- (norm_data[i, ] - mean_val) / sd_val
    }
  } else if (method == "arcsinh") {
    norm_data <- asinh(protein_data / cofactor)
  }

  obj <- Seurat::SetAssayData(obj, assay = assay, layer = "data",
                              new.data = norm_data)
  .msg("Normalized assay '", assay, "' using '", method, "' method")

  obj <- .record_sp_step(obj, "sp_normalize",
                         list(assay = assay, method = method,
                              cofactor = cofactor))
  obj
}


# ---------------------------------------------------------------------------
# Internal: assay-specific reduction name resolution
# ---------------------------------------------------------------------------

#' @keywords internal
.sp_reduction_name <- function(assay, kind = c("pca", "umap")) {
  kind <- match.arg(kind)
  paste0(kind, "_", tolower(gsub("[^A-Za-z0-9]", "", assay)))
}

#' @keywords internal
.sp_pick_reduction <- function(obj, kind, assay = NULL, reduction = NULL) {
  .safe_require("Seurat", ".sp_pick_reduction")
  avail <- Seurat::Reductions(obj)
  if (!is.null(reduction)) {
    if (!reduction %in% avail) {
      stop("Reduction '", reduction, "' not found. Available: ",
           paste(avail, collapse = ", "), ".", call. = FALSE)
    }
    return(reduction)
  }
  assay <- .resolve_sp_assay(obj, assay)
  candidates <- c(.sp_reduction_name(assay, kind), kind)
  hit <- candidates[candidates %in% avail]
  if (length(hit) == 0) {
    stop("No '", kind, "' reduction found (looked for: ",
         paste(candidates, collapse = ", "),
         "). Run sp_dimred() first.", call. = FALSE)
  }
  hit[1]
}


#' Dimensionality Reduction for Spatial Proteomics
#'
#' @description
#' Scale the protein data, run PCA, UMAP and graph-based clustering. Reductions
#' are stored under assay-specific names (e.g. \code{pca_akoya},
#' \code{umap_akoya}) so that multiple assays can coexist.
#'
#' @param obj Seurat object with a normalized spatial proteomics assay.
#' @param npcs Number of PCs to compute (auto-capped by cell / feature counts).
#' @param dims Dimensions to use for UMAP / neighbors (validated against npcs).
#' @param resolution Clustering resolution parameter.
#' @param n_neighbors Number of neighbors for UMAP.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param seed Random seed. Default: \code{getOption("SpaOmni.seed", 42)}.
#'
#' @return Seurat object with PCA, UMAP and clustering results.
#'
#' @examples
#' \dontrun{
#' obj <- sp_dimred(obj, assay = "Akoya", npcs = 30, dims = 1:20)
#' }
#'
#' @export
sp_dimred <- function(obj, npcs = 30, dims = 1:20, resolution = 0.8,
                      n_neighbors = 30, assay = NULL, seed = NULL) {
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)
  if (is.null(seed)) seed <- getOption("SpaOmni.seed", 42)
  .set_seed(seed)
  cluster_seed <- .cluster_random_seed(seed)

  Seurat::DefaultAssay(obj) <- assay
  features <- rownames(obj[[assay]])

  # Cap npcs by both cell and feature counts.
  max_pcs <- max(1, min(npcs, ncol(obj) - 1, length(features) - 1))
  if (max_pcs < npcs) {
    .msg("Capping npcs from ", npcs, " to ", max_pcs,
         " (limited by cells/features)")
    npcs <- max_pcs
  }

  # Validate / clamp dims to the available PCs.
  if (!is.numeric(dims) || length(dims) < 1) {
    stop("'dims' must be a non-empty numeric vector.", call. = FALSE)
  }
  if (max(dims) > npcs) {
    .msg("Requested dims exceed npcs (", npcs, "); clamping to 1:", npcs)
    dims <- seq_len(npcs)
  }

  obj <- Seurat::ScaleData(obj, features = features, verbose = FALSE)
  # An antibody panel is small enough that the truncated solver has nothing to
  # truncate; see .pca_use_approx().
  obj <- Seurat::RunPCA(obj, features = features, npcs = npcs, verbose = FALSE,
                        approx = .pca_use_approx(npcs, length(features), ncol(obj)),
                        reduction.name = .sp_reduction_name(assay, "pca"),
                        reduction.key = paste0("SPPC", "_"), seed.use = seed)
  .msg("PCA computed with ", npcs, " PCs")

  pca_name <- .sp_reduction_name(assay, "pca")
  n_neighbors <- min(n_neighbors, ncol(obj) - 1)
  obj <- Seurat::RunUMAP(obj, dims = dims, reduction = pca_name,
                         n.neighbors = n_neighbors, verbose = FALSE,
                         reduction.name = .sp_reduction_name(assay, "umap"),
                         reduction.key = paste0("SPUMAP", "_"), seed.use = seed)
  .msg("UMAP computed using dims ", min(dims), " to ", max(dims))

  obj <- Seurat::FindNeighbors(obj, dims = dims, reduction = pca_name,
                               verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = resolution, verbose = FALSE,
                              random.seed = cluster_seed)
  .msg("Clustering completed with resolution ", resolution)

  obj <- .record_sp_step(obj, "sp_dimred", list(
    assay = assay, npcs = npcs, dims = dims, resolution = resolution,
    pca = pca_name, umap = .sp_reduction_name(assay, "umap")
  ))
  obj
}


#' Exploratory Protein Marker Discovery
#'
#' @description
#' Exploratory (not formal differential expression) marker discovery between
#' groups of cells. This is a fast one-vs-rest screen intended to surface
#' candidate discriminating proteins; treat the output as exploratory and
#' validate with a dedicated statistical workflow before reporting.
#'
#' @param obj Seurat object with a spatial proteomics assay.
#' @param group_by Metadata column to group cells (default: "seurat_clusters").
#' @param test Statistical test passed to \code{Seurat::FindAllMarkers}.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#'
#' @return Data frame of exploratory marker results.
#'
#' @examples
#' \dontrun{
#' markers <- sp_deg(obj, group_by = "seurat_clusters")
#' }
#'
#' @export
sp_deg <- function(obj, group_by = "seurat_clusters", test = "wilcox",
                   assay = NULL) {
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)
  .validate_meta_col(obj, group_by, "group_by")

  Seurat::DefaultAssay(obj) <- assay
  Seurat::Idents(obj) <- group_by

  deg_results <- Seurat::FindAllMarkers(obj, assay = assay, test.use = test,
                                        verbose = FALSE)
  .msg("Exploratory marker discovery complete: ", nrow(deg_results), " rows")
  deg_results
}


#' Plot Spatial Proteomics Filter Comparison
#'
#' @description
#' Before/after comparison of assay-specific QC metrics around filtering.
#'
#' @param obj_before Seurat object before filtering.
#' @param obj_after Seurat object after filtering.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' obj_filtered <- sp_filter(obj, min_counts = 100)
#' plot_sp_filter_comparison(obj, obj_filtered)
#' }
#'
#' @export
plot_sp_filter_comparison <- function(obj_before, obj_after, assay = NULL,
                                      save_path = NULL) {
  .validate_seurat(obj_before)
  .validate_seurat(obj_after)
  .safe_require("ggplot2", "plot_sp_filter_comparison")
  .safe_require("tidyr", "plot_sp_filter_comparison")

  qc <- .sp_qc_cols(obj_before, assay)
  cols <- c(qc$count, qc$feature)

  if (!all(cols %in% colnames(obj_before@meta.data))) {
    obj_before <- sp_qc(obj_before, assay = qc$assay)
  }
  if (!all(cols %in% colnames(obj_after@meta.data))) {
    obj_after <- sp_qc(obj_after, assay = qc$assay)
  }

  n_before <- ncol(obj_before)
  n_after <- ncol(obj_after)

  before_data <- obj_before@meta.data[, cols, drop = FALSE]
  before_data$Status <- "Before"
  after_data <- obj_after@meta.data[, cols, drop = FALSE]
  after_data$Status <- "After"

  plot_data <- rbind(before_data, after_data)
  # Filtering is a before/after story; the default alphabetical ordering puts
  # "After" on the left and reads backwards.
  plot_data$Status <- factor(
    plot_data$Status,
    levels = c("Before", "After"),
    labels = c(sprintf("Before\n(n = %s)", format(n_before, big.mark = ",")),
               sprintf("After\n(n = %s)", format(n_after, big.mark = ",")))
  )

  plot_long <- tidyr::pivot_longer(
    plot_data,
    cols = tidyselect::all_of(cols),
    names_to = "Metric",
    values_to = "Value"
  )

  fills <- stats::setNames(c("#B8CCE0", "#2166AC"), levels(plot_data$Status))

  # "nCount_Protein" is a Seurat column name, not a quantity a reader recognises;
  # with free y scales the strip is the only place the unit is stated, so it has
  # to say what is being counted.
  metric_lab <- stats::setNames(
    c(sprintf("Total %s counts per cell", tolower(qc$assay)),
      sprintf("%s features detected per cell", .pretty_label(qc$assay))),
    c(qc$count, qc$feature)
  )
  plot_long$Metric <- factor(plot_long$Metric, levels = cols,
                             labels = unname(metric_lab[cols]))

  p <- ggplot2::ggplot(plot_long, ggplot2::aes(x = .data$Status, y = .data$Value,
                                               fill = .data$Status)) +
    ggplot2::geom_violin(scale = "width", width = 0.8, colour = NA, alpha = 0.85,
                         trim = TRUE) +
    ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white",
                          colour = "grey25", linewidth = 0.35) +
    ggplot2::facet_wrap(~Metric, scales = "free_y") +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::labs(
      title = "QC metrics before and after filtering",
      subtitle = sprintf("%s of %s cells retained (%.1f%%)",
                         format(n_after, big.mark = ","),
                         format(n_before, big.mark = ","),
                         100 * n_after / max(1L, n_before)),
      # The strip already names the quantity and the two panels share no unit.
      y = NULL, x = NULL
    ) +
    theme_spaomni()

  p <- .save_plot_if_requested(p, save_path, width = 3.6 * length(cols), height = 4.6)
  p
}



#' Plot PCA for Spatial Proteomics
#'
#' @param obj Seurat object with PCA computed by \code{sp_dimred}.
#' @param dims PCA dimensions to plot.
#' @param group_by Metadata column for coloring.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param reduction Character or NULL. Reduction name; auto-detected if NULL.
#' @param save_path Character or NULL. File path to save the plot.
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_sp_pca(obj, group_by = "seurat_clusters")
#' }
#'
#' @export
plot_sp_pca <- function(obj, dims = 1:2, group_by = "seurat_clusters",
                        assay = NULL, reduction = NULL, colors = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", "plot_sp_pca")
  .safe_require("ggplot2", "plot_sp_pca")

  red <- .sp_pick_reduction(obj, "pca", assay = assay, reduction = reduction)
  .validate_meta_col(obj, group_by, "group_by")

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  # Percentage of variance on the axis labels: "PC1" alone does not say whether
  # the split the reader is looking at is worth anything.
  sdev <- Seurat::Stdev(obj, reduction = red)
  pct <- if (length(sdev)) 100 * sdev^2 / sum(sdev^2) else rep(NA_real_, max(dims))
  ax <- vapply(dims, function(d) {
    if (is.finite(pct[d])) sprintf("PC%d (%.1f%% of variance)", d, pct[d])
    else sprintf("PC%d", d)
  }, character(1))

  p <- Seurat::DimPlot(
    obj,
    reduction = red,
    group.by = group_by,
    dims = dims,
    cols = colors,
    raster = FALSE
  ) +
    ggplot2::labs(
      title = sprintf("PC%d vs PC%d", dims[1], dims[2]),
      subtitle = sprintf("%s coloured by %s",
                         .count_label(ncol(obj), .obs_unit(obj)),
                         .lower_first(.pretty_label(group_by))),
      x = ax[1], y = ax[2],
      color = .pretty_label(group_by)
    ) +
    ggplot2::guides(colour = .discrete_legend(length(colors))) +
    theme_spaomni(border = FALSE)

  cv <- .embedding_canvas(names(colors), title = .pretty_label(group_by))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}



#' Plot Elbow Curve for PCA
#'
#' @param obj Seurat object with PCA computed by \code{sp_dimred}.
#' @param ndims Number of PCs to show.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param reduction Character or NULL. Reduction name; auto-detected if NULL.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_sp_elbow(obj, ndims = 30)
#' }
#'
#' @export
plot_sp_elbow <- function(obj, ndims = 30, assay = NULL, reduction = NULL,
                          save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", "plot_sp_elbow")
  .safe_require("ggplot2", "plot_sp_elbow")

  red <- .sp_pick_reduction(obj, "pca", assay = assay, reduction = reduction)
  sdev <- Seurat::Stdev(obj, reduction = red)
  if (!length(sdev)) {
    stop("Reduction '", red, "' stores no standard deviations, so there is ",
         "nothing to plot. Re-run the PCA.", call. = FALSE)
  }
  # The figure was titled "variance explained" but plotted the standard
  # deviation, which is its square root -- the reader could not take the
  # numbers on the axis at their word. Plot the quantity the title promises,
  # the same one plot_sp_pca() puts on its axis labels.
  pct <- 100 * sdev^2 / sum(sdev^2)
  ndims <- min(ndims, length(sdev))
  df <- data.frame(pc = seq_len(ndims), pct = pct[seq_len(ndims)])

  # ElbowPlot() labels the x axis with the reduction key ("SPPC"), which is an
  # internal Seurat name, and draws bare dots with no scale of reference. Draw
  # it directly so the axis says what it means and the elbow is visible.
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pc, y = .data$pct)) +
    ggplot2::geom_line(colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_point(size = 2, shape = 21, fill = spaomni_colors("primary"),
                        colour = "white", stroke = 0.5) +
    ggplot2::scale_x_continuous(breaks = .integer_breaks(6)) +
    ggplot2::labs(
      title = "Variance explained per principal component",
      # 'pca_protein' is the slot the reduction is filed under, not something a
      # reader needs; what they do need is how much of the data these
      # components account for.
      subtitle = sprintf("First %d of %d components, carrying %.1f%% of the total variance",
                         ndims, length(sdev), sum(df$pct)),
      x = "Principal component",
      y = "Variance explained (%)"
    ) +
    .theme_st_classic()

  p <- .save_plot_if_requested(p, save_path, width = 6.4, height = 4.6)
  p
}



#' Plot UMAP for Spatial Proteomics
#'
#' @param obj Seurat object with UMAP computed by \code{sp_dimred}.
#' @param group_by Metadata column for coloring.
#' @param pt.size Point size.
#' @param label Whether to label clusters.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param reduction Character or NULL. Reduction name; auto-detected if NULL.
#' @param save_path Character or NULL. File path to save the plot.
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_sp_umap(obj, group_by = "seurat_clusters", label = TRUE)
#' }
#'
#' @export
plot_sp_umap <- function(obj, group_by = "seurat_clusters", pt.size = NULL,
                         label = TRUE, assay = NULL, reduction = NULL,
                         colors = NULL, save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 0.9)
  .safe_require("Seurat", "plot_sp_umap")
  .safe_require("ggplot2", "plot_sp_umap")

  red <- .sp_pick_reduction(obj, "umap", assay = assay, reduction = reduction)
  .validate_meta_col(obj, group_by, "group_by")

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  p <- Seurat::DimPlot(
    obj,
    reduction = red,
    group.by = group_by,
    pt.size = pt.size,
    label = label,
    repel = TRUE,
    cols = colors,
    raster = FALSE
  ) +
    ggplot2::labs(
      title = sprintf("%s on the UMAP", .pretty_label(group_by)),
      subtitle = sprintf("%s in %d %s", .count_label(ncol(obj), .obs_unit(obj)),
                         length(colors), .plural("group", length(colors))),
      x = "UMAP 1", y = "UMAP 2",
      color = .pretty_label(group_by)
    ) +
    ggplot2::guides(colour = .discrete_legend(length(colors))) +
    .theme_embedding()
  if (isTRUE(label)) {
    # DimPlot's repel labels: bold and never below 8.5 pt.
    lab <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel") ||
                          inherits(l$geom, "GeomText"), logical(1)))
    for (i in lab) {
      p$layers[[i]]$aes_params$size <- 3.4
      p$layers[[i]]$aes_params$fontface <- "bold"
    }
  }

  cv <- .embedding_canvas(names(colors), title = .pretty_label(group_by))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}



#' Plot Spatial Clusters
#'
#' @description
#' Visualize clusters in spatial coordinates using \code{x}/\code{y}.
#'
#' @param obj Seurat object with spatial coordinates and clustering.
#' @param group_by Metadata column for coloring.
#' @param pt.size Numeric or NULL. Point size. When NULL (default) the size is
#'   derived from the number of cells so that dense single-cell sections stay
#'   legible instead of collapsing into invisible dust.
#' @param alpha Point transparency.
#' @param save_path Character or NULL. File path to save the plot.
#' @param colors Character vector of colours, optionally named by group level. If \code{NULL} (default), the SpaOmni palette is used.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_sp_spatial_cluster(obj, group_by = "seurat_clusters")
#' }
#'
#' @export
plot_sp_spatial_cluster <- function(obj, group_by = "seurat_clusters",
                                    pt.size = NULL, alpha = 0.8,
                                    colors = NULL, save_path = NULL) {
  .plot_xy_discrete_st_style(
    obj = obj,
    group_by = group_by,
    # NULL lets the helper title itself ("<group> in situ"); the old string
    # printed the raw metadata column name at the top of the figure.
    title = NULL,
    pt.size = pt.size,
    alpha = alpha,
    colors = colors,
    save_path = save_path
  )
}


#' Plot Protein Expression in Spatial Coordinates
#'
#' @description
#' Visualize protein expression across \code{x}/\code{y} coordinates using
#' ggplot (assay-adaptive).
#'
#' @param obj Seurat object with spatial coordinates and protein data.
#' @param features Protein names to plot.
#' @param pt.size Point size.
#' @param ncol Number of columns in facet plot.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_sp_protein_spatial(obj, features = c("CD4", "CD8"), ncol = 2)
#' }
#'
#' @export
plot_sp_protein_spatial <- function(obj, features, pt.size = NULL, ncol = NULL,
                                    assay = NULL, save_path = NULL) {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  .safe_require("ggplot2", "plot_sp_protein_spatial")
  .safe_require("tidyr", "plot_sp_protein_spatial")

  expr <- .get_sp_expression(obj, features = features, assay = assay)
  # .get_sp_expression() returns rows in assay order; the caller listed the
  # panel in the order they want the facets read (marker, then the lineages it
  # is being compared against), so put that order back.
  feats <- rownames(expr)
  feats <- c(intersect(as.character(features), feats), setdiff(feats, features))

  plot_data <- data.frame(
    x = obj@meta.data$x,
    y = obj@meta.data$y,
    row.names = colnames(obj)
  )
  expr_t <- t(as.matrix(expr[, colnames(obj), drop = FALSE]))
  for (f in feats) plot_data[[f]] <- as.numeric(expr_t[, f])

  plot_long <- tidyr::pivot_longer(
    plot_data,
    cols = tidyselect::all_of(feats),
    names_to = "Protein",
    values_to = "Expression"
  )
  plot_long$Protein <- factor(plot_long$Protein, levels = feats)

  # Arcsinh-normalised protein counts are non-negative, so the diverging ramp
  # was centring white on the middle of the range and painting every
  # below-average cell "blue", as if it were the opposite of stained.
  hi <- stats::quantile(plot_long$Expression, 0.99, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) hi <- max(plot_long$Expression, na.rm = TRUE)
  # Bright cells last, or the negative majority paints over them.
  plot_long <- plot_long[order(plot_long$Expression), , drop = FALSE]

  n_cells <- nrow(plot_data)
  n_facet <- length(feats)
  ncol_use <- if (is.null(ncol)) min(n_facet, 3L) else ncol
  nrow_use <- ceiling(n_facet / ncol_use)
  # One facet holds a fraction of the figure width, so the dots have to be
  # sized against the facet, not against the whole canvas.
  panel_in <- if (n_facet > 9) 2.6 else if (n_facet > 4) 2.9 else 3.3
  cv <- .spatial_facet_canvas(plot_data$x, plot_data$y, n_facet, ncol_use,
                              legend_in = 1.15, panel_in = panel_in)
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_data$x, plot_data$y, width_in = panel_in)
  } else pt.size

  p <- ggplot2::ggplot(plot_long, ggplot2::aes(x = .data$x, y = .data$y,
                                               color = .data$Expression)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.9, shape = 16, stroke = 0),
      nrow(plot_long)) +
    ggplot2::facet_wrap(~Protein, ncol = ncol_use) +
    ggplot2::scale_colour_gradientn(colours = .insitu_ramp(), name = "Expression",
                                    limits = c(0, hi), oob = scales::squish) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(
      title = "Protein expression in situ",
      subtitle = sprintf("%s; shared scale capped at %.2f (99th percentile)",
                         .count_label(n_cells, .obs_unit(obj)), hi),
      x = NULL, y = NULL) +
    .theme_st_spatial()

  p <- p + ggplot2::guides(colour = .colourbar()) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"),
                   panel.spacing = grid::unit(4, "pt"))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}



#' Plot Protein Expression Heatmap
#'
#' @description
#' Heatmap of mean protein expression across groups (assay-adaptive).
#'
#' @param obj Seurat object with protein data.
#' @param features Deprecated; use \code{markers}.
#' @param markers Character vector, named list, or DEG data.frame.
#' @param group_by Metadata column for grouping.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param top_n Number of top proteins to show when \code{features} is NULL.
#' @param save_path Character or NULL. File path to save the plot.
#' @param layer Character. Assay layer to pull expression from (default: "data").
#' @param scale_rows Logical. Z-score each protein across groups before plotting (default: TRUE).
#' @param p_adj_cutoff Numeric. Adjusted p-value cutoff applied when selecting markers (default: 0.05).
#' @param logfc_threshold Numeric. Minimum log2 fold change when selecting markers (default: 0).
#' @param only_pos Logical. Keep only positively enriched markers (default: TRUE).
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_sp_protein_heatmap(obj, group_by = "seurat_clusters", top_n = 10)
#' }
#'
#' @export
plot_sp_protein_heatmap <- function(obj,
                                    features = NULL,
                                    markers = NULL,
                                    group_by = "seurat_clusters",
                                    assay = NULL,
                                    layer = "data",
                                    scale_rows = TRUE,
                                    top_n = 10,
                                    p_adj_cutoff = 0.05,
                                    logfc_threshold = 0,
                                    only_pos = TRUE,
                                    save_path = NULL) {
  input <- if (!is.null(markers)) markers else features
  if (is.null(input)) {
    .validate_seurat(obj)
    assay <- .resolve_sp_assay(obj, assay)
    .validate_meta_col(obj, group_by, "group_by")
    full_expr <- .get_sp_expression(obj, assay = assay, layer = layer)
    protein_vars <- apply(as.matrix(full_expr), 1, stats::var)
    input <- names(sort(protein_vars, decreasing = TRUE))[
      seq_len(min(top_n, nrow(full_expr)))]
  }
  plot_sp_marker_heatmap(
    obj,
    markers = input,
    group_by = group_by,
    assay = assay,
    layer = layer,
    scale_rows = scale_rows,
    top_n = top_n,
    p_adj_cutoff = p_adj_cutoff,
    logfc_threshold = logfc_threshold,
    only_pos = only_pos,
    save_path = save_path
  )
}




# ---------------------------------------------------------------------------
# Internal: SP preprocessing helpers (load/QC/provenance)
# ---------------------------------------------------------------------------

#' @keywords internal
.sp_qc_cols <- function(obj, assay = NULL) {
  assay <- .resolve_sp_assay(obj, assay)
  list(
    assay   = assay,
    count   = paste0("nCount_", assay),
    feature = paste0("nFeature_", assay)
  )
}

#' @keywords internal
.resolve_xy_cols <- function(df, x_col = NULL, y_col = NULL) {
  df <- as.data.frame(df)
  cn <- colnames(df)

  pick <- function(explicit, candidates, axis) {
    if (!is.null(explicit)) {
      if (!explicit %in% cn) {
        stop("Requested coordinate column '", explicit, "' for the ", axis,
             " axis not found. Available columns: ",
             paste(cn, collapse = ", "), ".", call. = FALSE)
      }
      return(explicit)
    }
    for (cand in candidates) {
      hit <- cn[tolower(cn) == cand]
      if (length(hit) > 0) return(hit[1])
    }
    NULL
  }

  xc <- pick(x_col, c("imagecol", "col", "x"), "x")
  yc <- pick(y_col, c("imagerow", "row", "y"), "y")

  if (is.null(xc) || is.null(yc)) {
    stop("Could not resolve x/y coordinate columns. Provide 'x_col'/'y_col' ",
         "explicitly or supply columns named x/y (or imagecol/imagerow). ",
         "Available columns: ", paste(cn, collapse = ", "), ".", call. = FALSE)
  }

  data.frame(
    x = as.numeric(df[[xc]]),
    y = as.numeric(df[[yc]]),
    row.names = rownames(df),
    stringsAsFactors = FALSE
  )
}

#' @keywords internal
.assert_cell_alignment <- function(cell_ids, df, what = "metadata", strict = TRUE) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  rn <- rownames(df)

  if (is.null(rn)) {
    stop("Cannot align ", what, " by cell ID: the input has no row names. ",
         "Set row names to cell IDs before merging (row-count alignment is ",
         "not allowed).", call. = FALSE)
  }

  common <- intersect(cell_ids, rn)
  if (length(common) == 0) {
    stop("No overlapping cell IDs between the object and the supplied ", what,
         ". Check that ", what, " row names are cell IDs.", call. = FALSE)
  }

  missing <- setdiff(cell_ids, rn)
  if (length(missing) > 0) {
    msg <- paste0(length(missing), " cell(s) present in the object are absent ",
                  "from the supplied ", what, " (e.g. ",
                  paste(utils::head(missing, 5), collapse = ", "), ").")
    if (strict) {
      stop(msg, " Set strict = FALSE to align on the intersection instead.",
           call. = FALSE)
    }
    warning(msg, " Aligning on the ", length(common), " shared cell(s).",
            call. = FALSE)
    cell_ids <- common
  }

  df[cell_ids, , drop = FALSE]
}

#' @keywords internal
.record_sp_step <- function(obj, step, params = list()) {
  .validate_seurat(obj)
  if (is.null(obj@misc$spaomni)) obj@misc$spaomni <- list()
  if (is.null(obj@misc$spaomni$sp_steps)) obj@misc$spaomni$sp_steps <- list()
  obj@misc$spaomni$sp_steps[[step]] <- list(
    params  = params,
    time    = Sys.time(),
    n_cells = ncol(obj)
  )
  obj
}
