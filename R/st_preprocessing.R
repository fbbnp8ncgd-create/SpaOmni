#' Spatial Transcriptomics Preprocessing Module
#'
#' @description
#' Functions for preprocessing spatial transcriptomics (ST) data including data loading,
#' quality control, normalization, dimensionality reduction, and differential expression
#' analysis. Supports multiple input formats: 10x Visium, Visium HD, Xenium, h5ad, CSV,
#' TSV, and Seurat RDS. All functions work with Seurat objects and integrate seamlessly
#' with the SpaOmni ecosystem.
#'
#' @name st_preprocessing
#' @keywords internal
NULL

# ============================================================================
# DATA INPUT
# ============================================================================

#' Load Spatial Transcriptomics Data
#'
#' @description
#' Unified data loading function for spatial transcriptomics data. Supports multiple
#' input formats and returns a Seurat object with spatial coordinates stored in metadata.
#'
#' @param file Character. Path to the input file or directory. Required for all formats
#'   except when \code{counts} and \code{coords} are provided directly.
#' @param format Character. Input format. One of:
#'   \describe{
#'     \item{"auto"}{(Default) Automatically detect format from file extension or directory structure}
#'     \item{"visium"}{10x Visium output directory. Accepts either
#'       \code{filtered_feature_bc_matrix.h5} or a \code{filtered_feature_bc_matrix/}
#'       MatrixMarket directory, plus \code{spatial/}}
#'     \item{"visium_hd"}{Visium HD output directory (contains binned expression and spatial data)}
#'     \item{"xenium"}{Xenium output directory (contains cell/transcript data)}
#'     \item{"h5ad"}{AnnData HDF5 file (.h5ad)}
#'     \item{"csv"}{CSV file with genes as rows and spots/cells as columns}
#'     \item{"tsv"}{TSV file with genes as rows and spots/cells as columns}
#'     \item{"seurat"}{Seurat RDS object file (.rds)}
#'   }
#' @param coords Character or data.frame. Path to a CSV/TSV file with spatial coordinates
#'   (columns: barcode/id, x, y), or a data.frame with x/y columns. Required for
#'   CSV/TSV count inputs; optional for other formats (overrides embedded coordinates).
#' @param counts Matrix or data.frame. Optional. A pre-loaded count matrix (genes x spots).
#'   If provided, \code{file} is ignored for the expression data.
#' @param meta Data frame. Optional additional metadata to merge into the Seurat object.
#' @param bin_size Character. Bin size for Visium HD data. One of "2", "8", or "16".
#'   Default: "8".
#' @param assay Character. Name of the assay in the Seurat object. Default: "Spatial".
#' @param ... Additional arguments passed to format-specific readers.
#'
#' @return Seurat object with:
#'   \itemize{
#'     \item Expression data in the specified assay (default: "Spatial")
#'     \item Spatial coordinates (x, y) in metadata
#'     \item Any additional metadata merged
#'   }
#'
#' @details
#' For Visium (and each Visium HD bin), the expression matrix is read from
#' whichever source the Space Ranger output actually contains:
#' \itemize{
#'   \item \code{filtered_feature_bc_matrix.h5} (or \code{raw_feature_bc_matrix.h5})
#'     through \code{Seurat::Load10X_Spatial()}, used only when \pkg{hdf5r} is installed;
#'   \item otherwise the \code{filtered_feature_bc_matrix/} (or \code{raw_feature_bc_matrix/})
#'     MatrixMarket triplet — \code{matrix.mtx(.gz)}, \code{barcodes.tsv(.gz)},
#'     \code{features.tsv(.gz)} — through \code{Seurat::Read10X()}, with the image
#'     re-attached from \code{spatial/} afterwards.
#' }
#' When no image can be built, spot coordinates are read directly from
#' \code{spatial/tissue_positions.csv} (or the older \code{tissue_positions_list.csv}),
#' so \code{x}/\code{y} are populated even for image-free deliveries.
#'
#' Format auto-detection rules:
#' \itemize{
#'   \item Directories containing \code{binned_outputs/} subfolder → Visium HD
#'   \item Directories containing \code{spatial/} or \code{*_feature_bc_matrix} → Visium
#'   \item Directories containing \code{cell_feature_matrix} or \code{cells.csv.gz} → Xenium
#'   \item Files ending in \code{.h5ad} → h5ad
#'   \item Files ending in \code{.csv} or \code{.csv.gz} → CSV
#'   \item Files ending in \code{.tsv} or \code{.tsv.gz} → TSV
#'   \item Files ending in \code{.rds} → Seurat RDS
#' }
#'
#' @examples
#' \dontrun{
#' # 10x Visium directory (with filtered_feature_bc_matrix.h5)
#' st_obj <- load_st_data("/path/to/visium_output")
#'
#' # 10x Visium directory without any .h5, only filtered_feature_bc_matrix/ + spatial/
#' st_obj <- load_st_data("/path/to/visium_output", format = "visium")
#'
#' # Visium HD directory
#' st_obj <- load_st_data("/path/to/visium_hd_output", format = "visium_hd", bin_size = "8")
#'
#' # Xenium directory
#' st_obj <- load_st_data("/path/to/xenium_output", format = "xenium")
#'
#' # h5ad file
#' st_obj <- load_st_data("data.h5ad")
#'
#' # CSV with separate coordinates file
#' st_obj <- load_st_data("counts.csv", coords = "coordinates.csv")
#'
#' # TSV with coordinates data frame
#' st_obj <- load_st_data("counts.tsv", coords = coord_df)
#'
#' # Pre-saved Seurat RDS
#' st_obj <- load_st_data("seurat_object.rds")
#'
#' # From pre-loaded matrix and coordinates
#' st_obj <- load_st_data(counts = count_matrix, coords = coord_df)
#' }
#'
#' @export
load_st_data <- function(file = NULL,
                         format = "auto",
                         coords = NULL,
                         counts = NULL,
                         meta = NULL,
                         bin_size = "8",
                         assay = "Spatial",
                         ...) {
  .safe_require("Seurat", "load_st_data")

  # -------------------------------------------------------------------
  # Case 1: counts + coords provided directly (no file needed)
  # -------------------------------------------------------------------
  if (!is.null(counts)) {
    obj <- .load_st_from_matrix(counts = counts, coords = coords,
                                meta = meta, assay = assay, ...)
    return(obj)
  }

  if (is.null(file)) {
    stop("Either 'file' or 'counts' must be provided.", call. = FALSE)
  }

  if (!file.exists(file)) {
    stop("File or directory not found: ", file, call. = FALSE)
  }

  # -------------------------------------------------------------------
  # Auto-detect format
  # -------------------------------------------------------------------
  if (format == "auto") {
    format <- .detect_st_format(file)
    .msg("Auto-detected format: ", format)
  }

  format <- match.arg(format, choices = c(
    "visium", "visium_hd", "xenium", "h5ad", "csv", "tsv", "seurat"
  ))

  # -------------------------------------------------------------------
  # Dispatch to format-specific loaders
  # -------------------------------------------------------------------
  obj <- switch(format,
    "visium"    = .load_st_visium(file, assay = assay, ...),
    "visium_hd" = .load_st_visium_hd(file, bin_size = bin_size, assay = assay, ...),
    "xenium"    = .load_st_xenium(file, assay = assay, ...),
    "h5ad"      = .load_st_h5ad(file, assay = assay, ...),
    "csv"       = .load_st_delim(file, coords = coords, sep = ",", assay = assay, ...),
    "tsv"       = .load_st_delim(file, coords = coords, sep = "\t", assay = assay, ...),
    "seurat"    = .load_st_seurat(file, assay = assay, ...),
    stop("Unsupported format: ", format, call. = FALSE)
  )

  # -------------------------------------------------------------------
  # Override / merge coordinates if user supplies them explicitly
  # -------------------------------------------------------------------
  if (!is.null(coords) && !format %in% c("csv", "tsv")) {
    coords_df <- .parse_coords(coords)
    common <- intersect(colnames(obj), rownames(coords_df))
    if (length(common) == 0) {
      warning("No matching barcodes between object and supplied coords. ",
              "Coordinates not merged.", call. = FALSE)
    } else {
      obj@meta.data[common, "x"] <- coords_df[common, "x"]
      obj@meta.data[common, "y"] <- coords_df[common, "y"]
      .msg("Overrode coordinates for ", length(common), " cells/spots")
    }
  }

  # -------------------------------------------------------------------
  # Merge additional metadata
  # -------------------------------------------------------------------
  if (!is.null(meta)) {
    if (!is.data.frame(meta)) {
      stop("'meta' must be a data frame.", call. = FALSE)
    }
    common <- intersect(colnames(obj), rownames(meta))
    if (length(common) > 0) {
      new_cols <- setdiff(colnames(meta), colnames(obj@meta.data))
      if (length(new_cols) > 0) {
        obj@meta.data[common, new_cols] <- meta[common, new_cols, drop = FALSE]
      }
    }
  }

  .msg("Loaded ST data: ", nrow(obj), " genes, ", ncol(obj), " spots/cells")
  obj
}


# ---------------------------------------------------------------------------
# Internal: format auto-detection
# ---------------------------------------------------------------------------

#' @keywords internal
.detect_st_format <- function(path) {
  if (dir.exists(path)) {
    contents <- list.files(path, recursive = FALSE)
    # Checked first: an HD run also ships a top-level `spatial/` folder.
    if ("binned_outputs" %in% contents) {
      return("visium_hd")
    }
    if ("spatial" %in% contents ||
        any(grepl("feature_bc_matrix", contents))) {
      return("visium")
    }
    if (any(grepl("cell_feature_matrix", contents)) ||
        any(grepl("cells\\.csv", contents))) {
      return("xenium")
    }
    stop("Cannot auto-detect format from directory: ", path,
         "\nPlease specify 'format' explicitly.", call. = FALSE)
  }

  ext <- tolower(tools::file_ext(path))
  # handle .csv.gz / .tsv.gz

  if (ext == "gz") {
    base <- sub("\\.gz$", "", path)
    ext <- tolower(tools::file_ext(base))
  }

  switch(ext,
    "h5ad" = "h5ad",
    "csv"  = "csv",
    "tsv"  = "tsv",
    "rds"  = "seurat",
    stop("Cannot auto-detect format from extension '.", ext,
         "'. Please specify 'format' explicitly.", call. = FALSE)
  )
}


# ---------------------------------------------------------------------------
# Internal: load from pre-loaded matrix
# ---------------------------------------------------------------------------

#' @keywords internal
.load_st_from_matrix <- function(counts, coords, meta = NULL,
                                 assay = "Spatial", ...) {
  if (!is.matrix(counts) && !is.data.frame(counts) &&
      !inherits(counts, "dgCMatrix")) {
    stop("'counts' must be a matrix, data.frame, or sparse Matrix.", call. = FALSE)
  }

  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!inherits(counts, "dgCMatrix")) {
    counts <- Matrix::Matrix(counts, sparse = TRUE)
  }

  if (is.null(coords)) {
    stop("'coords' is required when loading from a count matrix.", call. = FALSE)
  }
  coords_df <- .parse_coords(coords)

  if (nrow(coords_df) != ncol(counts)) {
    stop("Number of coordinates (", nrow(coords_df),
         ") does not match number of spots (", ncol(counts), ").", call. = FALSE)
  }

  # Align row names
  if (is.null(rownames(coords_df))) {
    rownames(coords_df) <- colnames(counts)
  } else if (!all(rownames(coords_df) == colnames(counts))) {
    warning("Reordering coordinates to match count matrix column names.", call. = FALSE)
    coords_df <- coords_df[colnames(counts), , drop = FALSE]
  }

  obj <- Seurat::CreateSeuratObject(
    counts = counts,
    assay = assay,
    meta.data = meta,
    ...
  )

  obj@meta.data$x <- coords_df[colnames(obj), "x"]
  obj@meta.data$y <- coords_df[colnames(obj), "y"]

  # Additional coordinate columns
  other_cols <- setdiff(colnames(coords_df), c("x", "y"))
  if (length(other_cols) > 0) {
    for (col in other_cols) {
      obj@meta.data[[col]] <- coords_df[colnames(obj), col]
    }
  }

  obj
}


# ---------------------------------------------------------------------------
# Internal: parse coords argument (file path or data.frame)
# ---------------------------------------------------------------------------

#' @keywords internal
.parse_coords <- function(coords) {
  if (is.character(coords) && length(coords) == 1) {
    if (!file.exists(coords)) {
      stop("Coordinates file not found: ", coords, call. = FALSE)
    }
    ext <- tolower(tools::file_ext(coords))
    if (ext == "gz") ext <- tolower(tools::file_ext(sub("\\.gz$", "", coords)))
    sep <- if (ext == "tsv") "\t" else ","
    coords <- utils::read.csv(coords, sep = sep, row.names = 1,
                               stringsAsFactors = FALSE)
  }

  if (is.matrix(coords)) coords <- as.data.frame(coords)
  if (!is.data.frame(coords)) {
    stop("'coords' must be a data.frame, matrix, or file path.", call. = FALSE)
  }
  if (!all(c("x", "y") %in% colnames(coords))) {
    stop("Coordinates must contain 'x' and 'y' columns.", call. = FALSE)
  }
  coords
}


# ---------------------------------------------------------------------------
# Internal: 10x Visium loader
# ---------------------------------------------------------------------------

# Load a 10x Visium output directory.
#
# Seurat::Load10X_Spatial() reads only the HDF5 matrix
# (filtered_feature_bc_matrix.h5) and needs the hdf5r package for it, so runs
# delivered without the .h5 -- or archives that kept only
# filtered_feature_bc_matrix/ (matrix.mtx.gz + barcodes.tsv.gz +
# features.tsv.gz) -- used to fail here. Pick whichever source is present:
#
#   1. *_feature_bc_matrix.h5 via Load10X_Spatial(), when hdf5r is installed;
#   2. otherwise *_feature_bc_matrix/ via Read10X(), re-attaching the image
#      from spatial/ afterwards.
#
# If the HDF5 route is available but errors, fall back to (2).
#' @keywords internal
.load_st_visium <- function(dir, assay = "Spatial",
                            slice = "slice1",
                            filter.matrix = TRUE,
                            ...) {
  .safe_require("Seurat", "load_st_data (Visium)")

  h5_file <- .find_visium_h5(dir)
  obj <- NULL

  if (!is.null(h5_file)) {
    if (requireNamespace("hdf5r", quietly = TRUE)) {
      obj <- tryCatch(
        Seurat::Load10X_Spatial(
          data.dir = dirname(h5_file),
          filename = basename(h5_file),
          assay = assay,
          slice = slice,
          filter.matrix = filter.matrix,
          ...
        ),
        error = function(e) {
          .msg("Load10X_Spatial() failed (", conditionMessage(e),
               "); falling back to the MatrixMarket directory.")
          NULL
        }
      )
    } else {
      .msg("Found ", basename(h5_file), " but package 'hdf5r' is not installed; ",
           "reading the MatrixMarket directory instead.")
    }
  }

  if (is.null(obj)) {
    obj <- .load_st_visium_mtx(dir, assay = assay, slice = slice,
                               filter.matrix = filter.matrix, ...)
  }

  obj <- .visium_assign_coords(obj, dir = dir)

  .msg("Loaded 10x Visium data from: ", dir)
  obj
}


# Load Visium from a MatrixMarket directory (no .h5 required)
#' @keywords internal
.load_st_visium_mtx <- function(dir, assay = "Spatial",
                                slice = "slice1",
                                filter.matrix = TRUE,
                                ...) {
  mtx_dir <- .find_visium_mtx_dir(dir)
  if (is.null(mtx_dir)) {
    stop("No 10x Visium expression data found in: ", dir,
         "\nExpected either a '*_feature_bc_matrix.h5' file, or a ",
         "'filtered_feature_bc_matrix/' directory containing matrix.mtx(.gz), ",
         "barcodes.tsv(.gz) and features.tsv(.gz).", call. = FALSE)
  }

  counts <- Seurat::Read10X(data.dir = mtx_dir)

  # Multi-modal matrices (e.g. "Gene Expression" + "Antibody Capture")
  if (is.list(counts) && !inherits(counts, "Matrix") && !is.data.frame(counts)) {
    keep <- if ("Gene Expression" %in% names(counts)) {
      "Gene Expression"
    } else {
      names(counts)[1]
    }
    .msg("Matrix contains multiple feature types (",
         paste(names(counts), collapse = ", "), "); using '", keep, "'.")
    counts <- counts[[keep]]
  }

  # Only forward arguments CreateSeuratObject() actually understands; the
  # remaining dots were meant for the HDF5 reader.
  dots <- list(...)
  create_args <- dots[names(dots) %in% c("project", "min.cells", "min.features",
                                         "names.field", "names.delim", "meta.data")]
  obj <- do.call(Seurat::CreateSeuratObject,
                 c(list(counts = counts, assay = assay), create_args))

  .msg("Read ", nrow(obj), " features x ", ncol(obj),
       " spots from: ", mtx_dir)

  .attach_visium_image(obj, dir = dir, assay = assay, slice = slice,
                       filter.matrix = filter.matrix)
}


# Attach the Visium image / tissue positions to an object built from mtx files
#' @keywords internal
.attach_visium_image <- function(obj, dir, assay = "Spatial",
                                 slice = "slice1", filter.matrix = TRUE) {
  sp_dir <- .find_visium_spatial_dir(dir)
  if (is.null(sp_dir)) {
    .msg("No 'spatial/' directory found under ", dir,
         "; coordinates will be unavailable unless supplied via 'coords'.")
    return(obj)
  }

  image <- NULL
  for (img_name in c("tissue_lowres_image.png", "tissue_hires_image.png")) {
    if (!file.exists(file.path(sp_dir, img_name))) next
    image <- tryCatch(
      .read_visium_image(sp_dir, image_name = img_name, assay = assay,
                         slice = slice, filter.matrix = filter.matrix),
      error = function(e) {
        .msg("Read10X_Image() failed on ", img_name, " (",
             conditionMessage(e), ").")
        NULL
      }
    )
    if (!is.null(image)) break
  }

  if (is.null(image)) {
    .msg("Could not build a Visium image object; coordinates will be taken ",
         "from the tissue positions file instead.")
    return(obj)
  }

  attached <- tryCatch({
    common <- intersect(Seurat::Cells(obj), Seurat::Cells(image))
    if (length(common) == 0) {
      stop("no barcodes shared between the matrix and the image", call. = FALSE)
    }
    image <- image[common]
    Seurat::DefaultAssay(image) <- assay
    obj[[slice]] <- image
    obj
  }, error = function(e) {
    .msg("Could not attach the Visium image (", conditionMessage(e),
         "); continuing with metadata coordinates only.")
    NULL
  })

  if (is.null(attached)) obj else attached
}


# Call Seurat::Read10X_Image() with only the arguments it accepts
#' @keywords internal
.read_visium_image <- function(sp_dir, image_name = "tissue_lowres_image.png",
                               assay = "Spatial", slice = "slice1",
                               filter.matrix = TRUE) {
  args <- list(
    image.dir     = sp_dir,
    image.name    = image_name,
    assay         = assay,
    slice         = slice,
    filter.matrix = filter.matrix
  )
  fmls <- names(formals(Seurat::Read10X_Image))
  do.call(Seurat::Read10X_Image, args[names(args) %in% fmls])
}


# Locate a Visium HDF5 count matrix
#' @keywords internal
.find_visium_h5 <- function(dir) {
  roots <- c(dir, file.path(dir, "outs"))
  names <- c("filtered_feature_bc_matrix.h5", "raw_feature_bc_matrix.h5")
  for (root in roots) {
    for (nm in names) {
      p <- file.path(root, nm)
      if (file.exists(p) && !dir.exists(p)) return(p)
    }
  }
  NULL
}


# Locate a 10x MatrixMarket directory
#' @keywords internal
.find_visium_mtx_dir <- function(dir) {
  candidates <- c(
    file.path(dir, "filtered_feature_bc_matrix"),
    file.path(dir, "raw_feature_bc_matrix"),
    file.path(dir, "outs", "filtered_feature_bc_matrix"),
    file.path(dir, "outs", "raw_feature_bc_matrix"),
    dir
  )
  for (cand in candidates) {
    if (.is_10x_mtx_dir(cand)) return(cand)
  }
  NULL
}


# Does a directory hold matrix.mtx / barcodes / features triplets?
#' @keywords internal
.is_10x_mtx_dir <- function(path) {
  if (!dir.exists(path)) return(FALSE)
  has <- function(...) any(file.exists(file.path(path, c(...))))
  has("matrix.mtx", "matrix.mtx.gz") &&
    has("barcodes.tsv", "barcodes.tsv.gz") &&
    has("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz")
}


# Locate the Visium `spatial/` directory
#' @keywords internal
.find_visium_spatial_dir <- function(dir) {
  candidates <- c(file.path(dir, "spatial"), file.path(dir, "outs", "spatial"), dir)
  for (cand in candidates) {
    if (!dir.exists(cand)) next
    if (length(.visium_positions_file(cand)) > 0) return(cand)
  }
  NULL
}


# Path of the tissue positions file inside a `spatial/` directory
#' @keywords internal
.visium_positions_file <- function(sp_dir) {
  names <- c("tissue_positions.csv", "tissue_positions.csv.gz",
             "tissue_positions_list.csv", "tissue_positions_list.csv.gz")
  hits <- file.path(sp_dir, names)
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0) character(0) else hits[1]
}


# Read spot coordinates straight from the tissue positions file
#' @keywords internal
.read_visium_positions <- function(dir) {
  sp_dir <- .find_visium_spatial_dir(dir)
  if (is.null(sp_dir)) return(NULL)
  f <- .visium_positions_file(sp_dir)
  if (length(f) == 0) return(NULL)

  # Space Ranger >= 2.0 writes a header; older `tissue_positions_list.csv` does not.
  first <- tryCatch(readLines(f, n = 1L, warn = FALSE), error = function(e) "")
  has_header <- grepl("barcode", first, ignore.case = TRUE)

  pos <- tryCatch(
    utils::read.csv(f, header = has_header, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(pos) || nrow(pos) == 0 || ncol(pos) < 6) return(NULL)

  if (!has_header) {
    colnames(pos)[1:6] <- c("barcode", "in_tissue", "array_row", "array_col",
                            "pxl_row_in_fullres", "pxl_col_in_fullres")
  }
  if (!"barcode" %in% colnames(pos)) return(NULL)

  rownames(pos) <- make.unique(as.character(pos$barcode))
  pos$barcode <- NULL
  .coords_xy_from_df(pos)
}


# Normalise a coordinate table to x / y columns.
#
# Seurat reports tissue coordinates as imagerow/imagecol (VisiumV1) or
# x/y/cell (VisiumV2/FOV), and Space Ranger writes
# pxl_row_in_fullres/pxl_col_in_fullres. In every case the column index is the
# horizontal axis (x) and the row index the vertical one (y) -- the previous
# grep("imagerow|x|col") / grep("imagecol|y|row") pair matched "imagerow"
# twice and silently collapsed every spot onto the diagonal.
#' @keywords internal
.coords_xy_from_df <- function(coords) {
  if (is.null(coords) || !is.data.frame(coords) || nrow(coords) == 0) return(NULL)
  cn <- colnames(coords)

  pick <- function(patterns) {
    for (p in patterns) {
      hit <- grep(p, cn, ignore.case = TRUE, value = TRUE)
      if (length(hit) > 0) return(hit[1])
    }
    NULL
  }
  x_col <- pick(c("^x$", "^imagecol$", "^pxl_col_in_fullres$", "col"))
  y_col <- pick(c("^y$", "^imagerow$", "^pxl_row_in_fullres$", "row"))
  if (is.null(x_col) || is.null(y_col) || identical(x_col, y_col)) return(NULL)

  out <- data.frame(
    x = suppressWarnings(as.numeric(coords[[x_col]])),
    y = suppressWarnings(as.numeric(coords[[y_col]])),
    stringsAsFactors = FALSE
  )
  # .row_names_info() < 0 means automatic 1:n row names, i.e. no barcodes.
  rn <- if (.row_names_info(coords) > 0L) rownames(coords) else NULL
  if (is.null(rn) && "cell" %in% cn) rn <- as.character(coords[["cell"]])
  if (!is.null(rn)) rownames(out) <- make.unique(as.character(rn))
  out
}


# Fill meta.data x/y for a Visium object, from image or positions file
#' @keywords internal
.visium_assign_coords <- function(obj, dir = NULL) {
  meta_cols <- colnames(obj@meta.data)
  if (all(c("x", "y") %in% meta_cols) &&
      !all(is.na(obj@meta.data$x)) && !all(is.na(obj@meta.data$y))) {
    return(obj)
  }

  coords <- NULL
  img_names <- tryCatch(Seurat::Images(obj), error = function(e) character(0))
  if (length(img_names) > 0) {
    coords <- tryCatch(
      Seurat::GetTissueCoordinates(obj, image = img_names[1]),
      error = function(e) NULL
    )
  }

  xy <- .coords_xy_from_df(coords)
  if (is.null(xy) && !is.null(dir)) xy <- .read_visium_positions(dir)

  if (is.null(xy) || .row_names_info(xy) <= 0L) {
    warning("Could not determine spatial coordinates for this Visium dataset. ",
            "Supply them via the 'coords' argument.", call. = FALSE)
    return(obj)
  }

  common <- intersect(colnames(obj), rownames(xy))
  if (length(common) == 0) {
    warning("No barcodes shared between the expression matrix and the spatial ",
            "coordinates; 'x'/'y' were not added.", call. = FALSE)
    return(obj)
  }

  obj@meta.data$x <- NA_real_
  obj@meta.data$y <- NA_real_
  obj@meta.data[common, "x"] <- xy[common, "x"]
  obj@meta.data[common, "y"] <- xy[common, "y"]

  if (length(common) < ncol(obj)) {
    .msg("Coordinates assigned for ", length(common), " of ", ncol(obj), " spots.")
  }
  obj
}


# ---------------------------------------------------------------------------
# Internal: Visium HD loader
# ---------------------------------------------------------------------------

#' @keywords internal
.load_st_visium_hd <- function(dir, bin_size = "8", assay = "Spatial",
                               slice = "slice1", filter.matrix = TRUE, ...) {
  .safe_require("Seurat", "load_st_data (Visium HD)")

  bin_size <- as.character(bin_size)
  if (!bin_size %in% c("2", "8", "16")) {
    stop("bin_size must be one of '2', '8', or '16'.", call. = FALSE)
  }

  # Visium HD directory structure: binned_outputs/square_<size>um/
  bin_dir <- file.path(dir, "binned_outputs", paste0("square_0", bin_size, "um"))
  if (!dir.exists(bin_dir)) {
    # Try alternative naming
    bin_dir <- file.path(dir, "binned_outputs", paste0("square_", bin_size, "um"))
  }
  if (!dir.exists(bin_dir)) {
    stop("Visium HD bin directory not found. Expected: ",
         file.path(dir, "binned_outputs", paste0("square_0", bin_size, "um")),
         call. = FALSE)
  }

  # Bin directories have the same layout as a plain Visium run, so they get the
  # same .h5-or-MatrixMarket handling.
  obj <- .load_st_visium(bin_dir, assay = assay, slice = slice,
                         filter.matrix = filter.matrix, ...)

  .msg("Loaded Visium HD data (bin_size=", bin_size, ") from: ", dir)
  obj
}


# ---------------------------------------------------------------------------
# Internal: Xenium loader
# ---------------------------------------------------------------------------

#' @keywords internal
.load_st_xenium <- function(dir, assay = "Spatial", ...) {
  .safe_require("Seurat", "load_st_data (Xenium)")

  obj <- Seurat::LoadXenium(
    data.dir = dir,
    assay = assay,
    ...
  )

  # Extract cell centroids into metadata
  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    coords <- Seurat::GetTissueCoordinates(obj)
    if (!is.null(coords) && nrow(coords) > 0) {
      coord_cols <- colnames(coords)
      x_col <- grep("^x$|x_centroid", coord_cols, ignore.case = TRUE, value = TRUE)
      y_col <- grep("^y$|y_centroid", coord_cols, ignore.case = TRUE, value = TRUE)
      if (length(x_col) > 0 && length(y_col) > 0) {
        common <- intersect(colnames(obj), rownames(coords))
        if (length(common) > 0) {
          obj@meta.data[common, "x"] <- coords[common, x_col[1]]
          obj@meta.data[common, "y"] <- coords[common, y_col[1]]
        }
      }
    }
  }

  .msg("Loaded Xenium data from: ", dir)
  obj
}


# ---------------------------------------------------------------------------
# Internal: h5ad loader
# ---------------------------------------------------------------------------

#' @keywords internal
#' @noRd
#' @param reader Which backend to use: "auto" (default) prefers hdf5r,
#'   "hdf5r" forces the built-in reader, "SeuratDisk" forces the legacy
#'   convert-then-load route.
.load_st_h5ad <- function(file, assay = "Spatial",
                          reader = c("auto", "hdf5r", "SeuratDisk"), ...) {
  reader <- match.arg(reader)
  have_hdf5r <- requireNamespace("hdf5r", quietly = TRUE)
  have_sd <- requireNamespace("SeuratDisk", quietly = TRUE)

  # SeuratDisk is unmaintained and its round trip fails on files written by
  # any recent anndata: Convert() emits a group holding `categories`/`codes`
  # for every categorical obs column, then LoadH5Seurat() aborts with
  # "Missing required datasets 'levels' and 'values'". It also writes a
  # second, larger copy of the matrix to disk before reading anything. So
  # read the AnnData file directly with hdf5r by default, and keep the old
  # route reachable (reader = "SeuratDisk") and as a fallback.
  if (reader == "hdf5r" && !have_hdf5r) {
    stop("reader = \"hdf5r\" needs the 'hdf5r' package.", call. = FALSE)
  }
  if (reader == "SeuratDisk" && !have_sd) {
    stop("reader = \"SeuratDisk\" needs the 'SeuratDisk' package.", call. = FALSE)
  }
  if (reader == "hdf5r" || (reader == "auto" && have_hdf5r)) {
    .msg("Reading the .h5ad directly with hdf5r")
    return(.read_h5ad_hdf5r(file, assay = assay))
  }
  if (!have_sd) {
    stop("Reading .h5ad needs either 'hdf5r' or 'SeuratDisk'; neither is ",
         "installed.", call. = FALSE)
  }

  # SeuratDisk::LoadH5Seurat expects .h5seurat; convert first
  h5seurat_file <- sub("\\.h5ad$", ".h5seurat", file)

  obj <- tryCatch({
    SeuratDisk::Convert(file, dest = "h5seurat", overwrite = TRUE)
    SeuratDisk::LoadH5Seurat(h5seurat_file)
  }, error = function(e) {
    if (file.exists(h5seurat_file)) unlink(h5seurat_file)
    if (reader == "auto" && have_hdf5r) {
      .msg("warn", "SeuratDisk failed (", conditionMessage(e),
           "); falling back to the hdf5r reader")
      return(NULL)
    }
    stop(e)
  })
  if (is.null(obj)) return(.read_h5ad_hdf5r(file, assay = assay))

  # Rename default assay if needed
  default_assay <- Seurat::DefaultAssay(obj)
  if (default_assay != assay && !(assay %in% names(obj@assays))) {
    # RenameAssays() takes the old assay as an argument *name*, which the
    # `!!x := y` form builds by quasiquotation -- and rlang's `:=` is not in
    # this package's imports, so the call resolved only by luck. Build the
    # named argument directly instead.
    # RenameAssays() is exported by SeuratObject, not by Seurat.
    obj <- do.call(SeuratObject::RenameAssays,
                   c(list(object = obj),
                     stats::setNames(list(assay), default_assay)))
  }

  # Try to extract spatial coordinates from obsm/spatial
  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    # Check reductions for spatial info
    if ("spatial" %in% names(obj@reductions)) {
      sp_embed <- Seurat::Embeddings(obj, "spatial")
      if (ncol(sp_embed) >= 2) {
        obj@meta.data$x <- sp_embed[, 1]
        obj@meta.data$y <- sp_embed[, 2]
      }
    }
  }

  # Clean up temporary file
  if (file.exists(h5seurat_file)) {
    unlink(h5seurat_file)
  }

  .msg("Loaded h5ad data from: ", file)
  obj
}


#' Read an .h5ad into a Seurat object with hdf5r only
#'
#' Minimal AnnData reader covering what the ST loaders need: \code{X} as a
#' CSR/CSC sparse matrix or a dense array, \code{obs} (including AnnData
#' categoricals and nullable integer/boolean columns), \code{var} and the
#' \code{obsm} embeddings. \code{X} is assumed to hold counts, which is what
#' \code{load_st_data()} contracts for.
#'
#' @param file Path to the .h5ad file.
#' @param assay Assay name for the resulting Seurat object.
#' @return A Seurat object with \code{x}/\code{y} in metadata when the file
#'   carries usable coordinates.
#' @keywords internal
.read_h5ad_hdf5r <- function(file, assay = "Spatial") {
  .safe_require("Seurat", "load_st_data (h5ad)")
  h5 <- hdf5r::H5File$new(file, mode = "r")
  on.exit(h5$close_all(), add = TRUE)

  read_df <- function(grp) {
    g <- h5[[grp]]
    idx_name <- hdf5r::h5attr(g, "_index")
    ids <- g[[idx_name]]$read()
    cols <- setdiff(names(g), idx_name)
    out <- list()
    for (nm in cols) {
      o <- g[[nm]]
      if (inherits(o, "H5Group")) {
        gn <- names(o)
        if (all(c("categories", "codes") %in% gn)) {       # AnnData categorical
          cats <- o[["categories"]]$read()
          code <- o[["codes"]]$read()
          code[code < 0] <- NA_integer_
          out[[nm]] <- factor(cats[code + 1L], levels = cats)
        } else if ("values" %in% gn) {                     # nullable int/bool
          v <- o[["values"]]$read()
          if ("mask" %in% gn) v[as.logical(o[["mask"]]$read())] <- NA
          out[[nm]] <- v
        }
      } else {
        v <- o$read()
        if (is.array(v) && length(dim(v)) == 1L) v <- as.vector(v)
        if (length(v) == length(ids)) out[[nm]] <- v
      }
    }
    df <- if (length(out)) as.data.frame(out, stringsAsFactors = FALSE,
                                         check.names = FALSE)
          else data.frame(row.names = seq_along(ids))
    rownames(df) <- make.unique(as.character(ids))
    df
  }

  obs <- read_df("obs")
  var <- read_df("var")
  n_obs <- nrow(obs); n_var <- nrow(var)

  # ---- X ---------------------------------------------------------------
  xg <- h5[["X"]]
  if (inherits(xg, "H5Group")) {
    enc <- tryCatch(hdf5r::h5attr(xg, "encoding-type"), error = function(e) "")
    dat <- xg[["data"]]$read()
    ind <- xg[["indices"]]$read()
    ptr <- xg[["indptr"]]$read()
    # AnnData is obs x var; Seurat wants var x obs. A CSR matrix over
    # (obs, var) is exactly a CSC matrix over (var, obs), so no transpose of
    # the triplets is needed - only the dims are swapped.
    if (identical(enc, "csr_matrix")) {
      counts <- Matrix::sparseMatrix(i = ind + 1L, p = ptr, x = as.numeric(dat),
                                     dims = c(n_var, n_obs), index1 = TRUE)
    } else {
      counts <- Matrix::t(Matrix::sparseMatrix(
        i = ind + 1L, p = ptr, x = as.numeric(dat),
        dims = c(n_obs, n_var), index1 = TRUE))
    }
  } else {
    m <- xg$read()                      # h5 stores (var, obs) for a dense X
    counts <- Matrix::Matrix(if (nrow(m) == n_var) m else t(m), sparse = TRUE)
  }
  rownames(counts) <- rownames(var)
  colnames(counts) <- rownames(obs)

  obj <- Seurat::CreateSeuratObject(counts = counts, assay = assay,
                                    meta.data = obs)

  # ---- obsm ------------------------------------------------------------
  if ("obsm" %in% names(h5)) {
    og <- h5[["obsm"]]
    for (nm in names(og)) {
      m <- og[[nm]]$read()
      if (!is.matrix(m)) next
      if (ncol(m) == n_obs) m <- t(m)   # hdf5r returns the transposed view
      if (nrow(m) != n_obs || ncol(m) < 2L) next
      rownames(m) <- colnames(obj)
      key <- paste0(gsub("[^A-Za-z0-9]", "", nm), "_")
      colnames(m) <- paste0(key, seq_len(ncol(m)))
      obj[[nm]] <- SeuratObject::CreateDimReducObject(
        embeddings = m, key = key, assay = assay)
    }
  }

  # ---- coordinates ------------------------------------------------------
  # A placeholder obsm/spatial filled with zeros is common in re-exported
  # AnnData files, so a candidate is only accepted if it actually varies.
  usable <- function(xy) is.matrix(xy) && nrow(xy) == n_obs &&
    all(is.finite(xy)) && stats::sd(xy[, 1]) > 0 && stats::sd(xy[, 2]) > 0
  xy <- NULL
  for (nm in c("spatial", "X_spatial", "spatial_he")) {
    if (!is.null(obj@reductions[[nm]])) {
      cand <- SeuratObject::Embeddings(obj, nm)[, 1:2, drop = FALSE]
      if (usable(cand)) { xy <- cand; break }
    }
  }
  if (is.null(xy)) {
    for (p in list(c("x", "y"), c("X_coord", "Y_coord"),
                   c("x_centroid", "y_centroid"))) {
      if (all(p %in% colnames(obs))) {
        cand <- as.matrix(obs[, p])
        if (usable(cand)) { xy <- cand; break }
      }
    }
  }
  if (!is.null(xy)) {
    obj@meta.data$x <- as.numeric(xy[, 1])
    obj@meta.data$y <- as.numeric(xy[, 2])
  } else {
    warning("No usable spatial coordinates found in ", basename(file),
            "; set them with load_st_data(coords = ...).", call. = FALSE)
  }

  .msg("Read .h5ad with hdf5r: ", n_var, " features x ", n_obs, " cells")
  obj
}


# ---------------------------------------------------------------------------
# Internal: CSV / TSV loader
# ---------------------------------------------------------------------------

#' @keywords internal
.load_st_delim <- function(file, coords, sep = ",", assay = "Spatial", ...) {
  counts_df <- utils::read.csv(file, sep = sep, row.names = 1,
                                check.names = FALSE, stringsAsFactors = FALSE)
  counts_mat <- Matrix::Matrix(as.matrix(counts_df), sparse = TRUE)

  if (is.null(coords)) {
    stop("'coords' is required when loading from CSV/TSV files.", call. = FALSE)
  }

  coords_df <- .parse_coords(coords)

  obj <- .load_st_from_matrix(
    counts = counts_mat,
    coords = coords_df,
    assay = assay,
    ...
  )

  .msg("Loaded delimited data from: ", file)
  obj
}


# ---------------------------------------------------------------------------
# Internal: Seurat RDS loader
# ---------------------------------------------------------------------------

#' @keywords internal
.load_st_seurat <- function(file, assay = "Spatial", ...) {
  obj <- readRDS(file)

  if (!methods::is(obj, "Seurat")) {
    stop("RDS file does not contain a Seurat object.", call. = FALSE)
  }

  # Old RDS + newer SeuratObject: upgrade FOV / schema before coordinate extract.
  obj <- .upgrade_seurat_object(obj, context = "load_st_data")

  # Set default assay if the requested assay exists
  if (assay %in% names(obj@assays)) {
    Seurat::DefaultAssay(obj) <- assay
  }

  # Try to extract coordinates from images if x/y not in metadata
  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    img_names <- Seurat::Images(obj)
    if (length(img_names) > 0) {
      tryCatch({
        coords <- Seurat::GetTissueCoordinates(obj, image = img_names[1])
        xy <- .coords_xy_from_df(coords)
        if (!is.null(xy)) {
          common <- intersect(colnames(obj), rownames(xy))
          if (length(common) > 0) {
            obj@meta.data[common, "x"] <- xy[common, "x"]
            obj@meta.data[common, "y"] <- xy[common, "y"]
          }
        }
      }, error = function(e) {
        .msg("Note: Could not extract spatial coordinates from RDS images.")
      })
    }
  }

  .msg("Loaded Seurat RDS from: ", file)
  obj
}


# ============================================================================
# QUALITY CONTROL AND FILTERING
# ============================================================================

#' Calculate Quality Control Metrics for Spatial Transcriptomics Data
#'
#' Calculates comprehensive quality control metrics including raw counts, feature counts,
#' mitochondrial percentage, and ribosomal percentage. Metrics are added to the object metadata.
#'
#' @param obj Seurat object with spatial transcriptomics data
#' @param min_counts Numeric. Minimum count threshold for downstream filtering. Default: 500
#' @param max_counts Numeric. Maximum count threshold for downstream filtering. Default: 50000
#' @param min_features Numeric. Minimum feature threshold. Default: 200
#' @param max_features Numeric. Maximum feature threshold. Default: 8000
#' @param max_mt_pct Numeric. Maximum mitochondrial percentage. Default: 20
#' @param mt_pattern Character. Regular expression pattern for mitochondrial genes.
#'   Default: "^MT-|^mt-"
#'
#' @return Seurat object with QC metrics added to metadata.
#'   A QC summary data frame is stored in \code{obj@misc$spaomni$qc_summary}.
#'
#' @details
#' The following metrics are calculated and added to metadata:
#' - nCount_Spatial: Total UMI counts per spot
#' - nFeature_Spatial: Number of unique genes per spot
#' - percent.mt: Percentage of mitochondrial gene expression
#' - percent.ribo: Percentage of ribosomal gene expression
#'
#' @examples
#' \dontrun{
#' # Load spatial transcriptomics data
#' st_obj <- load_st_data(file = "st_counts.h5ad")
#'
#' # Calculate QC metrics (returns Seurat object directly)
#' st_obj <- st_qc(st_obj, min_counts = 500, max_mt_pct = 20)
#'
#' # View QC summary
#' print(st_obj@misc$spaomni$qc_summary)
#' }
#'
#' @export
st_qc <- function(obj,
                  min_counts = 500,
                  max_counts = 50000,
                  min_features = 200,
                  max_features = 8000,
                  max_mt_pct = 20,
                  mt_pattern = "^MT-|^mt-") {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_qc")

  md_cols <- colnames(obj@meta.data)

  if (!("percent.mt" %in% md_cols)) {
    obj <- Seurat::PercentageFeatureSet(
      obj,
      pattern = mt_pattern,
      col.name = "percent.mt"
    )
  }

  if (!("percent.ribo" %in% colnames(obj@meta.data))) {
    ribo_genes <- grep("^RP[SL]\\d|^MRPL\\d|^MRPS\\d", rownames(obj), ignore.case = TRUE)
    if (length(ribo_genes) > 0) {
      obj <- Seurat::PercentageFeatureSet(
        obj,
        features = rownames(obj)[ribo_genes],
        col.name = "percent.ribo"
      )
    } else {
      obj@meta.data$percent.ribo <- 0
    }
  }

  if (!("nCount_Spatial" %in% colnames(obj@meta.data)) ||
      !("nFeature_Spatial" %in% colnames(obj@meta.data))) {
    if (is.null(Seurat::DefaultAssay(obj))) {
      Seurat::DefaultAssay(obj) <- "RNA"
    }
    # Sequencing depth has to be measured on observed UMIs; reading the active
    # assay would report SCT-corrected counts on an already-normalised object
    # and make every depth-based QC threshold meaningless.
    assay_data <- Seurat::GetAssayData(
      obj, assay = .raw_counts_assay(obj, context = "QC metrics"), layer = "counts")
    if (!("nCount_Spatial" %in% colnames(obj@meta.data))) {
      obj@meta.data$nCount_Spatial <- Matrix::colSums(assay_data)
    }
    if (!("nFeature_Spatial" %in% colnames(obj@meta.data))) {
      obj@meta.data$nFeature_Spatial <- Matrix::colSums(assay_data > 0)
    }
  }

  # Create filtering summary
  n_before <- ncol(obj)

  # Count spots that pass filters
  pass_filters <- (
    obj@meta.data$nCount_Spatial >= min_counts &
    obj@meta.data$nCount_Spatial <= max_counts &
    obj@meta.data$nFeature_Spatial >= min_features &
    obj@meta.data$nFeature_Spatial <= max_features &
    obj@meta.data$percent.mt <= max_mt_pct
  )

  summary_df <- data.frame(
    Metric = c(
      "Total Spots",
      "Min Count Threshold",
      "Max Count Threshold",
      "Min Features Threshold",
      "Max Features Threshold",
      "Max MT % Threshold",
      "Spots Passing All Filters",
      "Spots to Remove"
    ),
    Value = c(
      n_before,
      min_counts,
      max_counts,
      min_features,
      max_features,
      max_mt_pct,
      sum(pass_filters),
      n_before - sum(pass_filters)
    )
  )

  .msg("Calculated QC metrics for ", n_before, " spots")
  .msg("Spots passing all filters: ", sum(pass_filters), " / ", n_before)

  if (is.null(obj@misc$spaomni)) {
    obj@misc$spaomni <- list()
  }
  obj@misc$spaomni$qc_summary <- summary_df

  obj
}

#' Filter Spatial Transcriptomics Data Based on QC Metrics
#'
#' Filters spots based on quality control thresholds including UMI counts,
#' feature counts, and mitochondrial percentage.
#'
#' @param obj Seurat object with QC metrics (from st_qc)
#' @param min_counts Numeric. Minimum count threshold. Default: 500
#' @param max_counts Numeric. Maximum count threshold. Default: 50000
#' @param min_features Numeric. Minimum feature threshold. Default: 200
#' @param max_features Numeric. Maximum feature threshold. Default: 8000
#' @param max_mt_pct Numeric. Maximum mitochondrial percentage. Default: 20
#'
#' @return Filtered Seurat object with poor-quality spots removed
#'
#' @details
#' Spots are retained if they pass ALL of the following criteria:
#' - nCount_Spatial >= min_counts AND <= max_counts
#' - nFeature_Spatial >= min_features AND <= max_features
#' - percent.mt <= max_mt_pct
#'
#' @examples
#' \dontrun{
#' # Filter spatial data
#' st_obj_filtered <- st_filter(st_obj,
#'   min_counts = 500,
#'   max_counts = 50000,
#'   min_features = 200,
#'   max_mt_pct = 20
#' )
#' }
#'
#' @export
st_filter <- function(obj,
                      min_counts = 500,
                      max_counts = 50000,
                      min_features = 200,
                      max_features = 8000,
                      max_mt_pct = 20) {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_filter")

  n_before <- ncol(obj)

  # Apply filtering
  keep_cells <- (
    obj@meta.data$nCount_Spatial >= min_counts &
    obj@meta.data$nCount_Spatial <= max_counts &
    obj@meta.data$nFeature_Spatial >= min_features &
    obj@meta.data$nFeature_Spatial <= max_features &
    obj@meta.data$percent.mt <= max_mt_pct
  )

  obj_filtered <- obj[, keep_cells]
  n_after <- ncol(obj_filtered)
  n_removed <- n_before - n_after

  .msg("Filtered ", n_removed, " spots (", round(100 * n_removed / n_before, 1),
       "%) based on QC thresholds")
  .msg("Remaining spots: ", n_after, " / ", n_before)

  message("Filtering Summary:")
  message("  Total spots before: ", n_before)
  message("  Total spots after:  ", n_after)
  message("  Spots removed:      ", n_removed)
  message("  Retention rate:     ", round(100 * n_after / n_before, 1), "%")

  obj_filtered
}

# ============================================================================
# NORMALIZATION AND VARIABLE FEATURE SELECTION
# ============================================================================

#' Check SCTransform's corrected counts for depth inversion
#'
#' \code{SCTransform(do.correct.umi = TRUE)} replaces observed UMIs with the
#' model's expected counts at the median sequencing depth. sctransform documents
#' these as non-quantitative, and on panels with a wide depth range the
#' correction rounds many true zeros up to one in the shallowest cells -- far
#' enough that the depth/complexity relationship can invert, i.e. the cells with
#' the fewest reads report the most detected genes. That silently biases every
#' count- and data-layer consumer downstream, so it is measured here and
#' reported instead of being left for the user to discover.
#'
#' @param obj Seurat object carrying both the raw assay and an SCT assay.
#' @param counts_assay Name of the assay holding the observed counts.
#' @return \code{obj} with the audit stored in \code{@misc$sct_depth_audit}.
#' @keywords internal
.audit_sct_depth <- function(obj, counts_assay) {
  raw <- tryCatch(
    suppressWarnings(SeuratObject::GetAssayData(obj, assay = counts_assay, layer = "counts")),
    error = function(e) NULL)
  sct <- tryCatch(
    suppressWarnings(SeuratObject::GetAssayData(obj, assay = "SCT", layer = "counts")),
    error = function(e) NULL)
  if (is.null(raw) || is.null(sct) || nrow(raw) == 0L || nrow(sct) == 0L) {
    return(obj)
  }

  cells <- intersect(colnames(raw), colnames(sct))
  if (length(cells) < 10L) return(obj)
  depth    <- Matrix::colSums(raw[, cells, drop = FALSE])
  n_raw    <- Matrix::colSums(raw[, cells, drop = FALSE] > 0)
  n_sct    <- Matrix::colSums(sct[, cells, drop = FALSE] > 0)
  rho      <- suppressWarnings(stats::cor(depth, n_sct, method = "spearman"))

  audit <- list(
    spearman_depth_vs_sct_genes = unname(rho),
    spearman_depth_vs_raw_genes =
      unname(suppressWarnings(stats::cor(depth, n_raw, method = "spearman"))),
    median_genes_raw = stats::median(n_raw),
    median_genes_sct = stats::median(n_sct),
    n_genes_sct      = nrow(sct),
    do_correct_umi   = TRUE
  )
  obj@misc$sct_depth_audit <- audit

  if (is.finite(rho) && rho < -0.3) {
    q1 <- depth <= stats::quantile(depth, 0.2)
    warning(
      "st_normalize(method = 'SCT'): the corrected counts are depth-INVERTED on ",
      "this dataset (spearman(depth, detected genes) = ", round(rho, 3), "). ",
      "The shallowest 20% of cells report a median of ", stats::median(n_sct[q1]),
      " detected genes versus ", stats::median(n_raw[q1]), " observed. ",
      "This is a property of sctransform's correct_counts() on wide depth ranges, ",
      "not of the clustering: the Pearson residuals and hence the PCA are fine. ",
      "But do NOT run differential expression on the SCT assay here -- use ",
      "assay = '", counts_assay, "' (LogNormalize), which st_normalize() has ",
      "already populated. See obj@misc$sct_depth_audit.",
      call. = FALSE)
  }
  obj
}

#' Normalize Spatial Transcriptomics Data
#'
#' Normalizes count data using either SCTransform or LogNormalize methods.
#' For LogNormalize, automatically identifies highly variable genes.
#'
#' @param obj Seurat object with raw counts
#' @param method Character. Normalization method: "SCT" (default) or "LogNormalize"
#' @param scale_factor Numeric. Scale factor for normalization. Default: 10000
#' @param nfeatures Numeric. Number of highly variable genes to identify. Default: 3000
#' @param do_correct_umi Logical. Passed to \code{SCTransform()}. \code{TRUE}
#'   (default, Seurat's own setting) stores the model's corrected counts in the
#'   SCT \code{counts} layer; \code{FALSE} keeps the observed UMIs there, at the
#'   cost of the SCT \code{data} layer becoming \code{log1p(raw counts)} with no
#'   depth normalisation. Either way the PCA is built from the Pearson
#'   residuals, which are unaffected by this flag.
#' @param audit_sct_depth Logical. After SCT normalization, check whether the
#'   corrected counts are depth-inverted and warn if they are. Default TRUE.
#'   The result is stored in \code{obj@misc$sct_depth_audit}.
#'
#' @return Normalized Seurat object with highly variable features identified
#'
#' @details
#' - "SCT" (Seurat::SCTransform): Variance stabilizing transformation, recommended for
#'   spatial data. More robust to technical noise. Returns object with "SCT" assay.
#'
#' - "LogNormalize": Traditional log normalization. Divides by library size, multiplies by
#'   scale_factor, and applies log transformation. Returns object with "RNA" assay.
#'
#' @examples
#' \dontrun{
#' # Normalize using SCTransform (recommended)
#' st_obj <- st_normalize(st_obj, method = "SCT", nfeatures = 3000)
#'
#' # Or use traditional log normalization
#' st_obj <- st_normalize(st_obj, method = "LogNormalize", nfeatures = 2000)
#' }
#'
#' @export
st_normalize <- function(obj,
                         method = c("SCT", "LogNormalize"),
                         scale_factor = 10000,
                         nfeatures = 3000,
                         do_correct_umi = TRUE,
                         audit_sct_depth = TRUE) {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_normalize")

  method <- match.arg(method)

  if (method == "SCT") {
    # Normalise whichever assay holds the raw counts; hardcoding "Spatial"
    # breaks objects created with assay = "RNA"/"Xenium"/etc.
    counts_assay <- Seurat::DefaultAssay(obj)
    if (!counts_assay %in% names(obj@assays)) {
      counts_assay <- names(obj@assays)[1]
    }
    .msg("Normalizing assay '", counts_assay, "' with SCTransform...")

    # --- guard: meta.data column names that collide inside sctransform ------
    # Seurat hands the whole meta.data to sctransform::vst() as `cell_attr`.
    # vst() evaluates its per-gene model in a frame built from that data frame,
    # where the response vector is called `y`.  A meta.data column named `y`
    # therefore SHADOWS the expression vector, and the negative-binomial model
    # is fitted against that column instead of the counts.  The fit does not
    # error: it returns residuals whose variance is ~1e-8 and whose mean sits
    # at -sqrt(theta), i.e. a silently destroyed variance-stabilisation.
    #
    # This is not a corner case for spatial data -- storing coordinates as
    # `x`/`y` in meta.data is the near-universal convention, and it is what
    # SpaOmni's own loaders produce.  We therefore fit SCTransform on an object
    # carrying only the columns Seurat itself needs and restore the user's
    # meta.data afterwards.  See .sct_reserved_meta_names() for the full list.
    meta_keep <- obj@meta.data
    reserved  <- .sct_reserved_meta_names()
    clashing  <- intersect(colnames(meta_keep), reserved)
    if (length(clashing)) {
      .msg("Setting aside meta.data column(s) [", paste(clashing, collapse = ", "),
           "] for the duration of SCTransform(): these names collide with ",
           "sctransform's internal model frame. They are restored unchanged ",
           "afterwards.")
      obj@meta.data <- meta_keep[, setdiff(colnames(meta_keep), clashing), drop = FALSE]
    }

    # sctransform's negative-binomial fit emits one warning per gene-by-cell
    # evaluation ("non-integer x", plus a SeuratObject deprecation notice).
    # On a 5k-gene panel that is ~10^7 warnings, and merely collecting them
    # dominates the runtime of the whole step. Muffle those two known-benign
    # upstream messages; every other warning still surfaces.
    noisy <- c("non-integer x", "deprecated")
    obj <- withCallingHandlers(
      Seurat::SCTransform(
        obj,
        assay = counts_assay,
        new.assay.name = "SCT",
        do.correct.umi = do_correct_umi,
        verbose = getOption("SpaOmni.verbose", TRUE)
      ),
      warning = function(w) {
        msg <- conditionMessage(w)
        if (any(vapply(noisy, grepl, logical(1), x = msg, fixed = TRUE))) {
          invokeRestart("muffleWarning")
        }
      }
    )

    # Restore the columns we set aside (SCTransform added nCount_SCT /
    # nFeature_SCT, so merge rather than overwrite), and put them back in
    # their original positions so the meta.data looks untouched.
    if (length(clashing)) {
      obj@meta.data[, clashing] <- meta_keep[rownames(obj@meta.data), clashing, drop = FALSE]
      ord <- c(intersect(colnames(meta_keep), colnames(obj@meta.data)),
               setdiff(colnames(obj@meta.data), colnames(meta_keep)))
      obj@meta.data <- obj@meta.data[, ord, drop = FALSE]
    }

    # Belt and braces: whatever the cause, a model whose residuals carry no
    # variance is unusable, and the failure is silent -- RunPCA() on it returns
    # a flat spectrum rather than an error.  Check and refuse to continue.
    .check_sct_residuals(obj)

    # A depth-normalised expression layer on the RAW assay, so that there is
    # always a defensible target for differential expression.  SCT's data layer
    # is log1p of *corrected* counts; on panels with a wide depth range the
    # correction rounds many true zeros up to one in the shallowest cells (see
    # the audit below), which is exactly the kind of artefact a marker test
    # picks up.  NormalizeData here is cheap and purely additive.
    obj <- Seurat::NormalizeData(
      obj,
      assay = counts_assay,
      normalization.method = "LogNormalize",
      scale.factor = scale_factor,
      verbose = FALSE
    )

    Seurat::DefaultAssay(obj) <- "SCT"
    .msg("SCTransform completed; SCT assay is now the default.")

    if (isTRUE(audit_sct_depth) && isTRUE(do_correct_umi)) {
      obj <- .audit_sct_depth(obj, counts_assay = counts_assay)
    }
  } else if (method == "LogNormalize") {
    .msg("Normalizing with LogNormalize...")
    obj <- Seurat::NormalizeData(
      obj,
      normalization.method = "LogNormalize",
      scale.factor = scale_factor,
      verbose = getOption("SpaOmni.verbose", TRUE)
    )

    .msg("Identifying ", nfeatures, " highly variable genes...")
    obj <- Seurat::FindVariableFeatures(
      obj,
      selection.method = "vst",
      nfeatures = nfeatures,
      verbose = getOption("SpaOmni.verbose", TRUE)
    )
  }

  obj
}

#' Find Highly Variable Genes (HVG) in Spatial Transcriptomics Data
#'
#' Identifies genes with high biological variation across spots using the
#' specified method. Useful for dimensionality reduction and downstream analysis.
#'
#' @param obj Seurat object with normalized data
#' @param nfeatures Numeric. Number of HVGs to identify. Default: 3000
#' @param method Character. Selection method: "vst" (default), "dispersion", or "mean.var.plot"
#'
#' @return Seurat object with HVG information in VariableFeatures slot
#'
#' @details
#' Methods:
#' - "vst": Variance stabilizing transformation, recommended for most analyses
#' - "dispersion": Based on dispersion relative to mean expression
#' - "mean.var.plot": Mean-variance relationship visualization
#'
#' @examples
#' \dontrun{
#' # Find HVGs using variance stabilizing transformation
#' st_obj <- st_find_hvg(st_obj, nfeatures = 3000, method = "vst")
#' }
#'
#' @export
st_find_hvg <- function(obj,
                        nfeatures = 3000,
                        method = "vst") {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_find_hvg")

  .msg("Finding ", nfeatures, " highly variable genes with method: ", method)

  obj <- Seurat::FindVariableFeatures(
    obj,
    selection.method = method,
    nfeatures = nfeatures,
    verbose = getOption("SpaOmni.verbose", TRUE)
  )

  .msg("Identified ", nfeatures, " HVGs")

  obj
}

# ============================================================================
# DIFFERENTIAL EXPRESSION ANALYSIS
# ============================================================================

#' Differential Expression Analysis for Spatial Transcriptomics
#'
#' Identifies marker genes for each cluster or group using specified statistical test.
#' Wrapper around Seurat::FindAllMarkers with default parameters optimized for
#' spatial transcriptomics.
#'
#' @param obj Seurat object with clusters or grouping variable
#' @param group_by Character. Metadata column defining groups for comparison.
#'   Default: "seurat_clusters"
#' @param test_use Character. Statistical test: "wilcox" (default), "t", "negbinom", etc.
#' @param min_pct Numeric. Minimum percentage of cells expressing feature in either group.
#'   Default: 0.1
#' @param logfc_threshold Numeric. Minimum log2 fold change threshold. Default: 0.25
#' @param only_pos Logical. Only return positive markers. Default: FALSE
#'
#' @return Data frame with columns:
#'   - p_val: p-value
#'   - avg_logFC: Average log fold change
#'   - pct.1: Percentage expressing in cluster
#'   - pct.2: Percentage expressing in other clusters
#'   - p_val_adj: Adjusted p-value
#'   - cluster: Cluster/group identity
#'   - gene: Gene name
#'
#' @details
#' Uses Seurat::FindAllMarkers to identify marker genes for each cluster/group.
#' Multiple testing correction applied (Bonferroni by default).
#'
#' @examples
#' \dontrun{
#' # Find marker genes for each cluster
#' markers <- st_deg(st_obj, group_by = "seurat_clusters")
#'
#' # Find markers for specific condition
#' markers <- st_deg(st_obj, group_by = "condition", test_use = "t")
#' }
#'
#' @export
st_deg <- function(obj,
                   group_by = "seurat_clusters",
                   test_use = "wilcox",
                   min_pct = 0.1,
                   logfc_threshold = 0.25,
                   only_pos = FALSE) {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_deg")

  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("Grouping variable '", group_by, "' not found in metadata", call. = FALSE)
  }

  n_groups <- length(unique(obj@meta.data[[group_by]]))
  .msg("Finding DEG markers for ", n_groups, " groups using ", test_use, " test...")

  .warn_sct_de(obj, Seurat::DefaultAssay(obj), "st_deg")

  markers <- Seurat::FindAllMarkers(
    obj,
    assay = Seurat::DefaultAssay(obj),
    group.by = group_by,
    test.use = test_use,
    min.pct = min_pct,
    logfc.threshold = logfc_threshold,
    only.pos = only_pos,
    verbose = getOption("SpaOmni.verbose", TRUE)
  )

  .msg("Identified ", nrow(markers), " marker genes")

  markers
}
# ============================================================================
# DIMENSIONALITY REDUCTION
# ============================================================================

#' Dimensionality Reduction and Clustering Pipeline for Spatial Transcriptomics
#'
#' Comprehensive pipeline for dimensionality reduction (PCA, UMAP, t-SNE) and
#' clustering analysis. Performs all steps in sequence: PCA, UMAP, t-SNE,
#' nearest neighbors, and clustering.
#'
#' @param obj Seurat object with normalized and variable genes identified
#' @param npcs Numeric. Number of principal components to compute. Default: 50
#' @param dims Numeric vector. Dimensions to use for UMAP/clustering. Default: 1:30
#' @param resolution Numeric. Resolution parameter for clustering. Default: 0.8
#' @param algorithm Numeric. Clustering algorithm (1=Louvain, 2=Louvain-multilevel,
#'   3=SLM, 4=Leiden). Default: 1
#' @param n_neighbors Numeric. Number of neighbors for UMAP. Default: 30
#' @param seed Integer or NULL. Random seed for PCA/UMAP/t-SNE/clustering.
#'   Default: \code{getOption("SpaOmni.seed", 42)}. Leiden requires a seed
#'   greater than 0 (Seurat would otherwise warn and reset 0 to 1).
#' @param run_tsne Logical. Compute the t-SNE embedding (default \code{TRUE}).
#'   Both t-SNE and the clustering below are superlinear in cells; on a
#'   single-cell-resolution section with a published annotation they can be the
#'   bulk of the runtime of a call made only for the PCA/UMAP.
#' @param run_clustering Logical. Build the SNN graph and run
#'   \code{FindClusters()} (default \code{TRUE}). \code{FALSE} leaves
#'   \code{seurat_clusters} absent.
#'
#' @return Seurat object with PCA, UMAP, t-SNE reductions and clusters in metadata
#'
#' @details
#' Pipeline steps:
#' 1. Scale data
#' 2. Compute PCA
#' 3. Compute UMAP from PCA
#' 4. Compute t-SNE from PCA
#' 5. Find nearest neighbors
#' 6. Identify clusters at specified resolution
#'
#' @examples
#' \dontrun{
#' # Run full dimensionality reduction pipeline
#' st_obj <- st_dimred(st_obj, npcs = 50, dims = 1:30, resolution = 0.8)
#' }
#'
#' @export
st_dimred <- function(obj,
                      npcs = 50,
                      dims = 1:30,
                      resolution = 0.8,
                      algorithm = 1,
                      n_neighbors = 30,
                      seed = NULL,
                      run_tsne = TRUE,
                      run_clustering = TRUE) {
  .validate_seurat(obj)
  .safe_require("Seurat", "st_dimred")

  if (is.null(seed)) seed <- getOption("SpaOmni.seed", 42)
  .set_seed(seed)
  cluster_seed <- .cluster_random_seed(seed, algorithm = algorithm)

  # SCTransform already writes its Pearson residuals into `scale.data`; those
  # residuals ARE the variance-stabilised representation SCT exists to produce.
  # Calling ScaleData() on such an assay silently overwrites them with a
  # z-score of log1p(corrected counts), which (a) throws away the variance
  # stabilisation and (b) makes the PCA -- and therefore every niche, domain
  # and embedding downstream -- a function of SCTransform's `do.correct.umi`
  # setting rather than of the residuals.  Seurat's own SCT workflow goes
  # SCTransform -> RunPCA with no ScaleData in between, and so does this.
  if (.has_sct_residuals(obj)) {
    .msg("SCT assay detected: using SCTransform's Pearson residuals for PCA ",
         "(ScaleData skipped).")
  } else {
    .msg("Scaling data...")
    obj <- Seurat::ScaleData(
      obj,
      verbose = getOption("SpaOmni.verbose", TRUE)
    )
  }

  .msg("Computing PCA with ", npcs, " dimensions...")
  obj <- Seurat::RunPCA(
    obj,
    npcs = npcs,
    seed.use = seed,
    verbose = getOption("SpaOmni.verbose", TRUE)
  )

  .msg("Computing UMAP...")
  obj <- Seurat::RunUMAP(
    obj,
    reduction = "pca",
    dims = dims,
    n.neighbors = n_neighbors,
    seed.use = seed,
    verbose = getOption("SpaOmni.verbose", TRUE)
  )

  # Barnes-Hut t-SNE and Louvain clustering are both superlinear in cells and
  # are dead weight on a single-cell-resolution section that already carries a
  # published annotation: on ~2 x 10^5 cells they add about an hour and a
  # 10^5 x 10^5 SNN graph to a call made only for the PCA/UMAP. They stay on by
  # default; `run_tsne` / `run_clustering` let a caller skip what it will not use.
  if (run_tsne) {
    .msg("Computing t-SNE...")
    obj <- Seurat::RunTSNE(
      obj,
      reduction = "pca",
      dims = dims,
      seed.use = seed,
      verbose = getOption("SpaOmni.verbose", TRUE)
    )
  } else {
    .msg("Skipping t-SNE (run_tsne = FALSE)")
  }

  if (run_clustering) {
    .msg("Finding neighbors...")
    obj <- Seurat::FindNeighbors(
      obj,
      reduction = "pca",
      dims = dims,
      verbose = getOption("SpaOmni.verbose", TRUE)
    )

    .msg("Clustering at resolution ", resolution, "...")
    obj <- Seurat::FindClusters(
      obj,
      resolution = resolution,
      algorithm = algorithm,
      random.seed = cluster_seed,
      verbose = getOption("SpaOmni.verbose", TRUE)
    )

    n_clusters <- length(unique(obj@meta.data$seurat_clusters))
    .msg("Identified ", n_clusters, " clusters")
  } else {
    .msg("Skipping neighbour graph and clustering (run_clustering = FALSE)")
  }

  obj
}

# ============================================================================
# PLOTTING FUNCTIONS - QC METRICS
# ============================================================================

#' Plot Quality Control Metrics as Violin Plots
#'
#' Generates clean violin plots for QC metrics stored in Seurat metadata.
#'
#' @param obj Seurat object with QC metrics in metadata.
#' @param features Character vector. QC metrics to plot.
#' @param group_by Character or NULL. Metadata column for grouping.
#' @param drop_constant Logical. Drop metrics that are constant across all
#'   spots (default TRUE). Targeted panels carry no mitochondrial or ribosomal
#'   probes, so \code{percent.mt} / \code{percent.ribo} are identically zero and
#'   would otherwise render as an empty panel with a meaningless y axis.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A patchwork object.
#' @examples
#' \dontrun{
#' # Plot QC metrics as violin plots
#' p <- plot_st_qc_violin(st_qc_obj, save_path = file.path(out_dir, "plots", "st_qc_violin.png"))
#' print(p)
#' }
#'
#' @export
plot_st_qc_violin <- function(obj,
                              features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt"),
                              group_by = NULL,
                              drop_constant = TRUE,
                              save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("ggplot2", "patchwork"), "plot_st_qc_violin")

  valid_features <- features[features %in% colnames(obj@meta.data)]
  missing_features <- setdiff(features, valid_features)

  if (length(missing_features) > 0) {
    warning(
      "The following QC metrics are not available in obj@meta.data: ",
      paste(missing_features, collapse = ", "),
      ". Please run st_qc() first or check metric names.",
      call. = FALSE
    )
  }

  if (isTRUE(drop_constant) && length(valid_features) > 1L) {
    is_informative <- vapply(valid_features, function(feat) {
      v <- obj@meta.data[[feat]]
      length(unique(v[!is.na(v)])) > 1L
    }, logical(1))
    if (any(!is_informative)) {
      .msg("Dropping constant QC metric(s) from the plot: ",
           paste(valid_features[!is_informative], collapse = ", "))
    }
    if (any(is_informative)) valid_features <- valid_features[is_informative]
  }

  if (length(valid_features) == 0) {
    stop("No valid QC metrics found in obj@meta.data.", call. = FALSE)
  }

  if (!is.null(group_by) && !(group_by %in% colnames(obj@meta.data))) {
    stop("group_by column not found in obj@meta.data: ", group_by, call. = FALSE)
  }

  grp_levels <- NULL
  grp_cols <- NULL
  if (!is.null(group_by)) {
    grp_levels <- .display_levels(obj@meta.data[[group_by]])
    grp_levels <- grp_levels[!is.na(grp_levels)]
    grp_cols <- .group_colors(obj@meta.data[[group_by]])
  }
  n_grp <- if (is.null(grp_levels)) 1L else length(grp_levels)
  # Many groups side by side squeeze every violin to a sliver; above six,
  # stack the metrics vertically and give each panel the full width.
  stack <- n_grp > 6L
  grp_labels <- if (!is.null(grp_levels)) .wrap_axis_labels(grp_levels, width = 14) else NULL

  plots <- lapply(valid_features, function(feat) {
    if (is.null(group_by)) {
      data <- data.frame(
        group = factor("All spots"),
        value = obj@meta.data[[feat]]
      )
    } else {
      data <- data.frame(
        group = factor(as.character(obj@meta.data[[group_by]]),
                       levels = grp_levels),
        value = obj@meta.data[[feat]]
      )
    }

    data <- data[!is.na(data$value) & !is.na(data$group), , drop = FALSE]

    n_unique <- length(unique(data$value))

    p <- ggplot2::ggplot(
      data,
      ggplot2::aes(x = .data$group, y = .data$value)
    )

    if (n_unique <= 1) {
      p <- p +
        ggplot2::geom_point(
          color = spaomni_colors("primary"),
          size = 1.2,
          alpha = 0.8,
          position = ggplot2::position_jitter(width = 0.08, height = 0)
        )
    } else if (is.null(group_by)) {
      p <- p +
        ggplot2::geom_violin(
          fill = "#A9BCD9",
          color = "grey20",
          width = 0.9,
          linewidth = 0.4,
          trim = TRUE
        ) +
        ggplot2::geom_boxplot(
          width = 0.14,
          outlier.shape = NA,
          fill = "white",
          color = "grey20",
          linewidth = 0.35
        )
    } else {
      p <- p +
        ggplot2::geom_violin(
          ggplot2::aes(fill = .data$group),
          color = "grey25",
          width = 0.9,
          linewidth = 0.3,
          alpha = 0.9,
          trim = TRUE,
          scale = "width"
        ) +
        ggplot2::geom_boxplot(
          width = 0.14,
          outlier.shape = NA,
          fill = "white",
          color = "grey20",
          linewidth = 0.3
        ) +
        ggplot2::scale_fill_manual(values = grp_cols, guide = "none") +
        ggplot2::scale_x_discrete(labels = grp_labels)
    }

    p <- p +
      ggplot2::labs(
        # "nCount_Spatial" over a published panel is a variable name, not a
        # caption; .qc_metric_label() says what the number counts.
        title = .qc_metric_label(feat),
        x = NULL,
        # The panel title already names the metric; repeating it down the y axis
        # spends a column of the figure restating the heading above it.
        y = NULL
      ) +
      # UMI counts run into five figures, where an unseparated "50000" has to be
      # counted digit by digit.
      ggplot2::scale_y_continuous(labels = scales::label_comma()) +
      theme_spaomni() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold",
                                           size = .spaomni_opt("base_size")),
        legend.position = "none"
      )

    if (is.null(group_by)) {
      # One violin, one tick reading "All spots". Angling a lone category label
      # signals categories that have to be staggered to fit, of which there are
      # none.
      p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                              axis.ticks.x = ggplot2::element_blank())
    } else if (n_grp > 4L) {
      p <- p + ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1))
    }
    p
  })

  p_out <- patchwork::wrap_plots(
    plots,
    ncol = if (stack) 1L else length(valid_features)
  ) +
    patchwork::plot_annotation(
      title = "Quality control metrics",
      # How many observations the violins summarise is the first thing a reader
      # asks of a QC figure, and it is not recoverable from the panels.
      subtitle = sprintf("%s spots", format(ncol(obj), big.mark = ",")),
      theme = theme_spaomni()
    )

  n_feat <- length(valid_features)
  if (stack) {
    lab_in <- .text_width_in(grp_labels)
    width <- min(12, max(5.5, 0.34 * n_grp + 1.4))
    height <- n_feat * (2.6 + 0.6 * lab_in) + 0.9
  } else {
    panel_w <- if (is.null(group_by)) 2.3 else max(2.3, 0.42 * n_grp + 0.9)
    width <- panel_w * n_feat + 0.7
    height <- if (is.null(group_by)) 4.4 else 4.4 + 0.5 * .text_width_in(grp_labels)
  }
  p_out <- .save_plot_if_requested(p_out, save_path,
                                   width = width, height = height)

  p_out
}



#' Plot QC Scatter Plots
#'
#' Generates two QC scatter plots:
#' nCount_Spatial vs nFeature_Spatial and nCount_Spatial vs percent.mt.
#'
#' @param obj Seurat object with QC metrics in metadata.
#' @param x Character. Metadata variable for x-axis. Default: "nCount_Spatial".
#' @param y1 Character. First y-axis variable. Default: "nFeature_Spatial".
#' @param y2 Character. Second y-axis variable. Default: "percent.mt".
#' @param pt.size Numeric or NULL. Point size; \code{NULL} (default) scales it
#'   to the number of spots.
#' @param alpha Numeric. Point transparency. Default: 0.75.
#' @param drop_constant Logical. Skip panels whose y variable is constant
#'   (default TRUE) - e.g. \code{percent.mt} on a targeted gene panel.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A patchwork object. Each panel is annotated with the Pearson
#'   correlation coefficient, so the figure is self-contained in a manuscript.
#' @examples
#' \dontrun{
#' # Plot relationships between QC metrics
#' p <- plot_st_qc_scatter(st_qc_obj, save_path = file.path(out_dir, "plots", "st_qc_scatter.png"))
#' print(p)
#' }
#'
#' @export
plot_st_qc_scatter <- function(obj,
                               x = "nCount_Spatial",
                               y1 = "nFeature_Spatial",
                               y2 = "percent.mt",
                               pt.size = NULL,
                               alpha = 0.75,
                               drop_constant = TRUE,
                               save_path = NULL) {
  .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 0.6)
  .safe_require(c("ggplot2", "patchwork"), "plot_st_qc_scatter")

  needed_cols <- c(x, y1, y2)
  missing_cols <- setdiff(needed_cols, colnames(obj@meta.data))

  if (length(missing_cols) > 0) {
    stop(
      "Metadata columns not found: ",
      paste(missing_cols, collapse = ", "),
      ". Please run st_qc() first or check column names.",
      call. = FALSE
    )
  }

  data <- obj@meta.data[, needed_cols, drop = FALSE]

  panel <- function(yvar, colour) {
    df <- data[stats::complete.cases(data[, c(x, yvar)]), c(x, yvar), drop = FALSE]
    r <- suppressWarnings(stats::cor(df[[x]], df[[yvar]], method = "pearson"))
    lab <- if (is.finite(r)) sprintf("italic(r) == %.3f", r) else NULL

    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x]], y = .data[[yvar]])) +
      .maybe_rasterise(
        ggplot2::geom_point(color = colour, size = pt.size, alpha = alpha,
                            shape = 16, stroke = 0),
        nrow(df)
      ) +
      # Raw metadata names on both axes and in the title -- "nCount_Spatial vs
      # nFeature_Spatial" -- is the variable naming leaking onto the figure.
      ggplot2::labs(
        title = sprintf("%s vs %s", .qc_metric_label(x),
                        .lower_first(.qc_metric_label(yvar))),
        x = .qc_metric_label(x),
        y = .qc_metric_label(yvar)
      ) +
      # UMI counts reach five figures; without separators the reader counts
      # digits, and ggplot's fallback is scientific notation.
      ggplot2::scale_x_continuous(labels = scales::label_comma()) +
      ggplot2::scale_y_continuous(labels = scales::label_comma()) +
      theme_spaomni() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold",
                                           size = .spaomni_opt("base_size"))
      )

    if (!is.null(lab)) {
      p <- p + ggplot2::annotate(
        "text", x = -Inf, y = Inf, label = lab, parse = TRUE,
        hjust = -0.2, vjust = 1.5, size = 3.6, colour = "grey20"
      )
    }
    p
  }

  y_vars <- c(y1, y2)
  if (isTRUE(drop_constant)) {
    keep <- vapply(y_vars, function(v) {
      vals <- data[[v]]
      length(unique(vals[!is.na(vals)])) > 1L
    }, logical(1))
    if (any(!keep)) {
      .msg("Dropping constant QC panel(s): ",
           paste(y_vars[!keep], collapse = ", "))
    }
    if (any(keep)) y_vars <- y_vars[keep]
  }

  cols <- c(spaomni_colors("primary"), spaomni_colors("accent"))
  plots <- Map(panel, y_vars, cols[seq_along(y_vars)])

  if (length(plots) == 1L) {
    # The per-panel title distinguishes one panel from the next. With a single
    # panel it just stacks a second bold heading under the figure title, saying
    # what the two axis labels already say.
    plots[[1]] <- plots[[1]] + ggplot2::labs(title = NULL)
  }

  p_out <- patchwork::wrap_plots(plots, ncol = length(plots)) +
    patchwork::plot_annotation(
      title = if (length(plots) > 1L) "Relationships between QC metrics"
              else "Relationship between QC metrics",
      subtitle = sprintf("%s spots", format(ncol(obj), big.mark = ",")),
      theme = theme_spaomni()
    )

  # width tracks the number of surviving panels so a single-panel figure is not
  # stretched across a two-panel canvas
  p_out <- .save_plot_if_requested(p_out, save_path,
                                   width = 4.4 * length(plots) + 0.4,
                                   height = 4.9)

  p_out
}



# ============================================================================
# PLOTTING FUNCTIONS - FEATURE SELECTION AND DIMENSIONALITY
# ============================================================================

#' Plot Highly Variable Genes
#'
#' Uses Seurat native VariableFeaturePlot with optional labels.
#'
#' @param obj Seurat object with variable features identified.
#' @param top_n Number of top genes to label.
#' @param label Whether to label top variable genes.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#' @examples
#' \dontrun{
#' # Plot highly variable genes
#' p <- plot_st_hvg(st_norm, top_n = 20, label = TRUE,
#'                  save_path = file.path(out_dir, "plots", "st_hvg.png"))
#' print(p)
#' }
#'
#' @export
plot_st_hvg <- function(obj,
                        top_n = 20,
                        label = TRUE,
                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_hvg")

  if (length(Seurat::VariableFeatures(obj)) == 0) {
    stop("No variable features found. Run st_find_hvg() or normalization first.", call. = FALSE)
  }

  n_hvg <- length(Seurat::VariableFeatures(obj))
  # Seurat's black/red pair is the loudest colour combination in the package;
  # grey for the background genes and the RdBu red for the selected ones keep
  # the selected set visible without shouting.
  p <- Seurat::VariableFeaturePlot(obj, cols = c("grey70", "#B2182B"),
                                   pt.size = 0.7)
  # Seurat's axis titles are Title Case ("Residual Variance"); sentence case
  # matches every other SpaOmni axis.
  sentence <- function(s) {
    if (is.null(s) || !nzchar(s)) return(s)
    paste0(toupper(substring(s, 1, 1)), tolower(substring(s, 2)))
  }
  p <- p +
    ggplot2::labs(
      # Title Case belongs to a slide heading, not a figure caption.
      title = "Highly variable genes",
      subtitle = sprintf("%s selected of %s tested",
                         .count_label(n_hvg, "gene"),
                         format(nrow(obj), big.mark = ",")),
      x = sentence(p$labels$x),
      y = sentence(p$labels$y),
      colour = NULL
    ) +
    theme_spaomni() +
    # The two-entry key ("Variable count: 3000") sits above the panel instead
    # of taking a column of width beside it.
    ggplot2::theme(legend.position = "top",
                   legend.justification = "left",
                   legend.margin = ggplot2::margin(0, 0, 0, 0),
                   legend.box.spacing = grid::unit(2, "pt")) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 2.5, alpha = 1)))

  if (isTRUE(label) && top_n > 0) {
    top_genes <- head(Seurat::VariableFeatures(obj), top_n)
    # LabelPoints nudges every label by a fixed offset before repelling, and on
    # a log x axis that offset is enormous: all twenty labels were shoved into
    # the same empty corner, where repel could only stack them on top of one
    # another and draw a fan of leader lines back to a single cluster of points.
    # Repel from the point itself, with room to move and no cap on overlaps.
    p <- Seurat::LabelPoints(
      plot = p, points = top_genes, repel = TRUE,
      xnudge = 0, ynudge = 0,
      size = 3, box.padding = 0.45, point.padding = 0.2,
      min.segment.length = 0, max.overlaps = Inf,
      segment.color = "grey45", segment.size = 0.25, seed = 42,
      fontface = "italic"
    )
  }

  p <- .save_plot_if_requested(p, save_path, width = 6.4, height = 5.4)
  p
}



#' Discrete scatter of a 2-D embedding in the house style
#'
#' Shared by the ST UMAP / t-SNE / PCA plotters, the annotated UMAP and the
#' domain UMAP. Draws one point per observation (largest groups first so a rare
#' population is not buried), colours by name through the colour registry,
#' labels group centroids with a halo when asked, and returns the canvas that
#' fits a square panel plus the legend.
#'
#' @param obj Seurat object.
#' @param reduction Reduction name.
#' @param dims Two embedding columns.
#' @param group Vector of group labels, one per observation.
#' @param colors Named colour vector covering the levels of \code{group}.
#' @param pt.size Point size, or NULL for a count-based default.
#' @param base Base size for the count-based default.
#' @param label,label.size Draw centroid labels and their size.
#' @param legend_title Legend title.
#' @param axis_prefix Axis title prefix ("UMAP" -> "UMAP 1", "UMAP 2").
#' @param embedding Logical. Use \code{.theme_embedding()} (no tick labels);
#'   FALSE keeps the ticks (PCA, whose axes are scores).
#' @return List with \code{plot} and \code{canvas} (named width/height).
#' @keywords internal
#' @noRd
.st_embedding_plot <- function(obj, reduction, dims = c(1, 2), group, colors,
                               pt.size = NULL, base = 0.6,
                               label = FALSE, label.size = 3.5,
                               legend_title = NULL, axis_prefix = NULL,
                               embedding = TRUE, alpha = 0.9) {
  emb <- Seurat::Embeddings(obj, reduction = reduction)
  if (max(dims) > ncol(emb)) {
    stop("Reduction '", reduction, "' has only ", ncol(emb), " dimensions.",
         call. = FALSE)
  }
  df <- data.frame(x = emb[, dims[1]], y = emb[, dims[2]],
                   group = as.character(group), stringsAsFactors = FALSE)
  df <- df[!is.na(df$group) & is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  if (nrow(df) == 0L) stop("No observations to plot.", call. = FALSE)
  colors <- colors[names(colors) %in% unique(df$group)]
  df$group <- factor(df$group, levels = names(colors))
  ord <- order(match(df$group, names(sort(table(df$group), decreasing = TRUE))))
  df <- df[ord, , drop = FALSE]

  pt.size <- if (is.null(pt.size)) {
    # Half the mean spacing of the points tiling the panel: clusters on an
    # embedding are far denser than the bounding box, so a full-spacing dot
    # would merge them into blocks, while the count-only rule left 30k-spot
    # embeddings as faint dust.
    max(0.12, min(1.6, 0.5 * .auto_pt_size_xy(df$x, df$y, width_in = 4.6)))
  } else {
    .resolve_pt_size(pt.size, nrow(df), base = base)
  }
  if (is.null(axis_prefix)) axis_prefix <- toupper(reduction)
  n_lv <- length(colors)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                        colour = .data$group)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = alpha, shape = 16, stroke = 0),
      nrow(df)
    ) +
    ggplot2::scale_colour_manual(values = colors, drop = FALSE,
                                 name = legend_title) +
    ggplot2::guides(colour = .discrete_legend(n_lv)) +
    ggplot2::labs(x = paste(axis_prefix, dims[1]),
                  y = paste(axis_prefix, dims[2])) +
    (if (isTRUE(embedding)) .theme_embedding() else .theme_st_classic()) +
    # Embedding axes share one unit; a square panel keeps clusters from being
    # stretched by whatever canvas the caller saves to.
    ggplot2::theme(aspect.ratio = 1)

  if (isTRUE(label)) {
    p <- .add_group_labels(p, df, "x", "y", "group", size = label.size)
  }
  list(plot = p,
       canvas = .embedding_canvas(names(colors), title = legend_title))
}


#' Plot PCA
#'
#' Uses Seurat native DimPlot for PCA visualization with SpaOmni default
#' or user-defined discrete colors.
#'
#' @param obj Seurat object with PCA computed.
#' @param dims Numeric vector of length 2.
#' @param group_by Metadata column for coloring.
#' @param pt.size Point size.
#' @param colors Character vector of colors. If NULL, uses the SpaOmni default palette.
#'   Can be unnamed or named by group levels.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#' @examples
#' \dontrun{
#' # Plot PCA embedding colored by clusters
#' p <- plot_st_pca(st_processed, dims = c(1, 2), group_by = "seurat_clusters",
#'                  save_path = file.path(out_dir, "plots", "st_pca.png"))
#' print(p)
#' }
#'
#' @export
plot_st_pca <- function(obj,
                        dims = c(1, 2),
                        group_by = "seurat_clusters",
                        pt.size = NULL,
                        colors = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_pca")

  if (!("pca" %in% names(obj@reductions))) {
    stop("PCA not found. Run dimensional reduction first.", call. = FALSE)
  }

  if (length(dims) != 2) {
    stop("dims must be a numeric vector of length 2.", call. = FALSE)
  }

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  res <- .st_embedding_plot(obj, "pca", dims = dims,
                            group = obj@meta.data[[group_by]],
                            colors = colors, pt.size = pt.size, base = 0.7,
                            legend_title = .pretty_label(group_by),
                            axis_prefix = "PC", embedding = FALSE)
  p <- res$plot +
    ggplot2::labs(
      title = paste0("PC", dims[1], " vs PC", dims[2]),
      subtitle = sprintf("%s coloured by %s",
                         .count_label(ncol(obj), .obs_unit(obj)),
                         .lower_first(.pretty_label(group_by)))
    )

  p <- .save_plot_if_requested(p, save_path, width = res$canvas[["width"]] + 0.3,
                               height = res$canvas[["height"]])
  p
}



#' Plot PCA Elbow Plot
#'
#' Uses Seurat native ElbowPlot.
#'
#' @param obj Seurat object with PCA computed.
#' @param ndims Number of dimensions to show.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#' @examples
#' \dontrun{
#' # Plot PCA elbow plot
#' p <- plot_st_elbow(st_processed, ndims = 30,
#'                    save_path = file.path(out_dir, "plots", "st_elbow.png"))
#' print(p)
#' }
#'
#' @export
plot_st_elbow <- function(obj,
                          ndims = 50,
                          save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_elbow")

  if (!("pca" %in% names(obj@reductions))) {
    stop("PCA not found. Run dimensional reduction first.", call. = FALSE)
  }

  sdev <- Seurat::Stdev(obj, reduction = "pca")
  if (!length(sdev)) {
    stop("The 'pca' reduction stores no standard deviations, so there is ",
         "nothing to plot. Re-run the PCA.", call. = FALSE)
  }
  # ElbowPlot() draws the standard deviation, which is the square root of the
  # variance -- the figure was headed "variance explained" over an axis of
  # something else. Draw the quantity the title promises, on the same
  # percentage scale plot_st_pca() puts on its axis labels.
  pct <- 100 * sdev^2 / sum(sdev^2)
  ndims <- min(ndims, length(sdev))
  df <- data.frame(pc = seq_len(ndims), pct = pct[seq_len(ndims)])

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pc, y = .data$pct)) +
    ggplot2::geom_line(colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_point(size = 2, shape = 21, fill = spaomni_colors("primary"),
                        colour = "white", stroke = 0.4) +
    ggplot2::labs(
      title = "Variance explained per principal component",
      subtitle = sprintf("First %d of %d components, carrying %.1f%% of the total variance",
                         ndims, length(sdev), sum(df$pct)),
      x = "Principal component",
      y = "Variance explained (%)"
    ) +
    # ElbowPlot's default breaks step by 10, which leaves the reader
    # interpolating to read the elbow off the axis. Drop the 0 tick: there is
    # no PC 0, and the axis expansion is the only reason it appears.
    ggplot2::scale_x_continuous(
      breaks = function(l) Filter(function(b) b >= 1, .integer_breaks(n = 6)(l))) +
    theme_spaomni()

  p <- .save_plot_if_requested(p, save_path, width = 6.2, height = 4.6)
  return(p)
}


#' Plot UMAP Embedding
#'
#' Uses Seurat native DimPlot for UMAP visualization with SpaOmni default
#' or user-defined discrete colors.
#'
#' @param obj Seurat object with UMAP computed.
#' @param group_by Metadata column for coloring.
#' @param pt.size Point size.
#' @param label Whether to label clusters.
#' @param label.size Label size.
#' @param colors Character vector of colors. If NULL, uses the SpaOmni default palette.
#'   Can be unnamed or named by group levels.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#' @examples
#' \dontrun{
#' # Plot UMAP embedding colored by clusters
#' p <- plot_st_umap(st_processed, group_by = "seurat_clusters", label = TRUE,
#'                   save_path = file.path(out_dir, "plots", "st_umap.png"))
#' print(p)
#' }
#'
#' @export
plot_st_umap <- function(obj,
                         group_by = "seurat_clusters",
                         pt.size = NULL,
                         label = TRUE,
                         label.size = 4,
                         colors = NULL,
                         save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_umap")

  if (!("umap" %in% names(obj@reductions))) {
    stop("UMAP not found. Run dimensional reduction first.", call. = FALSE)
  }

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  res <- .st_embedding_plot(obj, "umap", group = obj@meta.data[[group_by]],
                            colors = colors, pt.size = pt.size,
                            label = label, label.size = label.size,
                            legend_title = .pretty_label(group_by),
                            axis_prefix = "UMAP")
  # The embedding's own title is the column name; naming the embedding and the
  # grouping separately keeps the raw column out of the legend heading too.
  p <- res$plot +
    ggplot2::labs(title = sprintf("UMAP, coloured by %s",
                                  .lower_first(.pretty_label(group_by))),
                  subtitle = .count_label(sum(!is.na(obj@meta.data[[group_by]])),
                                          .obs_unit(obj)))

  p <- .save_plot_if_requested(p, save_path, width = res$canvas[["width"]],
                               height = res$canvas[["height"]])
  p
}



#' Plot t-SNE Embedding
#'
#' Uses Seurat native DimPlot for t-SNE visualization with SpaOmni default
#' or user-defined discrete colors.
#'
#' @param obj Seurat object with t-SNE computed.
#' @param group_by Metadata column for coloring.
#' @param pt.size Point size.
#' @param label Whether to label clusters.
#' @param label.size Label size.
#' @param colors Character vector of colors. If NULL, uses the SpaOmni default palette.
#'   Can be unnamed or named by group levels.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#' @examples
#' \dontrun{
#' # Plot t-SNE embedding colored by clusters
#' p <- plot_st_tsne(st_processed, group_by = "seurat_clusters", label = TRUE,
#'                   save_path = file.path(out_dir, "plots", "st_tsne.png"))
#' print(p)
#' }
#'
#' @export
plot_st_tsne <- function(obj,
                         group_by = "seurat_clusters",
                         pt.size = NULL,
                         label = TRUE,
                         label.size = 4,
                         colors = NULL,
                         save_path = NULL) {
  .validate_seurat(obj)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_tsne")

  if (!("tsne" %in% names(obj@reductions))) {
    stop("t-SNE not found. Run dimensional reduction first.", call. = FALSE)
  }

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  res <- .st_embedding_plot(obj, "tsne", group = obj@meta.data[[group_by]],
                            colors = colors, pt.size = pt.size,
                            label = label, label.size = label.size,
                            legend_title = .pretty_label(group_by),
                            axis_prefix = "t-SNE")
  p <- res$plot +
    ggplot2::labs(title = sprintf("t-SNE, coloured by %s",
                                  .lower_first(.pretty_label(group_by))),
                  subtitle = .count_label(sum(!is.na(obj@meta.data[[group_by]])),
                                          .obs_unit(obj)))

  p <- .save_plot_if_requested(p, save_path, width = res$canvas[["width"]],
                               height = res$canvas[["height"]])
  p
}



# ============================================================================
# PLOTTING FUNCTIONS - SPATIAL VISUALIZATIONS
# ============================================================================

#' Canvas for a SpatialDimPlot() (tissue image) figure
#'
#' Sized from the section's coordinates like every coordinate-based map, so
#' the image-backed branch does not fall back to the save helper's fixed 8 x 6.
#' @param obj Seurat object.
#' @param labels Legend labels (character(0) for a continuous legend).
#' @param title Legend title.
#' @return Named numeric c(width, height).
#' @keywords internal
#' @noRd
.st_image_canvas <- function(obj, labels = character(0), title = NULL) {
  leg_in <- if (length(labels)) {
    .legend_width_in(labels, ncol = .legend_ncol(length(labels)), title = title)
  } else {
    1.2
  }
  xy <- tryCatch(.get_spatial_coords(obj), error = function(e) NULL)
  if (is.null(xy) || !all(c("x", "y") %in% colnames(xy))) {
    return(c(width = 5.2 + leg_in + 0.35, height = 6))
  }
  .spatial_canvas(xy$x, xy$y, legend_in = leg_in)
}


#' Plot Spatial Distribution of Clusters
#'
#' Uses Seurat SpatialDimPlot with SpaOmni default or user-defined discrete colors
#' when spatial images are available. Falls back to x/y coordinate scatter plot
#' when only coordinates are available.
#'
#' @param obj Seurat object.
#' @param group_by Metadata column for coloring.
#' @param pt.size Point size for coordinate fallback or point size factor for SpatialDimPlot.
#' @param alpha Point transparency for coordinate fallback.
#' @param label Whether to label clusters when using SpatialDimPlot.
#' @param label.size Label size when using SpatialDimPlot.
#' @param colors Character vector of colors. If NULL, uses the SpaOmni default palette.
#'   Can be unnamed or named by group levels.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 or patchwork object.
#' @examples
#' \dontrun{
#' # Plot spatial distribution of clusters
#' p <- plot_st_spatial_cluster(
#'   st_processed,
#'   group_by  = "seurat_clusters",
#'   save_path = file.path(out_dir, "plots", "st_spatial_cluster.png")
#' )
#' print(p)
#' }
#'
#' @export
plot_st_spatial_cluster <- function(obj,
                                    group_by = "seurat_clusters",
                                    pt.size = NULL,
                                    alpha = 0.9,
                                    label = FALSE,
                                    label.size = 3,
                                    colors = NULL,
                                    save_path = NULL) {
  .validate_seurat(obj)
  # SpatialDimPlot() needs a number; the coordinate branch below is better off
  # with the caller's NULL, which lets the helper size the dots from the
  # section's extent rather than from the spot count alone.
  spot_size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)
  .safe_require(c("Seurat", "ggplot2"), "plot_st_spatial_cluster")

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  if (length(Seurat::Images(obj)) > 0) {
    p <- tryCatch(
      {
        Seurat::SpatialDimPlot(
          obj,
          group.by = group_by,
          label = label,
          label.size = label.size,
          pt.size.factor = spot_size,
          cols = colors
        ) +
          # "Spatial Distribution - seurat_clusters" printed the name of a
          # metadata field at the top of a publication figure; .pretty_label()
          # gives the same thing as English, matching the coordinate branch
          # below and the SP counterpart.
          ggplot2::labs(title = sprintf("%s in situ", .pretty_label(group_by)))
      },
      error = function(e) {
        NULL
      }
    )

    if (!is.null(p)) {
      cv <- .st_image_canvas(obj, names(colors), .pretty_label(group_by))
      p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                                   height = cv[["height"]])
      return(p)
    }
  }

  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    stop(
      "No Seurat spatial image found and x/y coordinates are missing from metadata.",
      call. = FALSE
    )
  }

  # Hand-rolled, this branch printed the raw column name as both the title and
  # the legend heading, sized the dots from a fixed number rather than the
  # section's extent, and left the levels in whatever order the factor came in.
  # The shared helper is what every other in-situ panel in the package uses, so
  # route through it and the ST and SP sections look like one figure set.
  .plot_xy_discrete_st_style(
    obj = obj,
    group_by = group_by,
    title = NULL,
    pt.size = pt.size,
    alpha = alpha,
    colors = colors,
    label = label,
    label.size = label.size,
    save_path = save_path
  )
}
