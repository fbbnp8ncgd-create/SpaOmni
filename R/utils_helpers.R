#' SpaOmni Helper and Utility Functions
#'
#' @description
#' Internal helper functions shared across SpaOmni ST and SP modules, including
#' package startup hooks, Seurat validation, spatial coordinates, expression
#' extraction, and assay-adaptive spatial proteomics utilities.
#'
#' @name utils_helpers
#' @keywords internal
NULL

#' SpaOmni: Integrated Spatial Transcriptomics and Spatial Proteomics Analysis
#'
#' @description
#' A comprehensive R package for spatial transcriptomics (ST) and spatial
#' proteomics (SP) multi-omics analysis. Supports preprocessing, annotation,
#' spatial domain identification, niche analysis, spatial communication,
#' pseudotime analysis, co-expression, enrichment, CNV inference, and
#' ST+SP multi-omics integration with niche validation.
#'
#' @keywords internal
"_PACKAGE"

.onLoad <- function(libname, pkgname) {
  op <- options()
  op.spaomni <- list(
    SpaOmni.verbose = TRUE,
    SpaOmni.seed = 42,
    SpaOmni.ncores = 1
  )
  toset <- !(names(op.spaomni) %in% names(op))
  if (any(toset)) options(op.spaomni[toset])
  invisible()
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "=== SpaOmni v", utils::packageVersion("SpaOmni"), " ===\n",
    "Integrated Spatial Transcriptomics & Proteomics Analysis\n",
    "Type ?SpaOmni for help. Report issues at:\n",
    "https://github.com/fbbnp8ncgd-create/SpaOmni/issues"
  )
}

#' Bioconductor packages referenced by SpaOmni's optional features
#' @keywords internal
.SPAOMNI_BIOC_PKGS <- c(
  "clusterProfiler", "enrichplot", "DOSE", "ReactomePA", "org.Hs.eg.db",
  "org.Mm.eg.db", "GSVA", "SingleR", "celldex", "SingleCellExperiment",
  "SpatialExperiment", "SummarizedExperiment", "scran", "scater", "infercnv",
  "ComplexHeatmap", "BayesSpace", "slingshot", "monocle3", "fgsea",
  "AnnotationDbi", "SPOTlight"
)

#' GitHub-only packages referenced by SpaOmni's optional features
#' @keywords internal
.SPAOMNI_GITHUB_PKGS <- c(
  CellChat       = "jinworks/CellChat",
  copykat        = "navinlabcode/copykat",
  hdWGCNA        = "smorabit/hdWGCNA",
  spacexr        = "dmcable/spacexr",
  MuSiC          = "xuranw/MuSiC",
  ggradar        = "ricardo-bion/ggradar",
  SeuratDisk     = "mojaveazure/seurat-disk",
  lisi           = "immunogenomics/LISI",
  chorddiag      = "mattflor/chorddiag"
)

#' Check that one or more packages are available
#'
#' Accepts a character vector; every element is checked (a single
#' \code{requireNamespace()} call silently ignores all but the first name).
#'
#' @param pkg Character vector of package names.
#' @param fn Character. Function name requesting the package.
#' @return TRUE if all are available, error otherwise.
#' @keywords internal
.check_package <- function(pkg, fn = NULL) {
  pkg <- unique(as.character(pkg))
  missing <- pkg[!vapply(pkg, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0L) {
    return(TRUE)
  }

  hint <- function(p) {
    if (p %in% names(.SPAOMNI_GITHUB_PKGS)) {
      paste0("  ", p, ": remotes::install_github('",
             .SPAOMNI_GITHUB_PKGS[[p]], "')")
    } else if (p %in% .SPAOMNI_BIOC_PKGS) {
      paste0("  ", p, ": BiocManager::install('", p, "')")
    } else {
      paste0("  ", p, ": install.packages('", p, "')")
    }
  }

  msg <- paste0(
    "Package", if (length(missing) > 1L) "s" else "", " ",
    paste0("'", missing, "'", collapse = ", "), " ",
    if (length(missing) > 1L) "are" else "is", " required",
    if (!is.null(fn)) paste0(" for '", fn, "'") else "",
    " but not installed.\nInstall with:\n",
    paste(vapply(missing, hint, character(1)), collapse = "\n")
  )
  stop(msg, call. = FALSE)
}

#' Print verbose message
#'
#' Accepts an optional leading severity tag (\code{"info"}, \code{"warn"} or
#' \code{"error"}); it is rendered as a prefix instead of being pasted into the
#' message body.
#'
#' @param ... Messages to print.
#' @keywords internal
.msg <- function(...) {
  if (!isTRUE(getOption("SpaOmni.verbose"))) {
    return(invisible(NULL))
  }
  parts <- list(...)
  prefix <- "[SpaOmni] "
  if (length(parts) > 1L && is.character(parts[[1L]]) &&
      length(parts[[1L]]) == 1L &&
      parts[[1L]] %in% c("info", "warn", "error")) {
    prefix <- switch(parts[[1L]],
      info  = "[SpaOmni] ",
      warn  = "[SpaOmni][warning] ",
      error = "[SpaOmni][error] "
    )
    parts <- parts[-1L]
  }
  message(prefix, paste0(unlist(lapply(parts, as.character)), collapse = ""))
}

#' Set random seed
#' @keywords internal
.set_seed <- function(seed = NULL) {
  if (is.null(seed)) seed <- getOption("SpaOmni.seed", 42)
  set.seed(seed)
}

#' Does the active assay already hold SCTransform's Pearson residuals?
#'
#' Used to decide whether \code{ScaleData()} may be called. An \code{SCTAssay}
#' whose \code{scale.data} layer is populated carries the residuals produced by
#' \code{SCTransform()}; re-scaling it destroys them.
#'
#' @param obj Seurat object.
#' @param assay Assay to inspect. \code{NULL} uses the default assay.
#' @return \code{TRUE} when \code{scale.data} holds SCT residuals.
#' @keywords internal
.has_sct_residuals <- function(obj, assay = NULL) {
  if (is.null(assay)) assay <- Seurat::DefaultAssay(obj)
  if (!assay %in% names(obj@assays)) return(FALSE)
  if (!inherits(obj@assays[[assay]], "SCTAssay")) return(FALSE)
  sd <- tryCatch(
    suppressWarnings(SeuratObject::GetAssayData(obj, assay = assay, layer = "scale.data")),
    error = function(e) NULL)
  !is.null(sd) && nrow(sd) > 0L && ncol(sd) > 0L
}

#' meta.data column names that are unsafe during SCTransform()
#'
#' Seurat passes the whole \code{meta.data} to \code{sctransform::vst()} as
#' \code{cell_attr}. \code{vst()} fits each gene with the response vector bound
#' to the name \code{y} in a frame derived from that data frame, so a
#' \code{meta.data} column called \code{y} shadows the expression vector and the
#' negative-binomial model is fitted against the metadata column instead. The
#' call does not fail; it returns residuals with ~zero variance, which
#' \code{RunPCA()} then happily turns into a flat, meaningless embedding.
#'
#' Storing coordinates as \code{x}/\code{y} is the standard convention for
#' spatial data, so this collision is the rule rather than the exception here.
#' \code{st_normalize()} sets these columns aside across the \code{SCTransform()}
#' call and restores them afterwards.
#'
#' @return Character vector of reserved names.
#' @keywords internal
.sct_reserved_meta_names <- function() {
  c("y", "umi", "log_umi", "gene", "log_gene",
    "umi_per_gene", "log_umi_per_gene", "cells_step1")
}

#' Refuse to return an SCT assay whose residuals carry no variance
#'
#' A degenerate \code{SCTransform()} fit is silent: downstream code sees a
#' populated \code{scale.data} and a complete \code{SCTModel}, and only the
#' flatness of the PCA spectrum betrays it. This check turns that into an error
#' at the point where it is still diagnosable.
#'
#' @param obj Seurat object with an \code{SCT} assay.
#' @param min_median_var Minimum acceptable median residual variance.
#' @return \code{obj}, invisibly, when the fit is usable.
#' @keywords internal
.check_sct_residuals <- function(obj, min_median_var = 1e-3) {
  models <- tryCatch(slot(obj[["SCT"]], "SCTModel.list"), error = function(e) NULL)
  if (!length(models)) return(invisible(obj))
  v <- unlist(lapply(models, function(m) {
    fa <- tryCatch(slot(m, "feature.attributes"), error = function(e) NULL)
    if (is.null(fa) || is.null(fa$residual_variance)) NULL
    else stats::median(fa$residual_variance, na.rm = TRUE)
  }))
  if (!length(v) || all(is.na(v))) return(invisible(obj))
  if (min(v, na.rm = TRUE) < min_median_var) {
    stop("SCTransform() returned a degenerate model: the median residual ",
         "variance is ", signif(min(v, na.rm = TRUE), 3), ", which is ",
         "indistinguishable from zero (a healthy fit gives ~1). The Pearson ",
         "residuals, and therefore any PCA computed from them, carry no ",
         "signal.\n  The usual cause is a meta.data column whose name collides ",
         "with sctransform's internal model frame -- most often 'y' from ",
         "spatial coordinates. st_normalize() guards against the names in ",
         ".sct_reserved_meta_names(); if you called Seurat::SCTransform() ",
         "directly, remove or rename those columns first.",
         call. = FALSE)
  }
  invisible(obj)
}

#' Assay holding uncorrected raw counts
#'
#' \code{SCTransform()}'s \code{counts} layer does not hold raw counts: it holds
#' \emph{corrected} counts, i.e. the model's expected counts at the median
#' sequencing depth. sctransform's own documentation states these are not a
#' quantitative count matrix, and on data with a wide depth range the correction
#' inverts depth -- the shallowest cells come out with the most detected genes
#' (see \code{\link{st_normalize}}). Every count-based model (RCTD, MuSiC,
#' BayesSpace, SpaGCN, monocle3, RNA velocity) must therefore be fed the
#' original assay rather than whatever \code{DefaultAssay()} happens to point at
#' after \code{st_normalize(method = "SCT")}.
#'
#' @param obj Seurat object.
#' @param assay Character or NULL. An explicit assay always wins; \code{NULL}
#'   searches for the first non-SCT assay carrying a non-empty counts layer.
#' @param context Character. Name of the calling function, used in messages.
#'
#' @return Name of the assay to read raw counts from.
#' @keywords internal
.raw_counts_assay <- function(obj, assay = NULL, context = "this step") {
  has_counts <- function(a) {
    m <- tryCatch(
      suppressWarnings(SeuratObject::GetAssayData(obj, assay = a, layer = "counts")),
      error = function(e) NULL)
    !is.null(m) && nrow(m) > 0L && ncol(m) > 0L
  }

  if (!is.null(assay)) {
    if (!assay %in% names(obj@assays)) {
      stop("Assay '", assay, "' not found in object.", call. = FALSE)
    }
    return(assay)
  }

  active <- Seurat::DefaultAssay(obj)
  candidates <- unique(c("Spatial", "RNA", "Xenium", names(obj@assays)))
  candidates <- candidates[candidates %in% names(obj@assays)]
  raw <- candidates[!vapply(candidates, function(a) inherits(obj@assays[[a]], "SCTAssay"),
                            logical(1))]
  for (a in raw) {
    if (has_counts(a)) {
      if (!identical(a, active)) {
        .msg(context, ": reading raw counts from assay '", a, "' rather than the ",
             "active assay '", active, "' (SCT counts are model-corrected, not raw).")
      }
      return(a)
    }
  }

  # No uncorrected assay survived -- fall back, but say so loudly: the numbers
  # coming out of a count model fed corrected counts are not trustworthy.
  if (has_counts(active)) {
    if (inherits(obj@assays[[active]], "SCTAssay")) {
      warning(context, ": no raw-count assay found; falling back to the ",
              "SCT-corrected counts in assay '", active, "'. SCT 'counts' are ",
              "the model's expected counts at median depth, not observed UMIs, ",
              "so count-based results from this call may be biased. Keep the ",
              "original counts assay in the object to avoid this.",
              call. = FALSE)
    }
    return(active)
  }
  stop(context, " requires a raw 'counts' layer, which is empty or missing.",
       call. = FALSE)
}

#' Warn when differential expression is about to run on depth-inverted SCT data
#'
#' Seurat's marker tests read the \code{data} layer, which for an SCT assay is
#' \code{log1p} of the model's corrected counts. When
#' \code{\link{st_normalize}}'s audit has flagged those corrected counts as
#' depth-inverted, a marker test on that assay is measuring the correction as
#' much as the biology, so the user is told once, at the point of use.
#'
#' @param obj Seurat object.
#' @param assay Assay the test is about to run on.
#' @param context Calling function name, used in the message.
#' @return Invisibly \code{NULL}; called for the warning.
#' @keywords internal
.warn_sct_de <- function(obj, assay, context) {
  if (is.null(assay)) assay <- Seurat::DefaultAssay(obj)
  if (!assay %in% names(obj@assays)) return(invisible(NULL))
  if (!inherits(obj@assays[[assay]], "SCTAssay")) return(invisible(NULL))
  audit <- obj@misc$sct_depth_audit
  rho <- if (is.list(audit)) audit$spearman_depth_vs_sct_genes else NULL
  if (is.null(rho) || !is.finite(rho) || rho >= -0.3) return(invisible(NULL))
  raw <- setdiff(names(obj@assays), assay)
  warning(
    context, ": running differential expression on assay '", assay, "', whose ",
    "corrected counts this object's audit flagged as depth-inverted ",
    "(spearman = ", round(rho, 3), "). Markers from this call may reflect ",
    "sequencing depth rather than biology.",
    if (length(raw)) paste0(" Prefer assay = '", raw[1], "' (LogNormalize).") else "",
    " See obj@misc$sct_depth_audit.",
    call. = FALSE)
  invisible(NULL)
}

#' Is truncated SVD worth using for this PCA?
#'
#' Seurat's \code{RunPCA()} computes a truncated decomposition with irlba, which
#' warns "You're computing too large a percentage of total singular values, use
#' a standard svd instead" once the requested number of components approaches
#' half the smaller matrix dimension. On a 16-marker antibody panel that is
#' unavoidable -- any useful number of components is most of them -- and the
#' warning is right: there is nothing left to truncate, so the iterative solver
#' is doing more work than the exact one for an approximate answer. Ask for the
#' exact decomposition in that regime instead.
#'
#' @param npcs Number of components requested.
#' @param n_features Number of features entering the PCA.
#' @param n_obs Number of observations (columns) entering the PCA.
#'
#' @return \code{TRUE} if irlba should be used, \code{FALSE} for exact SVD.
#'
#' @keywords internal
.pca_use_approx <- function(npcs, n_features, n_obs) {
  smaller <- min(n_features, n_obs)
  isTRUE(npcs <= floor(smaller / 2))
}

#' Random seed for Seurat FindClusters (Leiden-safe)
#'
#' Seurat's Leiden implementation requires \code{random.seed > 0}; a value of
#' 0 triggers a warning and is reset to 1. Defaults to \code{SpaOmni.seed}.
#'
#' @keywords internal
.cluster_random_seed <- function(seed = NULL, algorithm = 1) {
  if (is.null(seed) || !is.numeric(seed) || length(seed) != 1 || is.na(seed)) {
    seed <- getOption("SpaOmni.seed", 42)
  }
  seed <- as.integer(seed)
  if (identical(as.integer(algorithm), 4L) && seed <= 0L) {
    seed <- 1L
  }
  seed
}

#' Validate Seurat Object
#'
#' Check if input is a valid Seurat object.
#'
#' @param obj Object to validate
#'
#' @return Invisibly returns \code{obj} if valid, otherwise stops with error
#'
#' @keywords internal

.validate_seurat <- function(obj) {
  .safe_require("Seurat", ".validate_seurat")
  if (!methods::is(obj, "Seurat")) {
    stop("Input must be a Seurat object", call. = FALSE)
  }
  invisible(obj)
}

#' Detect whether a Seurat object (or its FOV/images) is outdated
#'
#' Newer \pkg{SeuratObject} versions added FOV slots such as
#' \code{coords_x_orientation} and \code{misc}. RDS files saved with older
#' Seurat versions lack these slots and fail \code{validObject()} / cell
#' subsetting until \code{UpdateSeuratObject()} is run.
#'
#' @param obj A Seurat object.
#' @return Logical; TRUE if an upgrade (or image strip fallback) is needed.
#' @keywords internal
.seurat_object_outdated <- function(obj) {
  # Probe each stored image / FOV for missing class slots or failed validation.
  img_names <- tryCatch(names(obj@images), error = function(e) character(0))
  for (nm in img_names) {
    img <- tryCatch(obj@images[[nm]], error = function(e) NULL)
    if (is.null(img)) next

    ok <- tryCatch({
      methods::validObject(img)
      TRUE
    }, error = function(e) FALSE)
    if (!isTRUE(ok)) return(TRUE)

    cls <- tryCatch(methods::is(img), error = function(e) character(0))
    for (cl in cls) {
      expected <- tryCatch(names(methods::getSlots(cl)), error = function(e) NULL)
      if (is.null(expected) || length(expected) == 0) next
      present <- tryCatch(methods::slotNames(img), error = function(e) character(0))
      if (length(setdiff(expected, present)) > 0) return(TRUE)
    }
  }

  # Whole-object validation (catches non-FOV schema drift).
  tryCatch({
    methods::validObject(obj)
    FALSE
  }, error = function(e) {
    msg <- conditionMessage(e)
    grepl("UpdateSeuratObject|slots in class definition|FOV|Centroids",
          msg, ignore.case = TRUE)
  })
}

#' Upgrade an outdated Seurat object for the current SeuratObject version
#'
#' If FOV / image slots are missing relative to the installed class definition,
#' runs \code{Seurat::UpdateSeuratObject()}. When that fails but metadata
#' already has \code{x}/\code{y}, drops outdated images so subsetting
#' (\code{obj[, cells]}) can proceed. Idempotent for already-current objects.
#'
#' @param obj A Seurat object.
#' @param context Optional short label for log messages (e.g. \code{"sp_filter"}).
#' @return A Seurat object compatible with the current package versions.
#' @keywords internal
.upgrade_seurat_object <- function(obj, context = NULL) {
  .validate_seurat(obj)
  if (!isTRUE(.seurat_object_outdated(obj))) {
    return(obj)
  }

  where <- if (is.null(context)) "" else paste0(" (", context, ")")
  .msg("Outdated Seurat / FOV structure detected", where,
       "; upgrading for current SeuratObject...")

  updated <- tryCatch(
    Seurat::UpdateSeuratObject(obj),
    error = function(e) {
      .msg("UpdateSeuratObject failed: ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(updated) && methods::is(updated, "Seurat")) {
    if (!isTRUE(.seurat_object_outdated(updated))) {
      .msg("Seurat object upgraded successfully", where)
      return(updated)
    }
    # Update ran but FOV still invalid — fall through to image strip.
    obj <- updated
    .msg("Object still reports outdated FOV after UpdateSeuratObject", where)
  }

  has_xy <- all(c("x", "y") %in% colnames(obj@meta.data))
  n_img <- length(tryCatch(names(obj@images), error = function(e) character(0)))
  if (has_xy && n_img > 0) {
    .msg("Removing outdated FOV/images", where,
         "; spatial coordinates retained in metadata columns x/y.")
    obj@images <- list()
    return(obj)
  }

  stop(
    "Seurat object is incompatible with the installed SeuratObject version",
    where, ". Run Seurat::UpdateSeuratObject() manually, or re-save the RDS ",
    "after upgrading. If the object has no metadata x/y coordinates, restore ",
    "them before subsetting/filtering.",
    call. = FALSE
  )
}

#' Sort Cluster/Domain Labels in Natural Numeric Order
#'
#' Returns the unique cluster/domain/niche labels of \code{x} ordered with
#' purely numeric labels first (sorted numerically: 0, 1, 2, ..., 10, 11)
#' followed by any remaining non-numeric labels in lexical order.
#'
#' This prevents the default alphabetical ordering that mis-sorts cluster
#' IDs as \code{1, 10, 11, 2, 3, ...}, ensuring visualization legends and
#' color assignments follow the natural 0, 1, 2, ..., 10, 11 sequence.
#'
#' @param x Vector of cluster/domain/niche labels.
#'
#' @return Character vector of unique labels in natural numeric order.
#' @keywords internal
.sort_cluster_levels <- function(x) {
  lvls <- unique(as.character(x))
  lvls <- lvls[!is.na(lvls)]
  if (length(lvls) == 0) return(character(0))
  nums <- suppressWarnings(as.numeric(lvls))
  is_num <- !is.na(nums)
  numeric_lvls <- lvls[is_num][order(nums[is_num])]
  other_lvls <- sort(lvls[!is_num])
  c(numeric_lvls, other_lvls)
}

#' Validate Spatial Coordinates
#'
#' Check if a Seurat object contains spatial coordinate information.
#'
#' @param obj Seurat object
#'
#' @return Invisibly returns TRUE if valid, otherwise stops with error
#'
#' @keywords internal
.validate_coords <- function(obj) {
  .validate_seurat(obj)

  # Check for spatial metadata columns
  spatial_cols <- c("x", "y")
  meta_cols <- colnames(obj@meta.data)

  if (!all(spatial_cols %in% meta_cols)) {
    missing <- setdiff(spatial_cols, meta_cols)
    stop(
      "Spatial coordinates not found. Missing columns: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Resolve spatial x/y vectors from metadata with common aliases
#' @keywords internal
.resolve_spatial_xy_meta <- function(meta) {
  n <- nrow(meta)
  cn <- colnames(meta)
  cn_lower <- tolower(cn)

  init_axis <- function(primary) {
    if (primary %in% cn) {
      as.numeric(meta[[primary]])
    } else {
      rep(NA_real_, n)
    }
  }

  fill_axis <- function(target, candidates) {
    na_idx <- !is.finite(target)
    if (!any(na_idx)) {
      return(target)
    }
    for (cand in candidates) {
      hit <- cn[cn_lower == tolower(cand)]
      for (col in hit) {
        vals <- as.numeric(meta[[col]])
        fill <- na_idx & is.finite(vals)
        if (any(fill)) {
          target[fill] <- vals[fill]
          na_idx <- !is.finite(target)
        }
        if (!any(na_idx)) {
          break
        }
      }
      if (!any(na_idx)) {
        break
      }
    }
    target
  }

  x <- fill_axis(init_axis("x"), c("imagecol", "col", "X"))
  y <- fill_axis(init_axis("y"), c("imagerow", "row", "Y"))

  list(x = x, y = y)
}

#' Write resolved spatial coordinates back to Seurat metadata
#' @keywords internal
.ensure_spatial_xy <- function(obj) {
  .validate_seurat(obj)
  xy <- .resolve_spatial_xy_meta(obj@meta.data)
  obj@meta.data$x <- xy$x
  obj@meta.data$y <- xy$y
  obj
}

#' Numeric x/y matrix from a spatial coordinate frame
#'
#' Geometry routines (spdep, FNN, dist) need a plain numeric matrix, while
#' .get_spatial_coords() returns a data frame that may carry extra columns.
#' @keywords internal
.coords_xy_matrix <- function(coords) {
  if (is.matrix(coords)) {
    if (ncol(coords) < 2L) {
      stop("Spatial coordinates need at least two columns.", call. = FALSE)
    }
    return(coords[, 1:2, drop = FALSE])
  }
  coords <- as.data.frame(coords)
  xy <- if (all(c("x", "y") %in% colnames(coords))) c("x", "y") else {
    num <- colnames(coords)[vapply(coords, is.numeric, logical(1))]
    if (length(num) < 2L) {
      stop("Spatial coordinates need two numeric columns; found: ",
           paste(colnames(coords), collapse = ", "), call. = FALSE)
    }
    num[1:2]
  }
  as.matrix(coords[, xy, drop = FALSE])
}

#' Extract Spatial Coordinates
#'
#' Extract spatial coordinates from a Seurat object as a data frame.
#'
#' @param obj Seurat object with spatial coordinates
#' @param image Character. Optional image name (used in newer Seurat versions).
#'   If NULL, extracts from metadata columns.
#'
#' @return Data frame with columns: x, y, and any other spatial metadata
#'
#' @keywords internal
.get_spatial_coords <- function(obj, image = NULL) {
  .validate_coords(obj)

  # Try to get coordinates from newer Seurat image object first
  if (!is.null(image) && image %in% names(obj@images)) {
    .safe_require("Seurat", ".get_spatial_coords")
    img <- obj@images[[image]]

    # For newer versions with FOV
    # methods has `.hasSlot()`, not `hasSlot()`: the unexported spelling made
    # this branch raise "not an exported object" for every caller that passed
    # `image`, instead of reading the FOV coordinates it was written for.
    if (methods::.hasSlot(img, "coordinates")) {
      coords <- img@coordinates
      if (!is.null(coords)) {
        return(as.data.frame(coords))
      }
    }
  }

  # Fall back to metadata extraction
  meta <- obj@meta.data
  cell_ids <- rownames(meta)
  if (is.null(cell_ids) || length(cell_ids) != nrow(meta)) {
    cell_ids <- colnames(obj)
  }

  xy <- .resolve_spatial_xy_meta(meta)

  coords <- data.frame(
    x = xy$x,
    y = xy$y,
    row.names = cell_ids,
    stringsAsFactors = FALSE
  )

  # Include any other spatial-related columns, but only numeric ones: cluster
  # labels such as spatial_niche / spatial_domain also match "^spatial", and
  # carrying them here turned the returned frame non-numeric, which broke every
  # caller that passes it straight to a geometry routine (spdep::knearneigh()
  # aborted with "data non-numeric").
  other_cols <- grep("^spatial", colnames(meta), value = TRUE)
  other_cols <- other_cols[vapply(other_cols,
                                  function(cl) is.numeric(meta[[cl]]),
                                  logical(1))]
  if (length(other_cols) > 0) {
    coords <- cbind(coords, meta[, other_cols, drop = FALSE])
  }

  coords
}

#' Extract Expression Data
#'
#' Extract expression matrix for specified features from a Seurat object.
#'
#' @param obj Seurat object
#' @param features Character vector. Features to extract
#' @param assay Character. Assay to use. If NULL, uses default assay
#' @param slot Character. Slot to extract ("data", "counts", "scale.data", etc.)
#'
#' @return Matrix with features as rows and cells as columns
#'
#' @keywords internal
.get_expression <- function(obj, features, assay = NULL, slot = "data") {
  .validate_seurat(obj)
  .safe_require("Seurat", ".get_expression")

  # Use default assay if not specified
  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  # Validate assay exists
  if (!(assay %in% names(obj@assays))) {
    stop("Assay '", assay, "' not found in object", call. = FALSE)
  }

  # Use Seurat v5 layer API
  layer <- switch(slot,
    "data" = "data",
    "counts" = "counts",
    "scale.data" = "scale.data",
    stop("Unknown slot: ", slot, call. = FALSE)
  )

  expr_mat <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = layer),
    error = function(e) {
      stop("Could not retrieve '", layer, "' from assay '", assay, "': ", e$message,
           call. = FALSE)
    }
  )

  # Subset to features
  features_found <- intersect(features, rownames(expr_mat))
  if (length(features_found) == 0) {
    stop("None of the requested features found in ", assay, " assay", call. = FALSE)
  }

  expr_mat[features_found, , drop = FALSE]
}

#' Validate Features
#'
#' Check that features exist in the object and return valid features.
#' Issues a warning for missing features.
#'
#' @param obj Seurat object
#' @param features Character vector. Features to validate
#' @param assay Character. Assay to check. If NULL, uses default assay
#'
#' @return Character vector of valid features found in the object
#'
#' @keywords internal
.validate_features <- function(obj, features, assay = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", ".validate_features")

  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  assay_obj <- obj@assays[[assay]]
  available <- rownames(assay_obj)

  valid <- intersect(features, available)
  missing <- setdiff(features, available)

  if (length(missing) > 0) {
    warning(
      "The following features are not available in assay '", assay, "':\n",
      paste("  -", missing, collapse = "\n"),
      "\nProceeding with ", length(valid), " valid features.",
      call. = FALSE
    )
  }

  if (length(valid) == 0) {
    stop(
      "No valid features found. Check feature names and assay.",
      call. = FALSE
    )
  }

  valid
}

#' Run GSVA with New or Legacy API
#'
#' Wraps \code{GSVA::gsva()} for Bioconductor >= 3.18 (parameter-object API) and
#' falls back to the legacy \code{expr}/\code{gset.idx.list} interface on older GSVA.
#'
#' @param expr_matrix Numeric matrix (genes x samples).
#' @param gene_sets Named list of character gene vectors.
#' @param method One of \code{"gsva"}, \code{"ssgsea"}, or \code{"zscore"}.
#' @param verbose Logical.
#'
#' @return Matrix of GSVA scores (gene sets x samples).
#' @keywords internal
.run_gsva <- function(expr_matrix, gene_sets, method = "gsva", verbose = FALSE) {
  .check_package("GSVA", ".run_gsva")
  method <- match.arg(method, c("gsva", "ssgsea", "zscore"))
  expr_matrix <- as.matrix(expr_matrix)

  if (exists("gsvaParam", envir = asNamespace("GSVA"), mode = "function")) {
    param <- switch(
      method,
      "gsva"   = GSVA::gsvaParam(exprData = expr_matrix, geneSets = gene_sets),
      "ssgsea" = GSVA::ssgseaParam(exprData = expr_matrix, geneSets = gene_sets),
      "zscore" = GSVA::zscoreParam(exprData = expr_matrix, geneSets = gene_sets)
    )
    bpp <- if (requireNamespace("BiocParallel", quietly = TRUE)) {
      BiocParallel::SerialParam(progressbar = FALSE)
    } else {
      NULL
    }
    if (!is.null(bpp)) {
      return(GSVA::gsva(param, verbose = verbose, BPPARAM = bpp))
    }
    return(GSVA::gsva(param, verbose = verbose))
  }

  GSVA::gsva(
    expr          = expr_matrix,
    gset.idx.list = gene_sets,
    method        = method,
    verbose       = verbose
  )
}

#' Safe Package Requirement Check
#'
#' Wrapper around \code{.check_package} to ensure a package is available.
#' Provides informative error messages if package is missing.
#'
#' @param pkg Character. Package name
#' @param fn Character. Function name that requires the package
#'
#' @return TRUE if package is available, otherwise stops with error
#'
#' @keywords internal
.safe_require <- function(pkg, fn = NULL) {
  .check_package(pkg = pkg, fn = fn)
  invisible(TRUE)
}

#' Save Plot If Requested
#'
#' Internal helper used by every \code{plot_*} function. It records the
#' figure's intended canvas on the plot object (attribute \code{"spaomni_size"},
#' so \code{\link{spaomni_save}()} can re-export it at exactly the same size)
#' and, when \code{save_path} is given, writes the file.
#'
#' The device is chosen from the file extension: PNG / TIFF / JPEG through
#' \pkg{ragg} (anti-aliased, identical font metrics on every OS; falls back to
#' Cairo), PDF through \code{cairo_pdf()} (fonts embedded, Unicode-safe; falls
#' back to \code{pdf(useDingbats = FALSE)}), SVG through \pkg{svglite} (falls
#' back to \code{svg()}), and EPS through \code{cairo_ps()}. Extra formats set
#' with \code{spaomni_style(export_formats = ...)} are written next to the
#' requested file.
#'
#' @param p A plot object (ggplot2, patchwork, grob/gtable, pheatmap, or a
#'   ComplexHeatmap \code{Heatmap}/\code{HeatmapList}).
#' @param save_path Character or NULL. File path (e.g., \code{"output/fig.png"}).
#'   When \code{NULL} (default), nothing is written.
#' @param width,height Numeric. Canvas size in inches.
#' @param dpi Numeric. Raster resolution; defaults to
#'   \code{getOption("SpaOmni.dpi", 300)}.
#' @param ... Additional arguments passed to the graphics device.
#'
#' @return The input plot object \code{p}, with the \code{"spaomni_size"}
#'   attribute set, invisibly.
#'
#' @keywords internal
.save_plot_if_requested <- function(p, save_path = NULL,
                                    width = 8, height = 6,
                                    dpi = NULL, ...) {
  width <- as.numeric(width)[1]
  height <- as.numeric(height)[1]
  if (!is.finite(width) || width <= 0) width <- 8
  if (!is.finite(height) || height <= 0) height <- 6
  width <- min(max(width, 2.5), 20)
  height <- min(max(height, 2), 24)
  # S4 objects (ComplexHeatmap) cannot carry an extra attribute safely.
  if (!is.null(p) && !isS4(p) && !is.function(p)) {
    attr(p, "spaomni_size") <- c(width = width, height = height)
  }
  if (is.null(save_path)) {
    return(p)
  }
  if (is.null(dpi)) dpi <- .spaomni_opt("dpi")
  for (f in .spaomni_output_paths(save_path)) {
    .spaomni_write_plot(p, f, width = width, height = height, dpi = dpi, ...)
  }
  invisible(p)
}

#' Expand a save_path into the list of files to write
#'
#' Adds ".png" to an extension-less path, then appends one path per extra
#' format registered with \code{spaomni_style(export_formats = ...)}.
#' @noRd
.spaomni_output_paths <- function(save_path) {
  ext <- tolower(tools::file_ext(save_path))
  if (ext == "") {
    save_path <- paste0(save_path, ".png")
    ext <- "png"
  }
  extra <- setdiff(tolower(.spaomni_opt("export_formats")), ext)
  c(save_path,
    if (length(extra)) paste0(tools::file_path_sans_ext(save_path), ".", extra))
}

#' Open a graphics device chosen from the file extension
#'
#' PNG / TIFF / JPEG via \pkg{ragg} (Cairo fallback), PDF via
#' \code{cairo_pdf()} (fonts embedded), SVG via \pkg{svglite}, EPS via
#' \code{cairo_ps()}. Used both for grid figures and for the base-graphics
#' figures (chord diagrams, dendrograms) that have to draw into an open device.
#'
#' @return The device number, invisibly.
#' @noRd
.spaomni_open_device <- function(file, width, height, dpi = NULL) {
  if (is.null(dpi)) dpi <- .spaomni_opt("dpi")
  out_dir <- dirname(file)
  if (!dir.exists(out_dir) && nzchar(out_dir) && out_dir != ".") {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  ext <- tolower(tools::file_ext(file))
  has_ragg <- requireNamespace("ragg", quietly = TRUE)
  switch(
    ext,
    png = if (has_ragg) ragg::agg_png(file, width = width, height = height, units = "in", res = dpi, background = "white")
          else grDevices::png(file, width = width, height = height, units = "in", res = dpi, bg = "white", type = "cairo"),
    tif = , tiff = if (has_ragg) ragg::agg_tiff(file, width = width, height = height, units = "in", res = dpi, background = "white", compression = "lzw")
          else grDevices::tiff(file, width = width, height = height, units = "in", res = dpi, bg = "white", compression = "lzw", type = "cairo"),
    jpg = , jpeg = if (has_ragg) ragg::agg_jpeg(file, width = width, height = height, units = "in", res = dpi, background = "white", quality = 95)
          else grDevices::jpeg(file, width = width, height = height, units = "in", res = dpi, bg = "white", quality = 95, type = "cairo"),
    pdf = if (capabilities("cairo")) grDevices::cairo_pdf(file, width = width, height = height, bg = "white")
          else grDevices::pdf(file, width = width, height = height, bg = "white", useDingbats = FALSE),
    svg = if (requireNamespace("svglite", quietly = TRUE)) svglite::svglite(file, width = width, height = height, bg = "white")
          else grDevices::svg(file, width = width, height = height, bg = "white"),
    eps = , ps = grDevices::cairo_ps(file, width = width, height = height, bg = "white"),
    stop("Unsupported figure format '.", ext, "'. Use png, pdf, svg, tiff, jpeg or eps.",
         call. = FALSE)
  )
  invisible(grDevices::dev.cur())
}

#' Draw a base-graphics figure into every requested file
#'
#' @param draw_fun A function of no arguments that draws the figure.
#' @noRd
.spaomni_save_base_plot <- function(draw_fun, save_path, width, height,
                                    dpi = NULL) {
  if (is.null(save_path)) return(invisible(NULL))
  for (f in .spaomni_output_paths(save_path)) {
    dev <- .spaomni_open_device(f, width, height, dpi)
    tryCatch(draw_fun(), finally = {
      if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev)
    })
    .msg("info", paste0("Saved plot (", format(width, digits = 3), " x ",
                        format(height, digits = 3), " in) to: ", f))
  }
  invisible(save_path)
}

#' Open the right graphics device for a file, draw, close
#' @noRd
.spaomni_write_plot <- function(p, file, width, height, dpi = 300,
                                draw_args = NULL, ...) {
  dev <- .spaomni_open_device(file, width, height, dpi)
  on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev),
          add = TRUE)
  if (methods::is(p, "Heatmap") || methods::is(p, "HeatmapList") ||
      methods::is(p, "HeatmapAnnotation")) {
    if (is.null(draw_args)) draw_args <- list()
    do.call(ComplexHeatmap::draw, c(list(p), draw_args))
  } else if (inherits(p, "ggplot") || inherits(p, "patchwork")) {
    print(p)
  } else if (inherits(p, "pheatmap") && !is.null(p$gtable)) {
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
  } else if (inherits(p, "grob") || inherits(p, "gTree") || inherits(p, "gtable")) {
    grid::grid.newpage()
    grid::grid.draw(p)
  } else if (inherits(p, "recordedplot")) {
    grDevices::replayPlot(p)
  } else {
    print(p)
  }
  .msg("info", paste0("Saved plot (", format(width, digits = 3), " x ",
                      format(height, digits = 3), " in) to: ", file))
  invisible(TRUE)
}

#' Save a SpaOmni Figure at Its Intended Size
#'
#' Every \code{plot_*} function records the canvas it was designed for on the
#' returned object. \code{spaomni_save()} writes the plot at that size, so a
#' figure saved later -- or in another format -- matches the one written through
#' \code{save_path}. The format is taken from the file extension (png, pdf, svg,
#' tiff, jpeg, eps); several files can be written at once.
#'
#' @param plot A plot returned by a SpaOmni \code{plot_*} function (or any
#'   ggplot / patchwork / grob / ComplexHeatmap object).
#' @param filename Character vector of output paths. A path without extension
#'   is written once per entry of \code{formats}.
#' @param width,height Numeric. Canvas size in inches; default to the size
#'   recorded on \code{plot}, else 7 x 5.
#' @param dpi Numeric. Raster resolution (default
#'   \code{getOption("SpaOmni.dpi", 300)}).
#' @param formats Character vector used when \code{filename} has no extension.
#'   Default \code{c("png", "pdf")}.
#' @param scale Numeric. Multiply the recorded canvas by this factor (text
#'   size is unchanged, so \code{scale < 1} makes text relatively larger).
#'
#' @return Invisibly, the paths written.
#'
#' @examples
#' \dontrun{
#' p <- plot_st_umap(st_obj)
#' spaomni_save(p, "figures/st_umap", formats = c("png", "pdf", "svg"))
#' }
#'
#' @export
spaomni_save <- function(plot, filename, width = NULL, height = NULL,
                         dpi = NULL, formats = c("png", "pdf"), scale = 1) {
  sz <- attr(plot, "spaomni_size")
  if (is.null(width))  width  <- if (!is.null(sz)) sz[[1]] else 7
  if (is.null(height)) height <- if (!is.null(sz)) sz[[2]] else 5
  width <- width * scale
  height <- height * scale
  if (is.null(dpi)) dpi <- .spaomni_opt("dpi")
  files <- unlist(lapply(filename, function(f) {
    if (nzchar(tools::file_ext(f))) f else paste0(f, ".", sub("^\\.", "", formats))
  }), use.names = FALSE)
  for (f in files) .spaomni_write_plot(plot, f, width, height, dpi)
  invisible(files)
}

#' Add Spatial Image/Coordinates to Seurat Object
#'
#' Helper function to properly add spatial coordinates as a Seurat image object.
#' Compatible with newer Seurat versions that use Images and FOVs.
#'
#' @param obj Seurat object
#' @param coords Data frame or matrix. Spatial coordinates with columns x, y.
#' @param image_name Character. Name for the image/coordinate object. Default: "slice1"
#'
#' @return Seurat object with spatial coordinates added as image
#'
#' @keywords internal
.add_spatial_image <- function(obj, coords, image_name = "slice1") {
  .validate_seurat(obj)
  .safe_require("Seurat", ".add_spatial_image")

  # Ensure coords is a matrix with proper format
  if (is.data.frame(coords)) {
    coords <- as.matrix(coords[, c("x", "y")])
  }

  # Try to add as FOV (newer Seurat versions)
  tryCatch(
    {
      # Create a simple spatial object
      # CreateFOV() lives in SeuratObject and is not re-exported by Seurat, so
      # `Seurat::CreateFOV` threw and the tryCatch below silently fell back to
      # the legacy image every time.
      spa <- SeuratObject::CreateFOV(
        coords = coords,
        type = "centroids",
        molecules = NULL,
        assay = Seurat::DefaultAssay(obj)
      )
      obj[[image_name]] <- spa
      .msg("Added spatial image '", image_name, "' as FOV")
    },
    error = function(e) {
      # Fall back to older method
      tryCatch(
        {
          obj@images[[image_name]] <- methods::new(
            "VisiumV1",
            coordinates = coords
          )
          .msg("Added spatial image '", image_name, "' as VisiumV1")
        },
        error = function(e2) {
          warning(
            "Could not add spatial image. ",
            "Consider storing coordinates in metadata only.",
            call. = FALSE
          )
        }
      )
    }
  )

  obj
}

# ============================================================================
# SPATIAL PROTEOMICS (shared across SP modules)
# ============================================================================

#' @keywords internal
.resolve_sp_assay <- function(obj, assay = NULL) {
  .validate_seurat(obj)
  .safe_require("Seurat", ".resolve_sp_assay")

  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
    if (is.null(assay) || length(assay) != 1 || is.na(assay) || !nzchar(assay)) {
      stop("Could not determine a default assay for this object. ",
           "Set one with Seurat::DefaultAssay(obj) <- \"<assay>\" or pass ",
           "'assay' explicitly.", call. = FALSE)
    }
  }

  if (!is.character(assay) || length(assay) != 1) {
    stop("'assay' must be a single assay name (character scalar) or NULL.",
         call. = FALSE)
  }

  available <- names(obj@assays)
  if (!assay %in% available) {
    stop("Assay '", assay, "' not found in object. Available assays: ",
         paste(available, collapse = ", "), ".", call. = FALSE)
  }

  assay
}

#' @keywords internal
.get_sp_expression <- function(obj, features = NULL, assay = NULL, layer = "data") {
  assay <- .resolve_sp_assay(obj, assay)
  .safe_require("Seurat", ".get_sp_expression")

  layer <- match.arg(layer, choices = c("data", "counts", "scale.data"))

  expr_mat <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = layer),
    error = function(e) {
      tryCatch(
        Seurat::GetAssayData(obj, assay = assay, slot = layer),
        error = function(e2) {
          stop("Could not retrieve layer/slot '", layer, "' from assay '",
               assay, "': ", conditionMessage(e2), call. = FALSE)
        }
      )
    }
  )

  if (is.null(expr_mat) || nrow(expr_mat) == 0 || ncol(expr_mat) == 0) {
    stop("Assay '", assay, "' layer '", layer,
         "' is empty. Did you run the relevant preprocessing step ",
         "(e.g. sp_normalize) first?", call. = FALSE)
  }

  if (!is.null(features)) {
    features <- unique(as.character(features))
    found <- intersect(features, rownames(expr_mat))
    missing <- setdiff(features, rownames(expr_mat))
    if (length(found) == 0) {
      stop("None of the requested features were found in assay '", assay,
           "'. Requested: ", paste(utils::head(features, 10), collapse = ", "),
           if (length(features) > 10) ", ..." else "", ".", call. = FALSE)
    }
    if (length(missing) > 0) {
      warning("Features not found in assay '", assay, "' (dropped): ",
              paste(missing, collapse = ", "), call. = FALSE)
    }
    expr_mat <- expr_mat[found, , drop = FALSE]
  }

  expr_mat
}

#' @keywords internal
.validate_sp_coords <- function(obj) {
  .validate_seurat(obj)
  meta <- obj@meta.data
  xy <- .resolve_spatial_xy_meta(meta)
  if (all(!is.finite(xy$x)) || all(!is.finite(xy$y))) {
    stop(
      "Spatial coordinates not found. Populate obj@meta.data$x and ",
      "obj@meta.data$y (or imagecol/imagerow, X/Y).",
      call. = FALSE
    )
  }
  if (!all(c("x", "y") %in% colnames(meta))) {
    stop(
      "Spatial coordinates not found. Missing metadata column(s): ",
      paste(setdiff(c("x", "y"), colnames(meta)), collapse = ", "),
      ". Store coordinates as obj@meta.data$x and obj@meta.data$y ",
      "(x = imagecol, y = imagerow for imaging platforms).",
      call. = FALSE
    )
  }
  if (!is.numeric(meta$x) || !is.numeric(meta$y)) {
    stop("Spatial coordinates 'x' and 'y' must be numeric.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @keywords internal
.validate_meta_col <- function(obj, col, arg_name = "group_by") {
  .validate_seurat(obj)
  if (is.null(col) || !is.character(col) || length(col) != 1 || is.na(col)) {
    stop("'", arg_name, "' must be a single metadata column name.",
         call. = FALSE)
  }
  if (!col %in% colnames(obj@meta.data)) {
    stop("'", arg_name, "' column '", col,
         "' not found in obj@meta.data.", call. = FALSE)
  }
  invisible(col)
}

#' Suggest closest metadata labels for unmatched names
#' @keywords internal
.suggest_meta_labels <- function(requested, available) {
  requested <- unique(as.character(requested))
  available <- unique(as.character(available))
  unmatched <- setdiff(requested, available)
  if (!length(unmatched) || !length(available)) {
    return(character(0))
  }

  suggestions <- vapply(
    unmatched,
    function(nm) {
      dists <- utils::adist(nm, available)
      idx <- which.min(dists)
      max_dist <- max(3, ceiling(nchar(nm) * 0.4))
      if (dists[idx] <= max_dist) available[idx] else ""
    },
    character(1),
    USE.NAMES = TRUE
  )
  suggestions[nzchar(suggestions)]
}

#' Spatial kNN indices and distances without O(n^2) distance matrices
#' @param coord_mat Numeric matrix with x/y columns (n spots x 2).
#' @param k Number of nearest neighbors (self excluded).
#' @param fn_name Caller name for error messages.
#' @return List with \code{idx} and \code{dist} matrices (n x k).
#' @keywords internal
.st_spatial_knn_mat <- function(coord_mat, k, fn_name = "SpaOmni") {
  mode(coord_mat) <- "numeric"
  n_cells <- nrow(coord_mat)
  k_use <- min(as.integer(k), n_cells - 1L)
  if (k_use < 1L) {
    stop("Need at least 2 spots for a spatial kNN graph.", call. = FALSE)
  }

  # Every column matters: callers pass joint coordinate + expression matrices,
  # and a kd-tree silently mis-partitions on NA/Inf in any dimension.
  bad <- !stats::complete.cases(coord_mat) |
    apply(!is.finite(coord_mat), 1L, any)
  if (any(bad)) {
    stop(
      fn_name, ": ", sum(bad), " spot(s) have missing spatial coordinates.",
      call. = FALSE
    )
  }

  fast_threshold <- 500L
  if (n_cells >= fast_threshold) {
    if (requireNamespace("FNN", quietly = TRUE)) {
      nn <- FNN::get.knn(coord_mat, k = k_use, algorithm = "kd_tree")
      return(list(idx = nn$nn.index, dist = nn$nn.dist))
    }
    if (requireNamespace("RANN", quietly = TRUE)) {
      res <- RANN::nn2(coord_mat, coord_mat, k = k_use + 1L)
      return(list(
        idx = res$nn.idx[, seq_len(k_use), drop = FALSE],
        dist = res$nn.dists[, seq_len(k_use), drop = FALSE]
      ))
    }
    stop(
      "Package 'FNN' or 'RANN' is required for ", fn_name, " with ",
      n_cells, " spots (avoids O(n^2) distance matrices). ",
      "Install with: install.packages('FNN')",
      call. = FALSE
    )
  }

  dist_spatial <- as.matrix(stats::dist(coord_mat))
  idx <- t(apply(dist_spatial, 1, function(d) order(d)[2:(k_use + 1L)]))
  dist_out <- matrix(NA_real_, nrow = n_cells, ncol = k_use)
  for (i in seq_len(n_cells)) {
    dist_out[i, ] <- dist_spatial[i, idx[i, ]]
  }
  list(idx = idx, dist = dist_out)
}

#' Spatial kNN neighbor indices (rows of coord matrix, self excluded)
#' @keywords internal
.st_spatial_knn_idx <- function(coords, k, fn_name = "plot_st_domain_adjacency") {
  coord_mat <- as.matrix(coords[, c("x", "y"), drop = FALSE])
  .st_spatial_knn_mat(coord_mat, k = k, fn_name = fn_name)$idx
}

#' Build spatial radius neighbor edge list without full distance matrix
#' @keywords internal
.st_spatial_radius_edges <- function(coord_mat, radius, fn_name = "SpaOmni") {
  mode(coord_mat) <- "numeric"
  n_cells <- nrow(coord_mat)
  fast_threshold <- 500L

  empty_edges <- data.frame(
    from = integer(),
    to = integer(),
    distance = numeric(),
    stringsAsFactors = FALSE
  )

  if (n_cells >= fast_threshold && requireNamespace("RANN", quietly = TRUE)) {
    # RANN::nn2() returns only nn.idx and nn.dists -- there is no nn.nnn
    # element, and indexing one produced "argument is of length zero" for
    # every radius search. A radius query still returns a fixed k columns per
    # point, padded with index 0, so k caps how many neighbours can be found.
    k_cap <- min(n_cells, max(16L, ceiling(0.002 * n_cells)))
    res <- RANN::nn2(coord_mat, coord_mat, k = k_cap,
                     searchtype = "radius", radius = radius)

    idx <- res$nn.idx
    dists <- res$nn.dists
    from <- matrix(rep(seq_len(n_cells), times = k_cap), nrow = n_cells)
    keep <- idx > 0L & dists > 0 & dists <= radius

    # If any point filled every available slot the neighbour list was
    # truncated, which would silently bias downstream density measures.
    if (any(rowSums(keep) >= k_cap - 1L)) {
      warning(fn_name, ": radius ", signif(radius, 4), " returns more than ",
              k_cap - 1L, " neighbours for some spots; the edge list is ",
              "truncated. Use a smaller radius or method = \"knn\".",
              call. = FALSE)
    }

    if (!any(keep)) {
      return(empty_edges)
    }

    edges_df <- data.frame(
      from = from[keep],
      to = idx[keep],
      distance = dists[keep],
      stringsAsFactors = FALSE
    )
    # nn2 walks each point's neighbours in distance order; sort by source so
    # the edge list matches the knn branch's row ordering.
    return(edges_df[order(edges_df$from, edges_df$distance), , drop = FALSE])
  }

  if (n_cells >= fast_threshold) {
    stop(
      "Package 'RANN' is required for ", fn_name,
      " radius search with ", n_cells, " spots. ",
      "Install with: install.packages('RANN')",
      call. = FALSE
    )
  }

  dist_matrix <- as.matrix(stats::dist(coord_mat))
  edges_list <- vector("list", n_cells)
  for (i in seq_len(n_cells)) {
    neighbors <- which(dist_matrix[i, ] <= radius & dist_matrix[i, ] > 0)
    if (length(neighbors) > 0) {
      edges_list[[i]] <- data.frame(
        from = i,
        to = neighbors,
        distance = dist_matrix[i, neighbors],
        stringsAsFactors = FALSE
      )
    }
  }
  edges_df <- do.call(rbind, edges_list)
  if (is.null(edges_df)) {
    return(empty_edges)
  }
  edges_df
}


#' Two-axis alluvial flow diagram
#'
#' A flow diagram needs two axes. Declaring a single \code{x} aesthetic (the
#' shape several SpaOmni plots used to have) collapses the figure into a
#' stacked bar chart of group sizes, because every alluvium exists at only one
#' x position and has nowhere to flow to.
#'
#' @param flow_df Data frame with one row per (left, right) pair.
#' @param left,right Character. Column names of the two axes.
#' @param count Character. Column name holding the flow size.
#' @param left_lab,right_lab Character. Axis labels.
#' @param fill_by Character. Either \code{left} or \code{right}; which axis
#'   colours the ribbons.
#' @param colors Named character vector or NULL. Ribbon colours.
#' @param title,subtitle Character or NULL.
#' @param y_lab Character. Y axis label. The observation unit differs by
#'   modality -- ST rows are spots, SP rows are segmented cells -- so the caller
#'   names it rather than the helper assuming "Cell count".
#' @param fill_lab Character. Legend title; defaults to the raw column name.
#' @param min_label_prop Numeric. Strata smaller than this proportion of their
#'   axis are drawn unlabelled, because the text would overlap the neighbouring
#'   stratum's. Default 0.025.
#' @return A ggplot object, plus a \code{"spaomni_size"} attribute giving a
#'   sensible c(width, height) in inches for the number of strata.
#' @keywords internal
.alluvial_flow_plot <- function(flow_df, left, right, count,
                                # Defaulting these to the data-frame column
                                # names put "spatial_niche" and "celltype" on
                                # the figure; prettify unless the caller says
                                # otherwise.
                                left_lab = .pretty_label(left),
                                right_lab = .pretty_label(right),
                                fill_by = right, colors = NULL,
                                title = NULL, subtitle = NULL,
                                y_lab = "Cell count",
                                fill_lab = .pretty_label(fill_by),
                                min_label_prop = 0.025) {
  .safe_require("ggplot2", ".alluvial_flow_plot")
  .safe_require("ggalluvial", ".alluvial_flow_plot")

  flow_df <- flow_df[flow_df[[count]] > 0, , drop = FALSE]
  if (nrow(flow_df) == 0L) {
    stop("No non-empty flows to draw.", call. = FALSE)
  }
  flow_df[[left]] <- factor(flow_df[[left]],
                            levels = .plot_level_order(flow_df[[left]]))
  flow_df[[right]] <- factor(flow_df[[right]],
                             levels = .plot_level_order(flow_df[[right]]))

  p <- ggplot2::ggplot(
      flow_df,
      ggplot2::aes(y = .data[[count]],
                   axis1 = .data[[left]], axis2 = .data[[right]])
    ) +
    # The strata have to be wide enough to hold their own labels: at width 1/6 a
    # label as ordinary as "Endothelial" hangs out over the ribbons on both
    # sides of its box.
    ggalluvial::geom_alluvium(ggplot2::aes(fill = .data[[fill_by]]),
                              alpha = 0.65, width = 1 / 4, knot.pos = 0.3,
                              curve_type = "sigmoid") +
    ggalluvial::geom_stratum(width = 1 / 4, fill = "grey97",
                             colour = "grey45", linewidth = 0.3) +
    # Passing the ggproto object rather than the string "stratum" avoids
    # "Can't find stat called 'stratum'", which ggplot2 raises whenever
    # ggalluvial is merely namespaced instead of attached.
    # A rare category gets a stratum a few pixels tall, and its label -- drawn
    # centred on that box -- lands on top of its neighbour's. Blanking labels
    # below `min_label_prop` of the axis keeps the box (the quantity is still
    # readable off the y axis) and leaves the name to the legend, which carries
    # every level regardless of size.
    ggplot2::geom_text(stat = ggalluvial::StatStratum, size = 3,
                       ggplot2::aes(label = ggplot2::after_stat(
                         ifelse(prop >= min_label_prop,
                                as.character(stratum), "")))) +
    ggplot2::scale_x_discrete(limits = c(left_lab, right_lab),
                              expand = c(0.12, 0.12)) +
    ggplot2::scale_y_continuous(
      labels = scales::label_comma(),
      expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    theme_spaomni() +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = NULL, y = y_lab, fill = fill_lab) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())

  p <- if (is.null(colors)) {
    p + scale_fill_spaomni()
  } else {
    p + ggplot2::scale_fill_manual(values = colors)
  }

  # Tall enough that every stratum label has room; a 30-stratum axis needs
  # roughly twice the canvas of a 10-stratum one.
  n_strata <- nlevels(flow_df[[left]]) + nlevels(flow_df[[right]])
  lab_in <- .text_width_in(c(levels(flow_df[[left]]), levels(flow_df[[right]])), 8.5)
  attr(p, "spaomni_size") <- c(max(6.5, 2 * lab_in + 4.2),
                               max(4.8, min(14, 0.3 * max(nlevels(flow_df[[left]]),
                                                          nlevels(flow_df[[right]])) + 2.4)))
  p
}


#' Resolve pathway scores to metadata columns
#'
#' Accepts either a score matrix or the names of metadata columns, and returns
#' the object carrying one metadata column per pathway.
#'
#' @param obj Seurat object.
#' @param pathway_scores A matrix or data frame of observations by pathways --
#'   what \code{st_gsva()} and \code{sp_pathway_score()} return -- or a
#'   character vector naming columns already in \code{obj@meta.data}.
#' @param top_n Integer or NULL. Keep only the first \code{top_n} pathways.
#' @param arg Character. Name of the caller's argument, used in error messages.
#'
#' @details
#' A plotting function that only accepts column names forces every caller to
#' write the scores into the object first, and fails with the score *values*
#' quoted back at it when they forget. Matching is by cell name; a matrix
#' without row names is accepted only when it has exactly one row per cell,
#' where the order is the only thing it could mean.
#'
#' @return A list with \code{obj} (metadata extended), \code{cols} (the
#'   metadata column names to read) and \code{labels} (the pathway names to
#'   display).
#' @keywords internal
.pathway_score_columns <- function(obj, pathway_scores, top_n = NULL,
                                   arg = "pathway_scores") {

  if (is.matrix(pathway_scores) || is.data.frame(pathway_scores)) {
    scores <- as.matrix(pathway_scores)
    if (is.null(colnames(scores))) {
      stop("`", arg, "` has no column names to use as pathway names.",
           call. = FALSE)
    }
    cells <- colnames(obj)
    if (is.null(rownames(scores))) {
      if (nrow(scores) != length(cells)) {
        stop("`", arg, "` has ", nrow(scores), " row(s) but the object has ",
             length(cells), " cell(s), and no row names to match them by. ",
             "A pathway matrix is observations by pathways; transpose it if ",
             "it is the other way round.", call. = FALSE)
      }
      rownames(scores) <- cells
    }
    absent <- setdiff(cells, rownames(scores))
    if (length(absent) > 0) {
      stop("`", arg, "` is missing ", length(absent),
           " of the object's cells, e.g. ",
           paste(utils::head(absent, 3), collapse = ", "), ".", call. = FALSE)
    }
    labels <- colnames(scores)
    # Written under an internal name: a pathway called "celltype" would
    # otherwise overwrite the annotation the plot is grouped by.
    cols <- paste0(".pathway_score_", seq_along(labels))
    for (j in seq_along(labels)) {
      obj@meta.data[[cols[j]]] <- as.numeric(scores[cells, j])
    }

  } else {
    cols <- as.character(pathway_scores)
    absent <- setdiff(cols, colnames(obj@meta.data))
    if (length(absent) > 0) {
      stop("Pathway columns not found in metadata: ",
           paste(absent, collapse = ", "), ".", call. = FALSE)
    }
    labels <- cols
  }

  if (!is.null(top_n)) {
    keep <- seq_len(min(top_n, length(cols)))
    cols <- cols[keep]
    labels <- labels[keep]
  }

  list(obj = obj, cols = cols, labels = labels)
}

#' Wrap Long Axis Labels Onto A Bounded Number Of Lines
#'
#' Ontology term descriptions routinely run past the plot margin, and a device
#' clips them mid-word -- losing the qualifiers that separate a term from its
#' parent. This wraps each label at word boundaries and, if it still does not
#' fit within \code{max_lines}, ends it with an ellipsis so the reader can see
#' that the label was shortened. The ellipsis is three ASCII periods rather than
#' U+2026: the bitmap devices render an unavailable glyph as the literal text
#' \code{<U+2026>}, which is longer than the words it replaced.
#'
#' Duplicate labels are made unique because matrix dimnames used by
#' \pkg{ComplexHeatmap} must be distinct.
#'
#' @param x Character vector of labels.
#' @param width Target characters per line (default: 40).
#' @param max_lines Maximum number of lines per label (default: 2).
#'
#' @return Character vector of the same length, with embedded newlines.
#' @keywords internal
#' @noRd
.wrap_axis_labels <- function(x, width = 40, max_lines = 2) {
  out <- vapply(as.character(x), function(lab) {
    if (is.na(lab) || !nzchar(lab)) return("")
    lines <- strwrap(lab, width = width)
    if (length(lines) > max_lines) {
      lines <- lines[seq_len(max_lines)]
      last <- lines[max_lines]
      # Trim before appending so the ellipsis does not itself overflow.
      if (nchar(last) > width - 4L) last <- substr(last, 1L, width - 4L)
      lines[max_lines] <- paste0(sub("\\s+$", "", last), "...")
    }
    paste(lines, collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
  make.unique(out, sep = " ")
}

#' Retry A KEGG Download
#'
#' \code{clusterProfiler::enrichKEGG()} fetches the pathway-to-gene mapping from
#' \code{rest.kegg.jp} on every call. A dropped connection surfaces as
#' \code{"cannot read from connection"}, which names neither KEGG nor the
#' network and sends the reader looking for a bug in their gene list. This
#' retries a transient failure and, if the download still will not complete,
#' reports what was being downloaded and why it matters.
#'
#' @param expr Expression performing the download.
#' @param attempts Integer. Total attempts including the first (default 3).
#' @param wait Numeric. Seconds to wait between attempts (default 5).
#' @param timeout Numeric. Seconds allowed per download, applied via
#'   \code{options(timeout=)}. R's 60 s default is marginal for the
#'   \code{hsa} pathway link table, which routinely takes longer than that from
#'   outside Japan, so the step fails on connection speed rather than on
#'   anything about the analysis. Default 300.
#' @param what Character. Named in the error message.
#'
#' @return The value of \code{expr}.
#' @keywords internal
#' @noRd
.retry_kegg_download <- function(expr, attempts = 3L, wait = 5,
                                 timeout = 300,
                                 what = "KEGG pathway annotation") {
  expr <- substitute(expr)
  env <- parent.frame()
  last_err <- NULL
  old_timeout <- getOption("timeout")
  if (is.numeric(timeout) && timeout > (old_timeout %||% 0)) {
    options(timeout = timeout)
    on.exit(options(timeout = old_timeout), add = TRUE)
  }
  for (i in seq_len(attempts)) {
    result <- tryCatch(eval(expr, env), error = function(e) e)
    if (!inherits(result, "error")) return(result)
    last_err <- result
    if (i < attempts) {
      .msg("warn", sprintf("%s download failed (attempt %d/%d): %s. Retrying in %gs.",
                           what, i, attempts, conditionMessage(result), wait))
      Sys.sleep(wait)
    }
  }
  stop(what, " could not be downloaded after ", attempts, " attempts: ",
       conditionMessage(last_err),
       ". KEGG is queried over the network at run time (rest.kegg.jp), so this ",
       "step needs a working internet connection and is not reproducible ",
       "offline; GO and Reactome enrichment use local annotation packages and ",
       "are unaffected.", call. = FALSE)
}

#' Convert An Enrichment p-value Column To A Plottable Significance Score
#'
#' Colouring an enrichment plot by the raw adjusted p-value produces a legend
#' of full-precision scientific notation (\code{5.498904e-23}) and a scale whose
#' direction has to be read off the numbers, because "smaller is stronger" is
#' the opposite of how a colour ramp reads. \eqn{-\log_{10}p} puts the strong
#' end at the top of the scale and gives the legend small round numbers.
#'
#' @param df Data frame from \code{as.data.frame()} of an enrichResult.
#' @param column Character. \code{"p.adjust"} or \code{"pvalue"}.
#'
#' @return A list with \code{values} (numeric vector) and \code{label} (an
#'   expression suitable for a legend title).
#' @keywords internal
#' @noRd
.enrich_significance <- function(df, column = "p.adjust") {
  p <- suppressWarnings(as.numeric(df[[column]]))
  # p.adjust can underflow to 0 for very strong terms; clamp so the log is
  # finite and the colour scale does not collapse onto one point.
  p[!is.finite(p) | p <= 0] <- .Machine$double.xmin
  list(
    values = -log10(p),
    label = if (identical(column, "p.adjust")) {
      expression(-log[10] ~ italic(p)[adj])
    } else {
      expression(-log[10] ~ italic(p))
    }
  )
}


#' Name An Enrichment Figure After The Ontology It Was Run Against
#'
#' Every enrichment plot in the package carried the title "Enrichment Analysis
#' Results", so a GO panel and a KEGG panel of the same figure were labelled
#' identically and the caption had to carry the distinction. The
#' \code{enrichResult} object records which ontology produced it, so the plot
#' can say so itself.
#'
#' @param enrich_result An \code{enrichResult} object.
#' @param default Title to fall back on when the object carries no recognisable
#'   ontology.
#' @keywords internal
#' @noRd
.enrich_title <- function(enrich_result, default = "Enrichment analysis results") {
  ont <- tryCatch(enrich_result@ontology, error = function(e) NULL)
  if (is.null(ont) || !nzchar(ont)) return(default)
  switch(as.character(ont),
         BP = "GO biological process enrichment",
         CC = "GO cellular component enrichment",
         MF = "GO molecular function enrichment",
         KEGG = "KEGG pathway enrichment",
         Reactome = "Reactome pathway enrichment",
         # Unknown ontologies still name themselves rather than falling back to
         # a title that says nothing.
         paste(ont, "enrichment"))
}


#' Break Function That Only Emits Whole Numbers
#'
#' Gene counts are integers, but a continuous scale over a narrow range (2 to 3
#' proteins, say) labels its legend 2.00, 2.25, 2.50, 2.75, 3.00 -- four of the
#' five labels naming counts that cannot occur. This restricts the breaks to the
#' integers inside the limits.
#'
#' @param n Target number of breaks, passed to \code{\link[base]{pretty}}.
#' @keywords internal
#' @noRd
.integer_breaks <- function(n = 5L) {
  function(limits) {
    limits <- range(limits, na.rm = TRUE)
    if (!all(is.finite(limits))) return(numeric(0))
    brk <- unique(round(pretty(limits, n = n)))
    brk <- brk[brk >= ceiling(limits[1]) & brk <= floor(limits[2])]
    # A range spanning fewer integers than `pretty` wants leaves nothing; fall
    # back to every integer in the range, which is short by construction.
    if (length(brk) == 0L) {
      brk <- seq(ceiling(limits[1]), floor(limits[2]))
    }
    brk
  }
}


#' Canvas Height For A Plot With A Discrete Vertical Axis
#'
#' The save helper defaults to a fixed 6-inch canvas, which a discrete axis
#' divides evenly among its categories: four enrichment terms become bars
#' several centimetres thick that read as blocks of colour rather than as
#' measurements, while twenty terms are crushed until their labels collide.
#' Growing the canvas with the category count keeps the row pitch roughly
#' constant.
#'
#' @param n Number of categories on the discrete axis.
#' @param per_row Inches allotted per category.
#' @param base Inches of fixed furniture (title, axis, margins).
#' @param min,max Bounds, so a single category still yields a legible figure and
#'   a long list does not produce a canvas no journal will accept.
#' @keywords internal
#' @noRd
.discrete_axis_height <- function(n, per_row = 0.42, base = 1.7,
                                  min = 3.2, max = 10) {
  h <- base + per_row * n
  base::max(min, base::min(max, h))
}


#' Sort Labels So "10" Comes After "2"
#'
#' Cluster identifiers survive a round trip through a CSV as characters, and
#' \code{split()} then orders them lexicographically: 0, 1, 10, 12, ... 2, 20.
#' On a marker dot plot that puts the gene block for cluster 2 twenty columns
#' away from the row for cluster 2, so the block diagonal that makes the figure
#' readable is destroyed. Sort numerically when every label is a number.
#'
#' @param x Character vector of labels.
#' @keywords internal
#' @noRd
.natural_sort <- function(x) {
  x <- unique(as.character(x))
  num <- suppressWarnings(as.numeric(x))
  if (!any(is.na(num))) x[order(num)] else sort(x)
}


#' Turn a metadata column name into a readable axis / legend title
#'
#' Passing \code{group_by} straight into \code{labs(fill = ...)} prints the raw
#' column name -- "celltype", "spatial_niche", "cell_type" -- on the published
#' figure. Split on underscores/dots/camelCase, then capitalise the first word
#' only, which matches the sentence-case convention used by the plot titles.
#'
#' @param x Character scalar, a metadata column name.
#' @return Character scalar suitable for a legend or axis title.
#' @keywords internal
#' @noRd
.pretty_label <- function(x) {
  if (is.null(x) || !nzchar(x[1])) return(x)
  s <- as.character(x[1])
  # celltype / celltypes are one word in practice; spell them out.
  s <- sub("^celltypes?$", "cell type", s, ignore.case = TRUE)
  s <- gsub("([a-z0-9])([A-Z])", "\\1 \\2", s)
  s <- gsub("[._]+", " ", s)
  s <- trimws(gsub("\\s+", " ", s))
  if (!nzchar(s)) return(x)
  # Column names glue "celltype" to a qualifier ("celltype_infercnv"); spell out
  # the word and restore the acronyms, which look like typos in lower case.
  s <- gsub("\\bcelltypes?\\b", "cell type", s, ignore.case = TRUE)
  acronyms <- c(infercnv = "inferCNV", copykat = "copyKAT", cnv = "CNV",
                umap = "UMAP", tsne = "tSNE", pca = "PCA", lr = "LR",
                gsva = "GSVA", gsea = "GSEA", rna = "RNA", dna = "DNA",
                st = "ST", sp = "SP", id = "ID")
  toks <- strsplit(s, " ", fixed = TRUE)[[1]]
  hit <- match(tolower(toks), names(acronyms))
  toks[!is.na(hit)] <- unname(acronyms[hit[!is.na(hit)]])
  s <- paste(toks, collapse = " ")
  paste0(toupper(substring(s, 1, 1)), substring(s, 2))
}

#' Readable name for a clustering / analysis method argument
#'
#' The stored method is the argument string the caller passed
#' ("louvain_spatial"), which is a value from \code{match.arg()} and not
#' something a figure should print.
#'
#' @param x Character scalar, a method argument value.
#' @return Character scalar.
#' @keywords internal
#' @noRd
.method_label <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1]) || !nzchar(x[1])) return(x)
  known <- c(
    "louvain_spatial" = "spatially weighted Louvain",
    "kmeans_spatial"  = "spatial k-means",
    "leiden_spatial"  = "spatially weighted Leiden",
    "louvain"         = "Louvain",
    "leiden"          = "Leiden",
    "kmeans"          = "k-means",
    "hclust"          = "hierarchical clustering",
    "bayesspace"      = "BayesSpace",
    "spagcn"          = "SpaGCN",
    "wnn"             = "WNN",
    "concatenate"     = "concatenated embeddings",
    "harmony"         = "Harmony",
    "landmarks"       = "landmark registration",
    "icp"             = "ICP",
    "pearson"         = "Pearson",
    "spearman"        = "Spearman",
    "moran"           = "Moran's I",
    "geary"           = "Geary's C",
    "zscore"          = "z-score",
    "aucell"          = "AUCell",
    "ssgsea"          = "ssGSEA",
    "gsva"            = "GSVA"
  )
  hit <- known[tolower(as.character(x[1]))]
  if (!is.na(hit)) return(unname(hit))
  .pretty_label(x)
}

#' Pluralise a noun against a count
#'
#' Figure subtitles were written with the console convention "31 group(s)",
#' which is fine in a log line and is not something a journal prints. The count
#' is known when the subtitle is built, so agree with it.
#'
#' @param word Character scalar, the singular noun.
#' @param n Numeric count.
#' @return Character scalar.
#' @keywords internal
#' @noRd
.plural <- function(word, n) {
  if (is.null(word) || !length(word) || !nzchar(word[1])) return(word)
  w <- as.character(word[1])
  if (length(n) && is.finite(n[1]) && n[1] == 1) return(w)
  # Callers pass metadata labels as well as fixed nouns, and "seurat_clusters"
  # is already plural -- pluralising it again gave "17 Seurat clusters(s)".
  if (grepl("s$", w, ignore.case = TRUE)) return(w)
  # "niche" -> "niches", "cell type" -> "cell types"; the rest are regular.
  if (grepl("(x|z|ch|sh)$", w, ignore.case = TRUE)) paste0(w, "es") else paste0(w, "s")
}

#' "29,018 spots" -- a count with thousands separators and an agreeing noun
#'
#' @param n Numeric count.
#' @param unit Character scalar, the singular noun ("spot", "cell", "pair").
#' @return Character scalar.
#' @keywords internal
#' @noRd
.count_label <- function(n, unit = "cell") {
  sprintf("%s %s", format(n, big.mark = ",", trim = TRUE, scientific = FALSE),
          .plural(unit, n))
}

#' Whether an object's observations are spots (ST) or cells (SP)
#'
#' The shared plotting helpers serve both modalities, and calling a Visium spot
#' -- which is 55 um of tissue and several cells -- a "cell" in the subtitle is
#' wrong, not just imprecise. ST objects in this package carry a Spatial or SCT
#' assay; SP objects carry Protein.
#'
#' @param obj A Seurat object.
#' @return "spot" or "cell".
#' @keywords internal
#' @noRd
.obs_unit <- function(obj) {
  if (inherits(obj, "Seurat") &&
      any(c("Spatial", "SCT") %in% names(obj@assays))) "spot" else "cell"
}

#' Readable name for a QC metric column
#'
#' The QC metrics are the one family of metadata columns \code{.pretty_label()}
#' cannot rescue: "nCount_Spatial" becomes "N count spatial", which is no more
#' publishable than the raw name. Name what the number actually counts, and fall
#' back to the generic prettifier for anything the caller adds.
#'
#' @param x Character scalar, a QC metadata column name.
#' @return Character scalar suitable for a panel title or axis label.
#' @keywords internal
#' @noRd
.qc_metric_label <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1]) || !nzchar(x[1])) return(x)
  s <- as.character(x[1])
  known <- c(
    "ncount_spatial"    = "UMI count per spot",
    "nfeature_spatial"  = "Genes per spot",
    "ncount_rna"        = "UMI count per cell",
    "nfeature_rna"      = "Genes per cell",
    "ncount_sct"        = "Normalised UMI count",
    "nfeature_sct"      = "Genes per spot (SCT)",
    "ncount_protein"    = "Protein counts per cell",
    "nfeature_protein"  = "Proteins per cell",
    "percent.mt"        = "Mitochondrial reads (%)",
    "percent_mt"        = "Mitochondrial reads (%)",
    "percent.rb"        = "Ribosomal reads (%)",
    "percent_rb"        = "Ribosomal reads (%)",
    "percent.hb"        = "Haemoglobin reads (%)"
  )
  hit <- known[tolower(s)]
  if (!is.na(hit)) return(unname(hit))
  .pretty_label(s)
}

#' Lower-case the first word of a label unless it is an acronym
#'
#' For splicing a column label into the middle of a sentence-case title.
#'
#' @param x Character scalar.
#' @return Character scalar.
#' @keywords internal
#' @noRd
.lower_first <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1]) || !nzchar(x[1])) return(x)
  s <- as.character(x[1])
  first <- strsplit(s, " ", fixed = TRUE)[[1]][1]
  # "CNV score" must not become "cNV score", and Seurat is a proper noun.
  if (nchar(first) > 1L && first == toupper(first)) return(s)
  if (first %in% c("Seurat", "Visium", "Xenium", "CosMx", "MERFISH", "CODEX",
                   "Slide", "Hallmark", "Moran", "Geary")) return(s)
  paste0(tolower(substring(s, 1, 1)), substring(s, 2))
}

#' Turn an MSigDB / GO gene-set id into a readable label
#'
#' MSigDB names arrive as \code{HALLMARK_TGF_BETA_SIGNALING}: shouting, prefixed
#' with the collection, and underscore separated. Printed straight onto a
#' heatmap axis they are unreadable at 7 pt. Drop the collection prefix, split on
#' underscores and lower-case everything except acronyms and tokens carrying a
#' digit (MYC, TGF, G2M, V1), then capitalise the first word.
#'
#' @param x Character vector of gene-set identifiers.
#' @return Character vector of the same length.
#' @keywords internal
#' @noRd
.pretty_gene_set <- function(x) {
  keep_upper <- c("DNA", "RNA", "MYC", "TGF", "TNF", "TNFA", "NFKB", "MTOR",
                  "MTORC", "STAT", "JAK", "KRAS", "EMT", "UPR", "ROS", "IFN",
                  "WNT", "PI3K", "AKT", "ATP", "UV", "ER", "GPCR", "MHC",
                  "MAPK", "NADH", "TCA", "IL", "TP53", "PTEN", "RB", "BMP")
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return(s)
    s <- sub("^(HALLMARK|GOBP|GOCC|GOMF|GO|KEGG|REACTOME|BIOCARTA|PID|WP|HP|CP)_",
             "", s)
    toks <- strsplit(gsub("[._]+", " ", s), "\\s+")[[1]]
    toks <- toks[nzchar(toks)]
    if (length(toks) == 0L) return(s)
    toks <- vapply(toks, function(t) {
      if (grepl("[0-9]", t) || toupper(t) %in% keep_upper) toupper(t)
      else tolower(t)
    }, character(1), USE.NAMES = FALSE)
    out <- paste(toks, collapse = " ")
    paste0(toupper(substring(out, 1, 1)), substring(out, 2))
  }, character(1), USE.NAMES = FALSE)
}

#' Sequential grey-to-dark-red ramp for strictly positive in-situ quantities
#'
#' The package's diverging ramp (\code{scale_*_spaomni_c}) puts white at the
#' midpoint of the observed range, which is meaningless for a quantity that
#' cannot go below zero -- expression, a CNV burden, a summed interaction score.
#' Those get this sequential ramp instead, whose low end is the same grey the
#' spatial themes use for missing spots.
#'
#' @param n Number of colours to interpolate (default 256).
#' @return Character vector of hex colours.
#' @keywords internal
#' @noRd
.insitu_ramp <- function(n = 256L) {
  # Light grey (absent) through sand and coral to wine: the low end reads as
  # "nothing here" on a white page instead of the mid-grey of the previous
  # ramp, which looked like a measured value.
  grDevices::colorRampPalette(
    c("#E6E6E6", "#F3D9B9", "#EFAE7F", "#DD7558", "#B8413F", "#7E1E2E"),
    space = "Lab")(n)
}
