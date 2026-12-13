#' @title Multi-Omics Integration for Spatial Transcriptomics and Spatial Proteomics
#' @description Functions for integrating ST and SP data, including coordinate registration,
#'   sample matching, marker mapping, and joint analysis of spatial domains and niches.
#' @importFrom ggplot2 aes annotate geom_col geom_point geom_tile geom_violin ggplot labs theme_void
#' @importFrom stats cor.test dist
#' @importFrom utils combn
#' @name multiomics_integration
NULL

# ============================================================================
# REGISTRATION AND ALIGNMENT
# ============================================================================

#' Register Coordinates Between Spatial Transcriptomics and Spatial Proteomics
#'
#' Performs coordinate registration/alignment between ST and SP data using manual,
#' landmark-based, or iterative closest point (ICP) methods. Aligned coordinates are
#' stored in the object geometries.
#'
#' @param st_obj Seurat object with spatial data (ST)
#' @param sp_obj Seurat object with spatial data (SP)
#' @param method Registration method: "manual" (affine transform), "landmarks" (landmark-based),
#'   or "ICP" (iterative closest point)
#' @param landmarks Optional list with elements "st_landmarks" and "sp_landmarks"
#'   containing coordinate matrices for landmark-based registration
#' @param affine_matrix Optional 3x3 affine transformation matrix for manual method
#'
#' @return List with elements:
#'   - st_coords_aligned: Aligned ST coordinates
#'   - sp_coords_aligned: Aligned SP coordinates
#'   - transformation: Transformation matrix/parameters
#'   - method: Method used for registration
#'
#' @export
#' @examples
#' \dontrun{
#' # ICP-based registration
#' reg_result <- mo_register_coords(st_obj, sp_obj, method = "ICP")
#' }
mo_register_coords <- function(st_obj, sp_obj, method = c("manual", "landmarks", "ICP"),
                                landmarks = NULL, affine_matrix = NULL) {
  method <- match.arg(method)
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  # x/y only: .get_spatial_coords() also returns any `spatial*` metadata
  # columns, which would silently enter the affine algebra below.
  st_coords <- as.matrix(.get_spatial_coords(st_obj)[, c("x", "y"), drop = FALSE])
  sp_coords <- as.matrix(.get_spatial_coords(sp_obj)[, c("x", "y"), drop = FALSE])
  st_coords <- st_coords[stats::complete.cases(st_coords), , drop = FALSE]
  sp_coords <- sp_coords[stats::complete.cases(sp_coords), , drop = FALSE]

  if (nrow(st_coords) == 0L || nrow(sp_coords) == 0L) {
    stop("Spatial coordinates not found in objects.", call. = FALSE)
  }

  # Apply a 2x3 or 3x3 homogeneous transform to an n x 2 coordinate matrix.
  apply_affine <- function(xy, m) {
    m <- as.matrix(m)
    if (nrow(m) == 3L && ncol(m) == 3L) m <- m[1:2, , drop = FALSE]
    if (!identical(dim(m), c(2L, 3L))) {
      stop("'affine_matrix' must be 2x3 or 3x3 (homogeneous coordinates), got ",
           nrow(m), "x", ncol(m), ".", call. = FALSE)
    }
    out <- t(m %*% t(cbind(xy, 1)))
    dimnames(out) <- list(rownames(xy), c("x", "y"))
    out
  }

  # Landmarks may be given as matrices or data frames with x/y columns.
  as_xy <- function(z, what) {
    if (is.null(z)) stop(what, " is missing.", call. = FALSE)
    z <- as.data.frame(z)
    if (all(c("x", "y") %in% colnames(z))) {
      z <- z[, c("x", "y"), drop = FALSE]
    } else if (ncol(z) >= 2L) {
      z <- z[, 1:2, drop = FALSE]
      colnames(z) <- c("x", "y")
    } else {
      stop(what, " must have two coordinate columns (x, y).", call. = FALSE)
    }
    m <- as.matrix(z)
    mode(m) <- "numeric"
    m
  }

  aligned_result <- switch(method,
    manual = {
      if (is.null(affine_matrix)) {
        stop("affine_matrix required for manual method", call. = FALSE)
      }
      list(
        st_coords_aligned = apply_affine(st_coords, affine_matrix),
        sp_coords_aligned = sp_coords,
        transformation = as.matrix(affine_matrix),
        method = "manual"
      )
    },
    landmarks = {
      if (is.null(landmarks)) {
        # Derive landmarks from the tissue footprint of each modality: the
        # bounding-box corners plus the centroid. This makes the documented
        # call mo_register_coords(st, sp, method = "landmarks") work without
        # hand-picked points, and is exact when both modalities already share
        # a coordinate frame.
        anchors <- function(xy) {
          rx <- range(xy[, 1]); ry <- range(xy[, 2])
          rbind(
            c(rx[1], ry[1]), c(rx[2], ry[1]),
            c(rx[2], ry[2]), c(rx[1], ry[2]),
            c(mean(rx), mean(ry))
          )
        }
        landmarks <- list(st_landmarks = anchors(st_coords),
                          sp_landmarks = anchors(sp_coords))
        .msg("No landmarks supplied; derived 5 anchors (bounding-box corners + ",
             "centroid) from each modality's tissue footprint.")
      }

      src <- as_xy(landmarks$st_landmarks, "landmarks$st_landmarks")
      tgt <- as_xy(landmarks$sp_landmarks, "landmarks$sp_landmarks")
      if (nrow(src) != nrow(tgt)) {
        stop("st_landmarks and sp_landmarks must have the same number of rows.",
             call. = FALSE)
      }
      if (nrow(src) < 3L) {
        stop("At least 3 landmark pairs are required for an affine fit.",
             call. = FALSE)
      }

      # Least-squares affine fit: solve  [src 1] %*% B = tgt   (B is 3x2),
      # then transpose to the 2x3 form used by apply_affine().
      src_aug <- cbind(src, 1)
      B <- qr.solve(src_aug, tgt)
      transform <- t(B)
      dimnames(transform) <- list(c("x", "y"), c("x", "y", "intercept"))

      st_aligned <- apply_affine(st_coords, transform)
      residual <- sqrt(mean(rowSums((apply_affine(src, transform) - tgt)^2)))
      .msg("Landmark affine fit RMSE: ", signif(residual, 4))

      list(
        st_coords_aligned = st_aligned,
        sp_coords_aligned = sp_coords,
        transformation = transform,
        rmse = residual,
        landmarks = landmarks,
        method = "landmarks"
      )
    },
    ICP = {
      result <- .icp_align(st_coords, sp_coords, max_iter = 50, tolerance = 1e-5)
      aligned <- result$source_aligned
      dimnames(aligned) <- list(rownames(st_coords), c("x", "y"))
      .msg("ICP converged after ", result$iterations,
           " iteration(s); RMSE = ", signif(result$rmse, 4))
      list(
        st_coords_aligned = aligned,
        sp_coords_aligned = sp_coords,
        transformation = result$transform,
        rmse = result$rmse,
        iterations = result$iterations,
        method = "ICP"
      )
    }
  )

  .msg("Coordinate registration completed using the ", method, " method")
  return(aligned_result)
}

# ============================================================================
# SAMPLE MATCHING
# ============================================================================

#' Match ST and SP Samples
#'
#' Matches ST and SP data from the same or serial sections based on coordinate
#' proximity or metadata annotations.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param match_by Matching criterion: "coords" (spatial proximity) or "metadata"
#'   (metadata-based)
#' @param coord_dist_threshold Distance threshold for coordinate-based matching
#' @param metadata_col Optional metadata column for matching
#'
#' @return Data frame with columns:
#'   - st_cell: ST cell/spot identifier
#'   - sp_cell: Matched SP cell/spot identifier
#'   - distance: Distance between matched pairs (if coord-based)
#'
#' @export
#' @examples
#' \dontrun{
#' matched <- mo_match_samples(st_obj, sp_obj, match_by = "coords")
#' }
mo_match_samples <- function(st_obj, sp_obj, match_by = c("coords", "metadata"),
                              coord_dist_threshold = 100, metadata_col = NULL) {
  match_by <- match.arg(match_by)
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  matched_pairs <- switch(match_by,
    coords = {
      # x/y only: .get_spatial_coords() also returns any `spatial*` metadata
      # columns, which differ between the two platforms and must not enter the
      # distance computation.
      st_xy <- as.matrix(.get_spatial_coords(st_obj)[, c("x", "y"), drop = FALSE])
      sp_xy <- as.matrix(.get_spatial_coords(sp_obj)[, c("x", "y"), drop = FALSE])

      ok_st <- stats::complete.cases(st_xy)
      ok_sp <- stats::complete.cases(sp_xy)
      if (!any(ok_st) || !any(ok_sp)) {
        stop("Spatial coordinates required for coordinate-based matching.",
             call. = FALSE)
      }
      st_xy <- st_xy[ok_st, , drop = FALSE]
      sp_xy <- sp_xy[ok_sp, , drop = FALSE]

      # Nearest-neighbour query via a kd-tree. The previous implementation
      # materialised an (n_st + n_sp)^2 distance matrix, which is ~22 GB for a
      # 30k-cell ST section against a 22k-cell CODEX section.
      .check_package("FNN", "mo_match_samples")
      nn <- FNN::get.knnx(sp_xy, st_xy, k = 1, algorithm = "kd_tree")
      dists <- nn$nn.dist[, 1]
      idx <- nn$nn.index[, 1]

      keep <- is.finite(dists) & dists <= coord_dist_threshold
      data.frame(
        st_cell  = rownames(st_xy)[keep],
        sp_cell  = rownames(sp_xy)[idx[keep]],
        distance = dists[keep],
        stringsAsFactors = FALSE
      )
    },
    metadata = {
      if (is.null(metadata_col)) {
        stop("metadata_col required for metadata-based matching", call. = FALSE)
      }
      if (!metadata_col %in% colnames(st_obj@meta.data) ||
          !metadata_col %in% colnames(sp_obj@meta.data)) {
        stop("Metadata column '", metadata_col,
             "' not found in both objects.", call. = FALSE)
      }

      # Join on the shared label instead of expand.grid(): the cross product of
      # 30k x 22k cells is 6.6e8 rows and cannot be allocated.
      st_df <- data.frame(st_cell = colnames(st_obj),
                          .key = as.character(st_obj@meta.data[[metadata_col]]),
                          stringsAsFactors = FALSE)
      sp_df <- data.frame(sp_cell = colnames(sp_obj),
                          .key = as.character(sp_obj@meta.data[[metadata_col]]),
                          stringsAsFactors = FALSE)
      st_df <- st_df[!is.na(st_df$.key), , drop = FALSE]
      sp_df <- sp_df[!is.na(sp_df$.key), , drop = FALSE]

      # one SP partner per ST cell, drawn from the same label group
      sp_split <- split(sp_df$sp_cell, sp_df$.key)
      shared <- intersect(st_df$.key, names(sp_split))
      if (length(shared) == 0L) {
        data.frame(st_cell = character(0), sp_cell = character(0),
                   stringsAsFactors = FALSE)
      } else {
        st_df <- st_df[st_df$.key %in% shared, , drop = FALSE]
        partner <- vapply(seq_len(nrow(st_df)), function(i) {
          pool <- sp_split[[st_df$.key[i]]]
          pool[((i - 1L) %% length(pool)) + 1L]
        }, character(1))
        data.frame(st_cell = st_df$st_cell, sp_cell = partner,
                   label = st_df$.key, stringsAsFactors = FALSE)
      }
    }
  )

  if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
    matched_pairs <- data.frame(st_cell = character(0), sp_cell = character(0),
                                distance = numeric(0), stringsAsFactors = FALSE)
    .msg("warn", "No matched pairs found (try a larger coord_dist_threshold).")
  } else {
    .msg("Found ", nrow(matched_pairs), " matched ST-SP pairs")
  }

  matched_pairs
}

# ============================================================================
# MARKER MAPPING
# ============================================================================

#' Map RNA Markers to Protein Markers
#'
#' Maps RNA gene markers to protein markers using gene-protein name matching,
#' with support for multiple species (human, mouse, etc.).
#'
#' @param st_markers Character vector of RNA gene names from ST, or a
#'   \code{FindAllMarkers()}-style data frame with a \code{gene} column
#' @param sp_markers Character vector of protein names from SP, or a marker
#'   data frame with a \code{gene}/\code{feature} column
#' @param species Species for marker mapping: "human" or "mouse"
#'
#' @return Data frame with columns:
#'   - rna_marker: RNA gene name
#'   - protein_marker: Matched protein name
#'   - match_type: Type of match ("exact", "alias", "fuzzy", "unmatched")
#'
#' @details
#' Matching proceeds in three tiers. A case-insensitive equality test catches the
#' antibodies named after their gene (CD68, FOXP3). A built-in alias table then
#' covers the CD nomenclature, which no string metric can recover — MS4A1 is
#' sold as CD20, ACTA2 as SMA, the keratins as Pan-Cytokeratin. Only then is a
#' truncation accepted, and only when the antibody name is a prefix of the symbol
#' followed by a single letter -- an isoform suffix. CD8 therefore matches CD8A,
#' while SMA does not match SMAD4 and CD4 does not match CD40.
#'
#' Pass the result to \code{\link{mo_rna_protein_correlation}}; its unmatched
#' rows carry \code{NA} and are dropped there.
#'
#' @export
#' @examples
#' \dontrun{
#' marker_map <- mo_map_markers(c("EGFR", "TP53"), c("EGFR", "p53"), species = "human")
#' }
mo_map_markers <- function(st_markers, sp_markers, species = "human") {
  if (!species %in% c("human", "mouse")) {
    stop("species must be 'human' or 'mouse'")
  }

  st_markers <- .mo_marker_names(st_markers, "st_markers")
  sp_markers <- .mo_marker_names(sp_markers, "sp_markers")

  # Initialize mapping table
  mapping <- data.frame(
    rna_marker = st_markers,
    protein_marker = NA_character_,
    match_type = NA_character_,
    stringsAsFactors = FALSE
  )

  sp_lower <- tolower(sp_markers)
  alias_tab <- .mo_marker_aliases()

  # Exact matching (case-insensitive)
  for (i in seq_along(st_markers)) {
    gene <- tolower(st_markers[i])
    exact_matches <- which(sp_lower == gene)

    if (length(exact_matches) > 0) {
      mapping$protein_marker[i] <- sp_markers[exact_matches[1]]
      mapping$match_type[i] <- "exact"
      next
    }

    # Antibodies are named in CD nomenclature far more often than in HGNC
    # symbols, and no amount of string distance turns MS4A1 into CD20.
    alias_hit <- integer(0)
    aliases <- alias_tab[[toupper(st_markers[i])]]
    if (!is.null(aliases)) alias_hit <- which(sp_lower %in% tolower(aliases))
    if (length(alias_hit) > 0) {
      mapping$protein_marker[i] <- sp_markers[alias_hit[1]]
      mapping$match_type[i] <- "alias"
      next
    }

    # Last resort: the antibody name is a truncation of the symbol, as "CD8" is
    # of CD8A. The extra character must be a letter -- an isoform suffix -- so
    # that SMAD4 is not read as SMA and CD40 is not read as CD4.
    fuzzy <- which(startsWith(gene, sp_lower) &
                     nchar(sp_lower) >= 3L &
                     nchar(gene) - nchar(sp_lower) == 1L &
                     grepl("[a-z]$", gene))

    if (length(fuzzy) > 0) {
      best <- fuzzy[which.max(nchar(sp_lower[fuzzy]))]
      mapping$protein_marker[i] <- sp_markers[best]
      mapping$match_type[i] <- "fuzzy"
    } else {
      mapping$match_type[i] <- "unmatched"
    }
  }

  .msg(paste(
    "Marker mapping complete:",
    sum(mapping$match_type == "exact"), "exact,",
    sum(mapping$match_type == "alias"), "alias,",
    sum(mapping$match_type == "fuzzy"), "fuzzy,",
    sum(mapping$match_type == "unmatched"), "unmatched"
  ))

  return(mapping)
}

# HGNC symbol -> antibody names commonly printed on an imaging panel. Only the
# aliases that no string match can recover are listed; anything that already
# matches case-insensitively is handled by the exact tier.
.mo_marker_aliases <- function() {
  list(
    MS4A1    = "CD20",       NCAM1  = "CD56",      ITGAX   = "CD11c",
    ITGAM    = "CD11b",      PTPRC  = "CD45",      PECAM1  = "CD31",
    ACTA2    = c("SMA", "alpha-SMA", "aSMA"),
    HLA_DRA  = "HLA-DR",
    `HLA-DRA` = "HLA-DR",    `HLA-DRB1` = "HLA-DR",
    KRT8     = c("Pan-Cytokeratin", "PanCK", "CK"),
    KRT18    = c("Pan-Cytokeratin", "PanCK", "CK"),
    KRT19    = c("Pan-Cytokeratin", "PanCK", "CK"),
    KRT5     = c("Pan-Cytokeratin", "PanCK", "CK"),
    EPCAM    = c("Ep-CAM", "BerEP4"),
    MKI67    = c("Ki-67", "Ki67"),
    VIM      = "Vimentin",   SDC1   = "CD138",     TFRC    = "CD71",
    FCGR3A   = "CD16",       IL2RA  = "CD25",      NT5E    = "CD73",
    ENTPD1   = "CD39",       MCAM   = "CD146",     THY1    = "CD90",
    ENG      = "CD105",      ANPEP  = "CD13",      TNFRSF8 = "CD30",
    CD274    = "PD-L1",      PDCD1  = "PD-1",      CTLA4   = "CD152",
    LAMP1    = "CD107a",     CD3D   = c("CD3", "CD3e"),
    CD3G     = c("CD3", "CD3e"), CD8B = "CD8"
  )
}

# Marker inputs arrive either as a bare character vector or as a FindAllMarkers()
# table; take the feature column in the latter case so the caller does not have
# to remember which.
.mo_marker_names <- function(x, arg) {
  if (is.data.frame(x)) {
    col <- intersect(c("gene", "feature", "features", "protein", "marker"),
                     colnames(x))
    if (length(col) == 0) {
      stop(arg, " is a data.frame with no 'gene'/'feature' column; pass a ",
           "character vector of marker names instead.", call. = FALSE)
    }
    x <- x[[col[1]]]
  }
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0) stop("No usable marker names in ", arg, ".", call. = FALSE)
  x
}

# mo_map_markers() names its columns rna_marker/protein_marker; a hand-written
# pair table usually uses rna_gene/protein_name. Accept either.
.mo_pair_columns <- function(df) {
  if (!is.data.frame(df)) {
    stop("gene_protein_pairs must be a data.frame of RNA/protein pairs.",
         call. = FALSE)
  }
  rna <- intersect(c("rna_gene", "rna_marker", "gene"), colnames(df))
  prot <- intersect(c("protein_name", "protein_marker", "protein"), colnames(df))
  if (length(rna) == 0 || length(prot) == 0) {
    stop("gene_protein_pairs needs an RNA column (rna_gene/rna_marker) and a ",
         "protein column (protein_name/protein_marker); found: ",
         paste(colnames(df), collapse = ", "), call. = FALSE)
  }
  out <- data.frame(
    rna_gene = as.character(df[[rna[1]]]),
    protein_name = as.character(df[[prot[1]]]),
    stringsAsFactors = FALSE
  )
  keep <- !is.na(out$rna_gene) & !is.na(out$protein_name) &
    nzchar(out$rna_gene) & nzchar(out$protein_name)
  out[keep, , drop = FALSE]
}

# ============================================================================
# RNA-PROTEIN CORRELATION
# ============================================================================

#' Calculate RNA-Protein Expression Correlation
#'
#' Calculates correlation between matched RNA and protein expression pairs
#' across spatial samples.
#'
#' @param st_obj Seurat object with ST expression data
#' @param sp_obj Seurat object with SP expression data
#' @param gene_protein_pairs Data frame of RNA/protein pairs. Either the
#'   \code{rna_marker}/\code{protein_marker} table returned by
#'   \code{\link{mo_map_markers}} or a hand-written frame with columns
#'   \code{rna_gene} and \code{protein_name}. Rows with no protein are dropped.
#' @param method Correlation method: "pearson" or "spearman"
#' @param matched_pairs Data frame of spatially matched observations from
#'   \code{\link{mo_match_samples}}, with columns \code{st_cell} and
#'   \code{sp_cell}. Required.
#'
#' @return List with:
#'   \itemize{
#'     \item \code{correlation_matrix}: the input pairs plus \code{correlation},
#'       \code{p_value}, \code{p_adjust} and \code{n} columns
#'     \item \code{p_values}: the raw p-values
#'     \item \code{expression}: the paired RNA and protein vectors actually
#'       correlated, for \code{\link{plot_mo_correlation_scatter}}
#'     \item \code{method}: the correlation method used
#'   }
#'
#' @details
#' A correlation is only defined over paired observations. ST spots and SP cells
#' are different objects measured on different grids, so the two modalities must
#' first be put in register with \code{\link{mo_match_samples}}; correlating the
#' raw column orders compares spot 1 with cell 1 for no reason, and fails outright
#' once the two objects differ in size.
#'
#' @export
#' @examples
#' \dontrun{
#' pairs <- mo_match_samples(st_obj, sp_obj)
#' gp <- data.frame(rna_gene = "EGFR", protein_name = "EGFR")
#' corr <- mo_rna_protein_correlation(st_obj, sp_obj, gp, matched_pairs = pairs)
#' }
mo_rna_protein_correlation <- function(st_obj, sp_obj, gene_protein_pairs,
                                        method = c("pearson", "spearman"),
                                        matched_pairs = NULL) {
  method <- match.arg(method)
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
    stop("mo_rna_protein_correlation() needs matched_pairs: RNA and protein are ",
         "measured on different observations. Run mo_match_samples(st_obj, sp_obj) ",
         "and pass the result.", call. = FALSE)
  }

  st_idx <- match(matched_pairs$st_cell, colnames(st_obj))
  sp_idx <- match(matched_pairs$sp_cell, colnames(sp_obj))
  valid <- !is.na(st_idx) & !is.na(sp_idx)
  st_idx <- st_idx[valid]
  sp_idx <- sp_idx[valid]
  if (length(st_idx) < 3L) {
    stop("Only ", length(st_idx), " usable ST-SP pair(s); need at least 3.",
         call. = FALSE)
  }

  # Whole-matrix extraction: .get_expression() takes a mandatory `features`
  # argument, and the pairs table names features in both modalities anyway.
  st_expr <- .get_st_assay_data(st_obj, layer = "data")[, st_idx, drop = FALSE]
  sp_expr <- .get_st_assay_data(sp_obj, layer = "data")[, sp_idx, drop = FALSE]

  # Unmatched rows of a mo_map_markers() table carry NA in the protein column;
  # they name no pair and are dropped rather than reported as a failed test.
  gene_protein_pairs <- .mo_pair_columns(gene_protein_pairs)
  if (nrow(gene_protein_pairs) == 0) {
    stop("gene_protein_pairs contains no RNA-protein pair with both names set. ",
         "mo_map_markers() leaves protein_marker NA for unmatched genes.",
         call. = FALSE)
  }

  n_pairs <- nrow(gene_protein_pairs)
  correlations <- rep(NA_real_, n_pairs)
  p_values <- rep(NA_real_, n_pairs)
  n_used <- rep(NA_integer_, n_pairs)
  expr_records <- vector("list", n_pairs)

  for (i in seq_len(n_pairs)) {
    gene <- gene_protein_pairs$rna_gene[i]
    protein <- gene_protein_pairs$protein_name[i]

    if (!gene %in% rownames(st_expr) || !protein %in% rownames(sp_expr)) next

    st_vec <- as.numeric(st_expr[gene, ])
    sp_vec <- as.numeric(sp_expr[protein, ])

    # cor.test() errors on a constant vector; a marker absent from these spots
    # simply has no correlation to report. isTRUE() keeps an all-NA feature,
    # whose sd() is itself NA, out of the if().
    if (!isTRUE(stats::sd(st_vec, na.rm = TRUE) > 0) ||
        !isTRUE(stats::sd(sp_vec, na.rm = TRUE) > 0)) next

    test <- suppressWarnings(stats::cor.test(st_vec, sp_vec, method = method))
    correlations[i] <- unname(test$estimate)
    p_values[i] <- test$p.value
    n_used[i] <- length(st_vec)
    expr_records[[i]] <- data.frame(
      rna_gene = gene, protein_name = protein,
      rna = st_vec, protein = sp_vec, stringsAsFactors = FALSE
    )
  }

  result <- list(
    correlation_matrix = cbind(
      gene_protein_pairs,
      correlation = correlations,
      p_value = p_values,
      p_adjust = stats::p.adjust(p_values, method = "BH"),
      n = n_used
    ),
    p_values = p_values,
    expression = do.call(rbind, expr_records),
    method = method
  )

  .msg(sprintf("RNA-protein correlation computed for %d of %d pair(s) over %d matched observation(s)",
               sum(!is.na(correlations)), n_pairs, length(st_idx)))
  return(result)
}

# ============================================================================
# JOINT EMBEDDING
# ============================================================================

#' Joint Dimensionality Reduction of ST and SP Data
#'
#' Performs joint dimensionality reduction integrating both ST and SP data
#' using WNN (weighted nearest neighbor), concatenation, or harmony methods.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param method Integration method: "WNN", "concatenate", or "harmony"
#' @param dims_rna Dimensions to use from RNA (ST) reductions
#' @param dims_protein Dimensions to use from protein (SP) reductions
#' @param matched_pairs data.frame of spatially matched ST-SP pairs from
#'   \code{\link{mo_match_samples}}, with columns \code{st_cell} and
#'   \code{sp_cell}. Required for \code{method = "WNN"}.
#'
#' @details
#' \code{"WNN"} is only defined for two modalities measured on the same
#' observations, so it requires \code{matched_pairs}: the matched SP profiles are
#' carried onto their paired ST spots as a "Protein" assay, each modality gets
#' its own PCA ("pca" and "apca"), and the modality weights are learned by
#' \code{Seurat::FindMultiModalNeighbors()}. The result therefore covers the
#' matched spots only. \code{"concatenate"} and \code{"harmony"} keep every spot
#' and cell as separate observations and need no pairing.
#'
#' @return Seurat object containing joint reduction and integration results
#'
#' @export
#' @examples
#' \dontrun{
#' pairs <- mo_match_samples(st_obj, sp_obj, match_by = "coords")
#' joint_obj <- mo_joint_embedding(st_obj, sp_obj, method = "WNN",
#'                                 matched_pairs = pairs)
#' }
mo_joint_embedding <- function(st_obj, sp_obj, method = c("WNN", "concatenate", "harmony"),
                                dims_rna = 1:30, dims_protein = 1:20,
                                matched_pairs = NULL) {
  method <- match.arg(method)
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  if (method == "WNN") {
    .check_package("Seurat")
    # WNN weights two modalities measured on the SAME cells. ST spots and SP
    # cells are different observations, so the old code -- one modality per
    # FindMultiModalNeighbors() call, then a merge of disjoint cells -- was not
    # WNN in any sense. Build the paired object the method actually requires.
    if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
      stop("method = 'WNN' needs matched_pairs: weighted-nearest-neighbour ",
           "integration weights two modalities measured on the same cells, and ",
           "ST spots and SP cells are separate observations until they are ",
           "paired. Run mo_match_samples() and pass the result, or use ",
           "method = 'concatenate' / 'harmony'.", call. = FALSE)
    }

    st_idx <- match(matched_pairs$st_cell, colnames(st_obj))
    sp_idx <- match(matched_pairs$sp_cell, colnames(sp_obj))
    valid <- !is.na(st_idx) & !is.na(sp_idx)
    # One ST spot can be the nearest neighbour of several SP cells; keep the
    # first pairing per spot so the joint object has one column per spot.
    valid <- valid & !duplicated(ifelse(valid, st_idx, NA))
    if (sum(valid) < 10L) {
      stop("Only ", sum(valid), " usable ST-SP pair(s); WNN needs a workable ",
           "number of paired observations.", call. = FALSE)
    }
    .msg("Building a paired RNA + protein object from ", sum(valid),
         " matched ST-SP pair(s)...")

    st_assay <- Seurat::DefaultAssay(st_obj)
    joint_obj <- subset(st_obj, cells = colnames(st_obj)[st_idx[valid]])
    prot <- Seurat::GetAssayData(sp_obj, assay = Seurat::DefaultAssay(sp_obj),
                                 layer = "data")[, sp_idx[valid], drop = FALSE]
    colnames(prot) <- colnames(joint_obj)
    joint_obj[["Protein"]] <- SeuratObject::CreateAssay5Object(data = prot)

    if (!"pca" %in% Seurat::Reductions(joint_obj)) {
      joint_obj <- Seurat::RunPCA(joint_obj, verbose = FALSE)
    }
    # The protein panel has a few dozen markers, so the protein PCA is capped by
    # the panel size rather than by dims_protein.
    n_prot <- nrow(prot)
    npcs_prot <- max(2L, min(max(dims_protein), n_prot - 1L))
    Seurat::DefaultAssay(joint_obj) <- "Protein"
    Seurat::VariableFeatures(joint_obj) <- rownames(prot)
    joint_obj <- Seurat::ScaleData(joint_obj, verbose = FALSE)
    joint_obj <- Seurat::RunPCA(joint_obj, npcs = npcs_prot,
                                approx = .pca_use_approx(npcs_prot, n_prot,
                                                         ncol(joint_obj)),
                                reduction.name = "apca", reduction.key = "aPC_",
                                verbose = FALSE)
    # Restore the RNA assay the caller was working in. Hard-coding "Spatial"
    # here leaves an SCT-normalised object pointing at a raw-counts assay whose
    # data layer is empty, and every downstream feature lookup then silently
    # falls back to counts.
    Seurat::DefaultAssay(joint_obj) <- st_assay

    dims_protein <- seq_len(min(max(dims_protein), npcs_prot))
    dims_rna <- seq_len(min(max(dims_rna), ncol(joint_obj[["pca"]])))

    joint_obj <- Seurat::FindMultiModalNeighbors(
      joint_obj,
      reduction.list = list("pca", "apca"),
      dims.list = list(dims_rna, dims_protein),
      verbose = FALSE
    )

    joint_obj <- Seurat::RunUMAP(joint_obj, nn.name = "weighted.nn",
                                 reduction.name = "wnn.umap",
                                 reduction.key = "wnnUMAP_", verbose = FALSE)
  } else {
    # "concatenate" and "harmony" share the same construction: each modality is
    # reduced on its own features, the two embeddings are stacked into one
    # latent space, and the cells are merged into a single object. Harmony then
    # additionally removes the modality offset from that space.
    st_obj <- .mo_ensure_pca(st_obj, max(dims_rna), "ST")
    sp_obj <- .mo_ensure_pca(sp_obj, max(dims_protein), "SP")

    st_pca <- Seurat::Embeddings(st_obj, "pca")
    sp_pca <- Seurat::Embeddings(sp_obj, "pca")

    # Concatenate with dimension matching: the joint space can only be as wide
    # as the narrower modality, which for a protein panel is a handful of PCs.
    n_dims <- min(ncol(st_pca), ncol(sp_pca), max(dims_rna), max(dims_protein))
    concat_mat <- rbind(st_pca[, seq_len(n_dims), drop = FALSE],
                        sp_pca[, seq_len(n_dims), drop = FALSE])

    # The two modalities are on different scales, so the one with the larger
    # variance would otherwise dominate every downstream distance.
    concat_mat[seq_len(ncol(st_obj)), ] <-
      scale(concat_mat[seq_len(ncol(st_obj)), , drop = FALSE])
    concat_mat[-seq_len(ncol(st_obj)), ] <-
      scale(concat_mat[-seq_len(ncol(st_obj)), , drop = FALSE])
    concat_mat[!is.finite(concat_mat)] <- 0

    joint_obj <- merge(st_obj, sp_obj, add.cell.ids = c("ST", "SP"))

    # merge() prefixes the barcodes, so the embedding rows are renamed to match.
    # They are then reordered onto the merged object's own column order rather
    # than assumed to follow it: a silent transposition here would misassign
    # every observation's coordinates without erroring.
    rownames(concat_mat) <- c(paste0("ST_", colnames(st_obj)),
                              paste0("SP_", colnames(sp_obj)))
    modality <- stats::setNames(
      c(rep("ST", ncol(st_obj)), rep("SP", ncol(sp_obj))), rownames(concat_mat))
    ord <- match(colnames(joint_obj), rownames(concat_mat))
    if (anyNA(ord)) {
      stop("merge() produced cell names that do not match either modality; ",
           "cannot align the joint embedding.", call. = FALSE)
    }
    concat_mat <- concat_mat[ord, , drop = FALSE]
    joint_obj$modality <- unname(modality[ord])
    colnames(concat_mat) <- paste0("jointPC_", seq_len(n_dims))
    joint_obj[["joint_pca"]] <- Seurat::CreateDimReducObject(
      embeddings = concat_mat,
      key = "jointPC_",
      assay = Seurat::DefaultAssay(joint_obj)
    )

    reduction_use <- "joint_pca"
    if (method == "harmony") {
      .check_package("harmony")
      # Harmony corrects an existing embedding; it cannot run a PCA over the
      # merged object, because after merging two different assays each cell has
      # data in only one of them.
      # project.dim = TRUE would post-multiply the assay's scale.data by the
      # corrected embedding to get feature loadings. joint_pca is built from two
      # separate PCAs and has no loadings in the merged object's feature space,
      # so the projection is not conformable -- and would be meaningless if it
      # were.
      joint_obj <- harmony::RunHarmony(joint_obj, group.by.vars = "modality",
                                       reduction.use = "joint_pca",
                                       reduction.save = "harmony",
                                       project.dim = FALSE,
                                       verbose = FALSE)
      reduction_use <- "harmony"
    }

    joint_obj <- Seurat::RunUMAP(joint_obj, reduction = reduction_use,
                                 dims = seq_len(n_dims), verbose = FALSE)
  }

  .msg(paste("Joint embedding computed using", method, "method"))
  return(joint_obj)
}

#' Ensure an object carries a usable PCA
#'
#' Runs \code{RunPCA} if the object has no "pca" reduction, or if the existing
#' one is too narrow for the requested dimensions.
#'
#' @param obj Seurat object
#' @param n_dims Number of dimensions the caller needs
#' @param label Modality label used in messages
#'
#' @return The object with a "pca" reduction of at least \code{n_dims} columns
#'
#' @details
#' A protein panel carries a few dozen features and usually has neither variable
#' features nor scaled data set, so a bare \code{RunPCA()} aborts with "No
#' variable features". Every feature in such a panel is informative, so all of
#' them are used, and the number of components is capped below the rank of the
#' matrix -- \code{RunPCA} cannot return more components than \code{n - 1}.
#'
#' @keywords internal
.mo_ensure_pca <- function(obj, n_dims, label = "object") {
  assay <- Seurat::DefaultAssay(obj)

  if ("pca" %in% Seurat::Reductions(obj) &&
      ncol(Seurat::Embeddings(obj, "pca")) >= n_dims) {
    return(obj)
  }

  if (length(Seurat::VariableFeatures(obj)) == 0) {
    n_feat <- nrow(obj[[assay]])
    if (n_feat <= 200) {
      # Small panel: every marker was chosen deliberately, so keep them all.
      Seurat::VariableFeatures(obj) <- rownames(obj[[assay]])
    } else {
      obj <- Seurat::FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
    }
  }

  scaled <- tryCatch(nrow(Seurat::GetAssayData(obj, assay = assay, layer = "scale.data")),
                     error = function(e) 0L)
  if (is.null(scaled) || scaled == 0L) {
    obj <- Seurat::ScaleData(obj, features = Seurat::VariableFeatures(obj),
                             verbose = FALSE)
  }

  npcs <- max(2L, min(n_dims, length(Seurat::VariableFeatures(obj)) - 1L,
                      ncol(obj) - 1L))
  .msg(sprintf("Computing %d PC(s) for the %s modality", npcs, label))
  # The protein modality brings a panel, not a transcriptome, so the truncated
  # solver is the wrong tool for it; see .pca_use_approx().
  Seurat::RunPCA(obj, npcs = npcs, verbose = FALSE,
                 approx = .pca_use_approx(npcs, length(Seurat::VariableFeatures(obj)),
                                          ncol(obj)))
}


# ============================================================================
# JOINT DOMAIN IDENTIFICATION
# ============================================================================

#' Identify Joint Spatial Domains
#'
#' Identifies spatial domains from integrated ST and SP data.
#'
#' @param joint_obj Seurat object containing joint integration results
#' @param resolution Resolution parameter for community detection
#' @param method Clustering method: "louvain" or "leiden"
#' @param reduction Joint reduction to cluster on. The default picks whatever
#'   \code{\link{mo_joint_embedding}} produced ("weighted.nn" for WNN, otherwise
#'   "joint_pca", "harmony" or "pca").
#' @param dims Dimensions of \code{reduction} to use; defaults to all of them.
#'
#' @details
#' Clustering runs on the joint embedding, not on its 2D UMAP projection. UMAP
#' coordinates are a visualisation of the neighbourhood structure and discard
#' most of it, so clusters called on two UMAP axes reflect the layout algorithm
#' as much as the data.
#'
#' @return Seurat object with "joint_domain" added to metadata
#'
#' @export
#' @examples
#' \dontrun{
#' joint_obj <- mo_joint_domain(joint_obj, resolution = 0.8)
#' }
mo_joint_domain <- function(joint_obj, resolution = 0.8, method = c("louvain", "leiden"),
                            reduction = NULL, dims = NULL) {
  method <- match.arg(method)
  .validate_seurat(joint_obj)

  algorithm <- if (method == "leiden") 4L else 1L
  cluster_seed <- .cluster_random_seed(algorithm = algorithm)

  # WNN stores its own graph; anything else clusters on the joint reduction.
  use_wnn <- is.null(reduction) && "wsnn" %in% names(joint_obj@graphs)
  if (use_wnn) {
    .msg("Clustering on the WNN graph...")
    joint_obj <- Seurat::FindClusters(
      joint_obj, graph.name = "wsnn", resolution = resolution,
      algorithm = algorithm, random.seed = cluster_seed, verbose = FALSE
    )
  } else {
    if (is.null(reduction)) {
      available <- Seurat::Reductions(joint_obj)
      reduction <- intersect(c("joint_pca", "harmony", "pca"), available)[1]
      if (is.na(reduction)) {
        stop("No joint reduction found on the object. Run mo_joint_embedding() ",
             "first, or name one with `reduction`.", call. = FALSE)
      }
    }
    if (!reduction %in% Seurat::Reductions(joint_obj)) {
      stop("Reduction '", reduction, "' not found on the object.", call. = FALSE)
    }
    n_avail <- ncol(joint_obj[[reduction]])
    if (is.null(dims)) {
      dims <- seq_len(n_avail)
    } else {
      dims <- dims[dims <= n_avail]
    }
    .msg("Clustering on reduction '", reduction, "' (", length(dims), " dims)...")
    joint_obj <- Seurat::FindNeighbors(joint_obj, reduction = reduction,
                                       dims = dims, verbose = FALSE)
    joint_obj <- Seurat::FindClusters(
      joint_obj, resolution = resolution, algorithm = algorithm,
      random.seed = cluster_seed, verbose = FALSE
    )
  }

  # Rename clusters to joint_domain
  if ("seurat_clusters" %in% colnames(joint_obj@meta.data)) {
    joint_obj$joint_domain <- joint_obj$seurat_clusters
  }

  .msg(paste("Joint domains identified using", method, "method"))
  return(joint_obj)
}

# ============================================================================
# JOINT NICHE IDENTIFICATION
# ============================================================================

#' Identify Joint Spatial Niches
#'
#' Defines spatial niches from integrated ST and SP data based on spatial
#' neighborhoods and multi-omics signatures.
#'
#' @param joint_obj Seurat object with joint integration and spatial coordinates
#' @param group_by Column name for grouping (cell type, domain, etc.)
#' @param k Number of neighbors for niche definition
#' @param n_niches Optional number of niches to identify
#'
#' @return Seurat object with "joint_niche" added to metadata
#'
#' @export
#' @examples
#' \dontrun{
#' joint_obj <- mo_joint_niche(joint_obj, group_by = "cell_type", k = 15)
#' }
mo_joint_niche <- function(joint_obj, group_by = "cell_type", k = 15, n_niches = NULL) {
  .validate_seurat(joint_obj)

  if (!group_by %in% colnames(joint_obj@meta.data)) {
    stop(paste("Column", group_by, "not found in metadata"))
  }

  coords <- .get_spatial_coords(joint_obj)
  coord_mat <- as.matrix(coords[, c("x", "y"), drop = FALSE])
  n_cells <- nrow(coord_mat)
  if (n_cells < 3L) {
    stop("At least 3 cells with spatial coordinates are required.", call. = FALSE)
  }

  .set_seed()

  # kNN cell-type composition per cell, then cluster the composition vectors.
  # (The previous implementation handed every cell its own niche id and never
  # used the neighbourhood majority it computed, so it returned n niches for
  # n cells; it also built a full n x n distance matrix.)
  k_use <- max(1L, min(as.integer(k), n_cells - 1L))
  nn <- .st_spatial_knn_mat(coord_mat, k = k_use, fn_name = "mo_joint_niche")
  idx <- cbind(seq_len(n_cells), nn$idx)   # self + neighbours

  labels <- as.character(joint_obj@meta.data[rownames(coords), group_by])
  lev <- sort(unique(labels[!is.na(labels)]))
  if (length(lev) < 2L) {
    stop("'", group_by, "' must have at least 2 distinct labels to define ",
         "composition-based niches.", call. = FALSE)
  }
  codes <- matrix(match(labels[as.vector(idx)], lev),
                  nrow = n_cells, ncol = ncol(idx))

  comp <- matrix(0L, nrow = n_cells, ncol = length(lev),
                 dimnames = list(rownames(coords), lev))
  for (j in seq_len(ncol(codes))) {
    ok <- which(!is.na(codes[, j]))
    hits <- cbind(ok, codes[ok, j])
    comp[hits] <- comp[hits] + 1L
  }
  totals <- rowSums(comp)
  totals[totals == 0] <- 1
  comp <- comp / totals

  if (is.null(n_niches)) {
    n_niches <- max(2L, min(10L, length(lev)))
    .msg("Auto-selected n_niches = ", n_niches)
  }
  n_niches <- max(2L, min(as.integer(n_niches), n_cells - 1L))

  km <- stats::kmeans(comp, centers = n_niches, nstart = 10, iter.max = 100)
  niche_labels <- paste0("Niche_", km$cluster)

  joint_obj$joint_niche <- factor(
    niche_labels,
    levels = .sort_cluster_levels(niche_labels)
  )
  joint_obj@misc$joint_niche_composition <- comp

  .msg("Joint niches identified: ", nlevels(joint_obj$joint_niche), " niches")
  return(joint_obj)
}

# ============================================================================
# CONSISTENCY SCORING
# ============================================================================

#' Calculate Multi-Omics Consistency Score
#'
#' Quantifies consistency between ST and SP spatial organizations using
#' adjusted Rand index (ARI), normalized mutual information (NMI), and Jaccard similarity.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param st_col Metadata column name in ST object
#' @param sp_col Metadata column name in SP object
#' @param matched_pairs Optional data frame of matched cell pairs
#'
#' @return List with:
#'   - ari: Adjusted Rand Index
#'   - nmi: Normalized Mutual Information
#'   - jaccard: Jaccard similarity
#'   - overall_score: Combined consistency score
#'
#' @export
#' @examples
#' \dontrun{
#' score <- mo_consistency_score(st_obj, sp_obj, "spatial_domain", "sp_domain")
#' }
mo_consistency_score <- function(st_obj, sp_obj, st_col, sp_col, matched_pairs = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  if (!st_col %in% colnames(st_obj@meta.data)) {
    stop(paste("Column", st_col, "not found in ST object"))
  }
  if (!sp_col %in% colnames(sp_obj@meta.data)) {
    stop(paste("Column", sp_col, "not found in SP object"))
  }

  st_labels <- st_obj@meta.data[[st_col]]
  sp_labels <- sp_obj@meta.data[[sp_col]]

  # ARI and NMI compare two labellings of the SAME observations, so the two
  # vectors have to be paired spot-to-cell. Without matched_pairs they are two
  # unrelated vectors of different lengths and every metric below is undefined.
  if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
    stop("matched_pairs is required: ARI, NMI and Jaccard compare two labellings ",
         "of the same observations. Run mo_match_samples() first.", call. = FALSE)
  }

  st_idx <- match(matched_pairs$st_cell, colnames(st_obj))
  sp_idx <- match(matched_pairs$sp_cell, colnames(sp_obj))
  valid <- !is.na(st_idx) & !is.na(sp_idx)
  if (!any(valid)) {
    stop("No row of matched_pairs names a cell present in both objects.",
         call. = FALSE)
  }

  st_labels <- as.character(st_labels[st_idx[valid]])
  sp_labels <- as.character(sp_labels[sp_idx[valid]])

  # Calculate ARI
  ari <- .adjusted_rand_index(st_labels, sp_labels)

  # Calculate NMI
  nmi <- .normalized_mutual_info(st_labels, sp_labels)

  # Calculate Jaccard
  st_sets <- split(seq_along(st_labels), st_labels)
  sp_sets <- split(seq_along(sp_labels), sp_labels)
  jaccard <- .jaccard_similarity(st_sets, sp_sets)

  overall_score <- mean(c(ari, nmi, jaccard), na.rm = TRUE)

  result <- list(
    ari = ari,
    nmi = nmi,
    jaccard = jaccard,
    overall_score = overall_score
  )

  .msg(sprintf("Consistency Score: ARI=%.3f, NMI=%.3f, Jaccard=%.3f, Overall=%.3f",
    ari, nmi, jaccard, overall_score))

  return(result)
}

# ============================================================================
# NICHE VALIDATION
# ============================================================================

#' Validate ST Niches with SP Niches
#'
#' Cross-validates spatial niches between ST and SP datasets by computing
#' agreement metrics.
#'
#' @param st_obj Seurat object with ST data and niches
#' @param sp_obj Seurat object with SP data and niches
#' @param st_niche_col Metadata column name for ST niches
#' @param sp_niche_col Metadata column name for SP niches
#' @param matched_pairs Optional data frame of matched cell pairs
#'
#' @return List with:
#'   - confusion_table: Cross-tabulation of ST and SP niches
#'   - agreement_score: Overall agreement metric
#'   - purity_st: ST niche purity in SP assignments
#'   - purity_sp: SP niche purity in ST assignments
#'
#' @export
#' @examples
#' \dontrun{
#' validation <- mo_niche_validation(st_obj, sp_obj)
#' }
mo_niche_validation <- function(st_obj, sp_obj, st_niche_col = "spatial_niche",
                                 sp_niche_col = "sp_niche", matched_pairs = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  if (!st_niche_col %in% colnames(st_obj@meta.data)) {
    stop(paste("Column", st_niche_col, "not found"))
  }
  if (!sp_niche_col %in% colnames(sp_obj@meta.data)) {
    stop(paste("Column", sp_niche_col, "not found"))
  }

  # Cross-tabulating niche labels only means something when the two rows being
  # compared describe the same piece of tissue. The old fallback truncated both
  # label vectors to the shorter length and tabulated them, pairing unrelated
  # spots and cells; refuse that instead of returning a number that looks real.
  if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
    stop("matched_pairs is required: ST spots and SP cells have to be paired ",
         "spatially before their niche labels can be cross-tabulated. Run ",
         "mo_match_samples() first.", call. = FALSE)
  }

  st_idx <- match(matched_pairs$st_cell, colnames(st_obj))
  sp_idx <- match(matched_pairs$sp_cell, colnames(sp_obj))
  valid <- !is.na(st_idx) & !is.na(sp_idx)
  if (!any(valid)) {
    stop("No row of matched_pairs names a cell present in both objects.",
         call. = FALSE)
  }

  st_niches <- as.character(st_obj@meta.data[st_idx[valid], st_niche_col])
  sp_niches <- as.character(sp_obj@meta.data[sp_idx[valid], sp_niche_col])

  confusion_table <- table(ST = st_niches, SP = sp_niches)

  # Row-normalised: what fraction of each ST niche maps to each SP niche. This
  # is what the correspondence heatmap and chord diagram are drawn from.
  correspondence_matrix <- sweep(confusion_table, 1L,
                                 pmax(rowSums(confusion_table), 1), "/")

  # Permutation-invariant agreement (see .matched_agreement); the previous
  # sum(diag(.)) needed a square table with already-aligned label numbering.
  agreement <- .matched_agreement(confusion_table)

  # Calculate purity
  purity_st <- mean(apply(confusion_table, 1, max) / rowSums(confusion_table), na.rm = TRUE)
  purity_sp <- mean(apply(confusion_table, 2, max) / colSums(confusion_table), na.rm = TRUE)

  # Per-pair agreement: does this pair's SP niche match the SP niche that its ST
  # niche maps to most often? This is the observation-level version of the
  # agreement score, and what plot_mo_consistency_spatial() maps onto the tissue.
  modal_sp <- colnames(confusion_table)[apply(confusion_table, 1L, which.max)]
  names(modal_sp) <- rownames(confusion_table)
  pair_agreement <- data.frame(
    st_cell = matched_pairs$st_cell[valid],
    sp_cell = matched_pairs$sp_cell[valid],
    st_niche = st_niches,
    sp_niche = sp_niches,
    consistency_score = as.numeric(sp_niches == modal_sp[st_niches]),
    stringsAsFactors = FALSE
  )

  result <- list(
    confusion_table = confusion_table,
    correspondence_matrix = correspondence_matrix,
    n_pairs = sum(valid),
    agreement_score = agreement,
    purity_st = purity_st,
    purity_sp = purity_sp,
    pair_agreement = pair_agreement
  )

  .msg(sprintf(
    "Niche Validation on %d matched pair(s): Agreement=%.3f, ST Purity=%.3f, SP Purity=%.3f",
    sum(valid), agreement, purity_st, purity_sp))

  return(result)
}

# ============================================================================
# VISUALIZATION: REGISTRATION
# ============================================================================

#' Plot Coordinate Registration Results
#'
#' Visualizes ST and SP spatial coordinates before and after registration.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param reg_result Optional registration result from mo_register_coords
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork object with side-by-side spatial plots
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_registration(st_obj, sp_obj)
#' }
plot_mo_registration <- function(st_obj, sp_obj, reg_result = NULL,
                        save_path = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  st_coords <- .get_spatial_coords(st_obj)
  sp_coords <- .get_spatial_coords(sp_obj)

  if (is.null(st_coords) || is.null(sp_coords)) {
    stop("Spatial coordinates not found")
  }

  as_xy <- function(m, type) {
    d <- as.data.frame(m)[, 1:2, drop = FALSE]
    colnames(d) <- c("x", "y")
    d$type <- type
    d
  }

  # Two overlapping point clouds tell the reader nothing on their own: whichever
  # modality is drawn second hides the other, and both panels of a good
  # registration look identical. State the alignment as a number instead.
  fit_note <- function(a, b) {
    off <- sqrt((mean(a$x) - mean(b$x))^2 + (mean(a$y) - mean(b$y))^2)
    ov <- function(u, v) {
      lo <- max(min(u), min(v)); hi <- min(max(u), max(v))
      inter <- max(0, hi - lo)
      uni <- max(max(u), max(v)) - min(min(u), min(v))
      if (uni <= 0) 0 else inter / uni
    }
    # A bare "24.8" invites the reader to supply a unit; the coordinates are in
    # whatever the platform recorded, so say so rather than imply microns. And
    # "extent overlap" is the intersection of the two bounding boxes over their
    # union, which is what it should be called.
    sprintf("Centroid offset %.1f coordinate units; bounding-box overlap %.0f%%",
            off, 100 * ov(a$x, b$x) * ov(a$y, b$y))
  }

  panel <- function(st_d, sp_d, title) {
    dat <- rbind(st_d, sp_d)
    dat$type <- factor(dat$type, levels = c("ST", "SP"))
    # Drawing one modality after the other buries whichever goes down first --
    # the panel came out solid red over an invisible blue, which is exactly the
    # comparison the figure exists to make. Interleave the two clouds instead,
    # so the plotting order carries no modality and the colour the reader sees
    # at a point is the one that has more observations there. Seeded, so the
    # same object always yields the same panel.
    .set_seed(NULL)
    dat <- dat[sample.int(nrow(dat)), , drop = FALSE]
    size <- .auto_pt_size_xy(dat$x, dat$y)

    ggplot2::ggplot(dat, ggplot2::aes(x = .data$x, y = .data$y,
                                      colour = .data$type)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = size, alpha = 0.35, shape = 16, stroke = 0),
        nrow(dat)) +
      ggplot2::coord_equal() +
      ggplot2::scale_colour_manual(values = c(ST = "#2166AC", SP = "#B2182B")) +
      ggplot2::guides(colour = ggplot2::guide_legend(
        override.aes = list(size = 3, alpha = 1))) +
      ggplot2::labs(title = title, subtitle = fit_note(st_d, sp_d),
                    x = NULL, y = NULL, colour = "Modality") +
      .theme_st_spatial() +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 9,
                                                           colour = "grey30"))
  }

  st_df <- as_xy(st_coords, "ST")
  sp_df <- as_xy(sp_coords, "SP")
  p_before <- panel(st_df, sp_df, "Before registration")

  asp <- diff(range(c(st_df$y, sp_df$y))) / diff(range(c(st_df$x, sp_df$x)))
  if (!is.finite(asp) || asp <= 0) asp <- 1

  if (is.null(reg_result)) {
    return(.save_plot_if_requested(p_before, save_path, width = 6.5,
                                   height = max(4.5, 6.5 * 0.72 * asp + 1.4)))
  }

  p_after <- panel(as_xy(reg_result$st_coords_aligned, "ST"),
                   as_xy(reg_result$sp_coords_aligned, "SP"),
                   sprintf("After registration (%s)", reg_result$method))

  # The figure title lands directly above the two panel titles, and with all
  # three bold at nearly one size the block reads as a single wrapped heading.
  # Step the panel titles down and give the figure title room below it.
  panel_title <- ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 11))

  p_out__ <- (p_before + panel_title) + (p_after + panel_title) +
    patchwork::plot_layout(ncol = 2, guides = "collect") +
    patchwork::plot_annotation(
      title = "ST and SP sections before and after registration",
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold", size = 14,
          margin = ggplot2::margin(b = 12))))
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 11,
                          height = max(4.5, 11 * 0.36 * asp + 1.4))
  p_out__
}

# ============================================================================
# VISUALIZATION: MARKER COMPARISON
# ============================================================================

#' Plot RNA vs Protein Marker Spatial Comparison
#'
#' Visualizes RNA and protein marker expression in side-by-side spatial plots.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param rna_feature RNA feature name from ST
#' @param protein_feature Protein feature name from SP
#' @param pt.size Point size for plotting
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork object comparing marker expression
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_marker_spatial_compare(st_obj, sp_obj, "EGFR", "EGFR")
#' }
plot_mo_marker_spatial_compare <- function(st_obj, sp_obj, rna_feature, protein_feature,
                                           pt.size = NULL,
                        save_path = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  st_coords <- .get_spatial_coords(st_obj)
  sp_coords <- .get_spatial_coords(sp_obj)

  st_expr <- .get_st_assay_data(st_obj, layer = "data")
  sp_expr <- .get_st_assay_data(sp_obj, layer = "data")

  if (!rna_feature %in% rownames(st_expr)) {
    stop(paste(rna_feature, "not found in ST expression"))
  }
  if (!protein_feature %in% rownames(sp_expr)) {
    stop(paste(protein_feature, "not found in SP expression"))
  }

  # Expression is non-negative, so the diverging scale the two panels used to
  # share put its white midpoint in the middle of the observed range and drew
  # every unexpressed spot in saturated blue - the loudest colour on a panel
  # where it means "nothing here". A sequential ramp puts the signal on top.
  one_panel <- function(coords, values, title, legend_title) {
    df <- as.data.frame(coords)[, 1:2, drop = FALSE]
    colnames(df) <- c("x", "y")
    df$expr <- as.numeric(values)
    df <- df[!is.na(df$expr), , drop = FALSE]

    size <- if (is.null(pt.size)) .auto_pt_size_xy(df$x, df$y, width_in = 3.6)
            else .resolve_pt_size(pt.size, nrow(df))

    # Draw the expressing cells last so a sparse marker is not buried under the
    # background.
    df <- df[order(df$expr), , drop = FALSE]

    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                          color = .data$expr)) +
      .maybe_rasterise(
        ggplot2::geom_point(size = size, alpha = 0.85, shape = 16, stroke = 0),
        nrow(df)) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_color_gradientn(colours = .insitu_ramp(),
                                     limits = range(df$expr)) +
      ggplot2::guides(colour = .colourbar(barheight = 5)) +
      ggplot2::labs(title = title, x = NULL, y = NULL, color = legend_title) +
      .theme_st_spatial() +
      ggplot2::theme(plot.title = ggplot2::element_text(
        size = .spaomni_opt("base_size"), face = "bold"))
    list(plot = p, asp = diff(range(df$y)) / diff(range(df$x)))
  }

  st_panel <- one_panel(st_coords, st_expr[rna_feature, ],
                        sprintf("%s RNA (ST)", rna_feature),
                        "Log-normalised\nexpression")
  sp_panel <- one_panel(sp_coords, sp_expr[protein_feature, ],
                        sprintf("%s protein (SP)", protein_feature),
                        "Normalised\nintensity")

  combined <- st_panel$plot + sp_panel$plot +
    patchwork::plot_layout(ncol = 2) +
    patchwork::plot_annotation(
      title = sprintf("%s RNA and %s protein in the same tissue",
                      rna_feature, protein_feature),
      subtitle = "Each panel is scaled to its own modality; the two are not on a common unit",
      theme = theme_spaomni())

  asp <- max(st_panel$asp, sp_panel$asp)
  if (!is.finite(asp) || asp <= 0) asp <- 1
  # Two 3.6 in panels, each with its own 1.3 in colour bar; height follows the
  # section's aspect ratio so neither panel floats in white space.
  combined <- .save_plot_if_requested(combined, save_path,
                          width = 2 * (3.6 + 1.3) + 0.4,
                          height = 3.6 * asp + 1.6)
  combined
}

# ============================================================================
# VISUALIZATION: CORRELATION
# ============================================================================

#' Plot RNA-Protein Correlation Scatter Plots
#'
#' Creates scatter plots of top RNA-protein correlations.
#'
#' @param correlation_result Result from mo_rna_protein_correlation
#' @param top_n Number of top correlations to display
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork object with scatter plots
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_correlation_scatter(correlation_result, top_n = 9)
#' }
plot_mo_correlation_scatter <- function(correlation_result, top_n = 9,
                        save_path = NULL) {
  corr_df <- correlation_result$correlation_matrix
  corr_df <- corr_df[order(abs(corr_df$correlation), decreasing = TRUE), ]
  corr_df <- corr_df[!is.na(corr_df$correlation), ]

  if (nrow(corr_df) == 0) {
    stop("No valid correlations found")
  }

  top_df <- utils::head(corr_df, min(top_n, nrow(corr_df)))

  expr <- correlation_result$expression
  if (is.null(expr) || nrow(expr) == 0) {
    stop("correlation_result carries no paired expression; re-run ",
         "mo_rna_protein_correlation() with matched_pairs.", call. = FALSE)
  }

  # A scatter plot needs the paired observations, not one summary number per
  # pair. Facet the top pairs and annotate each panel with its own r and p.
  keep <- paste(expr$rna_gene, expr$protein_name)
  wanted <- paste(top_df$rna_gene, top_df$protein_name)
  plot_data <- expr[keep %in% wanted, , drop = FALSE]

  labels <- sprintf("%s / %s\nr = %.2f, p = %s",
                    top_df$rna_gene, top_df$protein_name, top_df$correlation,
                    format.pval(top_df$p_value, digits = 2, eps = 1e-4))
  names(labels) <- wanted
  plot_data$panel <- factor(paste(plot_data$rna_gene, plot_data$protein_name),
                            levels = wanted, labels = labels)

  # Tens of thousands of spots, and log-normalised counts take few distinct
  # values at the low end, so a point cloud collapses into vertical stripes that
  # hide where the mass actually is. Bin the plane and let the density show.
  p_out__ <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = .data$rna, y = .data$protein)) +
    ggplot2::geom_bin2d(bins = 45) +
    ggplot2::scale_fill_gradientn(
      colours = c("#EFF3F9", "#9ECAE1", "#4292C6", "#08519C", "#08306B"),
      trans = "log10", name = "Observations",
      labels = function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                         colour = "#B2182B", fill = "#B2182B",
                         alpha = 0.2, linewidth = 0.7) +
    ggplot2::facet_wrap(~ panel, scales = "free") +
    theme_spaomni() +
    ggplot2::labs(
      title = sprintf("Top %d RNA-protein pairs", nrow(top_df)),
      # $method is the match.arg() value ("pearson"), and %d printed the count
      # as a bare 28880: the subtitle read like a console line.
      subtitle = sprintf("%s correlation over %s spatially matched %s",
                         .pretty_label(correlation_result$method),
                         format(max(top_df$n, na.rm = TRUE), big.mark = ","),
                         .plural("observation", max(top_df$n, na.rm = TRUE))),
      x = "RNA expression (log-normalised)",
      y = "Protein abundance"
    ) +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 8, lineheight = 1.05),
                   legend.position = "right",
                   legend.key.height = ggplot2::unit(1.1, "cm"))

  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 9, height = 8)
  p_out__
}

#' Plot RNA-Protein Correlation Heatmap
#'
#' Visualizes correlation matrix as heatmap.
#'
#' @param correlation_result Result from mo_rna_protein_correlation
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot heatmap
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_correlation_heatmap(correlation_result)
#' }
plot_mo_correlation_heatmap <- function(correlation_result,
                        save_path = NULL) {
  corr_df <- correlation_result$correlation_matrix
  corr_df <- corr_df[!is.na(corr_df$correlation), ]

  if (nrow(corr_df) == 0) {
    stop("No valid correlations found")
  }

  # One value per gene-protein pair is a ranking, not a matrix: a single-column
  # tile map wastes the panel and hides the effect size. Draw the ranked
  # coefficients with their BH-adjusted significance instead.
  plot_data <- data.frame(
    Pair = paste(corr_df$rna_gene, "-", corr_df$protein_name),
    Correlation = corr_df$correlation,
    p_adjust = if (is.null(corr_df$p_adjust)) NA_real_ else corr_df$p_adjust,
    stringsAsFactors = FALSE
  )
  plot_data <- plot_data[order(plot_data$Correlation), , drop = FALSE]
  plot_data$Pair <- factor(plot_data$Pair, levels = plot_data$Pair)

  plot_data$stars <- cut(plot_data$p_adjust,
                         breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                         labels = c("***", "**", "*", ""))
  plot_data$stars[is.na(plot_data$stars)] <- ""
  limit <- max(abs(plot_data$Correlation), na.rm = TRUE)

  p_out__ <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = .data$Correlation, y = .data$Pair,
                                          fill = .data$Correlation)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$stars,
                   hjust = ifelse(.data$Correlation >= 0, -0.2, 1.2)),
      size = 3.2, colour = "grey20") +
    scale_fill_spaomni_c(limits = c(-limit, limit), guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
    theme_spaomni() +
    ggplot2::labs(
      title = "RNA-protein concordance",
      # Two lines: on one, at 8 pt, the sentence ran the full width of the
      # panel and still clipped. And "pearson" is a proper name.
      subtitle = sprintf(
        "%s correlation across spatially matched observations\nBH-adjusted significance: *** < 0.001, ** < 0.01, * < 0.05",
        .pretty_label(correlation_result$method)),
      x = "Correlation coefficient", y = NULL
    ) +
    ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8, colour = "grey30"))

  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 8,
                          height = max(4, 0.28 * nrow(plot_data) + 2))
  p_out__
}

# ============================================================================
# VISUALIZATION: JOINT EMBEDDING
# ============================================================================

#' Plot Joint UMAP
#'
#' Visualizes joint dimensionality reduction in UMAP space.
#'
#' @param joint_obj Seurat object with joint integration
#' @param group_by Metadata column for coloring
#' @param pt.size Numeric or NULL. Point size. When NULL (default) the size is
#'   derived from the number of cells.
#' @param label Logical. Draw a repelled label at each group centroid
#'   (default: TRUE).
#' @param reduction Character or NULL. Which UMAP to draw. \code{NULL}
#'   (default) prefers the joint embedding -- \code{"wnn.umap"}, the reduction
#'   \code{mo_joint_embedding(method = "WNN")} writes -- and falls back to
#'   \code{"umap"}.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot UMAP plot
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_joint_umap(joint_obj, group_by = "joint_domain")
#' }
plot_mo_joint_umap <- function(joint_obj, group_by = "joint_domain",
                               pt.size = NULL, label = TRUE,
                               reduction = NULL,
                        save_path = NULL) {
  .validate_seurat(joint_obj)

  # mo_joint_embedding(method = "WNN") stores the joint embedding as
  # "wnn.umap" and leaves whatever single-modality "umap" the input object
  # already carried untouched. Hard-coding "umap" here therefore drew the RNA-
  # only embedding, labelled it "the joint UMAP", and raised no error at all --
  # the figure was wrong in a way nothing on it could reveal. Prefer the joint
  # reduction, and say which one was used.
  if (is.null(reduction)) {
    reduction <- intersect(c("wnn.umap", "umap", "joint_umap"),
                           names(joint_obj@reductions))[1]
  }
  if (is.na(reduction) || !reduction %in% names(joint_obj@reductions)) {
    stop("No joint UMAP reduction found on the object; run ",
         "mo_joint_embedding() or Seurat::RunUMAP() first. Available: ",
         paste(names(joint_obj@reductions), collapse = ", "), ".", call. = FALSE)
  }

  .validate_meta_col(joint_obj, group_by, "group_by")

  umap_df <- as.data.frame(Seurat::Embeddings(joint_obj, reduction))
  colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
  umap_df$group <- factor(joint_obj@meta.data[[group_by]])

  n_cells <- nrow(umap_df)
  pt.size <- .resolve_pt_size(pt.size, n_cells, base = 1.5)

  # Same level order and palette the spatial panels use, so a group keeps its
  # colour between the embedding and the section.
  colors <- .resolve_spaomni_colors(joint_obj, group_by, NULL)
  umap_df$group <- factor(as.character(umap_df$group), levels = names(colors))
  n_grp <- length(colors)

  p_out <- ggplot2::ggplot(umap_df,
                           ggplot2::aes(x = UMAP_1, y = UMAP_2, color = group)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.8, stroke = 0),
      n_cells
    ) +
    ggplot2::guides(color = .discrete_legend(n_grp)) +
    ggplot2::scale_color_manual(values = colors, drop = FALSE) +
    .theme_embedding() +
    ggplot2::labs(
      title = sprintf("%s on the joint UMAP", .pretty_label(group_by)),
      subtitle = sprintf("%s matched %s in %d %s (reduction: %s)",
                         format(n_cells, big.mark = ","),
                         .plural("observation", n_cells), n_grp,
                         .plural(.lower_first(.pretty_label(group_by)), n_grp),
                         reduction),
      x = "UMAP 1", y = "UMAP 2", color = .pretty_label(group_by))

  if (isTRUE(label)) {
    p_out <- .add_group_labels(p_out, umap_df, "UMAP_1", "UMAP_2", "group")
  }

  cv <- .embedding_canvas(names(colors), title = .pretty_label(group_by))
  p_out <- .save_plot_if_requested(p_out, save_path, width = cv[["width"]],
                                   height = cv[["height"]])
  p_out
}

# ============================================================================
# VISUALIZATION: JOINT DOMAIN AND NICHE
# ============================================================================

#' Plot Joint Spatial Domains
#'
#' Visualizes joint domains in spatial coordinates.
#'
#' @param joint_obj Seurat object with joint integration
#' @param domain_col Metadata column for domains
#' @param pt.size Point size
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot spatial plot
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_joint_domain_spatial(joint_obj, domain_col = "joint_domain")
#' }
plot_mo_joint_domain_spatial <- function(joint_obj, domain_col = "joint_domain",
                                         pt.size = NULL, save_path = NULL) {
  # Same in-situ conventions as every other spatial panel in the package:
  # equal aspect, dots sized to the section, sorted levels, no axis furniture.
  .plot_xy_discrete_st_style(
    obj = joint_obj,
    group_by = domain_col,
    title = "Joint multi-omics domains in situ",
    pt.size = pt.size,
    save_path = save_path
  )
}

#' Plot Joint Spatial Niches
#'
#' Visualizes joint niches in spatial coordinates.
#'
#' @param joint_obj Seurat object with joint integration
#' @param niche_col Metadata column for niches
#' @param pt.size Point size
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot spatial plot
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_joint_niche_spatial(joint_obj, niche_col = "joint_niche")
#' }
plot_mo_joint_niche_spatial <- function(joint_obj, niche_col = "joint_niche",
                                        pt.size = NULL, save_path = NULL) {
  .plot_xy_discrete_st_style(
    obj = joint_obj,
    group_by = niche_col,
    title = "Joint multi-omics niches in situ",
    pt.size = pt.size,
    save_path = save_path
  )
}

# ============================================================================
# VISUALIZATION: CORRESPONDENCE
# ============================================================================

#' Plot Domain Correspondence Between ST and SP
#'
#' Cross-tabulates ST and SP domain labels over spatially matched ST-SP pairs
#' and shows, for each ST domain, the share of its matched observations falling
#' in each SP domain.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param st_col ST domain column
#' @param sp_col SP domain column
#' @param matched_pairs Data frame from \code{mo_match_samples()} with
#'   \code{st_cell} and \code{sp_cell} columns. Required: without it there is no
#'   correspondence to draw.
#' @param prefix Short-label prefix for the axes (default \code{"D"}, matching
#'   the domain adjacency and area figures). \code{NULL} keeps the raw labels.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot heatmap
#'
#' @export
#' @examples
#' \dontrun{
#' pairs <- mo_match_samples(st_obj, sp_obj)
#' plot_mo_domain_correspondence(st_obj, sp_obj, matched_pairs = pairs)
#' }
plot_mo_domain_correspondence <- function(st_obj, sp_obj, st_col = "spatial_domain",
                                          sp_col = "sp_domain",
                                          matched_pairs = NULL,
                                          prefix = "D",
                        save_path = NULL) {
  .mo_correspondence_heatmap(
    st_obj, sp_obj, st_col = st_col, sp_col = sp_col,
    matched_pairs = matched_pairs, prefix = prefix,
    entity = "domain", save_path = save_path)
}

#' Cross-tabulate two label sets over spatially matched observations
#'
#' Shared by the domain and niche correspondence heatmaps. Rows are
#' row-normalised, because an ST label holding 4,000 spots and one holding 300
#' are not comparable as raw counts, and the question the figure answers is
#' "where does this ST label go", not "how big is it".
#'
#' @param prefix Short-label prefix ("D", "N") or NULL to keep the raw labels.
#' @param entity Word for the thing being cross-tabulated, used in the title.
#' @keywords internal
#' @noRd
.mo_correspondence_heatmap <- function(st_obj, sp_obj, st_col, sp_col,
                                       matched_pairs = NULL, prefix = NULL,
                                       entity = "label", save_path = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)
  .safe_require("ggplot2", ".mo_correspondence_heatmap")

  if (!st_col %in% colnames(st_obj@meta.data)) {
    stop("Column '", st_col, "' not found in st_obj.", call. = FALSE)
  }
  if (!sp_col %in% colnames(sp_obj@meta.data)) {
    stop("Column '", sp_col, "' not found in sp_obj.", call. = FALSE)
  }

  # The previous version cross-tabulated st_labels[1:n] against sp_labels[1:n]:
  # ST spot number one against SP cell number one, in whatever order the two
  # objects happened to be stored. That pairing carries no spatial information,
  # and the heatmap it produced was the uniform field you would expect from
  # random pairing. The two modalities have to be matched by location first.
  if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
    stop("matched_pairs is required: an ST label and an SP label can only be ",
         "cross-tabulated once the spot and the cell are known to describe the ",
         "same location. Run mo_match_samples() first.", call. = FALSE)
  }
  if (!all(c("st_cell", "sp_cell") %in% colnames(matched_pairs))) {
    stop("matched_pairs needs 'st_cell' and 'sp_cell' columns; got: ",
         paste(colnames(matched_pairs), collapse = ", "), call. = FALSE)
  }

  st_idx <- match(matched_pairs$st_cell, colnames(st_obj))
  sp_idx <- match(matched_pairs$sp_cell, colnames(sp_obj))
  valid <- !is.na(st_idx) & !is.na(sp_idx)
  if (!any(valid)) {
    stop("No row of matched_pairs names a cell present in both objects.",
         call. = FALSE)
  }

  st_lab <- as.character(st_obj@meta.data[st_idx[valid], st_col])
  sp_lab <- as.character(sp_obj@meta.data[sp_idx[valid], sp_col])
  keep <- !is.na(st_lab) & !is.na(sp_lab)
  st_lab <- st_lab[keep]; sp_lab <- sp_lab[keep]
  if (!length(st_lab)) {
    stop("Every matched pair has a missing label on one side.", call. = FALSE)
  }

  st_lv <- .plot_level_order(st_lab)
  sp_lv <- .plot_level_order(sp_lab)
  confusion <- table(ST = factor(st_lab, levels = st_lv),
                     SP = factor(sp_lab, levels = sp_lv))
  row_n <- rowSums(confusion)
  share <- sweep(confusion, 1L, pmax(row_n, 1), "/")

  plot_data <- as.data.frame(as.table(share), stringsAsFactors = FALSE)
  colnames(plot_data) <- c("ST", "SP", "Share")
  # ggplot discrete y axes run bottom-up, so the first ST label would otherwise
  # sit at the foot of the panel while the first SP label sits at the left.
  plot_data$ST <- factor(plot_data$ST, levels = rev(st_lv))
  plot_data$SP <- factor(plot_data$SP, levels = sp_lv)

  short <- function(lv) {
    if (is.null(prefix)) stats::setNames(lv, lv)
    else stats::setNames(.short_node_labels(lv, prefix), lv)
  }
  st_short <- short(st_lv)
  # The row size belongs on the axis: a row that is 100% one column because it
  # holds nine observations should not read like a row of four thousand.
  st_axis <- stats::setNames(
    sprintf("%s (%s)", st_short[st_lv],
            format(as.integer(row_n[st_lv]), big.mark = ",", trim = TRUE)),
    st_lv)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$SP, y = .data$ST,
                                               fill = .data$Share)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.15) +
    ggplot2::scale_x_discrete(labels = short(sp_lv), expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = st_axis, expand = c(0, 0)) +
    # A share cannot be negative, so the diverging ramp's white midpoint sat at
    # an arbitrary place and the empty cells came out as the loudest colour on
    # the panel. Most cells of a correspondence matrix are empty, so zero has to
    # read as background: near-white at 0, deep red at 100%.
    ggplot2::scale_fill_gradientn(
      colours = c("grey97", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"),
      values = scales::rescale(c(0, 0.12, 0.35, 0.65, 1)),
      limits = c(0, 1),
      labels = scales::percent_format(accuracy = 1),
      name = sprintf("Share of the\nST %s", entity)) +
    ggplot2::coord_fixed() +
    ggplot2::guides(fill = .colourbar()) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
                   axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(
      title = sprintf("ST %s mapped onto SP %s", entity, entity),
      # Two lines: on the narrow canvas a small matrix gets (6.5 in) the single
      # line ran off the right edge.
      subtitle = sprintf(
        "%s spatially matched\nEach row sums to 100%%; the row's size is in brackets",
        .count_label(length(st_lab), "pair")),
      x = sprintf("SP %s", entity), y = sprintf("ST %s", entity))

  # Square tiles (coord_fixed): the canvas follows the matrix plus the label
  # and legend margins instead of stretching the cells into bars.
  tile_in <- if (max(length(sp_lv), length(st_lv)) > 16) 0.26 else 0.42
  p <- .save_plot_if_requested(p, save_path,
    width  = max(5.2, length(sp_lv) * tile_in + .text_width_in(st_axis) + 2.6),
    height = max(4.2, length(st_lv) * tile_in +
                   .text_width_in(short(sp_lv)) * 0.75 + 2.2))
  p
}

#' Plot Niche Correspondence Between ST and SP
#'
#' Cross-tabulates ST and SP niche labels over spatially matched ST-SP pairs and
#' shows, for each ST niche, the share of its matched observations falling in
#' each SP niche.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param st_col ST niche column
#' @param sp_col SP niche column
#' @param matched_pairs Data frame from \code{mo_match_samples()} with
#'   \code{st_cell} and \code{sp_cell} columns. Required: without it there is no
#'   correspondence to draw.
#' @param prefix Short-label prefix for the axes. \code{NULL} (default) keeps
#'   the niche labels as they are, since they are already short.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot heatmap
#'
#' @export
#' @examples
#' \dontrun{
#' pairs <- mo_match_samples(st_obj, sp_obj)
#' plot_mo_niche_correspondence(st_obj, sp_obj, matched_pairs = pairs)
#' }
plot_mo_niche_correspondence <- function(st_obj, sp_obj, st_col = "spatial_niche",
                                         sp_col = "sp_niche",
                                         matched_pairs = NULL,
                                         prefix = NULL,
                        save_path = NULL) {
  .mo_correspondence_heatmap(
    st_obj, sp_obj, st_col = st_col, sp_col = sp_col,
    matched_pairs = matched_pairs, prefix = prefix,
    entity = "niche", save_path = save_path)
}

# ============================================================================
# VISUALIZATION: CONSISTENCY
# ============================================================================

#' Plot Consistency Score in Spatial Coordinates
#'
#' Visualizes consistency scores mapped to spatial locations.
#'
#' @param joint_obj Seurat object with consistency scores
#' @param consistency_col Metadata column with consistency scores
#' @param pt.size Numeric or NULL. Point size. When NULL (default) it is derived
#'   from the spatial extent of the section.
#' @param validation Optional result of \code{\link{mo_niche_validation}}. When
#'   supplied, its per-pair \code{consistency_score} is matched onto the object
#'   by cell name, so the column does not have to be added by hand.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot spatial plot
#'
#' @details
#' Agreement is binary per observation, so it is drawn as two categories rather
#' than a continuous ramp: a colour bar over values that are only ever 0 or 1
#' implies a gradient that does not exist. The subtitle carries the overall rate.
#'
#' @export
#' @examples
#' \dontrun{
#' validation <- mo_niche_validation(st_obj, sp_obj, matched_pairs = pairs)
#' plot_mo_consistency_spatial(joint_obj, validation = validation)
#' }
plot_mo_consistency_spatial <- function(joint_obj, consistency_col = "consistency_score",
                                        pt.size = NULL, validation = NULL,
                        save_path = NULL) {
  .validate_seurat(joint_obj)

  coords <- .get_spatial_coords(joint_obj)
  if (is.null(coords)) {
    stop("Spatial coordinates not found")
  }

  if (!is.null(validation)) {
    pa <- validation$pair_agreement
    if (is.null(pa)) {
      stop("`validation` carries no pair_agreement; re-run mo_niche_validation().",
           call. = FALSE)
    }
    # The joint object built by mo_joint_embedding() keeps the ST spot names.
    scores <- pa$consistency_score[match(colnames(joint_obj), pa$st_cell)]
    joint_obj@meta.data[[consistency_col]] <- scores
  }

  if (!consistency_col %in% colnames(joint_obj@meta.data)) {
    stop("Column '", consistency_col, "' not found. Pass `validation = ` the ",
         "result of mo_niche_validation(), or add the column yourself.",
         call. = FALSE)
  }

  plot_df <- as.data.frame(coords)
  colnames(plot_df)[1:2] <- c("x", "y")
  plot_df$consistency <- joint_obj@meta.data[[consistency_col]]
  plot_df <- plot_df[!is.na(plot_df$consistency), , drop = FALSE]
  if (nrow(plot_df) == 0) {
    stop("No observation carries a consistency score.", call. = FALSE)
  }

  rate <- mean(plot_df$consistency, na.rm = TRUE)
  binary <- all(plot_df$consistency %in% c(0, 1))

  # Discordant observations are the finding; drawn in storage order they are
  # painted over by whatever concordant spot comes after them.
  if (binary) plot_df <- plot_df[order(plot_df$consistency, decreasing = TRUE), ]

  # Sized to the section rather than left at a fixed 2: on a 29,000-spot slide
  # the dots merged into a single sheet of colour.
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_df$x, plot_df$y)
  } else {
    .resolve_pt_size(pt.size, nrow(plot_df))
  }

  p_out__ <- ggplot2::ggplot(plot_df,
                             ggplot2::aes(x = .data$x, y = .data$y,
                                          colour = if (binary)
                                            factor(.data$consistency,
                                                   levels = c(1, 0),
                                                   labels = c("Concordant", "Discordant"))
                                          else .data$consistency)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.8, shape = 16, stroke = 0),
      nrow(plot_df)) +
    ggplot2::coord_equal() +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 3, alpha = 1))) +
    theme_spaomni_spatial() +
    ggplot2::labs(
      title = "ST-SP niche agreement in space",
      subtitle = sprintf("%.1f%% of %s matched %s agree",
                         100 * rate, format(nrow(plot_df), big.mark = ","),
                         .plural("observation", nrow(plot_df))),
      x = NULL, y = NULL,
      colour = if (binary) "Agreement" else .pretty_label(consistency_col)
    )

  p_out__ <- p_out__ + if (binary) {
    ggplot2::scale_colour_manual(values = c(Discordant = "#B2182B",
                                            Concordant = "#2166AC"))
  } else {
    scale_color_spaomni_c()
  }

  asp <- diff(range(plot_df$y)) / diff(range(plot_df$x))
  if (!is.finite(asp) || asp <= 0) asp <- 1
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 7.5,
                          height = max(4.5, 7.5 * 0.72 * asp + 1.3))
  p_out__
}

# ============================================================================
# VISUALIZATION: PAIRED COMPARISON
# ============================================================================

#' Plot Paired RNA/Protein Violin Comparison
#'
#' Compares expression distributions of matched RNA and protein markers.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param rna_features RNA feature names
#' @param protein_features Protein feature names (same order as RNA)
#' @param group_by Grouping variable for comparison, used for both objects
#' @param st_group_by,sp_group_by Per-object overrides of \code{group_by}. The
#'   two modalities are annotated separately and rarely name the annotation
#'   column the same way -- \code{"celltype"} on the ST side against
#'   \code{"sp_cell_type"} on the SP side is the usual case.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork violin plots
#'
#' @details
#' Only the groups present in \emph{both} modalities are drawn. A violin drawn
#' for a label that exists on one side only has nothing to be compared against,
#' and putting it on the shared axis suggests the other modality measured zero
#' there.
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_paired_violin(st_obj, sp_obj, c("EGFR"), c("EGFR"))
#' }
plot_mo_paired_violin <- function(st_obj, sp_obj, rna_features, protein_features,
                                  group_by = "cell_type",
                                  st_group_by = NULL, sp_group_by = NULL,
                        save_path = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  if (length(rna_features) != length(protein_features)) {
    stop("rna_features and protein_features must have same length")
  }

  st_group <- .mo_group_vector(st_obj, st_group_by %||% group_by, "st_obj")
  sp_group <- .mo_group_vector(sp_obj, sp_group_by %||% group_by, "sp_obj")

  shared <- intersect(levels(st_group), levels(sp_group))
  if (length(shared) == 0) {
    stop("st_obj and sp_obj share no group label, so no violin can be paired. ",
         "ST has: ", paste(utils::head(levels(st_group), 5), collapse = ", "),
         "; SP has: ", paste(utils::head(levels(sp_group), 5), collapse = ", "),
         ". Harmonise the annotations, or pass st_group_by/sp_group_by columns ",
         "that use one vocabulary.", call. = FALSE)
  }
  shared <- sort(shared)

  st_expr <- .get_st_assay_data(st_obj, layer = "data")
  sp_expr <- .get_st_assay_data(sp_obj, layer = "data")

  plots <- list()

  for (i in seq_along(rna_features)) {
    rna_feat <- rna_features[i]
    prot_feat <- protein_features[i]

    if (!rna_feat %in% rownames(st_expr) || !prot_feat %in% rownames(sp_expr)) {
      next
    }

    # The two modalities have different units, so each is scaled to its own
    # maximum: the shape of the distribution across groups is the comparison,
    # not the height.
    st_df <- data.frame(
      expr = .mo_unit_scale(as.numeric(st_expr[rna_feat, ])),
      group = as.character(st_group),
      modality = "RNA (ST)",
      stringsAsFactors = FALSE
    )
    sp_df <- data.frame(
      expr = .mo_unit_scale(as.numeric(sp_expr[prot_feat, ])),
      group = as.character(sp_group),
      modality = "Protein (SP)",
      stringsAsFactors = FALSE
    )

    combined_df <- rbind(st_df, sp_df)
    combined_df <- combined_df[combined_df$group %in% shared, , drop = FALSE]
    combined_df$group <- factor(combined_df$group, levels = shared)
    combined_df$modality <- factor(combined_df$modality,
                                   levels = c("RNA (ST)", "Protein (SP)"))

    p <- ggplot2::ggplot(combined_df, ggplot2::aes(x = .data$group, y = .data$expr,
                                                   fill = .data$modality)) +
      ggplot2::geom_violin(alpha = 0.75, scale = "width", linewidth = 0.25,
                           colour = "grey25", position = ggplot2::position_dodge(0.85)) +
      ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.1,
                            colour = "grey15", show.legend = FALSE,
                            position = ggplot2::position_dodge(0.85)) +
      # The same two modality colours the dumbbell comparison uses, rather than
      # the palette's first two (red and green, which a colour-blind reader
      # cannot separate).
      ggplot2::scale_fill_manual(values = c("RNA (ST)" = "#2166AC",
                                            "Protein (SP)" = "#B2182B")) +
      .theme_st_classic() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(title = sprintf("%s / %s", rna_feat, prot_feat), x = NULL,
                    y = "Expression, scaled to [0, 1] within modality",
                    fill = NULL)

    plots[[i]] <- p
  }

  plots <- Filter(Negate(is.null), plots)
  if (length(plots) == 0) {
    stop("No matching features found")
  }

  # One y-axis label for the row: repeating it under every panel just eats
  # width that the group names need.
  if (length(plots) > 1L) {
    for (i in seq_along(plots)[-1]) {
      plots[[i]] <- plots[[i]] + ggplot2::labs(y = NULL)
    }
  }

  p_out__ <- Reduce(`+`, plots) +
    patchwork::plot_layout(nrow = 1, guides = "collect") +
    patchwork::plot_annotation(
      title = "Paired RNA and protein markers by cell type",
      subtitle = sprintf(
        "%d marker %s over %d shared %s; violins scaled to equal width, dot is the median",
        length(plots), .plural("pair", length(plots)),
        length(shared), .plural("group", length(shared))),
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 14),
        plot.subtitle = ggplot2::element_text(size = 9.5, colour = "grey30"))) &
    ggplot2::theme(legend.position = "bottom")
  p_out__ <- .save_plot_if_requested(p_out__, save_path,
                          width = max(6, (0.42 * length(shared) + 1.6) * length(plots)),
                          height = 5.4)
  p_out__
}

# Per-object annotation column, resolved with a message the caller can act on.
.mo_group_vector <- function(obj, group_by, label) {
  if (is.null(group_by) || !group_by %in% colnames(obj@meta.data)) {
    candidates <- grep("type|niche|domain|cluster|annot",
                       colnames(obj@meta.data), value = TRUE, ignore.case = TRUE)
    stop("Column '", group_by, "' is not in ", label, "'s metadata. Candidates: ",
         if (length(candidates)) paste(candidates, collapse = ", ") else "none",
         call. = FALSE)
  }
  g <- obj@meta.data[[group_by]]
  droplevels(as.factor(g))
}

# Map a feature onto [0, 1]; a constant feature stays at zero rather than
# becoming NaN.
.mo_unit_scale <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}

# ============================================================================
# VISUALIZATION: PATHWAY COMPARISON
# ============================================================================

#' Plot Pathway Comparison Between RNA and Protein
#'
#' Compares pathway enrichment results between ST and SP.
#'
#' @param st_pathway Data frame with ST pathway results (pathway, score)
#' @param sp_pathway Data frame with SP pathway results (pathway, score)
#' @param top_n Number of top pathways to display
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot dumbbell plot
#'
#' @details
#' Both arguments may be a named numeric vector, a data frame with
#' \code{pathway} and \code{score} columns, or a score matrix -- the usual
#' output of \code{\link{sp_pathway_score}}, which is observations by pathways.
#' A matrix is reduced to one mean score per pathway.
#'
#' Only pathways scored in \emph{both} modalities are drawn. Scoring one set of
#' signatures on RNA and a different set on protein and then placing the bars
#' side by side invites a comparison that the data does not support, so the
#' function refuses when the two inputs share no pathway name.
#'
#' Scores are z-scored within each modality before plotting. RNA counts and
#' antibody intensities have no common unit, so the raw values differ by an
#' arbitrary factor; the comparison that carries meaning is which pathways stand
#' out relative to the rest of their own modality.
#'
#' @export
#' @examples
#' \dontrun{
#' signatures <- list(T_cell = c("CD3E", "CD4"), Myeloid = c("CD68", "CD163"))
#' st_path <- sp_pathway_score(st_obj, gene_sets = signatures)
#' sp_path <- sp_pathway_score(sp_obj, gene_sets = signatures)
#' plot_mo_pathway_compare(st_path, sp_path)
#' }
plot_mo_pathway_compare <- function(st_pathway, sp_pathway, top_n = 15,
                        save_path = NULL) {

  st_vec <- .mo_pathway_vector(st_pathway, "st_pathway")
  sp_vec <- .mo_pathway_vector(sp_pathway, "sp_pathway")

  shared <- intersect(names(st_vec), names(sp_vec))
  if (length(shared) == 0) {
    stop("st_pathway and sp_pathway share no pathway name, so there is nothing ",
         "to compare. Score the same signature list on both modalities -- see ",
         "?plot_mo_pathway_compare.", call. = FALSE)
  }

  zscore <- function(v) {
    s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v, na.rm = TRUE)) / s
  }
  st_z <- zscore(st_vec[shared])
  sp_z <- zscore(sp_vec[shared])

  combined <- data.frame(
    pathway = shared,
    rna = as.numeric(st_z),
    protein = as.numeric(sp_z),
    stringsAsFactors = FALSE
  )
  combined$gap <- combined$protein - combined$rna
  # Rank by how far the two modalities disagree: that is the reason to draw the
  # comparison at all.
  combined <- utils::head(combined[order(abs(combined$gap), decreasing = TRUE), ,
                                   drop = FALSE], top_n)
  combined <- combined[order(combined$rna), , drop = FALSE]
  combined$pathway <- factor(combined$pathway, levels = combined$pathway)

  long <- data.frame(
    pathway = rep(combined$pathway, 2),
    score = c(combined$rna, combined$protein),
    modality = rep(c("RNA (ST)", "Protein (SP)"), each = nrow(combined))
  )
  long$modality <- factor(long$modality, levels = c("RNA (ST)", "Protein (SP)"))

  p_out__ <- ggplot2::ggplot(combined) +
    ggplot2::geom_segment(
      ggplot2::aes(y = .data$pathway, yend = .data$pathway,
                   x = .data$rna, xend = .data$protein),
      colour = "grey70", linewidth = 0.6) +
    ggplot2::geom_point(
      data = long,
      ggplot2::aes(x = .data$score, y = .data$pathway, colour = .data$modality),
      size = 2.8) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.3) +
    ggplot2::scale_colour_manual(values = c("RNA (ST)" = "#2166AC",
                                            "Protein (SP)" = "#B2182B")) +
    theme_spaomni() +
    ggplot2::labs(
      title = "RNA versus protein programme scores",
      subtitle = sprintf("%d shared %s, z-scored within each modality; ranked by disagreement",
                         nrow(combined), .plural("signature", nrow(combined))),
      x = "Score (z within modality)", y = NULL, colour = NULL) +
    ggplot2::theme(legend.position = "top",
                   plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"))

  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 8,
                          height = max(4.5, 0.3 * nrow(combined) + 2))
  p_out__
}


#' Coerce pathway scores to one value per pathway
#'
#' @param x Named numeric vector, data frame with \code{pathway}/\code{score}
#'   columns, or a numeric matrix of scores.
#' @param arg Argument name, used in error messages.
#'
#' @return Named numeric vector of mean scores
#'
#' @details
#' A matrix may be observations by pathways or pathways by observations. The
#' orientation is taken from whichever margin carries names, preferring columns
#' when both do -- \code{\link{sp_pathway_score}} returns observations by
#' pathways with barcodes on the rows.
#'
#' @keywords internal
.mo_pathway_vector <- function(x, arg = "pathway scores") {

  if (is.data.frame(x)) {
    if (!all(c("pathway", "score") %in% colnames(x))) {
      stop("`", arg, "` is a data frame but has no 'pathway' and 'score' columns.",
           call. = FALSE)
    }
    return(stats::setNames(tapply(x$score, x$pathway, mean, na.rm = TRUE),
                           levels(as.factor(x$pathway))))
  }

  if (is.matrix(x)) {
    if (!is.null(colnames(x))) return(colMeans(x, na.rm = TRUE))
    if (!is.null(rownames(x))) return(rowMeans(x, na.rm = TRUE))
    stop("`", arg, "` is an unnamed matrix; pathway names are required.",
         call. = FALSE)
  }

  if (is.numeric(x) && !is.null(names(x))) return(x)

  stop("`", arg, "` must be a named numeric vector, a data frame with 'pathway' ",
       "and 'score' columns, or a named score matrix; got ", class(x)[1], ".",
       call. = FALSE)
}

# ============================================================================
# VISUALIZATION: ALLUVIAL
# ============================================================================

#' Plot Alluvial Diagram of ST to SP Mapping
#'
#' Visualizes mapping flow from ST labels to SP labels.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param st_col ST grouping column
#' @param sp_col SP grouping column
#' @param matched_pairs Data frame of spatially matched ST-SP pairs, with
#'   columns \code{st_cell} and \code{sp_cell}, as returned by
#'   \code{\link{mo_match_samples}}. Required: see Details.
#' @param colors Named character vector of fill colours, or NULL for the
#'   package palette.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot alluvial diagram
#'
#' @details
#' A flow from an ST label to an SP label is only a mapping if the two labels
#' describe the same piece of tissue. The previous implementation truncated both
#' label vectors to the length of the shorter one and cross-tabulated them by
#' position, so ST spot 1 was "mapped" to SP cell 1 for no reason beyond both
#' being first in their own object -- two independently ordered assays. Every
#' ribbon on that figure was an artefact of row order, and because the counts
#' came out plausibly shaped there was nothing on the plot to say so. The pairing
#' now has to be supplied, and it is the same one
#' \code{\link{mo_niche_validation}} requires.
#'
#' @export
#' @examples
#' \dontrun{
#' pairs <- mo_match_samples(st_obj, sp_obj, match_by = "coords")
#' plot_mo_alluvial(st_obj, sp_obj, "cell_type", "sp_type", matched_pairs = pairs)
#' }
plot_mo_alluvial <- function(st_obj, sp_obj, st_col, sp_col,
                             matched_pairs = NULL, colors = NULL,
                             save_path = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)

  if (!st_col %in% colnames(st_obj@meta.data)) {
    stop(paste("Column", st_col, "not found"))
  }
  if (!sp_col %in% colnames(sp_obj@meta.data)) {
    stop(paste("Column", sp_col, "not found"))
  }

  if (is.null(matched_pairs) || nrow(matched_pairs) == 0) {
    stop("matched_pairs is required: an ST label and an SP label can only be ",
         "joined by a ribbon once the spot and the cell are known to describe ",
         "the same location. Run mo_match_samples() first.", call. = FALSE)
  }
  if (!all(c("st_cell", "sp_cell") %in% colnames(matched_pairs))) {
    stop("matched_pairs needs 'st_cell' and 'sp_cell' columns; got: ",
         paste(colnames(matched_pairs), collapse = ", "), call. = FALSE)
  }

  st_idx <- match(matched_pairs$st_cell, colnames(st_obj))
  sp_idx <- match(matched_pairs$sp_cell, colnames(sp_obj))
  valid <- !is.na(st_idx) & !is.na(sp_idx)
  if (!any(valid)) {
    stop("No row of matched_pairs names a cell present in both objects.",
         call. = FALSE)
  }

  flow_count <- as.data.frame(
    table(ST = as.character(st_obj@meta.data[st_idx[valid], st_col]),
          SP = as.character(sp_obj@meta.data[sp_idx[valid], sp_col])),
    stringsAsFactors = FALSE
  )
  colnames(flow_count) <- c("ST", "SP", "Count")
  flow_count <- flow_count[flow_count$Count > 0, , drop = FALSE]

  # sp_cell_type prettifies to "SP cell type", so prefixing the modality again
  # gave axes and a legend headed "SP SP cell type".
  with_modality <- function(prefix, col) {
    lab <- .pretty_label(col)
    if (grepl(sprintf("^%s\\b", prefix), lab)) lab
    else sprintf("%s %s", prefix, .lower_first(lab))
  }
  st_lab <- with_modality("ST", st_col)
  sp_lab <- with_modality("SP", sp_col)

  p_out__ <- .alluvial_flow_plot(
    flow_count, left = "ST", right = "SP", count = "Count",
    left_lab = st_lab, right_lab = sp_lab,
    fill_by = "SP", colors = colors,
    title = sprintf("%s mapped onto %s", st_lab, sp_lab),
    subtitle = sprintf("%s spatially matched",
                       .count_label(sum(valid), "ST-SP pair")),
    y_lab = "Matched pair count",
    fill_lab = sp_lab
  )
  sz <- attr(p_out__, "spaomni_size")
  p_out__ <- .save_plot_if_requested(p_out__, save_path,
                                     width = sz[1] + 0.6, height = sz[2])
  p_out__

}

# ============================================================================
# VISUALIZATION: RADAR
# ============================================================================

#' Plot Radar/Spider Chart of Multi-Omics Features
#'
#' Visualizes multi-omics feature profiles as radar chart.
#'
#' @param joint_obj Seurat object with multi-omics features
#' @param group_col Grouping column for comparison
#' @param features Features to place on the axes. Metadata columns, genes and
#'   proteins may be mixed freely; each is looked up in the metadata first and
#'   then in every assay of the object. Supplying a named vector uses the names
#'   as axis labels, which is how an RNA axis and a protein axis are told apart
#'   on the figure.
#' @param n_groups Number of groups to display
#' @param facet Logical or NULL. Draw one small radar per group instead of
#'   overlaying them all in a single panel. \code{NULL} (default) decides on the
#'   group count: more than five overlaid polygons stop being readable.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot radar chart
#'
#' @details
#' Each axis is rescaled to \[0, 1\] across the displayed groups, so the shape
#' shows *which group is high on what*, not absolute expression -- a protein
#' intensity and a log-normalised transcript count share no unit. At least three
#' axes are required; with fewer the polygon carries no shape.
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_radar(joint_obj, "joint_niche",
#'               c("EPCAM (RNA)" = "EPCAM", "CD3e (protein)" = "CD3e"))
#' }
plot_mo_radar <- function(joint_obj, group_col, features, n_groups = NULL,
                        facet = NULL, save_path = NULL) {
  .validate_seurat(joint_obj)

  if (!group_col %in% colnames(joint_obj@meta.data)) {
    stop("Column '", group_col, "' not found in the object's metadata.",
         call. = FALSE)
  }

  feature_data <- .mo_radar_features(joint_obj, features)

  if (ncol(feature_data) < 3L) {
    stop("A radar chart needs at least 3 axes; only ", ncol(feature_data),
         " of the requested feature(s) were found. Assays searched: ",
         paste(Seurat::Assays(joint_obj), collapse = ", "), ".", call. = FALSE)
  }

  group_labels <- as.character(joint_obj@meta.data[[group_col]])
  keep <- !is.na(group_labels)
  unique_groups <- sort(unique(group_labels[keep]))

  if (!is.null(n_groups)) {
    unique_groups <- utils::head(unique_groups, n_groups)
  }
  # Same groups as before; only the display order is natural ("Niche_2" before
  # "Niche_10").
  unique_groups <- .plot_level_order(unique_groups)
  if (length(unique_groups) < 2L) {
    stop("'", group_col, "' has fewer than 2 groups to compare.", call. = FALSE)
  }

  # Calculate mean expression per group
  group_means <- do.call(rbind, lapply(unique_groups, function(grp) {
    mask <- keep & group_labels == grp
    grp_means <- colMeans(feature_data[mask, , drop = FALSE], na.rm = TRUE)
    data.frame(Group = grp, Feature = names(grp_means), Value = grp_means,
               row.names = NULL, stringsAsFactors = FALSE)
  }))

  # Features live on different scales -- a protein panel and a log-normalised
  # gene are not comparable in absolute terms -- so each axis is rescaled to
  # [0, 1] across groups. Without this the radar shape is set by whichever
  # feature happens to have the largest units.
  group_means$Scaled <- stats::ave(group_means$Value, group_means$Feature,
                                   FUN = function(v) {
                                     rng <- range(v, na.rm = TRUE)
                                     if (!is.finite(diff(rng)) || diff(rng) == 0) {
                                       rep(0.5, length(v))
                                     } else {
                                       (v - rng[1]) / diff(rng)
                                     }
                                   })

  axis_levels <- colnames(feature_data)
  group_means$Feature <- factor(group_means$Feature, levels = axis_levels)
  group_means$Group <- factor(group_means$Group, levels = unique_groups)

  if (is.null(facet)) facet <- length(unique_groups) > 5L
  n_grp_radar <- length(unique_groups)
  radar_ncol <- min(n_grp_radar, if (n_grp_radar <= 4L) n_grp_radar else
                      if (n_grp_radar <= 9L) 3L else 4L)

  # geom_polygon closes the path itself, so the axis stays a plain discrete
  # scale; the earlier version duplicated the first axis at theta = 2*pi, which
  # put two points on top of each other and gave the legend a stray vertex.
  p <- ggplot2::ggplot(group_means,
                       ggplot2::aes(x = .data$Feature, y = .data$Scaled,
                                    group = .data$Group))

  if (facet) {
    # The grey backdrop is the same in every panel -- the mean profile across
    # groups -- so a panel can be read on its own instead of by flicking
    # between panels to remember what "high" looked like.
    reference <- stats::aggregate(list(Scaled = group_means$Scaled),
                                  by = list(Feature = group_means$Feature),
                                  FUN = mean, na.rm = TRUE)
    backdrop <- do.call(rbind, lapply(unique_groups, function(grp) {
      data.frame(Group = factor(grp, levels = unique_groups),
                 Feature = reference$Feature, Scaled = reference$Scaled,
                 row.names = NULL)
    }))
    p <- p +
      ggplot2::geom_polygon(data = backdrop, fill = "grey86", colour = "grey68",
                            linewidth = 0.25) +
      ggplot2::geom_polygon(ggplot2::aes(colour = .data$Group, fill = .data$Group),
                            alpha = 0.35, linewidth = 0.6, show.legend = FALSE) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$Group), size = 1.2,
                          show.legend = FALSE) +
      ggplot2::facet_wrap(~ Group, ncol = radar_ncol)
  } else {
    p <- p +
      ggplot2::geom_polygon(ggplot2::aes(colour = .data$Group, fill = .data$Group),
                            alpha = 0.12, linewidth = 0.7) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$Group), size = 1.6)
  }

  p_out__ <- p +
    .coord_radar() +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                                labels = c("0", "0.5", "1")) +
    # Long axis names ("PanCK (protein)") break before the bracket.
    ggplot2::scale_x_discrete(labels = function(x) sub(" \\(", "\n(", x)) +
    scale_color_spaomni() +
    scale_fill_spaomni() +
    theme_spaomni() +
    ggplot2::labs(
      title = "Multi-omics feature profiles",
      subtitle = sprintf("Group means per axis, rescaled to [0, 1] across the %d groups%s",
                         length(unique_groups),
                         if (facet) "; grey = mean profile" else ""),
      x = NULL, y = NULL, colour = group_col, fill = group_col) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = if (facet) 7.5 else 9,
                                          colour = "grey15", lineheight = 0.9),
      axis.text.y = ggplot2::element_text(size = 7, colour = "grey50"),
      panel.border = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.ticks = ggplot2::element_blank(),
      # The theme's Cartesian axis lines survive into polar coordinates as a bar
      # down the left of the circle and another underneath it.
      axis.line = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = "grey88", linewidth = 0.3),
      panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      # Axis labels sit outside the circle, so adjacent panels have to be held
      # apart or the label on one panel's left runs into its neighbour's right.
      panel.spacing = ggplot2::unit(1.2, "lines")
    )

  radar_nrow <- ceiling(n_grp_radar / radar_ncol)
  p_out__ <- .save_plot_if_requested(p_out__, save_path,
                          width = if (facet) radar_ncol * 2.65 + 0.5 else 7.5,
                          height = if (facet) radar_nrow * 2.75 + 1.0 else 6.5)
  p_out__
}


#' Radar Coordinate System
#'
#' Polar coordinates that connect vertices with straight lines.
#'
#' @details
#' \code{coord_polar()} treats every layer as curved and subdivides each edge
#' along an arc, which turns a radar polygon into a set of near-circles and
#' hides exactly the shape the chart exists to show. Declaring the coordinate
#' system linear keeps the vertex-to-vertex segments straight; the background
#' rings are drawn by the coord itself and stay circular, which is the
#' conventional radar look.
#'
#' @return A ggproto coordinate system.
#' @keywords internal
.coord_radar <- function() {
  ggplot2::ggproto("CoordRadar", ggplot2::CoordPolar,
                   theta = "x", r = "y", start = 0, direction = 1,
                   clip = "off",
                   is_linear = function(coord) TRUE)
}


#' Collect Radar Axis Values Across Modalities
#'
#' Resolves feature names against the metadata and every assay of an object.
#'
#' @param obj Seurat object.
#' @param features Character vector, optionally named; names become the axis
#'   labels of the returned columns.
#'
#' @details
#' A paired multi-omics object holds the transcripts in one assay and the
#' antibodies in another, so a radar built from the default assay alone can
#' never mix the modalities. Assays are searched in turn, default first, and an
#' assay with no \code{data} layer is skipped rather than read: a raw-counts
#' assay left in an SCT-normalised object would otherwise answer every lookup
#' with counts on a log scale's axis.
#'
#' @return A data frame of observations by axis.
#' @keywords internal
.mo_radar_features <- function(obj, features) {

  # as.character() drops names, so the axis labels have to be taken first.
  labels <- names(features)
  features <- as.character(features)
  if (is.null(labels)) labels <- features
  labels[is.na(labels) | !nzchar(labels)] <- features[is.na(labels) | !nzchar(labels)]

  dedup <- !duplicated(features)
  features <- features[dedup]
  labels <- labels[dedup]

  meta_feats <- intersect(features, colnames(obj@meta.data))
  meta_feats <- meta_feats[vapply(obj@meta.data[meta_feats], is.numeric, logical(1))]
  out <- obj@meta.data[, meta_feats, drop = FALSE]

  remaining <- setdiff(features, colnames(out))
  assays <- Seurat::Assays(obj)
  assays <- c(Seurat::DefaultAssay(obj), setdiff(assays, Seurat::DefaultAssay(obj)))

  for (a in assays) {
    if (length(remaining) == 0) break
    layers <- tryCatch(SeuratObject::Layers(obj[[a]]), error = function(e) character(0))
    if (!"data" %in% layers) next
    mat <- tryCatch(SeuratObject::LayerData(obj, assay = a, layer = "data"),
                    error = function(e) NULL)
    if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) next
    hit <- intersect(remaining, rownames(mat))
    if (length(hit) == 0) next
    out <- cbind(out, as.data.frame(as.matrix(t(mat[hit, , drop = FALSE]))))
    remaining <- setdiff(remaining, hit)
  }

  if (length(remaining) > 0) {
    .msg("warn", paste0("Radar: no metadata column or assay feature named ",
                        paste(remaining, collapse = ", "), "."))
  }

  ord <- intersect(features, colnames(out))
  out <- out[, ord, drop = FALSE]
  colnames(out) <- labels[match(ord, features)]
  out
}

# ============================================================================
# VISUALIZATION: CHORD
# ============================================================================

#' Plot Chord Diagram of ST-SP Correspondence
#'
#' Circular flow diagram of a correspondence matrix: each ribbon runs from an ST
#' label to the SP label it maps onto, and ribbon width is the value in the
#' matrix. Sector names are prefixed with the modality, because ST and SP label
#' sets routinely share names ("Niche_1" exists on both sides) and unprefixed
#' names would silently merge into one sector.
#'
#' @param correspondence_matrix Correspondence matrix (ST rows by SP columns)
#'   from \code{mo_validate_niches()}. Either the row-normalised
#'   \code{correspondence_matrix} or the raw \code{confusion_table} works; the
#'   subtitle states which was given.
#' @param st_label,sp_label Modality names used as sector prefixes
#'   (default: "ST", "SP").
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is drawn on
#'   the current device and not saved.
#' @return The matrix that was drawn, invisibly. The diagram itself is drawn on
#'   a graphics device (circlize is base graphics, not ggplot2), so it cannot be
#'   returned as an object.
#'
#' @export
#' @examples
#' \dontrun{
#' v <- mo_validate_niches(st_obj, sp_obj, matched_pairs = pairs)
#' plot_mo_chord(v$confusion_table, save_path = "out/chord.png")
#' }
plot_mo_chord <- function(correspondence_matrix,
                          st_label = "ST", sp_label = "SP",
                          save_path = NULL) {
  # The old body drew a stacked bar chart -- the same information as
  # plot_mo_alluvial() beside it, with its y axis labelled "Count" while it was
  # showing row-normalised shares. A function documented as a chord diagram
  # should draw one.
  .check_package("circlize")

  mat <- as.matrix(correspondence_matrix)
  storage.mode(mat) <- "double"
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("'correspondence_matrix' needs row names (ST labels) and column ",
         "names (SP labels).", call. = FALSE)
  }
  mat[is.na(mat)] <- 0
  if (sum(mat) <= 0) {
    stop("'correspondence_matrix' is all zero; there is nothing to draw.",
         call. = FALSE)
  }

  # Row sums of 1 mean the caller passed the normalised matrix: every ST label
  # then gets the same sector width regardless of how many observations it
  # holds, and the reader has to be told.
  normalised <- all(abs(rowSums(mat) - 1) < 1e-6)

  rownames(mat) <- paste0(st_label, ": ", rownames(mat))
  colnames(mat) <- paste0(sp_label, ": ", colnames(mat))

  # Ribbons take the colour of the SP sector they land in; the ST sectors are
  # neutral, so the eye follows one label set rather than two competing ones.
  sp_cols <- .group_colors(colnames(mat))
  grid_col <- c(stats::setNames(rep("grey70", nrow(mat)), rownames(mat)),
                sp_cols)
  # chordDiagram() colours a ribbon after its ROW sector by default, so with
  # neutral ST sectors every ribbon came out the same grey and the figure said
  # nothing. Colour by column instead, matching the sector it lands in.
  link_col <- matrix(rep(sp_cols[colnames(mat)], each = nrow(mat)),
                     nrow = nrow(mat), dimnames = dimnames(mat))

  subtitle <- if (normalised) {
    sprintf("Ribbon width is the share of each %s label mapping to an %s label",
            st_label, sp_label)
  } else {
    sprintf("Ribbon width is the number of matched observations; n = %s",
            format(round(sum(mat)), big.mark = ","))
  }

  draw_one <- function() {
    circlize::circos.clear()
    on.exit(circlize::circos.clear(), add = TRUE)
    graphics::par(mar = c(1, 1, 3.4, 1))
    # The default canvas is exactly [-1, 1], so sector labels drawn outside the
    # ring run off the edge and get clipped. Widening the canvas shrinks the
    # ring and leaves a margin for them.
    circlize::circos.par(start.degree = 90, gap.degree = 2.5,
                         points.overflow.warning = FALSE,
                         canvas.xlim = c(-1.4, 1.4),
                         canvas.ylim = c(-1.4, 1.4))
    circlize::chordDiagram(
      mat,
      grid.col = grid_col,
      col = link_col,
      transparency = 0.3,
      directional = 1,
      direction.type = c("diffHeight", "arrows"),
      link.arr.type = "big.arrow",
      link.sort = TRUE, link.decreasing = TRUE,
      annotationTrack = "grid",
      preAllocateTracks = list(track.height = 0.16)
    )
    # Labels outside the ring, turned to follow it: printed flat they overlap
    # each other as soon as there are more than about eight sectors.
    circlize::circos.track(
      track.index = 1,
      panel.fun = function(x, y) {
        circlize::circos.text(
          circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1],
          circlize::CELL_META$sector.index,
          facing = "clockwise", niceFacing = TRUE,
          adj = c(0, 0.5), cex = 0.8)
      },
      bg.border = NA)
    graphics::title(
      main = sprintf("%s to %s label correspondence", st_label, sp_label),
      line = 1.9, cex.main = 1.15, font.main = 2, adj = 0)
    graphics::mtext(subtitle, side = 3, line = 0.5, cex = 0.85, col = "grey30",
                    adj = 0)
  }

  if (is.null(save_path)) {
    draw_one()
    return(invisible(mat))
  }

  # Base graphics: the shared helper opens the device chosen by the extension
  # (PNG/TIFF via ragg, PDF via cairo_pdf, SVG via svglite) and writes any extra
  # formats registered with spaomni_style().
  side <- max(6.5, 0.12 * (nrow(mat) + ncol(mat)) + 5.5)
  .spaomni_save_base_plot(draw_one, save_path, width = side, height = side)
  invisible(mat)
}

# ============================================================================
# VISUALIZATION: SUMMARY
# ============================================================================

#' Multi-Panel Summary Figure of Multi-Omics Integration
#'
#' Creates comprehensive summary visualization combining multiple analysis aspects.
#'
#' @param st_obj Seurat object with ST data
#' @param sp_obj Seurat object with SP data
#' @param joint_obj Seurat object with joint integration
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork summary figure
#'
#' @export
#' @examples
#' \dontrun{
#' plot_mo_summary(st_obj, sp_obj, joint_obj)
#' }
plot_mo_summary <- function(st_obj, sp_obj, joint_obj,
                        save_path = NULL) {
  .validate_seurat(st_obj)
  .validate_seurat(sp_obj)
  .validate_seurat(joint_obj)

  # A section drawn in one flat colour is a silhouette, not a result. Colour
  # each panel by whatever annotation the object carries, and drop the legend:
  # at this size the shape of the annotation is the message, and the dedicated
  # figures carry the key.
  pick_col <- function(obj, candidates) {
    hit <- candidates[candidates %in% colnames(obj@meta.data)]
    if (length(hit) == 0L) return(NULL)
    hit[1]
  }

  section_panel <- function(obj, title, col, fallback_colour) {
    coords <- .get_spatial_coords(obj)
    df <- as.data.frame(coords)[, 1:2, drop = FALSE]
    colnames(df) <- c("x", "y")
    size <- .auto_pt_size_xy(df$x, df$y, width_in = 3.6)

    if (is.null(col)) {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
        .maybe_rasterise(ggplot2::geom_point(colour = fallback_colour, size = size,
                                             alpha = 0.8, shape = 16, stroke = 0),
                         nrow(df))
      note <- .count_label(nrow(df), .obs_unit(obj))
    } else {
      colours <- .resolve_spaomni_colors(obj, col, NULL)
      df$group <- factor(as.character(obj@meta.data[[col]]), levels = names(colours))
      df <- df[!is.na(df$group), , drop = FALSE]
      p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                            colour = .data$group)) +
        .maybe_rasterise(ggplot2::geom_point(size = size, alpha = 0.8,
                                             shape = 16, stroke = 0), nrow(df)) +
        ggplot2::scale_colour_manual(values = colours, drop = FALSE)
      # "observation" is the word the function has for both platforms at once;
      # the reader of one panel is looking at either Visium spots or segmented
      # cells, and the object knows which.
      note <- sprintf("%s, %d %s", .count_label(nrow(df), .obs_unit(obj)),
                      length(colours),
                      .plural(.lower_first(.pretty_label(col)), length(colours)))
    }

    p + ggplot2::coord_equal() +
      ggplot2::labs(title = title, subtitle = note, x = NULL, y = NULL) +
      .theme_st_spatial() +
      ggplot2::theme(legend.position = "none")
  }

  st_col <- pick_col(st_obj, c("spatial_domain", "st_niche", "celltype", "cell_type"))
  sp_col <- pick_col(sp_obj, c("sp_domain", "sp_niche", "sp_cell_type"))
  joint_col <- pick_col(joint_obj, c("joint_domain", "joint_niche"))

  p1 <- section_panel(st_obj, "ST section", st_col, "#1B9E77")
  p2 <- section_panel(sp_obj, "SP section", sp_col, "#D95F02")

  if ("umap" %in% names(joint_obj@reductions)) {
    umap_df <- as.data.frame(Seurat::Embeddings(joint_obj, "umap"))[, 1:2, drop = FALSE]
    colnames(umap_df) <- c("UMAP_1", "UMAP_2")
    size <- .resolve_pt_size(NULL, nrow(umap_df), base = 1.5)

    if (is.null(joint_col)) {
      p3 <- ggplot2::ggplot(umap_df, ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2)) +
        .maybe_rasterise(ggplot2::geom_point(colour = "#7570B3", size = size,
                                             alpha = 0.8, shape = 16, stroke = 0),
                         nrow(umap_df))
      # One column of the joint object is one ST-SP pair, which is what the
      # embedding has one point of.
      note <- .count_label(nrow(umap_df), "matched pair")
    } else {
      colours <- .resolve_spaomni_colors(joint_obj, joint_col, NULL)
      umap_df$group <- factor(as.character(joint_obj@meta.data[[joint_col]]),
                              levels = names(colours))
      p3 <- ggplot2::ggplot(umap_df, ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2,
                                                  colour = .data$group)) +
        .maybe_rasterise(ggplot2::geom_point(size = size, alpha = 0.8,
                                             shape = 16, stroke = 0), nrow(umap_df)) +
        ggplot2::scale_colour_manual(values = colours, drop = FALSE)
      note <- sprintf("%s, %d %s", .count_label(nrow(umap_df), "matched pair"),
                      length(colours),
                      .plural(.lower_first(.pretty_label(joint_col)), length(colours)))
    }
    p3 <- p3 +
      ggplot2::labs(title = "Joint embedding", subtitle = note,
                    x = "UMAP 1", y = "UMAP 2") +
      .theme_st_classic() +
      ggplot2::theme(legend.position = "none")
  } else {
    p3 <- ggplot2::ggplot() + .theme_st_classic() +
      ggplot2::labs(title = "Joint embedding",
                    subtitle = "Not computed; run mo_joint_umap()")
  }

  n_fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
  # The table said "observations" and then abbreviated it to "obs." to make the
  # rows fit, which is how a console log is written, not a figure. Name the
  # units the platforms actually have and pad the columns to whatever width
  # those names need.
  st_unit <- .obs_unit(st_obj)
  sp_unit <- .obs_unit(sp_obj)
  labels <- c(sprintf("ST %s", .plural(st_unit, 2)), "ST genes",
              sprintf("SP %s", .plural(sp_unit, 2)), "SP proteins",
              "Matched pairs",
              sprintf("Pairs per ST %s", st_unit),
              sprintf("Pairs per SP %s", sp_unit))
  values <- c(n_fmt(ncol(st_obj)), n_fmt(nrow(st_obj)),
              n_fmt(ncol(sp_obj)), n_fmt(nrow(sp_obj)),
              n_fmt(ncol(joint_obj)),
              # Matching is many-to-one in both directions, so pairs per
              # observation is a rate, not a percentage: reporting it as a
              # share gave "129.6% of SP".
              sprintf("%.2f", ncol(joint_obj) / ncol(st_obj)),
              sprintf("%.2f", ncol(joint_obj) / ncol(sp_obj)))
  tab <- data.frame(y = rev(seq_along(labels)), label = labels, value = values)
  p4 <- ggplot2::ggplot(tab) +
    ggplot2::geom_text(ggplot2::aes(x = 0, y = .data$y, label = .data$label),
                       hjust = 0, size = 3.6, colour = "grey20") +
    ggplot2::geom_text(ggplot2::aes(x = 1, y = .data$y, label = .data$value),
                       hjust = 1, size = 3.6, fontface = "bold") +
    ggplot2::geom_hline(yintercept = seq_len(nrow(tab) - 1) + 0.5,
                        colour = "grey88", linewidth = 0.3) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0.4, nrow(tab) + 0.6)) +
    ggplot2::labs(title = "Integration summary", x = NULL, y = NULL) +
    theme_spaomni() +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.title = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(10, 24, 10, 24))

  p_out__ <- (p1 + p2) / (p3 + p4) +
    patchwork::plot_annotation(
      title = "Multi-omics integration overview",
      theme = ggplot2::theme(
        # Without a margin the figure title sits on the first panel's own
        # bold title and the two read as one wrapped heading.
        plot.title = ggplot2::element_text(face = "bold",
                                           size = .spaomni_opt("base_size") + 2,
                                           margin = ggplot2::margin(b = 10)),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA)))
  p_out__ <- .save_plot_if_requested(p_out__, save_path, width = 9.6, height = 8.6)
  p_out__
}

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

#' ICP Alignment Helper
#'
#' @keywords internal
.icp_align <- function(source, target, max_iter = 50, tolerance = 1e-5) {
  .check_package("FNN", ".icp_align")

  source <- as.matrix(source)
  target <- as.matrix(target)
  current_source <- source
  prev_error <- Inf

  # accumulated rigid transform, applied as  x %*% t(R_total) + t_total
  R_total <- diag(ncol(source))
  t_total <- rep(0, ncol(source))

  for (iter in seq_len(max_iter)) {
    # Closest target point per source point, via kd-tree. Building the full
    # (n_src + n_tgt)^2 distance matrix each iteration is not feasible for
    # tens of thousands of cells.
    nn <- FNN::get.knnx(target, current_source, k = 1, algorithm = "kd_tree")
    matched_target <- target[nn$nn.index[, 1], , drop = FALSE]

    # Kabsch: centre both clouds, then SVD of the cross-covariance
    centroid_src <- colMeans(current_source)
    centroid_tgt <- colMeans(matched_target)
    src_c <- sweep(current_source, 2, centroid_src)
    tgt_c <- sweep(matched_target, 2, centroid_tgt)

    sv <- svd(t(src_c) %*% tgt_c)
    R <- sv$v %*% t(sv$u)
    if (det(R) < 0) {                     # forbid reflections
      sv$v[, ncol(sv$v)] <- -sv$v[, ncol(sv$v)]
      R <- sv$v %*% t(sv$u)
    }
    t_vec <- as.numeric(centroid_tgt - R %*% centroid_src)

    current_source <- sweep(current_source %*% t(R), 2, t_vec, FUN = "+")
    R_total <- R %*% R_total
    t_total <- as.numeric(R %*% t_total + t_vec)

    error <- mean(rowSums((current_source - matched_target)^2))
    if (is.finite(prev_error) && abs(prev_error - error) < tolerance) break
    prev_error <- error
  }

  # homogeneous transform, so callers can re-apply the fit to new points
  d <- ncol(source)
  transform <- diag(d + 1)
  transform[seq_len(d), seq_len(d)] <- R_total
  transform[seq_len(d), d + 1] <- t_total

  list(
    source_aligned = current_source,
    target = target,
    rotation = R_total,
    translation = t_total,
    transform = transform,
    rmse = sqrt(prev_error),
    iterations = iter
  )
}

#' Adjusted Rand Index
#'
#' @keywords internal
.adjusted_rand_index <- function(x, y) {
  contingency <- table(x, y)
  n <- sum(contingency)

  # Calculate pairwise agreements
  c_ij <- contingency
  a_i <- rowSums(c_ij)
  b_j <- colSums(c_ij)

  agreement <- sum(choose(c_ij, 2))
  expected <- sum(choose(a_i, 2)) * sum(choose(b_j, 2)) / choose(n, 2)
  max_agreement <- (sum(choose(a_i, 2)) + sum(choose(b_j, 2))) / 2

  if (max_agreement == expected) return(0)
  (agreement - expected) / (max_agreement - expected)
}

#' Normalized Mutual Information
#'
#' @keywords internal
.normalized_mutual_info <- function(x, y) {
  contingency <- table(x, y)
  px <- rowSums(contingency) / sum(contingency)
  py <- colSums(contingency) / sum(contingency)

  mi <- 0
  for (i in seq_len(nrow(contingency))) {
    for (j in seq_len(ncol(contingency))) {
      if (contingency[i, j] > 0) {
        pij <- contingency[i, j] / sum(contingency)
        mi <- mi + pij * log(pij / (px[i] * py[j]))
      }
    }
  }

  hx <- -sum(px * log(px + 1e-10))
  hy <- -sum(py * log(py + 1e-10))

  mi / max(hx, hy)
}

#' Jaccard Similarity
#'
#' @keywords internal
.jaccard_similarity <- function(sets_x, sets_y) {
  # Cluster ids are arbitrary labels: comparing sets_x[[i]] against sets_y[[i]]
  # positionally made the score depend on the order Seurat happened to number
  # the clusters in. Score every pair, then greedily take the best one-to-one
  # matching, which is what "how well do the two partitions correspond" means.
  nx <- length(sets_x)
  ny <- length(sets_y)
  if (nx == 0L || ny == 0L) return(NA_real_)

  jac <- outer(seq_len(nx), seq_len(ny), Vectorize(function(i, j) {
    inter <- length(intersect(sets_x[[i]], sets_y[[j]]))
    uni <- length(union(sets_x[[i]], sets_y[[j]]))
    if (uni == 0L) 0 else inter / uni
  }))

  matched <- numeric(0)
  work <- jac
  for (step in seq_len(min(nx, ny))) {
    best <- which.max(work)
    if (length(best) == 0L || !is.finite(work[best]) || work[best] < 0) break
    i <- ((best - 1L) %% nrow(work)) + 1L
    j <- ((best - 1L) %/% nrow(work)) + 1L
    matched <- c(matched, work[i, j])
    work[i, ] <- -Inf
    work[, j] <- -Inf
  }

  mean(matched, na.rm = TRUE)
}

#' Agreement of two partitions under the best one-to-one label matching
#'
#' The fraction of paired observations that agree once each ST label is mapped
#' to the SP label it overlaps most, chosen greedily and without reuse. Unlike
#' \code{sum(diag(table))} this needs neither a square table nor label numbering
#' that already lines up.
#' @keywords internal
.matched_agreement <- function(confusion_table) {
  tab <- as.matrix(confusion_table)
  total <- sum(tab)
  if (total == 0) return(NA_real_)
  hits <- 0
  work <- tab
  for (step in seq_len(min(dim(tab)))) {
    best <- which.max(work)
    if (length(best) == 0L || work[best] <= 0) break
    i <- ((best - 1L) %% nrow(work)) + 1L
    j <- ((best - 1L) %/% nrow(work)) + 1L
    hits <- hits + work[i, j]
    work[i, ] <- -Inf
    work[, j] <- -Inf
  }
  hits / total
}
