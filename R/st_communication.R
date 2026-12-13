#' Ligand-Receptor Database Utilities for SpaOmni
#'
#' @description
#' External adapters and a standardized ligand-receptor (LR) table format for
#' spatial communication analysis. Core communication functions do not ship a
#' curated LR list; users supply a database via \code{st_lr_db_validate()} or an
#' adapter such as \code{st_lr_db_cellchat()}.
#'
#' Standard columns after validation:
#' \describe{
#'   \item{ligand}{Ligand gene symbol (required)}
#'   \item{receptor}{Receptor gene symbol (required)}
#'   \item{pathway}{Signaling pathway or category (default: \code{"unknown"} if missing)}
#'   \item{interaction_id}{Interaction identifier (optional)}
#'   \item{source}{Database provenance (optional)}
#'   \item{species}{Species label, e.g. \code{"human"} (optional)}
#' }
#'
#' @name st_lr_db
NULL

#' Validate and standardize a ligand-receptor database
#'
#' @param x A data.frame or matrix with ligand-receptor columns.
#' @param ligand_col Column name for ligands. Auto-detected when \code{NULL}.
#' @param receptor_col Column name for receptors. Auto-detected when \code{NULL}.
#' @param pathway_col Column name for pathways. Auto-detected when \code{NULL}.
#' @param interaction_id_col Optional interaction ID column name.
#' @param species Optional species label stored in the output.
#' @param source Optional source label (e.g. \code{"CellChat"}, file path).
#' @param unique_pairs Logical; keep unique ligand-receptor-pathway rows
#'   (default: TRUE).
#'
#' @return A standardized data.frame with class \code{c("st_lr_db", "data.frame")}.
#' @examples
#' pairs <- data.frame(
#'   ligand   = c("TGFB1", "IL1B"),
#'   receptor = c("TGFBR1", "IL1R1"),
#'   pathway  = c("TGFb", "IL1")
#' )
#' st_lr_db_validate(pairs, species = "human", source = "example")
#' @export
st_lr_db_validate <- function(x,
                              ligand_col = NULL,
                              receptor_col = NULL,
                              pathway_col = NULL,
                              interaction_id_col = NULL,
                              species = NULL,
                              source = NULL,
                              unique_pairs = TRUE) {
  if (!is.data.frame(x)) {
    stop("lr_db must be a data.frame. Use st_lr_db_import() for files or ",
         "st_lr_db_cellchat() for CellChat.", call. = FALSE)
  }
  if (nrow(x) == 0L) {
    stop("lr_db contains no rows.", call. = FALSE)
  }

  ligand_col <- ligand_col %||% .detect_lr_col(x, c("ligand", "ligand_gene", "ligand.symbol", "Ligand"))
  receptor_col <- receptor_col %||% .detect_lr_col(x, c("receptor", "receptor_gene", "receptor.symbol", "Receptor"))
  pathway_col <- pathway_col %||% .detect_lr_col(x, c("pathway", "pathway_name", "signaling", "pathway.name"), required = FALSE)
  interaction_id_col <- interaction_id_col %||% .detect_lr_col(x, c("interaction_id", "interaction_name", "pair", "pair_id"), required = FALSE)

  if (is.null(ligand_col) || is.null(receptor_col)) {
    stop(
      "Could not detect ligand/receptor columns. Provide ligand_col and ",
      "receptor_col explicitly. Columns found: ",
      paste(colnames(x), collapse = ", "),
      call. = FALSE
    )
  }

  out <- data.frame(
    ligand = as.character(x[[ligand_col]]),
    receptor = as.character(x[[receptor_col]]),
    pathway = if (is.null(pathway_col)) "unknown" else as.character(x[[pathway_col]]),
    interaction_id = if (is.null(interaction_id_col)) NA_character_ else as.character(x[[interaction_id_col]]),
    source = source %||% NA_character_,
    species = species %||% NA_character_,
    stringsAsFactors = FALSE
  )

  out$pathway[is.na(out$pathway) | !nzchar(out$pathway)] <- "unknown"

  keep <- !is.na(out$ligand) & !is.na(out$receptor) &
    nzchar(out$ligand) & nzchar(out$receptor)
  out <- out[keep, , drop = FALSE]

  if (nrow(out) == 0L) {
    stop("No valid ligand-receptor pairs after validation.", call. = FALSE)
  }

  if (unique_pairs) {
    out <- out[!duplicated(out[, c("ligand", "receptor", "pathway")]), , drop = FALSE]
  }

  rownames(out) <- NULL
  attr(out, "lr_db_meta") <- list(
    n_pairs = nrow(out),
    n_ligands = length(unique(out$ligand)),
    n_receptors = length(unique(out$receptor)),
    source = unique(na.omit(out$source)),
    species = unique(na.omit(out$species))
  )
  class(out) <- c("st_lr_db", class(out))
  out
}

#' Import a ligand-receptor database from a file
#'
#' @param file Path to a CSV/TSV/TXT file.
#' @param format File format: \code{"auto"}, \code{"csv"}, or \code{"tsv"}.
#' @param ligand_col,receptor_col,pathway_col Column names in the file. Auto-detected
#'   when \code{NULL} (default).
#' @param interaction_id_col Optional interaction ID column.
#' @param species Optional species label.
#' @param ... Passed to \code{\link[utils]{read.table}} or \code{\link[utils]{read.csv}}.
#'
#' @return Standardized LR database from \code{\link{st_lr_db_validate}}.
#' @examples
#' pairs <- data.frame(
#'   ligand   = c("TGFB1", "IL1B"),
#'   receptor = c("TGFBR1", "IL1R1"),
#'   pathway  = c("TGFb", "IL1")
#' )
#' path <- file.path(tempdir(), "lr_pairs.csv")
#' utils::write.csv(pairs, path, row.names = FALSE)
#' st_lr_db_import(path, species = "human")
#' @export
st_lr_db_import <- function(file,
                            format = c("auto", "csv", "tsv"),
                            ligand_col = NULL,
                            receptor_col = NULL,
                            pathway_col = NULL,
                            interaction_id_col = NULL,
                            species = NULL,
                            ...) {
  if (!file.exists(file)) {
    stop("LR database file not found: ", file, call. = FALSE)
  }

  format <- match.arg(format)
  if (identical(format, "auto")) {
    ext <- tolower(tools::file_ext(file))
    format <- if (ext %in% c("tsv", "txt")) "tsv" else "csv"
  }

  raw <- if (format == "tsv") {
    utils::read.delim(file, stringsAsFactors = FALSE, ...)
  } else {
    utils::read.csv(file, stringsAsFactors = FALSE, ...)
  }

  st_lr_db_validate(
    raw,
    ligand_col = ligand_col,
    receptor_col = receptor_col,
    pathway_col = pathway_col,
    interaction_id_col = interaction_id_col,
    species = species,
    source = normalizePath(file, winslash = "/", mustWork = FALSE)
  )
}

#' Load ligand-receptor pairs from CellChat
#'
#' @param species \code{"human"} or \code{"mouse"}.
#' @param annotation Optional CellChat annotation filter (e.g. \code{"Secreted Signaling"}).
#'   When \code{NULL}, all protein-mediated interactions in CellChatDB are used.
#'
#' @return Standardized LR database.
#' @examples
#' \dontrun{
#' # Needs the CellChat package and its bundled CellChatDB.
#' lr_db <- st_lr_db_cellchat(species = "human",
#'                            annotation = "Secreted Signaling")
#' }
#' @export
st_lr_db_cellchat <- function(species = c("human", "mouse"),
                              annotation = NULL) {
  species <- match.arg(species)
  .check_package("CellChat", "st_lr_db_cellchat")

  db <- switch(species,
    human = CellChat::CellChatDB.human,
    mouse = CellChat::CellChatDB.mouse
  )

  inter <- db$interaction
  if (!is.null(annotation)) {
    if (!"annotation" %in% colnames(inter)) {
      warning("CellChat interaction table has no 'annotation' column; ignoring filter.",
              call. = FALSE)
    } else {
      inter <- inter[inter$annotation %in% annotation, , drop = FALSE]
    }
  }

  if (nrow(inter) == 0L) {
    stop("No CellChat interactions remain after filtering.", call. = FALSE)
  }

  st_lr_db_validate(
    data.frame(
      ligand = inter$ligand,
      receptor = inter$receptor,
      pathway = if ("pathway_name" %in% colnames(inter)) inter$pathway_name else "unknown",
      interaction_id = if ("interaction_name" %in% colnames(inter)) inter$interaction_name else NA,
      stringsAsFactors = FALSE
    ),
    species = species,
    source = "CellChat"
  )
}

#' Report ligand/receptor gene detection rate in a Seurat object
#'
#' Checks how many genes from a standardized LR database are present and
#' expressed in the object's assays (via the same search used by
#' \code{st_communication()}).
#'
#' @param obj Seurat object.
#' @param lr_db Standardized LR database.
#' @param min_detected_cells Minimum number of cells with expression > 0 for a
#'   gene to count as detected (default: 1).
#'
#' @return A list with match counts, rates, and missing gene symbols.
#' @examples
#' \dontrun{
#' lr_db <- st_lr_db_cellchat(species = "human")
#' st_lr_db_match_rate(obj, lr_db)
#' }
#' @export
st_lr_db_match_rate <- function(obj, lr_db, min_detected_cells = 1L) {
  .validate_seurat(obj)
  lr_db <- .normalize_lr_db(lr_db)

  lig_genes <- unique(lr_db$ligand)
  rec_genes <- unique(lr_db$receptor)

  # One assay scan for the whole database, not one per gene.
  ctx <- .lr_expression_context(obj, genes = c(lr_db$ligand, lr_db$receptor))

  lig_detected <- vapply(lig_genes, function(g) {
    vec <- .lr_gene_expression(obj, g, ctx = ctx)
    !is.null(vec) && sum(vec > 0, na.rm = TRUE) >= min_detected_cells
  }, logical(1L))

  rec_detected <- vapply(rec_genes, function(g) {
    vec <- .lr_gene_expression(obj, g, ctx = ctx)
    !is.null(vec) && sum(vec > 0, na.rm = TRUE) >= min_detected_cells
  }, logical(1L))

  pair_detected <- vapply(seq_len(nrow(lr_db)), function(i) {
    lig_detected[match(lr_db$ligand[i], lig_genes)] &&
      rec_detected[match(lr_db$receptor[i], rec_genes)]
  }, logical(1L))

  n_lig <- length(lig_genes)
  n_rec <- length(rec_genes)
  n_pair <- nrow(lr_db)

  list(
    n_ligand = n_lig,
    n_ligand_detected = sum(lig_detected),
    ligand_match_rate = if (n_lig > 0L) sum(lig_detected) / n_lig else NA_real_,
    n_receptor = n_rec,
    n_receptor_detected = sum(rec_detected),
    receptor_match_rate = if (n_rec > 0L) sum(rec_detected) / n_rec else NA_real_,
    n_pair = n_pair,
    n_pair_detected = sum(pair_detected),
    pair_match_rate = if (n_pair > 0L) sum(pair_detected) / n_pair else NA_real_,
    missing_ligands = lig_genes[!lig_detected],
    missing_receptors = rec_genes[!rec_detected],
    assays_searched = .expression_assays(obj)
  )
}

#' @keywords internal
`%||%` <- function(x, y) if (is.null(x)) y else x

#' @keywords internal
.detect_lr_col <- function(x, candidates, required = TRUE) {
  hit <- intersect(candidates, colnames(x))
  if (length(hit) == 0L) {
    if (required) {
      return(NULL)
    }
    return(NULL)
  }
  hit[[1]]
}

#' @keywords internal
.normalize_lr_db <- function(lr_db) {
  if (inherits(lr_db, "st_lr_db")) {
    return(lr_db)
  }
  st_lr_db_validate(lr_db)
}

#' Check whether an assay layer contains expression data
#' @keywords internal
.assay_has_layer <- function(obj, assay, layer = "data") {
  tryCatch({
    # An absent layer is the expected case here (Seurat 5 keeps 'counts' only on
    # some assays); its warning is noise for a probe.
    mat <- suppressWarnings(Seurat::GetAssayData(obj, assay = assay, layer = layer))
    nrow(mat) > 0L && ncol(mat) > 0L && (length(mat) == 0L || sum(mat != 0) > 0L)
  }, error = function(e) {
    FALSE
  })
}

#' Assays to search for ligand-receptor expression (prefer non-empty layers)
#' @keywords internal
.expression_assays <- function(obj) {
  candidates <- unique(c(
    Seurat::DefaultAssay(obj),
    "SCT",
    "Spatial",
    "RNA",
    "spatial",
    names(obj@assays)
  ))
  candidates <- candidates[candidates %in% names(obj@assays)]

  has_expr <- vapply(candidates, function(assay) {
    .assay_has_layer(obj, assay, "data") || .assay_has_layer(obj, assay, "counts")
  }, logical(1L))

  candidates[has_expr]
}

#' Align a named numeric vector to Seurat cell barcodes
#' @keywords internal
.align_named_vector_to_cells <- function(vec, cells) {
  out <- rep(NA_real_, length(cells))
  names(out) <- cells
  if (is.null(vec) || length(vec) == 0L) {
    return(out)
  }
  vec <- as.numeric(vec)
  if (!is.null(names(vec))) {
    matched <- intersect(cells, names(vec))
    out[matched] <- vec[matched]
    return(out)
  }
  if (length(vec) == length(cells)) {
    out <- vec
    names(out) <- cells
  }
  out
}

#' Cache the assay layers searched for ligand/receptor expression
#'
#' \code{.expression_assays()} scans every assay and counts its non-zero
#' entries, and the per-gene lookup used to call it once per gene: on a 29k-spot
#' section that cost ~15 minutes and emitted thousands of "Layer 'data' is
#' empty" warnings just to resolve one LR database. Build the list of usable
#' matrices once and pass it down.
#' @keywords internal
.lr_expression_context <- function(obj, genes = NULL) {
  cells <- colnames(obj)
  assays <- .expression_assays(obj)

  # Pre-slicing the layers to the genes the caller will ask for turns each
  # subsequent lookup into a row read from a few-hundred-row matrix instead of a
  # scan of the full assay.
  wanted <- NULL
  if (!is.null(genes)) {
    parts <- unlist(strsplit(trimws(as.character(genes)), "[_+]", perl = TRUE))
    parts <- unique(parts[nzchar(parts)])
    wanted <- unique(c(parts, toupper(parts),
                       gsub("b", "B", parts, fixed = TRUE)))
  }

  mats <- list()
  labels <- character(0)
  for (assay in assays) {
    for (layer in c("data", "counts")) {
      mat <- tryCatch(
        suppressWarnings(Seurat::GetAssayData(obj, assay = assay, layer = layer)),
        error = function(e) NULL
      )
      if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
        next
      }
      if (!is.null(wanted)) {
        hit <- intersect(wanted, rownames(mat))
        if (length(hit) == 0L) {
          next
        }
        mat <- mat[hit, , drop = FALSE]
      }
      mats[[length(mats) + 1L]] <- mat
      labels <- c(labels, paste(assay, layer, sep = "/"))
    }
  }
  list(cells = cells, mats = mats, layers = labels, assays = assays)
}

#' Extract per-cell expression vector for a single gene symbol
#' @keywords internal
.lr_single_gene_expression <- function(obj, gene, ctx = NULL) {
  if (is.null(ctx)) {
    ctx <- .lr_expression_context(obj)
  }
  cells <- ctx$cells
  aliases <- unique(c(gene, toupper(gene), gsub("b", "B", gene, fixed = TRUE)))

  for (mat in ctx$mats) {
    gene_id <- intersect(aliases, rownames(mat))
    # A gene absent from one layer can still be measured in another. The old
    # code called return(NULL) here, and because that returns from the enclosing
    # function rather than from the tryCatch block, only the first layer was
    # ever searched and every gene missing from it was reported undetected.
    if (length(gene_id) == 0L) {
      next
    }
    mat_cells <- colnames(mat)
    if (is.null(mat_cells)) {
      if (ncol(mat) != length(cells)) {
        next
      }
      mat_cells <- cells
    }
    vec <- tryCatch({
      out <- as.numeric(mat[gene_id[1], mat_cells, drop = TRUE])
      .align_named_vector_to_cells(stats::setNames(out, mat_cells), cells)
    }, error = function(e) {
      NULL
    })
    if (!is.null(vec) && any(is.finite(vec))) {
      return(vec)
    }
  }

  NULL
}

#' Extract per-cell expression for spatial visualization (prefers informative assay/layer)
#' @keywords internal
.lr_gene_expression_plot <- function(obj, gene) {
  parts <- unlist(strsplit(trimws(gene), "[_+]", perl = TRUE))
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) {
    return(NULL)
  }
  if (length(parts) == 1L) {
    return(.lr_single_gene_expression_plot(obj, parts[[1L]]))
  }

  vecs <- lapply(parts, function(g) .lr_single_gene_expression_plot(obj, g))
  if (any(vapply(vecs, is.null, logical(1L)))) {
    return(NULL)
  }
  mat <- do.call(rbind, vecs)
  out <- apply(mat, 2L, min, na.rm = TRUE)
  names(out) <- colnames(mat)
  if (!any(is.finite(out))) {
    return(NULL)
  }
  out
}

#' @keywords internal
.lr_single_gene_expression_plot <- function(obj, gene) {
  cells <- colnames(obj)
  assays <- .expression_assays(obj)
  aliases <- unique(c(gene, toupper(gene), gsub("b", "B", gene, fixed = TRUE)))

  best <- NULL
  best_sd <- -1

  for (assay in assays) {
    for (layer in c("data", "counts")) {
      vec <- tryCatch({
        mat <- Seurat::GetAssayData(obj, assay = assay, layer = layer)
        if (nrow(mat) == 0L || ncol(mat) == 0L) {
          return(NULL)
        }
        gene_id <- intersect(aliases, rownames(mat))
        if (length(gene_id) == 0L) {
          return(NULL)
        }
        mat_cells <- colnames(mat)
        if (is.null(mat_cells)) {
          if (ncol(mat) != length(cells)) {
            return(NULL)
          }
          mat_cells <- cells
        }
        out <- as.numeric(mat[gene_id[1], mat_cells, drop = TRUE])
        .align_named_vector_to_cells(stats::setNames(out, mat_cells), cells)
      }, error = function(e) {
        NULL
      })
      if (is.null(vec) || !any(is.finite(vec))) {
        next
      }
      sd_val <- stats::sd(vec, na.rm = TRUE)
      if (!is.finite(sd_val) || sd_val <= 0) {
        next
      }
      if (sd_val > best_sd) {
        best_sd <- sd_val
        best <- vec
      }
    }
  }

  if (!is.null(best)) {
    return(best)
  }
  vec <- .lr_single_gene_expression(obj, gene)
  if (!is.null(vec) && is.finite(stats::sd(vec, na.rm = TRUE)) &&
      stats::sd(vec, na.rm = TRUE) > 0) {
    return(vec)
  }
  NULL
}

#' @keywords internal
.lr_default_assay_expression <- function(obj, gene) {
  aliases <- unique(c(gene, toupper(gene), gsub("b", "B", gene, fixed = TRUE)))
  cells <- rownames(obj@meta.data)
  if (is.null(cells)) {
    cells <- colnames(obj)
  }
  for (layer in c("data", "counts")) {
    mat <- tryCatch(
      Seurat::GetAssayData(obj, layer = layer),
      error = function(e) NULL
    )
    if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
      next
    }
    hit <- intersect(aliases, rownames(mat))
    if (length(hit) == 0L) {
      next
    }
    # Callers index the result by cell barcode; without names every lookup
    # returned NA and the spatial panels came out entirely grey.
    out <- stats::setNames(as.numeric(mat[hit[1], cells, drop = TRUE]), cells)
    if (any(is.finite(out)) && is.finite(stats::sd(out, na.rm = TRUE)) &&
        stats::sd(out, na.rm = TRUE) > 0) {
      return(out)
    }
  }
  NULL
}

#' Extract per-cell expression; supports ligand/receptor complexes (e.g. \code{IL2RA_IL2RB})
#' @keywords internal
.lr_gene_expression <- function(obj, gene, ctx = NULL) {
  parts <- unlist(strsplit(trimws(gene), "[_+]", perl = TRUE))
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) {
    return(NULL)
  }
  if (is.null(ctx)) {
    ctx <- .lr_expression_context(obj)
  }
  if (length(parts) == 1L) {
    return(.lr_single_gene_expression(obj, parts[[1L]], ctx = ctx))
  }

  vecs <- lapply(parts, function(g) .lr_single_gene_expression(obj, g, ctx = ctx))
  if (any(vapply(vecs, is.null, logical(1L)))) {
    return(NULL)
  }
  mat <- do.call(rbind, vecs)
  out <- apply(mat, 2L, min, na.rm = TRUE)
  names(out) <- colnames(mat)
  if (!any(is.finite(out))) {
    return(NULL)
  }
  out
}

#' Run Spatial Cell-Cell Communication Analysis
#'
#' Performs spatial cell-cell communication analysis. The default method is
#' \code{simple_lr}, which scores ligand-receptor pairs on spatial neighbor edges
#' using the user-supplied \code{lr_db}.
#'
#' When \code{method = "CellChat"}, inference uses CellChat's built-in
#' \code{CellChatDB} for the given \code{species}; the user \code{lr_db} is
#' \strong{not} passed into CellChat. It is still required because it drives
#' (i) gene match QC, (ii) spatial auxiliary outputs (\code{cell_pairs},
#' \code{cell_strength}, \code{distance_decay}) after a successful CellChat run,
#' and (iii) fallback if CellChat fails or returns no interactions.
#'
#' @param obj Seurat object with spatial coordinates
#' @param group_by Column in metadata for cell type annotation (default: "cell_type")
#' @param method Method to use: \code{"simple_lr"} (default) or \code{"CellChat"}
#' @param species Species label for CellChat's internal database (\code{"human"} or
#'   \code{"mouse"}). Ignored by \code{simple_lr}.
#' @param lr_db Standardized ligand-receptor database from \code{\link{st_lr_db_validate}},
#'   \code{\link{st_lr_db_cellchat}}, or \code{\link{st_lr_db_import}}. Always
#'   required; see Details for how it is used under each \code{method}.
#' @param use_spatial_distance Logical; score only spatially neighboring spots/cells
#'   (default: TRUE)
#' @param spatial_k Number of spatial nearest neighbors when building the interaction
#'   graph (default: 6)
#' @param max_distance Optional maximum spatial distance for neighbor pairs
#' @param n_perm Number of label-permutation rounds for empirical p-values (default: 100)
#' @param seed Optional random seed for permutation tests.
#' @param null_missing Logical; when \code{TRUE}, leave p-values as \code{NA} when
#'   permutation nulls are unavailable instead of defaulting to 1.
#' @param max_lr_pairs Maximum number of ligand-receptor pairs to score
#'   (default: 150). Scoring cost is proportional to pairs times edges; the
#'   pairs with the strongest signal on the neighbour graph are kept.
#' @param max_edges Maximum number of spatial neighbour edges to score
#'   (default: 50000). Larger graphs are thinned by random edge sampling, which
#'   leaves the per-group mean interaction strength unbiased.
#' @param niche_col Optional column name for spatial niche annotation
#' @param domain_col Optional column name for spatial domain annotation
#'
#' @return Seurat object with communication results stored in
#'   \code{obj@misc$spaomni$communication} (and mirrored at
#'   \code{obj@misc$st_communication} for backward compatibility).
#'   The result list contains \code{lr_pairs} (cell-type summary), \code{cell_pairs}
#'   (spot-level spatial scores), \code{cell_strength}, \code{distance_decay}, and
#'   \code{lr_db_match} (gene detection summary).
#'
#' @details
#' \strong{CellChat and \code{lr_db}:} CellChat always uses its own
#' \code{CellChatDB.*} object selected by \code{species}. Your \code{lr_db} is used
#' for spatial auxiliary tables and QC only, except when the entire analysis falls
#' back to \code{simple_lr}.
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' lr_db <- st_lr_db_cellchat("human")
#' comm <- st_communication(st_obj, group_by = "cell_type", lr_db = lr_db)
#' }
#' @export
st_communication <- function(obj,
                             group_by = "cell_type",
                             method = c("simple_lr", "CellChat"),
                             species = c("human", "mouse"),
                             lr_db,
                             use_spatial_distance = TRUE,
                             spatial_k = 6,
                             max_distance = NULL,
                             n_perm = 100,
                             seed = NULL,
                             null_missing = FALSE,
                             max_lr_pairs = 150L,
                             max_edges = 50000L,
                             niche_col = NULL,
                             domain_col = NULL) {
  .validate_seurat(obj)
  method <- match.arg(method)
  species <- match.arg(species)

  if (missing(lr_db)) {
    stop(
      "lr_db is required. Load one with st_lr_db_cellchat(), st_lr_db_import(), ",
      "or st_lr_db_validate(your_table).",
      call. = FALSE
    )
  }
  lr_db <- .normalize_lr_db(lr_db)
  lr_db_match <- st_lr_db_match_rate(obj, lr_db)
  if (is.finite(lr_db_match$pair_match_rate) && lr_db_match$pair_match_rate < 0.05) {
    warning(
      sprintf(
        "Low LR gene match rate: %.1f%% of pairs detected in expression assays. ",
        100 * lr_db_match$pair_match_rate
      ),
      "Missing ligands: ", paste(head(lr_db_match$missing_ligands, 5), collapse = ", "),
      if (length(lr_db_match$missing_ligands) > 5) " ..." else "",
      call. = FALSE
    )
  }

  # Check for required metadata
  if (!group_by %in% colnames(obj@meta.data)) {
    stop(sprintf("Column '%s' not found in metadata", group_by), call. = FALSE)
  }

  # Get spatial coordinates
  coords <- .get_spatial_coords(obj)
  if (nrow(coords) == 0) {
    stop("No spatial coordinates found in object", call. = FALSE)
  }

  lr_args <- list(
    lr_db = lr_db,
    use_spatial_distance = use_spatial_distance,
    spatial_k = spatial_k,
    max_distance = max_distance,
    n_perm = n_perm,
    seed = seed,
    null_missing = null_missing,
    max_lr_pairs = max_lr_pairs,
    max_edges = max_edges,
    lr_db_match = lr_db_match
  )

  if (method == "simple_lr") {
    result <- do.call(.run_simple_lr, c(list(obj, group_by, species, coords), lr_args))
  } else if (method == "CellChat") {
    if (requireNamespace("CellChat", quietly = TRUE)) {
      .msg("Using CellChat for communication analysis (CellChatDB; user lr_db used for spatial auxiliary only)")
      result <- .run_cellchat(obj, group_by, species, coords)
      if (nrow(result$lr_pairs) > 0L) {
        spatial_aux <- tryCatch(
          do.call(
            .run_simple_lr,
            c(list(obj, group_by, species, coords), lr_args, list(spatial_only = TRUE))
          ),
          error = function(e) {
            warning(
              "Spatial auxiliary scoring failed after CellChat: ",
              conditionMessage(e),
              call. = FALSE
            )
            list(
              cell_pairs = data.frame(),
              cell_strength = data.frame(),
              distance_decay = data.frame(),
              lr_db_match = lr_db_match
            )
          }
        )
        result$cell_pairs <- spatial_aux$cell_pairs
        result$cell_strength <- spatial_aux$cell_strength
        result$distance_decay <- spatial_aux$distance_decay
        result$lr_db_match <- spatial_aux$lr_db_match
        result$spatial_auxiliary <- "simple_lr"
      } else {
        warning("method = 'CellChat' was requested but CellChat returned no ",
                "interactions; results were produced by the simpler 'simple_lr' ",
                "co-expression scorer instead. They are NOT CellChat inferences -- ",
                "check result$method before reporting.", call. = FALSE)
        .msg("CellChat returned no interactions; falling back to simple_lr method")
        result <- do.call(.run_simple_lr, c(list(obj, group_by, species, coords), lr_args))
        result$method <- "simple_lr_fallback"
      }
    } else {
      warning("method = 'CellChat' was requested but the CellChat package is not ",
              "installed; results were produced by the simpler 'simple_lr' ",
              "co-expression scorer instead. They are NOT CellChat inferences. ",
              "Install CellChat, or set method = 'simple_lr' explicitly -- ",
              "check result$method before reporting.", call. = FALSE)
      .msg("CellChat not available, falling back to simple_lr method")
      result <- do.call(.run_simple_lr, c(list(obj, group_by, species, coords), lr_args))
      result$method <- "simple_lr_fallback"
    }
  }

  # Add niche/domain analysis if specified
  if (!is.null(niche_col)) {
    if (niche_col %in% colnames(obj@meta.data)) {
      result$niche_analysis <- .analyze_niche_communication(
        obj, result, group_by, niche_col, coords
      )
    }
  }

  if (!is.null(domain_col)) {
    if (domain_col %in% colnames(obj@meta.data)) {
      result$domain_analysis <- .analyze_domain_communication(
        obj, result, group_by, domain_col, coords
      )
    }
  }

  # Store results
  if (is.null(result$lr_db_match)) {
    result$lr_db_match <- lr_db_match
  }
  if (is.null(obj@misc$spaomni)) {
    obj@misc$spaomni <- list()
  }
  obj@misc$spaomni$communication <- result
  obj@misc$st_communication <- result
  .msg("info", "Spatial communication analysis complete")

  return(obj)
}

#' Calculate Communication Strength
#'
#' Computes communication strength between cell type pairs from communication results.
#'
#' @param comm_result Seurat object returned by \code{st_communication()}, or the
#'   communication result list stored in \code{obj@misc$st_communication}
#' @param group_by Grouping variable for communication analysis
#'
#' @return Matrix of communication strengths (rows: source, cols: target cell types)
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' comm <- st_communication(st_obj)
#' strength_mat <- st_communication_strength(comm)
#' }
#' @export
st_communication_strength <- function(comm_result, group_by = "cell_type") {
  comm_result <- .extract_comm_result(comm_result, require_lr = TRUE)
  lr_data <- comm_result$lr_pairs
  if (nrow(lr_data) == 0) {
    stop("No ligand-receptor interactions found in communication results", call. = FALSE)
  }

  lr_data <- lr_data[
    !is.na(lr_data$source) & !is.na(lr_data$target) &
      nzchar(as.character(lr_data$source)) & nzchar(as.character(lr_data$target)),
    ,
    drop = FALSE
  ]
  if (nrow(lr_data) == 0) {
    stop("No valid cell-type pairs found in communication results", call. = FALSE)
  }

  cell_types <- sort(unique(c(lr_data$source, lr_data$target)))

  # Initialize strength matrix
  strength_matrix <- matrix(
    0,
    nrow = length(cell_types),
    ncol = length(cell_types),
    dimnames = list(cell_types, cell_types)
  )

  # Aggregate strength by cell type pair
  for (i in seq_len(nrow(lr_data))) {
    source <- lr_data$source[i]
    target <- lr_data$target[i]
    strength <- lr_data$interaction_strength[i]
    if (!is.finite(strength)) {
      next
    }
    strength_matrix[source, target] <- strength_matrix[source, target] + strength
  }

  strength_matrix[is.na(strength_matrix)] <- 0
  strength_matrix
}

#' Canvas for a square-tile ggplot heatmap
#'
#' @param n_x,n_y Number of columns / rows.
#' @param x_labels,y_labels Tick labels (for their printed width).
#' @param rotate_x Whether the x labels are rotated (45 or 90 degrees).
#' @param tile Tile edge in inches.
#' @param legend_in Width reserved for the colour bar.
#' @return c(width, height) in inches.
#' @noRd
.comm_tile_canvas <- function(n_x, n_y, x_labels, y_labels, rotate_x = TRUE,
                              tile = 0.32, legend_in = 1.5, title_in = 0) {
  y_in <- .text_width_in(y_labels)
  x_in <- if (rotate_x) .text_width_in(x_labels) * 0.75 else 0.25
  c(width = max(n_x * tile + y_in + legend_in + 0.8, title_in + 0.5),
    height = n_y * tile + x_in + 1.45)
}

#' Sequential "mako" fill scale for communication strength
#'
#' Trimmed at both ends: the dark end of mako is near-black and its light end
#' is indistinguishable from the white page (and from blank, undetected pairs).
#' @noRd
.comm_fill_scale <- function(name, ...) {
  ggplot2::scale_fill_viridis_c(option = "mako", direction = -1,
                                begin = 0.12, end = 0.9, name = name,
                                guide = .colourbar(barheight = 5), ...)
}


#' Plot L-R Bubble Plot
#'
#' Visualize ligand-receptor pair interactions as bubble plot.
#'
#' @param comm_result Seurat object returned by \code{st_communication()}, or the
#'   communication result list stored in \code{obj@misc$st_communication}
#' @param top_n Number of top interactions to display (default: 30)
#' @param source Filter by source cell type (optional)
#' @param target Filter by target cell type (optional)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_lr_bubble(st_obj)
#' print(p)
#' }
#' @export
plot_st_lr_bubble <- function(comm_result, top_n = 30, source = NULL, target = NULL,
                        save_path = NULL) {
  comm_result <- .extract_comm_result(comm_result, require_lr = TRUE)
  lr_data <- comm_result$lr_pairs
  if (nrow(lr_data) == 0) {
    stop("No ligand-receptor interactions to plot", call. = FALSE)
  }

  # Filter if specified
  if (!is.null(source)) {
    lr_data <- lr_data[lr_data$source == source, ]
  }
  if (!is.null(target)) {
    lr_data <- lr_data[lr_data$target == target, ]
  }

  # Get top interactions
  if (nrow(lr_data) > top_n) {
    lr_data <- lr_data[order(-lr_data$interaction_strength), ][1:top_n, ]
  }

  # Create pair labels
  lr_data$pair <- paste(lr_data$ligand, "-", lr_data$receptor)
  lr_data$cell_pair <- paste(lr_data$source, "->", lr_data$target)
  sig_col <- if ("fdr" %in% colnames(lr_data)) "fdr" else "pvalue"

  # Create bubble plot
  # Senders/receivers in natural order top-down; L-R pairs by total strength.
  cp_lv <- unique(lr_data$cell_pair[order(match(lr_data$source,
                                                .plot_level_order(lr_data$source)),
                                          match(lr_data$target,
                                                .plot_level_order(lr_data$target)))])
  lr_data$cell_pair <- factor(lr_data$cell_pair, levels = rev(cp_lv))
  pair_tot <- tapply(lr_data$interaction_strength, lr_data$pair, sum)
  lr_data$pair <- factor(lr_data$pair,
                         levels = names(sort(pair_tot, decreasing = TRUE)))

  p <- ggplot2::ggplot(lr_data, ggplot2::aes(x = .data$pair, y = .data$cell_pair,
                           size = .data$interaction_strength,
                           color = -log10(.data[[sig_col]] + 1e-10))) +
    ggplot2::geom_point(alpha = 0.95, stroke = 0) +
    ggplot2::scale_size_continuous(name = "Interaction\nstrength", range = c(1.8, 7)) +
    # -log10(FDR) is strictly positive and has no null in the middle of its
    # range, but the package's diverging ramp put white at the midpoint, so
    # moderately significant pairs were drawn as if they were the neutral value.
    # Sequential ramp, and mark the 0.05 line so the colour has a reference.
    ggplot2::scale_colour_viridis_c(
      # Trim the ends: mako runs to near-black, and at 20 points the whole
      # significant half of the range collapsed into indistinguishable blobs.
      option = "mako", direction = -1, begin = 0.15, end = 0.88,
      name = if (identical(sig_col, "fdr")) "-log10(FDR)" else "-log10(p-value)",
      guide = .colourbar(barheight = 4.5)) +
    ggplot2::guides(size = ggplot2::guide_legend(order = 2)) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   legend.position = "right") +
    ggplot2::labs(
      title = "Top ligand-receptor interactions",
      subtitle = sprintf(
        "%d %s shown, ranked by interaction strength; %s = 0.05 at %.2f",
        nrow(lr_data), .plural("pair", nrow(lr_data)),
        toupper(sig_col), -log10(0.05)),
      x = "Ligand - receptor pair", y = "Sender -> receiver")

  n_pair <- nlevels(lr_data$pair)
  n_cp <- nlevels(lr_data$cell_pair)
  lab_in <- .text_width_in(levels(lr_data$cell_pair))
  x_in <- .text_width_in(levels(lr_data$pair)) * 0.72
  p <- .save_plot_if_requested(
    p, save_path,
    width  = max(5.5, 0.42 * n_pair + lab_in + 2.4, x_in + lab_in + 0.6),
    height = min(14, 0.3 * n_cp + x_in + 1.9))
  p
}

#' Plot Cell Communication Network
#'
#' Visualize aggregated cell-type communication as a directed network graph.
#' Nodes are colored by cell type; edge color matches the sender cell type and
#' edge width reflects total interaction strength. Requires \pkg{igraph} and
#' \pkg{ggraph}.
#'
#' @param comm_result Seurat object returned by \code{st_communication()}, or the
#'   communication result list stored in \code{obj@misc$st_communication}
#' @param layout Network layout algorithm: \code{"circle"}, \code{"spring"},
#'   or \code{"kk"} (default: \code{"circle"})
#' @param edge_width_scale Scale factor for edge width (default: 1)
#' @param top_n Keep only the \code{top_n} strongest directed cell-type pairs
#'   (default: 30). With every pair drawn, a nine-cell-type panel is 72 crossing
#'   edges and nothing is legible; set \code{NULL} or \code{Inf} to keep all.
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A \pkg{ggraph}/\pkg{ggplot2} object, or \code{NULL} if required
#'   packages are unavailable.
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' lr_db <- st_lr_db_cellchat("human")
#' comm_result <- st_communication(st_obj, group_by = "cell_type", lr_db = lr_db)
#' p <- plot_st_comm_network(comm_result)
#' print(p)
#' }
#' @export
plot_st_comm_network <- function(comm_result, layout = "circle", edge_width_scale = 1,
                        top_n = 30,
                        save_path = NULL) {
  if (!(.check_package("igraph") & .check_package("ggraph"))) {
    .msg("warn", "igraph and ggraph required for network visualization")
    return(NULL)
  }

  comm_result <- .extract_comm_result(comm_result, require_lr = TRUE)
  lr_data <- comm_result$lr_pairs
  if (nrow(lr_data) == 0) {
    stop("No ligand-receptor interactions to plot", call. = FALSE)
  }

  # Create network edges with aggregated strengths
  edges <- stats::aggregate(
    interaction_strength ~ source + target,
    data = lr_data,
    FUN = sum,
    na.rm = TRUE
  )
  n_edges_all <- nrow(edges)
  # Keep the full cell-type set even after thinning, so a type that sends no
  # top-ranked signal still appears (as an isolated node) rather than silently
  # vanishing from the panel.
  all_types <- sort(unique(c(edges$source, edges$target)))
  if (!is.null(top_n) && is.finite(top_n) && n_edges_all > top_n) {
    edges <- edges[order(-edges$interaction_strength), , drop = FALSE]
    edges <- edges[seq_len(as.integer(top_n)), , drop = FALSE]
  }

  # Node size carries the sending activity of each cell type. Degree was used
  # before, but in an all-pairs graph every degree is within one or two of every
  # other, so the size legend spanned 15-18 and encoded nothing.
  out_strength <- stats::setNames(
    as.numeric(tapply(edges$interaction_strength, edges$source, sum)),
    names(tapply(edges$interaction_strength, edges$source, sum)))
  nodes <- .plot_level_order(all_types)
  # Same colour per cell type as in every other figure (registry-aware).
  col_map <- .group_colors(nodes)

  # Create igraph object
  g <- igraph::graph_from_data_frame(d = edges, vertices = nodes, directed = TRUE)
  igraph::E(g)$weight <- edges$interaction_strength
  igraph::E(g)$sender <- edges$source
  igraph::V(g)$out_strength <- ifelse(is.na(out_strength[igraph::V(g)$name]), 0,
                                      out_strength[igraph::V(g)$name])

  # Create layout
  if (layout == "circle") {
    layout_mat <- igraph::layout_in_circle(g)
  } else if (layout == "spring") {
    layout_mat <- igraph::layout_with_fr(g)
  } else if (layout == "kk") {
    layout_mat <- igraph::layout_with_kk(g)
  } else {
    layout_mat <- igraph::layout_with_fr(g)
  }

  legend_size_col <- "grey45"
  legend_edge_col <- "grey45"

  subtitle <- sprintf("%s of %d directed cell-type pairs",
                      if (nrow(edges) < n_edges_all) paste0("Strongest ", nrow(edges))
                      else paste0("All ", nrow(edges)),
                      n_edges_all)

  p <- ggraph::ggraph(g, layout = layout_mat) +
    # Curved fan edges separate the two directions of a pair, which overlapping
    # straight lines did not, and the caps keep the arrowheads clear of the nodes.
    ggraph::geom_edge_fan(
      ggplot2::aes(width = weight, edge_colour = sender),
      arrow = grid::arrow(length = grid::unit(2.2, "mm"), type = "closed"),
      start_cap = ggraph::circle(0.28, "cm"),
      end_cap = ggraph::circle(0.28, "cm"),
      alpha = 0.55
    ) +
    ggraph::geom_node_point(
      ggplot2::aes(size = .data$out_strength, colour = name),
      alpha = 0.9
    ) +
    ggraph::geom_node_text(ggplot2::aes(label = name), size = 3,
                           repel = TRUE, fontface = "bold", colour = "grey10",
                           bg.color = "white", bg.r = 0.1,
                           point.padding = grid::unit(0.3, "cm"),
                           box.padding = grid::unit(0.12, "cm"),
                           max.overlaps = Inf, seed = 42) +
    ggplot2::scale_size_continuous(
      name = "Outgoing\nstrength",
      range = c(3, 10)
    ) +
    ggraph::scale_edge_width(
      name = "Strength",
      range = c(0.5, edge_width_scale * 3)
    ) +
    ggraph::scale_edge_colour_manual(values = col_map, guide = "none") +
    ggplot2::scale_color_manual(values = col_map, guide = "none") +
    ggplot2::guides(
      size = ggplot2::guide_legend(
        order = 1,
        override.aes = list(colour = legend_size_col, alpha = 0.85)
      ),
      edge_width = ggplot2::guide_legend(
        order = 2,
        override.aes = list(edge_colour = legend_edge_col, alpha = 0.65)
      )
    ) +
    # Room around the outermost nodes for their labels.
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.1)) +
    # Without a fixed aspect the circular layout is drawn as a wide ellipse.
    ggplot2::coord_fixed(clip = "off") +
    theme_spaomni() +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      legend.box = "vertical",
      plot.caption = ggplot2::element_text(hjust = 0)
    ) +
    ggplot2::labs(title = "Cell communication network", subtitle = subtitle,
                  x = NULL, y = NULL,
                  caption = paste0("Edge width = summed LR interaction strength; ",
                                   "arrow points to the receiver\n",
                                   "Node area = outgoing strength"))

  p <- .save_plot_if_requested(p, save_path, width = 7.6, height = 6.6)
  p
}

#' Plot Communication Chord Diagram
#'
#' Visualize cell-cell communication using chord diagram.
#'
#' @param comm_result Communication results from st_communication()
#' @param group_by Grouping variable (default: "cell_type")
#' @param min_frac Numeric in [0, 1). Drop sender-receiver pairs whose summed
#'   score is below this fraction of the strongest pair's (default: \code{0.1}).
#'   Set to \code{0} to draw every positive pair.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_chord(st_obj)
#' print(p)
#' }
#' @export
plot_st_comm_chord <- function(comm_result, group_by = "cell_type",
                        min_frac = 0.1,
                        save_path = NULL) {
  if (!.check_package("circlize")) {
    .msg("circlize package required for chord diagrams")
    return(NULL)
  }

  comm_result <- .extract_comm_result(comm_result, require_lr = TRUE)
  strength_matrix <- st_communication_strength(comm_result, group_by)
  strength_matrix[is.na(strength_matrix)] <- 0

  if (!is.numeric(min_frac) || length(min_frac) != 1L || is.na(min_frac) ||
      min_frac < 0 || min_frac >= 1) {
    stop("min_frac must be a single number in [0, 1)", call. = FALSE)
  }

  max_val <- max(strength_matrix, na.rm = TRUE)
  if (!is.finite(max_val) || max_val <= 0) {
    stop("No positive communication strength to display in chord diagram.",
         call. = FALSE)
  }
  # Colours keyed on every cell type before thresholding, so dropping weak
  # pairs never shifts the colour of the ones that remain.
  all_cols <- .group_colors(union(rownames(strength_matrix),
                                  colnames(strength_matrix)))
  # Same rule as plot_st_niche_interaction_chord(): keep pairs that are at
  # least min_frac of the strongest, then drop cell types left with no ribbon.
  strength_matrix[strength_matrix < min_frac * max_val] <- 0
  keep <- rowSums(strength_matrix) + colSums(strength_matrix) > 0
  strength_matrix <- strength_matrix[keep, keep, drop = FALSE]

  if (nrow(strength_matrix) < 2L) {
    stop(
      "Fewer than two cell types remain after min_frac = ", min_frac,
      ". Lower min_frac to keep more pairs.",
      call. = FALSE
    )
  }

  grid_col <- all_cols[names(all_cols) %in% rownames(strength_matrix)]

  .spaomni_chord(
    strength_matrix, grid_col,
    title = "Cell-cell communication network",
    caption = sprintf(paste0(
      "Ribbon width and sector axes: summed ligand-receptor score; ",
      "arrows point from sender to receiver. ",
      "Pairs below %g%% of the strongest omitted."), 100 * min_frac),
    save_path = save_path)

  invisible(NULL)
}

#' Plot Sender-Receiver Heatmap
#'
#' Visualize sender-receiver communication strength as heatmap.
#'
#' @param comm_result Communication results from st_communication()
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_sender_receiver(st_obj)
#' print(p)
#' }
#' @export
plot_st_comm_sender_receiver <- function(comm_result,
                        save_path = NULL) {
  comm_result <- .extract_comm_result(comm_result, require_lr = TRUE)
  strength_matrix <- st_communication_strength(comm_result)

  # Convert to long format for ggplot
  sr_data <- reshape2::melt(strength_matrix)
  colnames(sr_data) <- c("source", "target", "strength")

  # Rows are laid out bottom-up on a discrete y axis, which flipped the matrix
  # against its own column order; reverse so the diagonal runs top-left down.
  lv <- .plot_level_order(c(as.character(sr_data$source),
                            as.character(sr_data$target)))
  sr_data$source <- factor(as.character(sr_data$source), levels = rev(lv))
  sr_data$target <- factor(as.character(sr_data$target), levels = lv)
  n_type <- length(lv)
  tile <- if (n_type > 24) 0.24 else 0.32

  p <- ggplot2::ggplot(sr_data, ggplot2::aes(x = .data$target, y = .data$source,
                                             fill = .data$strength)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    # Communication strength is strictly positive with no null in the middle of
    # its range; the package's diverging RdBu put white at an arbitrary
    # mid-range value, so "moderate" read as "none". Sequential ramp instead.
    .comm_fill_scale("Communication\nstrength") +
    ggplot2::coord_equal(expand = FALSE) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   axis.ticks = ggplot2::element_blank()) +
    ggplot2::labs(title = "Cell-cell communication strength",
                  subtitle = "Summed ligand-receptor score,\nsender (row) to receiver (column)",
                  x = "Receiver cell type", y = "Sender cell type")

  cv <- .comm_tile_canvas(n_type, n_type, lv, lv, tile = tile)
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}

#' Plot Communication Strength on Spatial Coordinates
#'
#' Visualize communication strength mapped onto spatial coordinates.
#'
#' @param obj Seurat object
#' @param comm_result Communication results from st_communication()
#' @param pathway Filter by specific pathway (optional)
#' @param pt.size Point size (default: 2)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_spatial(st_obj)
#' print(p)
#' # Save with white background
#' plot_st_comm_spatial(st_obj, save_path = "out/plot_st_comm_spatial.png")
#' }
#' @export
plot_st_comm_spatial <- function(obj, comm_result, pathway = NULL, pt.size = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  user_pt <- pt.size
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)
  comm_result <- .extract_comm_result(comm_result, require_lr = FALSE)

  coords <- .get_spatial_coords(obj)
  if (nrow(coords) == 0) {
    stop("No spatial coordinates found", call. = FALSE)
  }

  cell_strength <- comm_result$cell_strength
  if (is.null(cell_strength) || nrow(cell_strength) == 0L) {
    stop("Per-cell communication scores not found. Re-run st_communication().",
         call. = FALSE)
  }

  if (!is.null(pathway) && "cell_pairs" %in% names(comm_result)) {
    cell_pairs <- comm_result$cell_pairs
    cell_pairs <- cell_pairs[cell_pairs$pathway == pathway, , drop = FALSE]
    if (nrow(cell_pairs) == 0L) {
      stop(
        sprintf("No cell_pairs matched pathway '%s'.", pathway),
        call. = FALSE
      )
    }
    sender <- stats::aggregate(score ~ sender_cell, data = cell_pairs, FUN = sum)
    receiver <- stats::aggregate(score ~ receiver_cell, data = cell_pairs, FUN = sum)
    cell_strength <- data.frame(
      cell = unique(c(sender$sender_cell, receiver$receiver_cell)),
      stringsAsFactors = FALSE
    )
    cell_strength$sender_strength <- sender$score[match(cell_strength$cell, sender$sender_cell)]
    cell_strength$receiver_strength <- receiver$score[match(cell_strength$cell, receiver$receiver_cell)]
    cell_strength$sender_strength[is.na(cell_strength$sender_strength)] <- 0
    cell_strength$receiver_strength[is.na(cell_strength$receiver_strength)] <- 0
    cell_strength$strength <- cell_strength$sender_strength + cell_strength$receiver_strength
  } else if (!is.null(pathway)) {
    stop("pathway filter requires cell_pairs in comm_result.", call. = FALSE)
  }

  plot_df <- coords
  coord_cells <- if (!is.null(rownames(coords))) rownames(coords) else colnames(obj)
  plot_df$strength <- cell_strength$strength[match(coord_cells, cell_strength$cell)]
  plot_df$strength[is.na(plot_df$strength)] <- 0
  xy_cols <- .coord_xy_cols(coords)

  # Per-spot strength is heavily right-skewed: a few hundred spots carry values
  # an order of magnitude above the bulk, and on a linear scale spanning them
  # the whole section rendered as one flat blue. Cap the colour scale at the
  # 99th percentile and squish the tail into the end colour.
  lim <- stats::quantile(plot_df$strength, 0.99, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- max(plot_df$strength, na.rm = TRUE)
  n_over <- sum(plot_df$strength > lim, na.rm = TRUE)
  # Draw the strong spots last so they are not buried under the weak ones.
  plot_df <- plot_df[order(plot_df$strength), , drop = FALSE]

  leg_in <- max(1.1, .text_width_in("Communication", .spaomni_opt("base_size")) + 0.4)
  cv <- .spatial_canvas(plot_df[[xy_cols[1]]], plot_df[[xy_cols[2]]],
                        legend_in = leg_in)
  if (is.null(user_pt)) {
    pt.size <- .auto_pt_size_xy(plot_df[[xy_cols[1]]], plot_df[[xy_cols[2]]],
                                width_in = cv[["width"]] - leg_in - 0.35)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[xy_cols[1]]],
                                             y = .data[[xy_cols[2]]],
                                             colour = .data$strength)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0), nrow(plot_df)) +
    # Sequential quantity, sequential ramp; the diverging RdBu put white at an
    # arbitrary mid-range strength. Trimmed so zero is a visible pale tint and
    # the top is navy rather than black.
    ggplot2::scale_colour_viridis_c(option = "mako", direction = -1,
                                    begin = 0.12, end = 0.9,
                                    limits = c(0, lim), oob = scales::squish,
                                    name = "Communication\nstrength",
                                    guide = .colourbar(barheight = 5)) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    theme_spaomni_spatial() +
    ggplot2::labs(
      title = "Spatial communication strength",
      subtitle = sprintf(
        "Per-spot summed ligand-receptor score%s",
        if (n_over > 0)
          # Second line: the one-line version ran off the right edge.
          sprintf("\nScale capped at the 99th percentile (%.0f); %d %s above it",
                  lim, n_over, .plural("spot", n_over))
        else ""),
      x = NULL, y = NULL)

  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]] + 0.2)
  p
}

#' Plot Pathway-Level Communication Heatmap
#'
#' Visualize communication strength aggregated by pathway.
#'
#' @param comm_result Communication results from st_communication()
#' @param top_n Number of top pathways to display (default: 20)
#' @param top_pairs Integer. Number of cell pairs to keep, ranked by total
#'   interaction strength. With n cell types there are n^2 ordered pairs, and
#'   past roughly 30 the axis labels stop being readable. Default: 25.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_pathway_heatmap(st_obj)
#' print(p)
#' }
#' @export
plot_st_comm_pathway_heatmap <- function(comm_result, top_n = 20,
                        top_pairs = 25,
                        save_path = NULL) {
  comm_result <- .extract_comm_result(comm_result, require_lr = TRUE)
  lr_data <- comm_result$lr_pairs
  if (nrow(lr_data) == 0) {
    stop("No ligand-receptor interactions to plot", call. = FALSE)
  }

  # Aggregate by pathway and cell pair
  pathway_data <- aggregate(interaction_strength ~ pathway + source + target,
                           data = lr_data, sum)
  pathway_data$cell_pair <- paste(pathway_data$source, "->", pathway_data$target)

  # Get top pathways
  top_pathways <- aggregate(interaction_strength ~ pathway, data = pathway_data, sum)
  top_pathways <- top_pathways[order(-top_pathways$interaction_strength), ]
  if (nrow(top_pathways) > top_n) {
    top_pathways <- top_pathways[1:top_n, ]
  }

  pathway_data <- pathway_data[pathway_data$pathway %in% top_pathways$pathway, ]

  # 9 cell types give 81 ordered pairs, whose 45-degree labels overprinted each
  # other into an unreadable band taking up a third of the figure. Keep the cell
  # pairs that actually carry signal and say in the subtitle how many were
  # dropped, rather than labelling all of them illegibly.
  pair_totals <- stats::aggregate(interaction_strength ~ cell_pair,
                                  data = pathway_data, sum)
  pair_totals <- pair_totals[order(-pair_totals$interaction_strength), ]
  n_pair_all <- nrow(pair_totals)
  if (n_pair_all > top_pairs) pair_totals <- pair_totals[seq_len(top_pairs), ]
  pathway_data <- pathway_data[pathway_data$cell_pair %in% pair_totals$cell_pair, ]

  # Order both axes by total strength so the structure reads off the diagonal
  # instead of being scattered alphabetically.
  pathway_data$cell_pair <- factor(pathway_data$cell_pair,
                                   levels = pair_totals$cell_pair)
  pathway_data$pathway <- factor(pathway_data$pathway,
                                 levels = rev(top_pathways$pathway))

  n_pair <- nlevels(pathway_data$cell_pair)
  n_path <- nlevels(pathway_data$pathway)
  subtitle <- sprintf(
    "Top %d %s; %s. Blank = no detected interaction",
    n_path, .plural("pathway", n_path),
    if (n_pair_all > n_pair)
      sprintf("%d strongest of %d cell pairs", n_pair, n_pair_all)
    else sprintf("all %d cell pairs", n_pair))

  p <- ggplot2::ggplot(pathway_data, ggplot2::aes(x = cell_pair, y = pathway,
                                                  fill = interaction_strength)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    # Interaction strength is strictly positive with no meaningful centre, so the
    # package's diverging RdBu put white at an arbitrary mid-range value and made
    # "moderate" read as "null". viridis is sequential and keeps the ordering.
    .comm_fill_scale("Interaction\nstrength") +
    ggplot2::coord_equal(expand = FALSE) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1,
                                                       vjust = 0.5),
                   axis.ticks = ggplot2::element_blank()) +
    ggplot2::labs(title = "Pathway-level communication",
                  subtitle = sub("; ", ";\n", subtitle, fixed = TRUE),
                  x = "Cell pair (sender -> receiver)", y = "Pathway")

  tile <- if (max(n_pair, n_path) > 30) 0.22 else 0.28
  cv <- .comm_tile_canvas(n_pair, n_path, levels(pathway_data$cell_pair),
                          levels(pathway_data$pathway), tile = tile)
  # 90-degree labels take their full width.
  cv[["height"]] <- cv[["height"]] +
    .text_width_in(levels(pathway_data$cell_pair)) * 0.25 + 0.3
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}

#' Plot Inter-Niche Communication
#'
#' Visualize communication between spatial niches.
#'
#' @param comm_result Communication results from st_communication()
#' @param niche_col Column name for spatial niche annotation
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_niche(st_obj)
#' print(p)
#' }
#' @export
plot_st_comm_niche <- function(comm_result, niche_col = "spatial_niche",
                        save_path = NULL) {
  comm_result <- .extract_comm_result(comm_result, require_lr = FALSE)
  if (!("niche_analysis" %in% names(comm_result))) {
    stop("Niche analysis not found. Re-run st_communication() with niche_col set.",
         call. = FALSE)
  }

  niche_data <- comm_result$niche_analysis

  lev <- .plot_level_order(c(as.character(niche_data$source_niche),
                             as.character(niche_data$target_niche)))
  niche_data$target_niche <- factor(as.character(niche_data$target_niche),
                                    levels = lev)
  # Discrete y axes run bottom-up, which flipped the matrix against its columns.
  niche_data$source_niche <- factor(as.character(niche_data$source_niche),
                                    levels = rev(lev))
  n_niche <- length(lev)
  n_blank <- n_niche^2 - nrow(niche_data)

  p <- ggplot2::ggplot(niche_data, ggplot2::aes(x = .data$target_niche,
                                                y = .data$source_niche,
                                                fill = .data$strength)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    # Sequential quantity, sequential ramp: on the diverging RdBu the white
    # midpoint sat at an arbitrary strength and read as "no communication".
    .comm_fill_scale("Communication\nstrength") +
    ggplot2::coord_equal(expand = FALSE) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   axis.ticks = ggplot2::element_blank(),
                   panel.background = ggplot2::element_rect(fill = "grey96",
                                                            colour = NA)) +
    ggplot2::labs(
      title = "Inter-niche communication",
      subtitle = if (n_blank > 0)
        sprintf("Sender (row) to receiver (column);\n%d %s with no detected signal left blank (grey)",
                n_blank, .plural("pair", n_blank))
      else "Sender (row) to receiver (column)",
      x = "Receiver niche", y = "Sender niche")

  tile <- if (n_niche > 20) 0.26 else 0.42
  cv <- .comm_tile_canvas(n_niche, n_niche, lev, lev, tile = tile,
                          title_in = .text_width_in(
                            "with no detected signal left blank (grey) 12 pairs",
                            .spaomni_opt("base_size") - 1))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}

#' Plot Inter-Domain Communication
#'
#' Visualize communication between spatial domains.
#'
#' @param comm_result Communication results from st_communication()
#' @param domain_col Column name for spatial domain annotation
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_domain(st_obj)
#' print(p)
#' }
#' @export
plot_st_comm_domain <- function(comm_result, domain_col = "spatial_domain",
                        save_path = NULL) {
  comm_result <- .extract_comm_result(comm_result, require_lr = FALSE)
  if (!("domain_analysis" %in% names(comm_result))) {
    stop("Domain analysis not found. Re-run st_communication() with domain_col set.",
         call. = FALSE)
  }

  domain_data <- comm_result$domain_analysis

  # Module 04 calls the domains D1..Dn; this figure printed the raw ids, so the
  # same 26 domains had two different names across the report. Relabel through
  # the shared helper, on the union of both axes so the two agree.
  lev <- .natural_sort(unique(c(as.character(domain_data$source_domain),
                                as.character(domain_data$target_domain))))
  d_lab <- as.character(.prepare_domain_d_labels(factor(lev, levels = lev))$labels)
  map <- stats::setNames(d_lab, lev)
  domain_data$target_domain <- factor(map[as.character(domain_data$target_domain)],
                                      levels = d_lab)
  # Discrete y axes run bottom-up, which flipped the matrix against its columns.
  domain_data$source_domain <- factor(map[as.character(domain_data$source_domain)],
                                      levels = rev(d_lab))
  n_dom <- length(lev)
  n_blank <- n_dom^2 - nrow(domain_data)

  p <- ggplot2::ggplot(domain_data, ggplot2::aes(x = .data$target_domain,
                                                 y = .data$source_domain,
                                                 fill = .data$strength)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    # Sequential quantity, sequential ramp; see plot_st_comm_niche().
    .comm_fill_scale("Communication\nstrength") +
    ggplot2::coord_equal(expand = FALSE) +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = if (n_dom > 12)
        ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5) else
        ggplot2::element_text(),
      axis.text = if (n_dom > 30) ggplot2::element_text(size = 8) else
        ggplot2::element_text(),
      axis.ticks = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "grey96", colour = NA)) +
    ggplot2::labs(
      title = "Inter-domain communication",
      subtitle = if (n_blank > 0)
        sprintf("Sender (row) to receiver (column);\n%d of %d pairs with no detected signal left blank (grey)",
                n_blank, n_dom^2)
      else "Sender (row) to receiver (column)",
      x = "Receiver domain", y = "Sender domain")

  tile <- if (n_dom > 30) 0.2 else if (n_dom > 16) 0.26 else 0.36
  cv <- .comm_tile_canvas(n_dom, n_dom, d_lab, d_lab, rotate_x = n_dom > 12,
                          tile = tile,
                          title_in = .text_width_in(
                            "70 of 121 pairs with no detected signal left blank (grey)",
                            .spaomni_opt("base_size") - 1))
  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]])
  p
}

#' Plot Ligand-Receptor Co-expression
#'
#' Visualize spatial co-expression of ligand-receptor pairs.
#'
#' @param obj Seurat object
#' @param ligand Ligand gene name
#' @param receptor Receptor gene name
#' @param pt.size Point size (default: 2)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot/patchwork object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_lr_coexpression(st_obj)
#' print(p)
#' }
#' @export
plot_st_lr_coexpression <- function(obj, ligand, receptor, pt.size = NULL,
                        save_path = NULL) {
  .validate_seurat(obj)
  user_pt <- pt.size
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)

  coords <- .get_spatial_coords(obj)
  if (is.null(coords) || nrow(coords) == 0L) {
    stop("No spatial coordinates found", call. = FALSE)
  }

  lig_vec <- .lr_default_assay_expression(obj, ligand)
  if (is.null(lig_vec)) {
    lig_vec <- .lr_gene_expression_plot(obj, ligand)
  }
  rec_vec <- .lr_default_assay_expression(obj, receptor)
  if (is.null(rec_vec)) {
    rec_vec <- .lr_gene_expression_plot(obj, receptor)
  }

  if (is.null(lig_vec)) {
    stop("Ligand gene not found or has no expression: ", ligand, call. = FALSE)
  }
  if (is.null(rec_vec)) {
    stop("Receptor gene not found or has no expression: ", receptor, call. = FALSE)
  }

  # Align coords and expression by metadata row order.
  cells <- rownames(obj@meta.data)
  if (is.null(cells) || length(cells) != nrow(coords)) {
    cells <- colnames(obj)[seq_len(nrow(coords))]
  }
  # Positional fallback for an unnamed vector, so a helper that loses its names
  # degrades to the right values rather than to a panel of NAs.
  pick <- function(v) {
    if (!is.null(names(v))) as.numeric(v[cells])
    else if (length(v) == length(cells)) as.numeric(v)
    else rep(NA_real_, length(cells))
  }
  xy_cols <- intersect(c("x", "y"), colnames(coords))
  if (length(xy_cols) < 2L) {
    xy_cols <- .coord_xy_cols(coords)
  }

  plot_df <- data.frame(
    x = coords[[xy_cols[1]]],
    y = coords[[xy_cols[2]]],
    ligand_expr = pick(lig_vec),
    receptor_expr = pick(rec_vec),
    stringsAsFactors = FALSE
  )
  plot_df$coexpr <- plot_df$ligand_expr * plot_df$receptor_expr

  n_na <- sum(is.na(plot_df$ligand_expr) | is.na(plot_df$receptor_expr))
  if (n_na > 0L) {
    warning(
      n_na, " spatial spot(s) could not be matched to expression; ",
      "check that rownames(meta.data) match colnames(obj).",
      call. = FALSE
    )
  }

  # Expression and its product are non-negative with no meaningful centre:
  # the sequential in-situ ramp (light grey = not detected) shared with the
  # other expression maps of the package.
  ramp <- .insitu_ramp()

  dx <- diff(range(plot_df$x, na.rm = TRUE)); dy <- diff(range(plot_df$y, na.rm = TRUE))
  asp <- if (is.finite(dx) && is.finite(dy) && dx > 0 && dy > 0) dy / dx else 1
  panel_w <- 3.1
  if (panel_w * asp > 4.2) panel_w <- 4.2 / asp
  if (is.null(user_pt)) {
    pt.size <- .auto_pt_size_xy(plot_df$x, plot_df$y, width_in = panel_w)
  }

  # Gene names are italicised, the derived panel is not.
  panel <- function(col, title, legend, face = "bold.italic") {
    df <- plot_df[order(plot_df[[col]], na.last = FALSE), , drop = FALSE]
    ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                     colour = .data[[col]])) +
      .maybe_rasterise(
        ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0), nrow(df)) +
      ggplot2::scale_colour_gradientn(colours = ramp, na.value = "grey85",
                                      name = legend,
                                      guide = .colourbar(barheight = 4.5,
                                                         barwidth = 0.5)) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
      theme_spaomni_spatial() +
      ggplot2::labs(title = title, x = NULL, y = NULL) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = face, hjust = 0.5,
                                           size = .spaomni_opt("base_size")),
        plot.title.position = "panel")
  }

  p <- patchwork::wrap_plots(
      panel("ligand_expr", ligand, "Expr."),
      panel("receptor_expr", receptor, "Expr."),
      panel("coexpr", "Co-expression", "Product", face = "bold"),
      ncol = 3) +
    patchwork::plot_annotation(
      title = sprintf("Ligand-receptor co-expression in situ: %s - %s",
                      ligand, receptor),
      subtitle = "Co-expression is the product of the two normalised values; each panel on its own scale",
      theme = theme_spaomni())

  width <- 3 * (panel_w + 1.0) + 0.3
  p <- .save_plot_if_requested(p, save_path, width = width,
                               height = panel_w * asp + 1.5)
  p
}

#' Plot Communication Distance-Decay Curve
#'
#' Visualize how communication strength decays with spatial distance.
#'
#' @param obj Seurat object
#' @param comm_result Communication results from st_communication()
#' @param max_dist Maximum distance to consider (default: 500)
#' @param n_bins Number of distance bins (default: 20)
#' @param min_count Minimum number of neighbour edges a distance bin must hold
#'   to be drawn (default: 20). Sparse bins are dropped rather than plotted at
#'   full weight, where they dominate the shape of the curve.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot object
#'
#' @examples
#' \dontrun{
#' st_obj <- load_st_data("path/to/visium")
#' st_obj <- annotate_celltypes(st_obj)
#' p <- plot_st_comm_distance_decay(st_obj)
#' print(p)
#' }
#' @export
plot_st_comm_distance_decay <- function(obj, comm_result, max_dist = 500,
                                        n_bins = 20, min_count = 20,
                        save_path = NULL) {
  .validate_seurat(obj)

  coords <- .get_spatial_coords(obj)
  if (nrow(coords) == 0) {
    stop("No spatial coordinates found", call. = FALSE)
  }

  comm_result <- .extract_comm_result(comm_result, require_lr = FALSE)

  # Recompute from the spot-level table when it is available: the stored curve
  # was binned with whatever settings the analysis used, so honouring n_bins
  # here requires going back to the source.
  cell_pairs <- comm_result$cell_pairs
  if (!is.null(cell_pairs) && nrow(cell_pairs) > 0L) {
    decay_data <- .compute_distance_decay(cell_pairs, max_dist = max_dist,
                                          n_bins = n_bins)
  } else if (!is.null(comm_result$distance_decay) &&
             nrow(comm_result$distance_decay) > 0L) {
    decay_data <- comm_result$distance_decay
    decay_data <- decay_data[decay_data$distance <= max_dist, , drop = FALSE]
  } else {
    stop("No spot-level communication pairs found for distance-decay plot.",
         call. = FALSE)
  }
  if (nrow(decay_data) == 0L) {
    stop("No neighbour edge is shorter than max_dist = ", max_dist,
         "; lower it to the scale of this platform's spot spacing.", call. = FALSE)
  }

  if (is.null(decay_data$count)) {
    decay_data$count <- NA_integer_
  }
  n_total <- sum(decay_data$count, na.rm = TRUE)
  # A bin holding a handful of edges says nothing about decay, and plotted at
  # full weight it dominates the curve's shape.
  n_dropped <- 0L
  if (!is.null(min_count) && min_count > 0L && any(is.finite(decay_data$count))) {
    keep <- !is.finite(decay_data$count) | decay_data$count >= min_count
    n_dropped <- sum(!keep)
    if (sum(keep) < 2L) {
      stop("Only ", sum(keep), " distance bin(s) hold at least min_count = ",
           min_count, " edges; lower min_count or n_bins.", call. = FALSE)
    }
    decay_data <- decay_data[keep, , drop = FALSE]
  }

  y_col <- if ("raw_strength" %in% colnames(decay_data)) "raw_strength" else "strength"
  y_lab <- if (identical(y_col, "raw_strength")) "Mean raw LR score" else "Mean LR score"

  fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  subtitle <- sprintf(
    "%s neighbour edges, %d distance bins%s",
    fmt_n(n_total), nrow(decay_data),
    if (n_dropped > 0L) sprintf(" (%d sparse %s dropped)", n_dropped,
                                .plural("bin", n_dropped)) else ""
  )

  p <- ggplot2::ggplot(decay_data,
                       ggplot2::aes(x = .data$distance, y = .data[[y_col]]))
  if (!is.null(decay_data$se) && any(is.finite(decay_data$se))) {
    p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[[y_col]] - 1.96 * .data$se,
                   ymax = .data[[y_col]] + 1.96 * .data$se),
      fill = "#2166AC", alpha = 0.16, colour = NA)
  }
  p <- p +
    ggplot2::geom_line(colour = "#2166AC", linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(size = .data$count), colour = "#B2182B",
                        alpha = 0.85) +
    ggplot2::scale_size_continuous(name = "Edges in bin", range = c(1.4, 5.5),
                                   breaks = function(x) pretty(x, 3),
                                   labels = fmt_n) +
    theme_spaomni() +
    ggplot2::labs(title = "Communication distance-decay",
                  subtitle = subtitle,
                  x = "Spatial distance between spots", y = y_lab,
                  caption = paste0("Point area scales with the number of edges ",
                                   "in the bin; band = mean +/- 1.96 SE"))

  p <- .save_plot_if_requested(p, save_path, width = 6.8, height = 5)
  p
}

#' Retrieve stored cell-cell communication results
#'
#' Convenience accessor for the list written by \code{\link{st_communication}}
#' into \code{obj@misc$spaomni$communication}. Without it, callers have to know
#' the storage path, and reaching for a field that does not exist (for example
#' \code{comm$lr_results}) fails only later, inside a plot function.
#'
#' @param obj Seurat object returned by \code{\link{st_communication}}, or the
#'   communication result list itself.
#' @param what Which element to return: \code{"all"} (the whole list),
#'   \code{"lr_pairs"} (cell-type level LR table), \code{"cell_pairs"}
#'   (spot-level scores), \code{"cell_strength"}, \code{"distance_decay"}, or
#'   \code{"lr_db_match"}.
#'
#' @return The requested element.
#' @export
#' @examples
#' \dontrun{
#' st_obj <- st_communication(st_obj, group_by = "cell_type", lr_db = lr_db)
#' lr <- st_communication_results(st_obj, "lr_pairs")
#' }
st_communication_results <- function(obj,
                                     what = c("all", "lr_pairs", "cell_pairs",
                                              "cell_strength", "distance_decay",
                                              "lr_db_match")) {
  what <- match.arg(what)
  res <- .extract_comm_result(obj, require_lr = what %in% c("all", "lr_pairs"))
  if (what == "all") {
    return(res)
  }
  res[[what]]
}

# ============================================================================
# Internal Helper Functions
# ============================================================================

#' Extract communication results from a Seurat object or result list
#' @keywords internal
.extract_comm_result <- function(x, require_lr = TRUE) {
  if (methods::is(x, "Seurat")) {
    comm <- NULL
    if (!is.null(x@misc$spaomni) && !is.null(x@misc$spaomni$communication)) {
      comm <- x@misc$spaomni$communication
    } else if (!is.null(x@misc$st_communication)) {
      comm <- x@misc$st_communication
    }
    if (is.null(comm)) {
      stop("No communication results found. Run st_communication() first.",
           call. = FALSE)
    }
    x <- comm
  }

  if (!is.list(x)) {
    stop("Invalid communication results: pass the Seurat object returned by ",
         "st_communication(), obj@misc$spaomni$communication, or ",
         "obj@misc$st_communication", call. = FALSE)
  }

  if (require_lr && !("lr_pairs" %in% names(x))) {
    stop("Communication results must contain lr_pairs", call. = FALSE)
  }

  x
}

#' Convert CellChat communication table to SpaOmni lr_pairs format
#' @keywords internal
.cellchat_to_lr_pairs <- function(df.net) {
  empty <- data.frame(
    source = character(),
    target = character(),
    ligand = character(),
    receptor = character(),
    pathway = character(),
    interaction_strength = numeric(),
    pvalue = numeric(),
    stringsAsFactors = FALSE
  )

  if (is.null(df.net) || nrow(df.net) == 0) {
    return(empty)
  }

  pathway_col <- if ("pathway_name" %in% colnames(df.net)) {
    "pathway_name"
  } else if ("pathway" %in% colnames(df.net)) {
    "pathway"
  } else {
    NA_character_
  }

  data.frame(
    source = as.character(df.net$source),
    target = as.character(df.net$target),
    ligand = as.character(df.net$ligand),
    receptor = as.character(df.net$receptor),
    pathway = if (is.na(pathway_col)) "unknown" else as.character(df.net[[pathway_col]]),
    interaction_strength = as.numeric(df.net$prob),
    pvalue = as.numeric(df.net$pval),
    stringsAsFactors = FALSE
  )
}

#' Convert SpaOmni spatial coordinates to a CellChat-compatible matrix
#' @keywords internal
.cellchat_coords_matrix <- function(obj, coords) {
  if (is.null(coords) || nrow(coords) == 0) {
    return(NULL)
  }

  col_candidates <- c("x", "y", "spatial_1", "spatial_2", "imagerow", "imagecol")
  xy_cols <- intersect(col_candidates, colnames(coords))
  if (length(xy_cols) < 2) {
    return(NULL)
  }

  coord_mat <- as.matrix(coords[, xy_cols[1:2], drop = FALSE])
  cells <- colnames(obj)

  if (!is.null(rownames(coords)) && all(cells %in% rownames(coords))) {
    coord_mat <- coord_mat[cells, , drop = FALSE]
  } else if (nrow(coord_mat) == length(cells)) {
    rownames(coord_mat) <- cells
  } else {
    return(NULL)
  }

  if (ncol(coord_mat) != 2L || nrow(coord_mat) == 0L) {
    return(NULL)
  }

  mode(coord_mat) <- "numeric"
  if (any(!is.finite(coord_mat))) {
    return(NULL)
  }

  coord_mat
}

#' Pick an assay suitable for CellChat
#' @keywords internal
.cellchat_assay <- function(obj) {
  candidates <- .expression_assays(obj)
  if (length(candidates) == 0L) {
    return(Seurat::DefaultAssay(obj))
  }

  for (preferred in c(Seurat::DefaultAssay(obj), "SCT", "Spatial", "RNA")) {
    if (preferred %in% candidates && .assay_has_layer(obj, preferred, "data")) {
      return(preferred)
    }
  }

  candidates[[1]]
}

#' Default spatial distance factors for CellChat spatial mode
#' @keywords internal
.cellchat_spatial_factors <- function(coord_mat) {
  tol <- tryCatch({
    # Median pairwise distance on a bounded random sample. The full distance
    # matrix is O(n^2) and cannot be allocated for imaging-based platforms
    # with >10k cells; 2,000 points estimate the median to within a few
    # percent, which is ample for a tolerance parameter.
    n <- nrow(coord_mat)
    idx <- if (n > 2000L) sample.int(n, 2000L) else seq_len(n)
    max(1, stats::median(stats::dist(coord_mat[idx, , drop = FALSE])) / 2)
  }, error = function(e) {
    50
  })
  data.frame(ratio = 1, tol = tol)
}

#' Run CellChat's spatial communication probability with a calibrated distance scale
#'
#' CellChat requires the scaled minimum inter-cluster distance to fall in [1, 2]
#' and aborts otherwise, but the right \code{scale.distance} depends on the
#' coordinate units of the platform, so no fixed default works across datasets.
#' The abort message reports the factor needed for the current scale, so the
#' first attempt is used as a calibration probe and the value is derived from it
#' rather than guessed.
#' @keywords internal
.cellchat_spatial_comm_prob <- function(cellchat, contact_knn_k = 10L,
                                        scale_distance = 0.01,
                                        target_min = 1.5) {
  run <- function(s) {
    CellChat::computeCommunProb(cellchat, type = "triMean",
                                distance.use = TRUE,
                                contact.dependent = TRUE,
                                contact.knn.k = as.integer(contact_knn_k),
                                scale.distance = s)
  }
  tryCatch(run(scale_distance), error = function(e) {
    msg <- conditionMessage(e)
    # "...use a value that is slighly smaller than X", where X = 1 / (s * d_raw_min).
    ratio <- suppressWarnings(as.numeric(
      sub(".*smaller than\\s*([0-9.eE+-]+).*", "\\1",
          gsub("[\r\n]", " ", msg))))
    if (!grepl("scale.distance", msg) || !is.finite(ratio) || ratio <= 0) stop(e)
    calibrated <- scale_distance * ratio * target_min
    .msg("info", sprintf(
      paste0("CellChat rejected scale.distance = %g for these coordinates; ",
             "recalibrating to %g so the scaled minimum distance is ~%g."),
      scale_distance, calibrated, target_min))
    run(calibrated)
  })
}

#' Run the CellChat inference pipeline on a prepared object
#'
#' @param spatial Whether the object was created with \code{datatype = "spatial"}.
#'   CellChat 2.x refuses to run a spatial object unless one of
#'   \code{contact.range} / \code{contact.knn.k} is given; omitting them made
#'   every spatial run abort and silently fall back to the non-spatial mode.
#' @param contact_knn_k Neighbours defining contact-dependent signalling.
#' @keywords internal
.cellchat_run_pipeline <- function(cellchat, spatial = FALSE,
                                   contact_knn_k = 10L) {
  cellchat <- CellChat::subsetData(cellchat)
  cellchat <- CellChat::identifyOverExpressedGenes(cellchat)
  cellchat <- CellChat::identifyOverExpressedInteractions(cellchat)
  cellchat <- if (spatial) {
    .cellchat_spatial_comm_prob(cellchat, contact_knn_k = contact_knn_k)
  } else {
    CellChat::computeCommunProb(cellchat, type = "triMean")
  }

  min_cells <- max(3L, min(10L, as.integer(min(table(cellchat@idents)))))
  cellchat <- CellChat::filterCommunication(cellchat, min.cells = min_cells)

  cellchat <- CellChat::computeCommunProbPathway(cellchat)
  CellChat::aggregateNet(cellchat)
}

.run_cellchat <- function(obj, group_by, species, coords) {
  .msg("Running CellChat analysis")

  result <- tryCatch({
    db <- if (species == "human") {
      CellChat::CellChatDB.human
    } else {
      CellChat::CellChatDB.mouse
    }

    # CellChat 2.x expects a `samples` column naming the biological replicate and
    # invents one with a loud warning when it is missing. Declare it from
    # orig.ident so the grouping is the object's own, not a silent default.
    if (!"samples" %in% colnames(obj[[]])) {
      obj$samples <- factor(
        if ("orig.ident" %in% colnames(obj[[]])) as.character(obj$orig.ident)
        else rep("sample1", ncol(obj))
      )
    }

    assay_use <- .cellchat_assay(obj)
    coord_mat <- .cellchat_coords_matrix(obj, coords)

    create_and_run <- function(datatype = "RNA", coordinates = NULL,
                               spatial.factors = NULL) {
      cellchat <- CellChat::createCellChat(
        object = obj,
        group.by = group_by,
        assay = assay_use,
        datatype = datatype,
        coordinates = coordinates,
        spatial.factors = spatial.factors
      )
      cellchat@DB <- db
      .cellchat_run_pipeline(cellchat, spatial = identical(datatype, "spatial"))
    }

    cellchat <- if (!is.null(coord_mat)) {
      tryCatch(
        create_and_run(
          datatype = "spatial",
          coordinates = coord_mat,
          spatial.factors = .cellchat_spatial_factors(coord_mat)
        ),
        error = function(e) {
          # A silent downgrade would be reported as a spatial inference, so make
          # it visible in the result as well as in the log.
          warning("CellChat's spatial mode failed (", conditionMessage(e),
                  "); the returned interactions are non-spatial RNA-mode ",
                  "inferences.", call. = FALSE)
          .msg("warn", "CellChat spatial mode failed, retrying RNA mode: ",
               conditionMessage(e))
          out <- create_and_run(datatype = "RNA")
          attr(out, "spaomni_cellchat_mode") <- "RNA (spatial mode failed)"
          out
        }
      )
    } else {
      create_and_run(datatype = "RNA")
    }

    df.net <- CellChat::subsetCommunication(cellchat, thresh = 0.05)
    lr_pairs <- .cellchat_to_lr_pairs(df.net)

    list(
      method = "CellChat",
      group_by = group_by,
      species = species,
      lr_pairs = lr_pairs,
      cellchat = cellchat,
      cell_pairs = data.frame(),
      cell_strength = data.frame(),
      distance_decay = data.frame()
    )
  }, error = function(e) {
    .msg("CellChat analysis failed: ", conditionMessage(e))
    list(
      method = "CellChat",
      group_by = group_by,
      species = species,
      lr_pairs = data.frame(
        source = character(),
        target = character(),
        ligand = character(),
        receptor = character(),
        pathway = character(),
        interaction_strength = numeric(),
        pvalue = numeric(),
        stringsAsFactors = FALSE
      ),
      cell_pairs = data.frame(),
      cell_strength = data.frame(),
      distance_decay = data.frame()
    )
  })

  result
}

#' Score ligand-receptor pairs on spatial neighbour edges
#'
#' The \code{simple_lr} engine behind \code{\link{st_communication}}. For every
#' directed spatial neighbour edge (sender -> receiver) and every LR pair whose
#' two genes are both detected, the edge score is the geometric mean of the
#' ligand in the sender and the receptor in the receiver. Spot-level scores are
#' then aggregated to a cell-type table with permutation p-values by
#' \code{\link{.aggregate_lr_pairs}}.
#'
#' The geometric mean (rather than the plain product used by the non-spatial
#' fallback) keeps the score on the same scale as the input expression, so
#' strengths from different assays and normalisations stay comparable.
#'
#' Two guards bound the work, which is O(pairs x edges): \code{max_lr_pairs}
#' keeps only the strongest LR pairs, and \code{max_edges} thins the neighbour
#' graph by simple random sampling of edges. Random edge sampling leaves the
#' per-group mean score unbiased; it only widens its confidence interval.
#'
#' @param spatial_only When \code{TRUE}, skip the cell-type aggregation and
#'   return the spot-level tables only. Used to attach spatial auxiliary output
#'   to a CellChat run without re-deriving its cell-type inferences.
#' @keywords internal
.run_simple_lr <- function(obj, group_by, species, coords, lr_db,
                           use_spatial_distance = TRUE, spatial_k = 6,
                           max_distance = NULL, n_perm = 100, seed = NULL,
                           null_missing = FALSE, lr_db_match = NULL,
                           max_lr_pairs = 150L, max_edges = 50000L,
                           spatial_only = FALSE) {
  lr_db <- .normalize_lr_db(lr_db)
  cells <- colnames(obj)
  cell_types <- as.character(obj@meta.data[[group_by]])
  names(cell_types) <- cells
  source_types <- .sort_cluster_levels(cell_types[!is.na(cell_types)])

  if (length(source_types) < 2L) {
    stop("Communication analysis needs at least 2 groups in '", group_by,
         "'; found ", length(source_types), ".", call. = FALSE)
  }

  empty_result <- function(msg) {
    warning(msg, call. = FALSE)
    list(
      method = "simple_lr",
      group_by = group_by,
      species = species,
      params = list(use_spatial_distance = use_spatial_distance,
                    spatial_k = spatial_k, max_distance = max_distance,
                    n_perm = n_perm, seed = seed, null_missing = null_missing),
      lr_pairs = .aggregate_lr_pairs(NULL),
      cell_pairs = data.frame(),
      cell_strength = data.frame(),
      distance_decay = data.frame(),
      lr_db_match = lr_db_match
    )
  }

  if (!use_spatial_distance) {
    result <- .run_simple_lr_nonspatial(obj, group_by, species, lr_db,
                                        cell_types, source_types, n_perm,
                                        seed = seed, null_missing = null_missing)
    if (is.null(result$lr_db_match)) {
      result$lr_db_match <- lr_db_match
    }
    return(result)
  }

  edges <- .spatial_comm_edges(coords, cells, spatial_k = spatial_k,
                               max_distance = max_distance)
  if (is.null(edges) || nrow(edges) == 0L) {
    return(empty_result(paste0(
      "No spatial neighbour edges were built (spatial_k = ", spatial_k,
      if (!is.null(max_distance)) paste0(", max_distance = ", max_distance) else "",
      "); simple_lr found no interactions.")))
  }

  n_edges_all <- nrow(edges)
  if (!is.null(max_edges) && n_edges_all > max_edges) {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    edges <- edges[sort(sample.int(n_edges_all, max_edges)), , drop = FALSE]
    .msg("Thinned the neighbour graph from ", format(n_edges_all, big.mark = ","),
         " to ", format(nrow(edges), big.mark = ","),
         " edges (max_edges); group means stay unbiased")
  }

  send_i <- match(edges$sender_cell, cells)
  recv_i <- match(edges$receiver_cell, cells)
  src <- cell_types[send_i]
  tgt <- cell_types[recv_i]
  # An unlabelled endpoint has no cell type to attribute the signal to.
  typed <- !is.na(src) & !is.na(tgt)
  if (!any(typed)) {
    return(empty_result(paste0("Every neighbour edge has an unlabelled endpoint in '",
                               group_by, "'; simple_lr found no interactions.")))
  }
  edges <- edges[typed, , drop = FALSE]
  send_i <- send_i[typed]
  recv_i <- recv_i[typed]
  src <- src[typed]
  tgt <- tgt[typed]

  ctx <- .lr_expression_context(obj, genes = c(lr_db$ligand, lr_db$receptor))

  # Resolve each distinct gene once: a database repeats the same ligand across
  # dozens of pairs.
  gene_cache <- new.env(parent = emptyenv())
  gene_vec <- function(g) {
    key <- paste0("g.", g)
    if (!exists(key, envir = gene_cache, inherits = FALSE)) {
      assign(key, .lr_gene_expression(obj, g, ctx = ctx), envir = gene_cache)
    }
    get(key, envir = gene_cache, inherits = FALSE)
  }

  # Drop pairs whose genes are undetected before scoring anything.
  if (!is.null(lr_db_match)) {
    usable <- !(lr_db$ligand %in% lr_db_match$missing_ligands) &
      !(lr_db$receptor %in% lr_db_match$missing_receptors)
  } else {
    detected <- function(g) {
      v <- gene_vec(g)
      !is.null(v) && any(v > 0, na.rm = TRUE)
    }
    lig_ok <- vapply(unique(lr_db$ligand), detected, logical(1L))
    rec_ok <- vapply(unique(lr_db$receptor), detected, logical(1L))
    usable <- lig_ok[lr_db$ligand] & rec_ok[lr_db$receptor]
  }
  lr_use <- lr_db[which(usable), , drop = FALSE]
  if (nrow(lr_use) == 0L) {
    return(empty_result(paste0(
      "None of the ", nrow(lr_db), " ligand-receptor pairs has both genes ",
      "detected in this object; simple_lr found no interactions. Check that the ",
      "database species matches the data.")))
  }

  # Rank the usable pairs by the signal they actually carry on the graph, so the
  # max_lr_pairs cut keeps the informative ones rather than an arbitrary slice.
  if (nrow(lr_use) > max_lr_pairs) {
    pair_signal <- vapply(seq_len(nrow(lr_use)), function(i) {
      lv <- gene_vec(lr_use$ligand[i])
      rv <- gene_vec(lr_use$receptor[i])
      if (is.null(lv) || is.null(rv)) return(0)
      mean(sqrt(pmax(lv[send_i], 0) * pmax(rv[recv_i], 0)), na.rm = TRUE)
    }, numeric(1L))
    pair_signal[!is.finite(pair_signal)] <- 0
    keep <- order(pair_signal, decreasing = TRUE)[seq_len(max_lr_pairs)]
    .msg("Keeping the ", max_lr_pairs, " strongest of ", nrow(lr_use),
         " detected LR pairs (max_lr_pairs)")
    lr_use <- lr_use[sort(keep), , drop = FALSE]
  }

  .msg("Scoring ", nrow(lr_use), " ligand-receptor pairs on ",
       format(nrow(edges), big.mark = ","), " spatial neighbour edges")

  parts <- vector("list", nrow(lr_use))
  for (i in seq_len(nrow(lr_use))) {
    lv <- gene_vec(lr_use$ligand[i])
    rv <- gene_vec(lr_use$receptor[i])
    if (is.null(lv) || is.null(rv)) {
      next
    }
    # Geometric mean of ligand-in-sender and receptor-in-receiver.
    score <- sqrt(pmax(lv[send_i], 0) * pmax(rv[recv_i], 0))
    hit <- which(is.finite(score) & score > 0)
    if (length(hit) == 0L) {
      next
    }
    parts[[i]] <- data.frame(
      sender_cell = edges$sender_cell[hit],
      receiver_cell = edges$receiver_cell[hit],
      source = src[hit],
      target = tgt[hit],
      ligand = lr_use$ligand[i],
      receptor = lr_use$receptor[i],
      pathway = lr_use$pathway[i],
      score = as.numeric(score[hit]),
      distance = edges$distance[hit],
      stringsAsFactors = FALSE
    )
  }

  cell_pairs <- do.call(rbind, parts[!vapply(parts, is.null, logical(1L))])
  if (is.null(cell_pairs) || nrow(cell_pairs) == 0L) {
    return(empty_result(paste0(
      "No ligand-receptor pair is co-expressed across any spatial neighbour ",
      "edge; simple_lr found no interactions. Try a larger spatial_k.")))
  }
  rownames(cell_pairs) <- NULL

  result <- list(
    method = "simple_lr",
    group_by = group_by,
    species = species,
    params = list(use_spatial_distance = TRUE, spatial_k = spatial_k,
                  max_distance = max_distance, n_perm = n_perm, seed = seed,
                  null_missing = null_missing, max_lr_pairs = max_lr_pairs,
                  max_edges = max_edges, n_edges_total = n_edges_all,
                  n_edges_scored = nrow(edges), n_lr_pairs_scored = nrow(lr_use)),
    cell_pairs = cell_pairs,
    cell_strength = .aggregate_cell_strength(cell_pairs, cells),
    distance_decay = .compute_distance_decay(cell_pairs, max_dist = max_distance),
    lr_db_match = lr_db_match
  )

  if (spatial_only) {
    return(result)
  }

  result$lr_pairs <- .aggregate_lr_pairs(cell_pairs, n_perm = n_perm,
                                         seed = seed, null_missing = null_missing)
  result[c("method", "group_by", "species", "params", "lr_pairs", "cell_pairs",
           "cell_strength", "distance_decay", "lr_db_match")]
}

#' Non-spatial fallback (type-average LR scoring with permutation p-values)
#' @keywords internal
.run_simple_lr_nonspatial <- function(obj, group_by, species, lr_db,
                                      cell_types, source_types, n_perm,
                                      seed = NULL, null_missing = FALSE) {
  lr_db <- .normalize_lr_db(lr_db)
  cells <- names(cell_types)
  if (is.null(cells)) {
    cells <- colnames(obj)
    names(cell_types) <- cells
  }

  ctx <- .lr_expression_context(obj, genes = c(lr_db$ligand, lr_db$receptor))

  # Resolve every distinct ligand/receptor once. The previous implementation
  # re-read both genes of every pair inside the permutation loop, i.e.
  # 2 x nrow(lr_db) x n_perm assay lookups.
  genes <- unique(c(lr_db$ligand, lr_db$receptor))
  vecs <- lapply(genes, function(g) .lr_gene_expression(obj, g, ctx = ctx))
  names(vecs) <- genes
  ok <- !vapply(vecs, is.null, logical(1L))
  usable <- ok[lr_db$ligand] & ok[lr_db$receptor]
  lr_use <- lr_db[which(usable), , drop = FALSE]

  empty <- list(
    method = "simple_lr",
    group_by = group_by,
    species = species,
    params = list(use_spatial_distance = FALSE, n_perm = n_perm, seed = seed,
                  null_missing = null_missing),
    lr_pairs = .aggregate_lr_pairs(NULL),
    cell_pairs = data.frame(),
    cell_strength = data.frame(),
    distance_decay = data.frame()
  )
  if (nrow(lr_use) == 0L) {
    warning("simple_lr found no ligand-receptor interactions: no pair has both ",
            "genes present in the object's assays.", call. = FALSE)
    return(empty)
  }

  # genes x cells, then group means by one matrix product per label assignment.
  expr <- do.call(rbind, vecs[ok])
  rownames(expr) <- genes[ok]
  expr[!is.finite(expr)] <- 0

  # Cell-type mean matrix: expr %*% indicator, where each column of the
  # indicator holds 1/n for the cells of that type.
  group_means <- function(types) {
    keep <- !is.na(types)
    ind <- matrix(0, nrow = length(types), ncol = length(source_types),
                  dimnames = list(NULL, source_types))
    idx <- match(types[keep], source_types)
    ind[cbind(which(keep), idx)] <- 1
    n <- colSums(ind)
    n[n == 0] <- 1
    (expr %*% ind) / rep(n, each = nrow(expr))
  }

  obs_mean <- group_means(cell_types[cells])
  lig_obs <- obs_mean[lr_use$ligand, , drop = FALSE]
  rec_obs <- obs_mean[lr_use$receptor, , drop = FALSE]

  # One row per (pair, source, target); score is ligand mean in the source times
  # receptor mean in the target.
  grid <- expand.grid(pair = seq_len(nrow(lr_use)),
                      source = source_types, target = source_types,
                      stringsAsFactors = FALSE)
  score_of <- function(lig_m, rec_m) {
    lig_m[cbind(grid$pair, match(grid$source, source_types))] *
      rec_m[cbind(grid$pair, match(grid$target, source_types))]
  }
  obs_score <- score_of(lig_obs, rec_obs)
  keep <- is.finite(obs_score) & obs_score > 0
  if (!any(keep)) {
    warning("simple_lr found no ligand-receptor interactions: every pair scores ",
            "zero in every cell-type combination.", call. = FALSE)
    return(empty)
  }
  grid <- grid[keep, , drop = FALSE]
  obs_score <- obs_score[keep]

  n_ge <- integer(length(obs_score))
  if (n_perm > 0L) {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    for (perm in seq_len(n_perm)) {
      pm <- group_means(sample(cell_types[cells]))
      ps <- score_of(pm[lr_use$ligand, , drop = FALSE],
                     pm[lr_use$receptor, , drop = FALSE])[keep]
      n_ge <- n_ge + as.integer(is.finite(ps) & ps >= obs_score)
    }
  }

  lr_pairs <- data.frame(
    source = grid$source,
    target = grid$target,
    ligand = lr_use$ligand[grid$pair],
    receptor = lr_use$receptor[grid$pair],
    pathway = lr_use$pathway[grid$pair],
    interaction_strength = as.numeric(obs_score),
    pvalue = if (n_perm > 0L) (n_ge + 1L) / (n_perm + 1L) else NA_real_,
    fdr = NA_real_,
    n_pairs = 1L,
    stringsAsFactors = FALSE
  )
  if (!null_missing) {
    lr_pairs$pvalue[is.na(lr_pairs$pvalue)] <- 1
  }
  if (any(is.finite(lr_pairs$pvalue))) {
    lr_pairs$fdr <- stats::p.adjust(lr_pairs$pvalue, method = "BH")
  }
  lr_pairs <- lr_pairs[order(-lr_pairs$interaction_strength), , drop = FALSE]
  rownames(lr_pairs) <- NULL

  list(
    method = "simple_lr",
    group_by = group_by,
    species = species,
    params = list(use_spatial_distance = FALSE, n_perm = n_perm, seed = seed,
                  null_missing = null_missing),
    lr_pairs = lr_pairs,
    cell_pairs = data.frame(),
    cell_strength = data.frame(),
    distance_decay = data.frame()
  )
}

#' Return x/y column names available in a coordinate data.frame
#' @keywords internal
.coord_xy_cols <- function(coords) {
  candidates <- list(
    c("x", "y"),
    c("spatial_1", "spatial_2"),
    c("imagecol", "imagerow")
  )
  best <- NULL
  best_n <- -1L
  for (pair in candidates) {
    if (!all(pair %in% colnames(coords))) {
      next
    }
    n_ok <- sum(is.finite(coords[[pair[1]]]) & is.finite(coords[[pair[2]]]))
    if (n_ok > best_n) {
      best_n <- n_ok
      best <- pair
    }
  }
  if (is.null(best)) {
    stop(
      "Spatial coordinates must contain x/y, spatial_1/spatial_2, or imagecol/imagerow columns.",
      call. = FALSE
    )
  }
  best
}

#' Fast kNN spatial edges via FNN or RANN (for large datasets)
#' @keywords internal
.spatial_comm_edges_knn <- function(coord_mat, cells, spatial_k, max_distance = NULL) {
  n_cells <- nrow(coord_mat)
  k_use <- min(spatial_k, n_cells - 1L)
  if (k_use < 1L) {
    return(NULL)
  }

  build_edges <- function(idx_mat, dist_mat) {
    edges_list <- vector("list", n_cells)
    for (i in seq_len(n_cells)) {
      neighbors <- idx_mat[i, ]
      dists <- dist_mat[i, ]
      keep <- is.finite(dists) & dists > 0
      if (!is.null(max_distance)) {
        keep <- keep & dists <= max_distance
      }
      if (!any(keep)) {
        next
      }
      edges_list[[i]] <- data.frame(
        sender_cell = cells[i],
        receiver_cell = cells[neighbors[keep]],
        distance = as.numeric(dists[keep]),
        stringsAsFactors = FALSE
      )
    }
    edges <- do.call(rbind, edges_list)
    if (is.null(edges) || nrow(edges) == 0L) {
      return(data.frame(
        sender_cell = character(),
        receiver_cell = character(),
        distance = numeric(),
        stringsAsFactors = FALSE
      ))
    }
    rownames(edges) <- NULL
    edges
  }

  if (requireNamespace("FNN", quietly = TRUE)) {
    nn <- FNN::get.knn(coord_mat, k = k_use)
    return(build_edges(nn$nn.index, nn$nn.dist))
  }
  if (requireNamespace("RANN", quietly = TRUE)) {
    res <- RANN::nn2(coord_mat, coord_mat, k = min(k_use + 1L, n_cells))
    return(build_edges(res$nn.idx, res$nn.dists))
  }

  NULL
}

#' Build directed spatial neighbor edges between spots/cells
#' @keywords internal
.spatial_comm_edges <- function(coords, cells, spatial_k = 6, max_distance = NULL) {
  xy_cols <- .coord_xy_cols(coords)
  coord_mat <- as.matrix(coords[, xy_cols, drop = FALSE])
  mode(coord_mat) <- "numeric"

  if (!is.null(rownames(coords)) && all(cells %in% rownames(coords))) {
    coord_mat <- coord_mat[cells, , drop = FALSE]
  } else if (nrow(coord_mat) != length(cells)) {
    stop("Spatial coordinates do not align with Seurat cell barcodes.", call. = FALSE)
  }

  rownames(coord_mat) <- cells
  n_cells <- nrow(coord_mat)
  k_use <- min(spatial_k, n_cells - 1L)

  if (n_cells >= 500L) {
    fast_edges <- .spatial_comm_edges_knn(coord_mat, cells, spatial_k, max_distance)
    if (!is.null(fast_edges)) {
      return(fast_edges)
    }
  }

  dist_matrix <- as.matrix(stats::dist(coord_mat))

  edges_list <- vector("list", n_cells)
  for (i in seq_len(n_cells)) {
    dists <- dist_matrix[i, ]
    dists[i] <- NA_real_
    if (!is.null(max_distance)) {
      neighbors <- which(dists > 0 & dists <= max_distance)
    } else {
      neighbors <- order(dists, na.last = NA)[seq_len(k_use)]
    }
    if (length(neighbors) == 0L) {
      next
    }
    edges_list[[i]] <- data.frame(
      sender_cell = cells[i],
      receiver_cell = cells[neighbors],
      distance = as.numeric(dists[neighbors]),
      stringsAsFactors = FALSE
    )
  }

  edges <- do.call(rbind, edges_list)
  if (is.null(edges) || nrow(edges) == 0L) {
    return(data.frame(
      sender_cell = character(),
      receiver_cell = character(),
      distance = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  rownames(edges) <- NULL
  edges
}

#' Build ligand/receptor expression matrices for the LR database
#' @keywords internal
.lr_expression_matrix <- function(obj, lr_db) {
  lig_genes <- unique(lr_db$ligand)
  rec_genes <- unique(lr_db$receptor)
  cells <- colnames(obj)

  ligand_found <- character(0)
  receptor_found <- character(0)
  lig_rows <- list()
  rec_rows <- list()

  for (gene in lig_genes) {
    vec <- .lr_gene_expression(obj, gene)
    if (!is.null(vec)) {
      ligand_found <- c(ligand_found, gene)
      lig_rows[[gene]] <- vec[match(cells, names(vec))]
    }
  }
  for (gene in rec_genes) {
    vec <- .lr_gene_expression(obj, gene)
    if (!is.null(vec)) {
      receptor_found <- c(receptor_found, gene)
      rec_rows[[gene]] <- vec[match(cells, names(vec))]
    }
  }

  ligand <- if (length(lig_rows) == 0L) {
    matrix(numeric(0), nrow = 0L, ncol = length(cells),
           dimnames = list(character(0), cells))
  } else {
    do.call(rbind, lig_rows)
  }
  receptor <- if (length(rec_rows) == 0L) {
    matrix(numeric(0), nrow = 0L, ncol = length(cells),
           dimnames = list(character(0), cells))
  } else {
    do.call(rbind, rec_rows)
  }

  list(
    ligand = ligand,
    receptor = receptor,
    ligand_found = ligand_found,
    receptor_found = receptor_found
  )
}

#' Score spot-level spatial LR interactions on neighbor edges
#' @keywords internal
.spatial_lr_cell_pairs <- function(edges, cells, cell_types, lr_db,
                                   ligand_expr, receptor_expr,
                                   ligand_found = rownames(ligand_expr),
                                   receptor_found = rownames(receptor_expr)) {
  if (nrow(edges) == 0L || nrow(lr_db) == 0L) {
    return(data.frame())
  }

  source_types <- as.character(cell_types[edges$sender_cell])
  target_types <- as.character(cell_types[edges$receiver_cell])
  valid <- !is.na(source_types) & !is.na(target_types)
  if (!any(valid)) {
    return(data.frame())
  }
  edges <- edges[valid, , drop = FALSE]
  source_types <- source_types[valid]
  target_types <- target_types[valid]

  out <- vector("list", nrow(lr_db))
  for (i in seq_len(nrow(lr_db))) {
    lig <- lr_db$ligand[i]
    rec <- lr_db$receptor[i]
    if (!(lig %in% ligand_found) || !(rec %in% receptor_found)) {
      next
    }

    lig_sender <- as.numeric(ligand_expr[lig, edges$sender_cell])
    rec_receiver <- as.numeric(receptor_expr[rec, edges$receiver_cell])
    raw_score <- lig_sender * rec_receiver
    distance_weight <- edges$weight
    score <- raw_score * distance_weight
    keep <- is.finite(score) & score > 0

    if (!any(keep)) {
      next
    }

    out[[i]] <- data.frame(
      sender_cell = edges$sender_cell[keep],
      receiver_cell = edges$receiver_cell[keep],
      source = source_types[keep],
      target = target_types[keep],
      ligand = lig,
      receptor = rec,
      pathway = lr_db$pathway[i],
      distance = edges$distance[keep],
      raw_score = raw_score[keep],
      distance_weight = distance_weight[keep],
      score = score[keep],
      stringsAsFactors = FALSE
    )
  }

  cell_pairs <- do.call(rbind, out)
  if (is.null(cell_pairs)) {
    return(data.frame())
  }
  rownames(cell_pairs) <- NULL
  cell_pairs
}

#' Empirical permutation p-value
#' @keywords internal
.empirical_pvalue <- function(observed, permuted) {
  if (length(permuted) == 0L) {
    return(NA_real_)
  }
  (sum(permuted >= observed, na.rm = TRUE) + 1L) / (length(permuted) + 1L)
}

#' Aggregate spot-level scores to cell-type LR table with permutation p-values
#' @keywords internal
.aggregate_lr_pairs <- function(cell_pairs, n_perm = 100, seed = NULL,
                                null_missing = FALSE) {
  empty <- data.frame(
    source = character(),
    target = character(),
    ligand = character(),
    receptor = character(),
    pathway = character(),
    interaction_strength = numeric(),
    pvalue = numeric(),
    fdr = numeric(),
    n_pairs = integer(),
    stringsAsFactors = FALSE
  )

  if (is.null(cell_pairs) || nrow(cell_pairs) == 0L) {
    return(empty)
  }

  cell_pairs$group_key <- paste(
    cell_pairs$source, cell_pairs$target,
    cell_pairs$ligand, cell_pairs$receptor,
    sep = "|"
  )

  obs_tbl <- stats::aggregate(
    score ~ source + target + ligand + receptor + pathway + group_key,
    data = cell_pairs,
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  names(obs_tbl)[ncol(obs_tbl)] <- "interaction_strength"
  count_tbl <- stats::aggregate(
    score ~ group_key,
    data = cell_pairs,
    FUN = length
  )
  names(count_tbl)[2] <- "n_pairs"
  obs_tbl <- merge(obs_tbl, count_tbl, by = "group_key", all.x = TRUE)
  obs_tbl$pvalue <- NA_real_

  if (n_perm > 0L) {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    type_tbl <- unique(rbind(
      data.frame(cell = cell_pairs$sender_cell, type = cell_pairs$source,
                 stringsAsFactors = FALSE),
      data.frame(cell = cell_pairs$receiver_cell, type = cell_pairs$target,
                 stringsAsFactors = FALSE)
    ))
    type_tbl <- type_tbl[!duplicated(type_tbl$cell), , drop = FALSE]
    cells_all <- type_tbl$cell
    types_all <- type_tbl$type

    # Each (source, target, ligand, receptor) group is encoded as one integer, so
    # a permutation costs a single rowsum() over cell_pairs instead of one full
    # rescan per group. The original nested loop was O(n_perm x n_groups) passes
    # and never finished on a spatial run with thousands of groups.
    types_lvl <- sort(unique(types_all))
    lr_f <- factor(paste(cell_pairs$ligand, cell_pairs$receptor, sep = "|"))
    n_t <- length(types_lvl)
    n_lr <- nlevels(lr_f)
    stride_t <- n_t * n_lr
    max_code <- n_t * stride_t

    encode <- function(src_i, tgt_i, lr_i) {
      (src_i - 1L) * stride_t + (tgt_i - 1L) * n_lr + lr_i
    }
    obs_code <- encode(
      match(obs_tbl$source, types_lvl),
      match(obs_tbl$target, types_lvl),
      match(paste(obs_tbl$ligand, obs_tbl$receptor, sep = "|"), levels(lr_f))
    )
    obs_vec <- rep(NA_real_, max_code)
    obs_vec[obs_code] <- obs_tbl$interaction_strength

    lr_i <- as.integer(lr_f)
    sender_i <- match(cell_pairs$sender_cell, cells_all)
    receiver_i <- match(cell_pairs$receiver_cell, cells_all)
    type_i_all <- match(types_all, types_lvl)

    n_ge <- integer(max_code)
    n_seen <- integer(max_code)
    scores <- cell_pairs$score

    for (perm in seq_len(n_perm)) {
      perm_i <- sample(type_i_all)
      code <- encode(perm_i[sender_i], perm_i[receiver_i], lr_i)
      sums <- rowsum(scores, code, na.rm = TRUE)
      idx <- as.integer(rownames(sums))
      means <- sums[, 1L] / tabulate(code, nbins = max_code)[idx]
      # Only groups that also exist in the observed table need a null.
      hit <- idx[!is.na(obs_vec[idx])]
      if (length(hit) == 0L) {
        next
      }
      n_seen[hit] <- n_seen[hit] + 1L
      n_ge[hit] <- n_ge[hit] +
        as.integer(means[match(hit, idx)] >= obs_vec[hit])
    }

    # A group that never recurred under permutation has no null to test against.
    obs_tbl$pvalue <- ifelse(n_seen[obs_code] > 0L,
                             (n_ge[obs_code] + 1L) / (n_seen[obs_code] + 1L),
                             NA_real_)
  }

  if (!null_missing && any(is.na(obs_tbl$pvalue))) {
    obs_tbl$pvalue[is.na(obs_tbl$pvalue)] <- 1
  }
  obs_tbl$fdr <- stats::p.adjust(obs_tbl$pvalue, method = "BH")
  obs_tbl$group_key <- NULL
  obs_tbl[, c("source", "target", "ligand", "receptor", "pathway",
              "interaction_strength", "pvalue", "fdr", "n_pairs")]
}

#' Per-cell sender/receiver communication strength
#' @keywords internal
.aggregate_cell_strength <- function(cell_pairs, cells) {
  empty <- data.frame(
    cell = character(),
    sender_strength = numeric(),
    receiver_strength = numeric(),
    strength = numeric(),
    stringsAsFactors = FALSE
  )
  if (is.null(cell_pairs) || nrow(cell_pairs) == 0L) {
    return(empty)
  }

  sender <- stats::aggregate(score ~ sender_cell, data = cell_pairs, FUN = sum)
  receiver <- stats::aggregate(score ~ receiver_cell, data = cell_pairs, FUN = sum)
  names(sender) <- c("cell", "sender_strength")
  names(receiver) <- c("cell", "receiver_strength")

  out <- data.frame(cell = cells, stringsAsFactors = FALSE)
  out$sender_strength <- sender$sender_strength[match(out$cell, sender$cell)]
  out$receiver_strength <- receiver$receiver_strength[match(out$cell, receiver$cell)]
  out$sender_strength[is.na(out$sender_strength)] <- 0
  out$receiver_strength[is.na(out$receiver_strength)] <- 0
  out$strength <- out$sender_strength + out$receiver_strength
  out
}

#' Distance-decay curve from spot-level LR scores
#' @keywords internal
.compute_distance_decay <- function(cell_pairs, max_dist = NULL, n_bins = 20) {
  empty <- data.frame(
    distance = numeric(),
    strength = numeric(),
    raw_strength = numeric(),
    count = integer(),
    stringsAsFactors = FALSE
  )
  if (is.null(cell_pairs) || nrow(cell_pairs) == 0L) {
    return(empty)
  }

  if (is.null(max_dist)) {
    max_dist <- stats::quantile(cell_pairs$distance, 0.95, na.rm = TRUE)
  }
  if (!is.finite(max_dist) || max_dist <= 0) {
    max_dist <- max(cell_pairs$distance, na.rm = TRUE)
  }

  # Bin across the range the edges actually occupy, not [0, max_dist]. A kNN
  # graph on a dense platform has no edge anywhere near a generous max_dist, so
  # spanning [0, max_dist] collapsed every edge into the first two or three bins
  # and threw away the resolution the caller asked for with n_bins.
  d_in <- cell_pairs$distance[is.finite(cell_pairs$distance) &
                                cell_pairs$distance <= max_dist]
  if (length(d_in) == 0L) return(empty)
  d_lo <- min(d_in)
  d_hi <- max(d_in)
  if (d_hi <= d_lo) {
    d_lo <- max(0, d_lo - 1e-8)
    d_hi <- d_hi + 1e-8
  }
  distance_bins <- seq(d_lo, d_hi, length.out = n_bins + 1L)
  bin_id <- cut(cell_pairs$distance, breaks = distance_bins, include.lowest = TRUE,
                labels = FALSE)
  decay_df <- data.frame(
    score = cell_pairs$score,
    raw_score = if ("raw_score" %in% colnames(cell_pairs)) cell_pairs$raw_score else cell_pairs$score,
    bin_id = bin_id
  )

  decay_data <- stats::aggregate(
    score ~ bin_id,
    data = decay_df,
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  raw_tbl <- stats::aggregate(
    raw_score ~ bin_id,
    data = decay_df,
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  count_tbl <- stats::aggregate(
    score ~ bin_id,
    data = decay_df,
    FUN = length
  )
  # Standard error of the bin mean. Without it a bin holding two edges is drawn
  # with the same authority as one holding fifty thousand, and the curve reads
  # as structure where it is sampling noise.
  se_tbl <- stats::aggregate(
    raw_score ~ bin_id,
    data = decay_df,
    FUN = function(x) {
      n <- sum(is.finite(x))
      if (n < 2L) NA_real_ else stats::sd(x, na.rm = TRUE) / sqrt(n)
    }
  )
  decay_data$count <- count_tbl$score[match(decay_data$bin_id, count_tbl$bin_id)]
  decay_data$raw_strength <- raw_tbl$raw_score[match(decay_data$bin_id, raw_tbl$bin_id)]
  decay_data$se <- se_tbl$raw_score[match(decay_data$bin_id, se_tbl$bin_id)]
  decay_data$distance <- vapply(decay_data$bin_id, function(i) {
    mean(distance_bins[c(i, i + 1L)])
  }, numeric(1))
  decay_data$strength <- decay_data$score
  decay_data[, c("distance", "strength", "raw_strength", "se", "count")]
}

#' Aggregate communication between annotation groups from spot-level scores
#' @keywords internal
.aggregate_group_communication <- function(cell_pairs, sender_col, receiver_col) {
  empty <- data.frame(
    source_group = character(),
    target_group = character(),
    strength = numeric(),
    n_pairs = integer(),
    stringsAsFactors = FALSE
  )
  if (is.null(cell_pairs) || nrow(cell_pairs) == 0L) {
    return(empty)
  }

  cell_pairs$source_group <- sender_col[cell_pairs$sender_cell]
  cell_pairs$target_group <- receiver_col[cell_pairs$receiver_cell]
  cell_pairs <- cell_pairs[!is.na(cell_pairs$source_group) &
                             !is.na(cell_pairs$target_group), , drop = FALSE]
  if (nrow(cell_pairs) == 0L) {
    return(empty)
  }

  strength_tbl <- stats::aggregate(
    score ~ source_group + target_group,
    data = cell_pairs,
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  count_tbl <- stats::aggregate(
    score ~ source_group + target_group,
    data = cell_pairs,
    FUN = length
  )
  names(strength_tbl)[3] <- "strength"
  names(count_tbl)[3] <- "n_pairs"
  out <- merge(strength_tbl, count_tbl, by = c("source_group", "target_group"))
  out
}

.analyze_niche_communication <- function(obj, result, group_by, niche_col, coords) {
  niche_info <- obj@meta.data[[niche_col]]
  names(niche_info) <- colnames(obj)

  if (!is.null(result$cell_pairs) && nrow(result$cell_pairs) > 0L) {
    agg <- .aggregate_group_communication(
      result$cell_pairs,
      sender_col = niche_info,
      receiver_col = niche_info
    )
    if (nrow(agg) > 0L) {
      names(agg) <- c("source_niche", "target_niche", "strength", "n_pairs")
      return(agg)
    }
  }

  data.frame(
    source_niche = character(),
    target_niche = character(),
    strength = numeric(),
    n_pairs = integer(),
    stringsAsFactors = FALSE
  )
}

.analyze_domain_communication <- function(obj, result, group_by, domain_col, coords) {
  domain_info <- obj@meta.data[[domain_col]]
  names(domain_info) <- colnames(obj)

  if (!is.null(result$cell_pairs) && nrow(result$cell_pairs) > 0L) {
    agg <- .aggregate_group_communication(
      result$cell_pairs,
      sender_col = domain_info,
      receiver_col = domain_info
    )
    if (nrow(agg) > 0L) {
      names(agg) <- c("source_domain", "target_domain", "strength", "n_pairs")
      return(agg)
    }
  }

  data.frame(
    source_domain = character(),
    target_domain = character(),
    strength = numeric(),
    n_pairs = integer(),
    stringsAsFactors = FALSE
  )
}
