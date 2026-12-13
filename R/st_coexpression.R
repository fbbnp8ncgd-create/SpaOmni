#' WGCNA Co-Expression and Spatial Correlation Module
#'
#' Functions for weighted gene co-expression network analysis (WGCNA),
#' spatial autocorrelation analysis, and co-expression visualization
#' for spatial transcriptomics data.
#'
#' @name st_coexpression
NULL

# ============================================================================
# INTERNAL WGCNA HELPERS
# ============================================================================

#' @keywords internal
.gene_variance_sparse <- function(mat) {
  means <- Matrix::rowMeans(mat)
  sq_means <- Matrix::rowMeans(mat^2)
  vars <- sq_means - means^2
  vars[!is.finite(vars)] <- 0
  vars
}

#' @keywords internal
.select_wgcna_genes <- function(obj, assay, n_genes) {
  n_genes <- as.integer(n_genes)
  all_genes <- rownames(obj[[assay]])

  var_genes <- Seurat::VariableFeatures(obj, assay = assay)
  var_genes <- intersect(var_genes, all_genes)

  if (length(var_genes) >= n_genes) {
    return(var_genes[seq_len(n_genes)])
  }

  .msg("Selecting genes by variance (insufficient VariableFeatures for assay '",
       assay, "')...")

  expr_data <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
  remaining <- setdiff(all_genes, var_genes)
  n_needed <- n_genes - length(var_genes)

  if (n_needed > 0 && length(remaining) > 0) {
    gene_var <- .gene_variance_sparse(expr_data[remaining, , drop = FALSE])
    top_var <- remaining[order(gene_var, decreasing = TRUE)]
    var_genes <- c(var_genes, top_var[seq_len(min(n_needed, length(top_var)))])
  }

  var_genes[seq_len(min(n_genes, length(var_genes)))]
}

#' @keywords internal
.sparse_subset_dense <- function(expr_data, genes, max_cells = NULL) {
  genes <- intersect(genes, rownames(expr_data))
  expr_sub <- expr_data[genes, , drop = FALSE]

  if (!is.null(max_cells) && ncol(expr_sub) > max_cells) {
    .set_seed()
    idx <- sample(ncol(expr_sub), max_cells)
    expr_sub <- expr_sub[, idx, drop = FALSE]
    .msg("Subsampled to ", max_cells, " cells/spots for WGCNA")
  }

  as.matrix(expr_sub)
}

#' @keywords internal
.resolve_wgcna_module <- function(wgcna_result, module) {
  mods <- wgcna_result$module_assignments
  module_chr <- as.character(module)

  idx <- which(
    mods$module == module_chr |
      (!is.null(mods$module_label) & mods$module_label == module_chr)
  )

  if (length(idx) == 0) {
    eig_match <- grep(paste0("^", module_chr, "$"), colnames(wgcna_result$eigengenes),
                      value = TRUE)[1]
    if (!is.na(eig_match)) {
      idx <- which(mods$module == eig_match)
    }
  }

  if (length(idx) == 0) {
    stop("No genes found in module: ", module, call. = FALSE)
  }

  list(
    module_id = mods$module[idx[1]],
    genes = unique(mods$gene[idx])
  )
}

#' @keywords internal
.lee_spatial_correlation <- function(x, y, listw) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L) {
    return(NA_real_)
  }

  z1 <- x - mean(x[ok])
  z2 <- y - mean(y[ok])
  z1[!ok] <- 0
  z2[!ok] <- 0

  denom <- sqrt(sum(z1[ok]^2) * sum(z2[ok]^2))
  if (denom == 0) {
    return(NA_real_)
  }

  # Lee's L (Lee 2001): L = (n / S2) * sum_i (Wz1)_i (Wz2)_i / sqrt(SS1 * SS2),
  # with S2 = sum_i (sum_j w_ij)^2. The previous implementation used a
  # single-lagged cross product normalised by spdep::int.sp.latmob(), which is
  # not a function spdep has ever exported, so the call could only ever error.
  lag_z1 <- spdep::lag.listw(listw, z1, zero.policy = TRUE)
  lag_z2 <- spdep::lag.listw(listw, z2, zero.policy = TRUE)
  S2 <- sum(vapply(listw$weights, function(w) sum(w), numeric(1))^2)
  if (!is.finite(S2) || S2 == 0) {
    return(NA_real_)
  }

  (sum(ok) / S2) * sum(lag_z1 * lag_z2, na.rm = TRUE) / denom
}

#' @keywords internal
.extract_feature_vector <- function(expr_data, feature) {
  as.numeric(expr_data[feature, , drop = FALSE])
}

#' Fallback soft power when no power satisfies the scale-free criterion
#'
#' WGCNA's own recommendation, keyed on the number of samples (unsigned or
#' signed-hybrid networks). A flat 6 is only correct for large sample counts.
#' @keywords internal
.wgcna_default_power <- function(n_samples) {
  if (!is.finite(n_samples)) return(6L)
  if (n_samples < 20) 9L else if (n_samples < 30) 8L else if (n_samples < 40) 7L else 6L
}

#' Choose a soft power whose fit is actually scale-free
#'
#' The scale-free criterion regresses log p(k) on log k, and a scale-free
#' topology has a \emph{negative} slope. \code{WGCNA::pickSoftThreshold()}
#' reports \code{powerEstimate} as the lowest power whose R^2 clears the cut
#' without looking at the slope's sign, so on broadly co-varying data it will
#' return a power whose "fit" is a straight line running the wrong way. On this
#' section that was power 1 for the hdWGCNA backend: R^2 = 0.983, slope = +7.1,
#' mean connectivity 1,450 of 2,431 genes. A near-complete graph has a nearly
#' constant topological overlap -- 0.653 to 0.685 here -- so thresholding it at
#' a percentile only ranks row means, and every module-network figure collapses
#' into a star around whichever gene happens to sit highest. WGCNA's own
#' tutorial guards against exactly this by ranking powers on
#' \code{-sign(slope) * SFT.R.sq} rather than on R^2; do the same.
#'
#' @param fit_indices The \code{fitIndices} data frame from
#'   \code{WGCNA::pickSoftThreshold()}, or \code{hdWGCNA::GetPowerTable()},
#'   which has the same columns.
#' @param cut Scale-free R^2 threshold. Default 0.8, WGCNA's own.
#' @return A list with \code{power} (\code{NA} when no candidate qualifies),
#'   \code{below_cut} and a human-readable \code{reason}.
#' @keywords internal
.scale_free_power <- function(fit_indices, cut = 0.8) {
  fi <- fit_indices
  if (!is.data.frame(fi) || !all(c("Power", "SFT.R.sq", "slope") %in% names(fi))) {
    return(list(power = NA_real_, below_cut = FALSE,
                reason = "the power table has no Power/SFT.R.sq/slope columns"))
  }

  describe <- function(i) {
    k_col <- intersect(c("mean.k.", "mean.k", "meank"), names(fi))[1]
    sprintf("R^2 = %.3f, slope = %.2f%s", fi$SFT.R.sq[i], fi$slope[i],
            if (!is.na(k_col))
              sprintf(", mean connectivity = %.1f", fi[[k_col]][i]) else "")
  }

  # Powers whose slope is not negative are not candidates at any R^2.
  score <- ifelse(is.finite(fi$slope) & fi$slope < 0, fi$SFT.R.sq, NA_real_)
  if (!any(is.finite(score))) {
    return(list(power = NA_real_, below_cut = FALSE,
                reason = paste("no power in the scan produced a negative",
                               "scale-free slope")))
  }

  ok <- which(is.finite(score) & score >= cut)
  if (length(ok)) {
    i <- ok[which.min(fi$Power[ok])]
    return(list(power = fi$Power[i], below_cut = FALSE, reason = describe(i)))
  }

  i <- which.max(score)
  list(power = fi$Power[i], below_cut = TRUE,
       reason = sprintf("%s -- the best negative-slope fit in the scan, but below the R^2 cut of %.2f",
                        describe(i), cut))
}

#' @keywords internal
.pick_soft_power <- function(dat_expr, soft_power = NULL) {
  if (!is.null(soft_power)) {
    return(soft_power)
  }

  .msg("Auto-detecting optimal soft power...")
  fallback <- .wgcna_default_power(nrow(dat_expr))
  soft_power <- fallback
  tryCatch({
    suppressWarnings({
      sft <- WGCNA::pickSoftThreshold(dat_expr, powerVector = 1:30, verbose = 0)
    })
    # Not sft$powerEstimate: it ignores the sign of the scale-free slope and on
    # spot-level data returns a power at which the network is barely
    # thresholded. See .scale_free_power().
    pick <- .scale_free_power(sft$fitIndices)
    if (!is.na(pick$power)) {
      soft_power <- pick$power
      if (isTRUE(pick$below_cut)) {
        # Spot-level data is often globally co-varying enough that no power
        # reaches the R^2 cut. Say where the fit topped out, otherwise the
        # choice looks arbitrary.
        .msg("warn", sprintf(
          "Soft power %s chosen on a weak fit (%s). Modules from this network are worth checking against a hand-set 'soft_power'.",
          soft_power, pick$reason))
      } else {
        .msg(sprintf("Detected soft power: %s (%s)", soft_power, pick$reason))
      }
    } else {
      .msg(sprintf(
        paste0("No usable scale-free fit over powers 1-30 (%s); using WGCNA's ",
               "sample-size default of %d for %d samples."),
        pick$reason, fallback, nrow(dat_expr)))
    }
  }, error = function(e) {
    .msg("Soft-power detection failed (", conditionMessage(e),
         "); using WGCNA's sample-size default of ", fallback)
  })
  soft_power
}

#' Require a gene-gene adjacency on an st_wgcna result
#'
#' The hdWGCNA backend keeps its topological-overlap matrix in a file and
#' reads it back through \code{GetTOM()}, so a result can arrive at a network
#' figure with \code{adjacency = NULL} -- the file was written to a directory
#' that is gone, or the object was saved in one session and loaded in another.
#' Indexing \code{NULL} reports "'data' must be of a vector type, was 'NULL'",
#' which names neither the cause nor the fix.
#'
#' @keywords internal
.require_wgcna_adjacency <- function(wgcna_result, fn) {
  adj <- wgcna_result$adjacency
  if (is.null(adj) || !length(dim(adj)) || any(dim(adj) == 0L)) {
    stop(fn, "() needs the gene-gene adjacency, and this st_wgcna() result ",
         "carries none. The ", if (is.null(wgcna_result$method)) "hdWGCNA" else
           wgcna_result$method,
         " backend stores its topological-overlap matrix on disk, so it is ",
         "lost once that file is removed -- re-run st_wgcna(), passing ",
         "'tom_outdir' to keep the matrix somewhere durable.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Name the edge weight an st_wgcna result actually carries
#'
#' The two backends put different matrices in \code{$adjacency}: the standard one
#' a signed-hybrid adjacency, hdWGCNA the topological overlap it read back from
#' its TOM file. The network figures threshold that matrix at a percentile and
#' say so in their subtitle, so the subtitle has to name the right statistic --
#' calling a topological overlap an "adjacency" misreports what the edges are.
#'
#' @keywords internal
.wgcna_edge_label <- function(wgcna_result) {
  lab <- wgcna_result$adjacency_type
  if (!is.null(lab) && nzchar(lab)) return(lab)
  # Results built before the field existed: infer from the backend.
  if (identical(wgcna_result$method, "hdWGCNA")) "topological overlap" else
    "signed-hybrid adjacency"
}

#' @keywords internal
.st_wgcna_standard <- function(obj, assay, n_genes, soft_power, min_module_size,
                               merge_cut_height, max_cells) {
  .check_package("WGCNA", "WGCNA analysis")
  .check_package("dynamicTreeCut", "dynamic tree-cut module detection")

  var_genes <- .select_wgcna_genes(obj, assay, n_genes)
  .msg("Extracting expression for ", length(var_genes), " genes...")

  expr_data <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
  expr_dense <- .sparse_subset_dense(expr_data, var_genes, max_cells = max_cells)
  dat_expr <- t(expr_dense)

  if (any(!is.finite(dat_expr))) {
    dat_expr[!is.finite(dat_expr)] <- 0
    .msg("Replaced non-finite values with 0")
  }

  # The genes were ranked on the whole section, but the network is built on at
  # most `max_cells` of it, and a gene that varies across 29,000 spots can be
  # flat in a sample of 8,000. WGCNA::adjacency() then correlates a constant
  # column, warns "the standard deviation is zero" and writes NA into the
  # adjacency -- which travels into the TOM, the dendrogram and every module
  # assignment downstream. A constant column carries no co-expression, so drop
  # it here and say how many went.
  gene_sd <- apply(dat_expr, 2, stats::sd)
  flat <- !is.finite(gene_sd) | gene_sd == 0
  if (any(flat)) {
    n_fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
    .msg("warn", sprintf(
      "%s of %s selected %s %s constant across the %s used for the network, so %s dropped; %s remain.",
      n_fmt(sum(flat)), n_fmt(length(flat)), .plural("gene", sum(flat)),
      if (sum(flat) == 1L) "is" else "are",
      .count_label(nrow(dat_expr), .obs_unit(obj)),
      if (sum(flat) == 1L) "it was" else "they were", n_fmt(sum(!flat))))
    dat_expr <- dat_expr[, !flat, drop = FALSE]
  }
  if (ncol(dat_expr) < 2L) {
    stop("Only ", ncol(dat_expr), " gene(s) vary across the ",
         nrow(dat_expr), " observations used for the network; there is no ",
         "co-expression to detect. Raise 'n_genes' or 'max_cells'.",
         call. = FALSE)
  }

  soft_power <- .pick_soft_power(dat_expr, soft_power)

  .msg("Computing adjacency matrix...")
  adjacency <- WGCNA::adjacency(dat_expr, power = soft_power, type = "signed hybrid")

  .msg("Computing topological overlap matrix...")
  TOM <- WGCNA::TOMsimilarity(adjacency)
  dissTOM <- 1 - TOM

  .msg("Hierarchical clustering of genes...")
  gene_tree <- stats::hclust(stats::as.dist(dissTOM), method = "average")
  # as.dist() drops the dimnames, so the tree comes back label-less and every
  # downstream consumer has to re-derive gene names from the leaf index.
  if (is.null(gene_tree$labels) && !is.null(colnames(dat_expr))) {
    gene_tree$labels <- colnames(dat_expr)
  }

  .msg("Detecting modules...")
  # cutreeDynamic lives in dynamicTreeCut; WGCNA only depends on it and does not
  # re-export it, so WGCNA::cutreeDynamic() aborted the whole WGCNA path.
  module_labels <- dynamicTreeCut::cutreeDynamic(
    dendro = gene_tree,
    distM = dissTOM,
    deepSplit = 2,
    pamRespectsDendro = FALSE,
    minClusterSize = min_module_size
  )
  module_colors <- WGCNA::labels2colors(module_labels)

  # cutreeDynamic() can put every gene in grey -- on sparse spot-level data with
  # few genes that is the common outcome. mergeCloseModules() then dies inside
  # moduleEigengenes() with "Color levels are empty", which tells the user
  # nothing about their data and takes the dendrogram down with it. There is
  # nothing to merge in that case, so skip it and return the tree with an
  # all-grey assignment and no eigengenes.
  if (all(module_colors == "grey")) {
    .msg("warn", sprintf(
      paste0("Standard WGCNA assigned all %d genes to grey (no module) across ",
             "%d spots, so there are no eigengenes to compute. Spot-level data ",
             "is usually too sparse for one gene network; use ",
             "method = 'hdWGCNA' (metacell aggregation), raise 'n_genes', or ",
             "lower 'min_module_size'."),
      ncol(dat_expr), nrow(dat_expr)))
    merge_result <- list(colors = module_colors,
                         newMEs = matrix(numeric(0), nrow = nrow(dat_expr),
                                         ncol = 0,
                                         dimnames = list(rownames(dat_expr),
                                                         character(0))))
  } else {
    .msg("Merging similar modules...")
    merge_result <- WGCNA::mergeCloseModules(
      dat_expr, module_colors,
      cutHeight = merge_cut_height, verbose = 0
    )
  }
  # mergeCloseModules() returns an unnamed vector, so names(module_colors) was
  # NULL and the data.frame below aborted with "differing number of rows: 0,
  # 3000". Both module_colors and module_labels are positionally aligned with
  # the columns of dat_expr (WGCNA lays data out as samples x genes), so take
  # the gene names from there.
  module_colors <- merge_result$colors
  module_eigengenes <- merge_result$newMEs
  genes <- colnames(dat_expr)
  if (length(module_colors) != length(genes)) {
    stop("WGCNA returned ", length(module_colors), " module label(s) for ",
         length(genes), " gene(s).", call. = FALSE)
  }
  names(module_colors) <- genes

  module_df <- data.frame(
    gene = genes,
    module = unname(module_colors),
    module_label = as.character(module_labels),
    stringsAsFactors = FALSE
  )

  rownames(module_eigengenes) <- rownames(dat_expr)
  colnames(module_eigengenes) <- gsub("^ME", "", colnames(module_eigengenes))

  non_grey <- module_colors[module_colors != "grey"]
  if (length(unique(non_grey)) < 2L) {
    # Spot-level expression is dominated by a shared detection-rate gradient, so
    # a signed-hybrid TOM built on raw spots often collapses into one module.
    # That is a property of the input, not an error, but it makes every
    # downstream module figure trivial, so say what to do about it.
    .msg("warn", sprintf(
      paste0("Standard WGCNA found %d non-grey module(s) in %d genes across %d ",
             "spots. Spot-level data is usually too sparse for one gene network; ",
             "use method = 'hdWGCNA' (metacell aggregation) for a resolved ",
             "module structure."),
      length(unique(non_grey)), ncol(dat_expr), nrow(dat_expr)))
  }
  list(
    module_assignments = module_df,
    eigengenes = module_eigengenes,
    datExpr = dat_expr,
    soft_power = soft_power,
    dendrogram = gene_tree,
    adjacency = adjacency,
    adjacency_type = "signed-hybrid adjacency",
    TOM = TOM,
    dissTOM = dissTOM,
    modules_table = NULL,
    n_genes = n_genes,
    assay = assay,
    method = "WGCNA",
    wgcna_name = NULL,
    seurat_obj = NULL,
    metadata = list(
      n_modules = length(unique(non_grey)),
      min_module_size = min_module_size,
      merge_cut_height = merge_cut_height,
      n_cells = nrow(dat_expr),
      n_genes_analyzed = ncol(dat_expr)
    )
  )
}

#' @keywords internal
.st_wgcna_hdwgcna <- function(obj, assay, n_genes, soft_power, min_module_size,
                              merge_cut_height, group.by, group_name, wgcna_name,
                              tom_outdir = NULL) {
  .check_package("hdWGCNA", "hdWGCNA analysis")
  .check_package("WGCNA", "WGCNA analysis")

  wgcna_name <- if (is.null(wgcna_name)) "SpaOmni" else wgcna_name
  var_genes <- .select_wgcna_genes(obj, assay, n_genes)

  .msg("Running hdWGCNA (wgcna_name = '", wgcna_name, "')...")
  obj <- hdWGCNA::SetupForWGCNA(
    obj,
    wgcna_name = wgcna_name,
    features = var_genes
  )

  use_metacells <- FALSE
  if (is.null(group.by)) {
    group.by <- intersect(c("seurat_clusters", "ident"), colnames(obj@meta.data))[1]
  }

  if (!is.null(group.by) && group.by %in% colnames(obj@meta.data)) {
    reduction <- intersect(c("harmony", "pca"), Seurat::Reductions(obj))[1]
    if (!is.na(reduction)) {
      tryCatch({
        obj <- hdWGCNA::MetacellsByGroups(
          obj,
          group.by = group.by,
          # ident.group defaults to "seurat_clusters", and hdWGCNA requires it to
          # be one of the group.by columns. Any caller passing group.by =
          # "celltype" therefore hit "ident.group must be in group.by", metacell
          # construction was skipped, and the network fell back to raw spots --
          # which is exactly the case this branch exists to avoid.
          ident.group = group.by[1],
          reduction = reduction,
          assay = assay,
          wgcna_name = wgcna_name,
          verbose = FALSE
        )
        obj <- hdWGCNA::NormalizeMetacells(obj, wgcna_name = wgcna_name)
        use_metacells <- TRUE
        .msg("Constructed metacells grouped by '", group.by, "'")
      }, error = function(e) {
        .msg("Metacell construction failed, using single cells: ", conditionMessage(e))
      })
    }
  }

  setexpr_args <- list(
    seurat_obj = obj,
    assay = assay,
    layer = "data",
    wgcna_name = wgcna_name,
    use_metacells = use_metacells
  )
  if (!is.null(group_name) && !is.null(group.by)) {
    setexpr_args$group_name <- group_name
    setexpr_args$group.by <- group.by
  }
  obj <- do.call(hdWGCNA::SetDatExpr, setexpr_args)

  if (is.null(soft_power)) {
    # Same trap as ConstructNetwork(): TestSoftPowers() has no `verbose` formal,
    # so it is forwarded to WGCNA::pickSoftThreshold(), which sets its own.
    obj <- hdWGCNA::TestSoftPowers(obj, wgcna_name = wgcna_name)
    power_table <- hdWGCNA::GetPowerTable(obj, wgcna_name = wgcna_name)
    # Ranking on SFT.R.sq alone picked power 1 here -- R^2 = 0.983 but slope
    # +7.1 and mean connectivity 1,450 of 2,431 genes, i.e. no thresholding at
    # all. See .scale_free_power().
    pick <- .scale_free_power(power_table)
    soft_power <- pick$power
    if (is.na(soft_power)) {
      # dat_expr is only pulled off the object further down, and the fallback is
      # keyed on the sample count, so ask hdWGCNA for it here.
      n_obs <- tryCatch(
        nrow(hdWGCNA::GetDatExpr(obj, wgcna_name = wgcna_name)),
        error = function(e) NA_integer_)
      soft_power <- .wgcna_default_power(n_obs)
      .msg(sprintf("No usable scale-free fit (%s); using %d.",
                   pick$reason, soft_power))
    } else if (isTRUE(pick$below_cut)) {
      .msg("warn", sprintf(
        "Soft power %s chosen on a weak fit (%s). Modules from this network are worth checking against a hand-set 'soft_power'.",
        soft_power, pick$reason))
    } else {
      .msg(sprintf("Detected soft power: %s (%s)", soft_power, pick$reason))
    }
  }

  # ConstructNetwork() defaults tom_outdir = "TOM", i.e. it creates a directory
  # and writes a topological-overlap matrix -- 20 MB on this section -- into
  # whatever the caller's working directory happens to be, and leaves it there.
  # A library has no business littering someone's project folder, so the
  # default goes to the session's temporary directory; pass `tom_outdir` to
  # keep the matrix.
  if (is.null(tom_outdir)) {
    tom_outdir <- file.path(tempdir(), "SpaOmni_TOM")
  }
  dir.create(tom_outdir, showWarnings = FALSE, recursive = TRUE)
  tom_outdir <- normalizePath(tom_outdir, winslash = "/", mustWork = TRUE)

  # hdWGCNA records the matrix as file.path(getwd(), tom_outdir, ...), so an
  # absolute `tom_outdir` comes back doubled -- "<wd>//var/folders/.../TOM.rda"
  # -- and GetTOM() then reads nothing, which takes the module-network figures
  # down with it. A name relative to the working directory is the one form it
  # composes correctly, so run the call from the directory that is to hold the
  # matrix and hand it the name.
  obj <- local({
    old_wd <- setwd(dirname(tom_outdir))
    on.exit(setwd(old_wd), add = TRUE)
    hdWGCNA::ConstructNetwork(
      obj,
      soft_power = soft_power,
      minModuleSize = min_module_size,
      mergeCutHeight = merge_cut_height,
      wgcna_name = wgcna_name,
      tom_outdir = basename(tom_outdir),
      overwrite_tom = TRUE
      # No `verbose` here: ConstructNetwork() has no such formal, so it lands in
      # `...` and is forwarded to blockwiseConsensusModules(), which already
      # sets verbose itself -- "formal argument 'verbose' matched by multiple
      # actual arguments", and the whole hdWGCNA path aborted into the WGCNA
      # fallback.
    )
  })

  dat_expr <- hdWGCNA::GetDatExpr(obj, wgcna_name = wgcna_name)
  obj <- hdWGCNA::ModuleEigengenes(obj, wgcna_name = wgcna_name)
  eigengenes <- hdWGCNA::GetMEs(obj, wgcna_name = wgcna_name, harmonized = FALSE)
  colnames(eigengenes) <- gsub("^ME", "", colnames(eigengenes))

  mod_conn_args <- list(seurat_obj = obj, wgcna_name = wgcna_name)
  if (!is.null(group.by) && !is.null(group_name)) {
    mod_conn_args$group.by <- group.by
    mod_conn_args$group_name <- group_name
  }
  obj <- do.call(hdWGCNA::ModuleConnectivity, mod_conn_args)
  modules <- hdWGCNA::GetModules(obj, wgcna_name = wgcna_name)

  TOM <- tryCatch(
    hdWGCNA::GetTOM(obj, wgcna_name = wgcna_name),
    error = function(e) NULL
  )

  # ConstructNetwork() clusters the genes and keeps the tree in the stored
  # network, but hdWGCNA never surfaces it, so this backend returned
  # dendrogram = NULL and plot_st_gene_dendrogram() could not be used with the
  # method the package recommends for spot data -- the only tree on offer came
  # from the standard path, which on raw spots collapses to a single module.
  # Take the tree out of the network and name its leaves: hdWGCNA's `colors`
  # vector is named by gene and ordered like the module table, and blockGenes
  # indexes into it.
  gene_tree <- tryCatch({
    net <- hdWGCNA::GetNetworkData(obj, wgcna_name = wgcna_name)
    tr <- net$dendrograms[[1]]
    if (!inherits(tr, "hclust")) stop("no gene dendrogram stored")
    if (is.null(tr$labels)) {
      blk <- net$blockGenes[[1]]
      gene_names <- names(net$colors)
      if (!is.null(gene_names) && length(blk) == length(tr$order)) {
        tr$labels <- gene_names[blk]
      }
    }
    tr
  }, error = function(e) NULL)

  module_df <- data.frame(
    gene = modules$gene_name,
    module = modules$color,
    module_label = modules$module,
    stringsAsFactors = FALSE
  )

  common_cells <- intersect(rownames(eigengenes), colnames(obj))
  if (length(common_cells) > 0) {
    eigengenes <- eigengenes[common_cells, , drop = FALSE]
  }

  non_grey <- module_df$module[module_df$module != "grey"]
  list(
    module_assignments = module_df,
    eigengenes = eigengenes,
    datExpr = dat_expr,
    soft_power = soft_power,
    dendrogram = gene_tree,
    # hdWGCNA computes no adjacency of its own -- what comes back from the TOM
    # file is the topological overlap, so that is what the network figures are
    # thresholding. Carry the name with it rather than letting them assume.
    adjacency = TOM,
    adjacency_type = "topological overlap",
    TOM = TOM,
    dissTOM = if (!is.null(TOM)) 1 - TOM else NULL,
    modules_table = modules,
    n_genes = n_genes,
    assay = assay,
    method = "hdWGCNA",
    wgcna_name = wgcna_name,
    seurat_obj = obj,
    metadata = list(
      n_modules = length(unique(non_grey)),
      min_module_size = min_module_size,
      merge_cut_height = merge_cut_height,
      n_cells = nrow(dat_expr),
      n_genes_analyzed = ncol(dat_expr),
      use_metacells = use_metacells,
      group.by = group.by
    )
  )
}

# ============================================================================
# ANALYSIS FUNCTIONS
# ============================================================================

#' Run WGCNA on Spatial Transcriptomics Data
#'
#' Performs weighted gene co-expression network analysis. When
#' \code{method = "auto"} or \code{"hdWGCNA"}, uses the hdWGCNA package
#' (metacell-aware, recommended for large datasets) if installed; otherwise
#' falls back to standard WGCNA. For standard WGCNA, only the selected
#' variable/high-variance genes are densified to limit memory use.
#'
#' @param obj Seurat object with spatial data
#' @param assay Assay to use. If NULL, uses default assay
#' @param n_genes Number of variable genes to include. Default: 5000
#' @param soft_power Soft power threshold. If NULL, auto-detects using pickSoftThreshold
#' @param min_module_size Minimum module size. Default: 30
#' @param merge_cut_height Height cutoff for merging similar modules. Default: 0.25
#' @param method Analysis backend: \code{"auto"} (hdWGCNA if available and
#'   \eqn{\ge 3000} cells, else WGCNA), \code{"WGCNA"}, or \code{"hdWGCNA"}
#' @param max_cells Maximum cells/spots for standard WGCNA. Subsamples when exceeded.
#'   Default: 50000. Ignored by hdWGCNA (uses metacells).
#' @param group.by Metadata column for hdWGCNA metacell grouping. Default:
#'   \code{"seurat_clusters"} if present.
#' @param group_name Optional cell subset for hdWGCNA \code{SetDatExpr}
#' @param wgcna_name Name of hdWGCNA experiment slot. Default: \code{"SpaOmni"}
#' @param tom_outdir Directory for the topological-overlap matrix that the
#'   hdWGCNA backend writes to disk. Defaults to a subdirectory of
#'   \code{tempdir()}, so nothing is left behind in the working directory;
#'   give a path to keep the matrix. Ignored by standard WGCNA.
#'
#' @return List containing:
#'   - module_assignments: data.frame with gene, module (WGCNA color label), module_label
#'   - eigengenes: Module eigengenes (cells x modules)
#'   - datExpr: Expression matrix used for WGCNA (cells x genes)
#'   - soft_power: Detected or provided soft power
#'   - dendrogram: Gene clustering dendrogram, from either backend
#'   - metadata: WGCNA metadata
#'
#' @details
#' Module names follow standard WGCNA color labels (e.g. \code{"blue"},
#' \code{"turquoise"}). The \code{"grey"} module contains unassigned genes.
#'
#' @examples
#' \dontrun{
#' wgcna_result <- st_wgcna(seurat_obj, n_genes = 3000, soft_power = 6)
#' hubs <- st_hub_genes(wgcna_result, module = "blue", top_n = 20)
#' }
#'
#' @export
st_wgcna <- function(obj, assay = NULL, n_genes = 5000, soft_power = NULL,
                     min_module_size = 30, merge_cut_height = 0.25,
                     method = c("auto", "WGCNA", "hdWGCNA"),
                     max_cells = 50000,
                     group.by = NULL,
                     group_name = NULL,
                     wgcna_name = "SpaOmni",
                     tom_outdir = NULL) {

  obj <- .validate_seurat(obj)
  method <- match.arg(method)

  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(obj)
  }

  if (method == "auto") {
    method <- if (requireNamespace("hdWGCNA", quietly = TRUE) && ncol(obj) >= 3000) {
      "hdWGCNA"
    } else {
      "WGCNA"
    }
    .msg("Auto-selected WGCNA method: ", method)
  }

  result <- if (method == "hdWGCNA") {
    tryCatch(
      .st_wgcna_hdwgcna(
        obj = obj,
        assay = assay,
        n_genes = n_genes,
        soft_power = soft_power,
        min_module_size = min_module_size,
        merge_cut_height = merge_cut_height,
        group.by = group.by,
        group_name = group_name,
        wgcna_name = wgcna_name,
        tom_outdir = tom_outdir
      ),
      error = function(e) {
        .msg("hdWGCNA failed (", conditionMessage(e), "); falling back to standard WGCNA")
        .st_wgcna_standard(
          obj = obj,
          assay = assay,
          n_genes = n_genes,
          soft_power = soft_power,
          min_module_size = min_module_size,
          merge_cut_height = merge_cut_height,
          max_cells = max_cells
        )
      }
    )
  } else {
    .st_wgcna_standard(
      obj = obj,
      assay = assay,
      n_genes = n_genes,
      soft_power = soft_power,
      min_module_size = min_module_size,
      merge_cut_height = merge_cut_height,
      max_cells = max_cells
    )
  }

  class(result) <- c("st_wgcna", "list")
  .msg("WGCNA completed (", result$method, "): ",
       result$metadata$n_modules, " modules detected")

  result
}

#' Extract Hub Genes from WGCNA Module
#'
#' Identifies hub genes in a module based on module membership (kME)
#' and intramodular connectivity.
#'
#' @param wgcna_result Output from st_wgcna()
#' @param module Module color name (e.g. \code{"blue"}) or module label
#' @param top_n Number of top hub genes to return. Default: 30
#'
#' @return data.frame with columns:
#'   - gene: Gene name
#'   - module: Module assignment
#'   - kME: Module membership score (|cor(gene, module eigengene)|)
#'   - connectivity: Intramodular connectivity
#'
#' @examples
#' \dontrun{
#' hubs <- st_hub_genes(wgcna_result, module = "blue", top_n = 20)
#' }
#'
#' @export
st_hub_genes <- function(wgcna_result, module, top_n = 30) {

  if (!inherits(wgcna_result, "st_wgcna")) {
    stop("wgcna_result must be output from st_wgcna()", call. = FALSE)
  }

  .check_package("WGCNA", "Hub gene analysis")

  resolved <- .resolve_wgcna_module(wgcna_result, module)
  module_id <- resolved$module_id
  module_genes <- resolved$genes

  if (is.null(wgcna_result$datExpr)) {
    stop("datExpr not found in wgcna_result. Re-run st_wgcna() with an updated SpaOmni version.",
         call. = FALSE)
  }

  ME_col <- module_id
  if (!(ME_col %in% colnames(wgcna_result$eigengenes))) {
    ME_col <- grep(paste0("^", module_id, "$"), colnames(wgcna_result$eigengenes),
                   value = TRUE)[1]
  }
  if (is.na(ME_col)) {
    stop("Module ", module, " not found in eigengenes", call. = FALSE)
  }

  # hdWGCNA has already computed kME against the same expression matrix it built
  # the network from, so prefer its table. This has to come first: under metacell
  # aggregation `datExpr` is metacells x genes while `eigengenes` is cells x
  # modules, the two share no rownames, and the correlation below -- which used
  # to run unconditionally -- aborted the whole hub-gene path with "No
  # overlapping cells" before the table was ever consulted.
  kME_vals <- NULL
  if (!is.null(wgcna_result$modules_table)) {
    mt <- wgcna_result$modules_table
    kme_col <- grep(paste0("^kME_", module_id, "$"), colnames(mt), value = TRUE)[1]
    gene_col <- intersect(c("gene_name", "gene"), colnames(mt))[1]
    if (!is.na(kme_col) && !is.na(gene_col)) {
      kME_vals <- abs(mt[[kme_col]][match(module_genes, mt[[gene_col]])])
      names(kME_vals) <- module_genes
    }
  }

  if (is.null(kME_vals) || all(is.na(kME_vals))) {
    common_cells <- intersect(rownames(wgcna_result$datExpr),
                              rownames(wgcna_result$eigengenes))
    if (length(common_cells) == 0) {
      stop("No overlapping cells between datExpr and eigengenes, and the result ",
           "carries no kME table to fall back on.", call. = FALSE)
    }
    ME <- wgcna_result$eigengenes[common_cells, ME_col, drop = FALSE]
    gene_expr <- wgcna_result$datExpr[common_cells, module_genes, drop = FALSE]
    kME_vals <- abs(WGCNA::cor(gene_expr, ME, use = "pairwise.complete.obs")[, 1])
    names(kME_vals) <- module_genes
  }

  if (!is.null(wgcna_result$adjacency)) {
    adj_genes <- intersect(module_genes, rownames(wgcna_result$adjacency))
    adjacency_module <- wgcna_result$adjacency[adj_genes, adj_genes, drop = FALSE]
    connectivity <- rowSums(adjacency_module)
  } else {
    connectivity <- stats::setNames(rep(NA_real_, length(module_genes)), module_genes)
  }

  hub_df <- data.frame(
    gene = module_genes,
    module = module_id,
    kME = kME_vals[module_genes],
    connectivity = connectivity[module_genes],
    stringsAsFactors = FALSE
  )

  hub_df <- hub_df[order(hub_df$kME, decreasing = TRUE), ]
  hub_df <- utils::head(hub_df, min(top_n, nrow(hub_df)))
  rownames(hub_df) <- NULL

  hub_df
}

#' Sparse weight matrix from an spdep listw object
#'
#' \code{spdep::listw2mat()} returns a dense n x n matrix, which is 6.7 GB at
#' 29,000 spots. The neighbour list is already sparse, so build the sparse
#' matrix directly from it.
#' @keywords internal
.listw_to_sparse <- function(listw) {
  nb <- listw$neighbours
  wt <- listw$weights
  n <- length(nb)
  # A region with no neighbours is coded as the single index 0 in spdep.
  keep <- vapply(nb, function(x) !(length(x) == 1L && x[1L] == 0L), logical(1))
  counts <- ifelse(keep, lengths(nb), 0L)
  Matrix::sparseMatrix(
    i = rep(seq_len(n), counts),
    j = unlist(nb[keep], use.names = FALSE),
    x = unlist(wt[keep], use.names = FALSE),
    dims = c(n, n)
  )
}

#' Moran's I or Geary's C for every feature at once
#'
#' Both statistics are quadratic forms in the centred data, so the whole feature
#' set reduces to two sparse matrix products plus column sums -- one pass
#' instead of one \code{spdep::moran.test()} call per gene, which took ~25
#' minutes for 3,000 genes over 29,000 spots.
#'
#' The moments are spdep's randomisation-assumption formulas, so the statistic,
#' z-score and p-value match \code{moran.test(randomisation = TRUE)} and
#' \code{geary.test(randomisation = TRUE)} to numerical precision. Features with
#' zero variance have no defined statistic and come back as \code{NA}.
#'
#' @param expr_data Features x spots matrix.
#' @param listw An \code{spdep} listw object.
#' @param method "moran" or "geary".
#' @return data.frame with feature, statistic, p_value, z_score.
#' @keywords internal
.autocorrelation_all_features <- function(expr_data, listw,
                                          method = c("moran", "geary")) {
  method <- match.arg(method)
  W <- .listw_to_sparse(listw)
  n <- ncol(expr_data)
  if (nrow(W) != n) {
    stop("Spatial weights cover ", nrow(W), " location(s) but the expression ",
         "matrix has ", n, " column(s).", call. = FALSE)
  }

  # Weight-matrix constants (S0, S1, S2), shared by every feature.
  Wt <- Matrix::t(W)
  S0 <- sum(W@x)
  S1 <- 0.5 * sum((W + Wt)@x^2)
  row_w <- Matrix::rowSums(W)
  col_w <- Matrix::colSums(W)
  S2 <- sum((row_w + col_w)^2)

  x <- as.matrix(expr_data)          # features x spots
  storage.mode(x) <- "double"
  z <- x - rowMeans(x)               # centre each feature
  m2 <- rowSums(z^2)
  m4 <- rowSums(z^4)
  ok <- is.finite(m2) & m2 > 0

  # b2 is the kurtosis term that makes the variance data-dependent under the
  # randomisation assumption; without it the z-scores are those of the far more
  # restrictive normality assumption.
  b2 <- rep(NA_real_, nrow(x))
  b2[ok] <- n * m4[ok] / (m2[ok]^2)

  stat <- rep(NA_real_, nrow(x))
  zsc <- rep(NA_real_, nrow(x))
  pval <- rep(NA_real_, nrow(x))

  nn <- as.double(n)
  denom_var <- (nn - 1) * (nn - 2) * (nn - 3) * S0^2

  if (method == "moran") {
    # z' W z, computed as one sparse product over all features.
    zW <- as.matrix(z %*% W)
    num <- rowSums(z * zW)
    stat[ok] <- (nn / S0) * num[ok] / m2[ok]
    e_i <- -1 / (nn - 1)
    var_i <- (nn * ((nn^2 - 3 * nn + 3) * S1 - nn * S2 + 3 * S0^2) -
                b2 * ((nn^2 - nn) * S1 - 2 * nn * S2 + 6 * S0^2)) / denom_var -
      e_i^2
    good <- ok & is.finite(var_i) & var_i > 0
    zsc[good] <- (stat[good] - e_i) / sqrt(var_i[good])
  } else {
    # sum_ij w_ij (x_i - x_j)^2, expanded so it too is a sparse product:
    #   sum_i [ r_i x_i^2 - 2 x_i (Wx)_i + (W x^2)_i ]
    xW <- as.matrix(z %*% W)
    x2W <- as.matrix((z^2) %*% W)
    ssd <- rowSums(sweep(z^2, 2L, col_w, "*")) - 2 * rowSums(z * xW) +
      rowSums(x2W)
    stat[ok] <- (nn - 1) * ssd[ok] / (2 * S0 * m2[ok])
    e_c <- 1
    var_c <- ((nn - 1) * S1 * (nn^2 - 3 * nn + 3 - (nn - 1) * b2)) /
      (nn * (nn - 2) * (nn - 3) * S0^2) -
      ((nn - 1) * S2 * (nn^2 + 3 * nn - 6 - (nn^2 - nn + 2) * b2)) /
      (4 * nn * (nn - 2) * (nn - 3) * S0^2) +
      (S0^2 * (nn^2 - 3 - (nn - 1)^2 * b2)) /
      (nn * (nn - 2) * (nn - 3) * S0^2)
    good <- ok & is.finite(var_c) & var_c > 0
    # spdep reports (E[C] - C) / sd, so that positive autocorrelation is a
    # positive z-score for both statistics.
    zsc[good] <- (e_c - stat[good]) / sqrt(var_c[good])
  }

  # One-sided, matching spdep's default alternative = "greater".
  pval <- stats::pnorm(zsc, lower.tail = FALSE)

  data.frame(feature = rownames(x), statistic = stat, p_value = pval,
             z_score = zsc, row.names = NULL, stringsAsFactors = FALSE)
}

#' Calculate Spatial Autocorrelation
#'
#' Computes Moran's I or Geary's C statistic to assess spatial clustering
#' of gene expression.
#'
#' @param obj Seurat object with spatial coordinates
#' @param features Feature names to analyze. If NULL, uses all highly variable features
#' @param method Autocorrelation method: "moran" or "geary". Default: "moran"
#' @param k Number of nearest neighbors for spatial weights. Default: 6
#'
#' @return data.frame with columns:
#'   \itemize{
#'     \item \code{feature}: gene name
#'     \item \code{statistic}: Moran's I or Geary's C value
#'     \item \code{p_value}: one-sided p-value for positive spatial autocorrelation
#'     \item \code{z_score}: standard deviate of the statistic
#'   }
#'
#' @details
#' The statistic, its variance and the p-value follow \pkg{spdep}'s analytic
#' randomisation-assumption moments (as in \code{spdep::moran.test()} and
#' \code{spdep::geary.test()} with \code{randomisation = TRUE}); this is not a
#' permutation test. Every feature is evaluated in one sparse matrix product
#' rather than one \pkg{spdep} call per gene, which is what makes a
#' whole-transcriptome scan tractable. Features with zero variance return
#' \code{NA}. As in \pkg{spdep}, the z-score is oriented so that positive
#' spatial autocorrelation is positive for both statistics.
#'
#' @examples
#' \dontrun{
#' autocorr <- st_spatial_autocorrelation(seurat_obj, method = "moran", k = 6)
#' }
#'
#' @export
st_spatial_autocorrelation <- function(obj, features = NULL,
                                       method = c("moran", "geary"), k = 6) {

  obj <- .validate_seurat(obj)
  .check_package("spdep", "Spatial autocorrelation analysis")

  method <- match.arg(method)

  # Get spatial coordinates
  coords <- .get_spatial_coords(obj)

  if (is.null(features)) {
    features <- Seurat::VariableFeatures(obj)
    if (length(features) == 0) {
      features <- rownames(obj)[1:2000]
    }
  }

  features <- features[features %in% rownames(obj)]

  expr_data <- .get_expression(obj, features = features)
  features <- rownames(expr_data)

  .msg("Computing spatial weights (k = ", k, ")...")

  knn_graph <- spdep::knearneigh(.coords_xy_matrix(coords), k = k)
  weights <- spdep::knn2nb(knn_graph)
  weights <- spdep::nb2listw(weights, style = "W")

  .msg("Calculating ", method, " for ", length(features), " features...")

  result_df <- .autocorrelation_all_features(expr_data, weights, method = method)
  result_df <- result_df[order(abs(result_df$statistic), decreasing = TRUE), ]
  rownames(result_df) <- NULL

  .msg("Spatial autocorrelation computed for ", nrow(result_df), " features")

  result_df
}

#' Calculate Pairwise Feature Correlation
#'
#' Computes pairwise expression correlation between two feature sets.
#'
#' @param obj Seurat object
#' @param features1 First set of features
#' @param features2 Second set of features. If NULL, uses \code{features1}
#' @param method Correlation method: \code{"pearson"} or \code{"spearman"}
#' @param assay Assay to use. If NULL, uses default assay
#'
#' @return data.frame with columns \code{feature1}, \code{feature2}, and
#'   \code{correlation}
#'
#' @examples
#' \dontrun{
#' feature_corr <- st_feature_correlation(seurat_obj,
#'                                        features1 = hub_genes1,
#'                                        features2 = hub_genes2)
#' }
#'
#' @export
st_feature_correlation <- function(obj, features1, features2 = NULL,
                                   method = c("pearson", "spearman"),
                                   assay = NULL) {

  obj <- .validate_seurat(obj)
  method <- match.arg(method)

  if (is.null(features2)) {
    features2 <- features1
  }

  features1 <- features1[features1 %in% rownames(obj)]
  features2 <- features2[features2 %in% rownames(obj)]
  if (length(features1) == 0L || length(features2) == 0L) {
    stop("No valid features found in the Seurat object.", call. = FALSE)
  }

  expr_data <- .get_expression(obj, features = unique(c(features1, features2)), assay = assay)

  .msg("Computing ", method, " correlation for ",
       length(features1), " x ", length(features2), " feature pairs...")

  results <- lapply(features1, function(f1) {
    x <- .extract_feature_vector(expr_data, f1)
    lapply(features2, function(f2) {
      y <- .extract_feature_vector(expr_data, f2)
      data.frame(
        feature1 = f1,
        feature2 = f2,
        correlation = suppressWarnings(
          stats::cor(x, y, method = method, use = "pairwise.complete.obs")
        ),
        stringsAsFactors = FALSE
      )
    })
  })

  result_df <- do.call(rbind, unlist(results, recursive = FALSE))
  result_df <- result_df[order(abs(result_df$correlation), decreasing = TRUE), ]
  rownames(result_df) <- NULL

  .msg("Computed correlations for ", nrow(result_df), " feature pairs")

  result_df
}

#' Calculate Spatial Cross-Correlation
#'
#' Computes pairwise spatial cross-correlation between feature sets using
#' Lee's spatial correlation statistic and k-nearest-neighbor spatial weights.
#' For non-spatial expression correlation, use \code{\link{st_feature_correlation}}.
#'
#' @param obj Seurat object with spatial coordinates
#' @param features1 First set of features
#' @param features2 Second set of features. If NULL, uses \code{features1}
#' @param method Spatial correlation method. Currently only \code{"lee"} is supported.
#' @param k Number of nearest neighbors for spatial weights. Default: 6
#' @param assay Assay to use. If NULL, uses default assay
#'
#' @return data.frame with columns:
#'   - feature1: Feature from first set
#'   - feature2: Feature from second set
#'   - correlation: Lee's spatial cross-correlation
#'
#' @examples
#' \dontrun{
#' spatial_corr <- st_spatial_correlation(seurat_obj,
#'                                        features1 = hub_genes1,
#'                                        features2 = hub_genes2)
#' }
#'
#' @export
st_spatial_correlation <- function(obj, features1, features2 = NULL,
                                   method = c("lee"),
                                   k = 6,
                                   assay = NULL) {

  obj <- .validate_seurat(obj)
  .check_package("spdep", "Spatial correlation analysis")
  method <- match.arg(method)

  coords <- .get_spatial_coords(obj)

  if (is.null(features2)) {
    features2 <- features1
  }

  features1 <- features1[features1 %in% rownames(obj)]
  features2 <- features2[features2 %in% rownames(obj)]
  if (length(features1) == 0L || length(features2) == 0L) {
    stop("No valid features found in the Seurat object.", call. = FALSE)
  }

  expr_data <- .get_expression(obj, features = unique(c(features1, features2)), assay = assay)

  .msg("Computing spatial weights (k = ", k, ")...")
  knn_graph <- spdep::knearneigh(.coords_xy_matrix(coords), k = k)
  weights <- spdep::knn2nb(knn_graph)
  weights <- spdep::nb2listw(weights, style = "W")

  .msg("Calculating ", method, " spatial correlation for ",
       length(features1), " x ", length(features2), " feature pairs...")

  # Lee's L over every pair at once. Each feature is lagged exactly once
  # (W %*% z) and the pairwise statistic is then a single cross-product, instead
  # of re-lagging both features for each of the length(f1) x length(f2) pairs.
  W <- .listw_to_sparse(weights)
  S2 <- sum(Matrix::rowSums(W)^2)
  if (!is.finite(S2) || S2 == 0) {
    stop("The spatial weights sum to zero; Lee's L is undefined.", call. = FALSE)
  }
  feats <- unique(c(features1, features2))
  z <- as.matrix(expr_data[feats, , drop = FALSE])   # features x spots
  storage.mode(z) <- "double"
  z <- z - rowMeans(z)
  ss <- rowSums(z^2)
  lag_z <- as.matrix(z %*% Matrix::t(W))             # features x spots

  n_spots <- ncol(z)
  num <- (n_spots / S2) * tcrossprod(lag_z[features1, , drop = FALSE],
                                     lag_z[features2, , drop = FALSE])
  den <- outer(sqrt(ss[features1]), sqrt(ss[features2]))
  lee <- num / den
  lee[!is.finite(lee)] <- NA_real_

  result_df <- data.frame(
    feature1 = rep(features1, times = length(features2)),
    feature2 = rep(features2, each = length(features1)),
    correlation = as.vector(lee),
    stringsAsFactors = FALSE
  )
  result_df <- result_df[order(abs(result_df$correlation), decreasing = TRUE), ]
  rownames(result_df) <- NULL

  .msg("Computed spatial correlations for ", nrow(result_df), " feature pairs")

  result_df
}

# ============================================================================
# PLOT HELPERS (shared by the co-expression, enrichment and CNV figures)
# ============================================================================

#' Sequential ramp for one-sided significance (-log10 p) and similar scores
#' @noRd
.sig_ramp <- function() c("#F3D9B9", "#EFAE7F", "#DD7558", "#B8413F")

#' circlize colour function on the package RdBu ramp, symmetric about `center`
#' @noRd
.chm_div_col <- function(lim, center = 0) {
  .check_package("circlize")
  if (!is.finite(lim) || lim <= 0) lim <- 1
  circlize::colorRamp2(seq(center - lim, center + lim, length.out = 11L),
                       .div_ramp_colours)
}

#' Printed size (inches) of a ComplexHeatmap whose body has absolute units
#'
#' ComplexHeatmap stretches the body to whatever canvas it is drawn on, so
#' tiles are only square when the canvas is derived from the heatmap. Drawing
#' once on a null device gives the exact size of body + names + legends.
#' @noRd
.chm_size_in <- function(hm, draw_args = list()) {
  grDevices::pdf(file = nullfile(), width = 40, height = 40)
  dev <- grDevices::dev.cur()
  on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  d <- do.call(ComplexHeatmap::draw, c(list(hm), draw_args))
  w <- utils::getFromNamespace("width", "ComplexHeatmap")(d)
  h <- utils::getFromNamespace("height", "ComplexHeatmap")(d)
  c(width = grid::convertWidth(w, "in", valueOnly = TRUE) + 0.2,
    height = grid::convertHeight(h, "in", valueOnly = TRUE) + 0.2)
}

#' Common ComplexHeatmap text settings derived from the session base size
#' @noRd
.chm_gp <- function() {
  b <- .spaomni_opt("base_size")
  list(title = grid::gpar(fontsize = b + 1, fontface = "bold"),
       axis_title = grid::gpar(fontsize = b - 1),
       names = grid::gpar(fontsize = b - 1.5),
       legend_title = grid::gpar(fontsize = b - 1.5, fontface = "bold"),
       legend_labels = grid::gpar(fontsize = b - 2.5))
}

#' Tick-label element for a discrete x axis: horizontal when the labels fit
#' @noRd
.x_text_fit <- function(labels, avail_in, size_pt = NULL) {
  n <- max(length(labels), 1L)
  if (.text_width_in(labels, size_pt) + 0.1 <= avail_in / n) {
    ggplot2::element_text()
  } else {
    ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
  }
}

#' Wrap a subtitle to the canvas width; returns the text and its line count
#' @noRd
.wrap_subtitle <- function(text, width_in) {
  if (is.null(text) || !nzchar(text)) return(list(text = text, lines = 0L))
  size <- .spaomni_opt("base_size") - 1
  chars <- max(30L, floor(width_in * 72 / (0.5 * size)))
  parts <- unlist(strsplit(text, "\n", fixed = TRUE))
  lines <- unlist(lapply(parts, strwrap, width = chars))
  list(text = paste(lines, collapse = "\n"), lines = length(lines))
}

#' Theme for node-link diagrams: house typography, no axes, white background
#' @noRd
.theme_network <- function() {
  theme_spaomni() +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.title = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank())
}

#' Muted display colours for WGCNA modules
#'
#' WGCNA names its modules after R colours ("red", "yellow", "turquoise"), so
#' the module name is also its colour key. The pure R colours are far more
#' saturated than the rest of the figure set; mix them towards a mid grey so
#' the hue -- and therefore the name -- is kept but the glare is not. Modules
#' with non-colour names get palette colours.
#' @noRd
.wgcna_module_colours <- function(mods) {
  mods <- as.character(mods)
  is_col <- vapply(mods, function(m) {
    !grepl("^[0-9]+$", m) &&
      !inherits(try(grDevices::col2rgb(m), silent = TRUE), "try-error")
  }, logical(1))
  if (length(mods) && all(is_col)) {
    # Curated muted equivalents of WGCNA's usual module colours (mostly the
    # package palette hues); anything else is mixed half-way towards grey.
    muted <- c(
      red = "#C44E52", blue = "#4C72B0", green = "#55A868", yellow = "#E0B33E",
      turquoise = "#4FB5A9", brown = "#8C6D4F", black = "#3B3B3B",
      pink = "#E39AC5", magenta = "#B65FA8", purple = "#9A6FB0",
      greenyellow = "#A6C35A", tan = "#C8A97E", salmon = "#E8A07F",
      cyan = "#5FB3CE", midnightblue = "#2E3F6E", lightcyan = "#B7DCE3",
      grey60 = "#999999", lightgreen = "#9CCB9A", lightyellow = "#EFE5A8",
      royalblue = "#5B6FB5", darkred = "#8E2A35", darkgreen = "#3D7A4A",
      darkturquoise = "#2F8C88", darkgrey = "#6E6E6E", orange = "#DD8452",
      darkorange = "#C9672E", white = "#EEEEEE", skyblue = "#8DB8DD",
      saddlebrown = "#8B5A3C", steelblue = "#5A86AD",
      paleturquoise = "#B3DEDA", violet = "#C79BD6",
      darkolivegreen = "#5E6B3E", darkmagenta = "#7E3F78",
      grey = .spaomni_na_colour, gray = .spaomni_na_colour)
    hex <- grDevices::rgb(t(grDevices::col2rgb(mods)), maxColorValue = 255)
    out <- .mix_hex(hex, 0.5, to = 0.6)
    hit <- tolower(mods) %in% names(muted)
    out[hit] <- unname(muted[tolower(mods[hit])])
    return(stats::setNames(out, mods))
  }
  .palette_for_levels(.plot_level_order(mods))[mods]
}

# ============================================================================
# PLOT FUNCTIONS
# ============================================================================

#' Plot Gene Dendrogram with Module Colors
#'
#' Visualizes hierarchical clustering of genes with module color labels.
#'
#' @param wgcna_result Output from st_wgcna()
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#'
#' @examples
#' \dontrun{
#' plot_st_gene_dendrogram(wgcna_result)
#' }
#'
#' @export
plot_st_gene_dendrogram <- function(wgcna_result,
                        save_path = NULL) {

  if (!inherits(wgcna_result, "st_wgcna")) {
    stop("wgcna_result must be output from st_wgcna()", call. = FALSE)
  }

  dendro <- wgcna_result$dendrogram
  if (is.null(dendro)) {
    stop("Dendrogram not available for this WGCNA result. Both st_wgcna() ",
         "backends return one, so this result predates that or its network ",
         "data was dropped; re-run st_wgcna() on the object.",
         call. = FALSE)
  }

  module_assignments <- wgcna_result$module_assignments
  # ggdendro::dendro_data() walks the tree through stats:::plotNode(), which asks
  # for par("col"). Querying par() with no graphics device open makes R open the
  # default one, and under Rscript that is pdf() -- so merely computing the
  # layout drops an "Rplots.pdf" in whatever directory the user is working in.
  # Hold a null device open for the call: the query is answered, no file appears.
  dendro_data <- local({
    if (is.null(grDevices::dev.list())) {
      grDevices::pdf(file = nullfile())
      on.exit(grDevices::dev.off(), add = TRUE)
    }
    ggdendro::dendro_data(dendro, type = "rectangle")
  })

  leaves <- dendro_data$labels
  # st_wgcna() clusters a matrix whose hclust carries no $labels, so ggdendro
  # hands back the leaf's *column index* rather than a gene name and matching on
  # gene silently produced all-NA -> every gene painted "grey". Match on gene
  # when the labels really are gene names, otherwise treat them as indices into
  # module_assignments, which is stored in datExpr column order.
  lab <- as.character(leaves$label)
  leaves$module <- module_assignments$module[match(lab, module_assignments$gene)]
  if (all(is.na(leaves$module))) {
    idx <- suppressWarnings(as.integer(lab))
    ok <- !is.na(idx) & idx >= 1L & idx <= nrow(module_assignments)
    leaves$module[ok] <- module_assignments$module[idx[ok]]
    leaves$label[ok] <- module_assignments$gene[idx[ok]]
  }
  leaves$module[is.na(leaves$module)] <- "grey"

  # One point per leaf is a solid band at 3000 genes and tells the reader
  # nothing. The WGCNA convention is a thin tree over a module colour bar, so
  # the bar is drawn as rectangles under the y = 0 line instead.
  mods <- .plot_level_order(unique(leaves$module))
  # Grey (unassigned) last in the legend, after the real modules.
  mods <- c(setdiff(mods, "grey"), intersect(mods, "grey"))
  mod_cols <- .wgcna_module_colours(mods)

  # Every leaf stem runs from zero up to the gene's first merge, and on a
  # topological-overlap tree that first merge already sits near the top -- on
  # this section all 2,430 merges fall between 0.31 and 0.43. Drawn from zero,
  # seven-tenths of the panel is solid stem and no branching is visible at all.
  # Crop to the band the merges occupy, as WGCNA's own plotDendroAndColors()
  # does, and hang the module bar below the floor. A tree whose merges do reach
  # down to the leaves is left alone.
  merge_h <- dendro_data$segments$y[dendro_data$segments$y > 0]
  h_max <- max(merge_h, na.rm = TRUE)
  h_min <- min(merge_h, na.rm = TRUE)
  span <- h_max - h_min
  y_floor <- if (span > 0 && h_min > span * 0.25) h_min - span * 0.04 else 0
  bar_h <- (h_max - y_floor) * 0.06
  leaves$module <- factor(leaves$module, levels = mods)
  leaves$xmin <- leaves$x - 0.5
  leaves$xmax <- leaves$x + 0.5

  n_named <- sum(leaves$module != "grey")
  n_modules <- length(setdiff(mods, "grey"))
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = dendro_data$segments,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend),
      colour = "grey35",
      linewidth = 0.08
    ) +
    ggplot2::geom_rect(
      data = leaves,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = y_floor - bar_h, ymax = y_floor - bar_h * 0.12,
                   fill = .data$module)
    ) +
    ggplot2::scale_fill_manual(values = mod_cols, name = "Module") +
    ggplot2::scale_y_continuous(
      # Break only over the tree: the strip holding the module bar is not a
      # dissimilarity, and a tick landing inside it labels the bar with a height
      # no gene merged at.
      breaks = local({
        br <- scales::pretty_breaks(4)(c(y_floor, h_max))
        br[br >= y_floor]
      }),
      # No slack underneath -- the bar's lower edge is the panel floor, so the
      # clipped leaf stems cannot reappear as a hairline below it.
      expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::coord_cartesian(ylim = c(y_floor - bar_h, h_max)) +
    ggplot2::guides(fill = ggplot2::guide_legend(
      ncol = .legend_ncol(length(mods)),
      override.aes = list(colour = NA))) +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(
      title = "Gene co-expression dendrogram",
      subtitle = sprintf(
        "%s, %d %s; the band under the tree is the module assignment%s",
        # "grey" is WGCNA's label for genes that joined no module, so counting
        # it as one told the reader there was a module more than the network
        # found.
        .count_label(nrow(leaves), "gene"), n_modules,
        .plural("module", n_modules),
        if ("grey" %in% mods)
          sprintf(" (grey = unassigned, %s)",
                  .count_label(nrow(leaves) - n_named, "gene"))
        else ""),
      y = "Co-expression dissimilarity",
      x = NULL
    )

  p <- .save_plot_if_requested(p, save_path, width = 11, height = 5)
  p
}

#' Plot Module-Trait Correlation Heatmap
#'
#' Creates heatmap of module-trait associations.
#'
#' @param wgcna_result Output from st_wgcna()
#' @param traits data.frame or matrix of phenotypic traits (rows=cells, cols=traits)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 heatmap
#'
#' @examples
#' \dontrun{
#' plot_st_module_trait_heatmap(wgcna_result, traits = seurat_obj@meta.data)
#' }
#'
#' @export
plot_st_module_trait_heatmap <- function(wgcna_result, traits,
                        save_path = NULL) {

  if (!inherits(wgcna_result, "st_wgcna")) {
    stop("wgcna_result must be output from st_wgcna()")
  }

  .check_package("ComplexHeatmap", "Heatmap visualization")

  eigengenes <- as.matrix(wgcna_result$eigengenes)

  # hdWGCNA returns eigengenes only for the cells it used, so requiring equal
  # row counts -- as this did -- rejected every hdWGCNA result outright. Line
  # the two up on cell names when both carry them.
  if (!is.null(rownames(eigengenes)) && !is.null(rownames(traits))) {
    common <- intersect(rownames(eigengenes), rownames(traits))
    if (length(common) < 3L) {
      stop("Fewer than 3 cells shared between `eigengenes` and `traits`.",
           call. = FALSE)
    }
    eigengenes <- eigengenes[common, , drop = FALSE]
    traits <- traits[common, , drop = FALSE]
  } else if (nrow(eigengenes) != nrow(traits)) {
    stop("Number of cells in eigengenes and traits do not match")
  }

  # "grey" collects the genes that joined no module; its eigengene is the first
  # PC of the leftovers and correlating it with anything is not a result.
  keep_mod <- colnames(eigengenes) != "grey"
  if (any(keep_mod)) eigengenes <- eigengenes[, keep_mod, drop = FALSE]
  if (ncol(eigengenes) == 0L) {
    stop("No non-grey modules to plot.", call. = FALSE)
  }

  # Compute correlations
  if (is.data.frame(traits)) {
    traits_numeric <- as.matrix(traits[, vapply(traits, is.numeric, logical(1)),
                                       drop = FALSE])
  } else {
    traits_numeric <- as.matrix(traits)
  }
  if (ncol(traits_numeric) == 0L) {
    stop("`traits` contains no numeric columns to correlate against.",
         call. = FALSE)
  }

  module_trait_corr <- stats::cor(eigengenes, traits_numeric,
                                  use = "complete.obs")

  # A correlation lives on a fixed [-1, 1] with a real null at 0, so the limits
  # stay fixed, on the package's 11-step RdBu ramp.
  col_fun <- .chm_div_col(1)
  gp <- .chm_gp()

  # Fixed tile size so the tiles are square whatever the matrix shape; the
  # canvas is then measured from the heatmap instead of guessed.
  cell <- grid::unit(0.4, "in")
  mods <- rownames(module_trait_corr)
  left_ha <- ComplexHeatmap::rowAnnotation(
    Module = mods,
    col = list(Module = .wgcna_module_colours(mods)),
    show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = grid::unit(3, "mm"),
    gp = grid::gpar(col = "white", lwd = 0.6))

  hm <- ComplexHeatmap::Heatmap(
    module_trait_corr,
    name = "Pearson r",
    width = ncol(module_trait_corr) * cell,
    height = nrow(module_trait_corr) * cell,
    cluster_rows = nrow(module_trait_corr) > 2L,
    cluster_columns = ncol(module_trait_corr) > 2L,
    row_dend_width = grid::unit(8, "mm"),
    column_dend_height = grid::unit(8, "mm"),
    col = col_fun,
    left_annotation = left_ha,
    column_title = "Module-trait correlation",
    column_title_gp = gp$title,
    row_title = "Module",
    row_title_gp = gp$axis_title,
    row_names_gp = gp$names,
    column_names_gp = gp$names,
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.6),
    heatmap_legend_param = list(
      title_gp = gp$legend_title,
      labels_gp = gp$legend_labels,
      legend_height = grid::unit(3, "cm"),
      at = c(-1, -0.5, 0, 0.5, 1)
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      r <- module_trait_corr[i, j]
      # Black text on a dark blue or dark red cell is unreadable; flip to white
      # once the fill is saturated enough to swallow it.
      grid::grid.text(sprintf("%.2f", r), x, y,
                      gp = grid::gpar(fontsize = 8,
                                      col = if (abs(r) > 0.6) "white" else "grey15"))
    }
  )

  cv <- .chm_size_in(hm)
  hm <- .save_plot_if_requested(hm, save_path, width = cv[["width"]],
                                height = cv[["height"]])
  hm
}

#' Plot Module Eigengene on UMAP
#'
#' Visualizes module eigengene expression on UMAP coordinates.
#'
#' @param obj Seurat object with UMAP embedding
#' @param eigengenes Module eigengenes from st_wgcna()
#' @param module Module to plot
#' @param pt.size Point size. Default: 2
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#'
#' @examples
#' \dontrun{
#' plot_st_module_eigengene_umap(seurat_obj, wgcna_result$eigengenes, "blue")
#' }
#'
#' @export
plot_st_module_eigengene_umap <- function(obj, eigengenes, module, pt.size = NULL,
                        save_path = NULL) {

  obj <- .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)

  if (!("umap" %in% Seurat::Reductions(obj))) {
    stop("UMAP reduction not found. Run RunUMAP() first.")
  }

  # Get UMAP coordinates
  umap_coords <- Seurat::Embeddings(obj, "umap")

  # Get module eigengene
  if (!(module %in% colnames(eigengenes))) {
    stop(paste("Module", module, "not found in eigengenes"))
  }

  eigengene_expr <- as.numeric(eigengenes[rownames(umap_coords), module])

  # Same problem as plot_st_module_spatial(): an eigengene is a PC score in
  # arbitrary uncentred units (turquoise runs 0 to 55 here), so a diverging ramp
  # over the raw range puts white at ~27 and paints the average cell deep blue.
  # Z-score, then clip at a robust quantile.
  s <- stats::sd(eigengene_expr, na.rm = TRUE)
  z <- if (!is.finite(s) || s == 0) {
    rep(0, length(eigengene_expr))
  } else {
    (eigengene_expr - mean(eigengene_expr, na.rm = TRUE)) / s
  }
  lim <- stats::quantile(abs(z), 0.99, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1

  plot_data <- data.frame(
    UMAP1 = umap_coords[, 1],
    UMAP2 = umap_coords[, 2],
    eigengene = z
  )
  # Draw the high-scoring cells last so they are not buried by the majority.
  plot_data <- plot_data[order(plot_data$eigengene), , drop = FALSE]

  leg_title <- sprintf("Eigengene z\n(capped at %.1f)", lim)
  cv <- .embedding_canvas()
  leg_in <- max(1.1, .text_width_in(leg_title) + 0.45)
  width <- cv[["width"]] + leg_in
  sub <- .wrap_subtitle(sprintf(
    "%s; scale clipped at the 99th percentile",
    .count_label(nrow(plot_data), .obs_unit(obj))), width - 0.3)

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$UMAP1, y = .data$UMAP2,
                                    color = .data$eigengene)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.9),
      nrow(plot_data)) +
    scale_color_spaomni_c(name = leg_title,
                          limits = c(-lim, lim), oob = scales::squish) +
    ggplot2::guides(colour = .colourbar()) +
    .theme_embedding() +
    ggplot2::labs(
      title = sprintf("Module '%s' eigengene on the UMAP", module),
      subtitle = sub$text,
      x = "UMAP 1", y = "UMAP 2")

  p <- .save_plot_if_requested(p, save_path, width = width,
                               height = cv[["height"]] + 0.18 * (sub$lines - 1))
  p
}

#' Plot Module Eigengene on Spatial Coordinates
#'
#' Visualizes module eigengene on tissue coordinates.
#'
#' @param obj Seurat object with spatial coordinates
#' @param eigengenes Module eigengenes from st_wgcna()
#' @param module Module to plot
#' @param pt.size Point size. Default: 2
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#'
#' @examples
#' \dontrun{
#' plot_st_module_spatial(seurat_obj, wgcna_result$eigengenes, "blue")
#' }
#'
#' @export
plot_st_module_spatial <- function(obj, eigengenes, module, pt.size = NULL,
                        save_path = NULL) {

  obj <- .validate_seurat(obj)
  pt_auto <- is.null(pt.size)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)
  coords <- .get_spatial_coords(obj)

  if (!(module %in% colnames(eigengenes))) {
    stop(paste("Module", module, "not found in eigengenes"))
  }

  eigengene_expr <- as.numeric(eigengenes[rownames(coords), module])

  # A module eigengene is a PC score in arbitrary, uncentred units -- turquoise
  # here ran -14 to 55. The package's diverging ramp puts white at the midpoint
  # of the observed range, which landed at ~20 and made "average" print as
  # strongly negative: the section came out solid blue with scattered red
  # outliers. Z-score it so 0 is the section mean, and clip the scale at a
  # robust quantile so a handful of extreme spots cannot own the whole ramp.
  s <- stats::sd(eigengene_expr, na.rm = TRUE)
  z <- if (!is.finite(s) || s == 0) {
    rep(0, length(eigengene_expr))
  } else {
    (eigengene_expr - mean(eigengene_expr, na.rm = TRUE)) / s
  }
  lim <- stats::quantile(abs(z), 0.99, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1

  plot_data <- data.frame(x = coords[, 1], y = coords[, 2], eigengene = z)
  # Draw the strong spots last; otherwise the low-scoring majority is painted
  # over them and the positive signal is invisible at this spot density.
  plot_data <- plot_data[order(plot_data$eigengene), , drop = FALSE]

  # Canvas from the section's own aspect ratio; dots sized to the tissue.
  leg_title <- sprintf("Eigengene z\n(capped at %.1f)", lim)
  leg_in <- max(1.1, .text_width_in(leg_title) + 0.45)
  cv <- .spatial_canvas(plot_data$x, plot_data$y, legend_in = leg_in)
  if (pt_auto) {
    pt.size <- .auto_pt_size_xy(plot_data$x, plot_data$y,
                                width_in = cv[["width"]] - leg_in - 0.35)
  }
  # ASCII only: the PNG device draws pipes as bare uprights ("|z|" -> "IzI")
  # and has no glyph for U+00B1, which it prints literally as "<U+00B1>".
  sub <- .wrap_subtitle(sprintf(
    "Eigengene z-scored across %s; scale clipped at the 99th percentile",
    .plural(.obs_unit(obj), 2)), cv[["width"]] - 0.3)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$x, y = .data$y,
                                               color = .data$eigengene)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.9, shape = 16, stroke = 0),
      nrow(plot_data)) +
    scale_color_spaomni_c(
      name = leg_title,
      limits = c(-lim, lim), oob = scales::squish
    ) +
    ggplot2::guides(colour = .colourbar()) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      title = sprintf("Module '%s' activity in situ", module),
      subtitle = sub$text,
      x = NULL, y = NULL
    )

  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]] + 0.18 * (sub$lines - 1))
  p
}

#' Plot Module Gene Network
#'
#' Visualizes network of genes within a module using igraph.
#'
#' @param wgcna_result Output from st_wgcna()
#' @param module Module to plot
#' @param top_n Number of top hub genes to include. Default: 30
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_module_network(wgcna_result, module = "blue")
#' }
#'
#' @export
plot_st_module_network <- function(wgcna_result, module, top_n = 30,
                        save_path = NULL) {

  if (!inherits(wgcna_result, "st_wgcna")) {
    stop("wgcna_result must be output from st_wgcna()")
  }

  .check_package("igraph", "Network visualization")
  .check_package("ggraph", "Network visualization")

  # Get hub genes
  hubs <- st_hub_genes(wgcna_result, module = module, top_n = top_n)
  hub_genes <- hubs$gene

  # Extract adjacency for these genes. Say what is missing when it is: the
  # hdWGCNA backend keeps its topological-overlap matrix on disk, so a result
  # whose TOM file has gone arrives here with adjacency = NULL, and indexing it
  # reports only "'data' must be of a vector type, was 'NULL'".
  .require_wgcna_adjacency(wgcna_result, "plot_st_module_network")
  adj_matrix <- as.matrix(wgcna_result$adjacency[hub_genes, hub_genes])

  # Only the strongest edges: both backends hand over a dense matrix with a
  # weight on every pair, so drawing all of them gives a complete graph whose
  # layout carries no information.
  thr <- stats::quantile(adj_matrix[upper.tri(adj_matrix)], 0.9, na.rm = TRUE)
  adj_matrix[adj_matrix < thr] <- 0

  g <- igraph::graph_from_adjacency_matrix(adj_matrix, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)
  igraph::V(g)$kME <- hubs$kME[match(igraph::V(g)$name, hubs$gene)]
  n_isolated <- sum(igraph::degree(g) == 0L)

  # The old code called base plot() for its side effect and then handed the
  # igraph object to ggsave(), which fails with "no applicable method for
  # 'grid.draw'". Build a real ggplot instead.
  .set_seed()
  p <- ggraph::ggraph(g, layout = "fr") +
    ggraph::geom_edge_link(ggplot2::aes(edge_alpha = .data$weight,
                                        edge_width = .data$weight),
                           colour = "grey55", show.legend = FALSE) +
    # kME spans about one percent across the top genes of a module. Mapping it to
    # both size and colour turned that 1% into a 3.6-fold difference in area, so
    # only the colour carries it now and the legend prints the real values.
    ggraph::geom_node_point(ggplot2::aes(fill = .data$kME), size = 5.5,
                            shape = 21, colour = "grey25", stroke = 0.4) +
    ggraph::geom_node_text(ggplot2::aes(label = .data$name), repel = TRUE,
                           size = 3, max.overlaps = Inf, seed = 42,
                           bg.colour = "white", bg.r = 0.12,
                           min.segment.length = 0, segment.colour = "grey60",
                           segment.size = 0.2, box.padding = 0.4) +
    ggraph::scale_edge_width_continuous(range = c(0.15, 1.4)) +
    ggraph::scale_edge_alpha_continuous(range = c(0.15, 0.7)) +
    # kME is one-sided (module membership), so a sequential ramp: the old
    # diverging one painted the weakest members "blue" as if anti-correlated.
    ggplot2::scale_fill_gradientn(colours = .insitu_ramp(), name = "kME",
                                  labels = function(v) format(v, digits = 3)) +
    ggplot2::guides(fill = .colourbar()) +
    ggplot2::labs(title = paste0("Module '", module, "' co-expression network"),
                  # st_hub_genes() ranks by kME, not by connectivity; the old
                  # subtitle named the wrong statistic. The edge weight is named
                  # from the result rather than assumed -- see .wgcna_edge_label().
                  # A high-kME gene can still clear no edge at the cut, and an
                  # unlabelled floating node reads as a layout fault, so count them.
                  subtitle = .wrap_subtitle(sprintf(
                    "Top %d %s by kME; edges above the 90th percentile of %s%s",
                    nrow(hubs), .plural("gene", nrow(hubs)),
                    .wgcna_edge_label(wgcna_result),
                    if (n_isolated > 0L)
                      sprintf("; %d %s no edge at that cut", n_isolated,
                              if (n_isolated == 1L) "gene has" else "genes have")
                    else ""), 7.6)$text) +
    ggplot2::coord_cartesian(clip = "off") +
    .theme_network()

  return(.save_plot_if_requested(p, save_path, width = 8.6, height = 7.2))
}

#' Plot Hub Gene Network
#'
#' Visualizes network of top hub genes in a module.
#'
#' @param wgcna_result Output from st_wgcna()
#' @param module Module to plot
#' @param top_n Number of hub genes. Default: 20
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_st_hub_network(wgcna_result, module = "blue", top_n = 15)
#' }
#'
#' @export
plot_st_hub_network <- function(wgcna_result, module, top_n = 20,
                        save_path = NULL) {

  if (!inherits(wgcna_result, "st_wgcna")) {
    stop("wgcna_result must be output from st_wgcna()")
  }

  .check_package("igraph", "Network visualization")
  .check_package("ggraph", "Network visualization")

  hubs <- st_hub_genes(wgcna_result, module = module, top_n = top_n)
  hub_genes <- hubs$gene

  .require_wgcna_adjacency(wgcna_result, "plot_st_hub_network")
  adj_matrix <- as.matrix(wgcna_result$adjacency[hub_genes, hub_genes])

  # Keep only strong edges
  threshold <- stats::quantile(adj_matrix[upper.tri(adj_matrix)], 0.75,
                               na.rm = TRUE)
  adj_matrix[adj_matrix < threshold] <- 0

  g <- igraph::graph_from_adjacency_matrix(adj_matrix, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)

  # spaomni_colors() has no default n, so the old vertex-colour line errored with
  # "argument \"n\" is missing"; and the base plot() / ggsave() combination never
  # wrote a file. Draw the hub network as a ggplot.
  #
  # Sizing the nodes by intramodular connectivity was worse than useless here:
  # summed over a 2,425-gene module the top hubs all land within a fraction of a
  # percent of each other (321-323), and the size scale stretched that into a
  # 3.7-fold difference in node area. Size by the node's degree in the graph that
  # is actually drawn, which is what the reader can verify by counting edges.
  igraph::V(g)$degree <- igraph::degree(g)
  # Fill the hubs with the (muted) colour the module is named after, so the
  # network reads as the same module as the dendrogram and heatmaps.
  hub_fill <- unname(.wgcna_module_colours(module)[1])
  if (tolower(module) %in% c("grey", "gray")) hub_fill <- "grey60"

  .set_seed()
  p <- ggraph::ggraph(g, layout = "fr") +
    ggraph::geom_edge_link(ggplot2::aes(edge_alpha = .data$weight,
                                        edge_width = .data$weight),
                           colour = "grey55", show.legend = FALSE) +
    ggraph::geom_node_point(ggplot2::aes(size = .data$degree),
                            shape = 21, fill = hub_fill, colour = "grey25",
                            stroke = 0.4, alpha = 0.95) +
    ggraph::geom_node_text(ggplot2::aes(label = .data$name), repel = TRUE,
                           size = 3.1, fontface = "italic", max.overlaps = Inf,
                           seed = 42, bg.colour = "white", bg.r = 0.12,
                           min.segment.length = 0, segment.colour = "grey60",
                           segment.size = 0.2, box.padding = 0.4) +
    ggraph::scale_edge_width_continuous(range = c(0.15, 1.4)) +
    ggraph::scale_edge_alpha_continuous(range = c(0.15, 0.7)) +
    ggplot2::scale_size_continuous(range = c(3, 11), breaks = .integer_breaks(4),
                                   name = "Edges drawn") +
    ggplot2::labs(title = paste0("Module '", module, "' hub genes"),
                  subtitle = .wrap_subtitle(sprintf(
                    "Top %d %s by kME; edges above the 75th percentile of %s%s",
                    nrow(hubs), .plural("gene", nrow(hubs)),
                    .wgcna_edge_label(wgcna_result),
                    if (sum(igraph::V(g)$degree == 0L) > 0L)
                      sprintf("; %d %s no edge at that cut",
                              sum(igraph::V(g)$degree == 0L),
                              if (sum(igraph::V(g)$degree == 0L) == 1L)
                                "gene has" else "genes have")
                    else ""), 7.6)$text) +
    ggplot2::guides(size = ggplot2::guide_legend(
      override.aes = list(fill = hub_fill))) +
    ggplot2::coord_cartesian(clip = "off") +
    .theme_network()

  return(.save_plot_if_requested(p, save_path, width = 8.6, height = 7.2))
}

#' Plot Moran's I Ranking
#'
#' Bar plot ranking genes by spatial autocorrelation.
#'
#' @param autocorr_result Output from st_spatial_autocorrelation()
#' @param top_n Number of top features to plot. Default: 30
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#'
#' @examples
#' \dontrun{
#' plot_st_moran_ranking(autocorr_result, top_n = 20)
#' }
#'
#' @export
plot_st_moran_ranking <- function(autocorr_result, top_n = 30,
                        save_path = NULL) {

  if (!is.data.frame(autocorr_result)) {
    stop("autocorr_result must be a data.frame from st_spatial_autocorrelation()")
  }

  plot_data <- utils::head(autocorr_result, top_n)
  plot_data$direction <- ifelse(plot_data$statistic > 0, "Positive", "Negative")
  # Horizontal bars: 30 gene symbols rotated 90 degrees under the axis were
  # readable only sideways, and the panel was mostly empty above them.
  plot_data$feature <- factor(plot_data$feature,
                              levels = plot_data$feature[order(plot_data$statistic)])

  # A legend with one key that says "Positive" is pure decoration; keep it only
  # when the ranking really does contain both signs.
  both_signs <- length(unique(plot_data$direction)) > 1L

  # One sign: a single quiet colour (the legend is dropped). Both signs: the
  # package's up/down pair, so negative autocorrelation reads as the opposite.
  dir_cols <- if (both_signs) {
    c(Positive = "#D6604D", Negative = "#4393C3")
  } else {
    c(Positive = "#4C72B0", Negative = "#4C72B0")
  }
  lab_in <- .text_width_in(levels(plot_data$feature))
  sub <- .wrap_subtitle(
    sprintf("Top %d %s; higher I means a more spatially clustered pattern",
            nrow(plot_data), .plural("feature", nrow(plot_data))),
    max(5.2, lab_in + 4.2))

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$statistic, y = .data$feature,
                                    fill = .data$direction)) +
    ggplot2::geom_col(width = 0.72, show.legend = both_signs) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::scale_fill_manual(values = dir_cols) +
    theme_spaomni(border = FALSE) +
    ggplot2::labs(title = "Spatial autocorrelation (Moran's I)",
         subtitle = sub$text,
         x = "Moran's I",
         y = NULL,
         fill = "Direction")

  return(.save_plot_if_requested(
    p, save_path,
    width = max(5.2, lab_in + 4.2 + if (both_signs) 1.2 else 0),
    height = .discrete_axis_height(nrow(plot_data), per_row = 0.25, base = 1.5,
                                   max = 11) + 0.18 * (sub$lines - 1)))
}

#' Plot Spatial Expression with Autocorrelation
#'
#' Spatial plot with Moran's I annotation.
#'
#' @param obj Seurat object with spatial coordinates
#' @param feature Feature to plot
#' @param pt.size Point size. Default: 2
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 object
#'
#' @examples
#' \dontrun{
#' plot_st_spatial_autocorrelation(seurat_obj, feature = "GENE1")
#' }
#'
#' @export
plot_st_spatial_autocorrelation <- function(obj, feature, pt.size = NULL,
                        save_path = NULL) {

  obj <- .validate_seurat(obj)
  pt_auto <- is.null(pt.size)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2)
  .check_package("spdep", "Autocorrelation visualization")

  coords <- .get_spatial_coords(obj)
  expr_vals <- .extract_feature_vector(.get_expression(obj, features = feature), feature)

  knn_graph <- spdep::knearneigh(.coords_xy_matrix(coords), k = 6)
  weights <- spdep::knn2nb(knn_graph)
  weights <- spdep::nb2listw(weights, style = "W")

  moran_result <- spdep::moran.test(expr_vals, weights)
  moran_i <- moran_result$estimate[1]
  p_val <- moran_result$p.value

  plot_data <- data.frame(
    x = coords[, 1],
    y = coords[, 2],
    expression = expr_vals
  )
  # Normalised expression is non-negative, so a diverging ramp centred on the
  # middle of the range painted every below-average spot "blue" as though it
  # were the opposite of expressed. Sequential ramp, capped at a robust
  # quantile so a few bright spots cannot own the whole scale.
  hi <- stats::quantile(plot_data$expression, 0.99, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) hi <- max(plot_data$expression, na.rm = TRUE)
  # Draw the bright spots last or the zero-expression majority paints over them.
  plot_data <- plot_data[order(plot_data$expression), , drop = FALSE]

  # moran.test() returns p = 0 once the statistic leaves double precision behind;
  # printing "p = 0.00e+00" claims an exact zero that no test can deliver.
  p_txt <- if (p_val < 2.2e-16) "p < 2.2e-16" else sprintf("p = %.2e", p_val)

  leg_in <- 1.2
  cv <- .spatial_canvas(plot_data$x, plot_data$y, legend_in = leg_in)
  if (pt_auto) {
    pt.size <- .auto_pt_size_xy(plot_data$x, plot_data$y,
                                width_in = cv[["width"]] - leg_in - 0.35)
  }
  sub <- .wrap_subtitle(
    sprintf("Moran's I = %.3f, %s; scale capped at %.2f (99th percentile)",
            moran_i, p_txt, hi), cv[["width"]] - 0.3)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$x, y = .data$y,
                                               color = .data$expression)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = 0.9, shape = 16, stroke = 0),
      nrow(plot_data)) +
    ggplot2::scale_colour_gradientn(
      colours = .insitu_ramp(), name = "Expression",
      limits = c(0, hi), oob = scales::squish) +
    ggplot2::guides(colour = .colourbar()) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      title = sprintf("%s in situ", feature),
      subtitle = sub$text,
      x = NULL, y = NULL)

  p <- .save_plot_if_requested(p, save_path, width = cv[["width"]],
                               height = cv[["height"]] + 0.18 * (sub$lines - 1))
  p
}

#' Plot Module-Niche Association
#'
#' Heatmap of module expression across spatial niches.
#'
#' @param obj Seurat object with niche annotations
#' @param eigengenes Module eigengenes from st_wgcna()
#' @param niche_col Metadata column containing niche assignments. Default: "spatial_niche"
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 heatmap
#'
#' @examples
#' \dontrun{
#' plot_st_module_niche(seurat_obj, wgcna_result$eigengenes, "niche")
#' }
#'
#' @export
plot_st_module_niche <- function(obj, eigengenes, niche_col = "spatial_niche",
                        save_path = NULL) {

  obj <- .validate_seurat(obj)
  .check_package("ComplexHeatmap", "Heatmap visualization")

  if (!(niche_col %in% colnames(obj@meta.data))) {
    stop(paste("Column", niche_col, "not found in metadata"))
  }

  eigengenes <- as.matrix(eigengenes)

  # hdWGCNA subsets its eigengene matrix to the cells it actually used, so the
  # row order need not match obj@meta.data. Indexing it with which(niches == x)
  # -- as this did -- then averages the wrong spots. Align on cell names.
  if (!is.null(rownames(eigengenes))) {
    common <- intersect(rownames(eigengenes), colnames(obj))
    if (length(common) == 0L) {
      stop("No cells shared between `eigengenes` and `obj`.", call. = FALSE)
    }
    eigengenes <- eigengenes[common, , drop = FALSE]
    niches <- as.character(obj@meta.data[common, niche_col])
  } else {
    if (nrow(eigengenes) != ncol(obj)) {
      stop("`eigengenes` has no rownames and does not match the number of ",
           "cells in `obj`.", call. = FALSE)
    }
    niches <- as.character(obj@meta.data[[niche_col]])
  }

  # "grey" is WGCNA's bin for genes that joined no module. Its eigengene is the
  # first PC of unstructured noise -- here it ran to |106| while the real
  # modules stayed under 60 -- so keeping it both adds a meaningless row and
  # sets the colour scale for every other one.
  keep_mod <- colnames(eigengenes) != "grey"
  if (any(keep_mod)) eigengenes <- eigengenes[, keep_mod, drop = FALSE]
  if (ncol(eigengenes) == 0L) {
    stop("No non-grey modules to plot.", call. = FALSE)
  }

  ok <- !is.na(niches)
  niche_levels <- .display_levels(obj@meta.data[[niche_col]])
  niche_levels <- niche_levels[niche_levels %in% niches[ok]]
  niche_matrix <- t(vapply(niche_levels, function(nl) {
    colMeans(eigengenes[ok & niches == nl, , drop = FALSE], na.rm = TRUE)
  }, numeric(ncol(eigengenes))))
  # vapply drops to a vector when there is a single module; keep it a matrix.
  niche_matrix <- matrix(niche_matrix, nrow = length(niche_levels),
                         dimnames = list(niche_levels, colnames(eigengenes)))

  # A module eigengene is a PC score in arbitrary units, and the two modules
  # here differ in spread by 7x. The old fixed c(-2, 0, 2) ramp therefore
  # printed the whole matrix white: real between-niche differences of ~0.01
  # were being drawn on a scale built for values of 2. Z-score each module
  # across the niches so a cell reads "high or low for this module relative to
  # the other niches", which is the only comparison the figure supports.
  mat <- t(scale(niche_matrix))
  mat[!is.finite(mat)] <- 0

  # Symmetric limits around 0 on the package RdBu ramp.
  lim <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1
  col_fun <- .chm_div_col(lim)
  gp <- .chm_gp()
  cell <- grid::unit(0.42, "in")

  # Niche colour strip on top (same colours as the niche maps) and the module
  # colour strip on the left, so the heatmap can be read against both.
  niche_cols <- .resolve_spaomni_colors(obj, niche_col)[niche_levels]
  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    Niche = niche_levels, col = list(Niche = niche_cols),
    show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = grid::unit(3, "mm"),
    gp = grid::gpar(col = "white", lwd = 0.6))
  left_ha <- ComplexHeatmap::rowAnnotation(
    Module = rownames(mat),
    col = list(Module = .wgcna_module_colours(rownames(mat))),
    show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = grid::unit(3, "mm"),
    gp = grid::gpar(col = "white", lwd = 0.6))

  hm <- ComplexHeatmap::Heatmap(
    mat,
    name = "Eigengene z",
    width = ncol(mat) * cell,
    height = nrow(mat) * cell,
    cluster_rows = nrow(mat) > 2L,
    row_dend_width = grid::unit(8, "mm"),
    cluster_columns = FALSE,
    col = col_fun,
    top_annotation = top_ha,
    left_annotation = left_ha,
    column_title = "Module activity across spatial niches",
    column_title_gp = gp$title,
    row_title = "Module",
    row_title_gp = gp$axis_title,
    row_names_gp = gp$names,
    column_names_gp = gp$names,
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "white", lwd = 0.6),
    heatmap_legend_param = list(
      title = "Eigengene z\n(across niches)",
      title_gp = gp$legend_title,
      labels_gp = gp$legend_labels,
      legend_height = grid::unit(2.6, "cm")
    )
  )

  # ComplexHeatmap stretches to fill whatever canvas it is given; the tiles
  # have a fixed size and the canvas is measured from the result.
  cv <- .chm_size_in(hm)
  hm <- .save_plot_if_requested(hm, save_path, width = cv[["width"]],
                                height = cv[["height"]])
  hm
}
