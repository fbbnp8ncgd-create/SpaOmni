#' Spatial Proteomics Functional Enrichment Module
#'
#' This module provides functions for enrichment analysis and pathway scoring
#' of protein expression in spatial proteomics data, including GO, KEGG, and
#' Reactome enrichment analyses. All expression access is assay-adaptive.
#'
#' @name sp_enrichment
#' @keywords internal
NULL


# ---------------------------------------------------------------------------
# Internal: organism database resolution
# ---------------------------------------------------------------------------

#' @keywords internal
.get_orgdb <- function(organism_db) {
  if (!is.character(organism_db) || length(organism_db) != 1) {
    stop("'organism_db' must be a single package name, e.g. 'org.Hs.eg.db'.",
         call. = FALSE)
  }
  .check_package(organism_db)
  db <- tryCatch(
    getExportedValue(organism_db, organism_db),
    error = function(e) {
      tryCatch(
        get(organism_db, envir = asNamespace(organism_db)),
        error = function(e2) {
          stop("Could not obtain the OrgDb object from package '", organism_db,
               "': ", conditionMessage(e2), call. = FALSE)
        }
      )
    }
  )
  db
}

#' Antibody / IMC panel name -> HGNC symbol aliases.
#' Keys and values are matched case-insensitively after '.' / '_' -> '-'.
#' @keywords internal
.sp_protein_symbol_aliases <- function() {
  # antibody (or Seurat-sanitised) name -> HGNC SYMBOL
  c(
    "VIM" = "VIM", "VIMENTIN" = "VIM",
    "SMA" = "ACTA2", "ALPHA-SMA" = "ACTA2", "ASMA" = "ACTA2", "ACTA2" = "ACTA2",
    "FOXP3" = "FOXP3",
    "LAG3" = "LAG3",
    "CD4" = "CD4",
    "CD16" = "FCGR3A", "FCGR3A" = "FCGR3A",
    "CD56" = "NCAM1", "NCAM1" = "NCAM1",
    "PD1" = "PDCD1", "PD-1" = "PDCD1", "PDCD1" = "PDCD1",
    "CD31" = "PECAM1", "PECAM1" = "PECAM1",
    "PD-L1" = "CD274", "PDL1" = "CD274", "CD274" = "CD274",
    "EGFR" = "EGFR",
    "KI67" = "MKI67", "KI-67" = "MKI67", "MKI67" = "MKI67",
    "CD209" = "CD209",
    "CD11C" = "ITGAX", "ITGAX" = "ITGAX",
    "CD138" = "SDC1", "SDC1" = "SDC1",
    "CD68" = "CD68",
    "CD8" = "CD8A", "CD8A" = "CD8A", "CD8B" = "CD8B",
    "CD3" = "CD3D", "CD3E" = "CD3E", "CD3D" = "CD3D", "CD3G" = "CD3G",
    "IDO" = "IDO1", "IDO1" = "IDO1",
    "KERATIN17" = "KRT17", "KRT17" = "KRT17", "CK17" = "KRT17",
    "CD63" = "CD63",
    "CD45RO" = "PTPRC", "CD45RA" = "PTPRC", "CD45" = "PTPRC", "PTPRC" = "PTPRC",
    "CD20" = "MS4A1", "MS4A1" = "MS4A1",
    "P53" = "TP53", "TP53" = "TP53",
    "BETA-CATENIN" = "CTNNB1", "BETACATENIN" = "CTNNB1", "CTNNB1" = "CTNNB1",
    "HLA-DR" = "HLA-DRA", "HLADR" = "HLA-DRA", "HLA-DRA" = "HLA-DRA",
    "CD11B" = "ITGAM", "ITGAM" = "ITGAM",
    "PAN-KERATIN" = "KRT8", "PANKERATIN" = "KRT8", "PANCK" = "KRT8",
    "PAN-CYTOKERATIN" = "KRT8", "CK" = "KRT8", "KRT8" = "KRT8",
    "PHOSPHO-S6" = "RPS6", "P-S6" = "RPS6", "PS6" = "RPS6", "RPS6" = "RPS6",
    "MPO" = "MPO",
    "KERATIN6" = "KRT6A", "KRT6" = "KRT6A", "KRT6A" = "KRT6A", "CK6" = "KRT6A",
    "HLA-CLASS-1" = "HLA-A", "HLA-CLASS-I" = "HLA-A", "HLA-A" = "HLA-A",
    "HLA-ABC" = "HLA-A", "MHCI" = "HLA-A",
    "E-CADHERIN" = "CDH1", "ECADHERIN" = "CDH1", "CDH1" = "CDH1",
    "N-CADHERIN" = "CDH2", "CDH2" = "CDH2",
    "HER2" = "ERBB2", "ERBB2" = "ERBB2",
    "CSF-1R" = "CSF1R", "CSF1R" = "CSF1R",
    "B7H3" = "CD276", "B7-H3" = "CD276", "CD276" = "CD276",
    "CD163" = "CD163",
    "CD34" = "CD34",
    "CD14" = "CD14",
    "CD19" = "CD19",
    "CD25" = "IL2RA", "IL2RA" = "IL2RA",
    "GRANZYMEB" = "GZMB", "GZMB" = "GZMB",
    "PERFORTIN" = "PRF1", "PRF1" = "PRF1"
  )
}

#' Normalise antibody names then map to HGNC symbols where possible.
#' Non-gene panel channels (dsDNA, histone PTMs, ...) are dropped.
#' @keywords internal
.sp_proteins_to_symbols <- function(protein_list) {
  raw <- unique(as.character(protein_list))
  raw <- raw[!is.na(raw) & nzchar(raw)]
  if (length(raw) == 0) return(character(0))

  # Seurat / CSV often store Pan-Keratin as Pan.Keratin or Pan_Keratin
  key <- toupper(gsub("[._]", "-", raw))
  key <- gsub("-+", "-", key)
  key <- gsub("^-|-$", "", key)

  drop <- c("DSDNA", "DNA", "H3K9AC", "H3K27ME3", "H3K4ME3", "H3",
            "HISTONE", "EMPTY", "BLANK", "AF", "AUTOFLUORESCENCE")
  keep <- !key %in% drop
  raw <- raw[keep]
  key <- key[keep]
  if (length(raw) == 0) return(character(0))

  aliases <- .sp_protein_symbol_aliases()
  mapped <- aliases[key]
  # fall back to cleaned token itself (CD4, EGFR, ...)
  still <- is.na(mapped)
  mapped[still] <- key[still]
  # strip phospho- prefix leftovers already handled; drop remaining non-symbols
  # that are clearly not gene-like (all digits, etc.)
  mapped <- unname(mapped)
  mapped <- mapped[!is.na(mapped) & nzchar(mapped)]
  unique(mapped)
}

#' @keywords internal
.sp_map_to_entrez <- function(protein_list, organism_db, min_mapped = 5,
                              what = "proteins") {
  if (!is.character(protein_list) || length(protein_list) == 0) {
    stop("'protein_list' must be a non-empty character vector.", call. = FALSE)
  }
  .safe_require("AnnotationDbi", ".sp_map_to_entrez")
  orgdb <- .get_orgdb(organism_db)

  symbols <- .sp_proteins_to_symbols(protein_list)
  if (length(symbols) == 0) {
    stop("None of the ", length(unique(protein_list)), " ", what,
         " could be mapped to gene symbols (after antibody alias lookup).",
         call. = FALSE)
  }

  gene_ids <- suppressMessages(suppressWarnings(
    AnnotationDbi::mapIds(orgdb, keys = symbols,
                          column = "ENTREZID", keytype = "SYMBOL",
                          multiVals = "first")
  ))
  # Retry unresolved tokens via ALIAS (covers CD* / common synonyms)
  unresolved <- symbols[is.na(gene_ids) | !nzchar(as.character(gene_ids))]
  if (length(unresolved) > 0 && "ALIAS" %in% AnnotationDbi::keytypes(orgdb)) {
    alias_ids <- suppressMessages(suppressWarnings(
      AnnotationDbi::mapIds(orgdb, keys = unresolved,
                            column = "ENTREZID", keytype = "ALIAS",
                            multiVals = "first")
    ))
    gene_ids[names(alias_ids)] <- alias_ids
  }
  gene_ids <- as.character(stats::na.omit(gene_ids))
  gene_ids <- unique(gene_ids[nzchar(gene_ids)])

  .msg("Mapped ", length(gene_ids), "/", length(unique(protein_list)),
       " ", what, " to Entrez IDs (", length(symbols), " symbol candidates)")

  if (length(gene_ids) < min_mapped) {
    stop("Only ", length(gene_ids), " of ", length(unique(protein_list)), " ",
         what, " mapped to gene IDs (min_mapped = ", min_mapped, "). ",
         "Spatial proteomics panels are small; check the protein symbols or ",
         "lower min_mapped.", call. = FALSE)
  }
  gene_ids
}


# ============================================================================
# 1. GO ENRICHMENT ANALYSIS
# ============================================================================

#' Gene Ontology Enrichment for Protein Markers
#'
#' Performs GO enrichment analysis on protein markers from spatial proteomics
#' data. Protein symbols are mapped to ENTREZ IDs (via the resolved OrgDb, not
#' \code{get()}), and an optional background/universe is supported.
#'
#' @param protein_list Character vector of protein names/symbols.
#' @param species "human" or "mouse". Default: "human".
#' @param ont "BP", "CC", "MF" or "ALL". Default: "BP".
#' @param organism_db Organism database package. Auto-selected if NULL.
#' @param pvalueCutoff P-value cutoff. Default: 0.05.
#' @param pAdjustMethod P-value adjustment method. Default: "BH".
#' @param universe Character vector of ENTREZ IDs for the background, or NULL.
#' @param background_proteins Character vector of background protein symbols
#'   (mapped to ENTREZ and used as \code{universe}); ignored if \code{universe}
#'   is supplied.
#' @param min_mapped Minimum number of mapped genes required. Default: 5.
#'
#' @return A clusterProfiler enrichResult object, or NULL if none are significant.
#'
#' @examples
#' \dontrun{
#' go <- sp_enrichment_go(c("TP53", "EGFR", "MYC", "BRCA1", "ESR1"))
#' }
#'
#' @export
sp_enrichment_go <- function(protein_list,
                             species = c("human", "mouse"),
                             ont = c("BP", "CC", "MF", "ALL"),
                             organism_db = NULL,
                             pvalueCutoff = 0.05,
                             pAdjustMethod = "BH",
                             universe = NULL,
                             background_proteins = NULL,
                             min_mapped = 5) {
  species <- match.arg(species)
  ont <- match.arg(ont)
  .check_package("clusterProfiler")

  if (is.null(organism_db)) {
    organism_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  }

  gene_ids <- .sp_map_to_entrez(protein_list, organism_db, min_mapped)
  if (is.null(universe) && !is.null(background_proteins)) {
    universe <- .sp_map_to_entrez(background_proteins, organism_db,
                                  min_mapped = 1, what = "background proteins")
  }
  .msg("GO enrichment (", ont, ") on ", length(gene_ids), " mapped genes")

  enrich_result <- clusterProfiler::enrichGO(
    gene = gene_ids, OrgDb = .get_orgdb(organism_db), ont = ont,
    pvalueCutoff = pvalueCutoff, pAdjustMethod = pAdjustMethod,
    universe = universe, readable = TRUE
  )

  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    .msg("No significant GO terms found")
    return(NULL)
  }
  .msg("Found ", nrow(as.data.frame(enrich_result)), " significant GO terms")
  enrich_result
}


# ============================================================================
# 2. KEGG ENRICHMENT ANALYSIS
# ============================================================================

#' KEGG Pathway Enrichment for Proteins
#'
#' @param protein_list Character vector of protein names/symbols.
#' @param species "human" or "mouse". Default: "human".
#' @param organism_db Organism database package. Auto-selected if NULL.
#' @param pvalueCutoff P-value cutoff. Default: 0.05.
#' @param pAdjustMethod P-value adjustment method. Default: "BH".
#' @param universe Character vector of ENTREZ IDs for the background, or NULL.
#' @param background_proteins Background protein symbols (mapped to ENTREZ).
#' @param min_mapped Minimum number of mapped genes required. Default: 5.
#'
#' @return A clusterProfiler enrichResult object, or NULL if none are significant.
#'
#' @examples
#' \dontrun{
#' kegg <- sp_enrichment_kegg(c("TP53", "EGFR", "MYC", "BRCA1", "ESR1"))
#' }
#'
#' @export
sp_enrichment_kegg <- function(protein_list,
                               species = c("human", "mouse"),
                               organism_db = NULL,
                               pvalueCutoff = 0.05,
                               pAdjustMethod = "BH",
                               universe = NULL,
                               background_proteins = NULL,
                               min_mapped = 5) {
  species <- match.arg(species)
  .check_package("clusterProfiler")

  if (is.null(organism_db)) {
    organism_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  }

  gene_ids <- .sp_map_to_entrez(protein_list, organism_db, min_mapped)
  if (is.null(universe) && !is.null(background_proteins)) {
    universe <- .sp_map_to_entrez(background_proteins, organism_db,
                                  min_mapped = 1, what = "background proteins")
  }

  organism_code <- if (species == "human") "hsa" else "mmu"
  .msg("KEGG enrichment on ", length(gene_ids), " mapped genes")

  # The pathway annotation is fetched from rest.kegg.jp on every call, so a
  # dropped connection has to be distinguished from an empty result.
  enrich_result <- .retry_kegg_download(
    clusterProfiler::enrichKEGG(
      gene = gene_ids, organism = organism_code, pvalueCutoff = pvalueCutoff,
      pAdjustMethod = pAdjustMethod, universe = universe
    )
  )

  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    .msg("No significant KEGG pathways found")
    return(NULL)
  }
  # enrichKEGG() tags its result with keytype "kegg", which setReadable()'s
  # keyType = "auto" cannot resolve ("keytype is not supported..."). The IDs
  # are Entrez, so name the keytype explicitly -- and treat a failed
  # prettification as cosmetic rather than discarding the enrichment.
  enrich_result <- tryCatch(
    clusterProfiler::setReadable(enrich_result, organism_db,
                                 keyType = "ENTREZID"),
    error = function(e) {
      warning("Could not translate KEGG gene IDs to symbols: ",
              conditionMessage(e), call. = FALSE)
      enrich_result
    }
  )
  .msg("Found ", nrow(as.data.frame(enrich_result)),
       " significant KEGG pathways")
  enrich_result
}


# ============================================================================
# 3. REACTOME ENRICHMENT ANALYSIS
# ============================================================================

#' Reactome Pathway Enrichment for Proteins
#'
#' @param protein_list Character vector of protein names/symbols.
#' @param species "human" or "mouse". Default: "human".
#' @param organism_db Organism database package. Auto-selected if NULL.
#' @param pvalueCutoff P-value cutoff. Default: 0.05.
#' @param pAdjustMethod P-value adjustment method. Default: "BH".
#' @param universe Character vector of ENTREZ IDs for the background, or NULL.
#' @param background_proteins Background protein symbols (mapped to ENTREZ).
#' @param min_mapped Minimum number of mapped genes required. Default: 5.
#'
#' @return A ReactomePA enrichResult object, or NULL if none are significant.
#'
#' @examples
#' \dontrun{
#' reactome <- sp_enrichment_reactome(c("TP53", "EGFR", "MYC", "BRCA1", "ESR1"))
#' }
#'
#' @export
sp_enrichment_reactome <- function(protein_list,
                                   species = c("human", "mouse"),
                                   organism_db = NULL,
                                   pvalueCutoff = 0.05,
                                   pAdjustMethod = "BH",
                                   universe = NULL,
                                   background_proteins = NULL,
                                   min_mapped = 5) {
  species <- match.arg(species)
  .check_package("ReactomePA")

  if (is.null(organism_db)) {
    organism_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  }

  gene_ids <- .sp_map_to_entrez(protein_list, organism_db, min_mapped)
  if (is.null(universe) && !is.null(background_proteins)) {
    universe <- .sp_map_to_entrez(background_proteins, organism_db,
                                  min_mapped = 1, what = "background proteins")
  }
  .msg("Reactome enrichment on ", length(gene_ids), " mapped genes")

  enrich_result <- ReactomePA::enrichPathway(
    gene = gene_ids, organism = if (species == "human") "human" else "mouse",
    pvalueCutoff = pvalueCutoff, pAdjustMethod = pAdjustMethod,
    universe = universe, readable = TRUE
  )

  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    .msg("No significant Reactome pathways found")
    return(NULL)
  }
  .msg("Found ", nrow(as.data.frame(enrich_result)),
       " significant Reactome pathways")
  enrich_result
}


# ============================================================================
# 4. PATHWAY SCORING FROM PROTEIN EXPRESSION
# ============================================================================

#' Calculate Pathway Scores from Protein Expression
#'
#' Computes pathway activity scores from protein expression. Because spatial
#' proteomics panels are small and targeted, you should supply
#' \code{gene_sets} tailored to your panel; a generic fallback is used with a
#' warning if none are provided. For every gene set, the proteins found/missing
#' in the assay are recorded (see the returned object's \code{"found"} /
#' \code{"missing"} attributes).
#'
#' @param obj A Seurat object with a spatial proteomics assay.
#' @param gene_sets Named list of protein/gene vectors. Strongly recommended.
#' @param assay Character or NULL. Assay to use. If NULL, the default assay.
#' @param method "mean" (default) or "zscore".
#' @param add_to_metadata Logical. If TRUE, scores are written to
#'   \code{obj@meta.data} (columns \code{pathway_<name>}) and the Seurat object
#'   is returned; if FALSE (default), a cells x pathways matrix is returned.
#'
#' @return A cells x pathways matrix (with \code{found}/\code{missing}
#'   attributes) or, when \code{add_to_metadata = TRUE}, the Seurat object.
#'
#' @examples
#' \dontrun{
#' pathways <- list(immune = c("CD4", "CD8A"), prolif = c("MKI67", "PCNA"))
#' scores <- sp_pathway_score(obj, gene_sets = pathways, method = "zscore")
#' }
#'
#' @export
sp_pathway_score <- function(obj, gene_sets = NULL, assay = NULL,
                             method = c("mean", "zscore"),
                             add_to_metadata = FALSE) {
  method <- match.arg(method)
  .validate_seurat(obj)
  assay <- .resolve_sp_assay(obj, assay)

  expr_mat <- .get_sp_expression(obj, assay = assay)

  if (is.null(gene_sets)) {
    warning("No 'gene_sets' supplied; using a generic fallback panel. For ",
            "meaningful results provide gene sets tailored to your protein ",
            "panel.", call. = FALSE)
    gene_sets <- .get_default_hallmark_pathways()
  }
  if (!is.list(gene_sets) || length(gene_sets) == 0) {
    stop("'gene_sets' must be a non-empty named list of character vectors.",
         call. = FALSE)
  }

  pathway_names <- names(gene_sets)
  if (is.null(pathway_names)) {
    pathway_names <- paste0("Pathway_", seq_along(gene_sets))
  }

  scores <- matrix(NA_real_, nrow = ncol(expr_mat), ncol = length(gene_sets),
                   dimnames = list(colnames(expr_mat), pathway_names))
  found_list <- vector("list", length(gene_sets))
  missing_list <- vector("list", length(gene_sets))
  names(found_list) <- names(missing_list) <- pathway_names

  for (i in seq_along(gene_sets)) {
    genes <- gene_sets[[i]]
    found <- intersect(genes, rownames(expr_mat))
    missing <- setdiff(genes, rownames(expr_mat))
    found_list[[i]] <- found
    missing_list[[i]] <- missing

    if (length(found) == 0) {
      warning("No proteins found for pathway '", pathway_names[i], "'.",
              call. = FALSE)
      next
    }
    if (length(missing) > 0) {
      .msg("Pathway '", pathway_names[i], "': ", length(found), "/",
           length(genes), " proteins found")
    }

    pathway_expr <- as.matrix(expr_mat[found, , drop = FALSE])
    scores[, i] <- if (method == "mean") {
      colMeans(pathway_expr, na.rm = TRUE)
    } else {
      # scale() z-scores each feature down the columns of the transposed
      # (cells x features) matrix, so the per-cell score is the row mean.
      # Averaging the columns instead returns one value per feature, which is
      # zero by construction and only fails loudly when the feature count does
      # not divide the cell count.
      z <- scale(t(pathway_expr))
      # A feature that is constant across cells has zero standard deviation and
      # scales to NaN; it carries no information rather than an unknown amount,
      # so it is dropped from the average instead of poisoning it.
      z[!is.finite(z)] <- NA_real_
      s <- rowMeans(z, na.rm = TRUE)
      s[!is.finite(s)] <- 0
      s
    }
  }

  # Pathways with no matching protein produce an all-NA column. Returning
  # those makes every downstream summary (variance ranking, row scaling,
  # heatmaps) operate on empty rows; drop them here instead.
  scored <- vapply(seq_along(gene_sets), function(i) length(found_list[[i]]) > 0L,
                   logical(1))
  if (!any(scored)) {
    stop("None of the ", length(gene_sets), " gene sets share a single ",
         "feature with assay '", assay, "'. Supply `gene_sets` matching the ",
         "protein panel.", call. = FALSE)
  }
  if (!all(scored)) {
    .msg("warn", "Dropping ", sum(!scored), " pathway(s) with no matching ",
         "protein: ", paste(pathway_names[!scored], collapse = ", "))
  }
  scores <- scores[, scored, drop = FALSE]

  attr(scores, "found") <- found_list[scored]
  attr(scores, "missing") <- missing_list[scored]
  attr(scores, "dropped") <- pathway_names[!scored]
  .msg("Calculated ", ncol(scores), " pathway scores for ", ncol(expr_mat),
       " cells (assay = ", assay, ")")

  if (add_to_metadata) {
    kept <- colnames(scores)
    cols <- paste0("pathway_", kept)
    for (j in seq_along(kept)) {
      obj@meta.data[[cols[j]]] <- scores[colnames(obj), j]
    }
    return(obj)
  }
  scores
}


# ============================================================================
# 5. PLOT ENRICHMENT RESULTS - BARPLOT
# ============================================================================

#' Plot Enrichment Results as Bar Plot
#'
#' @param enrich_result An enrichResult object.
#' @param top_n Number of top terms to display. Default: 15.
#' @param color_by Column holding the significance statistic. It sets both the
#'   bar length (as \eqn{-\log_{10}p}) and which terms are kept. Default:
#'   "p.adjust".
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_sp_enrichment_barplot(go, top_n = 12)
#' }
#'
#' @export
plot_sp_enrichment_barplot <- function(enrich_result, top_n = 15,
                                       color_by = "p.adjust", save_path = NULL) {
  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    stop("'enrich_result' is empty; nothing to plot.", call. = FALSE)
  }
  .safe_require("ggplot2", "plot_sp_enrichment_barplot")

  enrich_df <- as.data.frame(enrich_result)
  # Sort before truncating. The previous order was head-then-sort, which relies
  # on the enrichResult already arriving p-sorted; when it does not, the plot
  # silently shows an arbitrary 15 terms and labels them "top".
  enrich_df <- enrich_df[order(enrich_df[[color_by]]), , drop = FALSE]
  enrich_df <- utils::head(enrich_df, top_n)
  sig <- .enrich_significance(enrich_df, color_by)
  enrich_df$log10_pval <- sig$values
  # A discrete y axis draws its first level at the bottom, so the levels have to
  # run least- to most-significant for the strongest term to land at the top.
  wrapped <- .wrap_axis_labels(enrich_df$Description, width = 42, max_lines = 2)
  enrich_df$Description <- factor(wrapped, levels = rev(wrapped))

  p <- ggplot2::ggplot(enrich_df, ggplot2::aes(x = .data$log10_pval,
                                               y = .data$Description)) +
    # Filling by the same p-value the bar length already encodes spends a legend
    # on a variable the reader can measure off the x axis, and the legend came
    # out in seven-digit scientific notation. Gene count is the other number
    # readers of an enrichment bar chart want, and it is not otherwise shown.
    ggplot2::geom_bar(ggplot2::aes(fill = .data$Count), stat = "identity",
                      width = 0.8,
                      alpha = 0.9, color = "black", linewidth = 0.3) +
    scale_fill_spaomni_c(low = "#FDDBC7", mid = "#EF8A62", high = "#B2182B",
                         breaks = .integer_breaks()) +
    theme_spaomni() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9),
                   legend.position = "right") +
    ggplot2::labs(x = sig$label, y = NULL,
                  fill = "Gene count",
                  title = .enrich_title(enrich_result))

  p <- .save_plot_if_requested(p, save_path,
                          height = .discrete_axis_height(nrow(enrich_df)))
  p
}


# ============================================================================
# 7. PLOT PATHWAY SCORES ON SPATIAL MAP
# ============================================================================

#' Plot Pathway Scores on Spatial Map
#'
#' @param obj A Seurat object with spatial coordinates.
#' @param pathway_score_col Metadata column containing pathway scores.
#' @param pt.size Point size. Default: 1.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' obj <- sp_pathway_score(obj, gene_sets = pathways, add_to_metadata = TRUE)
#' plot_sp_pathway_spatial(obj, "pathway_immune")
#' }
#'
#' @export
plot_sp_pathway_spatial <- function(obj, pathway_score_col, pt.size = NULL,
                                    save_path = NULL) {
  .validate_seurat(obj)
  .validate_sp_coords(obj)
  .safe_require("ggplot2", "plot_sp_pathway_spatial")
  .validate_meta_col(obj, pathway_score_col, "pathway_score_col")

  # The old body drew its own scatter: a diverging ramp on a score that never
  # goes negative, a point size taken from the cell count alone, "x"/"y" on the
  # axes and the raw column name in both the title and the colour bar. The
  # shared helper does all four correctly.
  label <- .pretty_gene_set(sub("^pathway_", "", pathway_score_col))
  .plot_xy_continuous_st_style(
    obj = obj,
    value = obj@meta.data[[pathway_score_col]],
    title = sprintf("%s pathway activity in situ", label),
    pt.size = pt.size,
    alpha = 0.8,
    color_label = "Score",
    save_path = save_path
  )
}


# ============================================================================
# 8. PLOT PATHWAY SCORES HEATMAP
# ============================================================================

#' Heatmap of Pathway Scores
#'
#' @param pathway_scores Matrix of pathway scores (cells x pathways).
#' @param group_by Character vector of group assignments (length = nrow).
#' @param top_n Number of top pathways to display. Default: 15.
#' @param scale "row", "column" or "none". Default: "row".
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_sp_pathway_heatmap(scores, group_by = obj$seurat_clusters, top_n = 12)
#' }
#'
#' @export
plot_sp_pathway_heatmap <- function(pathway_scores, group_by, top_n = 15,
                                    scale = "row", save_path = NULL) {
  .safe_require("ggplot2", "plot_sp_pathway_heatmap")
  .safe_require("tidyr", "plot_sp_pathway_heatmap")

  if (!is.matrix(pathway_scores)) {
    stop("'pathway_scores' must be a matrix (cells x pathways).", call. = FALSE)
  }
  if (length(group_by) != nrow(pathway_scores)) {
    stop("'group_by' length must equal the number of cells in pathway_scores.",
         call. = FALSE)
  }

  unique_groups <- .plot_level_order(group_by)
  agg_scores <- matrix(NA_real_, nrow = ncol(pathway_scores),
                       ncol = length(unique_groups),
                       dimnames = list(colnames(pathway_scores), unique_groups))
  for (g in unique_groups) {
    mask <- as.character(group_by) == g
    if (any(mask)) {
      agg_scores[, g] <- colMeans(pathway_scores[mask, , drop = FALSE],
                                  na.rm = TRUE)
    }
  }

  # sort() drops NA by default, so a pathway that is constant or unscored
  # shortens the ranking and seq_len(top_n) then indexes past its end --
  # "subscript out of bounds". Rank only the pathways that actually vary.
  pathway_vars <- apply(agg_scores, 1, stats::var, na.rm = TRUE)
  informative <- names(pathway_vars)[is.finite(pathway_vars) & pathway_vars > 0]
  if (length(informative) == 0L) {
    stop("Every pathway has the same score in all groups; nothing to plot.",
         call. = FALSE)
  }
  if (length(informative) < nrow(agg_scores)) {
    .msg("warn", "Dropping ", nrow(agg_scores) - length(informative),
         " pathway(s) with no variation across groups")
  }
  ranked <- sort(pathway_vars[informative], decreasing = TRUE)
  top_pathways <- names(ranked)[seq_len(min(top_n, length(ranked)))]
  agg_scores <- agg_scores[top_pathways, , drop = FALSE]

  if (scale == "row") {
    agg_scores <- t(scale(t(agg_scores)))
  } else if (scale == "column") {
    agg_scores <- scale(agg_scores)
  }
  agg_scores[is.na(agg_scores)] <- 0

  agg_df <- as.data.frame(agg_scores, check.names = FALSE)
  agg_df <- tibble::rownames_to_column(agg_df, "Pathway")
  heatmap_df <- tidyr::pivot_longer(
    agg_df,
    cols = tidyselect::all_of(colnames(agg_scores)),
    names_to = "Group", values_to = "Score"
  )

  p <- ggplot2::ggplot(heatmap_df, ggplot2::aes(x = .data$Group, y = .data$Pathway,
                                                fill = .data$Score)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_spaomni_c() +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   axis.text.y = ggplot2::element_text(size = 9)) +
    ggplot2::labs(
      title = "Pathway activity across groups",
      subtitle = sprintf(
        "%d %s, %s%s",
        nrow(agg_scores), .plural("pathway", nrow(agg_scores)),
        .count_label(length(unique_groups), "group"),
        switch(scale, row = "; z-scored within each pathway",
               column = "; z-scored within each group", "")),
      # Every tick on either axis is already a group name or a pathway name;
      # axis titles would only repeat them.
      x = NULL, y = NULL,
      fill = if (scale == "none") "Mean score" else "Score\n(z-score)"
    )

  # Default 7x5 inches squashed a 20-pathway matrix into unreadable rows; size
  # the canvas to the matrix instead.
  p <- .save_plot_if_requested(p, save_path,
    width  = max(6, 0.42 * length(unique_groups) + 4.5),
    height = max(4.5, 0.28 * nrow(agg_scores) + 2)
  )
  p
}


# ============================================================================
# 9. PLOT PATHWAY SCORES VIOLIN
# ============================================================================

#' Violin Plots of Pathway Scores
#'
#' @param obj A Seurat object with pathway scores in metadata.
#' @param pathway_scores Matrix of pathway scores, or metadata column names.
#' @param group_by Metadata column for grouping. Default: "seurat_clusters".
#' @param top_n Number of top pathways to display. Default: 6.
#' @param save_path Character or NULL. File path to save the plot.
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_sp_pathway_violin(obj, c("pathway_immune", "pathway_prolif"))
#' }
#'
#' @export
plot_sp_pathway_violin <- function(obj, pathway_scores,
                                   group_by = "seurat_clusters", top_n = 6,
                                   save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", "plot_sp_pathway_violin")
  .safe_require("tidyr", "plot_sp_pathway_violin")
  .validate_meta_col(obj, group_by, "group_by")

  resolved <- .pathway_score_columns(obj, pathway_scores, top_n = top_n)
  obj <- resolved$obj

  plot_data <- obj@meta.data[, c(group_by, resolved$cols), drop = FALSE]
  plot_df <- tidyr::pivot_longer(
    plot_data,
    cols = tidyselect::all_of(resolved$cols),
    names_to = "Pathway", values_to = "Score"
  )
  # The scores are held under internal column names so that a pathway cannot
  # collide with an existing metadata column; the facets show the real names,
  # set as prose -- "pathway_B_cell" is a variable name, not a pathway.
  facet_lab <- .pretty_gene_set(sub("^pathway[._]", "", resolved$labels))
  plot_df$Pathway <- factor(
    facet_lab[match(plot_df$Pathway, resolved$cols)],
    levels = facet_lab)

  grp_lv <- .plot_level_order(plot_df[[group_by]])
  plot_df[[group_by]] <- factor(as.character(plot_df[[group_by]]),
                                levels = grp_lv)
  plot_df <- plot_df[!is.na(plot_df[[group_by]]), , drop = FALSE]

  n_path <- length(facet_lab)
  ncol_facet <- min(n_path, 3L)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[group_by]],
                                             y = .data$Score,
                                             fill = .data[[group_by]])) +
    # scale = "width": with unequal group sizes the default area scaling turns
    # the rarest cell type into a sliver, which says how many cells there are
    # rather than how they score.
    ggplot2::geom_violin(scale = "width", width = 0.85, alpha = 0.85,
                         linewidth = 0.2, colour = "grey30", trim = TRUE) +
    ggplot2::stat_summary(fun = stats::median, geom = "point", size = 0.9,
                          colour = "grey15") +
    ggplot2::facet_wrap(~Pathway, scales = "free_y", ncol = ncol_facet) +
    scale_fill_spaomni(guide = "none") +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   strip.text = ggplot2::element_text(size = 9),
                   panel.grid.major.x = ggplot2::element_blank()) +
    ggplot2::labs(
      title = sprintf("Pathway activity by %s",
                      .lower_first(.pretty_label(group_by))),
      subtitle = sprintf(
        "%s in %d %s; violins scaled to equal width, dot is the median",
        .count_label(nrow(obj@meta.data), .obs_unit(obj)),
        length(grp_lv), .plural("group", length(grp_lv))),
      x = .pretty_label(group_by), y = "Pathway score")

  p <- .save_plot_if_requested(p, save_path,
    width = max(7, (0.24 * length(grp_lv) + 1.7) * ncol_facet + 0.8),
    height = max(4.2, 2.2 * ceiling(n_path / ncol_facet) + 1.4))
  p
}


# ============================================================================
# INTERNAL HELPER FUNCTIONS
# ============================================================================

#' Get Default (Generic) Fallback Pathways
#'
#' @keywords internal
#' @return List of generic fallback gene sets.
.get_default_hallmark_pathways <- function() {
  list(
    "immune_response" = c("CD4", "CD8A", "CD45", "IL7R", "GZMA"),
    "cell_cycle" = c("MKI67", "PCNA", "CCNB1", "CDK1"),
    "apoptosis" = c("BAX", "BAK1", "BID", "CASP3"),
    "angiogenesis" = c("VEGFA", "VEGFR2", "ANG1", "TEK"),
    "proliferation" = c("MKI67", "TP53", "RB1", "MYC"),
    "dna_repair" = c("BRCA1", "BRCA2", "MLH1", "MSH2"),
    "metabolism" = c("LDHA", "GLUT1", "HIF1A", "PKM")
  )
}
