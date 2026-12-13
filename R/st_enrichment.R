#' Resolve the gene-symbol column of a differential-expression table
#'
#' Seurat's FindAllMarkers() puts p_val first and the symbols last, so falling
#' back to the first column fed p-values to bitr() and every lookup failed with
#' "None of the keys entered are valid keys for 'SYMBOL'". Look for the columns
#' that actually carry symbols instead, and refuse clearly when none does.
#' @keywords internal
.deg_gene_symbols <- function(deg_df) {
  cands <- c("gene", "gene_name", "gene_symbol", "symbol", "SYMBOL",
             "feature", "features")
  hit <- intersect(cands, colnames(deg_df))
  col <- if (length(hit) > 0L) hit[1] else NULL

  if (is.null(col)) {
    # No conventional name: take the first non-numeric column that is not a
    # grouping label.
    is_chr <- vapply(deg_df, function(x) is.character(x) || is.factor(x),
                     logical(1))
    is_chr[colnames(deg_df) %in% c("cluster", "group", "celltype", "niche",
                                   "domain")] <- FALSE
    if (any(is_chr)) col <- colnames(deg_df)[which(is_chr)[1]]
  }
  if (is.null(col) && !is.null(rownames(deg_df)) &&
      !all(grepl("^[0-9]+$", rownames(deg_df)))) {
    return(unique(rownames(deg_df)))
  }
  if (is.null(col)) {
    stop("No gene-symbol column found in deg_df. Provide one named 'gene', ",
         "'gene_name' or 'symbol'; the columns present are: ",
         paste(colnames(deg_df), collapse = ", "), call. = FALSE)
  }

  genes <- unique(as.character(deg_df[[col]]))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0L) {
    stop("Column '", col, "' of deg_df holds no usable gene symbol.",
         call. = FALSE)
  }
  genes
}

#' Translate a background gene universe into Entrez ids
#'
#' Over-representation tests compare the hit list against a background. The
#' clusterProfiler default background is every annotated gene in the genome,
#' which is wrong for a targeted assay (a Xenium panel, a CosMx panel, a
#' custom probe set): genes that were never measured cannot be hits, so every
#' panel-themed term looks enriched. Pass the measured feature set as
#' `universe` to test against what the assay could actually have detected.
#'
#' Returns NULL for NULL input, so callers keep the package default when no
#' universe is supplied.
#' @keywords internal
.enrich_universe_entrez <- function(universe, org_db) {
  if (is.null(universe)) return(NULL)

  universe <- unique(as.character(universe))
  universe <- universe[!is.na(universe) & nzchar(universe)]
  if (length(universe) == 0L) {
    .msg("warn", "universe is empty after cleaning; using the default background")
    return(NULL)
  }

  # Already Entrez ids? Then no mapping is needed.
  if (all(grepl("^[0-9]+$", universe))) return(universe)

  mapped <- suppressWarnings(suppressMessages(tryCatch(
    clusterProfiler::bitr(universe, fromType = "SYMBOL",
                          toType = "ENTREZID", OrgDb = org_db),
    error = function(e) NULL
  )))
  if (is.null(mapped) || nrow(mapped) == 0L) {
    .msg("warn", "No gene in `universe` mapped to an Entrez id; ",
         "using the default background")
    return(NULL)
  }

  .msg(sprintf("Using a custom background of %d genes (%d of %d symbols mapped)",
               length(unique(mapped$ENTREZID)), nrow(mapped), length(universe)))
  unique(mapped$ENTREZID)
}

#' Gene Ontology Enrichment Analysis
#'
#' Performs Gene Ontology enrichment analysis on differentially expressed genes
#' using clusterProfiler::enrichGO.
#'
#' @param deg_df Data frame with gene identifiers (gene_id, gene_name columns)
#' @param species Species for analysis, "human" or "mouse"
#' @param ont Ontology to use: "BP" (biological process), "CC" (cellular component),
#'   "MF" (molecular function), or "ALL"
#' @param pvalue_cutoff P-value cutoff for enrichment results (default: 0.05)
#' @param qvalue_cutoff Q-value cutoff for enrichment results (default: 0.2)
#' @param universe Optional character vector of background gene symbols (or
#'   Entrez ids). Use the measured feature set when the data come from a
#'   targeted panel; the genome-wide clusterProfiler default is only
#'   appropriate for whole-transcriptome assays. NULL (default) keeps the
#'   clusterProfiler default.
#'
#' @return enrichResult object from clusterProfiler with enrichment statistics
#' @export
#'
#' @examples
#' \dontrun{
#' # Create sample DEG data frame
#' deg_df <- data.frame(
#'   gene_name = c("ACTB", "GAPDH", "TP53", "BRCA1"),
#'   log2fc = c(2.5, 1.8, -1.2, 3.1)
#' )
#' # Perform GO enrichment
#' go_result <- st_enrichment_go(deg_df, species = "human", ont = "BP")
#'
#' # Targeted panel: restrict the background to the measured genes
#' go_panel <- st_enrichment_go(deg_df, species = "human", ont = "BP",
#'                              universe = rownames(obj))
#' }
#'
st_enrichment_go <- function(
    deg_df,
    species = c("human", "mouse"),
    ont = c("BP", "CC", "MF", "ALL"),
    pvalue_cutoff = 0.05,
    qvalue_cutoff = 0.2,
    universe = NULL) {

  species <- match.arg(species)
  ont <- match.arg(ont)

  .check_package("clusterProfiler")
  .check_package("org.Hs.eg.db")

  .msg("Performing GO enrichment analysis...")

  # Validate input
  if (!is.data.frame(deg_df)) {
    stop("deg_df must be a data frame", call. = FALSE)
  }

  # Get gene identifiers
  genes <- .deg_gene_symbols(deg_df)

  # Convert to Entrez IDs
  org_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  gene_ids <- clusterProfiler::bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  if (nrow(gene_ids) == 0) {
    .msg("warn", "No valid genes found for enrichment")
    return(NULL)
  }

  entrez_genes <- gene_ids$ENTREZID
  universe_entrez <- .enrich_universe_entrez(universe, org_db)

  # Perform GO enrichment
  go_result <- clusterProfiler::enrichGO(
    gene = entrez_genes,
    universe = universe_entrez,
    OrgDb = org_db,
    ont = ont,
    pvalueCutoff = pvalue_cutoff,
    qvalueCutoff = qvalue_cutoff,
    readable = TRUE
  )

  if (is.null(go_result) || nrow(go_result) == 0) {
    .msg("warn", "No significant GO terms found")
    return(NULL)
  }

  .msg(sprintf("Found %d significant GO terms", nrow(go_result)))

  return(go_result)
}


#' KEGG Pathway Enrichment Analysis
#'
#' Performs KEGG pathway enrichment analysis on differentially expressed genes
#' using clusterProfiler::enrichKEGG.
#'
#' @param deg_df Data frame with gene identifiers (gene_id, gene_name columns)
#' @param species Species for analysis: "human" or "mouse"
#' @param pvalue_cutoff P-value cutoff for enrichment results (default: 0.05)
#' @param universe Optional character vector of background gene symbols (or
#'   Entrez ids), e.g. the measured features of a targeted panel. NULL
#'   (default) keeps the genome-wide clusterProfiler background.
#'
#' @return enrichResult object from clusterProfiler with KEGG pathway statistics
#' @export
#'
#' @examples
#' \dontrun{
#' deg_df <- data.frame(
#'   gene_name = c("ACTB", "GAPDH", "TP53", "BRCA1"),
#'   log2fc = c(2.5, 1.8, -1.2, 3.1)
#' )
#' kegg_result <- st_enrichment_kegg(deg_df, species = "human")
#' }
#'
st_enrichment_kegg <- function(
    deg_df,
    species = c("human", "mouse"),
    pvalue_cutoff = 0.05,
    universe = NULL) {

  species <- match.arg(species)

  .check_package("clusterProfiler")

  .msg("Performing KEGG enrichment analysis...")

  # Validate input
  if (!is.data.frame(deg_df)) {
    stop("deg_df must be a data frame", call. = FALSE)
  }

  # Get gene identifiers
  genes <- .deg_gene_symbols(deg_df)

  # Convert to Entrez IDs
  org_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  gene_ids <- clusterProfiler::bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  if (nrow(gene_ids) == 0) {
    .msg("warn", "No valid genes found for enrichment")
    return(NULL)
  }

  entrez_genes <- gene_ids$ENTREZID
  universe_entrez <- .enrich_universe_entrez(universe, org_db)
  organism <- if (species == "human") "hsa" else "mmu"

  # Perform KEGG enrichment. enrichKEGG() downloads its pathway annotation at
  # call time, so a flaky connection aborts the whole enrichment step with an
  # error that mentions only "connection".
  kegg_result <- .retry_kegg_download(
    clusterProfiler::enrichKEGG(
      gene = entrez_genes,
      universe = universe_entrez,
      organism = organism,
      pvalueCutoff = pvalue_cutoff
    )
  )

  if (is.null(kegg_result) || nrow(kegg_result) == 0) {
    .msg("warn", "No significant KEGG pathways found")
    return(NULL)
  }

  # enrichKEGG() has no `readable` argument (unlike enrichGO), so passing one
  # aborted the call. Map the Entrez IDs back to symbols afterwards instead, so
  # the geneID column is still human-readable in the output tables.
  kegg_result <- clusterProfiler::setReadable(kegg_result, OrgDb = org_db,
                                              keyType = "ENTREZID")

  .msg(sprintf("Found %d significant KEGG pathways", nrow(kegg_result)))

  return(kegg_result)
}


#' Reactome Pathway Enrichment Analysis
#'
#' Performs Reactome pathway enrichment analysis using ReactomePA package.
#'
#' @param deg_df Data frame with gene identifiers (gene_id, gene_name columns)
#' @param species Species for analysis: "human" or "mouse"
#' @param pvalue_cutoff P-value cutoff for enrichment results (default: 0.05)
#' @param universe Optional character vector of background gene symbols (or
#'   Entrez ids), e.g. the measured features of a targeted panel. NULL
#'   (default) keeps the genome-wide ReactomePA background.
#'
#' @return enrichResult object with Reactome pathway statistics
#' @export
#'
#' @examples
#' \dontrun{
#' deg_df <- data.frame(
#'   gene_name = c("ACTB", "GAPDH", "TP53", "BRCA1"),
#'   log2fc = c(2.5, 1.8, -1.2, 3.1)
#' )
#' reactome_result <- st_enrichment_reactome(deg_df, species = "human")
#' }
#'
st_enrichment_reactome <- function(
    deg_df,
    species = c("human", "mouse"),
    pvalue_cutoff = 0.05,
    universe = NULL) {

  species <- match.arg(species)

  .check_package("ReactomePA")

  .msg("Performing Reactome pathway enrichment analysis...")

  # Validate input
  if (!is.data.frame(deg_df)) {
    stop("deg_df must be a data frame", call. = FALSE)
  }

  # Get gene identifiers
  genes <- .deg_gene_symbols(deg_df)

  # Convert to Entrez IDs
  org_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  gene_ids <- clusterProfiler::bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  if (nrow(gene_ids) == 0) {
    .msg("warn", "No valid genes found for enrichment")
    return(NULL)
  }

  entrez_genes <- gene_ids$ENTREZID
  universe_entrez <- .enrich_universe_entrez(universe, org_db)
  organism <- if (species == "human") "human" else "mouse"

  # Perform Reactome enrichment
  reactome_result <- ReactomePA::enrichPathway(
    gene = entrez_genes,
    universe = universe_entrez,
    organism = organism,
    pvalueCutoff = pvalue_cutoff,
    readable = TRUE
  )

  if (is.null(reactome_result) || nrow(reactome_result) == 0) {
    .msg("warn", "No significant Reactome pathways found")
    return(NULL)
  }

  .msg(sprintf("Found %d significant Reactome pathways", nrow(reactome_result)))

  return(reactome_result)
}


#' Gene Set Enrichment Analysis (GSEA)
#'
#' Performs Gene Set Enrichment Analysis on ranked gene list.
#'
#' @param gene_list Named numeric vector of log fold changes with gene names as names
#' @param species Species for analysis: "human" or "mouse"
#' @param gene_sets Gene set collection: "GO_BP", "KEGG", "Reactome", or "Hallmark"
#'
#' @return gseaResult object from clusterProfiler with GSEA statistics
#' @export
#'
#' @examples
#' \dontrun{
#' gene_list <- c(ACTB = 2.5, GAPDH = 1.8, TP53 = -1.2, BRCA1 = 3.1)
#' gsea_result <- st_gsea(gene_list, species = "human", gene_sets = "GO_BP")
#' }
#'
st_gsea <- function(
    gene_list,
    species = c("human", "mouse"),
    gene_sets = c("GO_BP", "KEGG", "Reactome", "Hallmark")) {

  species <- match.arg(species)
  gene_sets <- match.arg(gene_sets)

  .check_package("clusterProfiler")

  .msg(sprintf("Performing GSEA analysis for %s gene sets...", gene_sets))

  # Validate input
  if (!is.numeric(gene_list) || is.null(names(gene_list))) {
    stop("gene_list must be a named numeric vector", call. = FALSE)
  }

  # GSEA ranks genes by a signed statistic and asks whether a set piles up at
  # one end of that ranking. A one-sided ranking -- avg_log2FC taken from
  # only_pos = TRUE markers, say -- has no other end, so every set is scored
  # against the same tail and the NES comes back at magnitudes no real analysis
  # produces (-5 and beyond). Warn rather than let those numbers ship silently.
  finite_vals <- gene_list[is.finite(gene_list)]
  if (length(finite_vals) &&
      (all(finite_vals >= 0) || all(finite_vals <= 0))) {
    .msg("warn", "The supplied ranking is one-sided (every value is ",
         if (all(finite_vals >= 0)) ">= 0" else "<= 0",
         "). GSEA needs a signed statistic that spans both directions: rank on ",
         "a two-sided differential test (only_pos = FALSE, logfc_threshold = 0) ",
         "or the enrichment scores will not be interpretable.")
  }

  # Sort by log fold change
  gene_list <- sort(gene_list, decreasing = TRUE)

  # Get organism abbreviation
  org_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"

  # Convert to Entrez IDs
  gene_ids <- clusterProfiler::bitr(
    names(gene_list),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )

  if (nrow(gene_ids) == 0) {
    .msg("warn", "No valid genes found")
    return(NULL)
  }

  # Map gene list to Entrez IDs. bitr() can map one symbol to several Entrez IDs
  # and several symbols to one, so collapse duplicates and re-sort -- GSEA
  # requires a strictly decreasing, uniquely named ranking.
  entrez_list <- gene_list[gene_ids$SYMBOL]
  names(entrez_list) <- gene_ids$ENTREZID
  entrez_list <- entrez_list[!is.na(entrez_list)]
  # Keep the strongest value per Entrez id. tapply() would return a 1-d array
  # here, and clusterProfiler's gseaResult class rejects anything that is not a
  # plain numeric vector.
  entrez_list <- entrez_list[order(abs(entrez_list), decreasing = TRUE)]
  entrez_list <- entrez_list[!duplicated(names(entrez_list))]
  entrez_list <- sort(entrez_list, decreasing = TRUE)

  # GO, KEGG and Reactome are read from the Bioconductor annotation packages
  # through clusterProfiler's own GSEA entry points. The previous code pulled
  # every collection from MSigDB, which since msigdbr 10 keeps everything except
  # the human hallmark set in the separate msigdbdf data package -- so a plain
  # install could only fail, either on the download or on msigdbr's renamed
  # category/subcategory arguments.
  .set_seed()
  common <- list(geneList = entrez_list, eps = 0, pvalueCutoff = 0.05,
                 pAdjustMethod = "BH", seed = TRUE, verbose = FALSE)

  gsea_result <- switch(
    gene_sets,
    GO_BP = do.call(clusterProfiler::gseGO, c(common, list(
      OrgDb = org_db, ont = "BP", keyType = "ENTREZID"))),
    KEGG = do.call(clusterProfiler::gseKEGG, c(common, list(
      organism = if (species == "human") "hsa" else "mmu",
      keyType = "kegg"))),
    Reactome = {
      .check_package("ReactomePA")
      do.call(ReactomePA::gsePathway, c(common, list(organism = species)))
    },
    Hallmark = {
      sets <- .get_gene_sets(species, "H", id = "EZID")
      # TERM2GENE must be exactly two columns, term then gene. The msigdbr
      # tibble has a dozen and clusterProfiler silently takes the first two --
      # which are not gs_name and the Entrez id -- so handing it the whole
      # tibble scored the wrong mapping.
      term2gene <- data.frame(
        term = rep(names(sets), lengths(sets)),
        gene = as.character(unlist(sets, use.names = FALSE)),
        stringsAsFactors = FALSE
      )
      term2gene <- unique(term2gene[!is.na(term2gene$gene), , drop = FALSE])
      do.call(clusterProfiler::GSEA, c(common, list(TERM2GENE = term2gene)))
    }
  )

  # Entrez IDs are unreadable in a figure; map the core enrichment genes back.
  if (!is.null(gsea_result) && nrow(gsea_result) > 0) {
    gsea_result <- clusterProfiler::setReadable(gsea_result, OrgDb = org_db,
                                                keyType = "ENTREZID")
  }

  if (is.null(gsea_result) || nrow(gsea_result) == 0) {
    .msg("warn", "No significant gene sets found")
    return(NULL)
  }

  .msg(sprintf("Found %d significant gene sets", nrow(gsea_result)))

  return(gsea_result)
}


#' Gene Set Variation Analysis (GSVA)
#'
#' Calculates gene set variation analysis scores for each spot/cell.
#'
#' @param obj Seurat object with expression data
#' @param gene_sets Optional list of gene sets. If NULL, uses MSigDB collections
#' @param method GSVA method: "gsva", "ssgsea", or "zscore"
#' @param species Species for MSigDB: "human" or "mouse"
#' @param collection MSigDB collection: "H" (Hallmark), "C2" (curated), or "C5" (GO)
#' @param assay Assay to score. Defaults to the object's default assay.
#'
#' @return Numeric matrix of gene sets (rows) by spots/cells (columns).
#'
#' @details
#' The scores are returned as a matrix rather than written into the object's
#' metadata: that is the form \code{\link{plot_st_gsva_heatmap}} and
#' \code{\link{plot_st_pathway_violin}} consume, and a C2 or C5 collection would
#' otherwise add thousands of columns to \code{meta.data}. To map a single
#' pathway back onto the tissue, copy that row across:
#' \code{obj$pathway_score <- scores["HALLMARK_HYPOXIA", colnames(obj)]}.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' scores <- st_gsva(seurat_obj, species = "human", collection = "H")
#' }
#'
st_gsva <- function(
    obj,
    gene_sets = NULL,
    method = c("gsva", "ssgsea", "zscore"),
    species = c("human", "mouse"),
    collection = c("H", "C2", "C5"),
    assay = NULL) {

  method <- match.arg(method)
  species <- match.arg(species)
  collection <- match.arg(collection)

  obj <- .validate_seurat(obj)
  .check_package("GSVA")
  .check_package("msigdbr")

  .msg(sprintf("Computing GSVA scores with %s method...", method))

  # Whole-matrix extraction. .get_expression() takes a mandatory `features`
  # argument, so calling it without one aborted with "argument \"features\" is
  # missing"; GSVA needs every gene anyway.
  expr_matrix <- .get_st_assay_data(obj, assay = assay, layer = "data")

  # Get gene sets if not provided
  if (is.null(gene_sets)) {
    gene_sets <- .get_gene_sets(species, collection)
  }

  # Filter gene sets to genes present in data
  gene_sets <- lapply(gene_sets, function(x) {
    intersect(x, rownames(expr_matrix))
  })
  gene_sets <- gene_sets[lengths(gene_sets) > 0]

  if (length(gene_sets) == 0) {
    stop("No gene sets found in expression data", call. = FALSE)
  }

  # Compute GSVA scores (Bioconductor >= 3.18 parameter-object API)
  gsva_scores <- .run_gsva(
    expr_matrix,
    gene_sets,
    method  = method,
    verbose = FALSE
  )

  gsva_scores <- as.matrix(gsva_scores)
  colnames(gsva_scores) <- colnames(expr_matrix)

  .msg(sprintf("Computed %d gene-set score(s) across %d spot(s)/cell(s)",
               nrow(gsva_scores), ncol(gsva_scores)))

  return(gsva_scores)
}


#' Get Gene Sets from MSigDB
#'
#' Internal helper. Retrieves an MSigDB collection, trying three sources in
#' turn: the Bioconductor \pkg{msigdb} package, \pkg{msigdbr}, and finally a
#' rebuild from the local annotation databases.
#'
#' @param species Species: "human" or "mouse"
#' @param collection MSigDB collection: "H", "C2", or "C5"
#' @param id Identifier to return: "SYM" (gene symbols, the default) or
#'   "EZID" (Entrez ids).
#'
#' @return List of gene sets (character vectors of gene identifiers)
#'
#' @details
#' \pkg{msigdbr} >= 10 keeps every collection except the human hallmark set in
#' the companion \pkg{msigdbdf} data package, which needs R >= 4.4 and a large
#' download at first use — on an older R it simply cannot serve a collection.
#' The Bioconductor \pkg{msigdb} package ships the same content through
#' ExperimentHub, caches it after the first fetch and works offline afterwards,
#' so it is tried first.
#'
#' @keywords internal
#'
.get_gene_sets <- function(species, collection, id = c("SYM", "EZID")) {

  id <- match.arg(id)
  collection <- toupper(collection)

  sets <- .msigdb_bioc_sets(species, collection, id)
  if (!is.null(sets)) return(sets)

  sets <- .msigdbr_sets(species, collection, id)
  if (!is.null(sets)) return(sets)

  .msg("warn", paste0("No MSigDB source could serve collection '", collection,
                      "'; rebuilding it from the local Bioconductor annotation."))
  .local_gene_sets(species, collection, id)
}


#' MSigDB collection via the Bioconductor msigdb package
#'
#' @inheritParams .get_gene_sets
#' @return Named list of gene identifiers, or \code{NULL} if unavailable
#' @keywords internal
.msigdb_bioc_sets <- function(species, collection, id = "SYM") {

  if (!requireNamespace("msigdb", quietly = TRUE) ||
      !requireNamespace("GSEABase", quietly = TRUE)) {
    return(NULL)
  }

  org <- if (species == "human") "hs" else "mm"
  gsc <- tryCatch(
    msigdb::getMsigdb(org = org, id = id, version = "7.5"),
    error = function(e) {
      .msg("warn", paste0("Bioconductor msigdb could not be loaded (",
                          conditionMessage(e), ")"))
      NULL
    }
  )
  if (is.null(gsc)) return(NULL)

  sub <- tryCatch(msigdb::subsetCollection(gsc, tolower(collection)),
                  error = function(e) NULL)
  if (is.null(sub) || length(sub) == 0) return(NULL)

  sets <- lapply(sub, GSEABase::geneIds)
  names(sets) <- vapply(sub, GSEABase::setName, character(1))
  sets <- lapply(sets, function(x) unique(x[!is.na(x) & nzchar(x)]))
  sets <- sets[lengths(sets) > 0]
  .msg(sprintf("Loaded %d gene set(s) from MSigDB collection '%s' (Bioconductor msigdb)",
               length(sets), collection))
  sets
}


#' MSigDB collection via msigdbr
#'
#' @inheritParams .get_gene_sets
#' @return Named list of gene identifiers, or \code{NULL} if unavailable
#' @keywords internal
.msigdbr_sets <- function(species, collection, id = "SYM") {

  if (!requireNamespace("msigdbr", quietly = TRUE)) return(NULL)

  org_code <- if (species == "human") "Homo sapiens" else "Mus musculus"

  # msigdbr renamed `category` to `collection` in v10; the old name is defunct in
  # v25, so dispatch on the formals rather than pinning one spelling.
  arg_name <- if ("collection" %in% names(formals(msigdbr::msigdbr))) {
    "collection"
  } else {
    "category"
  }
  args <- list(species = org_code)
  args[[arg_name]] <- collection

  gs_df <- tryCatch(
    do.call(msigdbr::msigdbr, args),
    error = function(e) {
      .msg("warn", paste0("msigdbr could not serve collection '", collection,
                          "' (", conditionMessage(e), ")"))
      NULL
    }
  )
  if (is.null(gs_df) || nrow(gs_df) == 0) return(NULL)

  # v10+ renamed the identifier columns as well.
  wanted <- if (id == "EZID") {
    c("ncbi_gene", "entrez_gene")
  } else {
    c("gene_symbol", "human_gene_symbol")
  }
  col <- intersect(wanted, colnames(gs_df))[1]
  if (is.na(col)) {
    .msg("warn", paste0("msigdbr returned no ", id, " column; got: ",
                        paste(colnames(gs_df), collapse = ", ")))
    return(NULL)
  }

  sets <- split(as.character(gs_df[[col]]), gs_df$gs_name)
  sets <- lapply(sets, function(x) unique(x[!is.na(x)]))
  sets[lengths(sets) > 0]
}


#' Gene sets rebuilt from local Bioconductor annotation
#'
#' Offline stand-in for the MSigDB collections: "C5" becomes GO biological
#' process, "C2" becomes Reactome, and "H" has no local equivalent. Used when
#' \pkg{msigdbr} cannot reach its companion data package.
#'
#' @param species "human" or "mouse"
#' @param collection "H", "C2" or "C5"
#' @param id "SYM" for gene symbols (default) or "EZID" for Entrez ids
#'
#' @return Named list of gene identifier vectors
#' @keywords internal
.local_gene_sets <- function(species, collection, id = c("SYM", "EZID")) {
  id <- match.arg(id)
  org_db <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  .check_package(org_db)
  .check_package("AnnotationDbi")
  db <- getExportedValue(org_db, org_db)

  if (collection == "H") {
    stop("The MSigDB hallmark collection has no local equivalent. Supply your ",
         "own `gene_sets`, or use collection = 'C5' (GO) / 'C2' (Reactome).",
         call. = FALSE)
  }

  if (collection == "C5") {
    .check_package("GO.db")
    map <- AnnotationDbi::select(db, keys = AnnotationDbi::keys(db, "ENTREZID"),
                                 keytype = "ENTREZID",
                                 columns = c("SYMBOL", "GOALL", "ONTOLOGYALL"))
    map <- map[!is.na(map$GOALL) & map$ONTOLOGYALL == "BP", , drop = FALSE]
    terms <- AnnotationDbi::select(GO.db::GO.db, keys = unique(map$GOALL),
                                   keytype = "GOID", columns = "TERM")
    label <- paste0("GOBP_", toupper(gsub("[^A-Za-z0-9]+", "_",
                                          terms$TERM[match(map$GOALL, terms$GOID)])))
    sets <- split(if (id == "EZID") map$ENTREZID else map$SYMBOL, label)
  } else {
    .check_package("reactome.db")
    entrez <- AnnotationDbi::keys(db, "ENTREZID")
    e2p <- AnnotationDbi::select(reactome.db::reactome.db, keys = entrez,
                                 keytype = "ENTREZID", columns = "PATHNAME")
    e2p <- e2p[!is.na(e2p$PATHNAME), , drop = FALSE]
    # reactome.db prefixes every name with the organism.
    org_prefix <- if (species == "human") "Homo sapiens: " else "Mus musculus: "
    e2p <- e2p[startsWith(e2p$PATHNAME, org_prefix), , drop = FALSE]
    e2p$PATHNAME <- paste0("REACTOME_",
                           toupper(gsub("[^A-Za-z0-9]+", "_",
                                        sub(org_prefix, "", e2p$PATHNAME, fixed = TRUE))))
    if (id == "EZID") {
      e2p$GENE <- e2p$ENTREZID
    } else {
      e2p$GENE <- unname(AnnotationDbi::mapIds(db, keys = e2p$ENTREZID,
                                               keytype = "ENTREZID",
                                               column = "SYMBOL",
                                               multiVals = "first"))
    }
    e2p <- e2p[!is.na(e2p$GENE), , drop = FALSE]
    sets <- split(e2p$GENE, e2p$PATHNAME)
  }

  sets <- lapply(sets, function(x) unique(x[!is.na(x)]))
  # MSigDB's own size filter; singleton and enormous sets score nothing useful.
  sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 500]
  .msg(sprintf("Built %d local gene set(s) for collection '%s'",
               length(sets), collection))
  sets
}


#' Canvas for a term-per-row enrichment figure
#'
#' Width = longest wrapped term + panel + legend; height grows with the number
#' of terms (and with two-line labels), so 5 terms are not drawn as slabs and
#' 30 terms are not crushed together.
#' @noRd
.enrich_canvas <- function(labels, panel_in = 3.2, legend_in = 1.5) {
  labels <- as.character(labels)
  two_line <- any(grepl("\n", labels, fixed = TRUE))
  lab_in <- .text_width_in(labels)
  c(width = min(12, max(6, lab_in + panel_in + legend_in + 0.4)),
    height = .discrete_axis_height(length(labels),
                                   per_row = if (two_line) 0.4 else 0.3,
                                   base = 1.6, min = 3.4,
                                   max = if (two_line) 12.5 else 11))
}

#' One-line description of which terms an enrichment figure shows
#' @noRd
.enrich_subtitle <- function(n, by = "p.adjust") {
  sprintf("Top %d %s by %s", n, .plural("term", n),
          if (identical(by, "p.adjust")) "adjusted p-value" else "p-value")
}

#' Plot Enrichment Results as Dot Plot
#'
#' Creates a dot plot visualization of enrichment analysis results.
#'
#' @param enrich_result enrichResult object from GO, KEGG, or Reactome enrichment
#' @param top_n Number of top enriched terms to display (default: 15)
#' @param color_by Column to color points by: "p.adjust" or "pvalue"
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' go_result <- st_enrichment_go(deg_df)
#' plot_st_enrichment_dotplot(go_result, top_n = 20)
#' }
#'
plot_st_enrichment_dotplot <- function(
    enrich_result,
    top_n = 15,
    color_by = c("p.adjust", "pvalue"),
                        save_path = NULL) {

  color_by <- match.arg(color_by)

  .check_package("ggplot2")

  if (is.null(enrich_result) || nrow(enrich_result) == 0) {
    stop("enrich_result is empty", call. = FALSE)
  }

  # Prepare data
  df <- as.data.frame(enrich_result)
  df$GeneRatio <- sapply(strsplit(df$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  df <- df[order(df[[color_by]]), ]
  df <- head(df, top_n)
  # GO/Reactome descriptions run well past the panel and the device clips them
  # mid-word. Wrap first, then set the factor levels from the wrapped strings so
  # the axis order still follows significance.
  wrapped <- .wrap_axis_labels(df$Description, width = 42, max_lines = 2)
  df$Description <- factor(wrapped, levels = rev(wrapped))

  # Colouring by the raw p.adjust put the *least* significant term at the red
  # end of the ramp -- the opposite of how every enrichment figure is read --
  # and gave the legend labels like "5.498904e-23".
  sig <- .enrich_significance(df, color_by)
  df$Significance <- sig$values

  cv <- .enrich_canvas(levels(df$Description))

  # Create plot
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$GeneRatio, y = .data$Description,
                                        size = .data$Count,
                                        color = .data$Significance)) +
    ggplot2::geom_point(alpha = 0.95) +
    # Sequential, not diverging: every term on the plot passed the significance
    # cut, so there is no midpoint for a two-hue ramp to mark and the cool end
    # would read as "depleted", which -log10(p) cannot express.
    ggplot2::scale_colour_gradientn(colours = .sig_ramp(),
                                    labels = function(v) format(v, digits = 3)) +
    ggplot2::scale_size_continuous(range = c(2.5, 7), breaks = .integer_breaks(4)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.08)) +
    ggplot2::guides(colour = .colourbar(barheight = 5), size = ggplot2::guide_legend(order = 2)) +
    theme_spaomni() +
    ggplot2::labs(
      title = .enrich_title(enrich_result),
      subtitle = .enrich_subtitle(nrow(df), color_by),
      x = "Gene ratio",
      y = NULL,
      size = "Count",
      color = sig$label
    )

  return(.save_plot_if_requested(p, save_path, width = cv[["width"]],
                                 height = cv[["height"]]))
}


#' Plot Enrichment Results as Bar Plot
#'
#' Creates a horizontal bar plot visualization of enrichment analysis results.
#'
#' @param enrich_result enrichResult object from GO, KEGG, or Reactome enrichment
#' @param top_n Number of top enriched terms to display (default: 15)
#' @param color_by Column to color bars by: "p.adjust" or "pvalue"
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' kegg_result <- st_enrichment_kegg(deg_df)
#' plot_st_enrichment_barplot(kegg_result, top_n = 15)
#' }
#'
plot_st_enrichment_barplot <- function(
    enrich_result,
    top_n = 15,
    color_by = c("p.adjust", "pvalue"),
                        save_path = NULL) {

  color_by <- match.arg(color_by)

  .check_package("ggplot2")

  if (is.null(enrich_result) || nrow(enrich_result) == 0) {
    stop("enrich_result is empty", call. = FALSE)
  }

  # Prepare data
  df <- as.data.frame(enrich_result)
  df <- df[order(df[[color_by]]), ]
  df <- head(df, top_n)
  wrapped <- .wrap_axis_labels(df$Description, width = 42, max_lines = 2)
  df$Description <- factor(wrapped, levels = rev(wrapped))

  # p-values are continuous: scale_fill_spaomni() is the discrete palette and
  # rejected them outright. Plotting -log10(p) instead of reversing the scale
  # keeps the strong end dark *and* gives the legend round numbers rather than
  # seven-significant-digit scientific notation.
  sig <- .enrich_significance(df, color_by)
  df$Significance <- sig$values

  cv <- .enrich_canvas(levels(df$Description), legend_in = 1.3)

  # Create plot
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Count, y = .data$Description,
                                        fill = .data$Significance)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::scale_fill_gradientn(colours = .sig_ramp(),
                                  labels = function(v) format(v, digits = 3)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::guides(fill = .colourbar(barheight = 5)) +
    theme_spaomni(border = FALSE) +
    ggplot2::labs(
      title = .enrich_title(enrich_result),
      subtitle = .enrich_subtitle(nrow(df), color_by),
      x = "Gene count",
      y = NULL,
      fill = sig$label
    )

  return(.save_plot_if_requested(p, save_path, width = cv[["width"]],
                                 height = cv[["height"]]))
}


#' Plot GSEA Running Enrichment Score
#'
#' Creates a GSEA curve plot showing running enrichment score across ranked genes.
#'
#' @param gsea_result gseaResult object from GSEA analysis
#' @param gene_set_id Index or name of gene set to plot (default: 1)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' gsea_result <- st_gsea(gene_list)
#' plot_st_gsea_curve(gsea_result, gene_set_id = 1)
#' }
#'
plot_st_gsea_curve <- function(gsea_result, gene_set_id = 1,
                        save_path = NULL) {

  .check_package("ggplot2")

  if (is.null(gsea_result) || nrow(gsea_result) == 0) {
    stop("gsea_result is empty", call. = FALSE)
  }

  if (is.character(gene_set_id)) {
    idx <- which(gsea_result$ID == gene_set_id)[1]
  } else {
    idx <- gene_set_id
  }

  if (is.na(idx) || idx > nrow(gsea_result)) {
    stop("Invalid gene_set_id", call. = FALSE)
  }

  .check_package("patchwork")

  res <- as.data.frame(gsea_result)
  term <- res$ID[idx]
  desc <- if ("Description" %in% names(res)) res$Description[idx] else term
  nes <- res$NES[idx]
  pval <- res$pvalue[idx]
  padj <- if ("p.adjust" %in% names(res)) res$p.adjust[idx] else NA_real_

  # The previous version drew cumsum(c(rep(1, n_core), rep(-1, n_terms - n_core)))
  # against the *term* index: a triangle whose height was a gene count, labelled
  # "Running Enrichment Score" on an axis labelled "Ranked Gene Index". Compute
  # the real weighted Kolmogorov-Smirnov statistic from the ranked gene list and
  # the gene set instead, which is what the ES/NES in the table are derived from.
  if (!methods::is(gsea_result, "gseaResult")) {
    stop("plot_st_gsea_curve() needs a gseaResult object (it reads the ranked ",
         "gene list and the gene sets from it).", call. = FALSE)
  }
  gene_list <- gsea_result@geneList
  if (is.null(names(gene_list))) {
    stop("gsea_result@geneList has no gene names.", call. = FALSE)
  }
  gene_list <- sort(gene_list, decreasing = TRUE)
  set_genes <- gsea_result@geneSets[[term]]
  hits <- names(gene_list) %in% set_genes
  n_hit <- sum(hits)
  if (n_hit == 0L) {
    stop("None of the ranked genes belong to '", term, "'.", call. = FALSE)
  }

  n <- length(gene_list)
  # Exponent p = 1, the GSEA default: hits are weighted by |ranking metric|.
  w <- abs(gene_list)
  p_hit <- cumsum(ifelse(hits, w, 0)) / sum(w[hits])
  p_miss <- cumsum(!hits) / (n - n_hit)
  running <- p_hit - p_miss
  peak <- which.max(abs(running))

  line_col <- if (isTRUE(nes < 0)) "#2166AC" else "#B2182B"
  curve_df <- data.frame(rank = seq_len(n), es = running)
  hit_df <- data.frame(rank = which(hits))
  rank_df <- data.frame(rank = seq_len(n), metric = as.numeric(gene_list))

  lab <- sprintf("ES = %.3f\nNES = %.2f\np = %.2g%s",
                 running[peak], nes, pval,
                 if (is.finite(padj)) sprintf("\nFDR = %.2g", padj) else "")

  p_es <- ggplot2::ggplot(curve_df, ggplot2::aes(x = .data$rank, y = .data$es)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = peak, linetype = "dotted",
                        colour = "grey55", linewidth = 0.3) +
    ggplot2::geom_line(colour = line_col, linewidth = 0.7) +
    ggplot2::annotate("text", x = if (nes < 0) 0.02 * n else 0.98 * n,
                      y = if (nes < 0) min(running) else max(running),
                      label = lab, hjust = if (nes < 0) 0 else 1, vjust = if (nes < 0) 0 else 1,
                      size = 3.1, colour = "grey20", lineheight = 1.05) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.01))) +
    theme_spaomni() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(5.5, 5.5, 0, 5.5)) +
    ggplot2::labs(y = "Running enrichment score")

  p_hits <- ggplot2::ggplot(hit_df) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$rank, xend = .data$rank,
                                       y = 0, yend = 1),
                          colour = line_col, linewidth = 0.25, alpha = 0.75) +
    ggplot2::scale_x_continuous(limits = c(1, n),
                                expand = ggplot2::expansion(mult = c(0.01, 0.01))) +
    # A rug strip: keep the panel frame (so it lines up with the panels above
    # and below) but none of the axis furniture.
    theme_spaomni() +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.title = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(0, 5.5, 0, 5.5))

  p_rank <- ggplot2::ggplot(rank_df, ggplot2::aes(x = .data$rank, y = .data$metric)) +
    ggplot2::geom_area(fill = "grey75", colour = NA) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.01))) +
    theme_spaomni() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 5.5, 5.5, 5.5)) +
    ggplot2::labs(x = "Rank in the ordered gene list", y = "Ranking metric")

  # Sentence case for the title (GO descriptions are all lower case), wrapped
  # so a long Reactome name cannot run off the canvas.
  title <- paste0(toupper(substring(desc, 1, 1)), substring(desc, 2))
  title <- paste(strwrap(title, width = 60), collapse = "\n")
  n_title <- length(strsplit(title, "\n", fixed = TRUE)[[1]])
  p <- (p_es / p_hits / p_rank) +
    patchwork::plot_layout(heights = c(3, 0.4, 1.2)) +
    patchwork::plot_annotation(
      title = title,
      subtitle = sprintf("%s; %s of %s %s in the ranked list",
                         term, format(n_hit, big.mark = ","),
                         format(n, big.mark = ","), .plural("gene", n)),
      theme = theme_spaomni())

  p <- .save_plot_if_requested(p, save_path, width = 6.8,
                               height = 5.6 + 0.22 * (n_title - 1))
  p
}


#' Plot GSVA Scores as Heatmap
#'
#' Creates a heatmap of GSVA scores across groups or conditions.
#'
#' @param gsva_scores Matrix of GSVA scores (rows = gene sets, cols = spots/cells)
#' @param group_by Vector of group assignments for columns
#' @param top_n Number of top variable gene sets to display (default: 20)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' obj <- st_gsva(seurat_obj)
#' gsva_mat <- obj@assays$RNA@data[grep("^GO_", rownames(obj@assays$RNA@data)), ]
#' plot_st_gsva_heatmap(gsva_mat, group_by = obj$seurat_clusters)
#' }
#'
plot_st_gsva_heatmap <- function(gsva_scores, group_by, top_n = 20,
                        save_path = NULL) {

  .check_package("ggplot2")
  .check_package("reshape2")

  if (!is.matrix(gsva_scores)) {
    gsva_scores <- as.matrix(gsva_scores)
  }

  if (length(group_by) != ncol(gsva_scores)) {
    stop("Length of group_by must match number of columns in gsva_scores", call. = FALSE)
  }

  # Calculate variance and select top features
  vars <- apply(gsva_scores, 1, stats::var)
  top_idx <- order(vars, decreasing = TRUE)[seq_len(min(top_n, nrow(gsva_scores)))]
  gsva_sub <- gsva_scores[top_idx, , drop = FALSE]

  # One tile per (gene set, group), holding the group mean. Melting the raw
  # spot-level matrix instead draws thousands of tiles on the same few x
  # positions, and the colour that survives is whichever spot happened to be
  # plotted last rather than the group's score.
  # Natural display order (Niche_2 before Niche_10, Unknown last) rather than
  # the alphabetical factor default.
  group_by <- factor(as.character(group_by), levels = .display_levels(group_by))
  mat <- vapply(levels(group_by), function(g) {
    rowMeans(gsva_sub[, group_by == g, drop = FALSE], na.rm = TRUE)
  }, numeric(nrow(gsva_sub)))
  mat <- matrix(mat, nrow = nrow(gsva_sub),
                dimnames = list(rownames(gsva_sub), levels(group_by)))

  df_melt <- data.frame(
    gene_set = rep(rownames(mat), times = ncol(mat)),
    group    = rep(colnames(mat), each = nrow(mat)),
    score    = as.numeric(mat),
    stringsAsFactors = FALSE
  )

  # Order rows by hierarchical clustering so related programmes sit together;
  # alphabetical MSigDB names carry no biological order.
  if (nrow(mat) > 2L) {
    ord <- stats::hclust(stats::dist(mat))$order
    row_levels <- rownames(mat)[ord]
  } else {
    row_levels <- rownames(mat)
  }
  df_melt$gene_set <- factor(df_melt$gene_set, levels = row_levels)
  # gsub("_", " ") alone left the labels shouting in MSigDB's all-caps style
  # ("HALLMARK FATTY ACID METABOLISM"); .pretty_gene_set() also drops the
  # collection prefix, which is constant down the axis and belongs in the
  # subtitle instead.
  collections <- unique(sub("_.*$", "", row_levels))
  levels(df_melt$gene_set) <- .wrap_axis_labels(
    .pretty_gene_set(levels(df_melt$gene_set)), width = 36, max_lines = 2)
  df_melt$group <- factor(df_melt$group, levels = colnames(mat))

  # Symmetric limits so white is a mean score of zero.
  limit <- max(abs(df_melt$score), na.rm = TRUE)
  if (!is.finite(limit) || limit <= 0) limit <- 1

  # Canvas from the content: ~0.32 in per tile in both directions so tiles stay
  # close to square, plus the label widths and the legend.
  tile <- 0.32
  row_lab_in <- .text_width_in(levels(df_melt$gene_set))
  col_lab_in <- .text_width_in(colnames(mat))
  x_text <- .x_text_fit(colnames(mat), ncol(mat) * tile)
  rotated <- !identical(x_text$angle, NULL) && isTRUE(x_text$angle != 0)
  width <- min(14, max(5.5, row_lab_in + ncol(mat) * tile + 1.9))
  sub <- .wrap_subtitle(
    sprintf("Top %d gene %s by variance; mean score per %s%s",
            nrow(mat), .plural("set", nrow(mat)), "group",
            if (length(collections) == 1L)
              sprintf("; %s collection", collections) else ""),
    width - 0.3)
  height <- min(14, max(4, nrow(mat) * tile *
                          (if (any(grepl("\n", levels(df_melt$gene_set),
                                         fixed = TRUE))) 1.25 else 1) +
                          (if (rotated) 0.72 * col_lab_in else 0.25) +
                          1.1 + 0.18 * sub$lines))

  p <- ggplot2::ggplot(df_melt, ggplot2::aes(x = .data$group, y = .data$gene_set,
                                             fill = .data$score)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_spaomni_c(limits = c(-limit, limit), oob = scales::squish,
                         name = "Mean GSVA\nscore") +
    ggplot2::guides(fill = .colourbar()) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = x_text,
      axis.text.y = ggplot2::element_text(lineheight = 0.9),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::labs(
      title = "GSVA enrichment scores",
      subtitle = sub$text,
      x = NULL, y = NULL
    )

  return(.save_plot_if_requested(p, save_path, width = width, height = height))
}


#' Plot Pathway Score on Spatial Coordinates
#'
#' Visualizes pathway/enrichment scores on spatial tissue coordinates.
#'
#' @param obj Seurat object with spatial coordinates
#' @param pathway_score_col Column name in metadata containing pathway scores
#' @param pt.size Size of points (default: 2)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' obj <- st_gsva(seurat_obj, collection = "H")
#' plot_st_pathway_spatial(obj, pathway_score_col = "HALLMARK_APOPTOSIS")
#' }
#'
plot_st_pathway_spatial <- function(obj, pathway_score_col, pt.size = NULL,
                        save_path = NULL) {

  obj <- .validate_seurat(obj)
  pt_auto <- is.null(pt.size)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 2.5)

  .check_package("ggplot2")

  if (!pathway_score_col %in% colnames(obj@meta.data)) {
    stop(sprintf("Column '%s' not found in metadata", pathway_score_col), call. = FALSE)
  }

  coords <- .get_spatial_coords(obj)
  if (is.null(coords)) {
    stop("No spatial coordinates found in object", call. = FALSE)
  }

  df <- data.frame(
    coords,
    score = as.numeric(obj@meta.data[[pathway_score_col]])
  )
  # An enrichment score is signed, so the ramp has to be centred on zero rather
  # than on the middle of whatever range this section happens to span, and
  # clipped so a few extreme spots cannot own the whole scale.
  lim <- stats::quantile(abs(df$score), 0.99, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- max(abs(df$score), na.rm = TRUE)
  # Draw the strongest spots last or the near-zero majority paints over them.
  df <- df[order(abs(df$score)), , drop = FALSE]

  leg_title <- sprintf("Score\n(capped at %.2f)", lim)
  leg_in <- max(1.1, .text_width_in(leg_title) + 0.45)
  cv <- .spatial_canvas(df$x, df$y, legend_in = leg_in)
  if (pt_auto) {
    pt.size <- .auto_pt_size_xy(df$x, df$y,
                                width_in = cv[["width"]] - leg_in - 0.35)
  }
  title <- .wrap_subtitle(sprintf("%s in situ",
                                  .pretty_gene_set(pathway_score_col)),
                          cv[["width"]] * 0.75)
  sub <- .wrap_subtitle(
    sprintf("%s; scale clipped at the 99th percentile",
            .count_label(nrow(df), .obs_unit(obj))), cv[["width"]] - 0.3)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y,
                                        color = .data$score)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.9),
      nrow(df)) +
    scale_color_spaomni_c(name = leg_title, limits = c(-lim, lim),
                          oob = scales::squish) +
    ggplot2::guides(colour = .colourbar()) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .theme_st_spatial() +
    ggplot2::labs(
      title = title$text,
      subtitle = sub$text,
      x = NULL, y = NULL
    )

  p <- .save_plot_if_requested(
    p, save_path, width = cv[["width"]],
    height = cv[["height"]] + 0.2 * (title$lines - 1) + 0.18 * (sub$lines - 1))
  p
}


#' Plot Pathway Score on UMAP
#'
#' Visualizes pathway/enrichment scores on UMAP dimensionality reduction.
#'
#' @param obj Seurat object with UMAP reduction
#' @param pathway_score_col Column name in metadata containing pathway scores
#' @param pt.size Size of points (default: 1.5)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' obj <- st_gsva(seurat_obj)
#' plot_st_pathway_umap(obj, pathway_score_col = "HALLMARK_APOPTOSIS")
#' }
#'
plot_st_pathway_umap <- function(obj, pathway_score_col, pt.size = NULL,
                        save_path = NULL) {

  obj <- .validate_seurat(obj)
  pt.size <- .resolve_pt_size(pt.size, ncol(obj), base = 1.5)

  .check_package("ggplot2")

  if (!pathway_score_col %in% colnames(obj@meta.data)) {
    stop(sprintf("Column '%s' not found in metadata", pathway_score_col), call. = FALSE)
  }

  if (!"umap" %in% tolower(names(obj@reductions))) {
    stop("UMAP reduction not found. Run Seurat::RunUMAP first", call. = FALSE)
  }

  umap_coords <- Seurat::Embeddings(obj, reduction = "umap")

  df <- data.frame(
    umap_coords,
    score = as.numeric(obj@meta.data[[pathway_score_col]])
  )
  colnames(df)[1:2] <- c("UMAP_1", "UMAP_2")

  # An enrichment score is signed: centre the ramp on zero instead of on the
  # middle of the observed range, and clip so outliers cannot own the scale.
  lim <- stats::quantile(abs(df$score), 0.99, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- max(abs(df$score), na.rm = TRUE)
  df <- df[order(abs(df$score)), , drop = FALSE]

  leg_title <- sprintf("Score\n(capped at %.2f)", lim)
  cv <- .embedding_canvas()
  width <- cv[["width"]] + max(1.1, .text_width_in(leg_title) + 0.45)
  title <- .wrap_subtitle(sprintf("%s on the UMAP",
                                  .pretty_gene_set(pathway_score_col)),
                          width * 0.75)
  sub <- .wrap_subtitle(
    sprintf("%s; scale clipped at the 99th percentile",
            .count_label(nrow(df), .obs_unit(obj))), width - 0.3)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2,
                                        color = .data$score)) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, shape = 16, stroke = 0, alpha = 0.9),
      nrow(df)) +
    scale_color_spaomni_c(name = leg_title, limits = c(-lim, lim),
                          oob = scales::squish) +
    ggplot2::guides(colour = .colourbar()) +
    .theme_embedding() +
    ggplot2::labs(
      title = title$text,
      subtitle = sub$text,
      x = "UMAP 1", y = "UMAP 2"
    )

  p <- .save_plot_if_requested(
    p, save_path, width = width,
    height = cv[["height"]] + 0.2 * (title$lines - 1) + 0.18 * (sub$lines - 1))
  p
}


#' Plot Category-Gene Network
#'
#' Creates a network plot showing enriched categories connected to genes.
#'
#' @param enrich_result enrichResult object from enrichment analysis
#' @param top_n Number of top categories to include (default: 5)
#' @param max_genes_per_term Maximum genes drawn per term (default: 25); large
#'   terms are truncated so one 400-gene term cannot dominate the layout.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object (network visualization)
#' @export
#'
#' @examples
#' \dontrun{
#' go_result <- st_enrichment_go(deg_df)
#' plot_st_cnetplot(go_result, top_n = 10)
#' }
#'
plot_st_cnetplot <- function(enrich_result, top_n = 5, max_genes_per_term = 25,
                        save_path = NULL) {

  .check_package("ggplot2")
  .check_package("igraph")
  .check_package("ggraph", "category-gene network visualization")

  if (is.null(enrich_result) || nrow(enrich_result) == 0) {
    stop("enrich_result is empty", call. = FALSE)
  }

  # Get top results
  df <- as.data.frame(enrich_result)
  df <- utils::head(df[order(df$pvalue), ], top_n)

  # Term -> gene edges. Very large terms are truncated to their leading genes,
  # otherwise a single 400-gene GO term buries every other term in the layout.
  edge_list <- do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
    genes <- unlist(strsplit(df$geneID[i], "/"))
    genes <- utils::head(genes, max_genes_per_term)
    if (length(genes) == 0L) return(NULL)
    data.frame(from = df$Description[i], to = genes, stringsAsFactors = FALSE)
  }))
  if (is.null(edge_list) || nrow(edge_list) == 0L) {
    stop("No gene assignments found in enrich_result$geneID.", call. = FALSE)
  }

  # Colour the edges by their term so a gene shared between two terms can be
  # traced back to both; the grey edge bundle of the previous version made the
  # membership unreadable as soon as the terms overlapped.
  edge_list$term <- edge_list$from

  terms <- unique(edge_list$from)
  genes <- setdiff(unique(edge_list$to), terms)
  nodes <- data.frame(
    name = c(terms, genes),
    type = c(rep("Term", length(terms)), rep("Gene", length(genes))),
    stringsAsFactors = FALSE
  )
  # Only term nodes carry a size: sizing the gene nodes by degree put them on
  # the same scale as the terms, so a 200-gene term and a 2-term gene were
  # compared against one legend that meant two different things.
  nodes$weight <- df$Count[match(nodes$name, df$Description)]
  nodes$term_label <- ifelse(nodes$type == "Term", nodes$name, NA_character_)
  nodes$gene_label <- ifelse(nodes$type == "Gene", nodes$name, NA_character_)

  g <- igraph::graph_from_data_frame(edge_list, directed = FALSE, vertices = nodes)

  .set_seed()
  # Colours keyed on the term names (stable across figures), not on position.
  term_cols <- .group_colors(terms)[terms]
  # Long GO/Reactome names wrapped onto two lines so the boxed labels stay
  # compact enough for the repel step to place them.
  nodes_lab <- .wrap_axis_labels(terms, width = 30, max_lines = 2)
  igraph::V(g)$term_label <- ifelse(
    igraph::V(g)$type == "Term",
    nodes_lab[match(igraph::V(g)$name, terms)], NA_character_)

  p <- ggraph::ggraph(g, layout = "fr") +
    ggraph::geom_edge_link(
      ggplot2::aes(colour = .data$term), alpha = 0.45, width = 0.3,
      show.legend = FALSE) +
    ggraph::scale_edge_colour_manual(values = term_cols) +
    # Gene nodes first so the larger term nodes sit on top of them.
    ggraph::geom_node_point(
      ggplot2::aes(filter = .data$type == "Gene"),
      size = 1.5, shape = 16, colour = "grey45") +
    ggraph::geom_node_point(
      ggplot2::aes(filter = .data$type == "Term", size = .data$weight,
                   fill = .data$name),
      shape = 21, colour = "white", stroke = 0.6, alpha = 0.95) +
    # A category-gene network exists to show *which* genes drive a term, so the
    # gene nodes have to be named; unlabelled dots carried no information.
    ggraph::geom_node_text(
      ggplot2::aes(label = .data$gene_label), repel = TRUE, size = 2.5,
      fontface = "italic", colour = "grey25", max.overlaps = Inf, seed = 42,
      bg.colour = "white", bg.r = 0.15, segment.colour = "grey70",
      segment.size = 0.2, na.rm = TRUE) +
    ggraph::geom_node_label(
      ggplot2::aes(label = .data$term_label), repel = TRUE, size = 3.1,
      fontface = "bold", lineheight = 0.9, max.overlaps = Inf, seed = 42,
      label.size = 0.25, label.r = grid::unit(0.1, "lines"), fill = "white",
      alpha = 0.9, segment.colour = "grey40", box.padding = 0.6,
      point.padding = 0.4, na.rm = TRUE) +
    # The node size is the term's full gene count, which is much larger than the
    # number of genes drawn -- say so, or the legend contradicts the subtitle.
    ggplot2::scale_size_continuous(range = c(4, 11),
                                   name = "Genes in term\n(total)") +
    ggplot2::scale_fill_manual(values = term_cols, guide = "none") +
    ggplot2::labs(
      title = "Category-gene network",
      subtitle = sprintf(
        "Top %d %s by p-value; up to %d %s drawn per term",
        nrow(df), .plural("term", nrow(df)),
        max_genes_per_term, .plural("gene", max_genes_per_term)),
      caption = "Edges are coloured by term; grey dots are genes") +
    ggplot2::guides(size = ggplot2::guide_legend(
      override.aes = list(fill = "grey60", colour = "grey30"))) +
    ggplot2::coord_cartesian(clip = "off") +
    .theme_network()

  # Canvas grows with the number of nodes drawn, within journal limits.
  n_nodes <- nrow(nodes)
  side <- min(10, max(7, 5 + 0.04 * n_nodes))
  return(.save_plot_if_requested(p, save_path, width = side + 1.3, height = side))
}


#' Plot Enrichment Map
#'
#' Creates an enrichment map showing relationships between enriched terms.
#'
#' @param enrich_result enrichResult object from enrichment analysis
#' @param top_n Number of top terms to include (default: 30)
#' @param min_similarity Minimum overlap coefficient for an edge (default: 0.2).
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object (network visualization)
#' @export
#'
#' @examples
#' \dontrun{
#' go_result <- st_enrichment_go(deg_df)
#' plot_st_emapplot(go_result, top_n = 20)
#' }
#'
plot_st_emapplot <- function(enrich_result, top_n = 30, min_similarity = 0.2,
                        save_path = NULL) {

  .check_package("ggplot2")
  .check_package("igraph")
  .check_package("ggraph", "enrichment map visualization")

  if (is.null(enrich_result) || nrow(enrich_result) == 0) {
    stop("enrich_result is empty", call. = FALSE)
  }

  df <- as.data.frame(enrich_result)
  df <- utils::head(df[order(df$pvalue), ], top_n)
  if (nrow(df) < 2L) {
    stop("An enrichment map needs at least 2 terms; enrich_result has ",
         nrow(df), ".", call. = FALSE)
  }

  gene_sets <- strsplit(df$geneID, "/")
  names(gene_sets) <- df$Description

  # Overlap coefficient between every pair of terms, |A n B| / min(|A|, |B|).
  n_terms <- nrow(df)
  sim <- matrix(0, n_terms, n_terms,
                dimnames = list(df$Description, df$Description))
  for (i in seq_len(n_terms - 1L)) {
    for (j in seq(i + 1L, n_terms)) {
      a <- gene_sets[[i]]; b <- gene_sets[[j]]
      s <- length(intersect(a, b)) / max(1L, min(length(a), length(b)))
      sim[i, j] <- sim[j, i] <- s
    }
  }

  # Only edges above the cutoff are drawn; isolated terms stay in the layout so
  # that a term being unrelated to everything else is visible rather than hidden.
  adj <- sim
  adj[adj < min_similarity] <- 0
  g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)
  igraph::V(g)$Count <- df$Count[match(igraph::V(g)$name, df$Description)]
  # Raw adjusted p-values span dozens of orders of magnitude here (1e-72 to
  # 1e-45), so a linear colour scale paints every node the same and prints
  # unreadable scientific notation in the legend. Map -log10 instead.
  igraph::V(g)$neglog_p <- -log10(pmax(
    df$p.adjust[match(igraph::V(g)$name, df$Description)], 1e-300))
  igraph::V(g)$label <- .wrap_axis_labels(igraph::V(g)$name, width = 30,
                                          max_lines = 2)

  .set_seed()
  # Stress majorisation rather than Fruchterman-Reingold: FR flung the few
  # unconnected terms to the far corners and crushed the connected core (and
  # its labels) into a fraction of the canvas.
  p <- ggraph::ggraph(g, layout = "stress") +
    ggraph::geom_edge_link(ggplot2::aes(edge_width = .data$weight),
                           colour = "grey70", alpha = 0.55) +
    ggraph::geom_node_point(ggplot2::aes(size = .data$Count,
                                         fill = .data$neglog_p),
                            shape = 21, colour = "grey30", stroke = 0.3) +
    ggraph::geom_node_text(ggplot2::aes(label = .data$label), repel = TRUE,
                           size = 2.6, lineheight = 0.9, max.overlaps = Inf,
                           seed = 42, bg.colour = "white", bg.r = 0.12,
                           # Without a leader line a pushed-away label cannot be
                           # matched back to its node in a graph this dense.
                           min.segment.length = 0, segment.colour = "grey55",
                           segment.size = 0.2, box.padding = 0.45,
                           point.padding = 0.15) +
    ggraph::scale_edge_width_continuous(range = c(0.2, 2), name = "Overlap") +
    ggplot2::scale_size_continuous(range = c(2.5, 9), name = "Gene count") +
    # -log10 FDR is one-sided: the package's sequential significance ramp.
    ggplot2::scale_fill_gradientn(colours = .sig_ramp(),
                                  name = expression(-log[10] ~ FDR)) +
    ggplot2::guides(fill = .colourbar(barheight = 5),
                    size = ggplot2::guide_legend(
                      override.aes = list(fill = "grey60"))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "Enrichment map",
                  subtitle = sprintf(
                    "Top %d %s; edges join terms sharing >= %.0f%% of the smaller gene set",
                    n_terms, .plural("term", n_terms), 100 * min_similarity)) +
    .theme_network()

  side <- min(9.5, max(6.5, 5 + 0.12 * n_terms))
  return(.save_plot_if_requested(p, save_path, width = side + 1.6, height = side))
}


#' Plot GSEA Results as Ridge Plot
#'
#' One density ridge per enriched gene set, showing how the ranking metric is
#' distributed over that set's core enrichment genes.
#'
#' @param gsea_result gseaResult object from \code{\link{st_gsea}}
#' @param top_n Number of top gene sets to display (default: 15)
#' @param core_only Use only the core enrichment (leading-edge) genes of each
#'   set (default \code{TRUE}). Set \code{FALSE} to use every member gene.
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @details
#' A ridge plot needs a distribution per row. The gene sets are ranked by
#' \code{abs(NES)}, but each ridge is the density of the ranking statistic
#' (log2 fold change) across that set's genes, so a set shifted to the right
#' is up-regulated in the contrast and a broad ridge is a heterogeneous set.
#' Plotting one NES value per set instead -- a single number has no density --
#' produces an empty panel.
#'
#' @examples
#' \dontrun{
#' gsea_result <- st_gsea(gene_list)
#' plot_st_ridgeplot(gsea_result, top_n = 10)
#' }
#'
plot_st_ridgeplot <- function(gsea_result, top_n = 15, core_only = TRUE,
                        save_path = NULL) {

  .check_package("ggplot2")
  .check_package("ggridges")

  if (is.null(gsea_result) || nrow(gsea_result) == 0) {
    stop("gsea_result is empty", call. = FALSE)
  }

  df <- as.data.frame(gsea_result)
  df <- utils::head(df[order(abs(df$NES), decreasing = TRUE), , drop = FALSE], top_n)

  gene_list <- gsea_result@geneList
  gene_sets <- gsea_result@geneSets

  ridge_df <- do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
    id <- df$ID[i]
    genes <- if (isTRUE(core_only) && !is.null(df$core_enrichment)) {
      strsplit(df$core_enrichment[i], "/", fixed = TRUE)[[1]]
    } else {
      gene_sets[[id]]
    }
    # setReadable() rewrites core_enrichment to symbols while geneList stays on
    # the original ids, so fall back to the raw set membership when the readable
    # names do not resolve.
    vals <- gene_list[intersect(genes, names(gene_list))]
    if (length(vals) < 3L) vals <- gene_list[intersect(gene_sets[[id]], names(gene_list))]
    if (length(vals) < 3L) return(NULL)
    data.frame(set = df$Description[i], value = as.numeric(vals),
               NES = df$NES[i], p_adjust = df$p.adjust[i],
               stringsAsFactors = FALSE)
  }))

  if (is.null(ridge_df) || nrow(ridge_df) == 0) {
    stop("No gene set retained enough ranked genes to draw a density.", call. = FALSE)
  }

  # Order the rows by NES so the panel reads as a gradient, and wrap the long
  # MSigDB/GO descriptions instead of letting them run off the device.
  set_order <- unique(ridge_df[order(ridge_df$NES), "set"])
  ridge_df$set <- factor(ridge_df$set, levels = set_order)
  levels(ridge_df$set) <- .wrap_axis_labels(levels(ridge_df$set), width = 40,
                                            max_lines = 2)

  # A diverging fill is only honest when the NES actually change sign; then
  # it is centred on 0 with symmetric limits. On a one-sided ranking every set
  # scores the same way, and centring the ramp on white made a set at
  # NES = -4.8 look unenriched next to one at -5.5: use the matching half of
  # the package RdBu ramp instead.
  nes_rng <- range(ridge_df$NES, na.rm = TRUE)
  diverging <- nes_rng[1] < 0 && nes_rng[2] > 0
  fill_scale <- if (diverging) {
    m <- max(abs(nes_rng))
    scale_fill_spaomni_c(name = "NES", limits = c(-m, m))
  } else if (nes_rng[2] <= 0) {
    ggplot2::scale_fill_gradientn(colours = .div_ramp_colours[1:5], name = "NES")
  } else {
    ggplot2::scale_fill_gradientn(colours = .div_ramp_colours[7:11], name = "NES")
  }

  # The zero line only belongs on the panel when the ranking metric crosses it;
  # on an all-positive ranking it just padded the axis with empty space.
  val_rng <- range(ridge_df$value, na.rm = TRUE)
  zero_line <- if (val_rng[1] < 0 && val_rng[2] > 0) {
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey45", linewidth = 0.3)
  } else NULL

  p <- ggplot2::ggplot(ridge_df,
                       ggplot2::aes(x = .data$value, y = .data$set,
                                    fill = .data$NES)) +
    ggridges::geom_density_ridges(scale = 1.5, alpha = 0.9, colour = "grey25",
                                  linewidth = 0.25, rel_min_height = 0.01) +
    zero_line +
    fill_scale +
    ggplot2::guides(fill = .colourbar()) +
    # Room above the top ridge, which extends 1.5 rows above its baseline.
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.25, 1.4))) +
    theme_spaomni() +
    ggplot2::labs(
      title = "GSEA leading-edge distributions",
      # Bare pipes render as plain uprights on the PNG device, so "|NES|" comes
      # out looking like the word "INESI".
      subtitle = sprintf("Top %d gene %s by absolute NES%s",
                         length(set_order), .plural("set", length(set_order)),
                         if (isTRUE(core_only)) "; core enrichment genes only" else ""),
      x = "Ranking statistic", y = NULL
    ) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(lineheight = 0.9, vjust = 0)
    )

  lv <- levels(ridge_df$set)
  two_line <- any(grepl("\n", lv, fixed = TRUE))
  return(.save_plot_if_requested(
    p, save_path,
    width = min(12, max(6.5, .text_width_in(lv) + 4.6)),
    height = .discrete_axis_height(length(lv), per_row = if (two_line) 0.42 else 0.34,
                                   base = 2.1, max = 11)))
}


#' Plot Pathway Scores as Violin Plot
#'
#' Creates violin plots comparing pathway scores across groups.
#'
#' @param obj Seurat object with pathway scores in metadata
#' @param pathway_scores A score matrix of observations by pathways -- what
#'   \code{\link{st_gsva}} returns, transposed -- or a character vector naming
#'   pathway columns already present in \code{obj@meta.data}.
#' @param group_by Column name for grouping (default: "seurat_clusters")
#' @param top_n Number of pathways to plot (default: 6)
#'
#' @param save_path Character or NULL. File path to save the plot (e.g.,
#'   \code{"output/fig.png"}). If \code{NULL} (default), the plot is not saved.
#' @return ggplot2 plot object
#' @export
#'
#' @examples
#' \dontrun{
#' gsva_scores <- st_gsva(seurat_obj, collection = "H")
#' plot_st_pathway_violin(seurat_obj, t(gsva_scores), group_by = "celltype")
#' }
#'
plot_st_pathway_violin <- function(
    obj,
    pathway_scores,
    group_by = "seurat_clusters",
    top_n = 6,
                        save_path = NULL) {

  obj <- .validate_seurat(obj)

  .check_package("ggplot2")
  .check_package("reshape2")

  if (!group_by %in% colnames(obj@meta.data)) {
    stop(sprintf("Column '%s' not found in metadata", group_by), call. = FALSE)
  }

  # A GSVA result is a matrix, not a set of column names. Requiring the caller
  # to copy it into the metadata first made the function report the scores
  # themselves as "columns not found".
  resolved <- .pathway_score_columns(obj, pathway_scores, top_n = top_n)
  obj <- resolved$obj

  df <- obj@meta.data[, c(group_by, resolved$cols), drop = FALSE]
  df_melt <- reshape2::melt(df, id.vars = group_by, variable.name = "pathway",
                            value.name = "score")
  colnames(df_melt)[1] <- "group"
  # resolved$labels are the matrix's own column names, which for a Hallmark or
  # KEGG collection are shouted underscore-delimited identifiers
  # ("HALLMARK_TNFA_SIGNALING_VIA_NFKB"). Strip the collection prefix and set
  # them as words, the way the strip of a published panel reads.
  facet_lab <- .pretty_gene_set(resolved$labels)
  df_melt$pathway <- factor(
    facet_lab[match(as.character(df_melt$pathway), resolved$cols)],
    levels = facet_lab)
  df_melt <- df_melt[!is.na(df_melt$group), , drop = FALSE]

  # Same colours and order as every other figure of this grouping.
  grp_cols <- .resolve_spaomni_colors(obj, group_by)
  grp_cols <- grp_cols[names(grp_cols) %in% as.character(df_melt$group)]
  df_melt$group <- factor(as.character(df_melt$group), levels = names(grp_cols))

  # Facet grid sized from the number of groups: each panel needs room for its
  # violins and the rotated group names live only under the bottom row.
  n_grp <- length(grp_cols)
  n_path <- nlevels(df_melt$pathway)
  panel_w <- max(2.6, 0.2 * n_grp + 0.6)
  # Close to a square grid, but never wider than ~11 in.
  ncol <- max(1L, min(n_path, ceiling(sqrt(n_path)),
                      floor(11 / (panel_w + 0.15))))
  nrow <- ceiling(n_path / ncol)
  x_text <- .x_text_fit(names(grp_cols), panel_w)
  lab_h <- if (isTRUE(x_text$angle == 45)) {
    0.72 * .text_width_in(names(grp_cols)) + 0.1
  } else 0.3

  # Create plot
  p <- ggplot2::ggplot(df_melt, ggplot2::aes(x = .data$group, y = .data$score,
                                             fill = .data$group)) +
    ggplot2::geom_violin(alpha = 0.8, scale = "width", linewidth = 0.25,
                         colour = "grey25") +
    ggplot2::facet_wrap(~pathway, scales = "free_y", ncol = ncol,
                        labeller = ggplot2::label_wrap_gen(width = 30)) +
    ggplot2::scale_fill_manual(values = grp_cols, guide = "none") +
    theme_spaomni() +
    ggplot2::theme(
      axis.text.x = x_text,
      strip.text = ggplot2::element_text(lineheight = 1.0)
    ) +
    ggplot2::labs(
      title = "Pathway score distribution across groups",
      subtitle = sprintf("%d %s, grouped by %s; each panel on its own scale",
                         length(unique(df_melt$pathway)),
                         .plural("pathway", length(unique(df_melt$pathway))),
                         .lower_first(.pretty_label(group_by))),
      # The subtitle names the grouping and every tick is one of its levels, so
      # a raw column name as the axis title says it a third time.
      x = NULL,
      y = "Pathway score"
    )

  return(.save_plot_if_requested(
    p, save_path,
    width = ncol * (panel_w + 0.15) + 0.9,
    height = nrow * 2.6 + lab_h + 1.1))
}
