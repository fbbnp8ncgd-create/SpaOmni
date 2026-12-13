#' SpaOmni shared namespace imports
#'
#' @name spaomni-imports
#' @keywords internal
#' @importFrom grDevices colorRampPalette
#' @importFrom methods slot
#' @importFrom rlang .data
#' @importFrom stats aggregate as.dist cor na.omit quantile sd setNames var xtabs
#' @importFrom utils head
NULL

# Column names referenced by non-standard evaluation inside ggplot2 `aes()`,
# dplyr verbs and scatterpie. They are data columns, not objects, so
# `R CMD check` would otherwise report them as undefined global variables.
utils::globalVariables(c(
  "Cluster", "Correlation", "Count", "Description", "Dim1", "Dim2",
  "Expression", "Feature", "GeneRatio", "Group", "ID", "NES", "Pair",
  "Protein", "SP", "SP_Domain", "SP_Niche", "ST", "ST_Domain", "ST_Niche",
  "UMAP1", "UMAP2", "UMAP_1", "UMAP_2", "Value", "assoc_var", "avg_log2FC",
  "cell_pair", "cell_type", "clone", "cluster", "cnv_score", "coexpr",
  "color", "confidence", "consistency", "count", "description", "distance",
  "domain", "dx", "dy", "eigengene", "enrichment", "expr", "expression",
  "feature",
  "fold_enrichment", "fraction", "from", "gene", "gene_set", "group",
  "interaction_score", "interaction_strength", "label", "latent_time",
  "ligand_expr", "log10_padj", "log2_oe_ratio", "malignancy", "mean_expr",
  "mean_silhouette", "modality", "module", "n_cells", "n_domains", "n_spots",
  "name",
  "neighbor_type", "niche", "pair", "pair_name", "pathway", "pct_expr",
  "percentage", "position", "prop", "proportion", "pseudotime",
  "pseudotime_bin", "pvalue", "radius", "receptor_expr", "resolution",
  "score", "se_silhouette", "sender", "significant", "silhouette", "source",
  "source_domain", "source_niche", "spliced", "spot", "statistic", "stratum",
  "strength", "target",
  "target_domain", "target_niche", "to", "type", "unspliced", "value",
  "weight", "x", "x0", "x1", "xend", "y", "y0", "y1", "yend", "z"
))
