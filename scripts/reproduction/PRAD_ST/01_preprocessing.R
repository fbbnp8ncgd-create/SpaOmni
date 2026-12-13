# Load, QC, normalize, embed, and prepare the local composition graph.
source("00_setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

if (!file.exists(PATHS$h5ad)) {
  stop("Input not found: ", PATHS$h5ad)
}

qc_stats <- list()   # everything that ends up in the QC summary table

step("Loading the AnnData file through SpaOmni::load_st_data()")

# The original run used the direct hdf5r reader, not SeuratDisk.
stopifnot(requireNamespace("hdf5r", quietly = TRUE))
obj <- SpaOmni::load_st_data(file = PATHS$h5ad, format = "h5ad", assay = "Spatial")
cat(sprintf("  loaded: %d features x %d cells\n", nrow(obj), ncol(obj)))

qc_stats$n_cells_raw <- ncol(obj)
qc_stats$n_features_raw <- nrow(obj)
if (ncol(obj) != 186207L || nrow(obj) != 9984L) {
  warning("Input dimensions differ from the historical reference.")
}

step("Checking spatial coordinates")

stopifnot(all(c("x", "y") %in% colnames(obj@meta.data)))
xy_sd <- c(sd(obj$x), sd(obj$y))
cat(sprintf("  x: %.1f - %.1f um (sd %.1f)\n", min(obj$x), max(obj$x), xy_sd[1]))
cat(sprintf("  y: %.1f - %.1f um (sd %.1f)\n", min(obj$y), max(obj$y), xy_sd[2]))
if (any(xy_sd == 0)) {
  stop("Spatial coordinates are degenerate (zero variance).")
}

# Inspect the actual H5AD slot rather than relying on a converted reduction.
obsm_spatial_dead <- (function() {
  h5 <- hdf5r::H5File$new(PATHS$h5ad, mode = "r")
  on.exit(h5$close_all())
  if (!h5$exists("obsm/spatial")) NA else all(h5[["obsm/spatial"]]$read() == 0)
})()
stopifnot(all(c("X_coord", "Y_coord") %in% names(obj@meta.data)))
stopifnot(isTRUE(all.equal(as.numeric(obj$x), as.numeric(obj$X_coord))),
          isTRUE(all.equal(as.numeric(obj$y), as.numeric(obj$Y_coord))),
          all(is.finite(obj$x)), all(is.finite(obj$y)))
if (!isTRUE(obsm_spatial_dead)) warning("obsm/spatial is not the reference all-zero slot.")
qc_stats$obsm_spatial_all_zero <- obsm_spatial_dead


stopifnot(all(c("cellsubtypes", "celltypes") %in% colnames(obj@meta.data)))
obj$cell_type <- as.character(obj$cellsubtypes)   # 11 published subtypes
obj$cell_class <- as.character(obj$celltypes)     # 6 published lineages

cat("\n  published cell subtypes (obs/cellsubtypes):\n")
print(sort(table(obj$cell_type), decreasing = TRUE))
qc_stats$n_cell_subtypes <- length(unique(obj$cell_type))
stopifnot(qc_stats$n_cell_subtypes == 11L)

step("Separating control probes from real genes")

ctrl_patterns <- c(
  negative_control_probe   = "^NegControlProbe",
  negative_control_codeword = "^NegControlCodeword",
  unassigned_codeword      = "^UnassignedCodeword",
  deprecated_codeword      = "^DeprecatedCodeword",
  intergenic_region        = "^Intergenic_Region"
)
feat <- rownames(obj)
is_ctrl <- Reduce(`|`, lapply(ctrl_patterns, function(p) grepl(p, feat)))

ctrl_tab <- data.frame(
  probe_class = c(names(ctrl_patterns), "real_gene"),
  n_features = c(vapply(ctrl_patterns, function(p) sum(grepl(p, feat)), integer(1)),
                 sum(!is_ctrl))
)
print(ctrl_tab)
write_tab(ctrl_tab, "S_qc_probe_classes")

counts <- GetAssayData(obj, assay = "Spatial", layer = "counts")
neg_idx <- grepl("^NegControlProbe|^NegControlCodeword|^Intergenic_Region", feat)
obj$nCount_control <- Matrix::colSums(counts[neg_idx, , drop = FALSE])
obj$pct_control <- 100 * obj$nCount_control /
  pmax(Matrix::colSums(counts), 1)

cat(sprintf("\n  negative-probe rate: median %.3f%%, mean %.3f%%, 99th pct %.3f%%\n",
            median(obj$pct_control), mean(obj$pct_control),
            quantile(obj$pct_control, 0.99)))
qc_stats$median_pct_control <- median(obj$pct_control)
qc_stats$n_control_features <- sum(is_ctrl)

obj <- subset(obj, features = feat[!is_ctrl])
rm(counts); invisible(gc())
cat(sprintf("  kept %d real genes\n", nrow(obj)))
qc_stats$n_features_genes <- nrow(obj)

step("Computing QC metrics with SpaOmni::st_qc()")

obj <- st_qc(obj, min_counts = 0, max_counts = Inf,
             min_features = 0, max_features = Inf, max_mt_pct = 100)

mt_genes <- grep("^MT-", rownames(obj), value = TRUE)
cat(sprintf("  mitochondrial genes on the panel: %d (percent.mt is uninformative)\n",
            length(mt_genes)))
qc_stats$n_mt_genes <- length(mt_genes)

qc_quant <- data.frame(
  metric = rep(c("nCount_Spatial", "nFeature_Spatial", "pct_control"), each = 7),
  quantile = rep(c("min", "1%", "5%", "50%", "95%", "99%", "max"), 3),
  value = c(
    quantile(obj$nCount_Spatial, c(0, .01, .05, .5, .95, .99, 1)),
    quantile(obj$nFeature_Spatial, c(0, .01, .05, .5, .95, .99, 1)),
    quantile(obj$pct_control, c(0, .01, .05, .5, .95, .99, 1))
  )
)
print(qc_quant)
write_tab(qc_quant, "S_qc_metric_quantiles")

MIN_COUNTS <- 20
MIN_FEATURES <- 10
MAX_COUNTS <- as.numeric(quantile(obj$nCount_Spatial, 0.999))

removed <- data.frame(
  criterion = c("nCount_Spatial < 20", "nFeature_Spatial < 10",
                sprintf("nCount_Spatial > %.0f (99.9th pct)", MAX_COUNTS)),
  n_cells = c(sum(obj$nCount_Spatial < MIN_COUNTS),
              sum(obj$nFeature_Spatial < MIN_FEATURES),
              sum(obj$nCount_Spatial > MAX_COUNTS))
)
print(removed)
write_tab(removed, "S_qc_filter_criteria")

step("Filtering with SpaOmni::st_filter()")

n_before <- ncol(obj)
obj <- st_filter(obj, min_counts = MIN_COUNTS, max_counts = MAX_COUNTS,
                 min_features = MIN_FEATURES, max_features = Inf,
                 max_mt_pct = 100)
cat(sprintf("  %d -> %d cells (%.2f%% removed)\n", n_before, ncol(obj),
            100 * (1 - ncol(obj) / n_before)))
qc_stats$n_cells_qc <- ncol(obj)
if (ncol(obj) != 178432L || nrow(obj) != 5027L || MAX_COUNTS != 1623) {
  warning("QC counts/threshold differ from the historical reference; inspect generated QC tables.")
}
qc_stats$pct_cells_removed <- 100 * (1 - ncol(obj) / n_before)

ct_qc <- obj@meta.data %>%
  group_by(cell_type) %>%
  summarise(n_cells = n(),
            median_counts = median(nCount_Spatial),
            median_genes = median(nFeature_Spatial),
            median_pct_control = median(pct_control),
            .groups = "drop") %>%
  arrange(desc(n_cells)) %>%
  as.data.frame()
print(ct_qc)
write_tab(ct_qc, "S_qc_by_celltype")

step("Normalising (LogNormalize) with SpaOmni::st_normalize()")
obj <- st_normalize(obj, method = "LogNormalize", scale_factor = 10000)

step("Selecting HVGs with SpaOmni::st_find_hvg()")
obj <- st_find_hvg(obj, nfeatures = 2000, method = "vst")
qc_stats$n_hvg <- length(VariableFeatures(obj))

step("PCA + UMAP with SpaOmni::st_dimred() (t-SNE and Louvain skipped)")
obj <- st_dimred(obj, npcs = 50, dims = 1:30, n_neighbors = 30,
                 seed = SEED, run_tsne = FALSE, run_clustering = FALSE)

obj[["Spatial"]]$scale.data <- NULL
invisible(gc())

step("Writing source data")

summary_df <- data.frame(
  item = names(qc_stats),
  value = vapply(qc_stats,
                 function(x) as.character(if (is.numeric(x)) round(x, 4) else x),
                 character(1)),
  row.names = NULL
)
print(summary_df)
write_tab(summary_df, "S_qc_summary")

cell_df <- data.frame(
  cell_id = colnames(obj),
  x = obj$x, y = obj$y,
  cell_type = obj$cell_type,
  cell_class = obj$cell_class,
  region_annotation = as.character(obj$region_annotation),
  nCount = obj$nCount_Spatial,
  nFeature = obj$nFeature_Spatial,
  pct_control = obj$pct_control
)
write_tab(cell_df, "cells_qc")

umap_df <- data.frame(cell_id = colnames(obj),
                      UMAP_1 = Embeddings(obj, "umap")[, 1],
                      UMAP_2 = Embeddings(obj, "umap")[, 2],
                      cell_type = obj$cell_type,
                      cell_class = obj$cell_class)
write_tab(umap_df, "umap_celltype")


# Original k=6 graph for K-scan coherence and local composition, not the MSGD k=15 graph.
step("Cell-type composition")

comp <- obj@meta.data %>%
  count(cell_class, cell_type, name = "n_cells") %>%
  mutate(pct = 100 * n_cells / sum(n_cells)) %>%
  arrange(desc(n_cells)) %>%
  as.data.frame()
print(comp)
write_tab(comp, "celltype_composition")


step("Cell type x pathologist region annotation")

xt <- as.data.frame.matrix(table(obj$cell_type, obj$region_annotation))
xt <- cbind(cell_type = rownames(xt), xt)
write_tab(xt, "celltype_by_region_annotation")
print(xt)

region_n <- obj@meta.data %>% count(region_annotation, name = "n_cells") %>%
  mutate(pct = 100 * n_cells / sum(n_cells)) %>% as.data.frame()
write_tab(region_n, "region_annotation_counts")


set.seed(SEED)
step("Building the k = 6 spatial neighbour graph (SpaOmni::st_build_spatial_network)")

K_CONTACT <- 6
obj <- st_build_spatial_network(obj, method = "knn", k = K_CONTACT)
net <- obj@misc$spatial_network
cat(sprintf("  %d edges over %d cells\n", nrow(net), ncol(obj)))

dq <- quantile(net$distance, c(0, .25, .5, .75, .95, .99, 1))
net_stats <- data.frame(
  statistic = c("n_cells", "k", "n_edges", names(dq)),
  value = c(ncol(obj), K_CONTACT, nrow(net), as.numeric(dq))
)
print(net_stats)
write_tab(net_stats, "S_spatial_network_stats")


step("Neighbourhood composition (SpaOmni::st_neighborhood_composition)")

obj <- st_neighborhood_composition(obj, group_by = "cell_type", network = net)
nb <- obj@misc$neighbor_composition

mean_nb <- t(vapply(sort(unique(obj$cell_type)), function(ct) {
  colMeans(nb[obj$cell_type == ct, , drop = FALSE])
}, numeric(ncol(nb))))
mean_nb_df <- data.frame(focal_cell_type = rownames(mean_nb),
                         as.data.frame(mean_nb), check.names = FALSE)
write_tab(mean_nb_df, "celltype_neighbor_composition")
cat("  mean neighbourhood composition (rows sum to 1):\n")
print(round(mean_nb, 3))

# Rolling checkpoint for the downstream stages.
saveRDS(obj, CHECKPOINT, compress = FALSE)
