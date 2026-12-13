# Tests for the spatial proteomics (SP) module using a toy Akoya assay object.
# These verify that every SP function is assay-adaptive (assay = "Akoya"),
# aligns cell-level data by ID, standardises coordinates to x/y, and produces
# plots that can be saved.

# ---------------------------------------------------------------------------
# Toy object builder: an "Akoya" spatial proteomics Seurat object.
# ---------------------------------------------------------------------------
make_toy_sp <- function(n_cells = 60, seed = 1, assay = "Akoya") {
  set.seed(seed)
  proteins <- c("CD3D", "CD3E", "CD4", "CD8A", "CD19", "MS4A1",
                "CD68", "CD14", "PDCD1", "CD274", "FOXP3", "KRT8")
  n_prot <- length(proteins)

  # cells x proteins count-like matrix
  mat <- matrix(stats::rpois(n_cells * n_prot, lambda = 20),
                nrow = n_cells, ncol = n_prot)
  rownames(mat) <- paste0("Cell_", seq_len(n_cells))
  colnames(mat) <- proteins

  # Give three "cell type" blocks distinct marker highs to make annotation work.
  third <- floor(n_cells / 3)
  mat[seq_len(third), c("CD3D", "CD3E", "CD8A")] <-
    mat[seq_len(third), c("CD3D", "CD3E", "CD8A")] + 60
  mat[(third + 1):(2 * third), c("CD19", "MS4A1")] <-
    mat[(third + 1):(2 * third), c("CD19", "MS4A1")] + 60
  mat[(2 * third + 1):n_cells, c("CD68", "CD14")] <-
    mat[(2 * third + 1):n_cells, c("CD68", "CD14")] + 60

  coords <- data.frame(
    x = runif(n_cells, 0, 100),
    y = runif(n_cells, 0, 100),
    row.names = rownames(mat)
  )

  obj <- load_sp_data(protein_matrix = mat, coords = coords, assay = assay)
  # A manual grouping so cluster-level functions do not require dimred.
  obj@meta.data$manual_cluster <- factor(rep(c("A", "B", "C"),
                                             length.out = ncol(obj)))
  obj
}

toy_markers <- list(
  T_cell     = c("CD3D", "CD3E", "CD8A"),
  B_cell     = c("CD19", "MS4A1"),
  Macrophage = c("CD68", "CD14")
)

# ---------------------------------------------------------------------------

test_that("load_sp_data builds an Akoya object with x/y coordinates", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  expect_s4_class(obj, "Seurat")
  expect_true("Akoya" %in% names(obj@assays))
  expect_true(all(c("x", "y") %in% colnames(obj@meta.data)))
  expect_equal(ncol(obj), 60)
})

test_that("load_sp_data errors on mismatched cell IDs (strict alignment)", {
  skip_if_not_installed("Seurat")
  set.seed(2)
  mat <- matrix(stats::rpois(20 * 5, 10), nrow = 20)
  rownames(mat) <- paste0("Cell_", 1:20)
  colnames(mat) <- paste0("P", 1:5)
  coords <- data.frame(x = runif(20), y = runif(20),
                       row.names = paste0("OTHER_", 1:20))
  expect_error(load_sp_data(protein_matrix = mat, coords = coords,
                            assay = "Akoya"),
               regexp = "cell ID|overlapping")
})

test_that("imagecol/imagerow map to x/y (direction correct)", {
  skip_if_not_installed("Seurat")
  set.seed(3)
  mat <- matrix(stats::rpois(10 * 4, 10), nrow = 10)
  rownames(mat) <- paste0("Cell_", 1:10)
  colnames(mat) <- paste0("P", 1:4)
  coords <- data.frame(imagecol = 1:10, imagerow = 101:110,
                       row.names = rownames(mat))
  obj <- load_sp_data(protein_matrix = mat, coords = coords, assay = "Akoya")
  expect_equal(obj@meta.data$x, as.numeric(1:10))     # x = imagecol
  expect_equal(obj@meta.data$y, as.numeric(101:110))  # y = imagerow
})

test_that("sp_qc adds assay-specific QC columns", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_qc(obj, assay = "Akoya")
  expect_true("nCount_Akoya" %in% colnames(obj@meta.data))
  expect_true("nFeature_Akoya" %in% colnames(obj@meta.data))
  expect_true(!is.null(obj@misc$spaomni$sp_steps$sp_qc))
})

test_that("sp_filter uses assay-specific QC columns", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_qc(obj, assay = "Akoya")
  n0 <- ncol(obj)
  obj <- sp_filter(obj, assay = "Akoya", min_counts = 1, min_proteins = 1)
  expect_true(ncol(obj) <= n0)
  expect_s4_class(obj, "Seurat")
})

test_that("sp_normalize defaults to arcsinh and writes the data layer", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  expect_equal(obj@misc$spaomni$sp_steps$sp_normalize$params$method, "arcsinh")
  d <- .get_sp_expression(obj, assay = "Akoya", layer = "data")
  expect_equal(ncol(d), ncol(obj))
})

test_that("sp_dimred runs with assay-specific reductions", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("uwot")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- suppressWarnings(sp_dimred(obj, assay = "Akoya", npcs = 10,
                                    dims = 1:5, n_neighbors = 10))
  expect_true(any(grepl("pca", Seurat::Reductions(obj))))
  expect_true("seurat_clusters" %in% colnames(obj@meta.data))
})

test_that("sp_annotate_markers works at cell and cluster level (Akoya)", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")

  obj <- sp_annotate_markers(obj, toy_markers, assay = "Akoya", level = "cell")
  expect_true(all(c("sp_cell_type", "sp_cell_type_score",
                    "sp_cell_type_confidence") %in% colnames(obj@meta.data)))

  obj <- sp_annotate_markers(obj, toy_markers, assay = "Akoya",
                             level = "cluster", group_by = "manual_cluster")
  expect_true("sp_cell_type" %in% colnames(obj@meta.data))
})

test_that("sp_define_niche stores config in misc$sp_niche (Akoya)", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("FNN")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_annotate_markers(obj, toy_markers, assay = "Akoya", level = "cell")
  obj <- sp_define_niche(obj, group_by = "sp_cell_type", assay = "Akoya",
                         graph = "knn", k = 8, method = "kmeans", n_niches = 3)
  expect_true("sp_niche" %in% colnames(obj@meta.data))
  expect_equal(obj@misc$sp_niche$assay, "Akoya")
  expect_true(!is.null(obj@misc$sp_niche$embedding))
})

test_that("sp_define_niche rejects invalid k and weights", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_annotate_markers(obj, toy_markers, assay = "Akoya", level = "cell")
  expect_error(sp_define_niche(obj, group_by = "sp_cell_type", assay = "Akoya",
                               k = ncol(obj) + 1),
               regexp = "k")
  expect_error(sp_define_niche(obj, group_by = "sp_cell_type", assay = "Akoya",
                               comp_weight = 0, state_weight = 0,
                               motif_weight = 0),
               regexp = "weight")
})

test_that("sp_spatial_domain assigns domains named by cell (Akoya)", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_spatial_domain(obj, assay = "Akoya", method = "louvain_spatial",
                           k = 8)
  expect_true("sp_domain" %in% colnames(obj@meta.data))
  expect_equal(length(obj$sp_domain), ncol(obj))

  stats <- sp_domain_stats(obj)
  expect_true(all(c("domain", "n_cells", "area", "density") %in%
                    colnames(stats)))
})

test_that("sp_pathway_score is assay-adaptive and records found/missing", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  gs <- list(Tcell = c("CD3D", "CD3E", "CD8A"), Bcell = c("CD19", "MS4A1"))
  sc <- sp_pathway_score(obj, gene_sets = gs, assay = "Akoya")
  expect_true(is.matrix(sc))
  expect_equal(nrow(sc), ncol(obj))
  expect_false(is.null(attr(sc, "found")))
})

test_that("main SP plot functions return ggplot objects and can save (Akoya)", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ggplot2")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_annotate_markers(obj, toy_markers, assay = "Akoya", level = "cell")
  obj <- sp_spatial_domain(obj, assay = "Akoya", k = 8)

  p1 <- plot_sp_protein_spatial(obj, features = c("CD3D", "CD8A"),
                                assay = "Akoya")
  expect_s3_class(p1, "ggplot")

  p2 <- plot_sp_annotation_spatial(obj, group_by = "sp_cell_type")
  expect_s3_class(p2, "ggplot")

  p3 <- plot_sp_domain_spatial(obj)
  expect_s3_class(p3, "ggplot")

  tmp <- tempfile(fileext = ".png")
  plot_sp_domain_spatial(obj, save_path = tmp)
  expect_true(file.exists(tmp))
  unlink(tmp)
})

test_that("sp_spatial_domain kmeans_spatial avoids spatial graph", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp()
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_spatial_domain(obj, assay = "Akoya", method = "kmeans_spatial",
                           n_domains = 3, k = 8)
  expect_true("sp_domain" %in% colnames(obj@meta.data))
  expect_equal(length(unique(obj$sp_domain)), 3)
})

test_that("sp_spatial_domain fast kNN path handles 600 cells", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("FNN")
  obj <- make_toy_sp(n_cells = 600, seed = 42)
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_spatial_domain(obj, assay = "Akoya", method = "louvain_spatial", k = 8)
  expect_true("sp_domain" %in% colnames(obj@meta.data))
  expect_equal(length(obj$sp_domain), ncol(obj))
})

test_that(".sp_spatial_knn_idx returns valid neighbor indices", {
  skip_if_not_installed("FNN")
  set.seed(1)
  coords <- data.frame(x = runif(80), y = runif(80))
  k <- 5
  knn_idx <- .sp_spatial_knn_idx(coords, k = k)
  expect_equal(dim(knn_idx), c(80, k))
  expect_true(all(knn_idx >= 1L & knn_idx <= 80L))

  coords_large <- data.frame(x = runif(600), y = runif(600))
  knn_large <- .sp_spatial_knn_idx(coords_large, k = 8)
  expect_equal(dim(knn_large), c(600, 8))
})

test_that(".resolve_spatial_xy_meta fills x/y from X/Y aliases", {
  meta <- data.frame(
    x = c(1, NA, 3),
    y = c(10, NA, 30),
    X = c(100, 200, 300),
    Y = c(1000, 2000, 3000),
    row.names = c("A", "B", "C"),
    stringsAsFactors = FALSE
  )
  xy <- .resolve_spatial_xy_meta(meta)
  expect_equal(xy$x, c(1, 200, 3))
  expect_equal(xy$y, c(10, 2000, 30))
})

test_that(".ensure_spatial_xy writes resolved coordinates to metadata", {
  skip_if_not_installed("Seurat")
  obj <- make_toy_sp(n_cells = 20)
  obj$x[3:5] <- NA
  obj$y[3:5] <- NA
  obj$X <- obj$x
  obj$Y <- obj$y
  obj$X[3:5] <- c(11, 12, 13)
  obj$Y[3:5] <- c(21, 22, 23)

  obj2 <- .ensure_spatial_xy(obj)
  expect_false(any(is.na(obj2$x[3:5])))
  expect_false(any(is.na(obj2$y[3:5])))
  expect_equal(unname(obj2$x[3:5]), c(11, 12, 13))
  expect_equal(unname(obj2$y[3:5]), c(21, 22, 23))
})

test_that("plot_sp_domain_adjacency uses fast kNN without error", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("igraph")
  obj <- make_toy_sp(n_cells = 600, seed = 7)
  obj <- sp_normalize(obj, assay = "Akoya")
  obj <- sp_spatial_domain(obj, assay = "Akoya", k = 5)
  skip_if_not_installed("FNN")
  p <- plot_sp_domain_adjacency(obj, k = 5)
  expect_true(is.null(p) || inherits(p, "ggplot"))
})
