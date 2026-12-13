test_that("st_wgcna standard path returns color modules and datExpr", {
  skip_if_not_installed("WGCNA")

  set.seed(42)
  n_genes <- 60
  n_cells <- 40
  counts <- matrix(rpois(n_genes * n_cells, 8), nrow = n_genes, ncol = n_cells)
  rownames(counts) <- paste0("Gene", seq_len(n_genes))
  colnames(counts) <- paste0("Cell", seq_len(n_cells))
  coords <- data.frame(
    x = runif(n_cells),
    y = runif(n_cells),
    row.names = colnames(counts)
  )

  obj <- load_st_data(counts = counts, coords = coords)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = 40, verbose = FALSE)

  result <- st_wgcna(
    obj,
    n_genes = 40,
    soft_power = 6,
    min_module_size = 10,
    method = "WGCNA",
    max_cells = n_cells
  )

  expect_s3_class(result, "st_wgcna")
  expect_equal(result$method, "WGCNA")
  expect_true(!is.null(result$datExpr))
  expect_equal(nrow(result$datExpr), n_cells)
  expect_true(all(c("gene", "module", "module_label") %in% colnames(result$module_assignments)))
  expect_true(all(grepl("^[a-z]+$", unique(result$module_assignments$module))))
})

test_that("st_hub_genes computes kME from datExpr", {
  skip_if_not_installed("WGCNA")

  set.seed(1)
  dat_expr <- matrix(rnorm(30 * 20), nrow = 30, ncol = 20)
  colnames(dat_expr) <- paste0("G", seq_len(20))
  rownames(dat_expr) <- paste0("C", seq_len(30))

  module_colors <- rep("blue", 10)
  module_colors <- c(module_colors, rep("turquoise", 10))
  names(module_colors) <- colnames(dat_expr)
  ME <- matrix(rnorm(30), ncol = 1, dimnames = list(rownames(dat_expr), "blue"))

  wgcna_result <- list(
    module_assignments = data.frame(
      gene = colnames(dat_expr),
      module = module_colors,
      module_label = module_colors,
      stringsAsFactors = FALSE
    ),
    eigengenes = ME,
    datExpr = dat_expr,
    adjacency = matrix(runif(20 * 20), nrow = 20, dimnames = list(colnames(dat_expr), colnames(dat_expr))),
    modules_table = NULL
  )
  class(wgcna_result) <- c("st_wgcna", "list")

  hubs <- st_hub_genes(wgcna_result, module = "blue", top_n = 5)
  expect_equal(nrow(hubs), 5)
  expect_true(all(!is.na(hubs$kME)))
  expect_true(all(hubs$kME >= 0 & hubs$kME <= 1))
})

test_that("st_feature_correlation uses genes as matrix rows", {
  skip_if_not_installed("Seurat")

  set.seed(42)
  counts <- matrix(rpois(200, 8), nrow = 20, ncol = 10)
  rownames(counts) <- paste0("Gene", 1:20)
  colnames(counts) <- paste0("Spot", 1:10)
  coords <- data.frame(x = runif(10), y = runif(10), row.names = colnames(counts))

  obj <- load_st_data(counts = counts, coords = coords)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)

  result <- st_feature_correlation(obj, features1 = c("Gene1", "Gene2"), method = "pearson")
  expect_equal(nrow(result), 4)
  expect_true(all(is.finite(result$correlation)))
})

test_that("st_wgcna selects genes from the requested assay", {
  skip_if_not_installed("WGCNA")
  skip_if_not_installed("Seurat")

  set.seed(42)
  counts <- matrix(rpois(500, 5), nrow = 50, ncol = 10)
  rownames(counts) <- paste0("Gene", 1:50)
  colnames(counts) <- paste0("Spot", 1:10)
  coords <- data.frame(x = runif(10), y = runif(10), row.names = colnames(counts))
  obj <- load_st_data(counts = counts, coords = coords)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = 20, verbose = FALSE)

  result <- st_wgcna(obj, n_genes = 20, soft_power = 6, min_module_size = 5,
                     method = "WGCNA", max_cells = 10)
  expect_true(all(result$module_assignments$gene %in% rownames(obj)))
  expect_lte(ncol(result$datExpr), 20)
})
