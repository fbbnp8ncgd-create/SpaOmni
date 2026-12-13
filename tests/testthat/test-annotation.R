test_that("get_top_markers extracts top genes per cluster", {
  markers <- data.frame(
    cluster = rep(c("0", "1"), each = 5),
    gene = paste0("G", 1:10),
    p_val_adj = rep(0.001, 10),
    avg_log2FC = seq(1, 2, length.out = 10)
  )

  top2 <- get_top_markers(markers, top_n = 2)
  expect_equal(nrow(top2), 4)
  expect_true("gene" %in% colnames(top2))
})

test_that("annotate_celltypes writes celltype column", {
  set.seed(1)
  counts <- matrix(rpois(200, 8), nrow = 20, ncol = 10)
  rownames(counts) <- paste0("Gene", 1:20)
  colnames(counts) <- paste0("Spot", 1:10)
  coords <- data.frame(x = runif(10), y = runif(10), row.names = colnames(counts))

  obj <- load_st_data(counts = counts, coords = coords)
  obj$seurat_clusters <- factor(rep(c(0, 1), each = 5))

  obj <- annotate_celltypes(
    obj,
    cluster_ids = c(0, 1),
    celltype_labels = c("TypeA", "TypeB")
  )

  expect_true("celltype" %in% colnames(obj@meta.data))
  expect_equal(length(unique(obj$celltype)), 2)
})

test_that("proportion rows are normalised and entropy is scaled to [0, 1]", {
  mat <- matrix(c(2, 0, 0,
                  1, 1, 1,
                  0, 0, 0), nrow = 3, byrow = TRUE,
                dimnames = list(paste0("Spot", 1:3), c("A", "B", "C")))

  norm <- SpaOmni:::.normalize_prop_rows(mat)
  expect_equal(unname(rowSums(norm)), rep(1, 3))
  expect_equal(unname(norm[3, ]), rep(1 / 3, 3))  # all-zero row -> uniform

  ent <- SpaOmni:::.prop_entropy(norm)
  expect_length(ent, 3)
  expect_true(all(ent >= 0 & ent <= 1))
  expect_equal(ent[1], 0)  # pure spot
  expect_equal(ent[2], 1)  # fully mixed spot
})

test_that(".get_deconv_props errors without a deconvolution result", {
  set.seed(1)
  counts <- matrix(rpois(200, 8), nrow = 20, ncol = 10)
  rownames(counts) <- paste0("Gene", 1:20)
  colnames(counts) <- paste0("Spot", 1:10)
  coords <- data.frame(x = runif(10), y = runif(10), row.names = colnames(counts))

  obj <- load_st_data(counts = counts, coords = coords)
  expect_error(SpaOmni:::.get_deconv_props(obj), "st_deconvolute")
})
