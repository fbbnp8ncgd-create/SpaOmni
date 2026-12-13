make_toy_cnv_matrix <- function() {
  set.seed(42)
  genes <- paste0("G", 1:20)
  spots <- paste0("Spot", 1:6)
  mat <- matrix(stats::rnorm(20 * 6, mean = 1, sd = 0.08), nrow = 20, ncol = 6)
  rownames(mat) <- genes
  colnames(mat) <- spots
  mat
}

make_toy_gene_order <- function(genes, tmpdir = tempdir()) {
  chr <- rep(c("chr1", "chr2"), length.out = length(genes))
  start <- seq(1000, by = 5000, length.out = length(genes))
  df <- data.frame(gene = genes, chr = chr, start = start, stop = start + 1000)
  path <- file.path(tmpdir, "gene_order_test.txt")
  utils::write.table(df, path, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
  path
}

make_toy_st_for_cnv <- function(cnv_mat) {
  set.seed(1)
  n <- ncol(cnv_mat)
  counts <- matrix(stats::rpois(30 * n, 10), nrow = 30)
  rownames(counts) <- paste0("GeneX", 1:30)
  colnames(counts) <- colnames(cnv_mat)
  coords <- data.frame(
    x = runif(n, 0, 50),
    y = runif(n, 0, 50),
    row.names = colnames(cnv_mat)
  )
  obj <- load_st_data(counts = counts, coords = coords)
  obj$celltype <- sample(c("Ref", "Tumor", "Other"), n, replace = TRUE)
  obj
}

test_that("st_cnv_score abs_mean computes mean absolute deviation", {
  skip_if_not_installed("Seurat")
  mat <- make_toy_cnv_matrix()
  obj <- make_toy_st_for_cnv(mat)
  scores <- st_cnv_score(obj, cnv_result = list(cnv_matrix = mat), method = "abs_mean")
  expect_equal(unname(scores["Spot1"]), mean(abs(mat[, "Spot1"] - 1)))
  expect_length(scores, ncol(mat))
})

test_that("check_cnv_signal_strength warns on compressed values", {
  mat <- matrix(1, nrow = 5, ncol = 5)
  expect_warning(
    SpaOmni:::.check_cnv_signal_strength(mat),
    "CNV signal appears weak"
  )
})

test_that("format_cnv_chr_label produces Chr-prefixed labels", {
  expect_equal(
    SpaOmni:::.format_cnv_chr_label(c("chr1", "chr2", "chrX", "chrM")),
    c("Chr1", "Chr2", "ChrX", "ChrM")
  )
})

test_that("order_cnv_matrix_genomic sorts genes by chromosome", {
  mat <- make_toy_cnv_matrix()
  path <- make_toy_gene_order(rownames(mat))
  res <- SpaOmni:::.order_cnv_matrix_genomic(mat, gene_order_file = path)
  expect_equal(nrow(res$matrix), nrow(mat))
  expect_true(is.factor(res$chr_split))
  # make_toy_gene_order() alternates chr1/chr2 across G1..G20; sorting by
  # genomic position must therefore group them, not preserve the input order.
  expect_equal(as.character(res$chr_split),
               rep(c("chr1", "chr2"), each = nrow(mat) / 2))
  expect_equal(rownames(res$matrix),
               c(paste0("G", seq(1, 19, by = 2)), paste0("G", seq(2, 20, by = 2))))
})

test_that("plot_st_cnv_heatmap preserves genomic order without row clustering", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  mat <- make_toy_cnv_matrix()
  path <- make_toy_gene_order(rownames(mat))
  obj <- make_toy_st_for_cnv(mat)
  hm <- plot_st_cnv_heatmap(
    mat,
    gene_order_file = path,
    obj = obj,
    annotation_col = "celltype",
    cluster_rows = FALSE,
    cluster_columns = FALSE
  )
  expect_true(methods::is(hm, "Heatmap"))
})

test_that("plot_st_cnv_score_spatial writes scores to object attribute", {
  skip_if_not_installed("ggplot2")
  mat <- make_toy_cnv_matrix()
  obj <- make_toy_st_for_cnv(mat)
  p <- plot_st_cnv_score_spatial(
    obj,
    cnv_matrix = mat,
    write_scores = TRUE
  )
  expect_s3_class(p, "ggplot")
  updated <- attr(p, "object")
  expect_true("cnv_score" %in% colnames(updated@meta.data))
})

test_that("plot_st_cnv_score_boxplot runs with annotation groups", {
  skip_if_not_installed("ggplot2")
  mat <- make_toy_cnv_matrix()
  obj <- make_toy_st_for_cnv(mat)
  p <- plot_st_cnv_score_boxplot(
    obj,
    cnv_matrix = mat,
    annotation_col = "celltype"
  )
  expect_s3_class(p, "ggplot")
})
