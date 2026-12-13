test_that("load_st_data creates Seurat object from matrix and coords", {
  set.seed(42)
  counts <- matrix(rpois(500, 5), nrow = 50, ncol = 10)
  rownames(counts) <- paste0("Gene", 1:50)
  colnames(counts) <- paste0("Spot", 1:10)
  coords <- data.frame(x = runif(10), y = runif(10), row.names = colnames(counts))

  obj <- load_st_data(counts = counts, coords = coords)
  expect_s4_class(obj, "Seurat")
  expect_true("x" %in% colnames(obj@meta.data))
  expect_true("y" %in% colnames(obj@meta.data))
})

test_that("load_sp_data creates Seurat object with Protein assay", {
  set.seed(42)
  # load_sp_data expects cells as rows, proteins as columns
  protein <- matrix(rnorm(200, 5, 2), nrow = 10, ncol = 20)
  colnames(protein) <- paste0("Protein", 1:20)
  rownames(protein) <- paste0("Cell", 1:10)
  coords <- data.frame(x = runif(10), y = runif(10), row.names = rownames(protein))

  obj <- load_sp_data(protein_matrix = protein, coords = coords)
  expect_s4_class(obj, "Seurat")
  expect_true("Protein" %in% names(obj@assays))
})

test_that("st_qc adds QC metrics", {
  set.seed(42)
  counts <- matrix(rpois(5000, 10), nrow = 100, ncol = 50)
  rownames(counts) <- c(paste0("MT-", 1:5), paste0("Gene", 1:95))
  colnames(counts) <- paste0("Spot", 1:50)
  coords <- data.frame(x = runif(50), y = runif(50), row.names = colnames(counts))

  obj <- load_st_data(counts = counts, coords = coords)
  obj <- st_qc(obj)
  expect_true(methods::is(obj, "Seurat"))
  expect_true("percent.mt" %in% colnames(obj@meta.data))
  expect_true("nCount_Spatial" %in% colnames(obj@meta.data))
  expect_true("nFeature_Spatial" %in% colnames(obj@meta.data))
  expect_true("spaomni" %in% names(obj@misc))
  expect_true("qc_summary" %in% names(obj@misc$spaomni))
  expect_true(is.data.frame(obj@misc$spaomni$qc_summary))
})

# ---------------------------------------------------------------------------
# Visium input discovery: .h5 is optional, the mtx triplet is enough
# ---------------------------------------------------------------------------

.make_fake_visium <- function(dir, with_h5 = FALSE,
                              positions = c("v2", "v1", "none"),
                              gz = TRUE) {
  positions <- match.arg(positions)
  mtx <- file.path(dir, "filtered_feature_bc_matrix")
  dir.create(mtx, recursive = TRUE, showWarnings = FALSE)
  ext <- if (gz) ".gz" else ""
  for (f in c("matrix.mtx", "barcodes.tsv", "features.tsv")) {
    file.create(file.path(mtx, paste0(f, ext)))
  }
  if (with_h5) file.create(file.path(dir, "filtered_feature_bc_matrix.h5"))

  sp <- file.path(dir, "spatial")
  dir.create(sp, recursive = TRUE, showWarnings = FALSE)
  if (positions == "v2") {
    writeLines(c(
      "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres",
      "AAAC-1,1,0,0,100,200",
      "AAAG-1,1,0,1,110,220"
    ), file.path(sp, "tissue_positions.csv"))
  } else if (positions == "v1") {
    writeLines(c(
      "AAAC-1,1,0,0,100,200",
      "AAAG-1,1,0,1,110,220"
    ), file.path(sp, "tissue_positions_list.csv"))
  }
  dir
}

test_that(".find_visium_mtx_dir locates a MatrixMarket directory without .h5", {
  d <- .make_fake_visium(file.path(tempdir(), "visium_mtx_only"))
  on.exit(unlink(d, recursive = TRUE), add = TRUE)

  expect_null(.find_visium_h5(d))
  expect_equal(normalizePath(.find_visium_mtx_dir(d)),
               normalizePath(file.path(d, "filtered_feature_bc_matrix")))
  expect_true(.is_10x_mtx_dir(file.path(d, "filtered_feature_bc_matrix")))
  expect_false(.is_10x_mtx_dir(file.path(d, "spatial")))
})

test_that(".find_visium_h5 prefers the filtered matrix when present", {
  d <- .make_fake_visium(file.path(tempdir(), "visium_with_h5"), with_h5 = TRUE)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)

  expect_equal(basename(.find_visium_h5(d)), "filtered_feature_bc_matrix.h5")
})

test_that(".find_visium_mtx_dir accepts uncompressed triplets and genes.tsv", {
  d <- file.path(tempdir(), "visium_plain_mtx")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  for (f in c("matrix.mtx", "barcodes.tsv", "genes.tsv")) file.create(file.path(d, f))

  expect_true(.is_10x_mtx_dir(d))
  expect_equal(normalizePath(.find_visium_mtx_dir(d)), normalizePath(d))
})

test_that(".read_visium_positions reads both Space Ranger layouts", {
  for (variant in c("v2", "v1")) {
    d <- .make_fake_visium(file.path(tempdir(), paste0("visium_pos_", variant)),
                           positions = variant)
    xy <- .read_visium_positions(d)
    unlink(d, recursive = TRUE)

    expect_s3_class(xy, "data.frame")
    expect_equal(rownames(xy), c("AAAC-1", "AAAG-1"))
    # x is the pixel *column*, y the pixel *row*
    expect_equal(xy$x, c(200, 220))
    expect_equal(xy$y, c(100, 110))
  }
})

test_that(".read_visium_positions returns NULL when there is no spatial folder", {
  d <- file.path(tempdir(), "visium_no_spatial")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)

  expect_null(.find_visium_spatial_dir(d))
  expect_null(.read_visium_positions(d))
})

test_that(".coords_xy_from_df does not collapse x and y onto the same column", {
  v1 <- data.frame(tissue = 1, imagerow = c(10, 20), imagecol = c(30, 40),
                   row.names = c("a", "b"))
  xy <- .coords_xy_from_df(v1)
  expect_equal(xy$x, c(30, 40))
  expect_equal(xy$y, c(10, 20))

  v2 <- data.frame(x = c(1, 2), y = c(3, 4), cell = c("a", "b"),
                   stringsAsFactors = FALSE)
  rownames(v2) <- NULL
  xy2 <- .coords_xy_from_df(v2)
  expect_equal(rownames(xy2), c("a", "b"))
  expect_equal(xy2$x, c(1, 2))
  expect_equal(xy2$y, c(3, 4))

  expect_null(.coords_xy_from_df(data.frame(foo = 1, bar = 2)))
  expect_null(.coords_xy_from_df(NULL))
})

test_that(".detect_st_format picks visium_hd over visium for HD runs", {
  d <- .make_fake_visium(file.path(tempdir(), "visium_hd_run"))
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  dir.create(file.path(d, "binned_outputs", "square_008um"), recursive = TRUE,
             showWarnings = FALSE)

  expect_equal(.detect_st_format(d), "visium_hd")
})
