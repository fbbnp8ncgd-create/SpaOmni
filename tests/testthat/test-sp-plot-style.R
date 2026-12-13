# Tests for unified ST/SP plotting style and shared color palettes.

make_toy_st_for_palette <- function(n_cells = 30, seed = 10) {
  set.seed(seed)
  counts <- matrix(stats::rpois(50 * n_cells, lambda = 10), nrow = 50)
  rownames(counts) <- paste0("Gene", seq_len(50))
  colnames(counts) <- paste0("Cell_", seq_len(n_cells))
  coords <- data.frame(
    x = runif(n_cells, 0, 100),
    y = runif(n_cells, 0, 100),
    row.names = colnames(counts)
  )
  obj <- load_st_data(counts = counts, coords = coords)
  obj@meta.data$first_type <- sample(
    c("T_cell", "B_cell", "Macrophage", "Stromal"),
    n_cells,
    replace = TRUE
  )
  obj
}

make_toy_sp_for_palette <- function(n_cells = 30, seed = 11) {
  set.seed(seed)
  proteins <- c("CD3D", "CD3E", "CD19", "MS4A1", "CD68", "CD14")
  mat <- matrix(stats::rpois(n_cells * length(proteins), lambda = 20),
                nrow = n_cells, ncol = length(proteins))
  rownames(mat) <- paste0("Cell_", seq_len(n_cells))
  colnames(mat) <- proteins
  coords <- data.frame(
    x = runif(n_cells, 0, 100),
    y = runif(n_cells, 0, 100),
    row.names = rownames(mat)
  )
  obj <- load_sp_data(protein_matrix = mat, coords = coords, assay = "Akoya")
  obj@meta.data$sp_cell_type <- sample(
    c("T_cell", "B_cell", "Macrophage", "Epithelial"),
    n_cells,
    replace = TRUE
  )
  obj@meta.data$sp_niche <- sample(c("N1", "N2", "N3"), n_cells, replace = TRUE)
  obj@meta.data$sp_domain <- sample(c("D1", "D2"), n_cells, replace = TRUE)
  obj@meta.data$seurat_clusters <- sample(c("0", "1", "2"), n_cells, replace = TRUE)
  obj
}

test_that("make_shared_spaomni_palette assigns same color to shared cell types", {
  skip_if_not_installed("Seurat")
  st_obj <- make_toy_st_for_palette()
  sp_obj <- make_toy_sp_for_palette()

  shared_cols <- make_shared_spaomni_palette(
    st_obj, sp_obj,
    columns = c("first_type", "sp_cell_type")
  )

  expect_true(is.character(shared_cols))
  expect_true(!is.null(names(shared_cols)))
  overlap <- intersect(
    unique(as.character(st_obj@meta.data$first_type)),
    unique(as.character(sp_obj@meta.data$sp_cell_type))
  )
  expect_true(length(overlap) > 0)
  for (ct in overlap) {
    expect_true(ct %in% names(shared_cols))
  }
  expect_equal(length(unique(shared_cols[overlap])), length(overlap))
})

test_that("SP discrete plot functions accept shared colors without error", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("uwot")

  sp_obj <- make_toy_sp_for_palette()
  sp_obj <- sp_normalize(sp_obj, assay = "Akoya")
  sp_obj <- suppressWarnings(
    sp_dimred(sp_obj, assay = "Akoya", npcs = 5, dims = 1:3, n_neighbors = 10)
  )

  shared_cols <- make_shared_spaomni_palette(
    sp_obj, sp_obj,
    columns = c("sp_cell_type", "sp_cell_type")
  )

  expect_s3_class(
    plot_sp_spatial_cluster(sp_obj, group_by = "sp_cell_type", colors = shared_cols),
    "ggplot"
  )
  expect_s3_class(
    plot_sp_umap(sp_obj, group_by = "sp_cell_type", colors = shared_cols),
    "ggplot"
  )
  # `shared_cols` is keyed by cell type, so it is the wrong palette for the
  # domain and niche columns -- .resolve_spaomni_colors() is right to reject it.
  # Build a palette over the column actually being plotted instead.
  domain_cols <- make_shared_spaomni_palette(
    sp_obj, sp_obj,
    columns = c("sp_domain", "sp_domain")
  )
  niche_cols <- make_shared_spaomni_palette(
    sp_obj, sp_obj,
    columns = c("sp_niche", "sp_niche")
  )

  expect_s3_class(
    plot_sp_domain_spatial(sp_obj, domain_col = "sp_domain", colors = domain_cols),
    "ggplot"
  )
  expect_s3_class(
    plot_sp_niche_spatial(sp_obj, niche_col = "sp_niche", colors = niche_cols),
    "ggplot"
  )
})

test_that("a named palette missing a plotted group is rejected, not silently recycled", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ggplot2")

  sp_obj <- make_toy_sp_for_palette()
  celltype_cols <- make_shared_spaomni_palette(
    sp_obj, sp_obj,
    columns = c("sp_cell_type", "sp_cell_type")
  )

  expect_error(
    plot_sp_domain_spatial(sp_obj, domain_col = "sp_domain", colors = celltype_cols),
    "Missing colors for groups"
  )
})
