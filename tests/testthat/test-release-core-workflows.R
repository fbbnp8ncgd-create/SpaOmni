# Small, deterministic synthetic fixtures. No downloaded data are required.
# These tests exercise public APIs and output invariants, not benchmark accuracy.

release_toy_pair <- function(n = 48L, seed = 193L) {
  set.seed(seed)
  type <- rep(c("A", "B", "C"), each = n / 3L)
  xy <- cbind(x = rep(c(0, 5, 10), each = n / 3L) + runif(n, 0, 2),
              y = runif(n, 0, 8))
  features <- paste0("G", seq_len(12L))
  counts <- matrix(stats::rpois(12L * n, lambda = 12), nrow = 12L,
                   dimnames = list(features, paste0("ST", seq_len(n))))
  for (j in seq_len(3L)) {
    rows <- (4L * j - 3L):(4L * j)
    cols <- which(type == c("A", "B", "C")[j])
    counts[rows, cols] <- counts[rows, cols] + 30L
  }
  st <- SeuratObject::CreateSeuratObject(counts = counts, assay = "RNA")
  st$x <- xy[, "x"]
  st$y <- xy[, "y"]
  st$cell_type <- type
  st <- Seurat::NormalizeData(st, verbose = FALSE)

  proteins <- t(counts[seq_len(9L), , drop = FALSE])
  rownames(proteins) <- paste0("SP", seq_len(n))
  colnames(proteins) <- paste0("P", seq_len(ncol(proteins)))
  coords <- data.frame(x = xy[, "x"], y = xy[, "y"], row.names = rownames(proteins))
  sp <- load_sp_data(protein_matrix = proteins, coords = coords, assay = "Akoya")
  sp$sp_cell_type <- type[match(colnames(sp), rownames(proteins))]
  sp <- sp_normalize(sp, assay = "Akoya")
  list(st = st, sp = sp, type = type)
}

release_expect_msgd <- function(obj, n, expected_features) {
  expect_s4_class(obj, "Seurat")
  expect_equal(length(obj$spatial_niche), n)
  expect_false(anyNA(obj$spatial_niche))
  expect_equal(length(unique(obj$spatial_niche)), 3L)
  expect_equal(dim(obj@misc$msgd_embedding), c(n, expected_features))
  expect_true(all(is.finite(obj@misc$msgd_embedding)))
  expect_length(obj$niche_confidence, n)
  expect_length(obj$niche_interface, n)
  expect_true(all(is.finite(obj$niche_confidence)))
  expect_true(all(obj$niche_confidence >= 1 / 3 - 1e-10 &
                    obj$niche_confidence <= 1 + 1e-10))
  expect_true(all(is.finite(obj$niche_interface)))
  expect_true(all(obj$niche_interface >= -1e-10 &
                    obj$niche_interface <= log(3) + 1e-10))
}

test_that("MSGD diffuses composition and transcriptional programs across scales", {
  skip_if_not_installed("FNN")
  st <- release_toy_pair()$st
  result <- st_define_niche(st, group_by = "cell_type", k = 6L,
                            scales = c(1L, 3L), n_programs = 4L,
                            reduce_dims = NULL, n_niches = 3L, seed = 42L)
  release_expect_msgd(result, ncol(st), 14L)
  expect_identical(colnames(result), colnames(st))
})

test_that("MSGD composition-only mode is reproducible with a fixed seed", {
  skip_if_not_installed("FNN")
  st <- release_toy_pair()$st
  run <- function() st_define_niche(st, group_by = "cell_type", k = 6L,
                                    scales = c(1L, 3L), use_expression = FALSE,
                                    reduce_dims = NULL, n_niches = 3L, seed = 42L)
  a <- run()
  b <- run()
  release_expect_msgd(a, ncol(st), 6L)
  expect_equal(a@misc$msgd_embedding, b@misc$msgd_embedding)
  expect_identical(a$spatial_niche, b$spatial_niche)
})

release_skip_without_delaunay <- function() {
  skip_if(!requireNamespace("geometry", quietly = TRUE) &&
            !requireNamespace("deldir", quietly = TRUE),
          "CCX Delaunay requires geometry or deldir")
}

release_expect_ccx <- function(result, original, method) {
  n <- ncol(original)
  expect_s4_class(result, "Seurat")
  expect_identical(colnames(result), colnames(original))
  expect_length(result$sp_niche, n)
  expect_false(anyNA(result$sp_niche))
  expect_length(result$niche_mixing, n)
  expect_true(all(is.finite(result$niche_mixing)))
  expect_true(all(result$niche_mixing >= 0 & result$niche_mixing <= 1))
  expect_identical(result@misc$sp_niche$graph, "delaunay")
  expect_identical(result@misc$sp_niche$method, method)
  expect_equal(result@misc$sp_niche$weights, c(comp = 0.4, state = 0.4, motif = 0.2))
  A <- as.matrix(result@misc$ccx_graph)
  expect_equal(dim(A), c(n, n))
  expect_equal(A, t(A))
  expect_true(all(diag(A) == 0))
  expect_true(all(A %in% c(0, 1)))
  expect_true(sum(A) > 0)
  # The symmetrized default 15-NN fallback would have degree >= 15 for
  # every observation in this fixture. A pruned Delaunay graph cannot.
  expect_true(any(rowSums(A) < 15L))
  emb <- result@misc$ccx_embedding
  expect_equal(nrow(emb), n)
  expect_true(all(is.finite(emb)))
  expect_true(any(grepl("comp_", colnames(emb), fixed = TRUE)))
  expect_true(any(grepl("state_", colnames(emb), fixed = TRUE)))
  # Independently recompute the documented heterotypic-neighbor fraction.
  labels <- as.character(original$sp_cell_type)
  degree <- rowSums(A)
  expected <- rowSums(A * outer(labels, labels, FUN = "!=")) / pmax(degree, 1)
  expect_equal(unname(result$niche_mixing), unname(expected), tolerance = 1e-10)
}

test_that("CCX default Delaunay with kmeans uses three weighted channels", {
  release_skip_without_delaunay()
  sp <- release_toy_pair()$sp
  expect_warning(result <- sp_define_niche(sp, group_by = "sp_cell_type",
                                          comp_weight = 0.4, state_weight = 0.4,
                                          motif_weight = 0.2, n_niches = 3L,
                                          method = "kmeans", seed = 42L), NA)
  release_expect_ccx(result, sp, "kmeans")
  expect_equal(length(unique(result$sp_niche)), 3L)
  expect_true(isTRUE(result@misc$sp_niche$use_motifs))
  expect_true(ncol(result@misc$ccx_embedding) > 3L + nrow(sp[["Akoya"]]))
})

test_that("CCX default Delaunay with Leiden returns a valid partition", {
  release_skip_without_delaunay()
  skip_if_not_installed("FNN")
  sp <- release_toy_pair()$sp
  # Do not explicitly pass k: the tutorial uses the default value for Leiden.
  expect_warning(result <- sp_define_niche(sp, group_by = "sp_cell_type",
                                          method = "leiden", resolution = 0.5,
                                          seed = 42L), NA)
  release_expect_ccx(result, sp, "leiden")
  expect_true(length(unique(result$sp_niche)) >= 1L)
})

test_that("ST-SP coordinate registration and nearest-neighbor matching align IDs", {
  skip_if_not_installed("FNN")
  pair <- release_toy_pair()
  st <- pair$st
  sp <- pair$sp
  affine <- rbind(c(1, 0, 0), c(0, 1, 0))
  registered <- mo_register_coords(st, sp, method = "manual", affine_matrix = affine)
  expect_equal(unname(registered$st_coords_aligned),
               unname(cbind(st$x, st$y)), tolerance = 1e-10)
  matched <- mo_match_samples(st, sp, match_by = "coords", coord_dist_threshold = 1e-6)
  expect_equal(nrow(matched), ncol(st))
  expect_identical(as.character(matched$st_cell), colnames(st))
  expect_identical(as.character(matched$sp_cell), sub("^ST", "SP", colnames(st)))
  expect_true(all(matched$distance <= 1e-6))
})

test_that("ST-SP niche validation is matched-pair based and label invariant", {
  skip_if_not_installed("FNN")
  pair <- release_toy_pair()
  st <- pair$st
  sp <- pair$sp
  st$spatial_niche <- paste0("ST_", st$cell_type)
  sp$sp_niche <- paste0("SP_", sp$sp_cell_type)
  matched <- mo_match_samples(st, sp, coord_dist_threshold = 1e-6)
  expect_error(mo_niche_validation(st, sp), "matched_pairs is required")
  expect_error(mo_consistency_score(st, sp, "spatial_niche", "sp_niche"),
               "matched_pairs is required")
  v <- mo_niche_validation(st, sp, matched_pairs = matched)
  s <- mo_consistency_score(st, sp, "spatial_niche", "sp_niche", matched_pairs = matched)
  expect_equal(v$n_pairs, ncol(st))
  expect_equal(sum(v$confusion_table), ncol(st))
  expect_true(all(abs(rowSums(v$correspondence_matrix) - 1) < 1e-10))
  expect_equal(v$agreement_score, 1, tolerance = 1e-10)
  expect_equal(v$purity_st, 1)
  expect_equal(v$purity_sp, 1)
  expect_true(all(v$pair_agreement$consistency_score == 1))
  expect_equal(unname(unlist(s)), rep(1, 4L), tolerance = 1e-8)
})

test_that("ST-SP concatenate joint embedding aligns modality and cell identifiers", {
  pair <- release_toy_pair()
  # Precompute small PCA reductions from the normalized layers, with the
  # object cell IDs as row names. This isolates the integration contract.
  add_pca <- function(obj, assay) {
    d <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
    pcs <- stats::prcomp(t(as.matrix(d)), rank. = 4L)$x
    colnames(pcs) <- paste0("PC_", seq_len(ncol(pcs)))
    obj[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = pcs,
                                                        key = "PC_", assay = assay)
    obj
  }
  st <- add_pca(pair$st, "RNA")
  sp <- add_pca(pair$sp, "Akoya")
  expect_error(mo_joint_embedding(st, sp, method = "WNN"), "needs matched_pairs")
  joint <- mo_joint_embedding(st, sp, method = "concatenate",
                              dims_rna = 1:4, dims_protein = 1:4)
  expect_s4_class(joint, "Seurat")
  expect_equal(ncol(joint), ncol(st) + ncol(sp))
  emb <- Seurat::Embeddings(joint, "joint_pca")
  expect_identical(rownames(emb), colnames(joint))
  expect_equal(ncol(emb), 4L)
  expect_true(all(is.finite(emb)))
  expect_true(all(joint$modality %in% c("ST", "SP")))
  expect_equal(sum(joint$modality == "ST"), ncol(st))
  expect_equal(sum(joint$modality == "SP"), ncol(sp))
  expect_identical(unname(as.character(joint$modality)), sub("_.*$", "", colnames(joint)))
  expect_true("umap" %in% Seurat::Reductions(joint))
})
