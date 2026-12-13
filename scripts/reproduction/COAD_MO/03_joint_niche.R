source("00_setup.R")

MO <- readRDS(MO_RDS)
set.seed(SEED)

## 1. ST bin embedding
mo_log("st_dimred() on ", ncol(MO$st_bin), " bins ...")
MO$st_bin <- st_dimred(MO$st_bin, npcs = 50, dims = 1:30, resolution = 0.8,
                       n_neighbors = 30, seed = SEED)
MO$st_bin$st_rna_cluster <- paste0("R", MO$st_bin$seurat_clusters)
mo_log("ST bin RNA clusters: ", length(unique(MO$st_bin$st_rna_cluster)))

## 2. SP bin embedding
mo_log("sp_dimred() on ", ncol(MO$sp_bin), " bins ...")
MO$sp_bin <- sp_dimred(MO$sp_bin, npcs = 15, dims = 1:10, resolution = 0.8,
                       n_neighbors = 30, seed = SEED)
MO$sp_bin$sp_prot_cluster <- paste0("P", MO$sp_bin$seurat_clusters)
mo_log("SP bin protein clusters: ", length(unique(MO$sp_bin$sp_prot_cluster)))

## sp_dimred() names its reductions <kind>_<assay> ("umap_protein"), not "umap";
## resolve the name through the package helper rather than guessing.
sp_umap_name <- so(".sp_pick_reduction")(MO$sp_bin, "umap")

umap_src <- rbind(
  data.frame(modality = "ST (RNA), 50 um bins",
             UMAP_1 = Embeddings(MO$st_bin, "umap")[, 1],
             UMAP_2 = Embeddings(MO$st_bin, "umap")[, 2],
             label = MO$st_bin$st_dominant_type,
             cluster = MO$st_bin$st_rna_cluster),
  data.frame(modality = "SP (protein), 50 um bins",
             UMAP_1 = Embeddings(MO$sp_bin, sp_umap_name)[, 1],
             UMAP_2 = Embeddings(MO$sp_bin, sp_umap_name)[, 2],
             label = MO$sp_bin$sp_dominant_type,
             cluster = MO$sp_bin$sp_prot_cluster))
mo_write_source(umap_src, "S06a_bin_umaps")

## 3. ST cell-level UMAP on a display subsample
## The full 343,503-cell x 5,001-gene matrix cannot be scaled in 16 GB, and a
## UMAP is a display, not a statistic, so a fixed random subsample is used and
## the panel says so.  Everything quantitative in this study uses every cell.
N_UMAP_CELLS <- 60000L
mo_log("ST cell UMAP on a ", N_UMAP_CELLS, "-cell display subsample ...")

shp <- scan(file.path(CACHE_DIR, "st_X_shape.txt"), quiet = TRUE)
nnz <- as.numeric(shp[3]); n_all <- as.integer(shp[1]); n_g <- as.integer(shp[2])
st_obs <- utils::read.csv(file.path(CACHE_DIR, "st_obs.csv"))
genes <- utils::read.csv(file.path(CACHE_DIR, "st_var.csv"))$gene
.x <- readBin(file.path(CACHE_DIR, "st_X_data.f32"), "numeric", n = nnz, size = 4, endian = "little")
.i <- readBin(file.path(CACHE_DIR, "st_X_indices.i32"), "integer", n = nnz, size = 4, endian = "little")
.p <- readBin(file.path(CACHE_DIR, "st_X_indptr.i32"), "integer", n = n_all + 1L, size = 4, endian = "little")
Xall <- new("dgCMatrix", i = .i, p = .p, x = .x, Dim = c(n_g, n_all),
            Dimnames = list(genes, st_obs$cell_id))
rm(.x, .i, .p); invisible(gc())

set.seed(SEED)
sub_cells <- sort(sample(colnames(MO$st_cell), N_UMAP_CELLS))
Xsub <- Xall[, sub_cells, drop = FALSE]
rm(Xall); invisible(gc())

st_sub_md <- MO$st_cell@meta.data[sub_cells, c("x", "y", "cell_type", "spatial_cluster_ref")]
st_sub <- load_st_data(counts = Xsub, coords = st_sub_md[, c("x", "y")],
                       meta = st_sub_md, assay = "Spatial")
st_sub <- st_normalize(st_sub, method = "LogNormalize")
st_sub <- st_dimred(st_sub, npcs = 50, dims = 1:30, resolution = 0.5,
                    n_neighbors = 30, seed = SEED)
mo_write_source(
  data.frame(modality = "ST (RNA), single cells",
             UMAP_1 = Embeddings(st_sub, "umap")[, 1],
             UMAP_2 = Embeddings(st_sub, "umap")[, 2],
             cell_type = st_sub$cell_type,
             n_displayed = N_UMAP_CELLS, n_total = ncol(MO$st_cell)),
  "S06b_st_cell_umap_subsample")
rm(Xsub, st_sub); invisible(gc())

## 4. SP cell-level UMAP on a display subsample
mo_log("SP cell UMAP on a ", N_UMAP_CELLS, "-cell display subsample ...")
set.seed(SEED)
sp_sub_cells <- sort(sample(colnames(MO$sp_cell), N_UMAP_CELLS))
sp_sub <- subset(MO$sp_cell, cells = sp_sub_cells)
sp_sub <- sp_dimred(sp_sub, npcs = 15, dims = 1:10, resolution = 0.5,
                    n_neighbors = 30, seed = SEED)
mo_write_source(
  data.frame(modality = "SP (protein), single cells",
             UMAP_1 = Embeddings(sp_sub, so(".sp_pick_reduction")(sp_sub, "umap"))[, 1],
             UMAP_2 = Embeddings(sp_sub, so(".sp_pick_reduction")(sp_sub, "umap"))[, 2],
             cell_type = sp_sub$cell_type,
             n_displayed = N_UMAP_CELLS, n_total = ncol(MO$sp_cell)),
  "S06c_sp_cell_umap_subsample")
rm(sp_sub); invisible(gc())

joint <- MO$joint_cell
set.seed(SEED)

N_STAB  <- 3L      # independent 50% subsample pairs per K
N_SIL   <- 8000L   # cells used for the silhouette (a distance matrix is O(n^2))
K_SPAT  <- 15L     # neighbours used to score spatial continuity

## helpers (study-specific metrics; the package has no equivalent)
xy <- as.matrix(joint@meta.data[, c("x", "y")])
mo_log("spatial kNN for the continuity score (k = ", K_SPAT, ") ...")
nn_idx <- FNN::get.knn(xy, k = K_SPAT, algorithm = "kd_tree")$nn.index

spatial_continuity <- function(labels) {
  l <- as.integer(factor(labels))
  mean(rowMeans(matrix(l[nn_idx], nrow = length(l)) == l))
}

between_ss_ratio <- function(M, labels) {
  g <- factor(labels)
  mu <- colMeans(M)
  tot <- sum((sweep(M, 2, mu))^2)
  bet <- sum(vapply(levels(g), function(l) {
    idx <- which(g == l)
    length(idx) * sum((colMeans(M[idx, , drop = FALSE]) - mu)^2)
  }, numeric(1)))
  bet / tot
}

## between-niche separation carried by one block of composition columns
block_r2 <- function(M, labels, cols) between_ss_ratio(M[, cols, drop = FALSE], labels)

## 1. scan K with mo_joint_niche()
labels_by_K <- list()
comp <- NULL
for (K in K_GRID) {
  mo_log("mo_joint_niche(k = ", KNN_JOINT, ", n_niches = ", K, ") ...")
  jn <- mo_joint_niche(joint, group_by = "joint_celltype", k = KNN_JOINT, n_niches = K)
  labels_by_K[[as.character(K)]] <- as.character(jn$joint_niche)
  if (is.null(comp)) comp <- jn@misc$joint_niche_composition
  rm(jn); invisible(gc())
}
mo_stopifnot(!is.null(comp), "mo_joint_niche did not return a composition matrix")
rna_cols  <- grep("^RNA:",  colnames(comp))
prot_cols <- grep("^PROT:", colnames(comp))
mo_log("composition matrix: ", nrow(comp), " x ", ncol(comp),
       " (", length(rna_cols), " RNA + ", length(prot_cols), " protein identities)")

## permuted-label baseline for spatial continuity (what a partition of this
## size would score if it carried no spatial information at all)
set.seed(SEED)
perm_base <- vapply(K_GRID, function(K) {
  spatial_continuity(sample(labels_by_K[[as.character(K)]]))
}, numeric(1))

## 2. stability -- independent 50% subsample re-runs
stab <- matrix(NA_real_, nrow = length(K_GRID), ncol = N_STAB,
               dimnames = list(as.character(K_GRID), NULL))
all_cells <- colnames(joint)
for (ki in seq_along(K_GRID)) {
  K <- K_GRID[ki]
  for (r in seq_len(N_STAB)) {
    set.seed(SEED + 1000 * ki + r)
    a_cells <- sample(all_cells, floor(0.5 * length(all_cells)))
    b_cells <- sample(all_cells, floor(0.5 * length(all_cells)))
    shared <- intersect(a_cells, b_cells)
    ## A Seurat metadata column is an UNNAMED vector in the object's own column
    ## order, which is not the order of `a_cells`; index it by colnames(obj) or
    ## every lookup silently returns NA.
    named_niche <- function(cells) {
      o <- mo_joint_niche(subset(joint, cells = cells), group_by = "joint_celltype",
                          k = KNN_JOINT, n_niches = K)
      stats::setNames(as.character(o$joint_niche), colnames(o))
    }
    la <- named_niche(a_cells)
    lb <- named_niche(b_cells)
    stab[ki, r] <- mo_ari(unname(la[shared]), unname(lb[shared]))
    rm(la, lb); invisible(gc())
  }
  mo_log("K = ", K, " stability ARI: ",
         paste(round(stab[ki, ], 3), collapse = ", "))
}

## 3. assemble the selection table
set.seed(SEED)
sil_idx <- sample.int(nrow(comp), N_SIL)
sil_d <- stats::dist(comp[sil_idx, , drop = FALSE])

sel <- do.call(rbind, lapply(seq_along(K_GRID), function(ki) {
  K <- K_GRID[ki]; lab <- labels_by_K[[as.character(K)]]
  sz <- table(lab)
  sil <- mean(cluster::silhouette(as.integer(factor(lab))[sil_idx], sil_d)[, 3])
  data.frame(
    K = K,
    spatial_continuity = round(spatial_continuity(lab), 4),
    continuity_permuted = round(perm_base[ki], 4),
    continuity_gain = round(spatial_continuity(lab) - perm_base[ki], 4),
    composition_R2 = round(between_ss_ratio(comp, lab), 4),
    silhouette = round(sil, 4),
    smallest_niche_pct = round(100 * min(sz) / length(lab), 2),
    size_ratio_max_min = round(max(sz) / min(sz), 2),
    stability_ARI_mean = round(mean(stab[ki, ]), 4),
    stability_ARI_sd = round(stats::sd(stab[ki, ]), 4),
    RNA_block_R2 = round(block_r2(comp, lab, rna_cols), 4),
    protein_block_R2 = round(block_r2(comp, lab, prot_cols), 4))
}))
sel$modality_balance <- round(pmin(sel$RNA_block_R2, sel$protein_block_R2) /
                                pmax(sel$RNA_block_R2, sel$protein_block_R2), 4)
print(sel)
mo_write_result(sel, "T17_K_selection")
mo_write_source(sel, "S08_K_selection")

## 4. choose K
## Rule fixed before the numbers were seen: among the K that keep every niche
## above 3% of the objects and reach at least 90% of the best stability ARI on
## the grid, take the one with the highest composition R2.  No criterion uses
## the niche labels shipped with the data.
elig <- sel$smallest_niche_pct >= 3 &
  sel$stability_ARI_mean >= 0.90 * max(sel$stability_ARI_mean)
if (!any(elig)) {
  mo_log("warn: no K met both gates; falling back to the highest stability ARI")
  elig <- sel$stability_ARI_mean == max(sel$stability_ARI_mean)
}
K_SEL <- sel$K[elig][which.max(sel$composition_R2[elig])]
mo_log("selected K = ", K_SEL,
       " (eligible: ", paste(sel$K[elig], collapse = ", "), ")")

## 5. final joint niches, relabelled by size
## k-means numbers its clusters arbitrarily; the niches are renumbered N1..NK
## from largest to smallest so the label order is reproducible across re-runs
## and legible in every figure.  Only the NAME changes.
# mo_joint_niche() uses k-means on neighbourhood composition in the original implementation.
# Retain the RNG state from the K-selection procedure.
if (K_SEL != 8L) warning("Selected K differs from the manuscript (K = 8).")
joint <- mo_joint_niche(joint, group_by = "joint_celltype", k = KNN_JOINT,
                        n_niches = K_SEL)
raw_lab <- as.character(joint$joint_niche)
ord <- names(sort(table(raw_lab), decreasing = TRUE))
new_lab <- stats::setNames(paste0("N", seq_along(ord)), ord)
joint$joint_niche <- factor(unname(new_lab[raw_lab]), levels = unname(new_lab))
joint@misc$joint_niche_composition <- comp
mo_log("final joint niches: ", paste(sprintf("%s=%d", levels(joint$joint_niche),
                                             table(joint$joint_niche)), collapse = " "))

## 6. matched single-modality niches (same algorithm, one modality each)
## Identical composition-based algorithm, k and K; only input modality differs.
mo_log("ST-only composition niches via mo_joint_niche() ...")
st_only <- mo_joint_niche(MO$st_cell, group_by = "cell_type", k = KNN_JOINT,
                          n_niches = K_SEL)
MO$st_cell$st_only_niche <- st_only$joint_niche
st_only_comp <- st_only@misc$joint_niche_composition
rm(st_only); invisible(gc())

mo_log("SP-only composition niches via mo_joint_niche() ...")
sp_only <- mo_joint_niche(MO$sp_cell, group_by = "cell_type", k = KNN_JOINT,
                          n_niches = K_SEL)
MO$sp_cell$sp_only_niche <- sp_only$joint_niche
sp_only_comp <- sp_only@misc$joint_niche_composition
rm(sp_only); invisible(gc())

## 7. carry the cell-level niches onto the 50 um bins
## Each bin takes the modal niche of the objects inside it.  This is how the
## cell-level niches are connected to the bin-level RNA and protein matrices in
## script 06; the share of the bin held by the modal niche is kept so that
## ambiguous bins can be identified rather than hidden.
modal_by_bin <- function(bin_vec, lab, bins) {
  tb <- table(bin_vec, lab)
  top <- colnames(tb)[max.col(tb, ties.method = "first")]
  share <- apply(tb, 1, max) / rowSums(tb)
  list(label = stats::setNames(top, rownames(tb))[bins],
       purity = stats::setNames(share, rownames(tb))[bins])
}
bins <- colnames(MO$st_bin)
jb <- modal_by_bin(joint$bin, as.character(joint$joint_niche), bins)
sb <- modal_by_bin(MO$st_cell$bin, as.character(MO$st_cell$st_only_niche), bins)
pb <- modal_by_bin(MO$sp_cell$bin, as.character(MO$sp_cell$sp_only_niche), bins)

MO$st_bin$joint_niche <- factor(jb$label, levels = levels(joint$joint_niche))
MO$st_bin$joint_niche_purity <- as.numeric(jb$purity)
MO$st_bin$st_only_niche <- sb$label
MO$st_bin$sp_only_niche <- pb$label
MO$sp_bin$joint_niche <- MO$st_bin$joint_niche
MO$sp_bin$joint_niche_purity <- MO$st_bin$joint_niche_purity
MO$sp_bin$st_only_niche <- sb$label
MO$sp_bin$sp_only_niche <- pb$label
mo_log("bin-level joint-niche purity: median ",
       round(stats::median(MO$st_bin$joint_niche_purity), 3),
       ", ", round(100 * mean(MO$st_bin$joint_niche_purity >= 0.5), 1),
       "% of bins are >= 50% one niche")

## 8. source data
mo_write_source(
  data.frame(x = joint$x, y = joint$y, modality = joint$modality,
             joint_niche = as.character(joint$joint_niche),
             cell_type = joint$cell_type,
             spatial_cluster_ref = joint$spatial_cluster_ref),
  "S09_joint_niche_cells")
mo_write_source(
  data.frame(bin = bins, x = MO$st_bin$x, y = MO$st_bin$y,
             joint_niche = as.character(MO$st_bin$joint_niche),
             joint_niche_purity = round(MO$st_bin$joint_niche_purity, 4),
             st_only_niche = MO$st_bin$st_only_niche,
             sp_only_niche = MO$st_bin$sp_only_niche),
  "S10_joint_niche_bins")

## 9. store
MO$joint_cell <- joint
MO$K_selection <- list(table = sel, K = K_SEL, stability = stab,
                       grid = K_GRID, knn = KNN_JOINT,
                       labels_by_K = labels_by_K,
                       rule = paste("Among K with every niche >= 3% of objects and",
                                    "stability ARI >= 90% of the grid maximum,",
                                    "the K with the highest composition R2."))
MO$composition_joint <- comp
MO$composition_st_only <- st_only_comp
MO$composition_sp_only <- sp_only_comp
MO$tables$K_selection <- sel
saveRDS(MO, MO_RDS, compress = TRUE)
