source("00_setup.R")

# Coordinate correspondence and nearest-neighbour diagnostics
MO <- readRDS(MO_RDS)

st_cell <- MO$st_cell; sp_cell <- MO$sp_cell
st_bin  <- MO$st_bin;  sp_bin  <- MO$sp_bin

st_xy <- as.matrix(st_cell@meta.data[, c("x", "y")])
sp_xy <- as.matrix(sp_cell@meta.data[, c("x", "y")])

## 1. tissue footprint
foot <- data.frame(
  modality = c("ST (RNA)", "SP (protein)"),
  n_objects = c(nrow(st_xy), nrow(sp_xy)),
  x_min = c(min(st_xy[, 1]), min(sp_xy[, 1])), x_max = c(max(st_xy[, 1]), max(sp_xy[, 1])),
  y_min = c(min(st_xy[, 2]), min(sp_xy[, 2])), y_max = c(max(st_xy[, 2]), max(sp_xy[, 2])))
foot$width  <- foot$x_max - foot$x_min
foot$height <- foot$y_max - foot$y_min
print(foot)

iou_1d <- function(a, b) {
  inter <- max(0, min(max(a), max(b)) - max(min(a), min(b)))
  uni <- max(max(a), max(b)) - min(min(a), min(b))
  if (uni <= 0) 0 else inter / uni
}
bbox_overlap <- iou_1d(st_xy[, 1], sp_xy[, 1]) * iou_1d(st_xy[, 2], sp_xy[, 2])
centroid_offset <- sqrt(sum((colMeans(st_xy) - colMeans(sp_xy))^2))
mo_log(sprintf("bounding-box overlap %.1f%%, centroid offset %.1f um",
               100 * bbox_overlap, centroid_offset))

## 2. SpaOmni registration -- is any transform needed?
## Diagnostic only: no fitted coordinates replace the supplied coordinates.
## Both methods are run on the supplied coordinates.  If the two sections are
## already in one frame, the landmark affine must be (close to) the identity and
## the ICP rotation must be (close to) 0 degrees.  That is the test.
mo_log("mo_register_coords(method = 'landmarks') ...")
reg_lm <- mo_register_coords(st_cell, sp_cell, method = "landmarks")
print(round(reg_lm$transformation, 5))

mo_log("mo_register_coords(method = 'ICP') ... (kd-tree, 50 iterations max)")
reg_icp <- mo_register_coords(st_cell, sp_cell, method = "ICP")
icp_rot_deg <- atan2(reg_icp$transformation[2, 1], reg_icp$transformation[1, 1]) * 180 / pi
icp_shift <- sqrt(sum(reg_icp$transformation[1:2, 3]^2))

reg_tab <- data.frame(
  metric = c("bounding-box overlap (%)", "centroid offset (um)",
             "landmark affine: scale x", "landmark affine: scale y",
             "landmark affine: shear xy", "landmark affine: shift x (um)",
             "landmark affine: shift y (um)", "landmark fit RMSE (um)",
             "ICP residual rotation (degrees)", "ICP residual translation (um)",
             "ICP RMSE (um)", "ICP iterations"),
  value = c(round(100 * bbox_overlap, 2), round(centroid_offset, 2),
            round(reg_lm$transformation[1, 1], 5), round(reg_lm$transformation[2, 2], 5),
            round(reg_lm$transformation[1, 2], 5), round(reg_lm$transformation[1, 3], 3),
            round(reg_lm$transformation[2, 3], 3), round(reg_lm$rmse, 4),
            round(icp_rot_deg, 4), round(icp_shift, 3),
            round(reg_icp$rmse, 3), reg_icp$iterations))
mo_write_result(reg_tab, "T05_registration_metrics")
print(reg_tab)

## 3. is a cell-to-cell pairing defensible?
## Cross-modality nearest-neighbour distance is compared with each modality's
## OWN nearest-neighbour distance.  If the cross distance is of the same order
## as the within-modality cell spacing, the "nearest cell in the other
## modality" is just a neighbouring cell, not the same cell.
nn_cross_st <- FNN::get.knnx(sp_xy, st_xy, k = 1, algorithm = "kd_tree")
nn_cross_sp <- FNN::get.knnx(st_xy, sp_xy, k = 1, algorithm = "kd_tree")
nn_within_st <- FNN::get.knn(st_xy, k = 1, algorithm = "kd_tree")
nn_within_sp <- FNN::get.knn(sp_xy, k = 1, algorithm = "kd_tree")

qs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
nn_tab <- do.call(rbind, list(
  data.frame(comparison = "ST cell -> nearest SP cell", t(stats::quantile(nn_cross_st$nn.dist[, 1], qs))),
  data.frame(comparison = "SP cell -> nearest ST cell", t(stats::quantile(nn_cross_sp$nn.dist[, 1], qs))),
  data.frame(comparison = "ST cell -> nearest ST cell", t(stats::quantile(nn_within_st$nn.dist[, 1], qs))),
  data.frame(comparison = "SP cell -> nearest SP cell", t(stats::quantile(nn_within_sp$nn.dist[, 1], qs)))))
colnames(nn_tab)[-1] <- paste0("q", 100 * qs, "_um")
mo_write_result(nn_tab, "T06_nearest_neighbour_distances")
print(nn_tab)

## Label concordance of the nearest cross-modality cell, restricted to the cell
## types that BOTH annotations contain.  A true one-to-one correspondence would
## put this near 1; anything well below that means the nearest object is a
## different cell.
shared_types <- intersect(unique(st_cell$cell_type), unique(sp_cell$cell_type))
st_lab <- as.character(st_cell$cell_type)
sp_lab_at_st <- as.character(sp_cell$cell_type)[nn_cross_st$nn.index[, 1]]
in_shared <- st_lab %in% shared_types & sp_lab_at_st %in% shared_types
agree <- st_lab[in_shared] == sp_lab_at_st[in_shared]
n_sh <- sum(in_shared)
ci <- stats::binom.test(sum(agree), n_sh)$conf.int

conc_tab <- data.frame(
  metric = c("shared cell-type labels", "ST cells tested",
             "nearest-SP-cell label agreement", "95% CI lower", "95% CI upper",
             "agreement expected if labels were independent"),
  value = c(paste(sort(shared_types), collapse = "/"), n_sh,
            round(mean(agree), 4), round(ci[1], 4), round(ci[2], 4),
            round(sum(prop.table(table(st_lab[in_shared])) *
                        prop.table(table(sp_lab_at_st[in_shared]))[
                          names(prop.table(table(st_lab[in_shared])))]), 4)))
mo_write_result(conc_tab, "T07_nearest_cell_label_concordance")
print(conc_tab)

## distribution source data for the supplementary panel (full data summarised
## into histogram bins -- no subsampling)
hist_breaks <- seq(0, 40, by = 0.5)
nn_sets <- list(`ST -> SP (cross-modality)` = nn_cross_st$nn.dist[, 1],
                `SP -> ST (cross-modality)` = nn_cross_sp$nn.dist[, 1],
                `ST -> ST (within modality)` = nn_within_st$nn.dist[, 1],
                `SP -> SP (within modality)` = nn_within_sp$nn.dist[, 1])
hist_df <- do.call(rbind, Map(function(v, nm) {
  h <- graphics::hist(pmin(v, 40), breaks = hist_breaks, plot = FALSE)
  data.frame(comparison = nm, dist_um = h$mids, density = h$counts / sum(h$counts))
}, nn_sets, names(nn_sets)))
mo_write_source(hist_df, "S02_nn_distance_distribution")

## 4. the unit that CAN be paired: the 50 um bin
mo_log("mo_match_samples() on the bin objects ...")
bin_pairs <- mo_match_samples(st_bin, sp_bin, match_by = "coords",
                              coord_dist_threshold = 1e-6)
mo_stopifnot(nrow(bin_pairs) == ncol(st_bin),
             "bin matching did not return one pair per bin")
mo_stopifnot(all(bin_pairs$st_cell == bin_pairs$sp_cell),
             "bin matching paired different bins")
mo_stopifnot(max(bin_pairs$distance) == 0, "bin pairs are not at distance 0")
mo_log("bin pairs: ", nrow(bin_pairs), ", all at distance 0 um")

pair_tab <- data.frame(
  metric = c("analysis unit for paired statistics", "bin side (um)",
             "paired bins", "ST cells per bin: median [IQR]",
             "SP cells per bin: median [IQR]",
             "max centre-to-centre distance within a pair (um)"),
  value = c("50 um square spatial bin", BIN_SIZE, nrow(bin_pairs),
            sprintf("%d [%d-%d]", stats::median(MO$bin_meta$n_st_cells),
                    stats::quantile(MO$bin_meta$n_st_cells, .25),
                    stats::quantile(MO$bin_meta$n_st_cells, .75)),
            sprintf("%d [%d-%d]", stats::median(MO$bin_meta$n_sp_cells),
                    stats::quantile(MO$bin_meta$n_sp_cells, .25),
                    stats::quantile(MO$bin_meta$n_sp_cells, .75)),
            max(bin_pairs$distance)))
mo_write_result(pair_tab, "T08_bin_pairing")

## 5. source data for the overview / annotation spatial panels
mo_write_source(
  data.frame(x = st_cell$x, y = st_cell$y, cell_type = st_cell$cell_type,
             spatial_cluster_ref = st_cell$spatial_cluster_ref),
  "S01a_st_cells_annotation_spatial")
mo_write_source(
  data.frame(x = sp_cell$x, y = sp_cell$y, cell_type = sp_cell$cell_type,
             spatial_cluster_ref = sp_cell$spatial_cluster_ref),
  "S01b_sp_cells_annotation_spatial")

## 6. store and report
MO$bin_pairs <- bin_pairs
MO$registration <- list(
  landmarks = reg_lm[c("transformation", "rmse", "method")],
  icp = list(transform = reg_icp$transformation, rmse = reg_icp$rmse,
             iterations = reg_icp$iterations,
             rotation_deg = icp_rot_deg, translation_um = icp_shift),
  bbox_overlap = bbox_overlap, centroid_offset = centroid_offset,
  nn_summary = nn_tab, cell_label_concordance = conc_tab,
  conclusion = paste(
    "The two modalities are supplied in one coordinate frame (bounding-box",
    sprintf("overlap %.1f%%, centroid offset %.1f um,", 100 * bbox_overlap, centroid_offset),
    sprintf("ICP residual rotation %.3f deg).", icp_rot_deg),
    "Cross-modality nearest-neighbour distance is of the same order as each",
    "modality's own cell spacing and the nearest-cell label agreement is well",
    "below 1; nearest neighbours are not treated as one-to-one cell matches.",
    "All paired RNA-vs-protein statistics are therefore computed over",
    sprintf("%d %d um spatial bins, each matched to itself at distance 0.",
            nrow(bin_pairs), BIN_SIZE)))
MO$tables$registration <- reg_tab
MO$tables$nn <- nn_tab
MO$tables$concordance <- conc_tab

saveRDS(MO, MO_RDS, compress = TRUE)

# Regional molecular concordance
MO <- readRDS(MO_RDS)
st_bin <- MO$st_bin; sp_bin <- MO$sp_bin
bin_pairs <- MO$bin_pairs
pair_table <- MO$pair_table
set.seed(SEED)

## 1. SpaOmni correlation over the paired bins
mo_log("mo_rna_protein_correlation() over ", nrow(bin_pairs), " paired bins ...")
corr_sp <- mo_rna_protein_correlation(st_bin, sp_bin, pair_table,
                                      method = "spearman", matched_pairs = bin_pairs)

## 95% CI via the Fisher z transform (Spearman uses the Bonett-Wright variance
## inflation factor 1.06, which is the standard correction).
fisher_ci <- function(r, n, inflate = 1) {
  z <- atanh(r); se <- sqrt(inflate / (n - 3))
  cbind(lower = tanh(z - 1.96 * se), upper = tanh(z + 1.96 * se))
}
cs <- corr_sp$correlation_matrix
ci_s <- fisher_ci(cs$correlation, cs$n, 1.06)

corr_tab <- data.frame(
  rna_gene = cs$rna_gene, protein = cs$protein_name,
  match_type = pair_table$match_type[match(paste(cs$rna_gene, cs$protein_name),
                                           paste(pair_table$rna_gene, pair_table$protein_name))],
  n_bins = cs$n,
  rho_spearman = round(cs$correlation, 4),
  rho_ci_low = round(ci_s[, 1], 4), rho_ci_high = round(ci_s[, 2], 4),
  p_spearman = cs$p_value, p_spearman_BH = cs$p_adjust)
corr_tab <- corr_tab[order(-corr_tab$rho_spearman), ]
print(corr_tab[, c("rna_gene", "protein", "match_type", "n_bins",
                   "rho_spearman", "rho_ci_low", "rho_ci_high", "p_spearman_BH")])
mo_write_result(corr_tab, "T09_rna_protein_correlation")

## 2. matrices used by the controls (bins in the matched order)
st_idx <- match(bin_pairs$st_cell, colnames(st_bin))
sp_idx <- match(bin_pairs$sp_cell, colnames(sp_bin))
R_all <- as.matrix(SeuratObject::LayerData(st_bin, assay = "Spatial", layer = "data"))[, st_idx]
P_all <- as.matrix(SeuratObject::LayerData(sp_bin, assay = "Protein", layer = "data"))[, sp_idx]
n_bin <- ncol(R_all)
mo_log("matrices for the controls: RNA ", nrow(R_all), " x ", n_bin,
       ", protein ", nrow(P_all), " x ", n_bin)

## Spearman correlation is a scaled cross-product of standardized ranks.
rank_rows <- function(M) t(apply(M, 1, rank, ties.method = "average"))
zscore_rows <- function(M) {
  mu <- rowMeans(M); sdv <- sqrt(rowMeans((M - mu)^2))
  sdv[sdv == 0] <- 1
  (M - mu) / sdv
}
Pz <- zscore_rows(rank_rows(P_all))
rownames(Pz) <- rownames(P_all)

## 3. control A -- permutation of the bin pairing
## Only the bin-to-bin assignment is shuffled; both matrices, both transforms
## and the marker list stay exactly as they are.  This is the null in which the
## two modalities measure the same tissue but not the same place.
pp <- corr_tab[, c("rna_gene", "protein")]
pp <- pp[pp$rna_gene %in% rownames(R_all) & pp$protein %in% rownames(P_all), ]
Rz_pairs <- zscore_rows(rank_rows(R_all[unique(pp$rna_gene), , drop = FALSE]))

n_perm <- 1000L
mo_log("permutation control: ", n_perm, " shuffles of the bin pairing ...")
perm_max <- numeric(n_perm)
perm_each <- matrix(NA_real_, nrow = n_perm, ncol = nrow(pp))
for (b in seq_len(n_perm)) {
  o <- sample.int(n_bin)
  rr <- vapply(seq_len(nrow(pp)), function(i) {
    sum(Rz_pairs[pp$rna_gene[i], ] * Pz[pp$protein[i], o]) / n_bin
  }, numeric(1))
  perm_each[b, ] <- rr
  perm_max[b] <- max(abs(rr))
}
obs_rho <- vapply(seq_len(nrow(pp)), function(i)
  sum(Rz_pairs[pp$rna_gene[i], ] * Pz[pp$protein[i], ]) / n_bin, numeric(1))

perm_tab <- data.frame(
  rna_gene = pp$rna_gene, protein = pp$protein,
  rho_observed = round(obs_rho, 4),
  perm_null_mean = round(colMeans(perm_each), 5),
  perm_null_sd = round(apply(perm_each, 2, stats::sd), 5),
  perm_null_q97.5 = round(apply(abs(perm_each), 2, stats::quantile, 0.975), 5),
  ## sweep(), not a bare >=: recycling a length-p vector against an n x p
  ## matrix compares down the rows, i.e. pair i against permutation i.
  p_perm = (colSums(sweep(abs(perm_each), 2L, abs(obs_rho), ">=")) + 1) / (n_perm + 1),
  p_perm_familywise = (vapply(abs(obs_rho), function(o)
    sum(perm_max >= o), integer(1)) + 1) / (n_perm + 1))
mo_write_result(perm_tab, "T10_permutation_control")
mo_log("permutation null |rho| 97.5th percentile across all pairs: ",
       round(stats::quantile(perm_max, 0.975), 4),
       "; smallest observed |rho|: ", round(min(abs(obs_rho)), 4))

## 4. control B -- non-cognate RNA x protein grid
grid <- expand.grid(rna_gene = unique(pp$rna_gene), protein = rownames(Pz),
                    stringsAsFactors = FALSE)
grid$rho <- vapply(seq_len(nrow(grid)), function(i)
  sum(Rz_pairs[grid$rna_gene[i], ] * Pz[grid$protein[i], ]) / n_bin, numeric(1))
cognate_key <- paste(pp$rna_gene, pp$protein)
grid$cognate <- paste(grid$rna_gene, grid$protein) %in% cognate_key
mo_write_result(grid, "T11_cognate_vs_noncognate_grid")

wt <- stats::wilcox.test(rho ~ cognate, data = grid, conf.int = TRUE)
cog <- grid$rho[grid$cognate]; non <- grid$rho[!grid$cognate]
auc <- mean(outer(cog, non, ">")) + 0.5 * mean(outer(cog, non, "=="))
ctrl_tab <- data.frame(
  metric = c("cognate pairs (n)", "non-cognate combinations (n)",
             "median rho, cognate", "median rho, non-cognate",
             "Hodges-Lehmann shift", "shift 95% CI",
             "Wilcoxon rank-sum p", "AUC (cognate > non-cognate)"),
  value = c(length(cog), length(non), round(stats::median(cog), 4),
            round(stats::median(non), 4), round(unname(wt$estimate), 4),
            sprintf("[%.4f, %.4f]", wt$conf.int[1], wt$conf.int[2]),
            format.pval(wt$p.value, digits = 3), round(auc, 4)))
mo_write_result(ctrl_tab, "T12_cognate_specificity")
print(ctrl_tab)

## 6. cell-type level consistency (independent of the bin pairing)
## For the seven cell types both annotations contain, is the antibody highest in
## the same cell type as its transcript?  This uses each modality's own cells
## and its own annotation, so it does not depend on any spatial pairing at all.
st_cell <- MO$st_cell; sp_cell <- MO$sp_cell
panel <- MO$panel_pairs
shared_types <- sort(intersect(unique(st_cell$cell_type), unique(sp_cell$cell_type)))
st_panel <- as.matrix(SeuratObject::LayerData(st_cell, assay = "Panel", layer = "data"))
sp_panel <- as.matrix(SeuratObject::LayerData(sp_cell, assay = "Protein", layer = "data"))
rownames(st_panel) <- panel$protein_name[match(rownames(st_panel), panel$rna_gene)]

grp_mean <- function(M, g, lev) {
  out <- vapply(lev, function(l) rowMeans(M[, g == l, drop = FALSE]), numeric(nrow(M)))
  dimnames(out) <- list(rownames(M), lev)
  out
}
st_ct <- grp_mean(st_panel, st_cell$cell_type, shared_types)
sp_ct <- grp_mean(sp_panel[rownames(st_ct), , drop = FALSE], sp_cell$cell_type, shared_types)

ct_consistency <- data.frame(
  target = rownames(st_ct),
  rna_top_celltype = colnames(st_ct)[max.col(st_ct, "first")],
  protein_top_celltype = colnames(sp_ct)[max.col(sp_ct, "first")])
ct_consistency$same_top <- ct_consistency$rna_top_celltype == ct_consistency$protein_top_celltype
ct_consistency$rho_profile <- round(vapply(rownames(st_ct), function(f)
  stats::cor(st_ct[f, ], sp_ct[f, ], method = "spearman"), numeric(1)), 4)
bt <- stats::binom.test(sum(ct_consistency$same_top), nrow(ct_consistency), p = 1 / length(shared_types))
mo_write_result(ct_consistency, "T15_celltype_level_consistency")
mo_log(sprintf("cell-type level: %d of %d targets peak in the same cell type in both modalities (p = %s, binomial vs 1/%d)",
               sum(ct_consistency$same_top), nrow(ct_consistency),
               format.pval(bt$p.value, digits = 3), length(shared_types)))

## z-scored cell-type profile matrices -- source data for the paired heatmap
z_rows <- function(M) t(scale(t(M)))
mo_write_source(
  rbind(data.frame(modality = "RNA (ST)", target = rownames(st_ct),
                   as.data.frame(round(z_rows(st_ct), 4))),
        data.frame(modality = "Protein (SP)", target = rownames(sp_ct),
                   as.data.frame(round(z_rows(sp_ct), 4)))),
  "S04_celltype_marker_profiles")

## 7. source data for the correlation figures
mo_write_source(corr_tab, "S03a_rna_protein_correlation")
mo_write_source(grid, "S03b_cognate_vs_noncognate")

## bin-level spatial values for the RNA/protein side-by-side maps
map_targets <- c("CD3e", "CD68", "Pan-Cytokeratin")
map_df <- do.call(rbind, lapply(map_targets, function(pr) {
  g <- pair_table$rna_gene[pair_table$protein_name == pr][1]
  data.frame(target = pr, gene = g, x = MO$bin_meta$x, y = MO$bin_meta$y,
             rna = round(R_all[g, ], 4), protein = round(P_all[pr, ], 4))
}))
mo_write_source(map_df, "S05_marker_spatial_compare_bins")

## 8. store
MO$rna_protein <- list(
  correlation = corr_tab, permutation = perm_tab, grid = grid,
  celltype_consistency = ct_consistency,
  celltype_profiles = list(rna = st_ct, protein = sp_ct),
  controls = ctrl_tab, n_bins = n_bin)
MO$tables$correlation <- corr_tab
rm(R_all, P_all, Pz, Rz_pairs); invisible(gc())
saveRDS(MO, MO_RDS, compress = TRUE)
