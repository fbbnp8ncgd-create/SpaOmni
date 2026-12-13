#!/usr/bin/env Rscript
source("00_setup.R")

# Prefer the original Sample4 CSVs. Export from the cohort H5AD only if absent.
sample_files <- file.path(DATA_DIR, c("tnbc_sample4_protein.csv",
                                     "tnbc_sample4_coords.csv",
                                     "tnbc_sample4_meta.csv"))
if (any(file.exists(sample_files)) && !all(file.exists(sample_files))) {
  stop("Supply all three Sample4 CSVs, or remove the partial set.")
}
original_csv <- all(file.exists(sample_files))
if (!original_csv || file.exists(H5AD)) {
  cohort <- read_tnbc_h5ad(c("cellSize", "all_group_name2"),
                           optional_extra = original_csv)
  idx <- which(cohort$meta$SampleID == 4L)
  stopifnot(length(idx) == 6616L)
  h5_prot <- t(cohort$X[, idx, drop = FALSE])
  h5_coords <- cohort$meta[idx, c("cell_id", "x", "y"), drop = FALSE]
  meta_cols <- intersect(c("cell_id", "SampleID", "cellSize", "all_group_name",
                           "all_group_name2"), names(cohort$meta))
  h5_meta <- cohort$meta[idx, meta_cols, drop = FALSE]
  rm(cohort)
  if (!original_csv) {
    dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
    write.csv(h5_prot, sample_files[1])
    write.csv(h5_coords, sample_files[2], row.names = FALSE)
    write.csv(h5_meta, sample_files[3], row.names = FALSE)
    warning("Sample4 exported from H5AD; equivalence to the original CSVs is unverified.")
  }
}

prot_df <- read.csv(file.path(DATA_DIR, "tnbc_sample4_protein.csv"),
                    row.names = 1, check.names = FALSE)
coord_df <- read.csv(file.path(DATA_DIR, "tnbc_sample4_coords.csv"),
                     check.names = FALSE)
rownames(coord_df) <- coord_df$cell_id
meta_df <- read.csv(file.path(DATA_DIR, "tnbc_sample4_meta.csv"),
                    check.names = FALSE)
rownames(meta_df) <- meta_df$cell_id

stopifnot(identical(sort(rownames(prot_df)), sort(rownames(coord_df))),
          identical(sort(rownames(prot_df)), sort(rownames(meta_df))))

# Compare the two inputs when both are available, without replacing the CSVs.
if (original_csv && exists("h5_prot")) {
  ids <- rownames(prot_df)
  same_ids <- setequal(ids, rownames(h5_prot))
  same_proteins <- setequal(colnames(prot_df), colnames(h5_prot))
  same_values <- function(a, b) isTRUE(all.equal(
    unname(as.matrix(a)), unname(as.matrix(b)), tolerance = 1e-10))
  checks <- c(
    cell_ids = same_ids,
    protein_names = same_proteins,
    cell_order = identical(ids, rownames(h5_prot)),
    protein_order = identical(colnames(prot_df), colnames(h5_prot)),
    expression = same_ids && same_proteins &&
      same_values(prot_df, h5_prot[ids, colnames(prot_df), drop = FALSE]),
    coordinates = same_ids && same_values(coord_df[ids, c("x", "y")],
                                           h5_coords[ids, c("x", "y")]),
    cellSize = "cellSize" %in% names(h5_meta) && same_ids && same_values(meta_df[ids, "cellSize", drop = FALSE],
                                       h5_meta[ids, "cellSize", drop = FALSE]),
    SampleID = same_ids && identical(as.character(meta_df[ids, "SampleID"]),
                                     as.character(h5_meta[ids, "SampleID"])),
    all_group_name = same_ids && identical(as.character(meta_df[ids, "all_group_name"]),
                                           as.character(h5_meta[ids, "all_group_name"])),
    all_group_name2 = "all_group_name2" %in% names(h5_meta) && same_ids && identical(as.character(meta_df[ids, "all_group_name2"]),
                                            as.character(h5_meta[ids, "all_group_name2"]))
  )
  write_tab(data.frame(check = names(checks), match = unname(checks)),
            "01_sample4_input_comparison")
  if (!all(checks)) warning("H5AD differs from original Sample4 CSVs; inspect 01_sample4_input_comparison.csv. Using the CSVs.")
}

orig_mat <- as.matrix(prot_df)  # Cells x proteins; already transformed.
storage.mode(orig_mat) <- "double"
stopifnot(nrow(orig_mat) == 6616L, ncol(orig_mat) == 36L)
step_log("01 | matrix ", nrow(orig_mat), " cells x ", ncol(orig_mat), " proteins; ",
         "range [", round(min(orig_mat), 3), ", ", round(max(orig_mat), 3), "]")

# Input intensities are already arcsinh-transformed. Shift only the counts layer.
shift <- abs(min(orig_mat, na.rm = TRUE)) + 1e-3

sp <- load_sp_data(
  protein_matrix = orig_mat + shift,
  coords = coord_df[, c("x", "y"), drop = FALSE],
  meta   = meta_df[, setdiff(colnames(meta_df), "cell_id"), drop = FALSE],
  assay  = ASSAY,
  strict = TRUE
)

orig_pxc <- t(orig_mat[colnames(sp), , drop = FALSE])
rownames(orig_pxc) <- gsub("_", "-", rownames(orig_pxc))
orig_pxc <- orig_pxc[rownames(sp[[ASSAY]]), colnames(sp), drop = FALSE]
sp <- Seurat::SetAssayData(sp, assay = ASSAY, layer = "data",
                           new.data = orig_pxc)
sp@misc$normalisation <- list(
  source = "Keren et al. 2018 published scaled expression",
  counts_layer = sprintf("published values + %.4f (non-negativity shift only)", shift),
  data_layer = "published values, untouched"
)

# 2. the published fine-grained annotation, used AS IS
sp$sp_cell_type <- factor(as.character(sp$all_group_name),
                          levels = CELLTYPE_LEVELS)
stopifnot(!any(is.na(sp$sp_cell_type)))
sp$sp_cell_class <- factor(as.character(sp$all_group_name2))   # Tumor/Immune/Stroma
sp_before <- sp_qc(sp, assay = ASSAY, min_counts = 1, min_proteins = 1)
sp <- sp_filter(sp_before, assay = ASSAY, min_counts = 1, min_proteins = 1)
stopifnot(ncol(sp) == 6616L, nrow(sp) == 36L)
step_log("01 | after sp_filter: ", ncol(sp), " cells")

qc_tab <- data.frame(
  cell_id       = colnames(sp),
  nCount_Protein  = sp[[paste0("nCount_", ASSAY)]][, 1],
  nFeature_Protein = sp[[paste0("nFeature_", ASSAY)]][, 1],
  cellSize      = sp$cellSize,
  cell_type     = as.character(sp$sp_cell_type)
)
write_tab(qc_tab, "01_qc_per_cell")

# 4. PCA / UMAP / unsupervised clusters (QC context only)
sp <- sp_dimred(sp, npcs = 30, dims = 1:20, resolution = 0.8,
                assay = ASSAY, seed = SEED)

# 5. cell-type composition
ct_tab <- as.data.frame(table(cell_type = sp$sp_cell_type))
ct_tab$percent <- round(100 * ct_tab$Freq / sum(ct_tab$Freq), 3)
names(ct_tab)[2] <- "n_cells"
write_tab(ct_tab, "01_celltype_counts")
print(ct_tab)

saveRDS(sp, file.path(RDS_DIR, "sp_01_celltype.rds"))
