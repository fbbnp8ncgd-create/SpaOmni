source("00_setup.R")

# Convert the original H5AD files without changing the observation order.
inputs <- file.path(DATA_DIR, c("adata.h5ad", "adata_codex.h5ad"))
if (!all(file.exists(inputs))) stop("Missing H5AD files: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
status <- system2("python3", c("export_h5ad.py", shQuote(DATA_DIR), shQuote(CACHE_DIR)))
if (status != 0L) stop("H5AD conversion failed.")

## 1. metadata and feature names
st_obs <- utils::read.csv(file.path(CACHE_DIR, "st_obs.csv"))
sp_obs <- utils::read.csv(file.path(CACHE_DIR, "sp_obs.csv"))
genes  <- utils::read.csv(file.path(CACHE_DIR, "st_var.csv"))$gene
prots  <- utils::read.csv(file.path(CACHE_DIR, "sp_var.csv"))$protein
uns    <- utils::read.csv(file.path(CACHE_DIR, "uns.csv"))
st_obs$spatial_cluster <- paste0("ref", st_obs$spatial_cluster)
sp_obs$spatial_cluster <- paste0("ref", sp_obs$spatial_cluster)

mo_stopifnot(!anyDuplicated(st_obs$cell_id), "duplicated ST cell ids")
mo_stopifnot(!anyDuplicated(sp_obs$cell_id), "duplicated SP cell ids")
mo_log("ST obs: ", nrow(st_obs), " cells, ", length(genes), " genes")
mo_log("SP obs: ", nrow(sp_obs), " cells, ", length(prots), " proteins")

## 2. ST count matrix (genes x cells)
shp <- scan(file.path(CACHE_DIR, "st_X_shape.txt"), quiet = TRUE)
n_cells <- as.integer(shp[1]); n_genes <- as.integer(shp[2]); nnz <- as.numeric(shp[3])
mo_stopifnot(n_cells == nrow(st_obs) && n_genes == length(genes),
             "exported ST shape disagrees with the obs/var tables")

mo_log("reading ST sparse matrix (", format(nnz, big.mark = ","), " non-zeros)...")
.x <- readBin(file.path(CACHE_DIR, "st_X_data.f32"), "numeric", n = nnz, size = 4, endian = "little")
.i <- readBin(file.path(CACHE_DIR, "st_X_indices.i32"), "integer", n = nnz, size = 4, endian = "little")
.p <- readBin(file.path(CACHE_DIR, "st_X_indptr.i32"), "integer", n = n_cells + 1L, size = 4, endian = "little")

## The AnnData file stores X as CSR over cells, which is bit-for-bit a CSC
## encoding of the transposed genes x cells matrix -- no transposition needed.
X <- new("dgCMatrix", i = .i, p = .p, x = .x,
         Dim = c(n_genes, n_cells),
         Dimnames = list(genes, st_obs$cell_id))
rm(.x, .i, .p); invisible(gc())
mo_log("ST matrix: ", nrow(X), " genes x ", ncol(X), " cells; counts integer-valued: ",
       all(X@x == round(X@x)))

## 3. cell-level QC on the full data
st_obs$nCount   <- Matrix::colSums(X)
st_obs$nFeature <- diff(X@p)

qc_tab <- do.call(rbind, lapply(split(st_obs, st_obs$high_quality), function(d) {
  data.frame(high_quality = d$high_quality[1], n_cells = nrow(d),
             median_nCount = stats::median(d$nCount),
             median_nFeature = stats::median(d$nFeature),
             pct_below_20_counts = round(100 * mean(d$nCount < 20), 2))
}))
print(qc_tab)
mo_write_result(qc_tab, "T01_st_qc_by_high_quality_flag")

## SP matrix (dense, cells x proteins)
shp_sp <- scan(file.path(CACHE_DIR, "sp_X_shape.txt"), quiet = TRUE)
P <- matrix(readBin(file.path(CACHE_DIR, "sp_X.f64"), "numeric",
                    n = shp_sp[1] * shp_sp[2], size = 8, endian = "little"),
            nrow = shp_sp[1], ncol = shp_sp[2], byrow = TRUE,
            dimnames = list(sp_obs$cell_id, prots))
mo_stopifnot(nrow(P) == nrow(sp_obs), "SP matrix / obs mismatch")
sp_obs$nCount <- rowSums(P)
mo_log("SP matrix: ", nrow(P), " cells x ", ncol(P), " proteins; intensity range ",
       round(min(P), 3), " - ", round(max(P), 1))

## 4. Source QC and common-coverage flags
st_keep <- st_obs$high_quality == 1L & st_obs$codex_common == 1L
sp_keep <- sp_obs$codex_common == 1L
mo_log("ST cells kept (high_quality & codex_common): ", sum(st_keep), " / ", nrow(st_obs))
mo_log("SP cells kept (codex_common): ", sum(sp_keep), " / ", nrow(sp_obs))

## 5. Shared 50 um grid and occupancy filter
x0 <- min(c(st_obs$x, sp_obs$x)); y0 <- min(c(st_obs$y, sp_obs$y))
bin_key <- function(x, y) {
  sprintf("bin-%d-%d", floor((x - x0) / BIN_SIZE), floor((y - y0) / BIN_SIZE))
}
st_obs$bin <- bin_key(st_obs$x, st_obs$y)
sp_obs$bin <- bin_key(sp_obs$x, sp_obs$y)

n_st_bin <- table(st_obs$bin[st_keep])
n_sp_bin <- table(sp_obs$bin[sp_keep])
cand <- intersect(names(n_st_bin), names(n_sp_bin))
bins <- sort(cand[n_st_bin[cand] >= BIN_MIN_ST & n_sp_bin[cand] >= BIN_MIN_SP])
mo_log("bins at ", BIN_SIZE, " um: ", length(cand), " occupied by both modalities, ",
       length(bins), " pass the >=", BIN_MIN_ST, " ST / >=", BIN_MIN_SP, " SP filter")

bin_xy <- do.call(rbind, strsplit(sub("^bin-", "", bins), "-"))
bin_meta <- data.frame(
  bin = bins,
  x = x0 + (as.numeric(bin_xy[, 1]) + 0.5) * BIN_SIZE,
  y = y0 + (as.numeric(bin_xy[, 2]) + 0.5) * BIN_SIZE,
  n_st_cells = as.integer(n_st_bin[bins]),
  n_sp_cells = as.integer(n_sp_bin[bins]),
  row.names = bins)

st_use <- st_keep & st_obs$bin %in% bins
sp_use <- sp_keep & sp_obs$bin %in% bins
mo_log("ST cells inside analysed bins: ", sum(st_use),
       "; SP cells inside analysed bins: ", sum(sp_use))

if (!identical(as.integer(c(sum(st_use), sum(sp_use), length(bins))),
               c(343503L, 256746L, 18415L))) {
  warning("Cell or bin counts differ from the manuscript; inspect T03.")
}

mo_write_result(data.frame(
  stage = c("Input", "Source flags", "Shared eligible bins"),
  ST = c(nrow(st_obs), sum(st_keep), sum(st_use)),
  SP = c(nrow(sp_obs), sum(sp_keep), sum(sp_use))), "filter_counts")

## 6. bin aggregation
S_st <- Matrix::sparseMatrix(
  i = which(st_use), j = match(st_obs$bin[st_use], bins), x = 1,
  dims = c(nrow(st_obs), length(bins)), dimnames = list(st_obs$cell_id, bins))
S_sp <- Matrix::sparseMatrix(
  i = which(sp_use), j = match(sp_obs$bin[sp_use], bins), x = 1,
  dims = c(nrow(sp_obs), length(bins)), dimnames = list(sp_obs$cell_id, bins))

mo_log("aggregating ST counts into bins...")
bin_counts <- methods::as(X %*% S_st, "CsparseMatrix")       # genes x bins
mo_log("bin count matrix: ", nrow(bin_counts), " x ", ncol(bin_counts),
       ", density ", round(100 * length(bin_counts@x) / prod(dim(bin_counts)), 1), "%")

## The 40,511 ST objects flagged high_quality == 0 carry no annotation in the
## source file (annotation is NA); they are already excluded by st_use, and the
## indicator simply leaves their row empty.
onehot <- function(labels, lev) {
  j <- match(labels, lev)
  keep <- !is.na(j)
  Matrix::sparseMatrix(i = which(keep), j = j[keep], x = 1,
                       dims = c(length(labels), length(lev)),
                       dimnames = list(NULL, lev))
}
st_types <- sort(unique(st_obs$annotation[st_use]))
sp_types <- sort(unique(sp_obs$annotation[sp_use]))

st_comp <- as.matrix(Matrix::t(S_st) %*% onehot(st_obs$annotation, st_types))
st_comp <- st_comp / pmax(rowSums(st_comp), 1)
colnames(st_comp) <- paste0("ST_", st_types)

sp_comp <- as.matrix(Matrix::t(S_sp) %*% onehot(sp_obs$annotation, sp_types))
sp_comp <- sp_comp / pmax(rowSums(sp_comp), 1)
colnames(sp_comp) <- paste0("SP_", sp_types)

## mean antibody intensity per bin (proteins x bins)
bin_prot <- as.matrix(t(P) %*% S_sp)
bin_prot <- sweep(bin_prot, 2, bin_meta$n_sp_cells, "/")

## Retain source spatial-cluster metadata; not used for niche fitting.
majority_by_bin <- function(labels, use_idx, bin_vec) {
  tb <- table(bin_vec[use_idx], labels[use_idx])
  stats::setNames(colnames(tb)[max.col(tb, ties.method = "first")], rownames(tb))[bins]
}
bin_meta$st_spatial_cluster_ref <- majority_by_bin(st_obs$spatial_cluster, which(st_use), st_obs$bin)
bin_meta$sp_spatial_cluster_ref <- majority_by_bin(sp_obs$spatial_cluster, which(sp_use), sp_obs$bin)

## 7. RNA-protein marker mapping (SpaOmni::mo_map_markers)
mo_log("mapping RNA markers onto the CODEX panel with mo_map_markers()...")
marker_map <- mo_map_markers(genes, prots, species = "human")
pairs_auto <- marker_map[marker_map$match_type != "unmatched", ]
pairs_auto <- pairs_auto[order(pairs_auto$protein_marker, pairs_auto$rna_marker), ]
print(pairs_auto)

## Pan-Cytokeratin has no transcript in this 5K panel (KRT8/18/19/5 absent), so
## it is added as an explicitly flagged epithelial SURROGATE and reported apart
## from the automatic matches everywhere.
surrogate <- data.frame(
  rna_marker = intersect(c("EPCAM", "KRT20"), genes),
  protein_marker = "Pan-Cytokeratin", match_type = "manual_surrogate")
pair_table <- rbind(pairs_auto, surrogate)
pair_table$rna_gene <- pair_table$rna_marker
pair_table$protein_name <- pair_table$protein_marker
unmatched_prot <- setdiff(prots, pair_table$protein_marker)
mo_log("protein targets with no transcript in the 5K panel: ",
       paste(unmatched_prot, collapse = ", "))
map_out <- pair_table[, c("rna_gene", "protein_name", "match_type")]
mo_write_result(map_out, "T02_rna_protein_marker_map")
reference_map <- read.csv("marker_map.csv")
if (!identical(unname(as.matrix(map_out)), unname(as.matrix(reference_map)))) {
  warning("Computed marker map differs from the original marker map; inspect T02.")
}

## 8. cell-level marker panels
## One representative transcript per protein target (the first alphabetically
## when several map to the same antibody, e.g. CD8A for CD8).
panel_pairs <- pair_table[!duplicated(pair_table$protein_name), ]
panel_pairs <- panel_pairs[panel_pairs$rna_gene %in% rownames(X), ]
mo_log("common panel: ", nrow(panel_pairs), " protein targets with a transcript")

## ST: log1p of counts per 10,000, with the library size taken from the FULL
## 5,001-gene matrix (not from the 13 panel genes).
st_panel_raw <- as.matrix(X[panel_pairs$rna_gene, , drop = FALSE])
st_panel_ln  <- log1p(sweep(st_panel_raw, 2, pmax(st_obs$nCount, 1), "/") * 1e4)
rownames(st_panel_ln) <- panel_pairs$rna_gene
rm(st_panel_raw)

## SP: arcsinh(x / 5), the usual CODEX transform.
sp_panel_as <- t(asinh(P[, panel_pairs$protein_name, drop = FALSE] / 5))

## Joint container panel: each modality scaled to [0, 1] by its own 99.5th
## percentile so zero stays zero and the two can share one colour bar.  Used
## for display only; niches are built from composition, never from this assay.
q_scale <- function(v) {
  q <- stats::quantile(v, 0.995, na.rm = TRUE)
  if (!is.finite(q) || q <= 0) q <- max(v, na.rm = TRUE)
  if (!is.finite(q) || q <= 0) return(rep(0, length(v)))
  pmin(v / q, 1)
}
st_panel_q <- t(apply(st_panel_ln[, st_use, drop = FALSE], 1, q_scale))
sp_panel_q <- t(apply(sp_panel_as[, sp_use, drop = FALSE], 1, q_scale))
rownames(st_panel_q) <- rownames(sp_panel_q) <- panel_pairs$protein_name
colnames(st_panel_q) <- st_obs$cell_id[st_use]
colnames(sp_panel_q) <- sp_obs$cell_id[sp_use]

## 9. release the cell-level ST count matrix
gene_nonzero_cells <- tabulate(X@i + 1L, nbins = nrow(X))
names(gene_nonzero_cells) <- rownames(X)
rm(X, S_st, S_sp); invisible(gc())
mo_log("released the cell-level ST count matrix")

## 10. Seurat objects
bin_md <- cbind(bin_meta, st_comp, sp_comp)
bin_md_noxy <- bin_md[, setdiff(colnames(bin_md), c("x", "y")), drop = FALSE]

st_bin <- load_st_data(counts = bin_counts, coords = bin_meta[, c("x", "y")],
                       meta = bin_md_noxy, assay = "Spatial")
st_bin <- st_normalize(st_bin, method = "LogNormalize")
st_bin$st_dominant_type <- sub("^ST_", "", colnames(st_comp)[max.col(st_comp, "first")])

sp_bin <- load_sp_data(protein_matrix = t(bin_prot), coords = bin_meta[, c("x", "y")],
                       meta = bin_md_noxy, assay = "Protein")
sp_bin <- sp_normalize(sp_bin, method = "arcsinh", cofactor = 5)
sp_bin$sp_dominant_type <- sub("^SP_", "", colnames(sp_comp)[max.col(sp_comp, "first")])

## The assay holds values that are ALREADY log-normalised; the counts layer is
## a storage slot, not raw counts, and `data` is set to the same matrix.
st_cell_md <- data.frame(
  row.names = st_obs$cell_id[st_use],
  x = st_obs$x[st_use], y = st_obs$y[st_use],
  cell_type = st_obs$annotation[st_use],
  spatial_cluster_ref = st_obs$spatial_cluster[st_use],
  nCount = st_obs$nCount[st_use], nFeature = st_obs$nFeature[st_use],
  bin = st_obs$bin[st_use], modality = "ST")
st_cell <- load_sp_data(protein_matrix = t(st_panel_ln[, st_use, drop = FALSE]),
                        coords = st_cell_md[, c("x", "y")], meta = st_cell_md,
                        assay = "Panel")
SeuratObject::LayerData(st_cell, assay = "Panel", layer = "data") <-
  SeuratObject::LayerData(st_cell, assay = "Panel", layer = "counts")

sp_cell_md <- data.frame(
  row.names = sp_obs$cell_id[sp_use],
  x = sp_obs$x[sp_use], y = sp_obs$y[sp_use],
  cell_type = sp_obs$annotation[sp_use],
  spatial_cluster_ref = sp_obs$spatial_cluster[sp_use],
  nCount = sp_obs$nCount[sp_use], bin = sp_obs$bin[sp_use], modality = "SP")
sp_cell <- load_sp_data(protein_matrix = P[sp_use, , drop = FALSE],
                        coords = sp_cell_md[, c("x", "y")], meta = sp_cell_md,
                        assay = "Protein")
sp_cell <- sp_normalize(sp_cell, method = "arcsinh", cofactor = 5)

## mo_joint_niche() reads coordinates and ONE categorical column; the assay is
## only a carrier.  The categorical column keeps each modality's original
## annotation verbatim and tags which platform produced it, so no label is
## merged, renamed or invented.
joint_panel <- cbind(st_panel_q, sp_panel_q)
colnames(joint_panel) <- c(paste0("ST_", colnames(st_panel_q)),
                           paste0("SP_", colnames(sp_panel_q)))
joint_md <- data.frame(
  row.names = colnames(joint_panel),
  x = c(st_cell_md$x, sp_cell_md$x), y = c(st_cell_md$y, sp_cell_md$y),
  modality = c(rep("ST", nrow(st_cell_md)), rep("SP", nrow(sp_cell_md))),
  cell_type = c(st_cell_md$cell_type, sp_cell_md$cell_type),
  spatial_cluster_ref = c(st_cell_md$spatial_cluster_ref, sp_cell_md$spatial_cluster_ref),
  bin = c(st_cell_md$bin, sp_cell_md$bin))
joint_md$joint_celltype <- paste0(ifelse(joint_md$modality == "ST", "RNA:", "PROT:"),
                                  joint_md$cell_type)
joint_cell <- load_sp_data(protein_matrix = t(joint_panel),
                           coords = joint_md[, c("x", "y")], meta = joint_md,
                           assay = "CommonPanel")
SeuratObject::LayerData(joint_cell, assay = "CommonPanel", layer = "data") <-
  SeuratObject::LayerData(joint_cell, assay = "CommonPanel", layer = "counts")

mo_log("objects built: st_bin ", ncol(st_bin), " bins x ", nrow(st_bin), " genes; ",
       "sp_bin ", ncol(sp_bin), " bins x ", nrow(sp_bin), " proteins; ",
       "st_cell ", ncol(st_cell), "; sp_cell ", ncol(sp_cell),
       "; joint_cell ", ncol(joint_cell))

## 11. data-overview tables
overview <- data.frame(
  item = c("ST platform unit", "ST cells (all)", "ST cells (analysed)",
           "ST genes in panel", "ST median counts per cell",
           "ST median genes per cell", "SP platform unit", "SP cells (all)",
           "SP cells (analysed)", "SP proteins in panel", "bin size (um)",
           "bins analysed", "ST cells per bin (median)", "SP cells per bin (median)",
           "RNA-protein pairs (automatic)", "RNA-protein pairs (surrogate)",
           "protein targets with no transcript"),
  value = c("segmented cell", nrow(st_obs), sum(st_use), length(genes),
            stats::median(st_obs$nCount[st_use]), stats::median(st_obs$nFeature[st_use]),
            "segmented cell", nrow(sp_obs), sum(sp_use), length(prots),
            BIN_SIZE, length(bins), stats::median(bin_meta$n_st_cells),
            stats::median(bin_meta$n_sp_cells),
            sum(pair_table$match_type != "manual_surrogate"),
            sum(pair_table$match_type == "manual_surrogate"),
            paste(unmatched_prot, collapse = "/")))
mo_write_result(overview, "T03_data_overview")

ct_tab <- rbind(
  data.frame(modality = "ST (RNA)", cell_type = names(table(st_cell_md$cell_type)),
             n = as.integer(table(st_cell_md$cell_type))),
  data.frame(modality = "SP (protein)", cell_type = names(table(sp_cell_md$cell_type)),
             n = as.integer(table(sp_cell_md$cell_type))))
ct_tab$pct <- round(100 * ct_tab$n / stats::ave(ct_tab$n, ct_tab$modality, FUN = sum), 2)
mo_write_result(ct_tab, "T04_celltype_counts")

## 12. write the single integrated object
MO <- list(
  meta = list(
    created = Sys.time(), bin_size = BIN_SIZE, seed = SEED,
    spaomni_version = as.character(packageVersion("SpaOmni")),
    uns = uns,
    note = paste("ST = 5K in-situ gene panel; SP = CODEX 16-plex.",
                 "Cell-type labels are the originals shipped with the data.",
                 "spatial_cluster is a post-hoc reference and is never used",
                 "to build or tune any result in this study.")),
  st_bin = st_bin, sp_bin = sp_bin, st_cell = st_cell, sp_cell = sp_cell,
  joint_cell = joint_cell, bin_meta = bin_meta,
  st_comp = st_comp, sp_comp = sp_comp, bin_prot = bin_prot,
  pair_table = pair_table, marker_map = marker_map, panel_pairs = panel_pairs,
  unmatched_protein = unmatched_prot, gene_nonzero_cells = gene_nonzero_cells,
  tables = list(overview = overview, celltypes = ct_tab, qc = qc_tab))

saveRDS(MO, MO_RDS, compress = TRUE)
