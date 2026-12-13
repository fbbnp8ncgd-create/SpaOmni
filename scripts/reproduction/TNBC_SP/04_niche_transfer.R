#!/usr/bin/env Rscript
source("00_setup.R")

library(hdf5r)

ns <- asNamespace("SpaOmni")
ccx_contact_graph  <- get(".ccx_contact_graph",  envir = ns)
ccx_row_normalize  <- get(".ccx_row_normalize",  envir = ns)
niche_onehot       <- get(".niche_onehot",       envir = ns)
ccx_fuse           <- get(".ccx_fuse",           envir = ns)
ccx_motif_features <- get(".ccx_motif_features", envir = ns)


# 1) Sample4 reference niches

message("Load Sample4 sp_final.rds")
sp4 <- readRDS(file.path(RDS_DIR, "sp_final.rds"))
ref_labels <- as.character(sp4$sp_niche)
names(ref_labels) <- colnames(sp4)
stopifnot(length(unique(ref_labels)) == 6L)
message("Sample4 niche sizes:")
print(table(factor(ref_labels, levels = NICHE_LEVELS)))

# 2) Cohort h5ad

cohort <- read_tnbc_h5ad("subtype")
X <- cohort$X
meta <- cohort$meta
names(meta)[names(meta) == "all_group_name"] <- "sp_cell_type"
rm(cohort)
message("Cohort cells=", nrow(meta), " samples=", length(unique(meta$SampleID)))

s4_ids <- colnames(sp4)
overlap <- sum(s4_ids %in% rownames(meta))
message("Sample4 cells overlapping h5ad: ", overlap, "/", length(s4_ids))
if (overlap < length(s4_ids) * 0.95) {
  stop("Sample4 cell IDs do not match h5ad well enough for transfer.")
}

# 3) Per-sample CCX embedding

samples <- sort(unique(meta$SampleID))
emb_list <- vector("list", length(samples))
names(emb_list) <- as.character(samples)

for (i in seq_along(samples)) {
  sid <- samples[i]
  idx <- which(meta$SampleID == sid)
  message(sprintf("CCX embed SampleID=%s n=%d (%d/%d)",
              sid, length(idx), i, length(samples)))
  coords <- as.matrix(meta[idx, c("x", "y")])
  ctypes <- as.character(meta$sp_cell_type[idx])
  prot <- Matrix::Matrix(X[, idx, drop = FALSE], sparse = TRUE)
  A <- ccx_contact_graph(coords, graph = CCX_GRAPH, k = 15L,
                         max_dist = ccx_max_dist(coords))
  Nrow <- ccx_row_normalize(A)
  M <- niche_onehot(ctypes)
  comp <- as.matrix(Nrow %*% M)
  colnames(comp) <- paste0("comp_", colnames(M))
  state <- as.matrix(Nrow %*% Matrix::t(prot))
  colnames(state) <- paste0("state_", rownames(prot))
  motif <- ccx_motif_features(A, M)
  emb <- ccx_fuse(comp, state, motif, w = CCX_WEIGHTS)
  rownames(emb) <- rownames(meta)[idx]
  emb_list[[as.character(sid)]] <- emb
}

all_cols <- Reduce(union, lapply(emb_list, colnames))
align_emb <- function(m) {
  out <- matrix(0, nrow = nrow(m), ncol = length(all_cols),
                dimnames = list(rownames(m), all_cols))
  common <- intersect(colnames(m), all_cols)
  out[, common] <- m[, common, drop = FALSE]
  out
}
emb_all <- do.call(rbind, lapply(emb_list, align_emb))

# 4) Sample4 centres -> transfer

message("Compute Sample4 niche centres and transfer")
s4_in <- intersect(s4_ids, rownames(emb_all))
emb_s4 <- emb_all[s4_in, , drop = FALSE]
lab_s4 <- ref_labels[s4_in]
ok <- !is.na(lab_s4)
emb_s4 <- emb_s4[ok, , drop = FALSE]
lab_s4 <- lab_s4[ok]

centers <- t(sapply(NICHE_LEVELS, function(nl) {
  colMeans(emb_s4[lab_s4 == nl, , drop = FALSE])
}))
rownames(centers) <- NICHE_LEVELS
utils::write.csv(centers, file.path(TABLES, "sample4_niche_centers.csv"))

assign_niche <- function(emb, centers) {
  d2 <- matrix(NA_real_, nrow(emb), nrow(centers))
  for (j in seq_len(nrow(centers))) {
    diff <- sweep(emb, 2, centers[j, ], "-")
    d2[, j] <- rowSums(diff * diff)
  }
  rownames(centers)[max.col(-d2, ties.method = "first")]
}

meta$sp_niche <- NA_character_
meta[s4_in, "sp_niche"] <- as.character(ref_labels[s4_in])
other <- setdiff(rownames(emb_all), s4_in)
message("Assigning ", length(other), " non-Sample4 cells to Sample4 centres")
meta[other, "sp_niche"] <- assign_niche(emb_all[other, , drop = FALSE], centers)
miss <- is.na(meta$sp_niche)
if (any(miss)) {
  meta$sp_niche[miss] <- assign_niche(
    emb_all[rownames(meta)[miss], , drop = FALSE], centers
  )
}
message("Transferred niche sizes:")
print(table(factor(meta$sp_niche, levels = NICHE_LEVELS)))

utils::write.csv(
  data.frame(
    method = "Sample4 6-niche centres transferred (nearest centroid in CCX)",
    reference = "results_sample4/rds/sp_final.rds",
    graph = CCX_GRAPH, prune_quantile = CCX_PRUNE, n_niches = NICHE_K,
    comp_weight = CCX_WEIGHTS[1], state_weight = CCX_WEIGHTS[2],
    motif_weight = CCX_WEIGHTS[3],
    n_cells_cohort = nrow(meta),
    n_samples = length(unique(meta$SampleID)),
    stringsAsFactors = FALSE
  ),
  file.path(TABLES, "transfer_info.csv"), row.names = FALSE
)

# 5) Patient proportions + clinical

prop_tab <- function(df, id_col, group_col) {
  tab <- as.data.frame(table(df[[id_col]], df[[group_col]]),
                       stringsAsFactors = FALSE)
  colnames(tab) <- c("SampleID", "group", "n")
  tab$SampleID <- as.integer(as.character(tab$SampleID))
  tot <- aggregate(n ~ SampleID, tab, sum)
  colnames(tot)[2] <- "total"
  tab <- merge(tab, tot, by = "SampleID")
  tab$prop <- tab$n / tab$total
  wide <- reshape(tab[, c("SampleID", "group", "prop")],
                  idvar = "SampleID", timevar = "group", direction = "wide")
  colnames(wide) <- sub("^prop\\.", "", colnames(wide))
  wide[is.na(wide)] <- 0
  wide
}

niche_prop <- prop_tab(meta, "SampleID", "sp_niche")
for (nl in NICHE_LEVELS) {
  if (!nl %in% colnames(niche_prop)) niche_prop[[nl]] <- 0
}
niche_prop <- niche_prop[, c("SampleID", NICHE_LEVELS)]

maj <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}
arch_h5 <- aggregate(subtype ~ SampleID, meta, maj)

clin <- utils::read.csv(CLIN_CSV, stringsAsFactors = FALSE)
colnames(clin)[colnames(clin) == "ID"] <- "SampleID"
clin$OS_time  <- as.numeric(clin$Survival_time)
clin$OS_event <- as.integer(clin$Survival)

dat <- merge(niche_prop, clin, by = "SampleID", all = FALSE)
dat <- merge(dat, arch_h5, by = "SampleID", all.x = TRUE)
dat <- dat[, c("SampleID", NICHE_LEVELS, "Architecture", "OS_time",
               "OS_event", "subtype")]
stopifnot(nrow(dat) == 33L, !anyDuplicated(dat$SampleID))
message("Patients with transferred niches + clinical: n=", nrow(dat))
utils::write.csv(dat, file.path(TABLES, "patient_niche_prop_clinical.csv"),
                 row.names = FALSE)
utils::write.csv(niche_prop,
                 file.path(TABLES, "patient_sp_niche_proportions.csv"),
                 row.names = FALSE)
utils::write.csv(
  meta[, c("cell_id", "SampleID", "sp_niche", "sp_cell_type")],
  file.path(TABLES, "cell_sp_niche_assignment.csv"), row.names = FALSE
)
