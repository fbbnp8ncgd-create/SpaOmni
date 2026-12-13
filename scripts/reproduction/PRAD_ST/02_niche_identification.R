# Scan K=6:14, select within 8:12, then fit the final MSGD partition.
local({
source("00_setup.R")
check_msgd_kmeans()

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(cluster)
  library(aricode)
})

obj <- readRDS(CHECKPOINT)
cat(sprintf("  checkpoint: %d genes x %d cells\n", nrow(obj), ncol(obj)))

K_RANGE <- 6:14
K_CANDIDATES <- 8:12
MIN_NICHE_FRAC <- 0.01
SIL_SUBSAMPLE <- 20000

cat("\nMSGD parameters:\n"); str(MSGD)

ch_db_index <- function(emb, lab) {
  lv <- unique(lab); K <- length(lv)
  overall <- colMeans(emb)
  cent <- t(vapply(lv, function(l) colMeans(emb[lab == l, , drop = FALSE]),
                   numeric(ncol(emb))))
  nk <- vapply(lv, function(l) sum(lab == l), numeric(1))
  wss <- vapply(seq_along(lv), function(j) {
    sum((sweep(emb[lab == lv[j], , drop = FALSE], 2, cent[j, ], "-"))^2)
  }, numeric(1))
  bss <- sum(nk * rowSums(sweep(cent, 2, overall, "-")^2))
  ch <- (bss / (K - 1)) / (sum(wss) / (nrow(emb) - K))
  s <- sqrt(wss / nk)                      # mean within-cluster scatter
  d <- as.matrix(dist(cent))
  diag(d) <- Inf
  db <- mean(vapply(seq_along(lv), function(i)
    max((s[i] + s) / d[i, ], na.rm = TRUE), numeric(1)))
  c(calinski_harabasz = ch, davies_bouldin = db)
}

spatial_coherence <- function(lab, from, to) {
  mean(lab[from] == lab[to])
}

transcript_distinctness <- function(expr, lab) {
  lv <- sort(unique(lab))
  pb <- vapply(lv, function(l) Matrix::rowMeans(expr[, lab == l, drop = FALSE]),
               numeric(nrow(expr)))
  cc <- stats::cor(pb)
  mean(1 - cc[upper.tri(cc)])
}

net <- obj@misc$spatial_network
if (is.null(net)) stop("Run 01_preprocessing.R first (spatial network missing).")

hvg <- VariableFeatures(obj)
expr_hvg <- GetAssayData(obj, assay = "Spatial", layer = "data")[hvg, ]

set.seed(SEED)
sil_idx <- sort(sample.int(ncol(obj), min(SIL_SUBSAMPLE, ncol(obj))))

as_code <- function(x) as.integer(factor(as.character(x)))
region <- as_code(obj$region_annotation)

rows <- list()
labels_all <- list()
emb_ref <- NULL

for (K in K_RANGE) {
  step(sprintf("MSGD with n_niches = %d", K))
  t0 <- Sys.time()

  o <- do.call(st_define_niche, c(list(obj = obj, n_niches = K), MSGD))
  emb <- o@misc$msgd_embedding
  lab <- o$spatial_niche

  if (is.null(emb_ref)) {
    emb_ref <- emb
  } else if (!isTRUE(all.equal(emb_ref, emb, tolerance = 1e-8))) {
    stop("The MSGD embedding changed between K values; metrics are not ",
         "comparable. Check the parameters held fixed in MSGD.")
  }

  sizes <- table(lab)
  idx <- ch_db_index(emb, lab)
  sil <- cluster::silhouette(as.integer(factor(lab[sil_idx])),
                             dist(emb[sil_idx, , drop = FALSE]))
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  rows[[as.character(K)]] <- data.frame(
    K = K,
    silhouette = mean(sil[, 3]),
    calinski_harabasz = idx[["calinski_harabasz"]],
    davies_bouldin = idx[["davies_bouldin"]],
    spatial_coherence = spatial_coherence(lab, net$from, net$to),
    transcript_distinctness = transcript_distinctness(expr_hvg, lab),
    mean_confidence = mean(o$niche_confidence),
    norm_interface_entropy = mean(o$niche_interface) / log(K),
    min_niche_frac = min(sizes) / length(lab),
    n_niches_below_1pct = sum(sizes / length(lab) < MIN_NICHE_FRAC),
    ARI_vs_region = aricode::ARI(as_code(lab), region),
    NMI_vs_region = aricode::NMI(as_code(lab), region),
    runtime_min = elapsed
  )
  labels_all[[paste0("K", K)]] <- lab
  print(rows[[as.character(K)]], row.names = FALSE)
  rm(o); invisible(gc())
}

scan <- do.call(rbind, rows)
rownames(scan) <- NULL

step("Applying the pre-declared selection rule")

z <- function(v) { s <- sd(v); if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s }
scan$composite_score <- rowMeans(cbind(
  z(scan$silhouette),
  z(scan$calinski_harabasz),
  z(-scan$davies_bouldin),
  z(scan$spatial_coherence),
  z(scan$transcript_distinctness)
))
scan$meets_size_constraint <- scan$n_niches_below_1pct == 0
scan$in_candidate_range <- scan$K %in% K_CANDIDATES

print(scan, row.names = FALSE)
write_tab(scan, "S_msgd_k_scan")

elig <- scan[scan$in_candidate_range & scan$meets_size_constraint, ]
if (nrow(elig) == 0) {
  cat("\n  No K in 8..12 keeps every niche above 1% of cells; falling back to ",
      "the full scanned range.\n", sep = "")
  elig <- scan[scan$meets_size_constraint, ]
}
if (nrow(elig) == 0) stop("No K satisfies the size constraint.")

K_BEST <- elig$K[which.max(elig$composite_score)]
cat(sprintf("\n  selected K = %d (composite %.3f)\n", K_BEST,
            max(elig$composite_score)))

best_overall <- scan$K[which.max(ifelse(scan$meets_size_constraint,
                                        scan$composite_score, -Inf))]
cat(sprintf("  best K over the whole scanned range 6..14: %d\n", best_overall))
if (best_overall != K_BEST) {
  cat(sprintf("  margin over the selected K: %.3f composite units\n",
              max(scan$composite_score[scan$meets_size_constraint]) -
                max(elig$composite_score)))
}

step("Label agreement between neighbouring K")

pairs <- data.frame(K1 = head(K_RANGE, -1), K2 = tail(K_RANGE, -1))
pairs$ARI <- mapply(function(a, b)
  aricode::ARI(as_code(labels_all[[paste0("K", a)]]),
               as_code(labels_all[[paste0("K", b)]])),
  pairs$K1, pairs$K2)
pairs$NMI <- mapply(function(a, b)
  aricode::NMI(as_code(labels_all[[paste0("K", a)]]),
               as_code(labels_all[[paste0("K", b)]])),
  pairs$K1, pairs$K2)
print(pairs, row.names = FALSE)
write_tab(pairs, "S_msgd_k_adjacent_agreement")

sizes_df <- do.call(rbind, lapply(names(labels_all), function(nm) {
  tb <- table(labels_all[[nm]])
  data.frame(K = as.integer(sub("^K", "", nm)), niche = names(tb),
             n_cells = as.integer(tb),
             frac = as.numeric(tb) / sum(tb))
}))
write_tab(sizes_df, "S_msgd_k_niche_sizes")

writeLines(as.character(K_BEST), file.path(PATHS$cache, "K_BEST.txt"))
cat("\n  K_BEST written to cache/K_BEST.txt\n")

})

local({
source("00_setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

obj <- readRDS(CHECKPOINT)
K_BEST <- as.integer(readLines(file.path(PATHS$cache, "K_BEST.txt")))
if (K_BEST != 8L) stop("K scan differs from the reference K=8; inspect scan results.")
cat(sprintf("  checkpoint: %d genes x %d cells | K = %d\n",
            nrow(obj), ncol(obj), K_BEST))


step(sprintf("Final MSGD run, n_niches = %d", K_BEST))

obj <- do.call(st_define_niche, c(list(obj = obj, n_niches = K_BEST), MSGD))

ord <- names(sort(table(obj$spatial_niche), decreasing = TRUE))
obj$spatial_niche <- factor(obj$spatial_niche, levels = ord)

cat("\n  niche sizes:\n"); print(table(obj$spatial_niche))

emb <- obj@misc$msgd_embedding
cat(sprintf("  MSGD embedding: %d cells x %d dims\n", nrow(emb), ncol(emb)))

obj@misc$msgd_params <- c(MSGD, list(n_niches = K_BEST,
                                     reference_nstart = 10, reference_iter_max = 50,
                                     kmeans_settings_confirmed = check_msgd_kmeans(),
                                     spaomni_version =
                                       as.character(utils::packageVersion("SpaOmni"))))
write_tab(data.frame(parameter = names(obj@misc$msgd_params),
                     value = vapply(obj@misc$msgd_params,
                                    function(x) paste(x, collapse = ","),
                                    character(1)), row.names = NULL),
          "msgd_parameters")

step("Niche size and soft-membership statistics")

niche_stats <- obj@meta.data %>%
  group_by(niche = spatial_niche) %>%
  summarise(n_cells = n(),
            pct_cells = 100 * n() / nrow(obj@meta.data),
            mean_confidence = mean(niche_confidence),
            median_confidence = median(niche_confidence),
            mean_interface_entropy = mean(niche_interface),
            norm_interface_entropy = mean(niche_interface) / log(K_BEST),
            .groups = "drop") %>%
  as.data.frame()
print(niche_stats, row.names = FALSE)
write_tab(niche_stats, "niche_stats")

step("Niche x cell-type composition")

ct_tab <- table(obj$spatial_niche, obj$cell_type)
comp_prop <- sweep(ct_tab, 1, rowSums(ct_tab), "/")          # rows sum to 1
global_prop <- colSums(ct_tab) / sum(ct_tab)
comp_lor <- log2(sweep(comp_prop + 1e-6, 2, global_prop + 1e-6, "/"))

write_tab(data.frame(niche = rownames(ct_tab), as.data.frame.matrix(ct_tab),
                     check.names = FALSE), "niche_celltype_counts")
write_tab(data.frame(niche = rownames(comp_prop),
                     as.data.frame.matrix(round(comp_prop, 5)),
                     check.names = FALSE), "niche_celltype_proportion")
write_tab(data.frame(niche = rownames(comp_lor),
                     as.data.frame.matrix(round(comp_lor, 4)),
                     check.names = FALSE), "niche_celltype_log2enrichment")

cat("\n  dominant cell types per niche:\n")
for (n in rownames(comp_prop)) {
  top <- sort(comp_prop[n, ], decreasing = TRUE)[1:3]
  cat(sprintf("    %-10s %s\n", n,
              paste(sprintf("%s %.1f%%", names(top), 100 * top), collapse = " | ")))
}

chi <- suppressWarnings(chisq.test(ct_tab))
cat(sprintf("\n  niche x cell-type chi-square: X2 = %.4g, df = %d, p = %.3g\n",
            chi$statistic, chi$parameter, chi$p.value))
write_tab(data.frame(statistic = unname(chi$statistic), df = unname(chi$parameter), p = chi$p.value), "niche_celltype_chisq")
resid_df <- data.frame(niche = rownames(ct_tab),
                       as.data.frame.matrix(round(chi$stdres, 3)),
                       check.names = FALSE)
write_tab(resid_df, "niche_celltype_chisq_stdres")

step("Local neighbourhood composition per niche (SpaOmni::st_neighborhood_composition)")

if (is.null(obj@misc$neighbor_composition)) {
  obj <- st_neighborhood_composition(obj, group_by = "cell_type",
                                     network = obj@misc$spatial_network)
}
nb <- obj@misc$neighbor_composition

niche_fac <- obj$spatial_niche
nb_by_niche <- t(vapply(levels(niche_fac), function(n)
  colMeans(nb[niche_fac == n, , drop = FALSE]), numeric(ncol(nb))))
write_tab(data.frame(niche = rownames(nb_by_niche),
                     as.data.frame(round(nb_by_niche, 5)), check.names = FALSE),
          "niche_neighborhood_composition")

shannon <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
obj$neighborhood_entropy <- apply(nb, 1, shannon)
mix <- obj@meta.data %>%
  group_by(niche = spatial_niche) %>%
  summarise(mean_neighborhood_entropy = mean(neighborhood_entropy),
            sd_neighborhood_entropy = sd(neighborhood_entropy),
            .groups = "drop") %>% as.data.frame()
print(mix, row.names = FALSE)
write_tab(mix, "niche_neighborhood_entropy")

step("Niche similarity: composition vs transcriptome vs neighbourhood")

sim_comp <- st_niche_similarity(obj, niche_col = "spatial_niche",
                                group_by = "cell_type")
sim_comp <- sim_comp[levels(niche_fac), levels(niche_fac)]   # fix the order
write_tab(data.frame(niche = rownames(sim_comp), as.data.frame(round(sim_comp, 4)),
                     check.names = FALSE), "niche_composition_similarity")

expr <- GetAssayData(obj, assay = "Spatial", layer = "data")
pseudobulk <- vapply(levels(niche_fac), function(n)
  Matrix::rowMeans(expr[, niche_fac == n, drop = FALSE]), numeric(nrow(expr)))
colnames(pseudobulk) <- levels(niche_fac)
write_tab(data.frame(gene = rownames(pseudobulk), as.data.frame(pseudobulk),
                     check.names = FALSE), "niche_pseudobulk_expression")

hvg <- VariableFeatures(obj)
sim_expr <- cor(pseudobulk[hvg, ], method = "pearson")
write_tab(data.frame(niche = rownames(sim_expr), as.data.frame(round(sim_expr, 4)),
                     check.names = FALSE), "niche_transcriptional_similarity")

pb_centered <- pseudobulk[hvg, ] - rowMeans(pseudobulk[hvg, ])
sim_expr_c <- cor(pb_centered, method = "pearson")
write_tab(data.frame(niche = rownames(sim_expr_c),
                     as.data.frame(round(sim_expr_c, 4)), check.names = FALSE),
          "niche_transcriptional_similarity_centered")

cos_sim <- function(M) {
  M <- M / sqrt(rowSums(M^2))
  M %*% t(M)
}
sim_nb <- cos_sim(nb_by_niche)
write_tab(data.frame(niche = rownames(sim_nb), as.data.frame(round(sim_nb, 4)),
                     check.names = FALSE), "niche_neighborhood_similarity")

ut <- upper.tri(sim_comp)
pair_df <- data.frame(
  niche_A = rownames(sim_comp)[row(sim_comp)[ut]],
  niche_B = colnames(sim_comp)[col(sim_comp)[ut]],
  composition_similarity = sim_comp[ut],
  transcriptional_similarity = sim_expr[ut],
  transcriptional_similarity_centered = sim_expr_c[ut],
  neighborhood_similarity = sim_nb[ut]
)
pair_df$composition_minus_transcriptome <-
  pair_df$composition_similarity - pair_df$transcriptional_similarity
pair_df$composition_minus_transcriptome_centered <-
  pair_df$composition_similarity - pair_df$transcriptional_similarity_centered
pair_df$composition_minus_neighborhood <-
  pair_df$composition_similarity - pair_df$neighborhood_similarity
pair_df <- pair_df[order(-pair_df$composition_minus_transcriptome_centered), ]
write_tab(pair_df, "niche_pairwise_similarity")

cat("\n  niche pairs with the most similar composition but the most different\n")
cat("  transcriptional programs (centred pseudobulk; top 6):\n")
print(head(pair_df, 6), row.names = FALSE)

ct_cor <- cor(pair_df$composition_similarity, pair_df$transcriptional_similarity)
cat(sprintf("\n  composition vs transcriptional similarity across the %d niche pairs: r = %.3f\n",
            nrow(pair_df), ct_cor))
cat(sprintf("  composition vs centred transcriptional similarity: r = %.3f\n",
            cor(pair_df$composition_similarity,
                pair_df$transcriptional_similarity_centered)))
cat(sprintf("  composition vs neighbourhood similarity: r = %.3f\n",
            cor(pair_df$composition_similarity, pair_df$neighborhood_similarity)))

top_pair <- pair_df[which.max(pair_df$composition_similarity), ]
cat(sprintf("\n  most composition-similar pair: %s vs %s (Jaccard %.3f, centred\n",
            top_pair$niche_A, top_pair$niche_B, top_pair$composition_similarity))
cat(sprintf("  transcriptional r %.3f)\n", top_pair$transcriptional_similarity_centered))
if (!identical(as.character(c(top_pair$niche_A, top_pair$niche_B)), c("Niche_4", "Niche_8"))) {
  stop("Most similar niche pair differs from the reference N4 versus N8.")
}
writeLines(c(top_pair$niche_A, top_pair$niche_B),
           file.path(PATHS$cache, "TOP_COMPOSITION_PAIR.txt"))

step("Writing per-cell source data")

cells <- data.frame(
  cell_id = colnames(obj),
  x = obj$x, y = obj$y,
  cell_type = obj$cell_type,
  cell_class = obj$cell_class,
  region_annotation = as.character(obj$region_annotation),
  spatial_niche = as.character(obj$spatial_niche),
  niche_confidence = obj$niche_confidence,
  niche_interface = obj$niche_interface,
  neighborhood_entropy = obj$neighborhood_entropy,
  nCount = obj$nCount_Spatial,
  nFeature = obj$nFeature_Spatial
)
write_tab(cells, "cells_with_niche")

step("Updating the rolling checkpoint")
saveRDS(obj, CHECKPOINT, compress = FALSE)
cat(sprintf("  %s (%.2f GB)\n", CHECKPOINT, file.info(CHECKPOINT)$size / 1024^3))

})
