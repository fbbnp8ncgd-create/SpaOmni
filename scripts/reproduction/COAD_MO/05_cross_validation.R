source("00_setup.R")

MO <- readRDS(MO_RDS)
st_bin <- MO$st_bin; sp_bin <- MO$sp_bin
parts <- list(
  `ST-only niche` = as.character(st_bin$st_only_niche),
  `SP-only niche` = as.character(st_bin$sp_only_niche),
  `Joint niche` = as.character(st_bin$joint_niche))

## Features: the 2,000 most variable genes (bin level) and all 16 antibodies,
## each z-scored across bins.  A partition predicts a held-out bin by the mean
## profile of its group in the training folds.  R2_cv is 1 - SSE/SST, both
## computed on the held-out bins against the training-fold grand mean, so a
## partition that carries no information scores 0 and cannot be rewarded for
## having more groups.
hvg <- utils::head(Seurat::VariableFeatures(st_bin), 2000)
Xr <- as.matrix(SeuratObject::LayerData(st_bin, assay = "Spatial", layer = "data")[hvg, ])
Xp <- as.matrix(SeuratObject::LayerData(sp_bin, assay = "Protein", layer = "data"))
zrow <- function(M) { s <- apply(M, 1, stats::sd); s[s == 0] <- 1; (M - rowMeans(M)) / s }
Xr <- zrow(Xr); Xp <- zrow(Xp)
n_bins <- ncol(Xr)

set.seed(SEED)
folds <- sample(rep_len(1:5, n_bins))
col_ss <- function(X) colSums(X^2)

cv_r2 <- function(X, colSS, labels) {
  g <- as.integer(factor(labels)); K <- max(g); n <- length(g)
  ## One indicator column per (fold, group) pair, so the whole cross-validation
  ## costs a single matrix product instead of ten column subsets.
  D <- matrix(0, n, 5L * K)
  D[cbind(seq_len(n), (folds - 1L) * K + g)] <- 1
  S <- X %*% D                                   # features x (5K) column sums
  cnt <- colSums(D)
  ssf <- vapply(1:5, function(f) sum(colSS[folds == f]), numeric(1))
  S_tot <- S %*% kronecker(matrix(1, 5, 1), diag(K))
  cnt_tot <- as.vector(matrix(cnt, K, 5) %*% rep(1, 5))

  sse <- 0; sst <- 0
  for (f in 1:5) {
    cols <- (f - 1L) * K + seq_len(K)
    Ste <- S[, cols, drop = FALSE]; nte <- cnt[cols]
    Str <- S_tot - Ste;             ntr <- cnt_tot - nte
    if (sum(ntr) == 0 || sum(nte) == 0) next
    grand <- rowSums(Str) / sum(ntr)
    mu <- sweep(Str, 2, pmax(ntr, 1), "/")
    if (any(ntr == 0)) mu[, ntr == 0] <- grand   # unseen group -> grand mean
    sse <- sse + ssf[f] - 2 * sum(mu * Ste) + sum(nte * colSums(mu^2))
    sst <- sst + ssf[f] - 2 * sum(grand * rowSums(Ste)) + sum(nte) * sum(grand^2)
  }
  1 - sse / sst
}

# The same folds are used for every partition and both modalities.
mo_write_result(data.frame(bin = colnames(st_bin), fold = folds), "CV_folds")
colSS_r <- col_ss(Xr); colSS_p <- col_ss(Xp)
gain <- do.call(rbind, lapply(names(parts), function(nm) {
  lab <- parts[[nm]]
  r2r <- cv_r2(Xr, colSS_r, lab)
  r2p <- cv_r2(Xp, colSS_p, lab)
  data.frame(partition = nm, k = length(unique(lab)),
             cv_R2_RNA = round(r2r, 4), cv_R2_protein = round(r2p, 4),
             cv_R2_balanced = round(2 * r2r * r2p / (r2r + r2p), 4))
}))
gain$cv_R2_balanced[!is.finite(gain$cv_R2_balanced)] <- NA
mo_write_result(gain, "Supplementary_Table_S1")
print(gain)
