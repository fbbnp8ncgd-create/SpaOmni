# Wilcoxon DE, global BH for niche-vs-rest, representative markers, and depth-matched N4/N8 comparison.
source("00_setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

obj <- readRDS(CHECKPOINT)
niche_fac <- obj$spatial_niche
lv <- levels(niche_fac)
cat(sprintf("  %d niches, %d cells, %d genes\n", length(lv), ncol(obj), nrow(obj)))

step("st_niche_markers(): complete tested table (one niche vs the rest)")

mk <- st_niche_markers(obj, niche_col = "spatial_niche", assay = "Spatial",
                       test = "wilcox", top_n = NULL, only_pos = FALSE,
                       logfc_threshold = 0, min_pct = 0, return_thresh = 1)
cat(sprintf("  %d gene x niche tests\n", nrow(mk)))

mk <- mk %>%
  rename(pct_in = pct.1, pct_out = pct.2,
         p_val_bonferroni = p_val_adj) %>%
  mutate(niche = factor(as.character(cluster), levels = lv)) %>%
  select(niche, gene, avg_log2FC, pct_in, pct_out, p_val, p_val_bonferroni)

mk$FDR <- p.adjust(mk$p_val, method = "BH")

step("Cohen's d and rank-biserial correlation")

expr <- GetAssayData(obj, assay = "Spatial", layer = "data")
n_all <- ncol(expr)
tot_sum <- Matrix::rowSums(expr)
tot_sq <- Matrix::rowSums(expr^2)

eff <- do.call(rbind, lapply(lv, function(nv) {
  idx <- which(niche_fac == nv)
  n1 <- length(idx); n2 <- n_all - n1
  s1 <- Matrix::rowSums(expr[, idx, drop = FALSE])
  q1 <- Matrix::rowSums(expr[, idx, drop = FALSE]^2)
  m1 <- s1 / n1
  m2 <- (tot_sum - s1) / n2
  v1 <- pmax((q1 - n1 * m1^2) / (n1 - 1), 0)
  v2 <- pmax(((tot_sq - q1) - n2 * m2^2) / (n2 - 1), 0)
  sp <- sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2))
  d <- ifelse(sp > 0, (m1 - m2) / sp, 0)
  data.frame(niche = nv, gene = rownames(expr),
             mean_in = m1, mean_out = m2, cohens_d = d,
             stringsAsFactors = FALSE)
}))
mk <- left_join(mk, eff, by = c("niche" = "niche", "gene" = "gene"))

if (requireNamespace("presto", quietly = TRUE)) {
  pr <- presto::wilcoxauc(expr, as.character(niche_fac))
  pr <- pr[, c("group", "feature", "auc")]
  names(pr) <- c("niche", "gene", "auc")
  mk <- left_join(mk, pr, by = c("niche", "gene"))
  mk$rank_biserial_r <- 2 * mk$auc - 1
} else {
  mk$auc <- NA_real_; mk$rank_biserial_r <- NA_real_
}

mk$niche <- factor(as.character(mk$niche), levels = lv)
mk <- mk %>% arrange(niche, desc(avg_log2FC))
write_tab(mk, "S_niche_DE_full")

sig <- mk %>% filter(FDR < 0.05, avg_log2FC > 0.25, pct_in > 0.1)
cat(sprintf("\n  significant up-markers (FDR<0.05, log2FC>0.25, pct_in>0.1): %d\n",
            nrow(sig)))
print(sig %>% count(niche, name = "n_markers"), row.names = FALSE)

step("Selecting representative markers")

argmax_niche <- mk %>%
  group_by(gene) %>% slice_max(mean_in, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(gene, max_niche = niche)

rep_pool <- mk %>%
  filter(FDR < 0.05, avg_log2FC > 0.25) %>%
  mutate(spec = pct_in - pct_out, score = avg_log2FC * spec) %>%
  left_join(argmax_niche, by = "gene") %>%
  mutate(is_max_niche = niche == max_niche)

cat("\n  enriched genes per niche, and how many also peak there:\n")
print(rep_pool %>% group_by(niche) %>%
        summarise(n_enriched = n(), n_also_peaks_here = sum(is_max_niche),
                  pct = round(100 * mean(is_max_niche), 1), .groups = "drop") %>%
        as.data.frame(), row.names = FALSE)

rep_mk <- rep_pool %>%
  filter(is_max_niche) %>%
  group_by(niche) %>%
  arrange(desc(score), .by_group = TRUE) %>%
  slice_head(n = 15) %>%
  ungroup() %>%
  as.data.frame()
stopifnot(!any(duplicated(rep_mk$gene)))   # argmax is unique, so this holds
write_tab(rep_mk, "niche_representative_markers")

cat("\n  top 8 representative markers per niche:\n")
for (nv in lv) {
  g <- rep_mk$gene[rep_mk$niche == nv][1:8]
  cat(sprintf("    %-10s %s\n", nv, paste(na.omit(g), collapse = ", ")))
}

heat_genes <- rep_mk %>% group_by(niche) %>% slice_head(n = 6) %>%
  ungroup() %>% distinct(gene, .keep_all = TRUE)
write_tab(as.data.frame(heat_genes), "niche_marker_heatmap_genes")

step("Marker heatmap / dotplot source data")

genes_use <- unique(heat_genes$gene)
pb <- vapply(lv, function(nv)
  Matrix::rowMeans(expr[genes_use, niche_fac == nv, drop = FALSE]),
  numeric(length(genes_use)))
rownames(pb) <- genes_use
pbz <- row_z(pb)
write_tab(data.frame(gene = rownames(pbz), as.data.frame(round(pbz, 4)),
                     check.names = FALSE), "niche_marker_heatmap_zscore")

dot <- mk %>% filter(gene %in% genes_use) %>%
  select(niche, gene, avg_log2FC, pct_in, mean_in, FDR, cohens_d) %>%
  as.data.frame()
write_tab(dot, "niche_marker_dotplot")

step("Direct DE between the two most composition-similar niches")

pair_file <- file.path(PATHS$cache, "TOP_COMPOSITION_PAIR.txt")
if (file.exists(pair_file)) {
  pr2 <- readLines(pair_file)
  stopifnot(identical(pr2, c("Niche_4", "Niche_8")))
  idx_a <- which(niche_fac == pr2[1]); idx_b <- which(niche_fac == pr2[2])

  pair_de <- FindMarkers(obj, assay = "Spatial", slot = "data",
                         ident.1 = pr2[1], ident.2 = pr2[2],
                         group.by = "spatial_niche",
                         test.use = "wilcox", logfc.threshold = 0,
                         min.pct = 0, only.pos = FALSE)
  pair_de <- data.frame(gene = rownames(pair_de), pair_de, row.names = NULL) %>%
    rename(pct_in = pct.1, pct_out = pct.2, p_val_bonferroni = p_val_adj) %>%
    mutate(niche_A = pr2[1], niche_B = pr2[2],
           FDR = p.adjust(p_val, method = "BH")) %>%
    arrange(desc(avg_log2FC))

  set.seed(SEED)
  brk <- quantile(obj$nCount_Spatial, seq(0, 1, 0.05))
  bin <- cut(obj$nCount_Spatial, unique(brk), include.lowest = TRUE,
             labels = FALSE)
  keep <- unlist(lapply(unique(bin), function(b) {
    ia <- intersect(idx_a, which(bin == b)); ib <- intersect(idx_b, which(bin == b))
    n <- min(length(ia), length(ib))
    if (n < 10) return(integer(0))
    c(sample(ia, n), sample(ib, n))
  }))
  cat(sprintf("  depth-matched subsample: %d cells (%s %d / %s %d)\n",
              length(keep), pr2[1], sum(keep %in% idx_a),
              pr2[2], sum(keep %in% idx_b)))
  sub <- subset(obj, cells = colnames(obj)[keep])
  pair_dm <- FindMarkers(sub, assay = "Spatial", slot = "data",
                         ident.1 = pr2[1], ident.2 = pr2[2],
                         group.by = "spatial_niche", test.use = "wilcox",
                         logfc.threshold = 0, min.pct = 0, only.pos = FALSE)
  pair_dm <- data.frame(gene = rownames(pair_dm),
                        log2FC_depth_matched = pair_dm$avg_log2FC,
                        p_val_depth_matched = pair_dm$p_val, row.names = NULL)
  pair_dm$FDR_depth_matched <- p.adjust(pair_dm$p_val_depth_matched, method = "BH")
  pair_de <- left_join(pair_de, pair_dm, by = "gene")
  rm(sub); invisible(gc())

  write_tab(pair_de, "S_niche_pair_DE_composition_matched")
  # The paper reports the intersection of full-data and matched calls.
  full <- pair_de$FDR < 0.05 & abs(pair_de$avg_log2FC) > 0.25
  matched <- pair_de$FDR_depth_matched < 0.05 & abs(pair_de$log2FC_depth_matched) > 0.25
  robust <- full & matched
  write_tab(data.frame(full = sum(full, na.rm = TRUE),
                       depth_matched = sum(matched, na.rm = TRUE),
                       intersection = sum(robust, na.rm = TRUE),
                       up_N4 = sum(robust & pair_de$avg_log2FC > 0, na.rm = TRUE),
                       up_N8 = sum(robust & pair_de$avg_log2FC < 0, na.rm = TRUE),
                       opposite_sign = sum(robust & pair_de$avg_log2FC * pair_de$log2FC_depth_matched < 0, na.rm = TRUE)),
            "N4_N8_DE_summary")
  write_tab(data.frame(cell_id = colnames(obj)[keep], niche = as.character(niche_fac[keep]), depth_bin = bin[keep]),
            "N4_N8_depth_matched_cells")

  n_sig <- sum(pair_de$FDR < 0.05 & abs(pair_de$avg_log2FC) > 0.25, na.rm = TRUE)
  n_sig_dm <- sum(pair_de$FDR_depth_matched < 0.05 &
                    abs(pair_de$log2FC_depth_matched) > 0.25, na.rm = TRUE)
  cat(sprintf("\n  %s vs %s: %d / %d genes with FDR < 0.05 and |log2FC| > 0.25\n",
              pr2[1], pr2[2], n_sig, nrow(pair_de)))
  cat(sprintf("  surviving the depth-matched test: %d\n", n_sig_dm))
  cat(sprintf("  mean nCount: %s %.1f | %s %.1f\n",
              pr2[1], mean(obj$nCount_Spatial[idx_a]),
              pr2[2], mean(obj$nCount_Spatial[idx_b])))
  cat("\n  top genes each way:\n")
  print(head(pair_de[, c("gene", "avg_log2FC", "pct_in", "pct_out", "FDR",
                         "log2FC_depth_matched", "FDR_depth_matched")], 10),
        row.names = FALSE)
  print(tail(pair_de[, c("gene", "avg_log2FC", "pct_in", "pct_out", "FDR",
                         "log2FC_depth_matched", "FDR_depth_matched")], 10),
        row.names = FALSE)
} else {
  stop("Run 02_niche_identification.R first.")
}
