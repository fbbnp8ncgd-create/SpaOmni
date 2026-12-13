# Repeat the original N4/N8 signature and reference-match analysis at five additional seeds.
source("00_setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(aricode)
})

N_SIG       <- 100L    # genes per signature
MALIG_FRAC  <- 0.50    # a niche is "malignant-dominant" above this
MALIG_TYPE  <- "Malignant luminal"
SEEDS       <- c(1, 7, 123, 2024, 31337)

obj <- readRDS(CHECKPOINT)
ref_niche <- as.character(obj$spatial_niche)
ct <- as.character(obj$cell_type)
K_BEST <- length(unique(ref_niche))

as_code <- function(x) as.integer(factor(as.character(x)))

step("Building the AR and stress signatures from the reference contrast")

de <- read.csv(file.path(PATHS$source_dat,
                         "S_niche_pair_DE_composition_matched.csv"))
ref_A <- de$niche_A[1]   # positive log2FC side (Tumour-AR)
ref_B <- de$niche_B[1]   # negative log2FC side (Tumour-Stress)

keep <- de$FDR < 0.05 & abs(de$avg_log2FC) > 0.25 &
        de$FDR_depth_matched < 0.05 & abs(de$log2FC_depth_matched) > 0.25
de <- de[keep, ]

sig_A <- de$gene[order(-de$avg_log2FC)][seq_len(min(N_SIG, sum(de$avg_log2FC > 0)))]
sig_B <- de$gene[order( de$avg_log2FC)][seq_len(min(N_SIG, sum(de$avg_log2FC < 0)))]
stopifnot(length(intersect(sig_A, sig_B)) == 0, length(sig_A) > 20,
          length(sig_B) > 20)

cat(sprintf("  %s signature: %d genes (%s ...)\n", niche_label(ref_A),
            length(sig_A), paste(head(sig_A, 5), collapse = ", ")))
cat(sprintf("  %s signature: %d genes (%s ...)\n", niche_label(ref_B),
            length(sig_B), paste(head(sig_B, 5), collapse = ", ")))

genes <- c(sig_A, sig_B)
expr  <- GetAssayData(obj, assay = "Spatial", layer = "data")[genes, , drop = FALSE]

score_run <- function(lab) {
  lab <- as.character(lab)
  lv  <- sort(unique(lab))
  ind <- sparse.model.matrix(~ 0 + factor(lab, levels = lv))
  pb  <- as.matrix(expr %*% ind)                    # genes x niches
  colnames(pb) <- lv
  pb  <- sweep(pb, 2, as.numeric(table(factor(lab, levels = lv))), "/")
  z   <- row_z(pb)
  data.frame(
    niche       = lv,
    n_cells     = as.integer(table(factor(lab, levels = lv))),
    malig_frac  = as.numeric(tapply(ct == MALIG_TYPE,
                                    factor(lab, levels = lv), mean)),
    score_AR    = colMeans(z[sig_A, , drop = FALSE]),
    score_stress = colMeans(z[sig_B, , drop = FALSE]),
    row.names   = NULL)
}

summarise_run <- function(run, lab) {
  s <- score_run(lab)
  s$contrast <- s$score_AR - s$score_stress
  s$run <- run
  mal <- s[s$malig_frac > MALIG_FRAC, ]
  list(
    per_niche = s,
    summary = data.frame(
      run                = run,
      n_niches           = nrow(s),
      n_malignant_niches = nrow(mal),
      malignant_cells_covered = sum(mal$n_cells),
      contrast_spread    = if (nrow(mal) >= 2) max(mal$contrast) - min(mal$contrast)
                           else NA_real_,
      contrast_max       = if (nrow(mal) >= 1) max(mal$contrast) else NA_real_,
      contrast_min       = if (nrow(mal) >= 1) min(mal$contrast) else NA_real_,
      ARI_vs_reference   = aricode::ARI(as_code(lab), as_code(ref_niche))))
}

run_msgd_labels <- function(seed) {
  tmp <- do.call(st_define_niche,
                 c(list(obj, group_by = "cell_type", k = 15,
                        scales = c(1, 3, 6), alpha = 0.5, comp_weight = 0.5,
                        n_programs = 20, reduce_dims = 30, method = "kmeans",
                        n_niches = K_BEST, seed = seed)))
  as.character(tmp$spatial_niche)
}

step("Scoring the reference run")

labs <- list(reference = ref_niche)
for (s in SEEDS) {
  step(sprintf("Re-seeding MSGD: seed = %d", s))
  labs[[paste0("seed_", s)]] <- run_msgd_labels(s)
}

res <- lapply(names(labs), function(r) summarise_run(r, labs[[r]]))

per_niche <- bind_rows(lapply(res, `[[`, "per_niche"))
summ      <- bind_rows(lapply(res, `[[`, "summary"))
summ$ARI_vs_reference[summ$run == "reference"] <- 1

step("Matching re-seeded malignant niches back to the reference pair")

match_rows <- list()
for (i in seq_along(labs)) {
  run <- names(labs)[i]
  lab <- labs[[run]]
  s   <- res[[i]]$per_niche
  mal <- s[s$malig_frac > MALIG_FRAC, ]
  if (nrow(mal) < 2) next
  top <- mal$niche[which.max(mal$contrast)]
  bot <- mal$niche[which.min(mal$contrast)]
  n   <- length(lab)
  oe <- function(run_niche, ref_target) {
    a <- lab == run_niche
    b <- ref_niche == ref_target
    (sum(a & b) / sum(a)) / (sum(b) / n)
  }
  match_rows[[run]] <- data.frame(
    run = run,
    top_contrast_niche = top, bottom_contrast_niche = bot,
    frac_of_top_that_is_ref_AR     = mean(ref_niche[lab == top] == ref_A),
    frac_of_bottom_that_is_ref_str = mean(ref_niche[lab == bot] == ref_B),
    oe_top_vs_ref_AR     = oe(top, ref_A),
    oe_bottom_vs_ref_str = oe(bot, ref_B))
}
match_tab <- bind_rows(match_rows)

step("Comparing runs on the kmeans objective in the MSGD embedding")

emb <- obj@misc$msgd_embedding
stopifnot(!is.null(emb), nrow(emb) == length(ref_niche))

wcss <- function(lab) {
  lab <- factor(as.character(lab))
  sum(vapply(levels(lab), function(l) {
    m <- emb[lab == l, , drop = FALSE]
    sum(sweep(m, 2, colMeans(m), "-")^2)
  }, numeric(1)))
}

obj_tab <- data.frame(run = names(labs),
                      wcss = vapply(labs, wcss, numeric(1)),
                      row.names = NULL)
obj_tab$pct_above_best <- 100 * (obj_tab$wcss / min(obj_tab$wcss) - 1)
obj_tab <- obj_tab[order(obj_tab$wcss), ]
summ <- left_join(summ, obj_tab, by = "run")

write_tab(obj_tab,   "S_tumour_split_kmeans_objective")
write_tab(per_niche, "S_tumour_split_per_niche_contrast")
write_tab(summ,      "S_tumour_split_reproducibility")
write_tab(match_tab, "S_tumour_split_reference_match")

ref_spread <- summ$contrast_spread[summ$run == "reference"]
seed_spread <- summ$contrast_spread[summ$run != "reference"]

cat("\n--- summary -----------------------------------------------------\n")
cat(sprintf("reference: %d malignant-dominant niches, contrast spread %.3f z\n",
            summ$n_malignant_niches[summ$run == "reference"], ref_spread))
cat(sprintf("re-seeded: %d/%d runs keep >= 2 malignant-dominant niches\n",
            sum(summ$n_malignant_niches[summ$run != "reference"] >= 2),
            length(SEEDS)))
cat(sprintf("           contrast spread %.3f-%.3f z (reference %.3f)\n",
            min(seed_spread, na.rm = TRUE), max(seed_spread, na.rm = TRUE),
            ref_spread))
cat(sprintf("           boundary ARI vs reference %.3f-%.3f\n",
            min(summ$ARI_vs_reference[summ$run != "reference"]),
            max(summ$ARI_vs_reference[summ$run != "reference"])))
if (nrow(match_tab) > 1) {
  m <- match_tab[match_tab$run != "reference", ]
  cat(sprintf("           top-contrast niche is enriched for reference %s, O/E %.2f-%.2f\n",
              as.character(niche_label(ref_A)),
              min(m$oe_top_vs_ref_AR), max(m$oe_top_vs_ref_AR)))
  cat(sprintf("           bottom-contrast niche is enriched for reference %s, O/E %.2f-%.2f\n",
              as.character(niche_label(ref_B)),
              min(m$oe_bottom_vs_ref_str), max(m$oe_bottom_vs_ref_str)))
}
cat(sprintf("kmeans objective: best run is %s; reference is %+.2f%% above the best\n",
            obj_tab$run[1],
            obj_tab$pct_above_best[obj_tab$run == "reference"]))
cat("-----------------------------------------------------------------\n")
