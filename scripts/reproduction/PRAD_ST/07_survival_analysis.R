# Transfer top-15 upregulated marker signatures to TCGA-PRAD and evaluate PFI.
suppressPackageStartupMessages({
  library(UCSCXenaTools)
  library(survival)
  library(survminer)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(openxlsx)
})

PROJ <- "."
SRC        <- file.path(PROJ, "source_data")
OUT_DIR    <- file.path(PROJ, "survival")
PLOTS      <- file.path(OUT_DIR, "plots")
TABLES     <- file.path(OUT_DIR, "tables")
RDS_OUT    <- file.path(OUT_DIR, "rds")
CACHE      <- file.path(OUT_DIR, "cache")
FIG_MAIN   <- file.path(PROJ, "figures_main")
for (d in c(OUT_DIR, PLOTS, TABLES, RDS_OUT, CACHE, FIG_MAIN)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

source("00_setup.R")

msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n",
      sep = "")
}

theme_pub <- function(base_size = 8) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.35),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, colour = "grey30"),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

NICHE_IDS    <- paste0("Niche_", 1:8)
NICHE_LABELS <- setNames(paste0("N", 1:8), NICHE_IDS)
niche_short  <- function(x) sub("^Niche_", "N", as.character(x))
TOP_N        <- 15L
MIN_GENES    <- 5L

DE_CSV   <- file.path(SRC, "S_niche_DE_full.csv")
CDR_XLSX <- file.path(CACHE, "TCGA-CDR-SupplementalTableS1.xlsx")
PMAP_FILE <- file.path(CACHE, "gene.probemap")
EXPR_RDS  <- file.path(CACHE, "TCGA_PRAD_sig_expr.rds")

msg("Building niche marker signatures from ", DE_CSV)
de <- utils::read.csv(DE_CSV, stringsAsFactors = FALSE)
de <- de[is.finite(de$avg_log2FC) & de$avg_log2FC > 0.25 &
           is.finite(de$FDR) & de$FDR < 0.05, ]
niche_sigs <- lapply(NICHE_IDS, function(nl) {
  d <- de[de$niche == nl, , drop = FALSE]
  if (!nrow(d)) return(character(0))
  d$spec <- d$pct_in - d$pct_out
  d <- d[order(-d$avg_log2FC, -d$spec), ]
  unique(as.character(utils::head(d$gene, TOP_N)))
})
names(niche_sigs) <- NICHE_IDS
niche_sigs <- niche_sigs[lengths(niche_sigs) >= MIN_GENES]
stopifnot(length(niche_sigs) == 8L, all(lengths(niche_sigs) == TOP_N))
msg("Signatures: ", length(niche_sigs),
    " | genes/niche: ", paste(lengths(niche_sigs), collapse = ","))

utils::write.csv(
  data.frame(
    niche = rep(names(niche_sigs), lengths(niche_sigs)),
    gene = unlist(niche_sigs, use.names = FALSE),
    stringsAsFactors = FALSE
  ),
  file.path(TABLES, "signatures_used.csv"), row.names = FALSE
)

genes_need <- unique(unlist(niche_sigs, use.names = FALSE))

if (!file.exists(PMAP_FILE) || file.info(PMAP_FILE)$size < 1000) {
  msg("Downloading gene.probemap")
  download.file(
    "https://gdc.xenahubs.net/download/gencode.v36.annotation.gtf.gene.probemap",
    PMAP_FILE, mode = "wb"
  )
}
pmap <- utils::read.delim(PMAP_FILE, stringsAsFactors = FALSE)
map1 <- pmap[pmap$gene %in% genes_need, c("id", "gene")]
map1 <- map1[!duplicated(map1$gene), ]
msg("Mapped genes: ", nrow(map1), "/", length(genes_need))
miss <- setdiff(genes_need, map1$gene)
if (length(miss)) {
  msg("Unmapped (n=", length(miss), "): ",
      paste(utils::head(miss, 15), collapse = ", "))
}

if (file.exists(EXPR_RDS)) {
  cached <- readRDS(EXPR_RDS)
  if (!setequal(rownames(cached), map1$gene)) {
    unlink(EXPR_RDS)
    message("Signature gene set changed; refreshing expression cache.")
  }
}
if (file.exists(EXPR_RDS)) {
  msg("Loading cached expression: ", EXPR_RDS)
  expr_sym <- readRDS(EXPR_RDS)
} else {
  msg("Fetching TCGA-PRAD.star_fpkm.tsv from Xena gdcHub")
  ids <- map1$id
  chunk <- 80L
  mats <- list()
  for (i in seq(1, length(ids), by = chunk)) {
    ii <- ids[i:min(i + chunk - 1L, length(ids))]
    msg("  probes ", i, "-", min(i + chunk - 1L, length(ids)))
    m <- fetch_dense_values(
      host = "https://gdc.xenahubs.net",
      dataset = "TCGA-PRAD.star_fpkm.tsv",
      identifiers = ii,
      samples = NULL,
      use_probeMap = FALSE
    )
    mats[[length(mats) + 1L]] <- m
  }
  mats2 <- lapply(mats, function(m) {
    if (is.null(dim(m))) return(NULL)
    if (mean(rownames(m) %in% ids) > mean(colnames(m) %in% ids)) m else t(m)
  })
  expr_ens <- do.call(rbind, mats2)
  id2gene <- setNames(map1$gene, map1$id)
  rn <- id2gene[rownames(expr_ens)]
  keep <- !is.na(rn) & !duplicated(rn)
  expr_sym <- expr_ens[keep, , drop = FALSE]
  rownames(expr_sym) <- rn[keep]
  saveRDS(expr_sym, EXPR_RDS)
  msg("Cached ", nrow(expr_sym), " genes x ", ncol(expr_sym), " samples")
}

stype <- substr(colnames(expr_sym), 14, 15)
expr_sym <- expr_sym[, stype == "01", drop = FALSE]
pat <- substr(colnames(expr_sym), 1, 12)
if (anyDuplicated(pat)) {
  expr_sym <- expr_sym[, !duplicated(pat), drop = FALSE]
  pat <- substr(colnames(expr_sym), 1, 12)
}
colnames(expr_sym) <- pat
if (max(expr_sym, na.rm = TRUE) > 50) expr_sym <- log1p(expr_sym)
msg("Tumor samples: ", ncol(expr_sym), " | genes: ", nrow(expr_sym))

if (!file.exists(CDR_XLSX)) {
  msg("Downloading TCGA-CDR")
  download.file(
    "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
    CDR_XLSX, mode = "wb"
  )
}
sheets <- openxlsx::getSheetNames(CDR_XLSX)
sh <- if ("TCGA-CDR" %in% sheets) "TCGA-CDR" else sheets[1]
cdr <- openxlsx::read.xlsx(CDR_XLSX, sheet = sh)
cn <- names(cdr)

pick <- function(cands) {
  hit <- cn[match(cands, cn)]
  hit <- hit[!is.na(hit)]
  if (!length(hit)) NA_character_ else hit[1]
}
col_id   <- pick(c("bcr_patient_barcode", "patient"))
col_type <- pick(c("type", "Type"))
stopifnot(!is.na(col_id))

clin <- data.frame(
  patient  = substr(as.character(cdr[[col_id]]), 1, 12),
  type     = if (!is.na(col_type)) as.character(cdr[[col_type]]) else NA_character_,
  PFI      = as.numeric(cdr[[pick(c("PFI", "pfi"))]]),
  PFI.time = as.numeric(cdr[[pick(c("PFI.time", "PFI_time"))]]),
  stringsAsFactors = FALSE
)
clin <- clin[toupper(clin$type) == "PRAD", ]
clin <- clin[!duplicated(clin$patient), ]
rownames(clin) <- clin$patient

common <- intersect(colnames(expr_sym), clin$patient)
expr_sym <- expr_sym[, common, drop = FALSE]
clin <- clin[common, , drop = FALSE]
msg("Matched expr+CDR: ", length(common),
    " | PFI events: ", sum(clin$PFI == 1, na.rm = TRUE))

score_sig <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 3L) return(rep(NA_real_, ncol(mat)))
  sub <- mat[g, , drop = FALSE]
  z <- t(scale(t(sub)))
  z[!is.finite(z)] <- 0
  colMeans(z)
}
score_mat <- sapply(niche_sigs, function(g) score_sig(expr_sym, g))
rownames(score_mat) <- colnames(expr_sym)
keep_sig <- colSums(is.finite(score_mat)) > 0.8 * nrow(score_mat)
score_mat <- score_mat[, keep_sig, drop = FALSE]
NICHE_USE <- intersect(NICHE_IDS, colnames(score_mat))
stopifnot(length(NICHE_USE) == 8L)
score_mat <- score_mat[, NICHE_USE, drop = FALSE]
msg("Scored niches: ", paste(NICHE_USE, collapse = ", "))

dat <- cbind(clin, as.data.frame(score_mat[clin$patient, , drop = FALSE]))
dat$PFI_time  <- dat$PFI.time
dat$PFI_event <- dat$PFI
utils::write.csv(dat, file.path(TABLES, "patient_niche_score_clinical.csv"),
                 row.names = FALSE)

cov <- data.frame(
  niche = NICHE_USE,
  n_sig_genes = lengths(niche_sigs[NICHE_USE]),
  n_genes_in_expr = vapply(NICHE_USE, function(nl) {
    length(intersect(niche_sigs[[nl]], rownames(expr_sym)))
  }, integer(1)),
  stringsAsFactors = FALSE
)
utils::write.csv(cov, file.path(TABLES, "signature_coverage.csv"),
                 row.names = FALSE)

cox_cont <- function(df, time_col, event_col, feature) {
  d <- df[, c(time_col, event_col, feature)]
  colnames(d) <- c("time", "event", "x")
  d <- d[is.finite(d$time) & d$time > 0 & !is.na(d$event) & is.finite(d$x), ]
  if (nrow(d) < 8 || length(unique(d$x)) < 2 || sd(d$x) == 0) {
    return(data.frame(feature = feature, n = nrow(d), HR = NA, CI_low = NA,
                      CI_high = NA, p = NA, stringsAsFactors = FALSE))
  }
  d$xz <- as.numeric(scale(d$x))
  fit <- survival::coxph(Surv(time, event) ~ xz, data = d)
  s <- summary(fit)
  data.frame(
    feature = feature, n = nrow(d),
    HR = unname(s$conf.int[1, 1]),
    CI_low = unname(s$conf.int[1, 3]),
    CI_high = unname(s$conf.int[1, 4]),
    p = unname(s$coefficients[1, 5]),
    stringsAsFactors = FALSE
  )
}

dichot_one <- function(df, time_col, event_col, feature) {
  d <- df[, c("patient", time_col, event_col, feature)]
  colnames(d) <- c("SampleID", "time", "event", "x")
  d <- d[is.finite(d$time) & d$time > 0 & !is.na(d$event) & is.finite(d$x), ]
  med <- stats::median(d$x, na.rm = TRUE)
  d$group <- ifelse(d$x > med, "High", "Low")
  d$group <- factor(d$group, levels = c("Low", "High"))
  if (length(unique(d$group)) < 2) {
    return(list(stats = NULL, data = NULL, fit = NULL))
  }
  d$high <- as.integer(d$group == "High")
  fit_cox <- survival::coxph(Surv(time, event) ~ high, data = d)
  s <- summary(fit_cox)
  lr <- survival::survdiff(Surv(time, event) ~ group, data = d)
  p_lr <- 1 - stats::pchisq(lr$chisq, length(lr$n) - 1)
  fit_km <- survival::survfit(Surv(time, event) ~ group, data = d)
  stats <- data.frame(
    feature = feature,
    median_cut = med,
    n = nrow(d),
    n_high = sum(d$group == "High"),
    n_low = sum(d$group == "Low"),
    events = sum(d$event == 1),
    HR = unname(s$conf.int[1, 1]),
    CI_low = unname(s$conf.int[1, 3]),
    CI_high = unname(s$conf.int[1, 4]),
    cox_p = unname(s$coefficients[1, 5]),
    logrank_p = p_lr,
    stringsAsFactors = FALSE
  )
  list(stats = stats, data = d, fit = fit_km, cox = fit_cox)
}

# PFI continuous Cox is retained to make the alternative scoring analysis inspectable.
cox_pfi <- do.call(rbind, lapply(NICHE_USE, function(f) {
  r <- cox_cont(dat, "PFI_time", "PFI_event", f); r$endpoint <- "PFI"; r
}))
cox_pfi$FDR <- p.adjust(cox_pfi$p, "BH")
cox_pfi <- cox_pfi[order(cox_pfi$p, na.last = TRUE), ]
utils::write.csv(cox_pfi, file.path(TABLES, "cox_continuous_per_SD.csv"), row.names = FALSE)

km_store <- setNames(lapply(NICHE_USE, function(f) {
  dichot_one(dat, "PFI_time", "PFI_event", f)
}), NICHE_USE)
stopifnot(all(vapply(km_store, function(x) !is.null(x$stats), logical(1))))
dich <- do.call(rbind, lapply(km_store, function(x) x$stats))
dich$endpoint <- "PFI"
dich$FDR_cox <- p.adjust(dich$cox_p, "BH")
dich$FDR_logrank <- p.adjust(dich$logrank_p, "BH")
dich <- dich[order(dich$logrank_p), ]
utils::write.csv(dich, file.path(TABLES, "cox_dichotomized_median.csv"), row.names = FALSE)
print(dich)
if (any(dich$n != 497L) || any(dich$events != 93L)) warning("PFI cohort differs from the historical 497 patients / 93 events.")
nominal <- dich$feature[dich$logrank_p < 0.05]
if (!setequal(nominal, paste0("Niche_", c(3, 4, 6, 7)))) warning("Nominally significant PFI niches differ from Figure 4i.")
# No multiple-testing correction is applied to displayed log-rank p values; all eight BH results are saved.
saveRDS(list(dat = dat, dich = dich, cox_pfi = cox_pfi, km_store = km_store,
             niche_sigs = niche_sigs, n_patients = nrow(dat)),
        file.path(RDS_OUT, "survival_objects.rds"))

# Original individual PFI curves with risk tables; all eight are regenerated.
km_plots <- lapply(NICHE_USE, function(f) {
  obj <- km_store[[f]]
  p <- ggsurvplot(
    obj$fit, data = obj$data, pval = TRUE, conf.int = FALSE,
    risk.table = TRUE, risk.table.height = 0.28,
    legend.title = niche_short(f), legend.labs = c("Low", "High"),
    xlab = "Time (days)", ylab = "Progression-free interval",
    title = sprintf("%s | PFI", NICHE_LABELS[[f]]),
    palette = c("#2166AC", "#B2182B"), ggtheme = theme_pub(9),
    font.main = c(11, "bold", "black"), censor.size = 2.5
  )
  out <- file.path(PLOTS, paste0("KM_PFI_", f))
  grDevices::pdf(paste0(out, ".pdf"), width = 4.8, height = 5.2, useDingbats = FALSE)
  print(p); grDevices::dev.off()
  ragg::agg_png(paste0(out, ".png"), width = 4.8, height = 5.2, units = "in", res = 400, background = "white")
  print(p); grDevices::dev.off()
  p
})
names(km_plots) <- NICHE_USE
# The published panel uses these four reference niches; selection is checked above.
fig4i <- survminer::arrange_ggsurvplots(km_plots[paste0("Niche_", c(3, 4, 6, 7))],
                                       print = FALSE, ncol = 2, nrow = 2)
ggsave(file.path(FIG_MAIN, "fig4i_PFI.pdf"), fig4i, width = 9.6, height = 10.4)
ggsave(file.path(FIG_MAIN, "fig4i_PFI.png"), fig4i, width = 9.6, height = 10.4, dpi = 400)
