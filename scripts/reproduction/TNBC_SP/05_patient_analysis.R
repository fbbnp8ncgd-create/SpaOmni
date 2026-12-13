#!/usr/bin/env Rscript
source("00_setup.R")

library(survival)
library(survminer)

dat <- read.csv(file.path(TABLES, "patient_niche_prop_clinical.csv"),
                stringsAsFactors = FALSE)
stopifnot(nrow(dat) == 33L, !anyDuplicated(dat$SampleID),
          all(is.finite(dat$OS_time)), all(dat$OS_time > 0),
          all(dat$OS_event %in% c(0, 1)),
          all(is.finite(as.matrix(dat[, NICHE_LEVELS]))))

# OS cutoff search (maxstat). The original search used High > cutoff.
MINPROP <- 0.2
cutoffs <- do.call(rbind, lapply(NICHE_LEVELS, function(nl) {
  d <- dat[, c("OS_time", "OS_event", nl)]
  names(d) <- c("time", "event", "x")
  d <- d[is.finite(d$time) & d$time > 0 & !is.na(d$event) & is.finite(d$x), ]
  sc <- surv_cutpoint(d, time = "time", event = "event", variables = "x",
                     minprop = MINPROP)
  cutv <- as.numeric(sc$cutpoint$cutpoint)
  d$group <- factor(ifelse(d$x > cutv, "High", "Low"),
                    levels = c("High", "Low"))
  lr <- survdiff(Surv(time, event) ~ group, data = d)
  data.frame(feature = nl, cutpoint = cutv, n = nrow(d),
             n_high = sum(d$group == "High"), n_low = sum(d$group == "Low"),
             logrank_p = 1 - pchisq(lr$chisq, length(lr$n) - 1))
}))
cutoffs$FDR_logrank <- p.adjust(cutoffs$logrank_p, "BH")
cutoffs <- cutoffs[order(cutoffs$logrank_p), ]
write.csv(cutoffs, file.path(TABLES, "OS_optimal_cutpoints.csv"), row.names = FALSE)

# Retain the original alternative-cutoff log-rank comparisons as selection context.
# These are exploratory; no Cox models or additional survival plots are required.
alt <- do.call(rbind, lapply(NICHE_LEVELS, function(nl) {
  x <- dat[[nl]]
  med <- median(x, na.rm = TRUE)
  q <- quantile(x, c(1/3, 2/3), na.rm = TRUE)
  q4 <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
  thresholds <- c(median = med, tertile_HiLo = unname(q[2]),
                  quartile_Q4Q1 = unname(q4[2]),
                  optimal_surv_cut = cutoffs$cutpoint[match(nl, cutoffs$feature)])
  groups <- list(
    median = ifelse(x > med, "High", "Low"),
    tertile_HiLo = ifelse(x >= q[2], "High", ifelse(x <= q[1], "Low", NA)),
    quartile_Q4Q1 = ifelse(x >= q4[2], "High", ifelse(x <= q4[1], "Low", NA)),
    optimal_surv_cut = ifelse(x > cutoffs$cutpoint[match(nl, cutoffs$feature)],
                               "High", "Low")
  )
  do.call(rbind, lapply(names(groups), function(method) {
    d <- dat
    d$group <- factor(groups[[method]], levels = c("Low", "High"))
    d <- d[!is.na(d$group), ]
    if (length(unique(d$group)) < 2L) {
      p <- NA_real_
    } else {
      lr <- survdiff(Surv(OS_time, OS_event) ~ group, data = d)
      p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
    }
    data.frame(feature = nl, method = method, cut = unname(thresholds[method]),
               n_high = sum(d$group == "High"),
               n_low = sum(d$group == "Low"), logrank_p = p)
  }))
}))
write.csv(alt, file.path(TABLES, "OS_cutoff_comparison.csv"), row.names = FALSE)

# Architecture comparison and Figure 5i-j / Supplementary Figure S3.
ARCH_COLORS <- c(Compartmentalized = "#2166AC", Mixed = "#B2182B")

## biological short names from Sample4 composition (03_niche_celltype_composition)
NICHE_BIO <- c(
  Niche_1 = "N1 tumour nest (Keratin+)",
  Niche_2 = "N2 lymphoid / APC",
  Niche_3 = "N3 macrophage-rich",
  Niche_4 = "N4 stromal-immune",
  Niche_5 = "N5 vascular / other",
  Niche_6 = "N6 rare mixed"
)

dat <- dat[dat$Architecture %in% c("Mixed", "Compartmentalized"), ]
dat$Architecture <- factor(dat$Architecture,
                           levels = c("Compartmentalized", "Mixed"))
stopifnot(nrow(dat) == 33L, !anyDuplicated(dat$SampleID),
          sum(dat$Architecture == "Mixed") == 18L,
          sum(dat$Architecture == "Compartmentalized") == 15L)
message("Patients Mixed/Compartmentalized: n=", nrow(dat),
        " (Mixed=", sum(dat$Architecture == "Mixed"),
        ", Comp=", sum(dat$Architecture == "Compartmentalized"), ")")

# 1) patient-level proportions (long)
long <- do.call(rbind, lapply(NICHE_LEVELS, function(nl) {
  data.frame(
    SampleID = dat$SampleID,
    Architecture = dat$Architecture,
    niche = nl,
    niche_short = niche_short(nl),
    niche_label = NICHE_BIO[[nl]],
    proportion = dat[[nl]],
    OS_time = dat$OS_time, OS_event = dat$OS_event,
    stringsAsFactors = FALSE
  )
}))
write.csv(long, file.path(TABLES, "patient_niche_prop_long.csv"),
          row.names = FALSE)

# 2) Wilcoxon Mixed vs Compartmentalized + BH
wil_df <- do.call(rbind, lapply(NICHE_LEVELS, function(nl) {
  x <- dat[[nl]][dat$Architecture == "Mixed"]
  y <- dat[[nl]][dat$Architecture == "Compartmentalized"]
  wt <- wilcox.test(x, y, exact = FALSE)
  data.frame(
    niche = nl,
    niche_short = niche_short(nl),
    niche_label = NICHE_BIO[[nl]],
    n_Mixed = length(x),
    n_Compartmentalized = length(y),
    median_Mixed = median(x),
    median_Compartmentalized = median(y),
    mean_Mixed = mean(x),
    mean_Compartmentalized = mean(y),
    delta_mean_Mixed_minus_Comp = mean(x) - mean(y),
    Wilcoxon_W = unname(wt$statistic),
    p = wt$p.value,
    stringsAsFactors = FALSE
  )
}))
wil_df$FDR_BH <- p.adjust(wil_df$p, method = "BH")
wil_df$signif <- ifelse(wil_df$FDR_BH < 0.05, "FDR<0.05",
                 ifelse(wil_df$p < 0.05, "p<0.05", "ns"))
wil_df <- wil_df[order(wil_df$p), ]
write.csv(wil_df, file.path(TABLES, "wilcox_niche_vs_architecture.csv"),
          row.names = FALSE)
message("Wilcoxon results written; FDR<0.05 niches: ",
        paste(wil_df$niche_short[wil_df$FDR_BH < 0.05], collapse = ", "))

# 3) boxplots Mixed vs Compartmentalized
long$niche_lab_plot <- factor(
  paste0(long$niche_short, "\n",
         sub("^N[0-9]+ ", "", NICHE_BIO[long$niche])),
  levels = paste0(niche_short(NICHE_LEVELS), "\n",
                  sub("^N[0-9]+ ", "", NICHE_BIO[NICHE_LEVELS]))
)
# stars from wil_df
star_lab <- function(fdr, p) {
  if (fdr < 0.001) return("***")
  if (fdr < 0.01)  return("**")
  if (fdr < 0.05)  return("*")
  if (p < 0.05)    return("·")
  "ns"
}
ann <- wil_df
ann$label <- mapply(star_lab, ann$FDR_BH, ann$p)
ann$niche_lab_plot <- factor(
  paste0(ann$niche_short, "\n",
         sub("^N[0-9]+ ", "", NICHE_BIO[ann$niche])),
  levels = levels(long$niche_lab_plot)
)
# y position for stars
ymax <- aggregate(proportion ~ niche_lab_plot, long, max)
ann <- merge(ann, ymax, by = "niche_lab_plot")
ann$y <- ann$proportion + 0.035

architecture_box <- function(df, labels, rows) {
  ggplot(df, aes(Architecture, proportion, fill = Architecture)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85,
               colour = "grey20", linewidth = 0.35) +
  geom_jitter(width = 0.12, size = 1.4, alpha = 0.75, stroke = 0,
              aes(colour = Architecture)) +
  geom_text(data = labels, aes(x = 1.5, y = y, label = label),
            inherit.aes = FALSE, size = 3.2, fontface = "bold",
            colour = "grey15") +
  facet_wrap(~ niche_lab_plot, nrow = rows, scales = "free_y") +
  scale_fill_manual(values = ARCH_COLORS) +
  scale_colour_manual(values = ARCH_COLORS) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0.02, 0.14))) +
  labs(x = NULL, y = "Niche proportion of cells") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        panel.grid.major.x = element_blank())
}

p_box <- architecture_box(long, ann, 2) +
  labs(title = "SpaOmni niche abundance vs tumour-immune architecture",
       subtitle = sprintf(
         "Patient-level proportions (n=%d). Wilcoxon; stars = BH-FDR (* <0.05, ** <0.01, *** <0.001; . = nominal p<0.05)",
         nrow(dat))) +
  theme(strip.text = element_text(size = 8, face = "bold"),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 7.5, colour = "grey30"),
        axis.text.x = element_text(size = 8))
ggsave(file.path(FIG_SUPP, "S3a_niche_vs_architecture.png"),
       p_box, width = 9.2, height = 5.8, dpi = 400)
ggsave(file.path(FIG_SUPP, "S3a_niche_vs_architecture.pdf"),
       p_box, width = 9.2, height = 5.8, useDingbats = FALSE)

# Figure 5j uses the same six-niche BH correction, displaying N1, N2 and N5.
keep_niches <- c("Niche_1", "Niche_2", "Niche_5")
long125 <- droplevels(long[long$niche %in% keep_niches, ])
ann125 <- droplevels(ann[ann$niche %in% keep_niches, ])
p125 <- architecture_box(long125, ann125, 1) +
  labs(title = "Architecture-linked SpaOmni niches (N1, N2, N5)",
       subtitle = "n=33 patients. Wilcoxon + BH-FDR across all 6 niches (* FDR<0.05, ** FDR<0.01)") +
  theme(strip.text = element_text(size = 9, face = "bold"),
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8, colour = "grey30"),
        axis.text.x = element_text(size = 8, angle = 20, hjust = 1))
ggsave(file.path(FIG_MAIN, "j_niche_vs_architecture_N125.pdf"), p125,
       width = 8.5, height = 4, useDingbats = FALSE)
ggsave(file.path(FIG_MAIN, "j_niche_vs_architecture_N125.png"), p125,
       width = 8.5, height = 4, dpi = 400)
# 4) effect-size forest (delta mean + FDR)
wil_df$niche_f <- factor(wil_df$niche_short, levels = rev(niche_short(NICHE_LEVELS)))
p_forest <- ggplot(wil_df, aes(delta_mean_Mixed_minus_Comp, niche_f)) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey50") +
  geom_point(aes(colour = signif, size = -log10(p))) +
  geom_segment(aes(x = 0, xend = delta_mean_Mixed_minus_Comp,
                   y = niche_f, yend = niche_f, colour = signif),
               linewidth = 0.7) +
  scale_colour_manual(values = c("FDR<0.05" = "#B2182B",
                                 "p<0.05" = "#F4A582",
                                 "ns" = "grey60"),
                      name = NULL) +
  scale_size_continuous(range = c(2.2, 5.5), name = expression(-log[10](p))) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title = "Mixed - Compartmentalized (mean niche proportion)",
       subtitle = "Positive = enriched in Mixed architecture",
       x = "Delta mean proportion (Mixed - Comp.)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        legend.position = "right")

ggsave(file.path(FIG_SUPP, "S3b_delta_architecture.pdf"),
       p_forest, width = 6.2, height = 3.6, useDingbats = FALSE)
ggsave(file.path(FIG_SUPP, "S3b_delta_architecture.png"),
       p_forest, width = 6.2, height = 3.6, dpi = 400)

# Figure 5i used the saved cutpoints with High >= cutoff, not High > cutoff.
# Read back the CSV as in the original plotting script.
cutoffs <- read.csv(file.path(TABLES, "OS_optimal_cutpoints.csv"),
                    stringsAsFactors = FALSE)
km_group <- function(nl) {
  cutp <- cutoffs$cutpoint[match(nl, cutoffs$feature)]
  dd <- dat
  dd$group <- factor(ifelse(dd[[nl]] >= cutp, "High", "Low"),
                     levels = c("Low", "High"))
  dd
}

km_stats <- do.call(rbind, lapply(NICHE_LEVELS, function(nl) {
  dd <- km_group(nl)
  lr <- survdiff(Surv(OS_time, OS_event) ~ group, data = dd)
  data.frame(feature = nl, cutpoint = cutoffs$cutpoint[match(nl, cutoffs$feature)],
             n = nrow(dd), n_high = sum(dd$group == "High"),
             n_low = sum(dd$group == "Low"),
             logrank_p = 1 - pchisq(lr$chisq, length(lr$n) - 1))
}))
write.csv(km_stats, file.path(TABLES, "OS_KM_published_grouping.csv"),
          row.names = FALSE)

# The nominal log-rank P values are not adjusted for cutoff selection.
km_one <- function(feat) {
  dd <- km_group(feat)
  st <- km_stats[km_stats$feature == feat, ]
  cutp <- st$cutpoint
  sf <- survfit(Surv(OS_time, OS_event) ~ group, data = dd)
  arch_p <- wil_df$p[wil_df$niche == feat]
  arch_fdr <- wil_df$FDR_BH[wil_df$niche == feat]
  ggsurvplot(
    sf, data = dd, risk.table = TRUE, risk.table.height = 0.28,
    palette = c("#4D4D4D", NICHE_COLORS[[feat]]),
    legend.title = niche_short(feat),
    legend.labs = c(sprintf("Low (<%.3f)", cutp),
                    sprintf("High (>=%.3f)", cutp)),
    xlab = "Days", ylab = "Overall survival",
    title = sprintf("%s | OS", niche_short(feat)),
    subtitle = sprintf(
      "Architecture Wilcoxon p=%.3g (FDR=%.3g) | log-rank p=%.3g",
      arch_p, arch_fdr, st$logrank_p),
    font.title = 11, font.subtitle = 8,
    ggtheme = theme_bw(base_size = 9)
  )
}

for (feat in c("Niche_1", "Niche_2")) {
  g <- km_one(feat)
  stem <- file.path(FIG_MAIN, paste0("i_KM_", niche_short(feat), "_OS"))
  pdf(paste0(stem, ".pdf"), width = 5.2, height = 5.4, useDingbats = FALSE)
  print(g); dev.off()
  png(paste0(stem, ".png"), width = 5.2, height = 5.4, units = "in", res = 350)
  print(g); dev.off()
}
