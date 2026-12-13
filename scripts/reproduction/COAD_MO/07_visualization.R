source("00_setup.R")

mo_src <- function(name) {
  p <- file.path(SRC_DIR, paste0(name, ".csv"))
  if (!file.exists(p)) stop("source data not found: ", p, call. = FALSE)
  utils::read.csv(p, check.names = FALSE)
}

mo_res <- function(name) {
  p <- file.path(RESULTS_DIR, paste0(name, ".csv"))
  if (!file.exists(p)) stop("result table not found: ", p, call. = FALSE)
  utils::read.csv(p, check.names = FALSE)
}

## The integrated object, loaded once per session and cached.
mo_obj <- function() {
  if (!exists(".MO_CACHE", envir = globalenv())) {
    assign(".MO_CACHE", readRDS(MO_RDS), envir = globalenv())
  }
  get(".MO_CACHE", envir = globalenv())
}

mo_niche_pal <- function(levels) {
  cols <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3",
            "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD",
            "#B07AA1", "#9C755F")
  stats::setNames(cols[seq_along(levels)], levels)
}

## Cell-type colours shared by the ST and SP panels: types present in both
## annotations get the SAME colour, so the reader can compare the two maps.
mo_celltype_pal <- function(st_types, sp_types) {
  shared <- sort(intersect(st_types, sp_types))
  only_st <- sort(setdiff(st_types, shared))
  only_sp <- sort(setdiff(sp_types, shared))
  all_lv <- c(shared, only_st, only_sp)
  ## Saturated, well-separated hues: at 0.3 mm a pastel point disappears on a
  ## section with 340,000 of them.
  cols <- c("#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4", "#46F0F0",
            "#F032E6", "#BCF60C", "#008080", "#9A6324", "#800000", "#AAFFC3",
            "#808000", "#000075", "#A9A9A9", "#FFD8B1", "#FABEBE", "#E6BEFF",
            "#FFE119", "#1F78B4", "#B15928", "#6A3D9A", "#33A02C", "#FB9A99")
  if (length(all_lv) > length(cols)) {
    cols <- grDevices::colorRampPalette(cols)(length(all_lv))
  }
  stats::setNames(cols[seq_along(all_lv)], all_lv)
}

plot_annotation <- function(max_pt = 90000, pt_size = 0.22) {
  st <- mo_src("S01a_st_cells_annotation_spatial")
  sp <- mo_src("S01b_sp_cells_annotation_spatial")
  pal <- mo_celltype_pal(unique(st$cell_type), unique(sp$cell_type))

  thin <- function(df, lab) {
    d <- mo_display_subset(df[, c("x", "y", "cell_type")], max_pt)
    n_drawn <- nrow(d)
    n_tot <- nrow(df)
    drawn_note <- if (n_drawn >= n_tot) {
      "all drawn"
    } else {
      sprintf("%s drawn", format(n_drawn, big.mark = ","))
    }
    d$modality <- sprintf("%s\n%s cells, %d types (%s)", lab,
                          format(n_tot, big.mark = ","),
                          length(unique(df$cell_type)),
                          drawn_note)
    d
  }
  d <- rbind(thin(st, "ST (RNA, 5K in-situ panel)"),
             thin(sp, "SP (protein, CODEX 16-plex)"))
  d$modality <- factor(d$modality, levels = unique(d$modality))
  d$cell_type <- factor(d$cell_type, levels = names(pal))
  ## Draw the rare types last; otherwise 150,000 epithelial points bury every
  ## immune cell in the section.
  d <- d[order(-as.integer(table(d$cell_type)[d$cell_type])), , drop = FALSE]

  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y,
                                  colour = .data$cell_type)) +
    ggplot2::geom_point(size = pt_size, shape = 16, stroke = 0) +
    ggplot2::facet_wrap(~ modality, nrow = 1) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 1.5), ncol = 2, byrow = TRUE)) +
    ggplot2::labs(colour = "Original cell-type annotation") +
    theme_mo_spatial() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = MO_BASE_SIZE - 1,
                                                      lineheight = 1.15),
                   legend.position = "right")
}

plot_celltype_profiles <- function() {
  w <- mo_src("S04_celltype_marker_profiles")
  cons <- mo_res("T15_celltype_level_consistency")
  types <- setdiff(colnames(w), c("modality", "target"))

  long <- do.call(rbind, lapply(types, function(ct)
    data.frame(modality = w$modality, target = w$target, cell_type = ct,
               z = w[[ct]])))
  ord <- cons$target[order(-cons$same_top, cons$rna_top_celltype)]
  long$target <- factor(long$target, levels = rev(ord))
  long$cell_type <- factor(long$cell_type, levels = sort(types))
  long$modality <- factor(long$modality, levels = c("RNA (ST)", "Protein (SP)"))

  n_same <- sum(cons$same_top %in% c(TRUE, "TRUE"))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$cell_type, y = .data$target,
                                     fill = .data$z)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::facet_wrap(~ modality) +
    ggplot2::scale_fill_gradientn(colours = MO_RAMP_DIV,
                                  limits = c(-max(abs(long$z)), max(abs(long$z))),
                                  name = "z across\ncell types") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = "Marker specificity is reproduced across modalities",
      subtitle = sprintf("%d of %d targets peak in the same cell type on both sides (binomial p = %s vs 1/%d)",
                         n_same, nrow(cons),
                         format.pval(stats::binom.test(n_same, nrow(cons),
                                                       1 / length(types))$p.value,
                                     digits = 2),
                         length(types))) +
    theme_mo() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

plot_concordance <- function() {
  cr <- mo_src("S03a_rna_protein_correlation")
  gr <- mo_src("S03b_cognate_vs_noncognate")
  pm <- mo_res("T10_permutation_control")
  sp <- mo_res("T12_cognate_specificity")

  null_band <- max(pm$perm_null_q97.5)
  cr$label <- sprintf("%s / %s", cr$rna_gene, cr$protein)
  cr <- cr[order(cr$rho_spearman), ]
  cr$label <- factor(cr$label, levels = cr$label)
  cr$stars <- cut(cr$p_spearman_BH, c(-Inf, 1e-3, 1e-2, 5e-2, Inf),
                  labels = c("***", "**", "*", "n.s."))
  cr$kind <- ifelse(cr$match_type == "manual_surrogate",
                    "Surrogate transcript", "Cognate transcript")

  p1 <- ggplot2::ggplot(cr, ggplot2::aes(x = .data$rho_spearman, y = .data$label)) +
    ggplot2::annotate("rect", xmin = -null_band, xmax = null_band,
                      ymin = -Inf, ymax = Inf, fill = "grey88") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.3) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$rho_ci_low,
                                         xmax = .data$rho_ci_high),
                            height = 0, linewidth = 0.4, colour = "grey35") +
    ggplot2::geom_point(ggplot2::aes(fill = .data$kind), shape = 21, size = 1.9,
                        stroke = 0.25, colour = "grey20") +
    ggplot2::geom_text(ggplot2::aes(label = .data$stars,
                                    x = .data$rho_ci_high + 0.035),
                       hjust = 0, size = 2.1, colour = "grey25") +
    ggplot2::scale_fill_manual(values = c("Cognate transcript" = "#2166AC",
                                          "Surrogate transcript" = "#F4A582")) +
    ggplot2::scale_x_continuous(limits = c(-0.05, 0.98),
                                expand = ggplot2::expansion(mult = c(0.01, 0.1))) +
    ggplot2::labs(
      x = sprintf("Spearman rho (%s paired bins)", format(unique(cr$n_bins), big.mark = ",")),
      y = NULL, fill = NULL,
      title = "RNA-protein concordance",
      subtitle = paste0("grey band = bin-permutation null (97.5th pct, 1,000 shuffles)",
                        "\nBH-adjusted: *** q<0.001, ** q<0.01, * q<0.05")) +
    theme_mo() +
    ggplot2::theme(legend.position = c(0.98, 0.06),
                   legend.justification = c(1, 0),
                   legend.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.grid.major.y = ggplot2::element_blank(),
                   plot.subtitle = ggplot2::element_text(lineheight = 1.2))

  gr$group <- factor(ifelse(gr$cognate == TRUE | gr$cognate == "TRUE",
                            "Cognate", "Non-cognate"),
                     levels = c("Cognate", "Non-cognate"))
  auc <- sp$value[sp$metric == "AUC (cognate > non-cognate)"]
  pval <- sp$value[sp$metric == "Wilcoxon rank-sum p"]
  p2 <- ggplot2::ggplot(gr, ggplot2::aes(x = .data$group, y = .data$rho)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_violin(ggplot2::aes(fill = .data$group), colour = "grey30",
                         linewidth = 0.25, width = 0.8, scale = "width",
                         alpha = 0.55) +
    ggplot2::geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.3,
                          fill = "white") +
    ggplot2::geom_jitter(width = 0.1, size = 0.45, alpha = 0.45, colour = "grey25") +
    ggplot2::scale_fill_manual(values = c("Cognate" = "#2166AC",
                                          "Non-cognate" = "#BDBDBD"),
                               guide = "none") +
    ggplot2::labs(x = NULL, y = expression("Spearman "*rho),
                  title = "Specificity control",
                  subtitle = sprintf("n = %d vs %d combinations\nAUC = %s, Wilcoxon p = %s",
                                     sum(gr$group == "Cognate"),
                                     sum(gr$group != "Cognate"), auc, pval)) +
    theme_mo() +
    ggplot2::theme(plot.subtitle = ggplot2::element_text(lineheight = 1.2),
                   axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

  (p1 | p2) + patchwork::plot_layout(widths = c(2.7, 1))
}

plot_joint_niches <- function(max_pt = 90000L, pt_size = 0.35) {
  cells <- mo_src("S09_joint_niche_cells")
  lv <- sort(unique(cells$joint_niche))
  lv <- lv[order(as.integer(sub("^N", "", lv)))]
  pal <- mo_niche_pal(lv)

  thin_mod <- function(df, lab) {
    d <- mo_display_subset(df[, c("x", "y", "joint_niche")], max_pt)
    n_tab <- table(factor(df$joint_niche, levels = lv))
    drawn_note <- if (nrow(d) >= nrow(df)) {
      "all drawn"
    } else {
      sprintf("%s drawn", format(nrow(d), big.mark = ","))
    }
    d$modality <- sprintf(
      "%s\n%s cells; niches N1-%s (%s)",
      lab, format(nrow(df), big.mark = ","), max(lv), drawn_note)
    attr(d, "n_tab") <- n_tab
    d
  }

  st <- thin_mod(cells[cells$modality == "ST", , drop = FALSE],
                 "ST cells (joint niche)")
  sp <- thin_mod(cells[cells$modality == "SP", , drop = FALSE],
                 "SP cells (joint niche)")
  d <- rbind(st, sp)
  d$modality <- factor(d$modality, levels = unique(d$modality))
  d$joint_niche <- factor(as.character(d$joint_niche), levels = lv)
  ## Rare niches last so large niches do not bury them.
  d <- d[order(-as.integer(table(d$joint_niche)[d$joint_niche])), , drop = FALSE]

  n_all <- table(factor(cells$joint_niche, levels = lv))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y,
                                  colour = .data$joint_niche)) +
    ggplot2::geom_point(size = pt_size, shape = 16, stroke = 0) +
    ggplot2::facet_wrap(~ modality, nrow = 1) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_colour_manual(
      values = pal, drop = FALSE,
      labels = sprintf("%s (%s)", lv, format(as.integer(n_all), big.mark = ","))) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 1.5), ncol = 1)) +
    ggplot2::labs(
      title = sprintf("Joint ST + SP niches at cell resolution (K = %d)", length(lv)),
      subtitle = paste0(
        "Composition-based joint niches; ",
        format(sum(cells$modality == "ST"), big.mark = ","), " ST + ",
        format(sum(cells$modality == "SP"), big.mark = ","),
        " SP cells (not 50 um bins)"),
      colour = "Joint niche") +
    theme_mo_spatial() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = MO_BASE_SIZE - 1,
                                                      lineheight = 1.15),
                   legend.position = "right")
}

mo_celltype_pal_muted <- function(st_types, sp_types) {
  shared <- sort(intersect(st_types, sp_types))
  only_st <- sort(setdiff(st_types, shared))
  only_sp <- sort(setdiff(sp_types, shared))
  all_lv <- c(shared, only_st, only_sp)
  cols <- c(
    "#E8A0B0",  # soft rose
    "#7DB8C9",  # clear teal
    "#C4B0E0",  # lilac
    "#9DC9A8",  # mint
    "#F5E0A8",  # butter
    "#8AA6D4",  # periwinkle
    "#F0B89A",  # peach
    "#A8D4D0",  # aqua
    "#D4A8C8",  # orchid
    "#B8D49A",  # soft lime
    "#F0C8B0",  # apricot
    "#A8B8E0",  # soft indigo
    "#E0C8A0",  # sand gold
    "#B0D4C8",  # seafoam
    "#E0A8C0",  # blush
    "#9AB8D4",  # sky
    "#D4C8E0",  # mist purple
    "#C8D4A8",  # pale olive
    "#E8C0B8",  # dusty coral
    "#A0C8D4",  # powder cyan
    "#D8B0D0",  # soft mauve
    "#C0D8C0",  # pale green
    "#F0D0B8",  # cream peach
    "#B0C0E0"   # soft steel
  )
  if (length(all_lv) > length(cols)) {
    cols <- grDevices::colorRampPalette(cols)(length(all_lv))
  }
  stats::setNames(cols[seq_along(all_lv)], all_lv)
}

plot_composition <- function() {
  d <- mo_src("S11_niche_composition")
  lv <- sort(unique(d$niche)); lv <- lv[order(as.integer(sub("^N", "", lv)))]
  d$niche <- factor(d$niche, levels = rev(lv))
  d$modality <- factor(d$modality, levels = c("ST (RNA) annotation",
                                               "SP (protein) annotation"))
  st_types <- unique(d$cell_type[d$modality == "ST (RNA) annotation"])
  sp_types <- unique(d$cell_type[d$modality == "SP (protein) annotation"])
  pal <- mo_celltype_pal_muted(st_types, sp_types)
  ## order cell types by overall abundance so the stacks read consistently
  ord <- names(sort(tapply(d$fraction, d$cell_type, sum), decreasing = TRUE))
  d$cell_type <- factor(d$cell_type, levels = ord)

  ggplot2::ggplot(d, ggplot2::aes(x = .data$fraction, y = .data$niche,
                                  fill = .data$cell_type)) +
    ggplot2::geom_col(width = 0.78, colour = "white", linewidth = 0.12) +
    ggplot2::facet_wrap(~ modality) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
    ggplot2::scale_x_continuous(
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0%", "25%", "50%", "75%", "100%"),
      expand = c(0, 0)) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 2, byrow = TRUE,
                                                 override.aes = list(size = 2))) +
    ggplot2::labs(x = "Share of the niche, within modality", y = NULL,
                  fill = "Original annotation",
                  title = "Cell composition of each joint niche",
                  subtitle = "each panel is normalised within its own modality") +
    theme_mo() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      ## enough gutter that 100% / 0% do not collide, without a wide void
      panel.spacing.x = ggplot2::unit(0.85, "cm"),
      axis.text.x = ggplot2::element_text(size = MO_BASE_SIZE - 1.5),
      legend.position = "right")
}

plot_features <- function() {
  sig <- mo_src("S15_niche_rna_signature_scores")
  pro <- mo_src("S14_niche_protein_heatmap")
  cov <- mo_res("T27_rna_signature_coverage")
  tst <- mo_res("T29_niche_feature_tests")

  niches <- setdiff(colnames(sig), "signature")
  niches <- niches[order(as.integer(sub("^N", "", niches)))]

  to_long <- function(w, key, block) {
    do.call(rbind, lapply(niches, function(n)
      data.frame(feature = w[[key]], niche = n, z = w[[n]], block = block)))
  }
  ## RNA signatures are already comparable across niches but on their own
  ## scale; z-score each row so the two blocks share one colour bar.
  zr <- function(df) {
    stats::ave(df$z, df$feature, FUN = function(v) {
      s <- stats::sd(v); if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s
    })
  }
  a <- to_long(sig, "signature", "RNA signature")
  a$z <- zr(a)
  b <- to_long(pro, "protein", "Protein (measured)")

  d <- rbind(a, b)
  d$niche <- factor(d$niche, levels = niches)
  d$block <- factor(d$block, levels = c("RNA signature", "Protein (measured)"))
  lab_cov <- stats::setNames(sprintf("%s (%d genes)", cov$signature, cov$n_in_panel),
                             cov$signature)
  d$feature_lab <- ifelse(d$feature %in% names(lab_cov),
                           lab_cov[d$feature], d$feature)
  ## order rows within each block by which niche they peak in
  ord <- do.call(rbind, lapply(split(d, d$feature_lab), function(x)
    data.frame(feature_lab = x$feature_lab[1], block = x$block[1],
               peak = which.max(x$z))))
  ord <- ord[order(ord$block, ord$peak), ]
  d$feature_lab <- factor(d$feature_lab, levels = rev(ord$feature_lab))

  eps <- stats::setNames(tst$epsilon_sq, tst$feature)
  lim <- max(abs(d$z))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$niche, y = .data$feature_lab,
                                  fill = .data$z)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_fill_gradientn(colours = MO_RAMP_DIV, limits = c(-lim, lim),
                                  name = "z across\nniches") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = "RNA programmes and measured proteins across the joint niches",
                  subtitle = sprintf("every feature differs across niches (Kruskal-Wallis, BH q < 0.05 for %d of %d; median epsilon^2 = %.3f)",
                                     sum(tst$p_BH_all < 0.05), nrow(tst),
                                     stats::median(tst$epsilon_sq))) +
    theme_mo() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   strip.text.y = ggplot2::element_text(angle = 90,
                                                        size = MO_BASE_SIZE - 1))
}

plot_overview <- function() {
  MO <- mo_obj()
  ct <- mo_res("T04_celltype_counts")
  qc <- mo_res("T01_st_qc_by_high_quality_flag")
  ov <- mo_res("T03_data_overview")
  bm <- MO$bin_meta

  ## a -- composition of each annotation
  ct <- ct[order(ct$modality, -ct$pct), ]
  ct$cell_type <- factor(ct$cell_type, levels = unique(ct$cell_type[order(-ct$pct)]))
  pa <- ggplot2::ggplot(ct, ggplot2::aes(x = .data$pct, y = .data$cell_type,
                                         fill = .data$modality)) +
    ggplot2::geom_col(position = ggplot2::position_dodge2(preserve = "single",
                                                          padding = 0.1),
                      width = 0.78) +
    ggplot2::scale_fill_manual(values = c("ST (RNA)" = "#2166AC",
                                          "SP (protein)" = "#B2182B")) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Share of the modality's cells (%)", y = NULL, fill = NULL,
                  title = "a  Original cell-type annotations",
                  subtitle = "16 RNA-defined and 10 protein-defined types, as supplied") +
    theme_mo() + ggplot2::theme(legend.position = "top",
                                panel.grid.major.y = ggplot2::element_blank())

  ## b -- ST QC by the data's own flag
  qdf <- data.frame(
    flag = rep(ifelse(qc$high_quality == 1, "high_quality = 1",
                      "high_quality = 0"), 2),
    metric = rep(c("median counts per cell", "median genes per cell"),
                 each = nrow(qc)),
    value = c(qc$median_nCount, qc$median_nFeature),
    n = rep(qc$n_cells, 2))
  pb <- ggplot2::ggplot(qdf, ggplot2::aes(x = .data$metric, y = .data$value,
                                          fill = .data$flag)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.8), width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = .data$value),
                       position = ggplot2::position_dodge(0.8),
                       vjust = -0.35, size = 2.1, colour = "grey20") +
    ggplot2::scale_fill_manual(values = c("high_quality = 1" = "#2166AC",
                                          "high_quality = 0" = "#D6604D")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
    ggplot2::labs(x = NULL, y = "Median per cell", fill = NULL,
                  title = "b  ST quality control",
                  subtitle = sprintf("%s cells dropped by the data's own flag",
                                     format(qc$n_cells[qc$high_quality == 0],
                                            big.mark = ","))) +
    theme_mo() + ggplot2::theme(legend.position = "top")

  ## c -- objects per bin
  cdf <- rbind(
    data.frame(modality = "ST (RNA)", n = bm$n_st_cells),
    data.frame(modality = "SP (protein)", n = bm$n_sp_cells))
  pc <- ggplot2::ggplot(cdf, ggplot2::aes(x = .data$n, fill = .data$modality)) +
    ggplot2::geom_histogram(bins = 60, alpha = 0.65, position = "identity",
                            colour = NA) +
    ggplot2::geom_vline(xintercept = BIN_MIN_ST, linetype = "dashed",
                        colour = "grey30", linewidth = 0.35) +
    ggplot2::scale_fill_manual(values = c("ST (RNA)" = "#2166AC",
                                          "SP (protein)" = "#B2182B")) +
    ggplot2::scale_x_continuous(limits = c(0, 80),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = sprintf("Cells per %d um bin", BIN_SIZE), y = "Bins",
                  fill = NULL, title = "c  Bin occupancy",
                  subtitle = sprintf("dashed line = inclusion threshold (>= %d per modality); %s bins analysed",
                                     BIN_MIN_ST, format(nrow(bm), big.mark = ","))) +
    theme_mo() + ggplot2::theme(legend.position = "top")

  ## d -- the cascade
  pick <- function(k) as.numeric(ov$value[ov$item == k])
  casc <- data.frame(
    step = factor(c("ST objects", "ST analysed", "SP objects", "SP analysed",
                    "Bins analysed"),
                  levels = c("ST objects", "ST analysed", "SP objects",
                             "SP analysed", "Bins analysed")),
    modality = c("ST (RNA)", "ST (RNA)", "SP (protein)", "SP (protein)", "Bins"),
    n = c(pick("ST cells (all)"), pick("ST cells (analysed)"),
          pick("SP cells (all)"), pick("SP cells (analysed)"),
          pick("bins analysed")))
  pd <- ggplot2::ggplot(casc, ggplot2::aes(x = .data$step, y = .data$n,
                                           fill = .data$modality)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_text(ggplot2::aes(label = format(.data$n, big.mark = ",")),
                       vjust = -0.35, size = 2.1, colour = "grey20") +
    ggplot2::scale_fill_manual(values = c("ST (RNA)" = "#2166AC",
                                          "SP (protein)" = "#B2182B",
                                          "Bins" = "#4D4D4D"), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
    ggplot2::labs(x = NULL, y = "Objects", title = "d  Analysis cascade",
                  subtitle = "Source QC flags and shared-bin occupancy filter") +
    theme_mo() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

  (pa | (pb / pc)) / pd + patchwork::plot_layout(heights = c(2.1, 1))
}

plot_umaps <- function() {
  stc <- mo_src("S06b_st_cell_umap_subsample")
  spc <- mo_src("S06c_sp_cell_umap_subsample")
  bins <- mo_src("S06a_bin_umaps")
  bst <- bins[grepl("^ST", bins$modality), ]
  bsp <- bins[grepl("^SP", bins$modality), ]

  pal <- mo_celltype_pal(unique(c(stc$cell_type, bst$label)),
                         unique(c(spc$cell_type, bsp$label)))

  blk <- function(df, lab, title) {
    data.frame(UMAP_1 = df$UMAP_1, UMAP_2 = df$UMAP_2,
               cell_type = df[[lab]], panel = title)
  }
  d <- rbind(
    blk(stc, "cell_type", sprintf("a  ST single cells (RNA) -- %s of %s drawn",
                                  format(nrow(stc), big.mark = ","),
                                  format(stc$n_total[1], big.mark = ","))),
    blk(spc, "cell_type", sprintf("b  SP single cells (protein) -- %s of %s drawn",
                                  format(nrow(spc), big.mark = ","),
                                  format(spc$n_total[1], big.mark = ","))),
    blk(bst, "label", sprintf("c  ST 50 um bins -- dominant ST type (all %s)",
                              format(nrow(bst), big.mark = ","))),
    blk(bsp, "label", sprintf("d  SP 50 um bins -- dominant SP type (all %s)",
                              format(nrow(bsp), big.mark = ","))))
  d$panel <- factor(d$panel, levels = unique(d$panel))
  d$cell_type <- factor(d$cell_type, levels = names(pal))
  ## rare types last, so they are not buried under the epithelial mass
  d <- d[order(-as.integer(table(d$cell_type)[d$cell_type])), , drop = FALSE]

  ggplot2::ggplot(d, ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2,
                                  colour = .data$cell_type)) +
    ggplot2::geom_point(size = 0.28, shape = 16, stroke = 0) +
    ggplot2::facet_wrap(~ panel, nrow = 2, scales = "free") +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 1.5), ncol = 2)) +
    ggplot2::labs(x = "UMAP 1", y = "UMAP 2",
                  colour = "Original cell-type annotation",
                  caption = sprintf("Display subsamples are fixed at seed %d; every statistic in this study uses all objects.",
                                    SEED)) +
    theme_mo() +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   legend.position = "right",
                   plot.caption = ggplot2::element_text(size = MO_BASE_SIZE - 2,
                                                        colour = "grey45",
                                                        hjust = 0))
}

plot_distances <- function() {
  d <- mo_src("S02_nn_distance_distribution")
  conc <- mo_res("T07_nearest_cell_label_concordance")
  reg <- mo_res("T05_registration_metrics")

  get_v <- function(tab, key) tab$value[tab$metric == key]
  agree <- as.numeric(get_v(conc, "nearest-SP-cell label agreement"))
  lo <- as.numeric(get_v(conc, "95% CI lower"))
  hi <- as.numeric(get_v(conc, "95% CI upper"))
  chance <- as.numeric(get_v(conc, "agreement expected if labels were independent"))
  rot <- as.numeric(get_v(reg, "ICP residual rotation (degrees)"))
  shift <- as.numeric(get_v(reg, "ICP residual translation (um)"))
  ov <- as.numeric(get_v(reg, "bounding-box overlap (%)"))

  d$kind <- ifelse(grepl("cross", d$comparison), "Cross-modality", "Within modality")
  d$comparison <- factor(d$comparison, levels = c(
    "ST -> SP (cross-modality)", "SP -> ST (cross-modality)",
    "ST -> ST (within modality)", "SP -> SP (within modality)"))
  pal <- c("ST -> SP (cross-modality)" = "#B2182B",
           "SP -> ST (cross-modality)" = "#E58267",
           "ST -> ST (within modality)" = "#2166AC",
           "SP -> SP (within modality)" = "#7FA8CD")

  ggplot2::ggplot(d, ggplot2::aes(x = .data$dist_um, y = .data$density,
                                  colour = .data$comparison,
                                  linetype = .data$kind)) +
    ggplot2::geom_line(linewidth = 0.55) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_linetype_manual(values = c("Cross-modality" = "solid",
                                              "Within modality" = "22"),
                                   guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 30), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
    ggplot2::labs(
      x = "Nearest-neighbour distance (um)", y = "Fraction of objects",
      colour = NULL,
      title = "One coordinate frame, two segmentations",
      subtitle = sprintf(
        paste("bounding-box overlap %.1f%%; ICP residual %.3f deg / %.2f um",
              "\nnearest-SP-cell label agreement %.3f [%.3f-%.3f] vs %.3f by chance",
              "\npaired statistics therefore use %d um bins, not cell pairs"),
        ov, rot, shift, agree, lo, hi, chance, BIN_SIZE)) +
    theme_mo() +
    ggplot2::theme(legend.position = c(0.99, 0.62),
                   legend.justification = c(1, 0.5),
                   legend.background = ggplot2::element_rect(fill = "white",
                                                             colour = NA),
                   plot.subtitle = ggplot2::element_text(lineheight = 1.2))
}

plot_marker_spatial <- function() {
  d <- mo_src("S05_marker_spatial_compare_bins")
  cr <- mo_src("S03a_rna_protein_correlation")

  long <- rbind(
    data.frame(target = d$target, gene = d$gene, x = d$x, y = d$y,
               value = d$rna, modality = "RNA (ST)"),
    data.frame(target = d$target, gene = d$gene, x = d$x, y = d$y,
               value = d$protein, modality = "Protein (SP)"))
  ## rescale within target x modality so the two maps are comparable in shape
  long$scaled <- stats::ave(long$value, long$target, long$modality,
                            FUN = function(v) {
                              q <- stats::quantile(v, c(0.01, 0.99), na.rm = TRUE)
                              pmin(pmax((v - q[1]) / max(q[2] - q[1], 1e-9), 0), 1)
                            })
  rho <- stats::setNames(cr$rho_spearman, paste(cr$rna_gene, cr$protein))
  long$facet <- sprintf("%s / %s   rho = %.2f", long$gene, long$target,
                        rho[paste(long$gene, long$target)])
  long$facet <- factor(long$facet, levels = unique(long$facet))
  long$modality <- factor(long$modality, levels = c("RNA (ST)", "Protein (SP)"))

  ggplot2::ggplot(long, ggplot2::aes(x = .data$x, y = .data$y,
                                     fill = .data$scaled)) +
    ggplot2::geom_tile(width = BIN_SIZE, height = BIN_SIZE) +
    ggplot2::facet_grid(modality ~ facet) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_fill_gradientn(colours = MO_RAMP_SEQ,
                                  name = "Scaled within\nmodality (1-99%)") +
    ggplot2::labs(title = "Matched RNA and protein markers on the same 50 um bin grid",
                  subtitle = sprintf("all %s bins drawn as tiles; the two rows have no common unit and are scaled separately",
                                     format(sum(long$modality == "RNA (ST)" &
                                                  long$facet == levels(long$facet)[1]),
                                            big.mark = ","))) +
    theme_mo_spatial() +
    ggplot2::theme(legend.position = "right",
                   strip.text = ggplot2::element_text(size = MO_BASE_SIZE - 1))
}

.niche_levels <- function(d) {
  lv <- sort(unique(c(d$niche_a, d$niche_b)))
  lv[order(as.integer(sub("^N", "", lv)))]
}

## Undirected off-diagonal pairs: average the two directed z-scores.
.undirected_pairs <- function(d) {
  lv <- .niche_levels(d)
  off <- d[d$niche_a != d$niche_b, , drop = FALSE]
  ia <- match(off$niche_a, lv)
  ib <- match(off$niche_b, lv)
  lo <- pmin(ia, ib)
  hi <- pmax(ia, ib)
  key <- paste(lv[lo], lv[hi], sep = "\t")
  agg <- aggregate(z_score ~ key, data = data.frame(key = key, z_score = off$z_score),
                   FUN = mean)
  parts <- strsplit(agg$key, "\t", fixed = TRUE)
  data.frame(
    niche_lo = vapply(parts, `[[`, "", 1L),
    niche_hi = vapply(parts, `[[`, "", 2L),
    pair = vapply(parts, function(x) paste(x[1], x[2], sep = " \u2013 "), ""),
    z_score = agg$z_score,
    stringsAsFactors = FALSE
  )
}

.prep_ranked <- function() {
  d <- mo_src("S16_niche_adjacency")
  u <- .undirected_pairs(d)
  lim <- max(abs(u$z_score))
  # Preserve the original asymmetric display scale; zero remains neutral.
  lim_pos <- max(u$z_score[u$z_score > 0], 0) * 1.05
  if (!is.finite(lim_pos) || lim_pos <= 0) lim_pos <- lim
  u$z_clip <- pmax(pmin(u$z_score, lim_pos), -lim)
  u$sign <- ifelse(u$z_score >= 0, "enriched", "depleted")
  u <- u[order(u$z_score), , drop = FALSE]
  u$pair <- factor(u$pair, levels = u$pair)
  u$lab <- sprintf("%.0f", u$z_score)
  u$lab_x <- u$z_score + sign(u$z_score) * lim * 0.045
  u$lab_x[u$z_score == 0] <- lim * 0.045
  u$lab_hjust <- ifelse(u$z_score >= 0, 0, 1)
  list(u = u, lim = lim, lim_pos = lim_pos)
}

## Diverging colour scale with an asymmetric positive arm (0 stays white).
.scale_div_asym <- function(lim, lim_pos, aesthetic = c("fill", "colour")) {
  aesthetic <- match.arg(aesthetic)
  breaks <- c(-lim, -2 * lim / 3, -lim / 3, 0,
              lim_pos / 3, 2 * lim_pos / 3, lim_pos)
  args <- list(
    colours = MO_RAMP_DIV,
    values = scales::rescale(breaks),
    limits = c(-lim, lim_pos),
    oob = scales::squish,
    name = "Neighbour\nenrichment z"
  )
  if (aesthetic == "fill") do.call(ggplot2::scale_fill_gradientn, args)
  else do.call(ggplot2::scale_colour_gradientn, args)
}
mo_panel_diverging <- function() {
  pr <- .prep_ranked(); u <- pr$u; lim <- pr$lim; lim_pos <- pr$lim_pos
  ggplot2::ggplot(u, ggplot2::aes(x = .data$z_score, y = .data$pair,
                                  fill = .data$z_clip)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey55",
                        linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_col(width = 0.72, colour = NA) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lab, hjust = .data$lab_hjust,
                                    x = .data$lab_x),
                       size = 2.0, colour = "grey20") +
    .scale_div_asym(lim, lim_pos, "fill") +
    ggplot2::scale_x_continuous(
      limits = c(-lim * 1.25, lim * 1.25),
      expand = ggplot2::expansion(mult = 0.02)) +
    ggplot2::labs(
      x = "Neighbour enrichment z-score (undirected mean)",
      y = NULL,
      title = "Niche adjacency (diverging bars)",
      subtitle = paste0(
        "15 nearest neighbours; null from 200 label permutations\n",
        "Unique undirected pairs; self-contact omitted; ordered by z")) +
    theme_mo() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_text(lineheight = 1.2),
      axis.text.y = ggplot2::element_text(size = MO_BASE_SIZE - 0.5)
    )
}

# Figure 6a is an external H&E image (see README).
mo_save_fig(plot_annotation(max_pt = .Machine$integer.max, pt_size = 0.12), "Figure6b", 10, 4.2)
mo_save_fig(plot_celltype_profiles(), "Figure6c", 7, 4.4)
mo_save_fig(plot_concordance(), "Figure6d", 7.6, 3.9)
mo_save_fig(plot_joint_niches(max_pt = .Machine$integer.max, pt_size = 0.22), "Figure6e", 10.5, 4.4)
mo_save_fig(plot_composition(), "Figure6f", 8.4, 3.8)
mo_save_fig(plot_features(), "Figure6g", 6.2, 5.6)
mo_save_fig(mo_panel_diverging(), "Figure6h", 4.2, 8.8)
mo_save_fig(plot_overview(), "FigureS4_data_overview", 9.5, 8.2)
mo_save_fig(plot_umaps(), "FigureS4_single_modality_umaps", 9.5, 6.6)
mo_save_fig(plot_distances(), "FigureS5_nearest_neighbour_distances", 5.2, 3.6)
mo_save_fig(plot_marker_spatial(), "FigureS5_marker_spatial", 9, 5.4)
