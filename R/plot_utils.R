#' Shared plotting utilities for SpaOmni ST/SP modules
#'
#' @name plot_utils
#' @keywords internal
NULL

# ============================================================================
# COLOR RESOLUTION
# ============================================================================

#' Resolve discrete SpaOmni colors for a metadata grouping column
#'
#' @param obj Seurat object.
#' @param group_by Metadata column used for grouping.
#' @param colors Character vector of colors. If NULL, uses the SpaOmni default
#'   palette. Can be unnamed or named by group levels.
#'
#' @return Named character vector of colors.
#' @keywords internal
.resolve_spaomni_colors <- function(obj, group_by, colors = NULL) {
  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("Column '", group_by, "' not found in metadata.", call. = FALSE)
  }

  group_values <- obj@meta.data[[group_by]]

  groups <- .display_levels(group_values)

  groups <- groups[!is.na(groups)]

  if (length(groups) == 0) {
    stop("No valid groups found in metadata column: ", group_by, call. = FALSE)
  }

  if (is.null(colors)) {
    # "Unknown"/"Other" get neutral grey and do not consume a palette colour.
    return(.palette_for_levels(groups))
  }

  if (length(colors) < length(groups)) {
    stop(
      "Not enough colors for groups in '", group_by, "'. ",
      "Need ", length(groups), " colors, but got ", length(colors), ".",
      call. = FALSE
    )
  }

  if (is.null(names(colors))) {
    colors <- colors[seq_along(groups)]
    names(colors) <- groups
  } else {
    missing_colors <- setdiff(groups, names(colors))
    if (length(missing_colors) > 0) {
      stop(
        "Missing colors for groups: ",
        paste(missing_colors, collapse = ", "),
        call. = FALSE
      )
    }
    colors <- colors[groups]
  }

  colors
}


#' Build a shared named palette across multiple Seurat objects
#'
#' Collects unique levels from the specified metadata columns across objects and
#' assigns one SpaOmni color per level. Shared cell-type names receive the same
#' color in ST and SP plots.
#'
#' @param ... One or more Seurat objects.
#' @param columns Character vector of metadata column names, one per object.
#'
#' @return Named character vector of colors.
#' @export
#'
#' @examples
#' \dontrun{
#' shared_cols <- make_shared_spaomni_palette(
#'   st_obj, sp_obj,
#'   columns = c("first_type", "sp_cell_type")
#' )
#' plot_st_spatial_cluster(st_obj, group_by = "first_type", colors = shared_cols)
#' plot_sp_spatial_cluster(sp_obj, group_by = "sp_cell_type", colors = shared_cols)
#' }
make_shared_spaomni_palette <- function(..., columns) {
  objs <- list(...)
  if (length(objs) != length(columns)) {
    stop("Number of objects must match number of columns.", call. = FALSE)
  }

  levels_all <- unique(unlist(Map(function(obj, col) {
    if (!(col %in% colnames(obj@meta.data))) {
      stop("Column not found: ", col, call. = FALSE)
    }
    as.character(obj@meta.data[[col]])
  }, objs, columns)))

  levels_all <- levels_all[!is.na(levels_all)]
  .palette_for_levels(.plot_level_order(levels_all))
}


# ============================================================================
# POINT SIZE / RASTERISATION FOR LARGE SPATIAL DATA
# ============================================================================

#' Data-driven default point size for scatter / spatial plots
#'
#' Fixed point sizes are only right for one data scale: a size that looks good
#' for a 2,000-spot Visium section turns a 300,000-cell imaging section into a
#' solid block of colour. This maps cell count to a sensible radius, and is used
#' whenever a \code{pt.size} argument is left as \code{NULL}.
#'
#' @param n Integer. Number of points to be drawn.
#' @param base Numeric. Point size to use for small (<= 1,000 point) datasets.
#'
#' @return Numeric point size.
#' @keywords internal
.auto_pt_size <- function(n, base = 1.6) {
  n <- max(as.integer(n), 1L)
  # Cube-root decay: a square-root law shrinks too fast and leaves 30k-cell
  # sections looking like sparse dust, while a fixed size turns them into a
  # solid block. Calibrated so ~1k spots keep `base`, ~30k get ~0.5 and
  # ~300k get ~0.25.
  size <- base * (1000 / n)^(1 / 3)
  max(min(size, base), 0.15)
}

#' Point size for a spatial scatter, from the coordinates rather than the count
#'
#' \code{.auto_pt_size()} only knows how many points there are, so it cannot
#' tell a 22,000-cell CODEX section packed into one field of view from 22,000
#' cells scattered over a whole slide, and it sizes both as sparse dust. A
#' tissue section is a tiling: the readable point size is the panel width
#' divided by the number of cells that fit across it.
#'
#' @param x,y Numeric coordinate vectors.
#' @param width_in Numeric. Figure width in inches.
#' @param frac Numeric. Share of the figure width the panel actually occupies
#'   once axis, legend and margins are taken out.
#' @param min_size,max_size Numeric clamps.
#'
#' @return Numeric ggplot2 point size.
#' @keywords internal
.auto_pt_size_xy <- function(x, y, width_in = 5.2, frac = 1,
                             min_size = 0.05, max_size = 3,
                             coverage = 1) {
  dx <- diff(range(x, na.rm = TRUE))
  dy <- diff(range(y, na.rm = TRUE))
  n <- sum(is.finite(x) & is.finite(y))
  if (!is.finite(dx) || !is.finite(dy) || dx <= 0 || dy <= 0 || n < 2L) {
    return(.auto_pt_size(n))
  }
  # Mean spacing of n points tiling the bounding box, in printed millimetres.
  spacing_data <- sqrt(dx * dy / n)
  spacing_mm <- (width_in * frac * 25.4) * spacing_data / dx
  # A ggplot2 filled circle (shape 16) is ~0.753 mm across per unit of `size`
  # (radius 0.375 em at fontsize = size * .pt). A dot about one spacing wide
  # tiles the tissue without merging neighbours into a solid block; the
  # previous calibration drew dots 2.2 spacings wide.
  size <- coverage * spacing_mm / 0.753
  max(min(size, max_size), min_size)
}

#' Resolve a possibly-NULL pt.size to a data-driven default
#' @keywords internal
.resolve_pt_size <- function(pt.size, n, base = 1.6) {
  if (is.null(pt.size) || !is.numeric(pt.size) || length(pt.size) != 1 ||
      is.na(pt.size)) {
    return(.auto_pt_size(n, base = base))
  }
  pt.size
}

#' Rasterise a point layer when the point count would bloat vector output
#'
#' A PDF/SVG with 300,000 individual circles is unusable in a manuscript
#' pipeline. Above \code{threshold} points the layer is rasterised (if
#' \pkg{ggrastr} is available) while axes, text and legends stay vector.
#'
#' @param layer A ggplot2 point layer.
#' @param n Integer. Number of points.
#' @param threshold Integer. Point count above which to rasterise.
#' @param dpi Numeric. Raster resolution.
#'
#' @return The layer, possibly wrapped by \code{ggrastr::rasterise()}.
#' @keywords internal
.maybe_rasterise <- function(layer, n, threshold = NULL, dpi = 600) {
  if (is.null(threshold)) threshold <- .spaomni_opt("raster_threshold")
  if (n > threshold && requireNamespace("ggrastr", quietly = TRUE)) {
    return(ggrastr::rasterise(layer, dpi = dpi))
  }
  layer
}

#' Add non-overlapping group labels at group centroids
#'
#' Uses \pkg{ggrepel} when available so labels of adjacent clusters do not
#' print on top of each other (plain \code{geom_text} collides as soon as two
#' cluster centroids are close, which is the normal case on a UMAP).
#'
#' @param p A ggplot object.
#' @param df Data frame with the coordinate and group columns.
#' @param x,y,group Column names in \code{df}.
#' @param size Numeric label size.
#'
#' @return The ggplot object with a label layer added.
#' @keywords internal
.add_group_labels <- function(p, df, x, y, group, size = 3.5) {
  centro <- stats::aggregate(df[, c(x, y)], by = list(.grp = df[[group]]),
                             FUN = stats::median)
  names(centro) <- c(".grp", ".x", ".y")
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_text_repel(
      data = centro,
      mapping = ggplot2::aes(x = .data$.x, y = .data$.y, label = .data$.grp),
      inherit.aes = FALSE, size = size, colour = "grey10", fontface = "bold",
      bg.color = "white", bg.r = 0.12, box.padding = 0.25,
      min.segment.length = 0.2, segment.color = "grey50",
      segment.size = 0.25, max.overlaps = Inf, seed = 42
    ))
  }
  p + ggplot2::geom_text(
    data = centro,
    mapping = ggplot2::aes(x = .data$.x, y = .data$.y, label = .data$.grp),
    inherit.aes = FALSE, size = size, colour = "grey10", fontface = "bold"
  )
}


# ============================================================================
# THEMES
# ============================================================================

#' Classic SpaOmni theme for embeddings and bar charts
#'
#' \code{theme_spaomni()} with L-shaped axis lines instead of a full frame --
#' the convention for UMAP/PCA embeddings and composition bars in the SpaOmni
#' manuscript figures.
#' @keywords internal
.theme_st_classic <- function(base_size = NULL) {
  theme_spaomni(base_size = base_size, border = FALSE)
}

#' Tissue-map theme for spatial scatter plots (discrete or continuous)
#' @keywords internal
.theme_st_spatial <- function(base_size = NULL) {
  theme_spaomni_spatial(base_size = base_size)
}

#' Embedding theme: L-shaped axes, axis titles kept, tick labels dropped
#'
#' UMAP / t-SNE coordinates have no units, so their tick labels carry no
#' information and only crowd the panel.
#' @keywords internal
#' @noRd
.theme_embedding <- function(base_size = NULL) {
  theme_spaomni(base_size = base_size, border = FALSE) +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_text(hjust = 0),
                   axis.title.y = ggplot2::element_text(hjust = 0))
}


# ============================================================================
# LAYOUT HELPERS (legend columns, label widths, canvas size)
# ============================================================================

#' Number of legend columns for a discrete legend
#'
#' Keeps a legend no taller than \code{max_rows} keys, so a 28-domain legend
#' wraps into two columns instead of running off the bottom of the canvas.
#' @noRd
.legend_ncol <- function(n, max_rows = 16L) {
  n <- max(as.integer(n), 1L)
  max(1L, as.integer(ceiling(n / max_rows)))
}

#' Approximate printed width of text labels, in inches
#'
#' Average Helvetica advance is ~0.52 em for mixed-case labels; good enough to
#' size a canvas without opening a device.
#' @noRd
.text_width_in <- function(labels, size_pt = NULL) {
  if (is.null(size_pt)) size_pt <- .spaomni_opt("base_size") - 1.5
  labels <- as.character(labels)
  if (!length(labels)) return(0)
  lines <- unlist(strsplit(labels, "\n", fixed = TRUE))
  max(nchar(lines, type = "width"), 0L) * 0.52 * size_pt / 72
}

#' Width a discrete legend takes on the canvas, in inches
#' @noRd
.legend_width_in <- function(labels, ncol = 1L, title = NULL,
                             size_pt = NULL, key_in = 0.22) {
  if (!length(labels)) return(0)
  per_col <- key_in + 0.08 + .text_width_in(labels, size_pt) + 0.12
  w <- ncol * per_col
  if (!is.null(title)) {
    tsz <- if (is.null(size_pt)) .spaomni_opt("base_size") else size_pt + 1
    w <- max(w, .text_width_in(title, tsz))
  }
  w + 0.25
}

#' Canvas size for a tissue map
#'
#' The panel keeps the section's true aspect ratio (\code{coord_equal()}), so
#' the canvas has to be derived from it: a fixed 7.5 x 6 in canvas leaves wide
#' white bands around a tall section and squeezes a wide one. The panel width is
#' fixed, the height follows the aspect ratio (clamped), and the legend width is
#' added on the right.
#'
#' @param x,y Coordinates.
#' @param legend_in Legend width in inches (0 for none).
#' @param panel_in Panel width in inches for a landscape section.
#' @param extra_h Inches for title, subtitle and margins.
#' @return Named numeric c(width, height).
#' @noRd
.spatial_canvas <- function(x, y, legend_in = 1.5, panel_in = 5.2,
                            extra_h = 0.9, max_panel_h = 7.5) {
  dx <- diff(range(x, na.rm = TRUE))
  dy <- diff(range(y, na.rm = TRUE))
  asp <- if (is.finite(dx) && is.finite(dy) && dx > 0 && dy > 0) dy / dx else 1
  pw <- panel_in
  ph <- pw * asp
  if (ph > max_panel_h) {
    ph <- max_panel_h
    pw <- ph / asp
  }
  if (ph < 2.4) ph <- 2.4
  c(width = pw + legend_in + 0.35, height = ph + extra_h)
}

#' Facet grid canvas for tissue maps
#' @noRd
.spatial_facet_canvas <- function(x, y, n_panels, ncol, legend_in = 1.2,
                                  panel_in = 3.2, extra_h = 0.8,
                                  strip_h = 0.3) {
  dx <- diff(range(x, na.rm = TRUE))
  dy <- diff(range(y, na.rm = TRUE))
  asp <- if (is.finite(dx) && is.finite(dy) && dx > 0 && dy > 0) dy / dx else 1
  ncol <- max(1L, min(as.integer(ncol), n_panels))
  nrow <- ceiling(n_panels / ncol)
  ph <- panel_in * asp
  c(width = ncol * panel_in + (ncol - 1) * 0.1 + legend_in + 0.4,
    height = nrow * (ph + strip_h) + (nrow - 1) * 0.1 + extra_h)
}

#' Canvas for a UMAP / t-SNE / PCA embedding with a discrete legend
#'
#' Square-ish 4.8 in panel plus the printed width of the legend, so a
#' 30-level legend widens the canvas instead of squeezing the embedding.
#' @noRd
.embedding_canvas <- function(labels = character(0), title = NULL,
                              panel_in = 4.8, extra_h = 0.9) {
  n <- length(labels)
  leg <- if (n) .legend_width_in(labels, ncol = .legend_ncol(n), title = title) else 0
  c(width = panel_in + leg + 0.5, height = panel_in + extra_h)
}

#' Discrete colour legend guide with full-size keys
#' @noRd
.discrete_legend <- function(n, max_rows = 16L, key_size = 3) {
  ggplot2::guide_legend(
    override.aes = list(size = key_size, alpha = 1, stroke = 0),
    ncol = .legend_ncol(n, max_rows = max_rows),
    byrow = FALSE
  )
}

#' Continuous colour bar sized to the theme
#' @noRd
.colourbar <- function(title_position = "top", barheight = 6, barwidth = 0.6) {
  ggplot2::guide_colourbar(
    title.position = title_position,
    barheight = grid::unit(barheight, "lines"),
    barwidth = grid::unit(barwidth, "lines"),
    frame.colour = NA, ticks.colour = "white"
  )
}


# ============================================================================
# SPATIAL XY PLOTS
# ============================================================================

#' ST-style discrete spatial scatter plot using obj@meta.data$x/y
#'
#' @keywords internal
.plot_xy_discrete_st_style <- function(obj,
                                       group_by,
                                       title = NULL,
                                       pt.size = NULL,
                                       alpha = 0.95,
                                       colors = NULL,
                                       label = FALSE,
                                       label.size = 3.5,
                                       save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", ".plot_xy_discrete_st_style")
  obj <- .ensure_spatial_xy(obj)

  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    stop("x/y coordinates are missing from obj@meta.data.", call. = FALSE)
  }

  if (!(group_by %in% colnames(obj@meta.data))) {
    stop("Column '", group_by, "' not found in metadata.", call. = FALSE)
  }

  group_values <- obj@meta.data[[group_by]]
  n_na <- sum(is.na(group_values))
  if (n_na > 0L) {
    .msg(
      "warn",
      n_na, " cell(s) have NA in '", group_by,
      "' and will be omitted from the plot. ",
      "Check cluster-to-label mapping (e.g. use annotate_celltypes())."
    )
  }

  colors <- .resolve_spaomni_colors(obj, group_by, colors)

  plot_df <- data.frame(
    x = obj@meta.data$x,
    y = obj@meta.data$y,
    group = group_values,
    stringsAsFactors = FALSE
  )
  plot_df <- plot_df[!is.na(plot_df$group), , drop = FALSE]
  if (nrow(plot_df) == 0L) {
    stop("No cells with valid '", group_by, "' to plot.", call. = FALSE)
  }
  plot_df$group <- factor(
    as.character(plot_df$group),
    levels = names(colors)
  )

  if (is.null(title)) {
    title <- sprintf("%s in situ", .pretty_label(group_by))
  }

  # Legend: one column up to 16 levels, then wrap; its printed width decides
  # how much canvas the panel has to give up.
  n_lv <- length(colors)
  ncol_leg <- .legend_ncol(n_lv)
  leg_in <- .legend_width_in(names(colors), ncol = ncol_leg,
                             title = .pretty_label(group_by))
  canvas <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = leg_in)

  # Size the dots to the tissue, not to the cell count.
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_df$x, plot_df$y,
                     width_in = canvas[["width"]] - leg_in - 0.35, frac = 1)
  } else {
    .resolve_pt_size(pt.size, nrow(plot_df))
  }

  # Draw rare groups last so a 50-cell population is not buried under the
  # majority it sits in.
  ord <- order(match(plot_df$group, names(sort(table(plot_df$group),
                                                decreasing = TRUE))))
  plot_df <- plot_df[ord, , drop = FALSE]

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$x, y = .data$y, color = .data$group)
  ) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = alpha, shape = 16, stroke = 0),
      nrow(plot_df)
    ) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_color_manual(values = colors, drop = FALSE) +
    ggplot2::labs(
      title = title,
      subtitle = local({
        k <- length(unique(as.character(plot_df$group)))
        sprintf("%s in %d %s", .count_label(nrow(plot_df), .obs_unit(obj)),
                k, .plural("group", k))
      }),
      x = NULL, y = NULL,
      color = .pretty_label(group_by)
    ) +
    ggplot2::guides(color = .discrete_legend(n_lv)) +
    .theme_st_spatial()

  if (isTRUE(label)) {
    p <- .add_group_labels(p, plot_df, "x", "y", "group", size = label.size)
  }

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}


#' ST-style continuous spatial scatter plot using obj@meta.data$x/y
#'
#' @keywords internal
.plot_xy_continuous_st_style <- function(obj,
                                         value,
                                         title = NULL,
                                         pt.size = NULL,
                                         alpha = 0.95,
                                         color_label = NULL,
                                         save_path = NULL) {
  .validate_seurat(obj)
  .safe_require("ggplot2", ".plot_xy_continuous_st_style")

  if (!all(c("x", "y") %in% colnames(obj@meta.data))) {
    stop("x/y coordinates are missing from obj@meta.data.", call. = FALSE)
  }

  plot_df <- data.frame(
    x = obj@meta.data$x,
    y = obj@meta.data$y,
    value = value
  )

  if (is.null(color_label)) color_label <- "Value"
  if (is.null(title)) title <- color_label

  plot_df <- plot_df[!is.na(plot_df$value), , drop = FALSE]
  if (nrow(plot_df) == 0L) {
    stop("Every cell has a missing value; there is nothing to plot.",
         call. = FALSE)
  }

  leg_in <- max(1.1, .text_width_in(color_label, .spaomni_opt("base_size")) + 0.4)
  canvas <- .spatial_canvas(plot_df$x, plot_df$y, legend_in = leg_in)
  pt.size <- if (is.null(pt.size)) {
    .auto_pt_size_xy(plot_df$x, plot_df$y,
                     width_in = canvas[["width"]] - leg_in - 0.35, frac = 1)
  } else {
    .resolve_pt_size(pt.size, nrow(plot_df))
  }

  # High values on top: the signal is what the reader is looking for.
  plot_df <- plot_df[order(plot_df$value), , drop = FALSE]

  rng <- range(plot_df$value, na.rm = TRUE)
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$x, y = .data$y, color = .data$value)
  ) +
    .maybe_rasterise(
      ggplot2::geom_point(size = pt.size, alpha = alpha, shape = 16, stroke = 0),
      nrow(plot_df)
    ) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.01))

  if (rng[1] < 0 && rng[2] > 0) {
    # Straddles zero: centre the diverging ramp on zero.
    lim <- max(abs(rng))
    p <- p + scale_color_spaomni_c(limits = c(-lim, lim))
  } else {
    p <- p + ggplot2::scale_color_gradientn(colours = .insitu_ramp(),
                                            limits = rng)
  }

  p <- p +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("%s; range %.2f to %.2f",
                         .count_label(nrow(plot_df), .obs_unit(obj)),
                         rng[1], rng[2]),
      x = NULL, y = NULL, color = color_label) +
    ggplot2::guides(color = .colourbar()) +
    .theme_st_spatial()

  p <- .save_plot_if_requested(p, save_path, width = canvas[["width"]],
                               height = canvas[["height"]])
  p
}
