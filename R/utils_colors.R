#' SpaOmni Color Palette and Theme System
#'
#' @description
#' Colour management and ggplot2 themes shared by every SpaOmni figure. The
#' visual language is deliberately quiet: low-saturation categorical colours, a
#' ColorBrewer RdBu diverging ramp for centred quantities (z-scores, log fold
#' changes, correlations), a grey-to-wine sequential ramp for one-sided
#' quantities (expression, scores), thin black panel frames, no background grid
#' and a single font-size hierarchy driven by \code{base_size}.
#'
#' Global defaults can be changed for a whole session with
#' \code{\link{spaomni_style}()}.
#'
#' @name utils_colors
#' @keywords internal
NULL

# -----------------------------------------------------------------------------
# Global style options
# -----------------------------------------------------------------------------

#' Read a SpaOmni style option with its documented default
#' @noRd
.spaomni_opt <- function(name) {
  defaults <- list(
    base_size      = 12,
    font_family    = "",
    dpi            = 300,
    export_formats = character(0),
    raster_threshold = 5e4
  )
  getOption(paste0("SpaOmni.", name), defaults[[name]])
}

#' Set SpaOmni Figure Style for the Session
#'
#' Sets the session-wide defaults read by every \code{plot_*} function: the base
#' font size of \code{theme_spaomni()} and its relatives, the font family, the
#' raster resolution of saved figures, and extra file formats written next to
#' each \code{save_path}.
#'
#' @param base_size Numeric. Base font size in points (default 12). Titles,
#'   axis text and legends are derived from it.
#' @param font_family Character. Font family ("" uses the device default, which
#'   is Helvetica/Arial on all supported devices).
#' @param dpi Numeric. Resolution for raster output (PNG/TIFF/JPEG). Default 300.
#' @param export_formats Character vector of extra formats written alongside
#'   every \code{save_path}, e.g. \code{c("pdf", "svg")}. \code{character(0)}
#'   (default) writes only the requested file.
#' @param raster_threshold Integer. Point layers with more points than this are
#'   rasterised inside vector (PDF/SVG) output when \pkg{ggrastr} is installed.
#' @param reset Logical. If \code{TRUE}, restore all defaults first.
#'
#' @return Invisibly, the previous values of the options that were changed.
#'
#' @examples
#' old <- spaomni_style(base_size = 11, export_formats = c("pdf", "svg"))
#' getOption("SpaOmni.base_size")
#' options(old)
#'
#' @export
spaomni_style <- function(base_size = NULL, font_family = NULL, dpi = NULL,
                          export_formats = NULL, raster_threshold = NULL,
                          reset = FALSE) {
  keys <- c("base_size", "font_family", "dpi", "export_formats",
            "raster_threshold")
  old <- stats::setNames(lapply(paste0("SpaOmni.", keys), getOption),
                         paste0("SpaOmni.", keys))
  if (isTRUE(reset)) {
    options(stats::setNames(rep(list(NULL), length(keys)),
                            paste0("SpaOmni.", keys)))
  }
  new <- list(base_size = base_size, font_family = font_family, dpi = dpi,
              export_formats = export_formats,
              raster_threshold = raster_threshold)
  new <- new[!vapply(new, is.null, logical(1))]
  if (!is.null(new$export_formats)) {
    new$export_formats <- tolower(sub("^\\.", "", new$export_formats))
  }
  if (length(new)) options(stats::setNames(new, paste0("SpaOmni.", names(new))))
  invisible(old)
}

# -----------------------------------------------------------------------------
# Discrete palette
# -----------------------------------------------------------------------------

#' Mix hex colours towards white (\code{to = 1}) or black (\code{to = 0})
#' @noRd
.mix_hex <- function(hex, amount, to = 1) {
  m <- grDevices::col2rgb(hex) / 255
  m <- m * (1 - amount) + to * amount
  toupper(grDevices::rgb(m[1, ], m[2, ], m[3, ]))
}

#' The ten base hues of the SpaOmni palette
#'
#' Muted, mid-lightness colours in the tradition of journal figure palettes.
#' Ordered so that the first colours are the most separated (minimum CIE-Lab
#' distance 25.6 over the first ten, the same as the previous saturated
#' palette, at two thirds of its chroma), and so that the first two are blue
#' and orange rather than red and green.
#' @noRd
.spaomni_base_hues <- c(
  "#4C72B0", # blue
  "#DD8452", # orange
  "#55A868", # green
  "#C44E52", # red
  "#9A6FB0", # purple
  "#8C6D4F", # brown
  "#E39AC5", # pink
  "#5FB3CE", # cyan
  "#C9B661", # khaki
  "#7F8C8D"  # slate grey
)

#' Build the 40-colour SpaOmni palette
#'
#' Four bands of ten: the base hues, their tints, their shades, and ten
#' intermediate hues. A level keeps its colour whatever the total number of
#' levels, because colours are assigned by position in this fixed list.
#' @noRd
.build_spaomni_palette <- function() {
  base   <- .spaomni_base_hues
  tints  <- .mix_hex(base, 0.48, to = 1)
  shades <- .mix_hex(base, 0.36, to = 0)
  inter  <- c("#2F8C88", "#A0A043", "#A34A72", "#5B6FB5", "#E8A07F",
              "#E0B33E", "#B9A3DA", "#7DBF92", "#6E5A99", "#B8633B")
  toupper(c(base, tints, shades, inter))
}

#' Build a muted discrete palette on an HCL grid (used beyond 40 levels)
#'
#' \code{n_hues} hues evenly spaced around the colour wheel, crossed with four
#' lightness/chroma bands. Chroma is kept moderate so that very large palettes
#' still match the quiet look of the curated colours.
#'
#' @param n_hues Integer. Number of hues per band.
#' @return Character vector of \code{4 * n_hues} hex codes.
#' @noRd
.hcl_grid_palette <- function(n_hues) {
  hues <- seq(15, 375, length.out = n_hues + 1L)[seq_len(n_hues)]
  bands <- list(c(L = 60, C = 48), c(L = 42, C = 38),
                c(L = 76, C = 34), c(L = 86, C = 22))
  step <- if (n_hues %% 7L == 0L) 5L else 7L
  order_in_band <- ((seq_len(n_hues) - 1L) * step) %% n_hues + 1L
  out <- unlist(lapply(bands, function(b) {
    grDevices::hcl(h = hues[order_in_band], c = b[["C"]], l = b[["L"]],
                   fixup = TRUE)
  }), use.names = FALSE)
  toupper(out)
}

#' SpaOmni Default Color Palette
#'
#' A 40-colour, low-saturation categorical palette for cell types, clusters,
#' domains and niches. The first ten colours are muted base hues (minimum
#' pairwise CIE-Lab distance 25.6); colours 11-20 are their tints, 21-30 their
#' shades, and 31-40 ten intermediate hues. Colours are assigned by position,
#' so a given level keeps its colour across figures.
#'
#' @return Character vector of 40 hex color codes
#'
#' @examples
#' head(spaomni_palette)
#'
#' @export
spaomni_palette <- .build_spaomni_palette()

#' Colour used for missing / "Unknown" / "Other" categories
#' @noRd
.spaomni_na_colour <- "#C8C8C8"

#' Level names that should be drawn in neutral grey rather than a palette hue
#' @noRd
.is_neutral_level <- function(x) {
  grepl("^(unknown|unassigned|other|others|undefined|na|none|not assigned|ambiguous|low quality)$",
        trimws(as.character(x)), ignore.case = TRUE)
}

#' Order category levels for display (natural sort, neutral levels last)
#'
#' Plot-only counterpart of \code{.sort_cluster_levels()} (which analysis
#' functions rely on and is left unchanged): "Niche_2" sorts before
#' "Niche_10", purely numeric labels sort numerically, and "Unknown"/"Other"
#' go to the end of legends and axes.
#' @noRd
.plot_level_order <- function(x) {
  lv <- unique(as.character(x))
  lv <- lv[!is.na(lv)]
  if (!length(lv)) return(character(0))
  nums <- suppressWarnings(as.numeric(lv))
  if (all(!is.na(nums))) return(lv[order(nums)])
  pad <- function(s) {
    m <- gregexpr("[0-9]+", s)
    regmatches(s, m) <- lapply(regmatches(s, m), function(d) {
      formatC(d, width = 15, flag = "0")
    })
    s
  }
  key <- ifelse(!is.na(nums), sprintf("%030.6f", nums), tolower(pad(lv)))
  neutral <- .is_neutral_level(lv)
  lv[order(neutral, is.na(nums), key, method = "radix")]
}

#' Display order of a grouping vector
#'
#' Factors keep their level order -- unless that order is exactly the
#' lexicographic default SpaOmni's analysis functions write
#' ("Niche_1", "Niche_10", "Niche_2", ...), in which case the natural order is
#' shown instead. Character vectors are naturally sorted.
#' @noRd
.display_levels <- function(x) {
  if (is.factor(x)) {
    lv <- levels(x)
    lv <- lv[lv %in% as.character(x)]
    if (identical(lv, .sort_cluster_levels(lv))) lv <- .plot_level_order(lv)
    return(lv)
  }
  .plot_level_order(x)
}

#' Get n Colors from SpaOmni Palette
#'
#' Returns \code{n} visually distinct colors. For \code{n <= 40} the default
#' palette is used verbatim (so a given cluster keeps its colour whatever the
#' total count). For \code{n > 40} a muted HCL grid with more hues is used
#' rather than recycling, which would give two clusters the same colour.
#'
#' @param n Integer number of colors to return, or a character vector of
#'   single-purpose colour names: \code{"primary"}, \code{"secondary"},
#'   \code{"accent"}, \code{"neutral"}, \code{"highlight"}.
#'
#' @return Character vector of hex color codes
#'
#' @examples
#' spaomni_colors(5)
#' spaomni_colors(60)  # grid extended to more hues, still all distinct
#' spaomni_colors("accent")
#'
#' @export
spaomni_colors <- function(n) {
  if (is.character(n)) {
    named <- c(primary   = "#2166AC",
               secondary = "#B2182B",
               accent    = "#DD8452",
               neutral   = "#8C8C8C",
               highlight = "#8E1B2A")
    key <- tolower(n)
    unknown <- setdiff(key, names(named))
    if (length(unknown)) {
      stop("Unknown colour name(s): ", paste(unknown, collapse = ", "),
           ". Available: ", paste(names(named), collapse = ", "), ".",
           call. = FALSE)
    }
    return(unname(named[key]))
  }
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 1) {
    stop("n must be a positive integer", call. = FALSE)
  }
  n <- as.integer(n)

  if (n <= length(spaomni_palette)) {
    return(spaomni_palette[seq_len(n)])
  }

  out <- .hcl_grid_palette(ceiling(n / 4))[seq_len(n)]
  dup <- duplicated(out)
  if (any(dup)) {
    out[dup] <- grDevices::hcl(seq(0, 360, length.out = sum(dup) + 1)[-1],
                               c = 40, l = 65)
  }
  out
}

#' Assign palette colours to a set of levels, keeping neutral levels grey
#'
#' Levels registered with \code{spaomni_set_colors()} keep their registered
#' colour; "Unknown", "Other" and friends get the neutral grey; every other
#' level gets the next unused palette colour in order. Without a registry this
#' is exactly the positional assignment of earlier versions, minus the grey
#' levels -- so adding an "Unknown" class does not shift the real cell types.
#' @noRd
.palette_for_levels <- function(lv) {
  lv <- as.character(lv)
  out <- stats::setNames(rep(NA_character_, length(lv)), lv)
  reg <- getOption("SpaOmni.colors")
  if (length(reg) && !is.null(names(reg))) {
    hit <- lv %in% names(reg)
    out[hit] <- unname(reg[lv[hit]])
  }
  neutral <- is.na(out) & .is_neutral_level(lv)
  out[neutral] <- .spaomni_na_colour
  rest <- is.na(out)
  if (any(rest)) {
    used <- unique(toupper(out[!is.na(out)]))
    pool <- spaomni_colors(sum(rest) + length(used))
    pool <- pool[!toupper(pool) %in% used]
    out[rest] <- pool[seq_len(sum(rest))]
  }
  out
}

#' Register Fixed Colours for Named Categories
#'
#' Colours are otherwise assigned by position among the levels a figure
#' happens to contain, so a cell type present in one object but not another
#' (ST has 16 cell types, the SP panel resolves 10) would shift every colour
#' after it. Registering a named vector pins each name to one colour in every
#' SpaOmni figure of the session -- ST, SP and multi-omics alike. Levels not in
#' the registry still get palette colours, chosen so they do not repeat a
#' registered one.
#'
#' @param colors Named character vector of colours (names are category
#'   labels), e.g. the output of \code{\link{make_shared_spaomni_palette}()}.
#'   \code{NULL} clears the registry.
#' @param append Logical. Add to (and override within) the current registry
#'   instead of replacing it. Default \code{TRUE}.
#'
#' @return Invisibly, the previous registry.
#'
#' @examples
#' old <- spaomni_set_colors(c(Epithelial = "#C44E52", Fibroblast = "#8C6D4F"))
#' spaomni_get_colors()
#' spaomni_set_colors(NULL)
#'
#' @export
spaomni_set_colors <- function(colors, append = TRUE) {
  old <- getOption("SpaOmni.colors")
  if (is.null(colors)) {
    options(SpaOmni.colors = NULL)
    return(invisible(old))
  }
  if (is.null(names(colors)) || any(!nzchar(names(colors)))) {
    stop("`colors` must be a named character vector.", call. = FALSE)
  }
  ok <- vapply(colors, function(cl) {
    !inherits(try(grDevices::col2rgb(cl), silent = TRUE), "try-error")
  }, logical(1))
  if (!all(ok)) {
    stop("Invalid colour(s): ", paste(colors[!ok], collapse = ", "), call. = FALSE)
  }
  new <- if (isTRUE(append) && length(old)) {
    c(old[setdiff(names(old), names(colors))], colors)
  } else {
    colors
  }
  options(SpaOmni.colors = new)
  invisible(old)
}

#' @rdname spaomni_set_colors
#' @export
spaomni_get_colors <- function() {
  getOption("SpaOmni.colors", stats::setNames(character(0), character(0)))
}

#' Stable colour assignment for a grouping variable
#'
#' Keys the palette on the sorted level names rather than on whatever order a
#' particular figure happens to plot them in, so the same cell type has the
#' same colour in every panel.
#'
#' @param x A factor or character vector of group labels.
#' @return Named character vector of hex codes, one per level.
#' @keywords internal
#' @noRd
.group_colors <- function(x) {
  lv <- .display_levels(x)
  lv <- lv[!is.na(lv)]
  .palette_for_levels(lv)
}

#' SpaOmni Discrete Palette Function
#'
#' Returns a function that generates a discrete color palette from SpaOmni colors.
#' Compatible with ggplot2 scale functions.
#'
#' @return Function that takes an integer n and returns n colors from the palette
#'
#' @examples
#' pal <- spaomni_pal()
#' pal(5)
#'
#' @export
spaomni_pal <- function() {
  function(n) {
    spaomni_colors(n)
  }
}

#' Discrete SpaOmni scale that maps colours by level name
#'
#' A plain \code{discrete_scale()} palette only receives the number of levels,
#' so it cannot honour \code{spaomni_set_colors()} or keep "Unknown" grey.
#' Overriding \code{map()} gives the scale the level names (its limits).
#' @noRd
.spaomni_discrete_scale <- function(aesthetics, ...) {
  args <- list(...)
  if (is.null(args$na.value)) args$na.value <- .spaomni_na_colour
  sc <- do.call(ggplot2::discrete_scale,
                c(list(aesthetics = aesthetics, palette = spaomni_pal()), args))
  ggplot2::ggproto(NULL, sc,
    map = function(self, x, limits = self$get_limits()) {
      limits <- limits[!is.na(limits)]
      if (!length(limits)) return(rep(self$na.value, length(x)))
      pal <- .palette_for_levels(limits)
      out <- unname(pal[match(as.character(x), names(pal))])
      out[is.na(out)] <- self$na.value
      out
    })
}

#' SpaOmni Discrete Color Scale for ggplot2
#'
#' Adds a discrete color scale using the SpaOmni palette to a ggplot2 object.
#'
#' @param ... Arguments passed to [ggplot2::discrete_scale]
#'
#' @return A ggplot2 scale layer
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' ggplot(mtcars, aes(x = wt, y = mpg, color = factor(cyl))) +
#'   geom_point() +
#'   scale_color_spaomni()
#' }
#'
#' @export
scale_color_spaomni <- function(...) {
  .safe_require("ggplot2", "scale_color_spaomni")
  .spaomni_discrete_scale("colour", ...)
}

#' SpaOmni Discrete Fill Scale for ggplot2
#'
#' Adds a discrete fill scale using the SpaOmni palette to a ggplot2 object.
#'
#' @param ... Arguments passed to [ggplot2::discrete_scale]
#'
#' @return A ggplot2 scale layer
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' ggplot(mtcars, aes(x = factor(cyl), fill = factor(am))) +
#'   geom_bar() +
#'   scale_fill_spaomni()
#' }
#'
#' @export
scale_fill_spaomni <- function(...) {
  .safe_require("ggplot2", "scale_fill_spaomni")
  .spaomni_discrete_scale("fill", ...)
}

# -----------------------------------------------------------------------------
# Continuous ramps
# -----------------------------------------------------------------------------

#' ColorBrewer RdBu, blue (low) to red (high), 11 classes
#' @noRd
.div_ramp_colours <- c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#EAF1F5",
                       "#F7F7F7", "#F9EAE3", "#FDDBC7", "#F4A582", "#D6604D",
                       "#B2182B")

#' Diverging ramp (n colours)
#' @noRd
.div_ramp <- function(n = 256L) grDevices::colorRampPalette(.div_ramp_colours)(n)

#' SpaOmni Continuous Gradient Palette
#'
#' Creates a continuous color gradient palette for use with ggplot2.
#' Useful for visualizing continuous variables in spatial plots.
#'
#' @param low Character. Hex color for low values. Default: "#2166AC"
#' @param mid Character. Hex color for mid values. Default: "#F7F7F7"
#' @param high Character. Hex color for high values. Default: "#B2182B"
#' @param n Integer or NULL. If given, the gradient is evaluated at \code{n} equally spaced points and returned as a colour vector; if \code{NULL} (default), a palette function is returned.
#'
#' @return A function compatible with ggplot2 gradient scales
#'
#' @examples
#' pal_func <- spaomni_gradient()
#' pal_func(c(0, 0.5, 1))
#'
#' @export
spaomni_gradient <- function(low = "#2166AC",
                             mid = "#F7F7F7",
                             high = "#B2182B",
                             n = NULL) {
  # With the default end points use the full 11-step RdBu ramp: interpolating
  # three colours in RGB space gives muddy, greyish intermediate tones.
  default_ends <- missing(low) && missing(mid) && missing(high)
  ramp <- if (default_ends) .div_ramp_colours else c(low, mid, high)
  ramp_fun <- grDevices::colorRamp(ramp, space = "Lab")

  pal_fun <- function(x) {
    if (length(x) == 0) {
      return(character(0))
    }
    if (all(is.na(x))) {
      return(rep(NA_character_, length(x)))
    }
    x_min <- min(x, na.rm = TRUE)
    x_max <- max(x, na.rm = TRUE)
    if (isTRUE(all.equal(x_min, x_max))) {
      x_norm <- rep(0.5, length(x))
    } else {
      x_norm <- (x - x_min) / (x_max - x_min)
    }
    x_norm <- pmin(pmax(x_norm, 0), 1)
    out <- rep(NA_character_, length(x))
    ok <- !is.na(x_norm)
    if (any(ok)) {
      rgbm <- ramp_fun(x_norm[ok])
      out[ok] <- grDevices::rgb(rgbm[, 1], rgbm[, 2], rgbm[, 3],
                                maxColorValue = 255)
      # Exact end colours (Lab round-trips can be off by one unit).
      out[ok & x_norm == 0] <- ramp[1]
      out[ok & x_norm == 1] <- ramp[length(ramp)]
    }
    out
  }

  if (is.null(n)) {
    return(pal_fun)
  }
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n <= 0) {
    stop("n must be a positive integer.", call. = FALSE)
  }
  pal_fun(seq(0, 1, length.out = as.integer(n)))
}

#' SpaOmni Continuous Color Scale for ggplot2
#'
#' Adds a diverging continuous color scale (ColorBrewer RdBu by default) to a
#' ggplot2 object.
#'
#' @param low Character. Hex color for low values. Default: "#2166AC"
#' @param mid Character. Hex color for mid values. Default: "#F7F7F7"
#' @param high Character. Hex color for high values. Default: "#B2182B"
#' @param ... Arguments passed to [ggplot2::scale_color_gradientn]
#'
#' @return A ggplot2 scale layer
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' ggplot(mtcars, aes(x = wt, y = mpg, color = hp)) +
#'   geom_point() +
#'   scale_color_spaomni_c()
#' }
#'
#' @export
scale_color_spaomni_c <- function(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", ...) {
  .safe_require("ggplot2", "scale_color_spaomni_c")
  cols <- if (missing(low) && missing(mid) && missing(high)) {
    .div_ramp_colours
  } else {
    c(low, mid, high)
  }
  args <- list(...)
  if (is.null(args$na.value)) args$na.value <- "grey85"
  do.call(ggplot2::scale_color_gradientn, c(list(colours = cols), args))
}

#' SpaOmni Continuous Fill Scale for ggplot2
#'
#' Adds a diverging continuous fill scale (ColorBrewer RdBu by default) to a
#' ggplot2 object.
#'
#' @param low Character. Hex color for low values. Default: "#2166AC"
#' @param mid Character. Hex color for mid values. Default: "#F7F7F7"
#' @param high Character. Hex color for high values. Default: "#B2182B"
#' @param ... Arguments passed to [ggplot2::scale_fill_gradientn]
#'
#' @return A ggplot2 scale layer
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' data <- expand.grid(x = 1:10, y = 1:10)
#' data$z <- data$x + data$y
#' ggplot(data, aes(x = x, y = y, fill = z)) +
#'   geom_tile() +
#'   scale_fill_spaomni_c()
#' }
#'
#' @export
scale_fill_spaomni_c <- function(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", ...) {
  .safe_require("ggplot2", "scale_fill_spaomni_c")
  cols <- if (missing(low) && missing(mid) && missing(high)) {
    .div_ramp_colours
  } else {
    c(low, mid, high)
  }
  args <- list(...)
  if (is.null(args$na.value)) args$na.value <- "grey85"
  do.call(ggplot2::scale_fill_gradientn, c(list(colours = cols), args))
}

# -----------------------------------------------------------------------------
# Themes
# -----------------------------------------------------------------------------

#' Publication-Quality SpaOmni Theme for ggplot2
#'
#' The house theme of every SpaOmni figure: white background, a thin black
#' panel frame (as in the SpaOmni manuscript figures), no background grid,
#' black axis text and one font-size hierarchy derived from \code{base_size}
#' (title +1 pt bold, subtitle -1 pt grey, axis titles = base, axis/legend
#' text -1.5 pt).
#'
#' @param base_size Numeric. Base font size in points. Defaults to
#'   \code{getOption("SpaOmni.base_size", 12)}; see \code{\link{spaomni_style}}.
#' @param base_family Character. Base font family. Defaults to
#'   \code{getOption("SpaOmni.font_family", "")}.
#' @param border Logical. Draw a full panel frame (default) instead of an
#'   L-shaped pair of axis lines.
#' @param grid Logical. Draw light major grid lines. Default \code{FALSE}.
#' @param legend_position Character. Legend position. Default \code{"right"}.
#'
#' @return A ggplot2 theme object
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' ggplot(mtcars, aes(x = wt, y = mpg)) +
#'   geom_point() +
#'   theme_spaomni()
#' }
#'
#' @export
theme_spaomni <- function(base_size = NULL, base_family = NULL,
                          border = TRUE, grid = FALSE,
                          legend_position = "right") {
  .safe_require("ggplot2", "theme_spaomni")
  if (is.null(base_size)) base_size <- .spaomni_opt("base_size")
  if (is.null(base_family)) base_family <- .spaomni_opt("font_family")
  small <- base_size - 1.5
  line_w <- 0.45

  th <- ggplot2::theme_classic(base_size = base_size,
                               base_family = base_family) +
    ggplot2::theme(
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),

      axis.line  = ggplot2::element_line(colour = "black", linewidth = line_w),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = line_w),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.title = ggplot2::element_text(size = base_size, colour = "black"),
      # inherit.blank = TRUE: blanking axis.title / axis.text later (maps,
      # embeddings) must also blank these per-axis children.
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 4),
                                           inherit.blank = TRUE),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 4),
                                           angle = 90, inherit.blank = TRUE),
      axis.text  = ggplot2::element_text(size = small, colour = "black"),

      plot.title = ggplot2::element_text(size = base_size + 1, face = "bold",
                                         hjust = 0, colour = "black",
                                         margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1, hjust = 0,
                                            colour = "grey30", lineheight = 1.05,
                                            margin = ggplot2::margin(b = 6)),
      plot.caption = ggplot2::element_text(size = base_size - 2,
                                           colour = "grey40", hjust = 1),
      plot.title.position = "plot",
      plot.caption.position = "plot",

      legend.position = legend_position,
      legend.title = ggplot2::element_text(size = base_size - 0.5,
                                           colour = "black"),
      legend.text  = ggplot2::element_text(size = small, colour = "black"),
      legend.background = ggplot2::element_blank(),
      legend.box.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.key.size = grid::unit(base_size * 1.05, "pt"),
      legend.spacing.y = grid::unit(2, "pt"),
      legend.margin = ggplot2::margin(0, 0, 0, 4),
      legend.box.spacing = grid::unit(6, "pt"),

      strip.background = ggplot2::element_rect(fill = "grey94", colour = "black",
                                               linewidth = line_w),
      strip.text = ggplot2::element_text(size = base_size - 1, colour = "black",
                                         margin = ggplot2::margin(3, 3, 3, 3)),
      panel.spacing = grid::unit(6, "pt"),

      plot.margin = ggplot2::margin(8, 10, 8, 8)
    )

  if (isTRUE(border)) {
    th <- th + ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = "black", fill = NA,
                                           linewidth = line_w),
      axis.line = ggplot2::element_blank()
    )
  }
  if (isTRUE(grid)) {
    th <- th + ggplot2::theme(
      panel.grid.major = ggplot2::element_line(colour = "grey92",
                                               linewidth = 0.3)
    )
  }
  th
}

#' Spatial Theme for SpaOmni ggplot2 Visualizations
#'
#' The tissue-map variant of \code{theme_spaomni()}: no axes or ticks, a thin
#' grey frame around the section and the same title/legend typography. It does
#' \emph{not} force an aspect ratio -- combine it with \code{coord_equal()} so
#' that the section keeps its true shape (a theme-level \code{aspect.ratio}
#' overrides \code{coord_equal()} and stretches non-square sections).
#'
#' @param base_size Numeric. Base font size in points. Defaults to
#'   \code{getOption("SpaOmni.base_size", 12)}.
#' @param frame Logical. Draw a thin frame around the panel. Default \code{TRUE}.
#'
#' @return A ggplot2 theme object
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' ggplot(spatial_data, aes(x = x, y = y, color = cell_type)) +
#'   geom_point() +
#'   coord_equal() +
#'   theme_spaomni_spatial()
#' }
#'
#' @export
theme_spaomni_spatial <- function(base_size = NULL, frame = TRUE) {
  .safe_require("ggplot2", "theme_spaomni_spatial")

  theme_spaomni(base_size = base_size) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.ticks.length = grid::unit(0, "pt"),
      axis.line = ggplot2::element_blank(),
      panel.border = if (isTRUE(frame)) {
        ggplot2::element_rect(colour = "grey35", fill = NA, linewidth = 0.4)
      } else {
        ggplot2::element_blank()
      }
    )
}

#' White Background Theme Add-on
#'
#' A small ggplot2 theme add-on that forces white \code{plot.background} and
#' \code{panel.background}. Use this after \code{theme_void()},
#' \code{theme_classic()}, \code{theme_minimal()} or \code{theme_bw()} to
#' guarantee a solid white background instead of the ggplot2 default
#' transparent background.
#'
#' @return A ggplot2 theme object overriding background fill to white.
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) + geom_point() +
#'   theme_void() + theme_white_bg()
#' }
#'
#' @export
theme_white_bg <- function() {
  .safe_require("ggplot2", "theme_white_bg")
  ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = "white", color = NA),
    panel.background = ggplot2::element_rect(fill = "white", color = NA)
  )
}

#' Interpolate Between Two Hex Colors
#'
#' Helper function to linearly interpolate between two colors in RGB space.
#'
#' @param color1 Character. Starting hex color
#' @param color2 Character. Ending hex color
#' @param t Numeric. Interpolation parameter (0 to 1)
#'
#' @return Character. Interpolated hex color
#'
#' @keywords internal
.interpolate_color <- function(color1, color2, t) {
  rgb1 <- grDevices::col2rgb(color1) / 255
  rgb2 <- grDevices::col2rgb(color2) / 255
  rgb_interp <- rgb1 + (rgb2 - rgb1) * t
  grDevices::rgb(rgb_interp[1], rgb_interp[2], rgb_interp[3])
}
