#!/usr/bin/env Rscript
source("00_setup.R")

# Figure 5a: raw Point4 multiplexed image and interface inset.
suppressPackageStartupMessages({ library(tiff); library(png) })

indir  <- file.path(INPUT_DIR, "Point4")
outdir <- FIG_MAIN

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Image calibration
FOV_UM    <- 800
NPIX      <- 2048
UM_PER_PX <- FOV_UM / NPIX   # 0.390625
SCALE_UM  <- 100
ZOOM_SCALE_UM <- 50
ROI_SIDE_UM <- 180

load_ch <- function(name) {
  f <- file.path(indir, paste0(name, ".tif"))
  stopifnot(file.exists(f))
  as.matrix(readTIFF(f, as.is = TRUE))
}
norm_ch <- function(m, hi = 99.5, gamma = 0.65) {
  m <- as.numeric(m)
  qs <- quantile(m, probs = c(0, hi) / 100, names = FALSE, na.rm = TRUE)
  x <- pmin(pmax(m, qs[1]), qs[2])
  if (qs[2] > qs[1]) x <- (x - qs[1]) / (qs[2] - qs[1]) else x[] <- 0
  x ^ gamma
}
hex2rgb <- function(hex) {
  hex <- gsub("^#", "", hex)
  c(strtoi(substr(hex, 1, 2), 16L) / 255,
    strtoi(substr(hex, 3, 4), 16L) / 255,
    strtoi(substr(hex, 5, 6), 16L) / 255)
}
k1 <- function(v, k) {
  n <- length(v); pad <- k %/% 2L
  vp <- c(rep(v[1], pad), v, rep(v[n], pad))
  as.numeric(stats::filter(vp, rep(1 / k, k), sides = 2)[(pad + 1):(pad + n)])
}
box_smooth <- function(m, k = 41L) {
  out <- t(apply(m, 1, k1, k = k))
  apply(out, 2, k1, k = k)
}

channels <- c("dsDNA", "Beta catenin", "CD3", "CD68", "CD31")
labels   <- c("dsDNA", "Beta-catenin", "CD3", "CD68", "CD31")
colors   <- c("#1E4DFF", "#FFB000", "#00E5C0", "#FF2D95", "#39FF14")
his      <- c(99.5, 99.5, 99.5, 99.5, 99.0)
gammas   <- c(0.65, 0.60, 0.55, 0.55, 0.50)

mats <- lapply(channels, load_ch)
nr <- nrow(mats[[1]]); nc <- ncol(mats[[1]])
stopifnot(nr == NPIX, nc == NPIX)

norms <- vector("list", 5)
rgb <- array(0, dim = c(nr, nc, 3))
for (i in seq_along(channels)) {
  n <- norm_ch(mats[[i]], hi = his[i], gamma = gammas[i])
  dim(n) <- c(nr, nc)
  norms[[i]] <- n
  col <- hex2rgb(colors[i])
  for (k in 1:3) rgb[,,k] <- rgb[,,k] + n * col[k]
}
rgb <- pmin(rgb, 1)

# Tumour–immune interface ROI
iface <- box_smooth(norms[[2]], 41L) * box_smooth(pmax(norms[[3]], norms[[4]]), 41L)
margin <- 220L
iface[1:margin, ] <- 0; iface[(nr - margin + 1):nr, ] <- 0
iface[, 1:margin] <- 0; iface[, (nc - margin + 1):nc] <- 0

ROI_SIDE_PX <- round(ROI_SIDE_UM / UM_PER_PX)
ROI_HALF <- ROI_SIDE_PX %/% 2L
peak <- which(iface == max(iface), arr.ind = TRUE)[1, ]
cy <- as.integer(peak[1]); cx <- as.integer(peak[2])
y1 <- min(nr, max(ROI_SIDE_PX, cy + ROI_HALF))
x1 <- min(nc, max(ROI_SIDE_PX, cx + ROI_HALF))
y0 <- y1 - ROI_SIDE_PX + 1L
x0 <- x1 - ROI_SIDE_PX + 1L
message(sprintf("ROI y=%d:%d x=%d:%d (%.0f μm)", y0, y1, x0, x1,
                (y1 - y0 + 1) * UM_PER_PX))

draw_rect <- function(img, x0, x1, y0, y1, col = c(1, 1, 1), lwd = 5L) {
  for (w in seq_len(lwd) - 1L) {
    yy0 <- max(1L, y0 - w); yy1 <- min(nrow(img), y1 + w)
    xx0 <- max(1L, x0 - w); xx1 <- min(ncol(img), x1 + w)
    for (k in 1:3) {
      img[yy0, xx0:xx1, k] <- col[k]; img[yy1, xx0:xx1, k] <- col[k]
      img[yy0:yy1, xx0, k] <- col[k]; img[yy0:yy1, xx1, k] <- col[k]
    }
  }
  img
}
draw_scalebar <- function(img, um, um_per_px, x_right_margin = 48L,
                          y_bottom_margin = 56L, bar_h = 12L, col = c(1, 1, 1)) {
  bar_px <- as.integer(round(um / um_per_px))
  nr <- nrow(img); nc <- ncol(img)
  x1 <- nc - x_right_margin; x0 <- x1 - bar_px + 1L
  y1 <- nr - y_bottom_margin; y0 <- y1 - bar_h + 1L
  for (k in 1:3) {
    img[y0:y1, x0:x1, k] <- col[k]
    img[max(1L, y0 - 3L):min(nr, y1 + 3L), x0, k] <- col[k]
    img[max(1L, y0 - 3L):min(nr, y1 + 3L), x1, k] <- col[k]
  }
  attr(img, "bar") <- list(x0 = x0, x1 = x1, y0 = y0, y1 = y1, um = um)
  img
}
draw_legend_row <- function(labels, colors, cex = 0.8, col_text = "black") {
  n <- length(labels)
  left <- 0.02; right <- 0.98
  slot_w <- (right - left) / n
  for (i in seq_len(n)) {
    x0 <- left + (i - 1) * slot_w
    rect(x0 + 0.01, 0.28, x0 + 0.035, 0.72, col = colors[i], border = NA)
    text(x0 + 0.043, 0.5, labels[i], adj = c(0, 0.5), cex = cex, col = col_text)
  }
}

rgb_box <- draw_scalebar(draw_rect(rgb, x0, x1, y0, y1), SCALE_UM, UM_PER_PX)
rgb_plain <- draw_scalebar(rgb, SCALE_UM, UM_PER_PX)

crop <- rgb[y0:y1, x0:x1, , drop = FALSE]
up <- 3L
crop_up <- array(0, dim = c(nrow(crop) * up, ncol(crop) * up, 3))
for (k in 1:3) {
  crop_up[,,k] <- crop[,,k][rep(seq_len(nrow(crop)), each = up),
                             rep(seq_len(ncol(crop)), each = up)]
}
crop_up <- draw_scalebar(crop_up, ZOOM_SCALE_UM, UM_PER_PX / up,
                         x_right_margin = 36L, y_bottom_margin = 44L, bar_h = 10L)

render_fig <- function(file, width_in = 7.2, height_in = 4.25, res = 400) {
  if (grepl("\\.pdf$", file)) {
    grDevices::cairo_pdf(file, width = width_in, height = height_in)
  } else {
    png(file, width = width_in, height = height_in, units = "in", res = res,
        type = "cairo", bg = "white")
  }
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE),
         heights = c(1, 0.11), widths = c(1, 1))
  par(mar = c(0.12, 0.12, 0.5, 0.12), bg = "white")

  plot(c(0, 1), c(0, 1), type = "n", axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  rasterImage(rgb_box, 0, 0, 1, 1, interpolate = FALSE)
  bar <- attr(rgb_box, "bar")
  text((bar$x0 + bar$x1) / 2 / nc, 1 - (bar$y1 + 18) / nr,
       sprintf("%d \u00b5m", SCALE_UM), col = "white", cex = 0.7, font = 2,
       adj = c(0.5, 1))
  mtext("a", side = 3, line = 0.02, adj = 0.02, cex = 1.05, font = 2)

  plot(c(0, 1), c(0, 1), type = "n", axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  rasterImage(crop_up, 0, 0, 1, 1, interpolate = FALSE)
  bar2 <- attr(crop_up, "bar")
  text((bar2$x0 + bar2$x1) / 2 / ncol(crop_up),
       1 - (bar2$y1 + 16) / nrow(crop_up),
       sprintf("%d \u00b5m", ZOOM_SCALE_UM), col = "white", cex = 0.7, font = 2,
       adj = c(0.5, 1))
  mtext("b", side = 3, line = 0.02, adj = 0.02, cex = 1.05, font = 2)
  mtext("tumour–immune interface", side = 3, line = 0.02, adj = 0.98,
        cex = 0.55, col = "grey25")

  par(mar = c(0.15, 0.3, 0.1, 0.3))
  plot(c(0, 1), c(0, 1), type = "n", axes = FALSE, xlab = "", ylab = "")
  draw_legend_row(labels, colors, cex = 0.78, col_text = "black")
  text(0.99, 0.08,
       sprintf("Point4  |  %.3f \u00b5m/px  |  FOV %d\u00d7%d \u00b5m (Keren et al., Cell 2018)",
               UM_PER_PX, FOV_UM, FOV_UM),
       adj = c(1, 0.5), cex = 0.4, col = "grey40")
  dev.off()
}

out_png <- file.path(outdir, "a_mibi_overview_5ch.png")
out_pdf <- file.path(outdir, "a_mibi_overview_5ch.pdf")
render_fig(out_png)
render_fig(out_pdf)

write.csv(data.frame(
  sample = "Point4",
  source = "Keren et al., Cell 2018 STAR Methods",
  fov_um = FOV_UM, npix = NPIX, um_per_px = UM_PER_PX,
  overview_scalebar_um = SCALE_UM,
  overview_scalebar_px = round(SCALE_UM / UM_PER_PX),
  zoom_scalebar_um = ZOOM_SCALE_UM,
  roi_x0 = x0, roi_x1 = x1, roi_y0 = y0, roi_y1 = y1,
  roi_side_um = (y1 - y0 + 1) * UM_PER_PX,
  channels = paste(labels, collapse = ";"),
  colors = paste(colors, collapse = ";"),
  stringsAsFactors = FALSE
), file.path(outdir, "a_mibi_overview_calibration.csv"), row.names = FALSE)
