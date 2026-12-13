# Tests for the v1.0.0 visualisation layer: palette, ordering, colour registry,
# themes, export devices and recorded canvas sizes. Pure plotting helpers only;
# no analysis function is exercised here.

test_that("palette keeps its interface and stays distinct", {
  expect_length(spaomni_palette, 40)
  expect_identical(spaomni_colors(5), spaomni_colors(12)[1:5])
  expect_false(any(duplicated(spaomni_colors(40))))
  expect_false(any(duplicated(spaomni_colors(90))))
  # first ten colours: minimum CIE-Lab distance stays >= 25
  lab <- grDevices::convertColor(t(grDevices::col2rgb(spaomni_colors(10))) / 255,
                                 from = "sRGB", to = "Lab")
  d <- as.matrix(stats::dist(lab)); diag(d) <- Inf
  expect_gte(min(d), 25)
  expect_identical(spaomni_colors("primary"), "#2166AC")
})

test_that("display order is natural and keeps neutral levels last", {
  ord <- SpaOmni:::.plot_level_order(c("Niche_10", "Niche_2", "Unknown", "Niche_1"))
  expect_identical(ord, c("Niche_1", "Niche_2", "Niche_10", "Unknown"))
  expect_identical(SpaOmni:::.plot_level_order(c("10", "2", "1")), c("1", "2", "10"))
  # a user-chosen factor order is respected
  f <- factor(c("b", "a", "c"), levels = c("c", "a", "b"))
  expect_identical(SpaOmni:::.display_levels(f), c("c", "a", "b"))
})

test_that("colour registry pins names and neutral levels are grey", {
  old <- spaomni_set_colors(c(Epithelial = "#C44E52"), append = FALSE)
  on.exit(options(SpaOmni.colors = old), add = TRUE)
  pal <- SpaOmni:::.palette_for_levels(c("CD4T", "Epithelial", "Unknown"))
  expect_identical(unname(pal["Epithelial"]), "#C44E52")
  expect_identical(unname(pal["Unknown"]), "#C8C8C8")
  expect_false(pal["CD4T"] == "#C44E52")
  expect_identical(spaomni_get_colors(), c(Epithelial = "#C44E52"))
  expect_error(spaomni_set_colors(c("#FF0000")), "named")
  spaomni_set_colors(NULL)
  expect_length(spaomni_get_colors(), 0)
})

test_that("discrete scales map colours by level name", {
  old <- spaomni_set_colors(c(Fibroblast = "#55A868"), append = FALSE)
  on.exit(options(SpaOmni.colors = old), add = TRUE)
  df <- data.frame(g = c("Fibroblast", "CD4T", "Other"), y = 1:3)
  p <- ggplot2::ggplot(df, ggplot2::aes(g, y, fill = g)) + ggplot2::geom_col() +
    scale_fill_spaomni()
  b <- ggplot2::ggplot_build(p)$data[[1]]
  fills <- stats::setNames(b$fill, levels(factor(df$g))[b$x])
  expect_identical(unname(fills["Fibroblast"]), "#55A868")
  expect_identical(unname(fills["Other"]), "#C8C8C8")
})

test_that("themes: frame, no forced aspect ratio, blank axis titles on maps", {
  th <- theme_spaomni()
  expect_s3_class(th, "theme")
  expect_s3_class(th$panel.border, "element_rect")
  expect_null(theme_spaomni_spatial()$aspect.ratio)
  expect_s3_class(theme_spaomni(border = FALSE)$panel.border, "element_blank")
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + theme_spaomni_spatial()
  g <- ggplot2::ggplotGrob(p)
  lab <- g$grobs[grepl("^(xlab|ylab)", g$layout$name)]
  expect_true(all(vapply(lab, inherits, logical(1), "zeroGrob")))
})

test_that("RdBu ramps: defaults use the 11-step ramp, explicit ends still work", {
  expect_length(spaomni_gradient(n = 11), 11)
  expect_identical(toupper(spaomni_gradient(n = 3)[c(1, 3)]), c("#2166AC", "#B2182B"))
  expect_identical(toupper(spaomni_gradient("#000000", "#FFFFFF", "#FF0000", n = 3)),
                   c("#000000", "#FFFFFF", "#FF0000"))
})

test_that("save helper records canvas, keeps visibility and writes all formats", {
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + theme_spaomni()
  vis <- withVisible(SpaOmni:::.save_plot_if_requested(p, NULL, width = 5, height = 4))
  expect_true(vis$visible)
  expect_equal(unname(attr(vis$value, "spaomni_size")), c(5, 4))

  td <- tempfile("spaomni_export_")
  old <- spaomni_style(export_formats = c("pdf", "svg"))
  on.exit(options(old), add = TRUE)
  SpaOmni:::.save_plot_if_requested(p, file.path(td, "fig.png"), width = 5, height = 4)
  expect_true(all(file.exists(file.path(td, c("fig.png", "fig.pdf", "fig.svg")))))
  dims <- dim(png::readPNG(file.path(td, "fig.png")))
  expect_equal(dims[2:1], c(5, 4) * 300)

  options(old)
  f <- spaomni_save(vis$value, file.path(td, "again"), formats = c("png", "tiff"))
  expect_true(all(file.exists(f)))
  expect_equal(dim(png::readPNG(f[1]))[2:1], c(5, 4) * 300)
})

test_that("base-graphics figures go through the same devices", {
  td <- tempfile("spaomni_base_")
  SpaOmni:::.spaomni_save_base_plot(function() graphics::plot(1:3),
                                    file.path(td, "base.pdf"), 4, 4)
  expect_true(file.exists(file.path(td, "base.pdf")))
})
