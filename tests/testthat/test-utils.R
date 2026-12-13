test_that("spaomni_colors returns correct number of colors", {
  cols <- spaomni_colors(5)
  expect_length(cols, 5)
  expect_true(all(grepl("^#", cols)))
})

test_that("spaomni_colors recycles when n > 40", {
  cols <- spaomni_colors(45)
  expect_length(cols, 45)
})

test_that("theme_spaomni returns ggplot theme", {
  th <- theme_spaomni()
  expect_s3_class(th, "theme")
})

test_that("theme_spaomni_spatial returns ggplot theme", {
  th <- theme_spaomni_spatial()
  expect_s3_class(th, "theme")
})

test_that("scale_color_spaomni returns ggproto", {
  sc <- scale_color_spaomni()
  expect_s3_class(sc, "Scale")
})

test_that("scale_fill_spaomni returns ggproto", {
  sc <- scale_fill_spaomni()
  expect_s3_class(sc, "Scale")
})

test_that("spaomni_gradient returns colors", {
  grad <- spaomni_gradient(n = 10)
  expect_length(grad, 10)
  expect_true(all(grepl("^#", grad)))
})
