test_that("the benefit-cost ratio is drawn with its optimum", {
  sun <- function(p_trt, hr) {
    design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
                z = endpoint_tte(hr = hr), n = c(80, 240, 460),
                cutpoint = 0.1, cutpoint_scale = "effect",
                stat_corr = c(xy = sqrt(80 / 240), xz = 0))
  }
  b <- bcr_2in1(list(alternative = sun(0.5, 0.74), null = sun(0.3, 1)),
                prior = c(0.5, 0.5), cutpoint = seq(0, 0.2, by = 0.05))
  p <- plot(b)
  expect_s3_class(p, "ggplot")
  g <- ggplot2::ggplot_build(p)
  expect_equal(g$data[[1]]$xintercept, b$optimum$cutpoint)
  expect_equal(g$data[[2]]$y, b$results$bcr)
  expect_equal(g$data[[3]]$y, b$optimum$bcr)
})
