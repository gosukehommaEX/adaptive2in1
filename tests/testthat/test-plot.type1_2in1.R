chen_design <- function(xz) {
  design_2in1(y = endpoint_continuous(delta = 0.3),
              x = endpoint_continuous(delta = 0.3),
              n = c(100, 200, 600), cutpoint = 1.5,
              stat_corr = c(xy = 0.5, xz = xz))
}

test_that("type I error curves are drawn and overlaid", {
  shift <- seq(-3, 3, by = 0.5)
  t1 <- type1_2in1(chen_design(0.2), shift = shift)
  t2 <- type1_2in1(chen_design(0.4), shift = shift)
  p <- plot(t1, t2, labels = c("a", "b"))
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  # Layers: levels, curves, maxima
  expect_equal(unique(b$data[[1]]$yintercept), 0.025)
  expect_equal(nrow(b$data[[2]]), 2L * length(shift))
  expect_equal(sort(b$data[[2]]$y), sort(c(t1$curve$type1, t2$curve$type1)))
  expect_equal(sort(b$data[[3]]$y),
               sort(c(max(t1$curve$type1), max(t2$curve$type1))))
  expect_identical(levels(p$data$group), c("a", "b"))
  expect_identical(p$theme$legend.position, "bottom")
  # One object: no legend
  expect_identical(plot(t1)$theme$legend.position, "none")
})

test_that("the exact type I error rate is drawn over the common probability", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                     n = c(18, 36, 60), cutpoint = 0.4,
                     cutpoint_scale = "effect")
  t1 <- type1_2in1(des, method = "exact", test = "fisher",
                   p_grid = seq(0, 1, by = 0.1))
  p <- plot(t1)
  expect_identical(p$labels$x, "Common response probability")
  pts <- ggplot2::ggplot_build(p)$data[[3]]
  expect_equal(pts$x, t1$p_at_max)
  expect_equal(pts$y, t1$max_type1)
})

test_that("invalid inputs give errors", {
  t1 <- type1_2in1(chen_design(0.2), shift = c(0, 1))
  same <- type1_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                                 n = c(100, 200, 600), cutpoint = 1.5))
  expect_error(plot(same), "no curve")
  expect_error(plot(t1, 1), "created by type1_2in1")
  expect_error(plot(t1, t1, labels = "a"), "'labels' must be")
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                     n = c(18, 36, 60), cutpoint = 0.4,
                     cutpoint_scale = "effect")
  ex <- type1_2in1(des, method = "exact", p_grid = c(0.2, 0.5))
  expect_error(plot(t1, ex), "same method")
})
