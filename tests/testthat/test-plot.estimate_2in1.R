test_that("the estimates are drawn as a forest plot", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  e <- estimate_2in1(des, theta_x = 0.35, theta_final = 0.28)
  p <- plot(e)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  # Intervals for the four methods with one, points for all five
  expect_equal(sort(b$data[[2]]$xmin), sort(e$lower[!is.na(e$lower)]))
  expect_equal(sort(b$data[[3]]$x), sort(e$estimate))
  # The first method is at the top
  expect_identical(rev(levels(p$data$method)), e$method)
  expect_match(p$labels$subtitle, "Phase 3 path, 95%")
})
