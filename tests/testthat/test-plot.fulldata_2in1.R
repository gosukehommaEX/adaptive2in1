bai_design <- function(delta) {
  design_2in1(y = endpoint_continuous(delta = delta),
              x = endpoint_continuous(delta = 0.3),
              n = c(90, 120, 200), cutpoint = 0.3,
              alpha = c(0.15, 0.05), endpoint_corr = c(xy = 0.6),
              cutpoint_scale = "effect")
}

test_that("the full data strategy and its ROC curve are drawn", {
  cuts <- c(0, 0.2, 0.4)
  alt <- fulldata_2in1(bai_design(0.4), n_final = 60, cutpoint = cuts,
                       nsim = 200, seed = 1)
  h0 <- fulldata_2in1(bai_design(0), n_final = 60, cutpoint = cuts,
                      nsim = 200, seed = 2)
  p <- plot(alt)
  expect_s3_class(p, "ggplot")
  expect_equal(p$data$value,
               c(alt$results$prob_expand, alt$results$power))
  roc <- plot(alt, null = h0)
  path <- ggplot2::ggplot_build(roc)$data[[2]]
  # From the largest cutpoint (fewest expansions) to the smallest
  expect_equal(path$x, rev(h0$results$prob_expand))
  expect_equal(path$y, rev(alt$results$prob_expand))
  expect_error(plot(alt, null = 1), "'null' must be")
  h1 <- fulldata_2in1(bai_design(0), n_final = 60, cutpoint = c(0, 0.2),
                      nsim = 50, seed = 2)
  expect_error(plot(alt, null = h1), "same cutpoints")
})
