test_that("one decision statistic gives a curve", {
  R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z"),
                                    endpoint = "A",
                                    info = c(100, 200, 600)))
  d <- design_kin1(corr = R, paths = list(
    phase2 = path_kin1(region = list(X = c(-Inf, 1.5)),
                       tests = c(Y = qnorm(0.975))),
    phase3 = path_kin1(region = list(X = c(1.5, Inf)),
                       tests = c(Z = qnorm(0.975)))))
  t1 <- type1_2in1(d, shift = seq(-2, 2, by = 1))
  p <- plot(t1)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  expect_equal(b$data[[1]]$yintercept, max(t1$alpha_paths))
  expect_equal(b$data[[2]]$y, t1$curve$type1[order(t1$curve$X)])
  expect_equal(b$data[[3]]$y, max(t1$curve$type1))
  expect_identical(p$labels$x, "Mean of X")
})

test_that("two decision statistics give a heat map", {
  R <- corr_2in1(stats = data.frame(name = c("X1", "X2", "Y1", "Y2", "Y3"),
                                    endpoint = c("X", "X", "Y", "Y", "Y"),
                                    info = c(100, 200, 100, 200, 300)),
                 endpoint_corr = c(X.Y = 0.6))
  za <- qnorm(0.975)
  d <- design_kin1(corr = R, paths = list(
    stop1 = path_kin1(region = list(X1 = c(-Inf, 0)), tests = c(Y1 = za)),
    stop2 = path_kin1(region = list(X1 = c(0, Inf), X2 = c(-Inf, 0.5)),
                      tests = c(Y2 = za)),
    full = path_kin1(region = list(X1 = c(0, Inf), X2 = c(0.5, Inf)),
                     tests = c(Y3 = za))))
  t1 <- type1_2in1(d, shift = c(-2, 0, 2))
  p <- plot(t1)
  b <- ggplot2::ggplot_build(p)
  expect_equal(nrow(b$data[[1]]), 9L)
  expect_equal(sort(p$data$type1), sort(t1$curve$type1))
  # The type I error rate stays below the level: no contour
  expect_length(b$data, 2L)
  # A level inside the range gives a contour
  t1$alpha_paths[] <- mean(range(t1$curve$type1))
  expect_length(ggplot2::ggplot_build(plot(t1))$data, 3L)
  t1$curve <- NULL
  expect_error(plot(t1), "no curve")
})
