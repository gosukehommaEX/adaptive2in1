test_that("the scan is drawn", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                     n = c(18, 36, 60), cutpoint = 0.4,
                     cutpoint_scale = "effect")
  s <- scan_2in1(des, method = "exact", test = c("fisher", "boschloo"))
  p <- plot(s)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  # Lines of the four quantities and the level of the test size panel
  lines <- b$data[[1]]
  expect_equal(nrow(lines), 4L * nrow(s$results))
  expect_equal(b$data[[2]]$yintercept, 0.025)
  p2 <- plot(s, what = c("power", "type1"))
  expect_identical(levels(p2$data$panel), c("Power", "Test size"))
  expect_equal(sort(p2$data$value[p2$data$panel == "Power"]),
               sort(s$results$power))
  p3 <- plot(s, what = "power")
  expect_length(ggplot2::ggplot_build(p3)$data, 1L)
  expect_error(plot(s, what = "bias"), "'what' must be")
})

test_that("a normal scan is drawn without a legend", {
  s <- scan_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                             n = c(100, 200, 600), cutpoint = 1.5),
                 cutpoint = c(0, 1, 2))
  p <- plot(s, what = "type1")
  expect_identical(as.character(unique(p$data$panel)),
                   "Type I error rate")
  expect_identical(p$theme$legend.position, "none")
})
