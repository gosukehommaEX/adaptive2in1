test_that("the benefit-cost ratio is printed", {
  sun <- function(p_trt, hr) {
    design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
                z = endpoint_tte(hr = hr), n = c(80, 240, 460),
                cutpoint = 0.1, cutpoint_scale = "effect",
                stat_corr = c(xy = sqrt(80 / 240), xz = 0))
  }
  b <- bcr_2in1(list(alternative = sun(0.5, 0.74), null = sun(0.3, 1)),
                prior = c(0.5, 0.5), cutpoint = seq(0, 0.2, by = 0.05))
  expect_output(print(b), "2 scenarios, 5 cutpoints on the grid")
  expect_output(print(b), "Optimal cutpoint: 0.1094")
  expect_output(print(b), "Probability of expansion \\(null\\): 0.1428")
  expect_output(print(b), "negative Phase 3 result: 0.2343")
  out <- utils::capture.output(v <- withVisible(print(b)))
  expect_false(v[["visible"]])
})
