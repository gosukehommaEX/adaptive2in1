test_that("the full data strategy is printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.4),
                     x = endpoint_continuous(delta = 0.3),
                     n = c(90, 120, 200), cutpoint = 0.3,
                     alpha = c(0.15, 0.05), endpoint_corr = c(xy = 0.6),
                     cutpoint_scale = "effect")
  fd <- fulldata_2in1(des, n_final = 60, cutpoint = c(0.28, 0.3),
                      nsim = 200, seed = 1)
  expect_output(print(fd), "Full data strategy \\(simulation, 200 trials\\)")
  expect_output(print(fd), "90 interim patients, 60 with the final endpoint")
  expect_output(print(fd), "prob_expand")
  out <- utils::capture.output(v <- withVisible(print(fd)))
  expect_false(v[["visible"]])
})
