test_that("the estimates are printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  e <- estimate_2in1(des, theta_x = 0.35, theta_final = 0.28)
  expect_output(print(e), "median_unbiased")
  expect_output(print(e), "phase3")
})
