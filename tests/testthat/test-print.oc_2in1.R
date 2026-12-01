test_that("the operating characteristics are printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_output(print(oc_2in1(des)), "0.6516")
  expect_output(print(oc_2in1(des, method = "simulation", nsim = 200,
                              seed = 1)), "Monte Carlo")
})
