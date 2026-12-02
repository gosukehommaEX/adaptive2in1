test_that("the operating characteristics are printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_output(print(oc_2in1(des)), "0.6516")
  expect_output(print(oc_2in1(des, method = "simulation", nsim = 200,
                              seed = 1)), "Monte Carlo")
})

test_that("exact operating characteristics are printed with the test", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(14, 52, 126), cutpoint = 0.15,
                     cutpoint_scale = "effect")
  expect_output(print(oc_2in1(des, method = "exact", test = "fisher")),
                "exact, fisher test")
})
