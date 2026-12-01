# Expected values were computed independently in Python: the bivariate normal
# probabilities by one-dimensional quadrature (scipy.integrate.quad).
test_that("continuous endpoint matches independent values", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  oc <- oc_2in1(des)
  # Exact names (the $ operator would hide a partially matching name)
  expect_named(unclass(oc)[1:5], c("prob_expand", "power_phase2",
                                   "power_phase3", "power", "expected_n"))
  expect_equal(oc[["prob_expand"]], 0.5, tolerance = 1e-12)
  expect_equal(oc[["expected_n"]], 400)
  expect_equal(oc$power_phase2, 0.15910081264437403, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.4924593718141581, tolerance = 1e-9)
  expect_equal(oc$power, 0.6515601844585321, tolerance = 1e-9)
  expect_equal(oc$expected_n, 400)
  null <- oc_2in1(des, theta = c(x = 0, y = 0, z = 0))
  expect_equal(null$power, 0.017468626860872895, tolerance = 1e-9)
  expect_equal(null$expected_n, 226.72288050754324, tolerance = 1e-9)
})

test_that("binary and time-to-event endpoints match independent values", {
  des_b <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                       n = c(80, 160, 400), cutpoint = 0.1,
                       cutpoint_scale = "effect")
  oc_b <- oc_2in1(des_b)
  expect_equal(oc_b$prob_expand, 0.6856831540015584, tolerance = 1e-9)
  expect_equal(oc_b$power, 0.7077768849039507, tolerance = 1e-9)
  des_t <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                       cutpoint = 1, alpha = c(0.025, 0.0125))
  oc_t <- oc_2in1(des_t)
  expect_equal(oc_t$power_phase2, 0.06648690774314861, tolerance = 1e-9)
  expect_equal(oc_t$power_phase3, 0.686052963343816, tolerance = 1e-9)
  expect_equal(oc_t$expected_n, 333.78671160289394, tolerance = 1e-9)
})

test_that("simulation agrees with the normal approximation", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  sim <- oc_2in1(des, method = "simulation", nsim = 4000, seed = 1)
  expect_lt(abs(sim$power - 0.6515601844585321), 4 * sim$mc_se[["power"]])
  expect_lt(abs(sim$prob_expand - 0.5), 4 * sim$mc_se[["prob_expand"]])
  expect_error(oc_2in1(des, theta = c(y = 0), method = "simulation"),
               "theta")
})

test_that("invalid inputs are rejected", {
  expect_error(oc_2in1(1), "design_2in1")
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(oc_2in1(des, theta = c(a = 1)), "'theta'")
})
