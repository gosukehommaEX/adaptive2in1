test_that("simulated statistics have the design means and correlations", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3, sd = 2),
                     n = c(100, 200, 600), cutpoint = 1.5)
  sim <- simulate_2in1(des, nsim = 4000, seed = 2)
  expect_equal(nrow(sim), 4000)
  expect_lt(abs(mean(sim$z_y) - des$mean[["y"]]), 4 / sqrt(4000))
  expect_lt(abs(cor(sim$z_x, sim$z_y) - des$corr[["xy"]]), 0.05)
  expect_lt(abs(cor(sim$z_x, sim$z_z) - des$corr[["xz"]]), 0.05)
  expect_identical(sim$expand, sim$z_x >= des$cutpoint_z)
})

test_that("a different continuous interim endpoint is correlated as designed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.5, sd = 2),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     endpoint_corr = c(xy = 0.6))
  sim <- simulate_2in1(des, nsim = 4000, seed = 3)
  expect_lt(abs(cor(sim$z_x, sim$z_y) - des$corr[["xy"]]), 0.05)
  expect_lt(abs(mean(sim$theta_x) - 0.5), 4 * sqrt(1 / des$info[["x"]] /
                                                    4000))
})

test_that("binary and time-to-event simulations follow the design", {
  des_b <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                       n = c(80, 160, 400), cutpoint = 1)
  sim_b <- simulate_2in1(des_b, nsim = 3000, seed = 4)
  expect_lt(abs(mean(sim_b$theta_z) - 0.15), 0.01)
  des_t <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                       cutpoint = 1)
  sim_t <- simulate_2in1(des_t, nsim = 2000, seed = 5)
  expect_lt(abs(mean(sim_t$z_z) - des_t$mean[["z"]]), 4 / sqrt(2000))
  expect_lt(abs(cor(sim_t$z_x, sim_t$z_z) - des_t$corr[["xz"]]), 0.06)
})

test_that("unsupported settings are rejected", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600.5), cutpoint = 1.5)
  expect_error(simulate_2in1(des, nsim = 10), "integer")
  des2 <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                      x = endpoint_continuous(delta = 0.3),
                      n = c(100, 200, 600), cutpoint = 1.5,
                      endpoint_corr = c(xy = 0.5))
  expect_error(simulate_2in1(des2, nsim = 10), "continuous")
})
