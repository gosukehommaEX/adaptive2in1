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

test_that("re-estimation and the weighted test are simulated as designed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(160, 200, 1050), cutpoint = 0.794,
                     final_test = "chw", chw_weight = 0.6,
                     ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                    n_switch = 270))
  sim <- simulate_2in1(des, nsim = 3000, seed = 6)
  e <- sim$expand
  expect_equal(sim$z_interim, sim$z_x)
  expect_equal(sim$n_final[e], ceiling(.n_star(des, sim$z_x[e]) - 1e-9))
  expect_true(all(sim$n_final[!e] == 200))
  k <- which(e)[1]
  a <- analyze_2in1(des, z_x = sim$z_x[k], z_final = sim$z_z[k],
                    n_final = sim$n_final[k])
  expect_equal(sim$stat_final[k], a$statistic)
  expect_identical(sim$reject[k], a$reject)
  oc <- oc_2in1(des)
  expect_lt(abs(mean(sim$reject) - oc$power),
            4 * sqrt(oc$power * (1 - oc$power) / 3000))
  expect_lt(abs(mean(sim$n_final) - oc$expected_n),
            4 * sd(sim$n_final) / sqrt(3000))
  des_l <- design_2in1(y = endpoint_continuous(delta = 0.25),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = 800))
  sim_l <- simulate_2in1(des_l, nsim = 3000, seed = 7)
  expect_equal(sim_l$z_interim, sim_l$z_x)
  expect_true(all(sim_l$n_final[sim_l$expand] >= 400))
  oc_l <- oc_2in1(des_l)
  expect_lt(abs(mean(sim_l$reject) - oc_l$power),
            4 * sqrt(oc_l$power * (1 - oc_l$power) / 3000))
})

test_that("unsupported re-estimation settings are rejected", {
  des_t <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                       cutpoint = 1, ssr = ssr_2in1("li2024", n_max = 800))
  expect_error(simulate_2in1(des_t, nsim = 10), "time-to-event")
  des_i <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = Inf))
  expect_error(simulate_2in1(des_i, nsim = 10), "finite")
  des_x <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       x = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 400), cutpoint = 1,
                       endpoint_corr = c(xy = 0.6),
                       ssr = ssr_2in1("li2024", n_max = 800, n_interim = 50))
  expect_error(simulate_2in1(des_x, nsim = 10), "n_interim >= n\\[1\\]")
})
