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

# Expected values for method = "exact" were computed independently in Python
# by enumerating all numbers of responders, with the p-values of the
# unconditional tests from their definition (tied tables count as at least
# as extreme; Homma and Yoshida, 2026, Appendix A).
test_that("exact calculation for binary endpoints matches enumeration", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.5, p_ctl = 0.3),
                     n = c(10, 20, 45), cutpoint = 0.1,
                     cutpoint_scale = "effect", allocation = 0.6,
                     alpha = c(0.05, 0.025))
  expected <- list(
    wald = c(0.01436248103759767, 0.2402457442436408),
    chisq = c(0.01408151987060548, 0.21972614497380127),
    fisher = c(0.0007140680517578128, 0.14651564136104003),
    fisher_midp = c(0.006106329516601566, 0.20084248785094297),
    zpool = c(0.0033920154296875034, 0.20084248785095954),
    boschloo = c(0.0063174428344726615, 0.20084248785094297))
  for (tst in names(expected)) {
    oc <- oc_2in1(des, method = "exact", test = tst)
    expect_equal(oc[["prob_expand"]], 0.5985984375000001, tolerance = 1e-12)
    expect_equal(c(oc[["power_phase2"]], oc[["power_phase3"]]),
                 expected[[tst]], tolerance = 1e-12)
    expect_equal(oc[["power"]], sum(expected[[tst]]), tolerance = 1e-12)
    expect_equal(oc[["expected_n"]], 34.9649609375, tolerance = 1e-12)
    expect_identical(oc[["test"]], tst)
  }
})

test_that("exact calculation reproduces Homma and Yoshida (2026), Table 2", {
  # pi1 = 0.1, C = 0.15: Go probability 0.66, ESS 101.1, power of the
  # Boschloo test 0.869
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(14, 52, 126), cutpoint = 0.15,
                     cutpoint_scale = "effect")
  oc <- oc_2in1(des, method = "exact", test = "boschloo")
  expect_equal(round(oc[["prob_expand"]], 2), 0.66)
  expect_equal(round(oc[["expected_n"]], 1), 101.1)
  expect_equal(round(oc[["power"]], 3), 0.869)
})

test_that("tied statistics are as extreme as each other", {
  # Table 2 of Homma and Yoshida (2026), pi1 = 0.3, C = 0.30. In the Phase 2
  # analysis (38 per group) the tables (23, 14) and (24, 15) have the same
  # statistic and neither is significant.
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(38, 76, 126), cutpoint = 0.3,
                     cutpoint_scale = "effect")
  expect_equal(oc_2in1(des, method = "exact", test = "zpool")[["power"]],
               0.9313778629593084, tolerance = 1e-12)
  expect_equal(oc_2in1(des, method = "exact", test = "boschloo")[["power"]],
               0.9304650703187833, tolerance = 1e-12)
})

test_that("exact calculation checks the design", {
  des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(oc_2in1(des_c, method = "exact"), "same binary endpoint")
  des_odd <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.2),
                         n = c(15, 40, 100), cutpoint = 1)
  expect_error(oc_2in1(des_odd, method = "exact"), "whole numbers")
  des_b <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.2),
                       n = c(20, 40, 100), cutpoint = 1)
  expect_error(oc_2in1(des_b, theta = c(y = 0), method = "exact"), "theta")
  expect_error(oc_2in1(des_b, method = "exact", test = "logrank"),
               "should be one of")
})

# Expected values for the weighted (CHW) test and for sample size
# re-estimation were computed independently in Python by quadrature over the
# interim statistic (scipy.integrate.quad) with the formulas of Li et al.
# (2024, equations (3) and (7) to (9)), Cui et al. (2019) and Bai and Deng
# (2019, equation (3)).
li_design <- function(final_test = "standard") {
  design_2in1(y = endpoint_tte(hr = 0.7), z = endpoint_tte(hr = 0.7),
              x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
              n = c(120, 118, 180), cutpoint = 2.206,
              stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
              final_test = final_test,
              ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
}

test_that("rule li2024 matches independent values", {
  oc <- oc_2in1(li_design())
  expect_equal(oc$prob_expand, 0.4998579232051863, tolerance = 1e-9)
  expect_equal(oc$power_phase2, 0.12216894205575453, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.43569185119236753, tolerance = 1e-9)
  expect_equal(oc$expected_n, 177.18074378466596, tolerance = 1e-9)
  expect_equal(oc$expected_n_phase3, 236.39512997050744, tolerance = 1e-9)
  oc_w <- oc_2in1(li_design("chw"))
  expect_equal(oc_w$power_phase3, 0.4335600678227859, tolerance = 1e-9)
  expect_equal(oc_w$expected_n, oc$expected_n)
  des_s <- design_2in1(y = endpoint_continuous(delta = 0.25),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = 800))
  oc_s <- oc_2in1(des_s)
  expect_equal(oc_s$prob_expand, 0.5987063256829237, tolerance = 1e-9)
  expect_equal(oc_s$power_phase2, 0.055611412609688826, tolerance = 1e-9)
  expect_equal(oc_s$power_phase3, 0.5240785631361843, tolerance = 1e-9)
  expect_equal(oc_s$expected_n, 363.68609774302826, tolerance = 1e-9)
})

test_that("rule cui2019 matches independent values", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(160, 200, 1050), cutpoint = 0.7941494110820878,
                     final_test = "chw", chw_weight = 0.6,
                     ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                    n_switch = 270))
  oc <- oc_2in1(des)
  expect_equal(oc$prob_expand, 0.8650335699127194, tolerance = 1e-9)
  expect_equal(oc$power_phase2, 0.007021033969900937, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.803021921434347, tolerance = 1e-9)
  expect_equal(oc$expected_n, 435.2417700271152, tolerance = 1e-9)
  expect_equal(oc$expected_n_phase3, 471.9452495362125, tolerance = 1e-9)
  null <- oc_2in1(des, theta = c(x = 0, y = 0, z = 0))
  expect_equal(null$power, 0.025, tolerance = 1e-9)
  expect_equal(null$expected_n, 337.5248331019759, tolerance = 1e-9)
})

test_that("the weighted test without re-estimation matches Python", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw")
  oc <- oc_2in1(des)
  expect_equal(oc$power_phase2, 0.15910081264437406, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.4975179867073064, tolerance = 1e-9)
  expect_equal(oc$expected_n_phase3, 600)
  expect_error(oc_2in1(des, method = "exact"), "not available")
})
