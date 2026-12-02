test_that("the path and the final test follow the design", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     alpha = c(0.05, 0.025))
  res3 <- analyze_2in1(des, z_x = 1.5, z_final = 2.0)
  expect_identical(res3$path, "phase3")
  expect_equal(res3$critical, qnorm(0.975))
  expect_true(res3$reject)
  expect_equal(res3$p_value, pnorm(2, lower.tail = FALSE))
  res2 <- analyze_2in1(des, z_x = 1.49, z_final = 1.7)
  expect_identical(res2$path, "phase2")
  expect_true(res2$reject)
  expect_true(is.na(analyze_2in1(des, z_x = 0)$reject))
})

test_that("invalid inputs are rejected", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(analyze_2in1(des, z_x = NA), "'z_x'")
  expect_error(analyze_2in1(des, z_x = 1, z_final = "a"), "'z_final'")
})

# Expected values of the weighted (CHW) statistics and of the re-estimated
# sample sizes were computed independently in Python (numpy, scipy) from
# Cui et al. (1999) and Li et al. (2024), equation (3).
test_that("the weighted test uses the statistic of the later patients", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw", chw_weight = 0.3)
  res3 <- analyze_2in1(des, z_x = 1.8, z_final = 2.4)
  expect_true(res3$weighted)
  expect_equal(res3$statistic, 2.5120386074687926, tolerance = 1e-12)
  expect_equal(res3$p_value, pnorm(res3$statistic, lower.tail = FALSE))
  expect_equal(res3$n_final, 600)
  res2 <- analyze_2in1(des, z_x = 1.0, z_final = 2.1)
  expect_equal(res2$statistic, 2.1958160398729296, tolerance = 1e-12)
  expect_equal(res2$n_final, 200)
  des5 <- design_2in1(y = endpoint_continuous(delta = 0.3),
                      n = c(100, 200, 600), cutpoint = 1.5,
                      final_test = "chw")
  res_n <- analyze_2in1(des5, z_x = 1.8, z_final = 2.4, n_final = 650)
  expect_equal(res_n$statistic, 2.5749664613817487, tolerance = 1e-12)
  expect_error(analyze_2in1(des5, z_x = 1.8, z_final = 2.4, n_final = 90),
               "larger than the interim")
  expect_error(analyze_2in1(des5, z_x = 1.8, n_final = -1), "'n_final'")
  std <- analyze_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                                  n = c(100, 200, 600), cutpoint = 1.5),
                      z_x = 1.8, z_final = 2.4)
  expect_false(std$weighted)
  expect_equal(std$statistic, 2.4)
})

test_that("the final sample size is re-estimated from the interim statistic", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 400), cutpoint = 1,
                     final_test = "chw", chw_weight = 0.25,
                     ssr = ssr_2in1("li2024", n_max = 800))
  res <- analyze_2in1(des, z_x = 1.2, z_final = 2.3)
  expect_equal(res$n_final, 664.8159077169048, tolerance = 1e-10)
  expect_equal(res$p_value, 0.010070094883575225, tolerance = 1e-9)
  expect_equal(analyze_2in1(des, z_x = 2)$n_final, 400)
  expect_equal(analyze_2in1(des, z_x = 0.5)$n_final, 200)
  des_d <- design_2in1(y = endpoint_tte(hr = 0.7), z = endpoint_tte(hr = 0.7),
                       x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
                       n = c(120, 118, 180), cutpoint = 2.206,
                       stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                       final_test = "chw",
                       ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
  expect_error(analyze_2in1(des_d, z_x = 2.5), "'z_interim'")
  expect_error(analyze_2in1(des_d, z_x = 2.5, z_interim = NA), "'z_interim'")
  res_d <- analyze_2in1(des_d, z_x = 2.5, z_final = 2.2, z_interim = 0.8)
  expect_equal(res_d$n_final, 330)
  expect_equal(res_d$statistic, 2.1398361262504686, tolerance = 1e-12)
  des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(160, 200, 1050), cutpoint = 0.794,
                       final_test = "chw", chw_weight = 0.6,
                       ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                      n_switch = 270))
  expect_equal(analyze_2in1(des_c, z_x = 1.5)$n_final, 1050)
  expect_equal(analyze_2in1(des_c, z_x = 3)$n_final, 200)
})
