# Expected values were computed independently in Python (numpy).
test_that("information, means and correlations of a nested design", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_equal(unname(des$info), c(25, 50, 150))
  expect_equal(unname(des$mean), 0.3 * sqrt(c(25, 50, 150)))
  expect_equal(unname(des$corr), sqrt(c(100 / 200, 100 / 600)))
  expect_equal(des$cutpoint_effect, 0.3)
  expect_equal(des$crit, rep(qnorm(0.975), 2))
})

test_that("binary information and a cutpoint on the effect scale", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                     n = c(80, 160, 400), cutpoint = 0.1,
                     cutpoint_scale = "effect")
  expect_equal(unname(des$info),
               c(93.56725146, 187.13450292, 467.83625731), tolerance = 1e-9)
  expect_equal(des$cutpoint_z, 0.967301666813349, tolerance = 1e-12)
})

test_that("a different interim endpoint uses the patient-level correlation", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.5, sd = 2),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     endpoint_corr = c(xy = 0.6))
  expect_equal(unname(des$corr), 0.6 * sqrt(c(0.5, 1 / 6)))
  expect_equal(des$info[["x"]], 100 * 0.25 / 4)
})

test_that("time-to-event endpoints need the statistic correlation", {
  expect_error(design_2in1(y = endpoint_tte(hr = 0.7),
                           x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                           n = c(100, 200, 400), cutpoint = 1.5),
               "stat_corr")
  des <- design_2in1(y = endpoint_tte(hr = 0.7),
                     x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                     n = c(100, 200, 400), cutpoint = 1.5,
                     stat_corr = c(xy = 0.4, xz = 0.3))
  expect_equal(unname(des$corr), c(0.4, 0.3))
})

test_that("invalid inputs are rejected", {
  y <- endpoint_continuous(delta = 0.3)
  expect_error(design_2in1(y = 1, n = c(1, 2, 3), cutpoint = 0), "'y'")
  expect_error(design_2in1(y = y, n = c(100, 600, 200), cutpoint = 0), "'n'")
  expect_error(design_2in1(y = y, n = c(100, 200, 600), cutpoint = NA),
               "'cutpoint'")
  expect_error(design_2in1(y = y, n = c(100, 200, 600), cutpoint = 0,
                           alpha = 0.6), "'alpha'")
  expect_error(design_2in1(y = y, x = endpoint_continuous(delta = 0.2),
                           n = c(100, 200, 600), cutpoint = 0),
               "endpoint_corr")
})

test_that("the weighted test sets the weight, means and correlations", {
  y <- endpoint_continuous(delta = 0.3)
  std <- design_2in1(y = y, n = c(100, 200, 600), cutpoint = 1.5)
  expect_identical(std$final_test, "standard")
  expect_true(is.na(std$chw_weight))
  expect_null(std$ssr)
  des <- design_2in1(y = y, n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw")
  expect_equal(des$chw_weight, 0.5)
  expect_true(des$chw_phase2)
  expect_equal(unname(des$corr), rep(sqrt(0.5), 2))
  # sqrt(w) E(U) + sqrt(1 - w) E(V), U on 100 and V on the other patients
  mu <- function(m) 0.3 * sqrt(m / 4)
  expect_equal(des$mean[["y"]], sqrt(0.5) * (mu(100) + mu(100)))
  expect_equal(des$mean[["z"]], sqrt(0.5) * (mu(100) + mu(500)))
  des_w <- design_2in1(y = y, n = c(100, 200, 600), cutpoint = 1.5,
                       final_test = "chw", chw_weight = 0.3)
  expect_equal(unname(des_w$corr), rep(sqrt(0.3), 2))
  expect_equal(des_w$mean[["z"]], sqrt(0.3) * mu(100) + sqrt(0.7) * mu(500))
})

test_that("rule li2024 fills the interim size and the correlation", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), z = endpoint_tte(hr = 0.7),
                     x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
                     n = c(120, 118, 180), cutpoint = 2.206,
                     stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                     final_test = "chw",
                     ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
  expect_equal(des$ssr$corr_xz1, 0.5)
  expect_equal(des$chw_weight, 60 / 180)
  expect_false(des$chw_phase2)
  expect_equal(unname(des$corr), c(0.7, 0.5 * sqrt(60 / 180)))
  same <- design_2in1(y = endpoint_continuous(delta = 0.3),
                      n = c(100, 200, 400), cutpoint = 1,
                      ssr = ssr_2in1("li2024", n_max = 800))
  expect_equal(same$ssr$n_interim, 100)
  expect_equal(same$ssr$corr_xz1, 1)
})

test_that("invalid weighted tests and re-estimation rules are rejected", {
  y <- endpoint_continuous(delta = 0.3)
  x <- endpoint_continuous(delta = 0.3)
  n <- c(100, 200, 400)
  li <- ssr_2in1("li2024", n_max = 800)
  cui <- ssr_2in1("cui2019", p_switch = 0.5, n_switch = 150)
  expect_error(design_2in1(y = y, n = n, cutpoint = 1, ssr = list()),
               "'ssr'")
  expect_error(design_2in1(y = y, n = n, cutpoint = 1, chw_weight = 0.5),
               "'chw_weight'")
  expect_error(design_2in1(y = y, n = n, cutpoint = 1, final_test = "chw",
                           chw_weight = 1), "'chw_weight'")
  expect_error(design_2in1(y = y, x = x, n = n, cutpoint = 1,
                           stat_corr = c(xy = 0.5, xz = 0.3),
                           final_test = "chw"), "same endpoint")
  expect_error(design_2in1(y = y, x = x, n = n, cutpoint = 1,
                           stat_corr = c(xy = 0.5, xz = 0.3), ssr = li),
               "'n_interim'")
  expect_error(design_2in1(y = y, n = n, cutpoint = 1,
                           ssr = ssr_2in1("li2024", n_max = 800,
                                          n_interim = 50)), "equal n\\[1\\]")
  expect_error(design_2in1(y = y, x = x, n = n, cutpoint = 1,
                           stat_corr = c(xy = 0.5, xz = 0.3),
                           ssr = ssr_2in1("li2024", n_max = 800,
                                          n_interim = 400)), "smaller")
  expect_error(design_2in1(y = y, n = n, cutpoint = 1,
                           ssr = ssr_2in1("li2024", n_max = 300)),
               "at least n\\[3\\]")
  expect_error(design_2in1(y = y, x = x, n = n, cutpoint = 1,
                           stat_corr = c(xy = 0.5, xz = 0.8),
                           ssr = ssr_2in1("li2024", n_max = 800,
                                          n_interim = 100)), "exceeds 1")
  expect_error(design_2in1(y = y, n = n, cutpoint = 1, ssr = cui),
               "requires final_test")
  expect_error(design_2in1(y = y, n = n, cutpoint = 1, final_test = "chw",
                           ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                          n_switch = 100)), "'n_switch'")
})
