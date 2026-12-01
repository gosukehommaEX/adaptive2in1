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
