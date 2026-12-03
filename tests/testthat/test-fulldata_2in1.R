bai_design <- function(delta_y = 0.4, delta_x = 0.3, ...) {
  design_2in1(y = endpoint_continuous(delta = delta_y),
              x = endpoint_continuous(delta = delta_x),
              n = c(90, 120, 200), cutpoint = 0.3, alpha = c(0.15, 0.05),
              endpoint_corr = c(xy = 0.6), cutpoint_scale = "effect", ...)
}

test_that("the full data strategy agrees with an independent simulation", {
  fd <- fulldata_2in1(bai_design(), n_final = 60, cutpoint = c(0.28, 0.3),
                      nsim = 2e4, seed = 1)
  r <- fd[["results"]]
  expect_s3_class(fd, "fulldata_2in1")
  expect_equal(r[["cutpoint"]], c(0.28, 0.3))
  # Independent Python simulation (400,000 trials)
  ref <- c(0.6897375, 0.6595775)
  expect_true(all(abs(r[["prob_expand"]] - ref) <
                    4 * r[["mc_se_prob_expand"]]))
  expect_equal(r[["power"]], r[["power_phase2"]] + r[["power_phase3"]])
  expect_equal(r[["expected_n"]], 120 + 80 * r[["prob_expand"]])
  expect_true(all(diff(r[["prob_expand"]]) <= 0))
})

test_that("without pipeline patients it is the observed final endpoint", {
  same <- design_2in1(y = endpoint_continuous(delta = 0.4),
                      n = c(90, 120, 200), cutpoint = 0.3,
                      alpha = c(0.15, 0.05), cutpoint_scale = "effect")
  on <- oc_2in1(same)
  fd <- fulldata_2in1(bai_design(), n_final = 90, cutpoint = 0.3,
                      nsim = 2e4, seed = 2)
  r <- fd[["results"]]
  expect_lt(abs(r[["prob_expand"]] - on[["prob_expand"]]),
            4 * r[["mc_se_prob_expand"]])
  expect_lt(abs(r[["power"]] - on[["power"]]), 4 * r[["mc_se_power"]])
})

test_that("the same seed gives the same results", {
  a <- fulldata_2in1(bai_design(), 60, 0.3, nsim = 500, seed = 3)
  b <- fulldata_2in1(bai_design(), 60, 0.3, nsim = 500, seed = 3)
  expect_identical(a[["results"]], b[["results"]])
})

test_that("invalid inputs are rejected", {
  d <- bai_design()
  expect_error(fulldata_2in1(list(), 60, 0.3), "design_2in1")
  same <- design_2in1(y = endpoint_continuous(delta = 0.4),
                      n = c(90, 120, 200), cutpoint = 0.3)
  expect_error(fulldata_2in1(same, 60, 0.3), "different")
  sc <- design_2in1(y = endpoint_continuous(delta = 0.4),
                    x = endpoint_continuous(delta = 0.3),
                    n = c(90, 120, 200), cutpoint = 0.3,
                    stat_corr = c(xy = 0.5, xz = 0.4))
  expect_error(fulldata_2in1(sc, 60, 0.3), "endpoint_corr")
  expect_error(fulldata_2in1(bai_design(ssr = ssr_2in1("li2024", n_max = 300,
                                                         n_interim = 100)),
                             60, 0.3), "standard")
  expect_error(fulldata_2in1(d, 100, 0.3), "'n_final'")
  expect_error(fulldata_2in1(d, 4, 0.3), "'n_final'")
  expect_error(fulldata_2in1(d, 60.5, 0.3), "'n_final'")
  expect_error(fulldata_2in1(d, 60, NA), "'cutpoint'")
  expect_error(fulldata_2in1(d, 60, 0.3, nsim = 0), "'nsim'")
})
