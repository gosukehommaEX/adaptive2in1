sun_design <- function(p_trt, hr, rxz = 0) {
  design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
              z = endpoint_tte(hr = hr), n = c(80, 240, 460),
              cutpoint = 0.1, cutpoint_scale = "effect",
              stat_corr = c(xy = sqrt(80 / 240), xz = rxz))
}
sun_scen <- function(rxz = 0) {
  list(alternative = sun_design(0.5, 0.74, rxz),
       null = sun_design(0.3, 1, rxz))
}

test_that("the ratio matches an independent implementation", {
  b <- bcr_2in1(sun_scen(0.3), prior = c(0.5, 0.5),
                cutpoint = c(0, 0.1, 0.2))
  expect_s3_class(b, "bcr_2in1")
  # Python, adaptive quadrature
  expect_equal(b[["results"]][["bcr"]],
               c(0.0006542966799559627, 0.0007148673479482508,
                 0.0006799633361143288), tolerance = 1e-8)
  expect_equal(b[["results"]][["prob_negative_phase3"]][2],
               0.2253079332303023, tolerance = 1e-8)
  expect_named(b[["results"]],
               c("cutpoint", "bcr", "benefit", "cost",
                 "prob_negative_phase3", "prob_expand_alternative",
                 "prob_expand_null"))
  r <- b[["results"]]
  expect_equal(r[["cost"]], 240 + 360 * (0.5 * r[["prob_expand_alternative"]] +
                                           0.5 * r[["prob_expand_null"]]))
})

test_that("the optimal cutpoint matches an independent implementation", {
  b <- bcr_2in1(sun_scen(), prior = c(0.5, 0.5),
                cutpoint = seq(-0.1, 0.3, by = 0.01))
  expect_equal(b[["optimum"]][["cutpoint"]], 0.10940926762726154,
               tolerance = 1e-5)
  expect_equal(b[["optimum"]][["bcr"]], 0.0007007174123573794,
               tolerance = 1e-8)
  expect_gte(b[["optimum"]][["bcr"]], max(b[["results"]][["bcr"]]))
  b5 <- bcr_2in1(sun_scen(), prior = c(2 / 3, 1 / 3),
                 cutpoint = seq(-0.1, 0.3, by = 0.01),
                 value = c(phase2 = 1, phase3 = 5))
  expect_equal(b5[["optimum"]][["cutpoint"]], 0.07093127595424334,
               tolerance = 1e-5)
})

test_that("effective scenarios and unnamed designs", {
  s <- unname(sun_scen())
  b <- bcr_2in1(s, prior = c(0.5, 0.5), cutpoint = c(0, 0.1))
  expect_true("prob_expand_1" %in% names(b[["results"]]))
  expect_identical(b[["effective"]], c(TRUE, FALSE))
  b0 <- bcr_2in1(s, prior = c(0.5, 0.5), cutpoint = c(0, 0.1),
                 effective = c(FALSE, FALSE))
  expect_equal(b0[["results"]][["bcr"]], c(0, 0))
})

test_that("invalid inputs are rejected", {
  s <- sun_scen()
  expect_error(bcr_2in1(s[[1]], 1, c(0, 0.1)), "'designs'")
  expect_error(bcr_2in1(list(1), 1, c(0, 0.1)), "'designs'")
  expect_error(bcr_2in1(s, c(0.5, 0.6), c(0, 0.1)), "'prior'")
  expect_error(bcr_2in1(s, c(0.5, 0.5), 0.1), "'cutpoint'")
  expect_error(bcr_2in1(s, c(0.5, 0.5), c(0.1, 0)), "'cutpoint'")
  expect_error(bcr_2in1(s, c(0.5, 0.5), c(0, 0.1), value = c(1, 3)),
               "'value'")
  expect_error(bcr_2in1(s, c(0.5, 0.5), c(0, 0.1), cost = c(a = 1, b = 2)),
               "'cost'")
  expect_error(bcr_2in1(s, c(0.5, 0.5), c(0, 0.1), effective = TRUE),
               "'effective'")
  chw <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1,
                     final_test = "chw")
  expect_error(bcr_2in1(list(chw), 1, c(0, 1)), "standard")
})
