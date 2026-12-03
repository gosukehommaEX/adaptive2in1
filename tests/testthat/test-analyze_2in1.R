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

test_that("a general design takes the path of the observed decision", {
  des <- fan_case_study()
  res <- analyze_2in1(des, z_x = c(X = 0.5), z_final = c(Y = 2))
  expect_s3_class(res, "analysis_kin1")
  expect_identical(res$path, "phase2")
  expect_true(res$reject)
  expect_identical(res$rejected, "PFS")
  # The cutpoint belongs to the upper interval
  expect_identical(analyze_2in1(des, z_x = c(X = 0.86))$path, "phase3")
  res3 <- analyze_2in1(des, z_x = c(X = 1),
                       z_final = c(Z11 = 3, Z12 = 3, Z22 = 2.5))
  expect_identical(res3$path, "phase3")
  expect_identical(res3$tests$reject, c(FALSE, TRUE, TRUE, NA))
  expect_identical(res3$rejected, c("PFS", "OS"))
  # Only the first analysis of PFS done, below its boundary
  res_na <- analyze_2in1(des, z_x = c(X = 1), z_final = c(Z11 = 3))
  expect_true(is.na(res_na$reject))
  expect_identical(res_na$rejected, character(0))
  res_no <- analyze_2in1(des, z_x = c(X = 1),
                         z_final = c(Z11 = 3, Z12 = 2, Z22 = 1, Z23 = 1.5))
  expect_false(res_no$reject)
})

test_that("a complement region and no path are handled", {
  r <- corr_pairs(c("X1", "X2", "Y", "Z"),
                  c(X1.X2 = 0.4, X1.Y = 0.6, X2.Y = 0.5, X1.Z = 0.3,
                    X2.Z = 0.25))
  reg <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
  des <- design_kin1(r, list(
    stop = path_kin1(reg, complement = TRUE, tests = c(Y = 2)),
    expand = path_kin1(reg, tests = c(Z = 2))))
  expect_identical(analyze_2in1(des, z_x = c(X1 = 0.5, X2 = 0.5))$path,
                   "expand")
  expect_identical(analyze_2in1(des, z_x = c(X1 = 0.5, X2 = 0))$path,
                   "stop")
  des1 <- design_kin1(r[c("X1", "Z"), c("X1", "Z")],
                      path_kin1(list(X1 = c(1, Inf)), tests = c(Z = 2)))
  res <- analyze_2in1(des1, z_x = c(X1 = 0.5))
  expect_true(is.na(res$path))
  expect_true(is.na(res$reject))
  expect_error(analyze_2in1(des1, z_x = c(X1 = 0.5), z_final = c(Z = 3)),
               "No path")
})

test_that("invalid inputs for a general design are rejected", {
  des <- fan_case_study()
  expect_error(analyze_2in1(des, z_x = 1), "'z_x'")
  expect_error(analyze_2in1(des, z_x = c(X = NA)), "'z_x'")
  expect_error(analyze_2in1(des, z_x = c(X = 1), z_final = c(Y = 2)),
               "'z_final'")
  expect_error(analyze_2in1(des, z_x = c(X = 1), z_final = c(Z11 = Inf)),
               "'z_final'")
  expect_error(analyze_2in1(des, z_x = c(X = 1), z_interim = 1),
               "z_interim")
})

test_that("a design with a graph rejects hypotheses by the graph", {
  des <- jin21_design()
  q1 <- qnorm(1 - 0.025 / 2)
  q0 <- qnorm(1 - 0.025)
  # Z1 above q1: H1 rejected, its level passed on to H2 (Z2 above q0)
  res <- analyze_2in1(des, z_x = c(X = 2), z_final = c(Z1 = 2.3, Z2 = 1.97))
  expect_identical(res$path, "expand_H1_H2")
  expect_identical(res$rejected, c("H1", "H2"))
  expect_true(res$reject)
  expect_equal(res$tests$boundary, c(q1, q0), tolerance = 1e-12)
  expect_identical(res$graph, des$graph)
  # Neither statistic above q1
  res <- analyze_2in1(des, z_x = c(X = 2), z_final = c(Z1 = 2.1, Z2 = 2.0))
  expect_identical(res$rejected, character(0))
  expect_false(res$reject)
  expect_equal(res$tests$boundary, c(q1, q1), tolerance = 1e-12)
  # H2 rejected first in the Phase 2 path; H1 not above q0
  res <- analyze_2in1(des, z_x = c(X = 1), z_final = c(Y1 = 1.9, Y2 = 2.25))
  expect_identical(res$path, "expand_none")
  expect_identical(res$tests$reject, c(FALSE, TRUE))
  expect_equal(res$tests$boundary, c(q0, q1), tolerance = 1e-12)
  # G2: H2 has no level until H1 is rejected
  res <- analyze_2in1(jin21_design(graph_g2()), z_x = c(X = 2),
                      z_final = c(Z1 = 1.5, Z2 = 3))
  expect_identical(res$tests$reject, c(FALSE, FALSE))
  expect_equal(res$tests$boundary, c(q0, Inf))
  # Without the final statistics, the boundaries of the first step
  res <- analyze_2in1(des, z_x = c(X = 2))
  expect_true(is.na(res$reject))
  expect_true(all(is.na(res$tests$reject)))
  expect_equal(res$tests$boundary, c(q1, q1), tolerance = 1e-12)
  expect_error(analyze_2in1(des, z_x = c(X = 2), z_final = c(Z1 = 3)),
               "all test statistics")
})

test_that("a hypothesis not tested on the path has the p-value 1", {
  r <- corr_pairs(c("X", "Y1", "Y2", "Z1"),
                  c(X.Y1 = 0.6, X.Y2 = 0.5, X.Z1 = 0.4, Y1.Y2 = 0.3))
  des <- design_kin1(r, list(
    stay = path_kin1(list(X = c(-Inf, 1)), tests = c(Y1 = NA, Y2 = NA),
                     hypothesis = c("H1", "H2")),
    go = path_kin1(list(X = c(1, Inf)), tests = c(Z1 = NA),
                   hypothesis = "H1")), graph = graph_g1())
  res <- analyze_2in1(des, z_x = c(X = 2), z_final = c(Z1 = 2.3))
  expect_identical(res$rejected, "H1")
  expect_equal(res$tests$boundary, qnorm(1 - 0.025 / 2), tolerance = 1e-12)
  res <- analyze_2in1(des, z_x = c(X = 2), z_final = c(Z1 = 2.2))
  expect_false(res$reject)
})
