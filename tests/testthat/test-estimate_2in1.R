# Expected values were computed independently in Python with the formulas of
# Li et al. (2021, Sections 4.1 and 4.2) and Bai et al. (2024, equations 2
# and 3), in Li's notation (n1 = 25, n2 = 50, n3 = 150, unit variance). The
# conditional standard errors were checked with truncated moments by
# quadrature and a finite-difference gradient, with the covariance of Bai et
# al. (2024, Appendices I and II) for cba_se = "bai" and the covariance given
# the path for cba_se = "exact".
des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                   n = c(100, 200, 600), cutpoint = 1.5)

test_that("estimates on the Phase 3 path match independent values", {
  e <- estimate_2in1(des, theta_x = 0.35, theta_final = 0.28)
  expect_identical(attr(e, "path"), "phase3")
  expect_equal(e$estimate,
               c(0.28, 0.308, 0.29195742752749565, 0.25124608428230216,
                 0.24969445805930976), tolerance = 1e-10)
  expect_equal(e$se[c(1, 3, 4, 5)],
               c(0.08164965809277261, 0.0874032048897642,
                 0.08549081758276449, 0.08668172014699711),
               tolerance = 1e-7)
  expect_true(is.na(e$se[2]))
  expect_equal(e$upper - e$estimate, qnorm(0.975) * e$se)
  eb <- estimate_2in1(des, theta_x = 0.35, theta_final = 0.28,
                      cba_se = "bai")
  expect_equal(eb$estimate, e$estimate)
  expect_equal(eb$se[c(4, 5)], c(0.08549081758276449, 0.086183552910756828),
               tolerance = 1e-7)
})

test_that("estimates on the Phase 2 path match independent values", {
  e <- estimate_2in1(des, theta_x = 0.1, theta_final = 0.2)
  expect_identical(attr(e, "path"), "phase2")
  expect_equal(e$estimate,
               c(0.2, 0.2, 0.2, 0.2509160433837034, 0.2797884560802866),
               tolerance = 1e-10)
  expect_equal(e$se[c(4, 5)], c(0.15322866204225746, 0.17441056467014893),
               tolerance = 1e-7)
  eb <- estimate_2in1(des, theta_x = 0.1, theta_final = 0.2,
                      cba_se = "bai")
  expect_equal(eb$se[c(4, 5)], c(0.15322866204225746, 0.16792585183095118),
               tolerance = 1e-7)
})

test_that("missing inputs for a different interim endpoint give NA", {
  des_x <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       x = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 600), cutpoint = 1.5,
                       endpoint_corr = c(xy = 0.5))
  e <- estimate_2in1(des_x, theta_x = 0.4, theta_final = 0.3)
  expect_true(all(is.na(e$estimate[-1])))
  e2 <- estimate_2in1(des_x, theta_x = 0.4, theta_final = 0.3,
                      theta_u = 0.32, theta_x_final = 0.35,
                      theta_x_stage2 = 0.33)
  expect_false(anyNA(e2$estimate))
  # Patient-level correlation 0.5: the two covariance rules differ for both
  # conditional bias adjusted estimates
  expect_equal(e2$estimate[c(4, 5)],
               c(0.28923601048305303, 0.28825152312950519), tolerance = 1e-10)
  expect_equal(e2$se[c(4, 5)], c(0.082525077625551752, 0.08279034031058026),
               tolerance = 1e-7)
  e3 <- estimate_2in1(des_x, theta_x = 0.4, theta_final = 0.3,
                      theta_u = 0.32, theta_x_final = 0.35,
                      theta_x_stage2 = 0.33, cba_se = "bai")
  expect_equal(e3$se[c(4, 5)], c(0.082594114156626861, 0.082764789721560789),
               tolerance = 1e-7)
})

test_that("invalid inputs are rejected", {
  expect_error(estimate_2in1(des, theta_x = NA, theta_final = 0.2),
               "'theta_x'")
  expect_error(estimate_2in1(des, theta_x = 0.1, theta_final = 0.2,
                             cba_se = "delta"), "should be one of")
  expect_error(estimate_2in1(des, theta_x = 0.1, theta_final = 0.2,
                             weights_mean = c(0.5, 0.6)), "weights_mean")
  expect_error(estimate_2in1(des, theta_x = 0.1, theta_final = 0.2,
                             weights_median = c(0.5, 0.5)), "weights_median")
  des_z <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       z = endpoint_continuous(delta = 0.2),
                       n = c(100, 200, 600), cutpoint = 1.5,
                       endpoint_corr = c(xz = 0.5))
  expect_error(estimate_2in1(des_z, theta_x = 0.1, theta_final = 0.2),
               "same endpoint")
})

test_that("the weighted test and re-estimation are rejected", {
  des_w <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 600), cutpoint = 1.5,
                       final_test = "chw")
  expect_error(estimate_2in1(des_w, theta_x = 0.35, theta_final = 0.28),
               "not available")
})
