# Expected values were computed independently in Python by quadrature of the
# type I error rate of Li et al. (2024, equations (5) to (9)) and root
# finding (scipy.optimize.brentq).
test_that("Cmin matches independent values", {
  des <- design_2in1(y = endpoint_tte(hr = 0.55), z = endpoint_tte(hr = 0.617),
                     x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
                     n = c(120, 118, 180), cutpoint = 2.206,
                     stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                     ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
  expect_equal(cmin_2in1(des), -0.5965186451577454, tolerance = 1e-9)
  des2 <- design_2in1(y = endpoint_continuous(delta = 0.3),
                      x = endpoint_continuous(delta = 0.3),
                      n = c(100, 200, 400), cutpoint = 0,
                      stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(0.5)),
                      ssr = ssr_2in1("li2024", n_max = 1600,
                                     n_interim = 200))
  cm <- cmin_2in1(des2)
  expect_equal(cm, -0.09889543149866332, tolerance = 1e-9)
  # Cmin is on the scale of 'shift' in type1_2in1()
  expect_equal(type1_2in1(des2, shift = cm)$curve$type1, 0.025,
               tolerance = 1e-8)
  expect_error(cmin_2in1(des2, level = 0.02), "widen")
})

test_that("Cmin is -Inf when the level is never reached", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_warning(cm <- cmin_2in1(des, level = 0.03), "below")
  expect_equal(cm, -Inf)
})

test_that("invalid inputs are rejected", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(cmin_2in1(1), "design_2in1")
  expect_error(cmin_2in1(des, interval = c(1, 0)), "'interval'")
  expect_error(cmin_2in1(des, level = 1), "'level'")
})
