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
  expect_error(cmin_2in1(des, free = "XS"), "design_kin1")
  expect_error(cmin_2in1(des, interval = c(1, 0)), "'interval'")
  expect_error(cmin_2in1(des, level = 1), "'level'")
})

# Expected values for Wu and Lin (2024) were computed independently in
# Python (trivariate normal probabilities by Gauss-Legendre quadrature,
# maximum over d >= c by grid and bounded search, root of the type I error
# rate minus 0.025 minus 1e-10 by brentq).
test_that("Cmin of a general design matches independent values", {
  d <- wu_design(0.5, 0.7, 0.5, 0.7)
  # Wu and Lin (2024), Table 1 (published 0.03): d >= c maximized
  expect_equal(cmin_2in1(d, interval = c(-1, 1), free = "XS"),
               0.02742180492355773, tolerance = 1e-6)
  # d = c + 0.5 (Tian et al., 2025, definition)
  d5 <- wu_design(0.5, 0.7, 0.5, 0.7, c = 1, d = 1.5)
  cm <- cmin_2in1(d5, interval = c(-1, 1))
  expect_equal(cm, -0.0315289789209875, tolerance = 1e-6)
  expect_equal(cmin_2in1(d5, interval = c(-1, 1), cutpoint = "XF"), cm)
  # The default level is 0.025, the level of each path
  expect_equal(cmin_2in1(d5, interval = c(-1, 1), level = 0.025), cm)
})

test_that("Cmin of a general design is -Inf when d = c (Wu and Lin)", {
  d <- wu_design(0.5, 0.7, 0.5, 0.7)
  expect_warning(cm <- cmin_2in1(d, interval = c(-2, 2)), "below")
  expect_equal(cm, -Inf)
})

test_that("invalid inputs for a general design are rejected", {
  d <- wu_design(0.5, 0.7, 0.5, 0.7)
  expect_error(cmin_2in1(d, cutpoint = "YF"), "'cutpoint'")
  expect_error(cmin_2in1(d, free = "XF"), "'free'")
  expect_error(cmin_2in1(d, free = "W"), "'free'")
  d2 <- design_kin1(d[["corr"]], paths_enrich(0, c(1, 2), tests = list(
    phase2_full = c(YF = 2), phase2_sub = c(YS = 2),
    phase3_full = c(ZF = 2), phase3_sub = c(ZS = 2))))
  expect_error(cmin_2in1(d2, cutpoint = "XS"), "single finite limit")
  R <- diag(2)
  dimnames(R) <- list(c("Y", "Z"), c("Y", "Z"))
  d3 <- design_kin1(R, list(a = path_kin1(tests = c(Y = 2))))
  expect_error(cmin_2in1(d3), "no decision statistic")
})
