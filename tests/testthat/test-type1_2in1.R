# Expected values were computed independently in Python (quadrature).
test_that("same endpoint gives a single type I error rate", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  t1 <- type1_2in1(des)
  expect_equal(t1$type1, 0.017468626860872895, tolerance = 1e-9)
  expect_null(t1$curve)
  expect_true(t1$condition)
})

test_that("a nuisance effect on X is handled over the standardized cutpoint", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
                     x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                     cutpoint = 1.5, stat_corr = c(xy = 0.4, xz = 0.3))
  t1 <- type1_2in1(des, shift = c(0.5, 1.5))
  expect_equal(t1$curve$type1, c(0.022563245716807213, 0.02329202681024254),
               tolerance = 1e-9)
  expect_lte(t1$max_type1, 0.025)
  expect_equal(type1_2in1(des, shift = c(-30, 30))$max_type1, 0.025,
               tolerance = 1e-9)
})

test_that("the type I error rate exceeds alpha when the condition fails", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 400), cutpoint = 1,
                     stat_corr = c(xy = 0.3, xz = 0.6))
  t1 <- type1_2in1(des, shift = 1)
  expect_false(t1$condition)
  expect_equal(t1$curve$type1, 0.03271454111618031, tolerance = 1e-9)
  expect_error(type1_2in1(des, shift = NA), "'shift'")
})

# Expected values computed independently in Python (exact_binary.py).
test_that("exact type I error rate for binary endpoints", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.5, p_ctl = 0.3),
                     n = c(10, 20, 45), cutpoint = 0.1,
                     cutpoint_scale = "effect", allocation = 0.6,
                     alpha = c(0.05, 0.025))
  t1 <- type1_2in1(des, method = "exact", test = "chisq",
                   p_grid = c(0.2, 0.5))
  expect_equal(t1$curve$type1, c(0.020364874518492553, 0.02414041520901833),
               tolerance = 1e-12)
  expect_equal(t1$max_type1, 0.02414041520901833, tolerance = 1e-12)
  expect_equal(t1$p_at_max, 0.5)
  expect_true(is.na(t1$shift_at_max))
  expect_true(is.na(t1$condition))
  t1_w <- type1_2in1(des, method = "exact", p_grid = c(0.2, 0.5))
  expect_equal(t1_w$curve$type1, c(0.038867078915814576, 0.027788543053020476),
               tolerance = 1e-12)
  expect_error(type1_2in1(des, method = "exact", p_grid = 2), "'p_grid'")
})

test_that("exact test size counts tied statistics as equally extreme", {
  # Table 2 of Homma and Yoshida (2026), pi1 = 0.3, C = 0.30; the article
  # reports 0.0197 for both tests, computed with tied tables ordered by
  # adaptive2in1binary. Expected values computed independently in Python.
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(38, 76, 126), cutpoint = 0.3,
                     cutpoint_scale = "effect")
  expect_equal(type1_2in1(des, method = "exact", test = "zpool")$max_type1,
               0.019129052175094034, tolerance = 1e-12)
  expect_equal(type1_2in1(des, method = "exact",
                          test = "boschloo")$max_type1,
               0.01905176759101658, tolerance = 1e-12)
})

test_that("exact test size reproduces Homma and Yoshida (2026), Table 2", {
  # pi1 = 0.1, C = 0.15: test size of the Boschloo test 0.0195
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(14, 52, 126), cutpoint = 0.15,
                     cutpoint_scale = "effect")
  t1 <- type1_2in1(des, method = "exact", test = "boschloo")
  expect_equal(round(t1$max_type1, 4), 0.0195)
  expect_lte(t1$max_type1, 0.025)
})

# Bai and Deng (2019): with X, Y and Z the same endpoint, the weighted test
# keeps the type I error rate at alpha for any cutpoint.
test_that("the weighted test keeps the level", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw")
  t1 <- type1_2in1(des)
  expect_equal(t1$type1, 0.025, tolerance = 1e-9)
  expect_true(t1$condition)
  expect_error(type1_2in1(des, method = "exact"), "not available")
  des_s <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = 800))
  expect_true(is.na(type1_2in1(des_s)$condition))
})
