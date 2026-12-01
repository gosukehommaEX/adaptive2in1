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
