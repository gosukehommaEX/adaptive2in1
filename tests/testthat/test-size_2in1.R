test_that("the sample size reaches the target power", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(50, 100, 300), cutpoint = 0.2,
                     cutpoint_scale = "effect")
  res <- size_2in1(des, power = 0.8)
  expect_gte(res$power, 0.8)
  smaller <- design_2in1(y = endpoint_continuous(delta = 0.3),
                         n = res$n - c(0, 0, 1), cutpoint = 0.2,
                         cutpoint_scale = "effect")
  # The power of the continuous factor is exactly the target
  exact <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(50, 100, 300) * res$factor, cutpoint = 0.2,
                       cutpoint_scale = "effect")
  expect_equal(oc_2in1(exact)$power, 0.8, tolerance = 1e-8)
  expect_equal(res$design$cutpoint_effect, 0.2)
  expect_true(all(res$n >= c(50, 100, 300) * res$factor))
  expect_lt(oc_2in1(smaller)$power, res$power)
})

test_that("unreachable targets are reported", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(50, 100, 300), cutpoint = 0.2,
                     cutpoint_scale = "effect")
  expect_error(size_2in1(des, power = 0.9999999, max_factor = 2),
               "max_factor")
  expect_error(size_2in1(des, power = 1.2), "'power'")
})
