# Expected values were computed independently in Python (statistics.stdev
# and scipy.stats.norm.ppf).
test_that("the interval matches independent values", {
  expect_equal(template_example(c(1.2, 0.8, 1.5, 1.1)),
               c(0.867103566480957, 1.4328964335190428), tolerance = 1e-12)
})

test_that("invalid inputs are rejected", {
  expect_error(template_example("a"), "numeric vector")
  expect_error(template_example(c(1, 2), level = 1.2), "'level'")
})
