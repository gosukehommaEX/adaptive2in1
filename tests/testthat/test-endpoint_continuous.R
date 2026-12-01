test_that("the effect and the standard deviation are stored", {
  ep <- endpoint_continuous(delta = 0.3, sd = 2)
  expect_s3_class(ep, "endpoint_2in1")
  expect_identical(ep$type, "continuous")
  expect_equal(ep$theta, 0.3)
  expect_equal(ep$sd, 2)
})

test_that("invalid inputs are rejected", {
  expect_error(endpoint_continuous(delta = "a"), "'delta'")
  expect_error(endpoint_continuous(delta = 0.3, sd = 0), "'sd'")
})
