test_that("the effect is the difference in proportions", {
  ep <- endpoint_binary(p_trt = 0.4, p_ctl = 0.25)
  expect_s3_class(ep, "endpoint_2in1")
  expect_equal(ep$theta, 0.15)
})

test_that("proportions outside (0, 1) are rejected", {
  expect_error(endpoint_binary(p_trt = 1, p_ctl = 0.2), "single numbers")
  expect_error(endpoint_binary(p_trt = 0.4, p_ctl = 0), "single numbers")
})
