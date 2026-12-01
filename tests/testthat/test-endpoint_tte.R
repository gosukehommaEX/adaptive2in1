test_that("the effect is the negative log hazard ratio", {
  ep <- endpoint_tte(hr = 0.7, median_ctl = 10)
  expect_equal(ep$theta, -log(0.7))
  expect_equal(ep$median_ctl, 10)
})

test_that("invalid inputs are rejected", {
  expect_error(endpoint_tte(hr = -1), "'hr'")
  expect_error(endpoint_tte(hr = 0.7, median_ctl = 0), "'median_ctl'")
})
