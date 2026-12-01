test_that("the endpoint is printed", {
  expect_output(print(endpoint_continuous(delta = 0.3)), "Continuous")
  expect_output(print(endpoint_binary(p_trt = 0.4, p_ctl = 0.2)), "Binary")
  expect_output(print(endpoint_tte(hr = 0.7)), "Time-to-event")
  out <- capture.output(res <- withVisible(print(endpoint_tte(hr = 0.7))))
  expect_false(res$visible)
})
