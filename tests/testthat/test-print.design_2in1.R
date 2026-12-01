test_that("the design is printed", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                     cutpoint = 1)
  expect_output(print(des), "events")
  expect_output(print(des), "the same endpoint")
})
