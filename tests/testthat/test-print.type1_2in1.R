test_that("the type I error rate is printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 400), cutpoint = 1,
                     stat_corr = c(xy = 0.3, xz = 0.6))
  expect_output(print(type1_2in1(des, shift = c(0, 1))), "does not hold")
})
