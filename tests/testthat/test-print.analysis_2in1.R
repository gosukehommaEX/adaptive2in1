test_that("the analysis is printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_output(print(analyze_2in1(des, z_x = 1.8, z_final = 2.4)),
                "reject H0")
  expect_output(print(analyze_2in1(des, z_x = 0.2)), "stay in Phase 2")
})

test_that("the weighted statistic is printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw")
  out <- capture.output(print(analyze_2in1(des, z_x = 1.8, z_final = 2.4)))
  expect_true(any(grepl("Conventional final statistic 2.4000", out)))
  expect_true(any(grepl("Weighted \\(CHW\\) statistic", out)))
  expect_true(any(grepl("Final sample size: 600", out)))
})
