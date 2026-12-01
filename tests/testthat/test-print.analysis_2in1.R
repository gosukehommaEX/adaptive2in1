test_that("the analysis is printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_output(print(analyze_2in1(des, z_x = 1.8, z_final = 2.4)),
                "reject H0")
  expect_output(print(analyze_2in1(des, z_x = 0.2)), "stay in Phase 2")
})
