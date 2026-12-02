test_that("a general design is printed", {
  des <- fan_case_study()
  expect_output(print(des), "General design with 2 paths")
  expect_output(print(des), "one decision statistic with cutpoints")
  expect_output(print(des), "X in \\[-Inf, 0.8600\\)")
  expect_output(print(des), "Z22 > 2.3000 \\[OS, mean")
  r <- corr_pairs(c("X1", "X2", "Y", "Z"),
                  c(X1.X2 = 0.4, X1.Y = 0.6, X2.Y = 0.5, X1.Z = 0.3,
                    X2.Z = 0.25))
  reg <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
  des_r <- design_kin1(r, list(
    path_kin1(reg, complement = TRUE, tests = c(Y = 2), n = 100),
    path_kin1(reg, tests = c(Z = 2), n = 300)))
  expect_output(print(des_r), "all decision statistics above")
  expect_output(print(des_r), "not \\(X1 in \\[0.3000, Inf\\) and X2")
  expect_output(print(des_r), "Sample size: 300")
  des_1 <- design_kin1(r[c("Y", "Z"), c("Y", "Z")],
                       path_kin1(tests = c(Y = 2)))
  expect_output(print(des_1), "General design with 1 path \\(")
  expect_output(print(des_1), "always")
})
