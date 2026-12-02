test_that("operating characteristics of a general design are printed", {
  oc <- oc_2in1(fan_case_study())
  expect_output(print(oc), "Operating characteristics of the general design")
  expect_output(print(oc), "Path \"phase3\": probability 0.8683")
  expect_output(print(oc), "Rejection probability of OS: 0.7964")
  r <- corr_pairs(c("X", "Z"), c(X.Z = 0.3))
  des <- design_kin1(r, path_kin1(list(X = c(1.5, Inf)), tests = c(Z = 2),
                                  n = 600),
                     mean = c(X = 1.2))
  expect_output(print(oc_2in1(des)), "no path is taken: 0.6179")
})
