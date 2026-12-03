test_that("the analysis of a general design is printed", {
  des <- fan_case_study()
  expect_output(print(analyze_2in1(des, z_x = c(X = 1),
                                   z_final = c(Z12 = 3))),
                "Rejected hypotheses: PFS")
  expect_output(print(analyze_2in1(des, z_x = c(X = 1))),
                "statistic not available")
  r <- corr_pairs(c("X", "Z"), c(X.Z = 0.3))
  des1 <- design_kin1(r, path_kin1(list(X = c(1, Inf)), tests = c(Z = 2)))
  expect_output(print(analyze_2in1(des1, z_x = c(X = 0.5))),
                "No path is taken")
})

test_that("the analysis of a design with a graph is printed", {
  res <- analyze_2in1(jin21_design(), z_x = c(X = 2),
                      z_final = c(Z1 = 2.3, Z2 = 1.97))
  expect_output(print(res), "Hypotheses tested by the graph")
  expect_output(print(res), "Z2 \\(H2\\): boundary 1.9600")
  expect_output(print(res), "Rejected hypotheses: H1, H2")
})
