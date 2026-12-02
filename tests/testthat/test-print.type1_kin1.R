test_that("the type I error rate of a general design is printed", {
  r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                  c(X.Y = 0.86, X.Z1 = 0.86, X.Z2 = 0.86, Z1.Z2 = 0.74))
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 2.35)), tests = c(Y = qnorm(0.975))),
    path_kin1(list(X = c(2.35, Inf)), tests = c(Z1 = qnorm(0.98),
                                                 Z2 = qnorm(0.995)))))
  t1 <- type1_2in1(des, shift = c(0, 1))
  expect_output(print(t1), "Type I error rate of the general design")
  expect_output(print(t1), "fan \\(Fan et al. \\(2020\\), Section 4\\): does not hold")
  des_g <- design_kin1(r[c("Y", "Z1"), c("Y", "Z1")],
                       path_kin1(tests = c(Y = 2)))
  expect_output(print(type1_2in1(des_g)), "none available")
})
