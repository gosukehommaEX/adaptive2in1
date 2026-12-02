test_that("statistics of the same endpoint have nested correlations", {
  R <- corr_2in1(data.frame(name = c("X", "Y", "Z"), endpoint = "A",
                            info = c(100, 200, 600)))
  expect_identical(dimnames(R), list(c("X", "Y", "Z"), c("X", "Y", "Z")))
  expect_equal(unname(diag(R)), c(1, 1, 1))
  expect_equal(R["X", "Y"], sqrt(100 / 200), tolerance = 1e-14)
  expect_equal(R["X", "Z"], sqrt(100 / 600), tolerance = 1e-14)
  expect_equal(R["Z", "Y"], sqrt(200 / 600), tolerance = 1e-14)
  expect_true(isSymmetric(R))
})

test_that("endpoint correlations and given values are used", {
  st <- data.frame(name = c("X", "Y", "Z"), endpoint = c("A", "A", "B"),
                   info = c(100, 200, 400))
  R0 <- corr_2in1(st)
  expect_true(is.na(R0["X", "Z"]))
  expect_true(is.na(R0["Y", "Z"]))
  R1 <- corr_2in1(st, endpoint_corr = c(B.A = 0.5))
  expect_equal(R1["X", "Z"], 0.5 * sqrt(100 / 400), tolerance = 1e-14)
  expect_equal(R1["Z", "Y"], 0.5 * sqrt(200 / 400), tolerance = 1e-14)
  R2 <- corr_2in1(st, endpoint_corr = c(A.B = 0.5), given = c(Z.X = 0.1))
  expect_equal(R2["X", "Z"], 0.1)
  expect_equal(R2["Z", "X"], 0.1)
  expect_equal(R2["Y", "Z"], 0.5 * sqrt(200 / 400), tolerance = 1e-14)
})

test_that("fill = 'product' uses equality (2.14) of Zhang et al. (2024)", {
  st <- data.frame(name = c("X", "Y", "Z1", "Z2"),
                   endpoint = c("A", "A", "B", "B"),
                   info = c(100, 200, 300, 400))
  R <- corr_2in1(st, given = c(X.Z1 = 0.6 * sqrt(100 / 300)),
                 fill = "product")
  # 0.6 * sqrt(1 / 3) * sqrt(3 / 4) = 0.3
  expect_equal(R["X", "Z2"], 0.3, tolerance = 1e-14)
  expect_equal(R["Z2", "X"], 0.3, tolerance = 1e-14)
  expect_equal(R["Z1", "Z2"], sqrt(300 / 400), tolerance = 1e-14)
  # Y has more information than X: X is no bridge for Y and Z1
  expect_true(is.na(R["Y", "Z1"]))
  expect_true(is.na(R["Y", "Z2"]))
  R0 <- corr_2in1(st, given = c(X.Z1 = 0.2))
  expect_true(is.na(R0["X", "Z2"]))
})

test_that("invalid inputs are rejected", {
  st <- data.frame(name = c("X", "Y"), endpoint = "A", info = c(1, 2))
  expect_error(corr_2in1(list(name = "X")), "'stats'")
  expect_error(corr_2in1(data.frame(name = c("X", "X"), endpoint = "A",
                                    info = c(1, 2))), "unique")
  expect_error(corr_2in1(data.frame(name = c("X.1", "Y"), endpoint = "A",
                                    info = c(1, 2))), "without '.'")
  expect_error(corr_2in1(data.frame(name = c("X", "Y"), endpoint = "A.B",
                                    info = c(1, 2))), "'stats\\$endpoint'")
  expect_error(corr_2in1(data.frame(name = c("X", "Y"), endpoint = "A",
                                    info = c(0, 2))), "positive")
  expect_error(corr_2in1(st, given = c(X.W = 0.2)), "\"a.b\"")
  expect_error(corr_2in1(st, given = c(X.Y = 1.2)), "\\[-1, 1\\]")
  expect_error(corr_2in1(st, given = 0.2), "named")
  expect_error(corr_2in1(st, endpoint_corr = c(A.C = 0.2)), "\"a.b\"")
  expect_error(corr_2in1(st, fill = "other"), "should be one of")
})
