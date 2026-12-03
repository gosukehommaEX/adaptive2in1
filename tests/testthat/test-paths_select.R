test_that("each arm is expanded on its own", {
  p <- paths_select(c(H1 = "X1", H2 = "X2"), cutpoint = c(1, 0.5),
                    phase2 = c("Y1", "Y2"), phase3 = c("Z1", "Z2"))
  expect_identical(names(p), c("expand_none", "expand_H1", "expand_H2",
                               "expand_H1_H2"))
  expect_true(all(vapply(p, inherits, logical(1), "path_kin1")))
  expect_identical(p$expand_none$region,
                   list(X1 = c(-Inf, 1), X2 = c(-Inf, 0.5)))
  expect_identical(p$expand_H1$region, list(X1 = c(1, Inf), X2 = c(-Inf, 0.5)))
  expect_identical(p$expand_H2$region, list(X1 = c(-Inf, 1), X2 = c(0.5, Inf)))
  expect_identical(p$expand_H1$tests, c(Z1 = NA_real_, Y2 = NA_real_))
  expect_identical(p$expand_H1$hypothesis, c(Z1 = "H1", Y2 = "H2"))
  expect_identical(p$expand_H1_H2$tests, c(Z1 = NA_real_, Z2 = NA_real_))
  expect_true(all(is.na(vapply(p, function(x) x$n, numeric(1)))))
})

test_that("hypotheses with one decision statistic are expanded together", {
  p <- paths_select(c(PFS = "X", OS = "X"), cutpoint = 1.5,
                    phase2 = c(Y1 = 2.24, Y2 = 2.24),
                    phase3 = c(Z1 = 2.24, Z2 = 2.24))
  expect_identical(names(p), c("expand_none", "expand_PFS_OS"))
  expect_identical(p$expand_none$region, list(X = c(-Inf, 1.5)))
  expect_identical(p$expand_PFS_OS$tests, c(Z1 = 2.24, Z2 = 2.24))
  p3 <- paths_select(c(A = "X1", B = "X2", C = "X3"), cutpoint = 0,
                     phase2 = c("Y1", "Y2", "Y3"),
                     phase3 = c("Z1", "Z2", "Z3"))
  expect_length(p3, 8L)
  expect_identical(names(p3)[c(1, 4, 8)],
                   c("expand_none", "expand_A_B", "expand_A_B_C"))
})

test_that("invalid inputs are rejected", {
  ok <- list(phase2 = c("Y1", "Y2"), phase3 = c("Z1", "Z2"))
  expect_error(paths_select(c("X1", "X2"), 1, ok$phase2, ok$phase3),
               "'arms'")
  expect_error(paths_select(c(H1 = "X1", H2 = "X2"), c(1, 2, 3), ok$phase2,
                            ok$phase3), "'cutpoint'")
  expect_error(paths_select(c(H1 = "X1", H2 = "X2"), Inf, ok$phase2,
                            ok$phase3), "'cutpoint'")
  expect_error(paths_select(c(H1 = "X", H2 = "X"), c(1, 2), ok$phase2,
                            ok$phase3), "same cutpoint")
  expect_error(paths_select(c(H1 = "X1", H2 = "X2"), 1, "Y1", ok$phase3),
               "'phase2'")
  expect_error(paths_select(c(H1 = "X1", H2 = "X2"), 1, ok$phase2,
                            c(2, 2)), "'phase3'")
  expect_error(paths_select(c(H1 = "X1", H2 = "X2"), 1, ok$phase2,
                            c("Z1", "Y1")), "must all be different")
})
