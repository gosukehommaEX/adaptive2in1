test_that("a path is stored", {
  p <- path_kin1(region = list(X = c(0.5, Inf)),
                 tests = c(Z1 = 2.96, Z2 = 1.97), n = 400)
  expect_s3_class(p, "path_kin1")
  expect_identical(p$region, list(X = c(0.5, Inf)))
  expect_false(p$complement)
  expect_identical(p$tests, c(Z1 = 2.96, Z2 = 1.97))
  expect_identical(p$hypothesis, c(Z1 = "H", Z2 = "H"))
  expect_equal(p$n, 400)
  p0 <- path_kin1(tests = c(Y = 1.96))
  expect_identical(p0$region, list())
  expect_true(is.na(p0$n))
})

test_that("hypotheses are matched to the test statistics", {
  p <- path_kin1(region = list(X = c(0.5, Inf)),
                 tests = c(Z1 = 2.9, Z2 = 2.3),
                 hypothesis = c(Z2 = "OS", Z1 = "PFS"))
  expect_identical(p$hypothesis, c(Z1 = "PFS", Z2 = "OS"))
  p2 <- path_kin1(region = list(X = c(0.5, Inf)),
                  tests = c(Z1 = 2.9, Z2 = 2.3), hypothesis = c("A", "B"))
  expect_identical(p2$hypothesis, c(Z1 = "A", Z2 = "B"))
  expect_identical(path_kin1(tests = c(Z1 = Inf, Z2 = 1.96))$tests,
                   c(Z1 = Inf, Z2 = 1.96))
})

test_that("invalid inputs are rejected", {
  expect_error(path_kin1(region = list(c(0, 1)), tests = c(Y = 2)),
               "'region'")
  expect_error(path_kin1(region = list(X = c(1, 0)), tests = c(Y = 2)),
               "lower < upper")
  expect_error(path_kin1(region = list(X = c(-Inf, Inf)), tests = c(Y = 2)),
               "finite limit")
  expect_error(path_kin1(complement = TRUE, tests = c(Y = 2)),
               "non-empty 'region'")
  expect_error(path_kin1(region = list(X = c(0, Inf)), complement = NA,
                         tests = c(Y = 2)), "'complement'")
  expect_error(path_kin1(region = list(X = c(0, Inf))), "'tests'")
  expect_error(path_kin1(tests = c(2, 3)), "'tests'")
  expect_error(path_kin1(tests = c(Y = -Inf)), "'tests'")
  expect_error(path_kin1(region = list(Y = c(0, Inf)), tests = c(Y = 2)),
               "both in 'region' and in 'tests'")
  expect_error(path_kin1(tests = c(Y = 2, Z = 2), hypothesis = "H"),
               "'hypothesis'")
  expect_error(path_kin1(tests = c(Y = 2), hypothesis = c(W = "H")),
               "names of 'hypothesis'")
  expect_error(path_kin1(tests = c(Y = 2), n = -1), "'n'")
  expect_error(path_kin1(tests = c(Y = 2), n = c(1, 2)), "'n'")
})

test_that("boundaries set by a graph are given as NA", {
  p <- path_kin1(region = list(X = c(0.5, Inf)), tests = c(Z1 = NA, Z2 = NA),
                 hypothesis = c("PFS", "OS"))
  expect_identical(p$tests, c(Z1 = NA_real_, Z2 = NA_real_))
  expect_identical(path_kin1(tests = c(Y = NA_real_))$tests,
                   c(Y = NA_real_))
  expect_error(path_kin1(tests = c(NA, NA)), "'tests'")
  expect_error(path_kin1(tests = c(Y = NA, Z = -Inf)), "'tests'")
})
