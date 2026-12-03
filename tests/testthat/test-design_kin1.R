corr_xyz <- function(rxy = 0.4, rxz = 0.3) {
  s <- c("X", "Y", "Z")
  matrix(c(1, rxy, rxz, rxy, 1, NA, rxz, NA, 1), 3, dimnames = list(s, s))
}
two_paths <- function(cutpoint = 1.5) {
  list(phase2 = path_kin1(region = list(X = c(-Inf, cutpoint)),
                          tests = c(Y = qnorm(0.975)), n = 200),
       phase3 = path_kin1(region = list(X = c(cutpoint, Inf)),
                          tests = c(Z = qnorm(0.975)), n = 600))
}

test_that("a design is stored", {
  d <- design_kin1(corr_xyz(), two_paths(), mean = c(X = 1.2, Z = 2.9))
  expect_s3_class(d, "design_kin1")
  expect_named(d$paths, c("phase2", "phase3"))
  expect_identical(d$mean, c(X = 1.2, Y = 0, Z = 2.9))
  expect_identical(d$decision, "X")
  expect_identical(d$tested, c("Y", "Z"))
  expect_identical(d$structure$type, "cutpoints")
  d2 <- design_kin1(corr_xyz(), unname(two_paths()), mean = 0.5)
  expect_named(d2$paths, c("path1", "path2"))
  expect_identical(d2$mean, c(X = 0.5, Y = 0.5, Z = 0.5))
  d3 <- design_kin1(corr_xyz()[c("X", "Y"), c("X", "Y")],
                    path_kin1(tests = c(Y = 2)))
  expect_identical(d3$structure$type, "general")
  expect_identical(d3$decision, character(0))
})

test_that("the structures of the paths are recognized", {
  # Three paths with cutpoints at the same time, given in any order
  s <- c("X", "Y1", "Y2", "Z")
  R <- diag(4)
  dimnames(R) <- list(s, s)
  R["X", ] <- R[, "X"] <- c(1, 0.7, 0.6, 0.4)
  R[2:4, 2:4][upper.tri(R[2:4, 2:4]) | lower.tri(R[2:4, 2:4])] <- NA
  d <- design_kin1(R, list(
    c = path_kin1(region = list(X = c(1.5, Inf)), tests = c(Z = 1.96)),
    a = path_kin1(region = list(X = c(-Inf, 0.5)), tests = c(Y1 = 1.96)),
    b = path_kin1(region = list(X = c(0.5, 1.5)), tests = c(Y2 = 1.96))))
  expect_identical(d$structure$type, "cutpoints")
  expect_identical(d$structure$order, c(2L, 3L, 1L))
  # Decisions over time (Chen et al., 2020, Section 2.1), K = 3
  s <- c("X1", "X2", "Y1", "Y2", "Y3")
  R <- matrix(NA_real_, 5, 5, dimnames = list(s, s))
  diag(R) <- 1
  R["X1", "X2"] <- R["X2", "X1"] <- sqrt(1 / 2)
  R["X1", c("Y1", "Y2", "Y3")] <- R[c("Y1", "Y2", "Y3"), "X1"] <-
    0.5 * sqrt(1 / 1:3)
  R["X2", c("Y2", "Y3")] <- R[c("Y2", "Y3"), "X2"] <- 0.5 * sqrt(2 / 2:3)
  d <- design_kin1(R, list(
    path_kin1(region = list(X1 = c(0, Inf), X2 = c(0, Inf)),
              tests = c(Y3 = 1.96)),
    path_kin1(region = list(X1 = c(-Inf, 0)), tests = c(Y1 = 1.96)),
    path_kin1(region = list(X2 = c(-Inf, 0), X1 = c(0, Inf)),
              tests = c(Y2 = 1.96))))
  expect_identical(d$structure$type, "sequential")
  expect_identical(d$structure$order, c(2L, 3L, 1L))
  expect_identical(d$structure$decision, c("X1", "X2"))
  # Cutpoints that do not match make the structure general
  d2 <- design_kin1(R, list(
    path_kin1(region = list(X1 = c(0, Inf), X2 = c(0, Inf)),
              tests = c(Y3 = 1.96)),
    path_kin1(region = list(X1 = c(-Inf, 0)), tests = c(Y1 = 1.96)),
    path_kin1(region = list(X2 = c(-Inf, -1), X1 = c(0, Inf)),
              tests = c(Y2 = 1.96))))
  expect_identical(d2$structure$type, "general")
  # All decision statistics above their cutpoints (Section 4.1)
  s <- c("X1", "X2", "Y", "Z")
  R <- matrix(c(1, 0.4, 0.6, 0.3, 0.4, 1, 0.5, 0.25, 0.6, 0.5, 1, NA, 0.3,
                0.25, NA, 1), 4, dimnames = list(s, s))
  rect <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
  d <- design_kin1(R, list(path_kin1(rect, tests = c(Z = 1.96)),
                           path_kin1(rect, complement = TRUE,
                                     tests = c(Y = 1.96))))
  expect_identical(d$structure$type, "rectangle")
  expect_identical(d$structure$order, c(2L, 1L))
  # A complement of one one-sided interval is the opposite interval
  d <- design_kin1(corr_xyz(), list(
    path_kin1(region = list(X = c(1.5, Inf)), complement = TRUE,
              tests = c(Y = 1.96)),
    path_kin1(region = list(X = c(1.5, Inf)), tests = c(Z = 1.96))))
  expect_identical(d$structure$type, "cutpoints")
  expect_identical(d$structure$order, c(1L, 2L))
})

test_that("invalid designs are rejected", {
  R <- corr_xyz()
  expect_error(design_kin1(unname(R), two_paths()), "names")
  R2 <- R
  R2["X", "Y"] <- 0.5
  expect_error(design_kin1(R2, two_paths()), "symmetric")
  R3 <- R
  diag(R3)[1] <- 0.9
  expect_error(design_kin1(R3, two_paths()), "symmetric")
  expect_error(design_kin1(R, list(1, 2)), "path_kin1")
  expect_error(design_kin1(R, list(path_kin1(tests = c(W = 2)))),
               "not in 'corr': W")
  expect_error(design_kin1(R, list(path_kin1(tests = c(Y = 2, Z = 2)))),
               "NA in 'corr'")
  R4 <- R
  R4["Y", "Z"] <- R4["Z", "Y"] <- -0.99
  R4["X", "Y"] <- R4["Y", "X"] <- 0.9
  R4["X", "Z"] <- R4["Z", "X"] <- 0.9
  expect_error(design_kin1(R4, list(path_kin1(list(X = c(0, Inf)),
                                              tests = c(Y = 2, Z = 2)))),
               "not positive definite")
  expect_error(design_kin1(R, two_paths()[c(1, 1)]), "overlap")
  expect_error(design_kin1(R, list(
    path_kin1(list(X = c(-Inf, 1)), tests = c(Y = 2)),
    path_kin1(list(X = c(0.5, Inf)), tests = c(Z = 2)))), "overlap")
  expect_error(design_kin1(R, list(
    path_kin1(list(X = c(0, 1)), complement = TRUE, tests = c(Y = 2)),
    path_kin1(list(X = c(-1, 0.5)), tests = c(Z = 2)))), "overlap")
  expect_error(design_kin1(R, list(
    path_kin1(list(X = c(0, 1)), complement = TRUE, tests = c(Y = 2)),
    path_kin1(list(X = c(2, 3)), complement = TRUE, tests = c(Z = 2)))),
    "At most one path")
  expect_error(design_kin1(R, two_paths(), mean = c(1, 2)), "'mean'")
  expect_error(design_kin1(R, two_paths(), mean = c(W = 1)), "'mean'")
  expect_error(design_kin1(R, two_paths(), mean = NA), "'mean'")
})

test_that("touching intervals and a complement inside are allowed", {
  R <- corr_xyz()
  expect_s3_class(design_kin1(R, list(
    path_kin1(list(X = c(0, 1)), complement = TRUE, tests = c(Y = 2)),
    path_kin1(list(X = c(0.2, 0.5)), tests = c(Z = 2)))), "design_kin1")
  expect_s3_class(design_kin1(R, list(
    path_kin1(list(X = c(-Inf, 0)), tests = c(Y = 2)),
    path_kin1(list(X = c(1, Inf)), tests = c(Z = 2)))), "design_kin1")
})

test_that("a graph sets the boundaries of the first step", {
  des <- jin21_design()
  q1 <- qnorm(1 - 0.025 / 2)
  expect_identical(des$graph, graph_g1())
  expect_equal(des$paths$expand_none$tests, c(Y1 = q1, Y2 = q1),
               tolerance = 1e-15)
  expect_equal(des$paths$expand_H1_H2$tests, c(Z1 = q1, Z2 = q1),
               tolerance = 1e-15)
  des2 <- jin21_design(graph_g2())
  expect_equal(des2$paths$expand_none$tests, c(Y1 = qnorm(0.975), Y2 = Inf),
               tolerance = 1e-15)
  expect_null(design_kin1(corr_xyz(), two_paths())$graph)
})

test_that("invalid designs with a graph are rejected", {
  r <- corr_pairs(c("X", "Y1", "Y2", "Z1"),
                  c(X.Y1 = 0.6, X.Y2 = 0.5, X.Z1 = 0.4, Y1.Y2 = 0.3))
  stay <- path_kin1(list(X = c(-Inf, 1)), tests = c(Y1 = NA, Y2 = NA),
                    hypothesis = c("H1", "H2"))
  go <- path_kin1(list(X = c(1, Inf)), tests = c(Z1 = NA), hypothesis = "H1")
  expect_error(design_kin1(r, list(stay, go)), "only in a design with a graph")
  expect_error(design_kin1(r, list(stay, go), graph = list()), "'graph'")
  expect_error(design_kin1(r, list(stay, path_kin1(list(X = c(1, Inf)),
                                                   tests = c(Z1 = 2),
                                                   hypothesis = "H1")),
                           graph = graph_g1()), "must be NA")
  expect_error(design_kin1(r, list(stay, path_kin1(list(X = c(1, Inf)),
                                                   tests = c(Z1 = NA),
                                                   hypothesis = "H3")),
                           graph = graph_g1()), "not in the graph: H3")
  expect_error(design_kin1(r, list(path_kin1(list(X = c(-Inf, 1)),
                                             tests = c(Y1 = NA, Y2 = NA),
                                             hypothesis = c("H1", "H1")),
                                   go), graph = graph_g1()),
               "one statistic")
  expect_error(design_kin1(r, list(go), graph = graph_g1()),
               "not tested: H2")
})
