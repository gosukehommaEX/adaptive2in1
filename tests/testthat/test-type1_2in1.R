# Expected values were computed independently in Python (quadrature).
test_that("same endpoint gives a single type I error rate", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  t1 <- type1_2in1(des)
  expect_equal(t1$type1, 0.017468626860872895, tolerance = 1e-9)
  expect_null(t1$curve)
  expect_true(t1$condition)
})

test_that("a nuisance effect on X is handled over the standardized cutpoint", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
                     x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                     cutpoint = 1.5, stat_corr = c(xy = 0.4, xz = 0.3))
  t1 <- type1_2in1(des, shift = c(0.5, 1.5))
  expect_equal(t1$curve$type1, c(0.022563245716807213, 0.02329202681024254),
               tolerance = 1e-9)
  expect_lte(t1$max_type1, 0.025)
  expect_equal(type1_2in1(des, shift = c(-30, 30))$max_type1, 0.025,
               tolerance = 1e-9)
})

test_that("the type I error rate exceeds alpha when the condition fails", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 400), cutpoint = 1,
                     stat_corr = c(xy = 0.3, xz = 0.6))
  t1 <- type1_2in1(des, shift = 1)
  expect_false(t1$condition)
  expect_equal(t1$curve$type1, 0.03271454111618031, tolerance = 1e-9)
  expect_error(type1_2in1(des, shift = NA), "'shift'")
})

# Expected values computed independently in Python (exact_binary.py).
test_that("exact type I error rate for binary endpoints", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.5, p_ctl = 0.3),
                     n = c(10, 20, 45), cutpoint = 0.1,
                     cutpoint_scale = "effect", allocation = 0.6,
                     alpha = c(0.05, 0.025))
  t1 <- type1_2in1(des, method = "exact", test = "chisq",
                   p_grid = c(0.2, 0.5))
  expect_equal(t1$curve$type1, c(0.020364874518492553, 0.02414041520901833),
               tolerance = 1e-12)
  expect_equal(t1$max_type1, 0.02414041520901833, tolerance = 1e-12)
  expect_equal(t1$p_at_max, 0.5)
  expect_true(is.na(t1$shift_at_max))
  expect_true(is.na(t1$condition))
  t1_w <- type1_2in1(des, method = "exact", p_grid = c(0.2, 0.5))
  expect_equal(t1_w$curve$type1, c(0.038867078915814576, 0.027788543053020476),
               tolerance = 1e-12)
  expect_error(type1_2in1(des, method = "exact", p_grid = 2), "'p_grid'")
})

test_that("exact test size counts tied statistics as equally extreme", {
  # Table 2 of Homma and Yoshida (2026), pi1 = 0.3, C = 0.30; the article
  # reports 0.0197 for both tests, computed with tied tables ordered by
  # adaptive2in1binary. Expected values computed independently in Python.
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(38, 76, 126), cutpoint = 0.3,
                     cutpoint_scale = "effect")
  expect_equal(type1_2in1(des, method = "exact", test = "zpool")$max_type1,
               0.019129052175094034, tolerance = 1e-12)
  expect_equal(type1_2in1(des, method = "exact",
                          test = "boschloo")$max_type1,
               0.01905176759101658, tolerance = 1e-12)
})

test_that("exact test size reproduces Homma and Yoshida (2026), Table 2", {
  # pi1 = 0.1, C = 0.15: test size of the Boschloo test 0.0195
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(14, 52, 126), cutpoint = 0.15,
                     cutpoint_scale = "effect")
  t1 <- type1_2in1(des, method = "exact", test = "boschloo")
  expect_equal(round(t1$max_type1, 4), 0.0195)
  expect_lte(t1$max_type1, 0.025)
})

# Bai and Deng (2019): with X, Y and Z the same endpoint, the weighted test
# keeps the type I error rate at alpha for any cutpoint.
test_that("the weighted test keeps the level", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw")
  t1 <- type1_2in1(des)
  expect_equal(t1$type1, 0.025, tolerance = 1e-9)
  expect_true(t1$condition)
  expect_error(type1_2in1(des, method = "exact"), "not available")
  des_s <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = 800))
  expect_true(is.na(type1_2in1(des_s)$condition))
})

# Designs created by design_kin1(). Expected values were computed
# independently in Python: three-dimensional probabilities by quadrature
# with the bivariate normal distribution from Owen's T function; decisions
# over time by the recursive numerical integration of group sequential
# designs (Simpson's rule, grid step 0.004); the case study of Fan et al.
# (2020) by scipy (Genz quasi-Monte Carlo), hence the tolerance of 1e-7.
test_that("a general design reproduces the 2-in-1 design", {
  r <- corr_2in1(data.frame(name = c("X", "Y", "Z"), endpoint = "A",
                            info = c(100, 200, 600)))
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 1.5)), tests = c(Y = qnorm(0.975))),
    path_kin1(list(X = c(1.5, Inf)), tests = c(Z = qnorm(0.975)))))
  t1 <- type1_2in1(des, shift = c(-1, 0))
  expect_s3_class(t1, "type1_kin1")
  expect_equal(t1$type1, 0.017468626860872895, tolerance = 1e-9)
  expect_equal(t1$curve$X, c(-1, 0))
  expect_equal(t1$max_type1, max(t1$curve$type1))
  expect_equal(t1$alpha_paths, c(path1 = 0.025, path2 = 0.025),
               tolerance = 1e-12)
  expect_true(all(t1$condition$holds))
  expect_equal(nrow(type1_2in1(des)$curve), 101)
  expect_equal(type1_2in1(des, shift = -30)$max_type1, 0.025,
               tolerance = 1e-9)
})

test_that("the counterexample of Fan et al. (2020) inflates the level", {
  r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                  c(X.Y = 0.86, X.Z1 = 0.86, X.Z2 = 0.86, Z1.Z2 = 0.74))
  fan <- function(w, b2) {
    design_kin1(r, list(
      path_kin1(list(X = c(-Inf, 2.35)), tests = c(Y = w)),
      path_kin1(list(X = c(2.35, Inf)), tests = c(Z1 = qnorm(0.98),
                                                   Z2 = b2))))
  }
  # Boundary of Z2 for a joint level of 2.5% with Z1 at 2%
  b2 <- 2.354181676539926
  t_bonf <- type1_2in1(fan(qnorm(0.975), qnorm(0.995)), shift = 0)
  t_joint <- type1_2in1(fan(qnorm(0.975), b2), shift = 0)
  expect_equal(t_bonf$type1, 0.02519779953189661, tolerance = 1e-9)
  expect_equal(t_joint$type1, 0.025648323118186142, tolerance = 1e-9)
  expect_equal(t_joint$alpha_paths[[2]], 0.025, tolerance = 1e-9)
  expect_false(any(t_bonf$condition$holds))
  # Fan's remedy: the boundary of Y not below that of Z1
  t_bonf_w <- type1_2in1(fan(qnorm(0.98), qnorm(0.995)), shift = 0)
  t_joint_w <- type1_2in1(fan(qnorm(0.98), b2), shift = 0)
  expect_equal(t_bonf_w$type1, 0.02074996129327878, tolerance = 1e-9)
  expect_equal(t_joint_w$type1, 0.021200484879568313, tolerance = 1e-9)
  cond <- t_joint_w$condition
  expect_true(cond$holds[cond$condition == "fan"])
  expect_equal(cond$bound[cond$condition == "fan"], 0.025, tolerance = 1e-9)
})

test_that("the case study of Fan et al. (2020) matches independent values", {
  des <- fan_case_study()
  t1 <- type1_2in1(des, shift = 0)
  # At the design mean of X (the means of the test statistics are zero)
  expect_equal(t1$type1, 0.024856546190196616, tolerance = 1e-7)
  expect_equal(t1$curve$type1, 0.011612875877829693, tolerance = 1e-7)
})

test_that("decisions over time match Chen et al. (2020, Figure 2)", {
  kin1_over_time <- function(K, rho, cut) {
    xs <- paste0("X", seq_len(K - 1))
    ys <- paste0("Y", seq_len(K))
    st <- c(xs, ys)
    r <- matrix(NA_real_, length(st), length(st), dimnames = list(st, st))
    diag(r) <- 1
    for (i in 1:K) for (j in 1:K) {
      if (i < j) {
        r[ys[i], ys[j]] <- r[ys[j], ys[i]] <- sqrt(i / j)
        if (j < K) r[xs[i], xs[j]] <- r[xs[j], xs[i]] <- sqrt(i / j)
      }
      if (i <= j && i < K) {
        r[xs[i], ys[j]] <- r[ys[j], xs[i]] <- rho * sqrt(i / j)
      }
    }
    paths <- lapply(1:K, function(k) {
      reg <- list()
      for (i in seq_len(k - 1)) reg[[xs[i]]] <- c(cut[i], Inf)
      if (k < K) reg[[xs[k]]] <- c(-Inf, cut[k])
      path_kin1(reg, tests = setNames(qnorm(0.975), ys[k]))
    })
    design_kin1(r, paths)
  }
  F_K <- function(K, rho, cut) {
    t1 <- type1_2in1(kin1_over_time(K, rho, cut),
                     shift = data.frame(X1 = 0))
    # K = 2 has a single decision: the structure "cutpoints"
    cond <- if (K == 2) "nested" else "nested_over_time"
    expect_true(t1$condition$holds[t1$condition$condition == cond])
    t1$type1
  }
  f05 <- vapply(2:5, function(K) F_K(K, 0.5, rep(0, K - 1)), numeric(1))
  f09 <- vapply(2:5, function(K) F_K(K, 0.9, 0.5 * seq_len(K - 1) / K),
                numeric(1))
  expect_identical(kin1_over_time(3, 0.5, c(0, 0))$structure$type,
                   "sequential")
  expect_equal(f05, c(0.022550103752546766, 0.020834740151461275,
                     0.01958869924706903, 0.018633881706492245),
               tolerance = 1e-9)
  expect_equal(f09, c(0.023492959262622536, 0.021851893469695793,
                     0.020464922183216556, 0.01931075615154172),
               tolerance = 1e-9)
  # Figure 2: the type I error rate decreases with K and stays below alpha
  expect_true(all(diff(f05) < 0) && all(diff(f09) < 0))
  expect_true(all(c(f05, f09) <= 0.025))
})

test_that("a common correlation inflates the level (Chen et al., 2020)", {
  # Figure A.2: K = 2, all correlations 0.5, cutpoint 2, Bonferroni
  st <- c("X", "Y", "Z1", "Z2")
  r <- matrix(0.5, 4, 4, dimnames = list(st, st))
  diag(r) <- 1
  bz <- qnorm(1 - 0.0125)
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 2)), tests = c(Y = qnorm(0.975))),
    path_kin1(list(X = c(2, Inf)), tests = c(Z1 = bz, Z2 = bz))))
  t1 <- type1_2in1(des, shift = 0)
  expect_equal(t1$type1, 0.02524305918065174, tolerance = 1e-12)
  expect_gt(t1$type1, 0.025)
})

test_that("the conditions of Zhang et al. (2024) are checked", {
  zhang <- function(delta1, rx2, a1, c2) {
    r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                    c(X.Y = sqrt(0.5), X.Z1 = delta1 * sqrt(1 / 3),
                      X.Z2 = rx2, Z1.Z2 = sqrt(0.75)))
    des <- design_kin1(r, list(
      path_kin1(list(X = c(-Inf, 0.5)), tests = c(Y = qnorm(0.975))),
      path_kin1(list(X = c(0.5, Inf)), tests = c(Z1 = qnorm(1 - a1),
                                                  Z2 = c2))))
    t1 <- type1_2in1(des, shift = 0)
    list(type1 = t1$type1,
         holds = setNames(t1$condition$holds, t1$condition$condition))
  }
  # Boundaries of Z2 computed in Python
  f1 <- zhang(1, 0.6, 0.005, 1.9747914552337436)
  f2 <- zhang(1, 0.72, 0.001, 1.9606061127190426)
  f3 <- zhang(0.6, 0.5, 0.01, 2.0155259604811717)
  expect_equal(f1$type1, 0.02311222381911099, tolerance = 1e-9)
  expect_equal(f2$type1, 0.025182167052774762, tolerance = 1e-9)
  expect_equal(f3$type1, 0.020169191162724143, tolerance = 1e-9)
  # Condition (2.6) holds for rho_x2 in [0.296, 0.704] with delta1 = 1
  expect_identical(f1$holds[c("nested", "equality_2.14", "fan")],
                   c(nested = TRUE, equality_2.14 = FALSE, fan = FALSE))
  expect_false(any(f2$holds))
  expect_identical(f3$holds[c("nested", "equality_2.14")],
                   c(nested = TRUE, equality_2.14 = TRUE))
})

test_that("a region and its complement are handled", {
  r <- corr_pairs(c("X1", "X2", "Y", "Z"),
                  c(X1.X2 = 0.4, X1.Y = 0.6, X2.Y = 0.5, X1.Z = 0.3,
                    X2.Z = 0.25))
  reg <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
  des <- design_kin1(r, list(
    path_kin1(reg, complement = TRUE, tests = c(Y = qnorm(0.975))),
    path_kin1(reg, tests = c(Z = qnorm(0.975)))),
    mean = c(X1 = 0.5, X2 = -0.2))
  t1 <- type1_2in1(des)
  expect_equal(t1$type1, 0.018150846379647603, tolerance = 1e-10)
  expect_equal(nrow(t1$curve), 17^2)
  expect_named(t1$curve, c("X1", "X2", "type1"))
  expect_lte(t1$max_type1, 0.025)
  cond <- t1$condition
  expect_true(cond$holds[cond$condition == "nested_rectangle"])
  t2 <- type1_2in1(des, shift = data.frame(X2 = c(-1, 0)))
  expect_equal(t2$curve$X2, c(-1, 0))
  expect_equal(t2$mean_at_max[["X1"]], 0.5)
})

test_that("a test without alpha spent equals no test", {
  r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                  c(X.Y = 0.5, X.Z1 = 0.3, X.Z2 = 0.25, Z1.Z2 = 0.8))
  b <- bound_2in1(c(300, 400), spending = c(0, 0.025))
  des_gs <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 1)), tests = c(Y = qnorm(0.975))),
    path_kin1(list(X = c(1, Inf)), tests = c(Z1 = b[1], Z2 = b[2]))))
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 1)), tests = c(Y = qnorm(0.975))),
    path_kin1(list(X = c(1, Inf)), tests = c(Z2 = qnorm(0.975)))))
  expect_equal(type1_2in1(des_gs, shift = 0.5)$curve,
               type1_2in1(des, shift = 0.5)$curve, tolerance = 1e-12)
})

test_that("invalid inputs for a general design are rejected", {
  r <- corr_pairs(c("X", "Y", "Z"), c(X.Y = 0.4, X.Z = 0.3))
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 1.5)), tests = c(Y = 2)),
    path_kin1(list(X = c(1.5, Inf)), tests = c(Z = 2))))
  expect_error(type1_2in1(des, method = "exact"), "only")
  expect_error(type1_2in1(des, shift = data.frame(Y = 1)), "'shift'")
  expect_error(type1_2in1(des, shift = c(0, NA)), "'shift'")
})

# Designs with a graph; expected values from Python as in test-oc_2in1.R.
test_that("the type I error rate with a graph matches Jin and Zhang (2021)", {
  t1 <- type1_2in1(jin21_design())
  expect_equal(t1$type1, 0.012730491569670876 + 0.007517050462540781,
               tolerance = 1e-12)
  expect_equal(t1$max_type1, 0.024208653915233434, tolerance = 1e-12)
  expect_equal(unname(t1$mean_at_max), -5)
  expect_identical(t1$condition$condition, "graph_hypotheses")
  expect_true(t1$condition$holds)
  expect_equal(t1$condition$bound, 0.025)
  expect_lte(t1$max_type1, t1$condition$bound)
  # corr(X, Z1) above corr(X, Y1) = 0.8
  t2 <- type1_2in1(jin21_design(rxz1 = 0.85), shift = 0)
  expect_false(t2$condition$holds)
})

test_that("the type I error rate with two arms matches Jin and Zhang (2022)", {
  t1 <- type1_2in1(jin22_design(), shift = data.frame(X1 = 0, X2 = 0))
  expect_lt(abs(t1$type1 - (0.004709725658707753 + 0.0020697467503299066 +
                              0.006420832729492981 + 0.00550022945462085)),
            1e-7)
  expect_true(t1$condition$holds)
  expect_equal(t1$condition$bound, 0.025)
})

test_that("the condition with a graph covers its shapes only", {
  r <- corr_pairs(c("X", "Y", "W", "Z"),
                  c(X.Y = 0.6, X.W = 0.5, X.Z = 0.4, Y.W = 0.3, W.Z = 0.3))
  one <- graph_2in1(c(H = 1), matrix(0, 1, 1))
  # Three statistics for one hypothesis: not available
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 0)), tests = c(Y = NA), hypothesis = "H"),
    path_kin1(list(X = c(0, 1)), tests = c(W = NA), hypothesis = "H"),
    path_kin1(list(X = c(1, Inf)), tests = c(Z = NA), hypothesis = "H")),
    graph = one)
  expect_identical(nrow(type1_2in1(des, shift = 0)$condition), 0L)
  # One statistic on all paths for H2, two separated by X for H1
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 0)), tests = c(Y = NA, W = NA),
              hypothesis = c("H1", "H2")),
    path_kin1(list(X = c(0.5, Inf)), tests = c(Z = NA, W = NA),
              hypothesis = c("H1", "H2"))), graph = graph_g1())
  expect_true(type1_2in1(des, shift = 0)$condition$holds)
  # Overlapping intervals of the two statistics: not available
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 0)), tests = c(Z = NA), hypothesis = "H"),
    path_kin1(list(X = c(0, 1)), tests = c(Y = NA), hypothesis = "H"),
    path_kin1(list(X = c(1, Inf)), tests = c(Z = NA), hypothesis = "H")),
    graph = one)
  expect_identical(nrow(type1_2in1(des, shift = 0)$condition), 0L)
  # The complement of a one-sided interval is the opposite interval
  des <- design_kin1(r, list(
    path_kin1(list(X = c(1, Inf)), complement = TRUE, tests = c(Y = NA),
              hypothesis = "H"),
    path_kin1(list(X = c(1, Inf)), tests = c(Z = NA), hypothesis = "H")),
    graph = one)
  expect_true(type1_2in1(des, shift = 0)$condition$holds)
  # The complement of a rectangle: not available
  r2 <- corr_pairs(c("X1", "X2", "Y", "Z"),
                   c(X1.X2 = 0.4, X1.Y = 0.6, X2.Y = 0.5, X1.Z = 0.3,
                     X2.Z = 0.25))
  reg <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
  des <- design_kin1(r2, list(
    path_kin1(reg, complement = TRUE, tests = c(Y = NA), hypothesis = "H"),
    path_kin1(reg, tests = c(Z = NA), hypothesis = "H")), graph = one)
  expect_identical(nrow(type1_2in1(des, shift = data.frame(X1 = 0))$condition),
                   0L)
})
