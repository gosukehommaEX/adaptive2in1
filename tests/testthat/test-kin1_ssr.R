test_that("path_kin1() stores the re-estimation and checks its inputs", {
  s <- ssr_2in1("li2024", n_max = 330, n_interim = 80)
  p <- path_kin1(list(X = c(0, Inf)), tests = c(Z = 2), n = 200, ssr = s,
                 interim = "Z1")
  expect_s3_class(p[["ssr"]], "ssr_2in1")
  expect_identical(p[["interim"]], "Z1")
  q <- path_kin1(list(X = c(0, Inf)), tests = c(Z = 2), n = 200)
  expect_null(q[["ssr"]])
  expect_null(q[["interim"]])
  reg <- list(X = c(0, Inf))
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 200, ssr = s),
               "'interim'")
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 200, interim = "Z1"),
               "'interim'")
  expect_error(path_kin1(reg, tests = c(Z = 2), ssr = s, interim = "Z1"),
               "'n'")
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 400, ssr = s,
                         interim = "Z1"), "'n'")
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 50, ssr = s,
                         interim = "Z1"), "'n'")
  expect_error(path_kin1(reg, tests = c(Z = 2, W = 2), n = 200, ssr = s,
                         interim = "Z1"), "one")
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 200, ssr = s,
                         interim = "X"), "'interim'")
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 200, ssr = s,
                         interim = "Z1", complement = TRUE), "complement")
  expect_error(path_kin1(reg, tests = c(Z = 2), n = 200, ssr = list(1),
                         interim = "Z1"), "'ssr'")
})

test_that("paths_enrich() passes the re-estimation to the paths", {
  b <- qnorm(0.975)
  tst <- list(phase2_full = c(YF = b), phase2_sub = c(YS = b),
              phase3_full = c(ZF = b), phase3_sub = c(ZS = b))
  s <- ssr_2in1("li2024", n_max = 330, n_interim = 80)
  p <- paths_enrich(0, tests = tst, n = c(phase3_full = 200),
                    ssr = list(phase3_full = s),
                    interim = c(phase3_full = "Z1F"))
  expect_identical(p[["phase3_full"]][["interim"]], "Z1F")
  expect_null(p[["phase3_sub"]][["ssr"]])
  expect_error(paths_enrich(0, tests = tst, ssr = s, interim = "Z1F"),
               "'ssr'")
  expect_error(paths_enrich(0, tests = tst, n = c(phase3_full = 200),
                            ssr = list(phase3_full = s)), "'interim'")
  expect_error(paths_enrich(0, tests = tst, interim = c(phase3_full = "Z")),
               "'interim'")
})

test_that("a path with re-estimation equals design_2in1() with li2024", {
  des <- design_2in1(y = endpoint_tte(hr = 0.55),
                     z = endpoint_tte(hr = 0.617),
                     x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
                     n = c(120, 118, 180), cutpoint = 2.206,
                     stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                     ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
  ref <- oc_2in1(des)
  s <- c("X", "Y", "Z1", "Z")
  R <- matrix(NA_real_, 4, 4, dimnames = list(s, s))
  diag(R) <- 1
  R["X", "Y"] <- R["Y", "X"] <- des[["corr"]][["xy"]]
  R["X", "Z1"] <- R["Z1", "X"] <- des[["ssr"]][["corr_xz1"]]
  k <- design_kin1(R, list(
    phase2 = path_kin1(list(X = c(-Inf, des[["cutpoint_z"]])),
                       tests = c(Y = des[["crit"]][1]), n = des[["n"]][2]),
    phase3 = path_kin1(list(X = c(des[["cutpoint_z"]], Inf)),
                       tests = c(Z = des[["crit"]][2]), n = des[["n"]][3],
                       ssr = des[["ssr"]], interim = "Z1")),
    mean = c(X = des[["mean"]][["x"]], Y = des[["mean"]][["y"]],
             Z = des[["mean"]][["z"]]))
  ok <- oc_2in1(k)
  expect_equal(ok[["paths"]][["prob"]][2], ref[["prob_expand"]],
               tolerance = 1e-8)
  expect_equal(ok[["paths"]][["reject"]][2], ref[["power_phase3"]],
               tolerance = 1e-8)
  expect_equal(ok[["paths"]][["n"]][2], ref[["expected_n_phase3"]],
               tolerance = 1e-8)
})

test_that("the type I error rate and Cmin of Tian et al. (2025)", {
  null <- c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0, ZS = 0)
  # Independent Python implementation (adaptive quadrature)
  expect_equal(oc_2in1(tian_design(), theta = null)[["power"]],
               0.02346413345439405, tolerance = 1e-9)
  expect_equal(cmin_2in1(tian_design(), interval = c(-2, 2)),
               -0.2964158577708561, tolerance = 1e-6)
})

test_that("n_max equal to the planned size gives the fixed design", {
  th <- c(XF = 1, XS = 1.5, YF = 1, YS = 1.5, ZF = 2.5, ZS = 3)
  o1 <- oc_2in1(tian_design(0.2, 0.7, nmax = c(200, 110)), theta = th)
  expect_equal(o1[["paths"]][["n"]][3:4], c(200, 110))
  d0 <- tian_design(0.2, 0.7)
  R <- d0[["corr"]][c("XF", "XS", "YF", "YS", "ZF", "ZS"),
                    c("XF", "XS", "YF", "YS", "ZF", "ZS")]
  R["XF", "ZF"] <- R["ZF", "XF"] <- 0.5 * sqrt(80 / 200)
  R["XS", "ZF"] <- R["ZF", "XS"] <- sqrt(0.5) * 0.5 * sqrt(80 / 200)
  R["XS", "ZS"] <- R["ZS", "XS"] <- 0.5 * sqrt(40 / 110)
  R["XF", "ZS"] <- R["ZS", "XF"] <- sqrt(0.5) * 0.5 * sqrt(40 / 110)
  b <- qnorm(0.975)
  f <- design_kin1(R, paths_enrich(0.2, 0.7, tests = list(
    phase2_full = c(YF = b), phase2_sub = c(YS = b),
    phase3_full = c(ZF = b), phase3_sub = c(ZS = b))))
  o0 <- oc_2in1(f, theta = th)
  expect_equal(o1[["paths"]][["prob"]], o0[["paths"]][["prob"]],
               tolerance = 1e-8)
  expect_equal(o1[["paths"]][["reject"]], o0[["paths"]][["reject"]],
               tolerance = 1e-8)
})

test_that("simulation agrees with the normal theory", {
  th <- c(XF = 1, XS = 1.5, YF = 1, YS = 1.5, ZF = 2, ZS = 2.5)
  des <- tian_design(0.5, 1)
  on <- oc_2in1(des, theta = th)
  os <- oc_2in1(des, theta = th, method = "simulation", nsim = 2e4,
                seed = 11)
  z <- z_mc(os[["paths"]][["reject"]], os[["mc_se"]][["paths"]][["reject"]],
            on[["paths"]][["reject"]])
  expect_true(all(z[is.finite(z)] < 4))
  expect_true(all(os[["paths"]][["n"]][3:4] >= c(200, 110)))
})

test_that("a design with re-estimation is checked and printed", {
  des <- tian_design()
  expect_output(print(des),
                "Sample size re-estimation \\(li2024\\) from Z1F")
  expect_error(design_kin1(des[["corr"]], des[["paths"]][3],
                           graph = graph_2in1(c(H = 1), matrix(0, 1, 1,
                             dimnames = list("H", "H")))),
               "re-estimation")
})
