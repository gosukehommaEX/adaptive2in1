b <- qnorm(0.975)
tst <- list(phase2_full = c(YF = b), phase2_sub = c(YS = b),
            phase3_full = c(ZF = b), phase3_sub = c(ZS = b))

test_that("the four paths have the regions of Wu and Lin (2024)", {
  p <- paths_enrich(0.5, 1, tests = tst,
                    n = c(phase2_full = 200, phase3_sub = 300))
  expect_named(p, c("phase2_full", "phase2_sub", "phase3_full",
                    "phase3_sub"))
  expect_true(all(vapply(p, inherits, logical(1), "path_kin1")))
  expect_equal(p[["phase2_full"]][["region"]],
               list(XF = c(-Inf, 0.5), XS = c(-Inf, 1)))
  expect_equal(p[["phase2_sub"]][["region"]],
               list(XF = c(-Inf, 0.5), XS = c(1, Inf)))
  expect_equal(p[["phase3_full"]][["region"]],
               list(XF = c(0.5, Inf), XS = c(-Inf, 1)))
  expect_equal(p[["phase3_sub"]][["region"]],
               list(XF = c(0.5, Inf), XS = c(1, Inf)))
  expect_equal(p[["phase2_full"]][["n"]], 200)
  expect_true(is.na(p[["phase2_sub"]][["n"]]))
  expect_equal(p[["phase3_sub"]][["tests"]], c(ZS = b))
})

test_that("two subgroup cutpoints and Inf give the variants", {
  p <- paths_enrich(0, c(1, 2), tests = tst)
  expect_equal(p[["phase2_sub"]][["region"]][["XS"]], c(1, Inf))
  expect_equal(p[["phase3_sub"]][["region"]][["XS"]], c(2, Inf))
  # Figure 1(b): no subgroup in Phase 2
  pb <- paths_enrich(0, c(Inf, 1), tests = tst[-2])
  expect_named(pb, c("phase2_full", "phase3_full", "phase3_sub"))
  expect_equal(pb[["phase2_full"]][["region"]], list(XF = c(-Inf, 0)))
  # Figure 1(c): no subgroup in Phase 3
  pc <- paths_enrich(0, c(1, Inf), tests = tst)
  expect_named(pc, c("phase2_full", "phase2_sub", "phase3_full"))
  expect_equal(pc[["phase3_full"]][["region"]], list(XF = c(0, Inf)))
  # Other names of the decision statistics
  px <- paths_enrich(0, tests = tst, x = c("A", "B"))
  expect_named(px[["phase3_sub"]][["region"]], c("A", "B"))
})

test_that("the paths cover the space without overlap in design_kin1()", {
  d <- wu_design(0.5, 0.7, 0.5, 0.7, c = 0.9)
  oc <- oc_2in1(d)
  expect_equal(sum(oc[["paths"]][["prob"]]), 1, tolerance = 1e-12)
  expect_equal(oc[["prob_no_path"]], 0)
})

test_that("corr_2in1() with corr(XF, ZS) gives equations (2) to (4)", {
  tau <- 0.3
  t <- 0.5
  rxy <- 0.7
  rxz <- 0.4
  R <- wu_design(tau, t, rxz, rxy)[["corr"]]
  expect_equal(R["XF", "XS"], sqrt(tau))
  expect_equal(R["XS", "YS"], rxy)
  expect_equal(R["XF", "YF"], rxy)
  expect_equal(R["XS", "YF"], sqrt(tau) * rxy)
  expect_equal(R["XF", "YS"], sqrt(tau) * rxy)
  expect_equal(R["XS", "ZS"], rxz * sqrt(t))
  expect_equal(R["XF", "ZF"], rxz * sqrt(t))
  expect_equal(R["XS", "ZF"], rxz * sqrt(tau * t))
  expect_equal(R["XF", "ZS"], rxz * sqrt(tau * t))
})

test_that("invalid inputs are rejected", {
  expect_error(paths_enrich(Inf, tests = tst), "'cutpoint'")
  expect_error(paths_enrich(0, -Inf, tests = tst), "'cutpoint_sub'")
  expect_error(paths_enrich(0, c(1, 2, 3), tests = tst), "'cutpoint_sub'")
  expect_error(paths_enrich(0, tests = tst[-1]), "'tests'")
  expect_error(paths_enrich(0, tests = c(tst, list(other = c(W = 1)))),
               "'tests'")
  expect_error(paths_enrich(0, tests = tst, n = c(other = 1)), "'n'")
  expect_error(paths_enrich(0, tests = tst, x = c("XF", "XF")), "'x'")
})
