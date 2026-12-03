# Expected values were computed independently in Python: the bivariate normal
# probabilities by one-dimensional quadrature (scipy.integrate.quad).
test_that("continuous endpoint matches independent values", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  oc <- oc_2in1(des)
  # Exact names (the $ operator would hide a partially matching name)
  expect_named(unclass(oc)[1:5], c("prob_expand", "power_phase2",
                                   "power_phase3", "power", "expected_n"))
  expect_equal(oc[["prob_expand"]], 0.5, tolerance = 1e-12)
  expect_equal(oc[["expected_n"]], 400)
  expect_equal(oc$power_phase2, 0.15910081264437403, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.4924593718141581, tolerance = 1e-9)
  expect_equal(oc$power, 0.6515601844585321, tolerance = 1e-9)
  expect_equal(oc$expected_n, 400)
  null <- oc_2in1(des, theta = c(x = 0, y = 0, z = 0))
  expect_equal(null$power, 0.017468626860872895, tolerance = 1e-9)
  expect_equal(null$expected_n, 226.72288050754324, tolerance = 1e-9)
})

test_that("binary and time-to-event endpoints match independent values", {
  des_b <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                       n = c(80, 160, 400), cutpoint = 0.1,
                       cutpoint_scale = "effect")
  oc_b <- oc_2in1(des_b)
  expect_equal(oc_b$prob_expand, 0.6856831540015584, tolerance = 1e-9)
  expect_equal(oc_b$power, 0.7077768849039507, tolerance = 1e-9)
  des_t <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                       cutpoint = 1, alpha = c(0.025, 0.0125))
  oc_t <- oc_2in1(des_t)
  expect_equal(oc_t$power_phase2, 0.06648690774314861, tolerance = 1e-9)
  expect_equal(oc_t$power_phase3, 0.686052963343816, tolerance = 1e-9)
  expect_equal(oc_t$expected_n, 333.78671160289394, tolerance = 1e-9)
})

test_that("simulation agrees with the normal approximation", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  sim <- oc_2in1(des, method = "simulation", nsim = 4000, seed = 1)
  expect_lt(abs(sim$power - 0.6515601844585321), 4 * sim$mc_se[["power"]])
  expect_lt(abs(sim$prob_expand - 0.5), 4 * sim$mc_se[["prob_expand"]])
  expect_error(oc_2in1(des, theta = c(y = 0), method = "simulation"),
               "theta")
})

test_that("invalid inputs are rejected", {
  expect_error(oc_2in1(1), "design_2in1")
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(oc_2in1(des, theta = c(a = 1)), "'theta'")
})

# Expected values for method = "exact" were computed independently in Python
# by enumerating all numbers of responders, with the p-values of the
# unconditional tests from their definition (tied tables count as at least
# as extreme; Homma and Yoshida, 2026, Appendix A).
test_that("exact calculation for binary endpoints matches enumeration", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.5, p_ctl = 0.3),
                     n = c(10, 20, 45), cutpoint = 0.1,
                     cutpoint_scale = "effect", allocation = 0.6,
                     alpha = c(0.05, 0.025))
  expected <- list(
    wald = c(0.01436248103759767, 0.2402457442436408),
    chisq = c(0.01408151987060548, 0.21972614497380127),
    fisher = c(0.0007140680517578128, 0.14651564136104003),
    fisher_midp = c(0.006106329516601566, 0.20084248785094297),
    zpool = c(0.0033920154296875034, 0.20084248785095954),
    boschloo = c(0.0063174428344726615, 0.20084248785094297))
  for (tst in names(expected)) {
    oc <- oc_2in1(des, method = "exact", test = tst)
    expect_equal(oc[["prob_expand"]], 0.5985984375000001, tolerance = 1e-12)
    expect_equal(c(oc[["power_phase2"]], oc[["power_phase3"]]),
                 expected[[tst]], tolerance = 1e-12)
    expect_equal(oc[["power"]], sum(expected[[tst]]), tolerance = 1e-12)
    expect_equal(oc[["expected_n"]], 34.9649609375, tolerance = 1e-12)
    expect_identical(oc[["test"]], tst)
  }
})

test_that("exact calculation reproduces Homma and Yoshida (2026), Table 2", {
  # pi1 = 0.1, C = 0.15: Go probability 0.66, ESS 101.1, power of the
  # Boschloo test 0.869
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(14, 52, 126), cutpoint = 0.15,
                     cutpoint_scale = "effect")
  oc <- oc_2in1(des, method = "exact", test = "boschloo")
  expect_equal(round(oc[["prob_expand"]], 2), 0.66)
  expect_equal(round(oc[["expected_n"]], 1), 101.1)
  expect_equal(round(oc[["power"]], 3), 0.869)
})

test_that("tied statistics are as extreme as each other", {
  # Table 2 of Homma and Yoshida (2026), pi1 = 0.3, C = 0.30. In the Phase 2
  # analysis (38 per group) the tables (23, 14) and (24, 15) have the same
  # statistic and neither is significant.
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(38, 76, 126), cutpoint = 0.3,
                     cutpoint_scale = "effect")
  expect_equal(oc_2in1(des, method = "exact", test = "zpool")[["power"]],
               0.9313778629593084, tolerance = 1e-12)
  expect_equal(oc_2in1(des, method = "exact", test = "boschloo")[["power"]],
               0.9304650703187833, tolerance = 1e-12)
})

test_that("exact calculation checks the design", {
  des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(oc_2in1(des_c, method = "exact"), "same binary endpoint")
  des_odd <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.2),
                         n = c(15, 40, 100), cutpoint = 1)
  expect_error(oc_2in1(des_odd, method = "exact"), "whole numbers")
  des_b <- design_2in1(y = endpoint_binary(p_trt = 0.4, p_ctl = 0.2),
                       n = c(20, 40, 100), cutpoint = 1)
  expect_error(oc_2in1(des_b, theta = c(y = 0), method = "exact"), "theta")
  expect_error(oc_2in1(des_b, method = "exact", test = "logrank"),
               "should be one of")
})

# Expected values for the weighted (CHW) test and for sample size
# re-estimation were computed independently in Python by quadrature over the
# interim statistic (scipy.integrate.quad) with the formulas of Li et al.
# (2024, equations (3) and (7) to (9)), Cui et al. (2019) and Bai and Deng
# (2019, equation (3)).
li_design <- function(final_test = "standard") {
  design_2in1(y = endpoint_tte(hr = 0.7), z = endpoint_tte(hr = 0.7),
              x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
              n = c(120, 118, 180), cutpoint = 2.206,
              stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
              final_test = final_test,
              ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
}

test_that("rule li2024 matches independent values", {
  oc <- oc_2in1(li_design())
  expect_equal(oc$prob_expand, 0.4998579232051863, tolerance = 1e-9)
  expect_equal(oc$power_phase2, 0.12216894205575453, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.43569185119236753, tolerance = 1e-9)
  expect_equal(oc$expected_n, 177.18074378466596, tolerance = 1e-9)
  expect_equal(oc$expected_n_phase3, 236.39512997050744, tolerance = 1e-9)
  oc_w <- oc_2in1(li_design("chw"))
  expect_equal(oc_w$power_phase3, 0.4335600678227859, tolerance = 1e-9)
  expect_equal(oc_w$expected_n, oc$expected_n)
  des_s <- design_2in1(y = endpoint_continuous(delta = 0.25),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = 800))
  oc_s <- oc_2in1(des_s)
  expect_equal(oc_s$prob_expand, 0.5987063256829237, tolerance = 1e-9)
  expect_equal(oc_s$power_phase2, 0.055611412609688826, tolerance = 1e-9)
  expect_equal(oc_s$power_phase3, 0.5240785631361843, tolerance = 1e-9)
  expect_equal(oc_s$expected_n, 363.68609774302826, tolerance = 1e-9)
})

test_that("rule cui2019 matches independent values", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(160, 200, 1050), cutpoint = 0.7941494110820878,
                     final_test = "chw", chw_weight = 0.6,
                     ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                    n_switch = 270))
  oc <- oc_2in1(des)
  expect_equal(oc$prob_expand, 0.8650335699127194, tolerance = 1e-9)
  expect_equal(oc$power_phase2, 0.007021033969900937, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.803021921434347, tolerance = 1e-9)
  expect_equal(oc$expected_n, 435.2417700271152, tolerance = 1e-9)
  expect_equal(oc$expected_n_phase3, 471.9452495362125, tolerance = 1e-9)
  null <- oc_2in1(des, theta = c(x = 0, y = 0, z = 0))
  expect_equal(null$power, 0.025, tolerance = 1e-9)
  expect_equal(null$expected_n, 337.5248331019759, tolerance = 1e-9)
})

test_that("the weighted test without re-estimation matches Python", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     final_test = "chw")
  oc <- oc_2in1(des)
  expect_equal(oc$power_phase2, 0.15910081264437406, tolerance = 1e-9)
  expect_equal(oc$power_phase3, 0.4975179867073064, tolerance = 1e-9)
  expect_equal(oc$expected_n_phase3, 600)
  expect_error(oc_2in1(des, method = "exact"), "not available")
})

# Designs created by design_kin1(). Expected values were computed
# independently in Python: rectangle probabilities of the multivariate
# normal distribution by scipy (Genz quasi-Monte Carlo, absolute error about
# 1e-9 or less), hence the tolerance of 1e-7 with four or more dimensions;
# the region with its complement by quadrature with the bivariate normal
# distribution from Owen's T function.
test_that("a general design with two paths matches independent values", {
  r <- corr_pairs(c("X", "Y", "Z"), c(X.Y = 0.4, X.Z = 0.3))
  des <- design_kin1(r, list(
    phase2 = path_kin1(list(X = c(-Inf, 1.5)), tests = c(Y = qnorm(0.975)),
                       n = 200),
    phase3 = path_kin1(list(X = c(1.5, Inf)), tests = c(Z = qnorm(0.975)),
                       n = 600)),
    mean = c(X = 1.2, Y = 1.8, Z = 2.9))
  oc <- oc_2in1(des)
  expect_s3_class(oc, "oc_kin1")
  expect_identical(oc$paths$path, c("phase2", "phase3"))
  expect_equal(oc$paths$prob, c(0.6179114221889527, 0.3820885778110473),
               tolerance = 1e-12)
  expect_equal(oc$paths$reject, c(0.20743109725204578, 0.34383868483999425),
               tolerance = 1e-12)
  expect_equal(oc$power, 0.55126978209204, tolerance = 1e-12)
  expect_equal(oc$expected_n, 352.8354311244189, tolerance = 1e-12)
  expect_equal(oc$prob_no_path, 0, tolerance = 1e-12)
  expect_identical(oc$hypotheses$hypothesis, "H")
  expect_equal(oc$hypotheses$reject, oc$power, tolerance = 1e-12)
})

test_that("a general design reproduces the 2-in-1 design", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  r <- corr_2in1(data.frame(name = c("X", "Y", "Z"), endpoint = "A",
                            info = c(100, 200, 600)))
  kin1 <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 1.5)), tests = c(Y = qnorm(0.975)), n = 200),
    path_kin1(list(X = c(1.5, Inf)), tests = c(Z = qnorm(0.975)), n = 600)),
    mean = 0.3 * sqrt(c(X = 100, Y = 200, Z = 600) / 4))
  oc <- oc_2in1(kin1)
  oc_v01 <- oc_2in1(des)
  expect_equal(oc$paths$prob[2], oc_v01$prob_expand, tolerance = 1e-12)
  expect_equal(oc$paths$reject, c(oc_v01$power_phase2, oc_v01$power_phase3),
               tolerance = 1e-12)
  expect_equal(oc$expected_n, oc_v01$expected_n, tolerance = 1e-12)
  null <- oc_2in1(kin1, theta = c(X = 0, Y = 0, Z = 0))
  expect_equal(null$power, 0.017468626860872895, tolerance = 1e-9)
  expect_equal(null$mean, c(X = 0, Y = 0, Z = 0))
})

test_that("the case study of Fan et al. (2020) matches independent values", {
  oc <- oc_2in1(fan_case_study())
  expect_equal(oc$paths$prob, c(0.13169401311418083, 0.8683059868858192),
               tolerance = 1e-7)
  expect_equal(oc$paths$reject, c(0.046673773519997686, 0.8681216186098064),
               tolerance = 1e-7)
  expect_equal(oc$power, 0.9147953921298041, tolerance = 1e-7)
  expect_identical(oc$hypotheses$hypothesis, c("PFS", "OS"))
  expect_equal(oc$hypotheses$reject, c(0.9141775056930368, 0.7963745260613398),
               tolerance = 1e-7)
  # No sample sizes given
  expect_true(is.na(oc$expected_n))
})

test_that("a middle interval of the decision statistic is handled", {
  r <- corr_pairs(c("X", "Y1", "Y2", "Z"), c(X.Y1 = 0.7, X.Y2 = 0.6, X.Z = 0.4))
  za <- qnorm(0.975)
  des <- design_kin1(r, list(
    p1 = path_kin1(list(X = c(-Inf, 0.5)), tests = c(Y1 = za)),
    p2 = path_kin1(list(X = c(0.5, 1.5)), tests = c(Y2 = za)),
    p3 = path_kin1(list(X = c(1.5, Inf)), tests = c(Z = za))),
    mean = c(X = 0.8, Y1 = 1, Y2 = 1.5, Z = 2.5))
  oc <- oc_2in1(des)
  expect_equal(oc$paths$prob, c(0.3820885778110473, 0.37594776996587964,
                                0.24196365222307303), tolerance = 1e-12)
  expect_equal(oc$paths$reject, c(0.00672968767759291, 0.1257652818463862,
                                  0.21058654800382642), tolerance = 1e-12)
})

test_that("a region and its complement are handled", {
  r <- corr_pairs(c("X1", "X2", "Y", "Z"),
                  c(X1.X2 = 0.4, X1.Y = 0.6, X2.Y = 0.5, X1.Z = 0.3,
                    X2.Z = 0.25))
  reg <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
  des <- design_kin1(r, list(
    stop = path_kin1(reg, complement = TRUE, tests = c(Y = qnorm(0.975))),
    expand = path_kin1(reg, tests = c(Z = qnorm(0.975)))),
    mean = c(X1 = 0.5, X2 = -0.2))
  oc <- oc_2in1(des)
  expect_equal(oc$paths$prob[2], 0.28165819416752264, tolerance = 1e-12)
  expect_equal(sum(oc$paths$prob), 1, tolerance = 1e-12)
  expect_equal(oc$paths$reject, c(0.004522407244781496, 0.013628439134866105),
               tolerance = 1e-10)
})

test_that("the probability that no path is taken is reported", {
  r <- corr_pairs(c("X", "Z"), c(X.Z = 0.3))
  des <- design_kin1(r, path_kin1(list(X = c(1.5, Inf)),
                                  tests = c(Z = qnorm(0.975)), n = 600),
                     mean = c(X = 1.2))
  oc <- oc_2in1(des)
  expect_equal(oc$prob_no_path, pnorm(0.3), tolerance = 1e-12)
  expect_true(is.na(oc$expected_n))
})

test_that("invalid inputs for a general design are rejected", {
  r <- corr_pairs(c("X", "Y", "Z"), c(X.Y = 0.4, X.Z = 0.3))
  des <- design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 1.5)), tests = c(Y = 2)),
    path_kin1(list(X = c(1.5, Inf)), tests = c(Z = 2))))
  expect_error(oc_2in1(des, theta = c(W = 1)), "'theta'")
  expect_error(oc_2in1(des, theta = c(X = NA)), "'theta'")
  expect_error(oc_2in1(des, method = "exact"),
               "\"normal\" or \"simulation\"")
  expect_error(oc_2in1(des, method = "simulation", nsim = 0), "'nsim'")
  expect_error(oc_2in1(des, method = "simulation", nsim = 1.5), "'nsim'")
  expect_error(oc_2in1(1), "design_kin1")
})

test_that("simulation of a general design agrees with the normal method", {
  des <- fan_case_study()
  oc <- oc_2in1(des)
  expect_null(oc$mc_se)
  sim <- oc_2in1(des, method = "simulation", nsim = 1e5, seed = 2)
  expect_identical(sim$method, "simulation")
  expect_lt(max(z_mc(sim$paths$prob, sim$mc_se$paths$prob, oc$paths$prob)),
            5)
  expect_lt(max(z_mc(sim$paths$reject, sim$mc_se$paths$reject,
                     oc$paths$reject)), 5)
  expect_lt(max(z_mc(sim$hypotheses$reject, sim$mc_se$hypotheses$reject,
                     oc$hypotheses$reject)), 5)
  expect_lt(z_mc(sim$power, sim$mc_se$power, oc$power), 5)
  expect_equal(sim$prob_no_path, 0)
  expect_identical(oc_2in1(des, method = "simulation", nsim = 100,
                           seed = 3)$paths,
                   oc_2in1(des, method = "simulation", nsim = 100,
                           seed = 3)$paths)
  # A region that leaves no path: estimated probability, no expected size
  r <- corr_pairs(c("X", "Z"), c(X.Z = 0.3))
  one <- design_kin1(r, path_kin1(list(X = c(1.5, Inf)),
                                  tests = c(Z = qnorm(0.975)), n = 600),
                     mean = c(X = 1.2))
  sim1 <- oc_2in1(one, method = "simulation", nsim = 1e4, seed = 4)
  expect_equal(sim1$prob_no_path, 1 - sim1$paths$prob, tolerance = 1e-12)
  expect_true(is.na(sim1$expected_n))
})

# Designs with a graph. Expected values were computed independently in
# Python: rectangle probabilities with one decision statistic by quadrature
# over it of the conditional bivariate normal distribution (Owen's T
# function), with two decision statistics by scipy (Genz quasi-Monte Carlo,
# absolute error about 1e-9, compared within 1e-7), and the rejection
# events of graphs G1 and G2 written out by hand. The rejection
# probabilities of single hypotheses are simulated and compared within 5
# Monte Carlo standard errors.
test_that("a design with a graph matches Jin and Zhang (2021)", {
  oc <- oc_2in1(jin21_design())
  expect_identical(oc$paths$path, c("expand_none", "expand_H1_H2"))
  expect_equal(oc$paths$prob, c(0.9331927987311419, 0.06680720126885809),
               tolerance = 1e-12)
  expect_equal(oc$paths$reject, c(0.012730491569670876, 0.007517050462540781),
               tolerance = 1e-12)
  expect_identical(oc$hypotheses$hypothesis, c("H1", "H2"))
  expect_true(all(is.na(oc$hypotheses$reject)))
  alt <- c(X = 1, Y1 = 2, Y2 = 1.5, Z1 = 3, Z2 = 2.5)
  ref <- list(
    G1 = list(any = c(0.241001721735161, 0.30016596392933537),
              hyp = c(0.1707111497758949 + 0.2978707873561872,
                      0.15276537709646126 + 0.228032097511899)),
    G2 = list(any = c(0.23507191467483526, 0.30210311024697617),
              hyp = c(0.23507191467483526 + 0.30210311024697617,
                      0.09088550308155703 + 0.22660079861600357)))
  for (g in c("G1", "G2")) {
    des <- jin21_design(if (g == "G1") graph_g1() else graph_g2(),
                        mean = alt)
    expect_equal(oc_2in1(des)$paths$reject, ref[[g]]$any, tolerance = 1e-12)
    sim <- oc_2in1(des, method = "simulation", nsim = 1e5, seed = 1)
    expect_lt(max(z_mc(sim$hypotheses$reject, sim$mc_se$hypotheses$reject,
                       ref[[g]]$hyp)), 5)
    expect_lt(max(z_mc(sim$paths$reject, sim$mc_se$paths$reject,
                       ref[[g]]$any)), 5)
  }
})

test_that("a design with two arms matches Jin and Zhang (2022)", {
  oc <- oc_2in1(jin22_design())
  expect_identical(oc$paths$path, c("expand_none", "expand_H1", "expand_H2",
                                    "expand_H1_H2"))
  expect_equal(oc$paths$prob, c(0.6302839275525729, 0.061178533721440276,
                                0.21106081851597008, 0.0974767202100168),
               tolerance = 1e-12)
  expect_lt(max(abs(oc$paths$reject -
                      c(0.004709725658707753, 0.0020697467503299066,
                        0.006420832729492981, 0.00550022945462085))), 1e-7)
  alt <- c(X1 = 1.2, Y1 = 1.8, Z1 = 3, X2 = 0.4, Y2 = 0.6, Z2 = 1)
  des <- jin22_design(mean = alt)
  expect_lt(max(abs(oc_2in1(des)$paths$reject -
                      c(0.048085396806992475, 0.1914867724416048,
                        0.03156116153015878, 0.29567508341766263))), 1e-7)
  sim <- oc_2in1(des, method = "simulation", nsim = 1e5, seed = 1)
  hyp <- c(0.04707766661720446 + 0.19138198323125427 + 0.02254311565724371 +
             0.2950884756697268,
           0.005632508190839183 + 0.00766537565649171 + 0.01774991991428223 +
             0.08248671238633073)
  expect_lt(max(z_mc(sim$hypotheses$reject, sim$mc_se$hypotheses$reject,
                     hyp)), 5)
})
