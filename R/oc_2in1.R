#' Operating Characteristics of a 2-in-1 Design
#'
#' @description
#' Computes the probability of expanding to Phase 3, the probabilities of a
#' positive result through the Phase 2 path and the Phase 3 path, the overall
#' rejection probability (power, or the type I error rate under the null
#' hypothesis) and the expected sample size of a 2-in-1 design.
#'
#' @details
#' With \code{method = "normal"}, the probabilities are
#' \code{P(X < c, Y > w2)} and \code{P(X >= c, Z > w3)} under the bivariate
#' normal distributions of the test statistics (Chen et al., 2018), where
#' \code{c} is the cutpoint and \code{w2}, \code{w3} are the critical
#' values. With \code{method = "simulation"}, they are the proportions in
#' patient-level simulations by \code{\link{simulate_2in1}}.
#'
#' With the weighted (CHW) final test of \code{\link{design_2in1}}, the
#' same formulas apply to the weighted statistics, whose correlation with X
#' is \code{sqrt(w)} (Bai and Deng, 2019). With sample size re-estimation
#' (\code{\link{ssr_2in1}}), the probability of the Phase 3 path is an
#' integral over the interim statistic, computed numerically (Li et al.,
#' 2024; Cui et al., 2019), and the expected sample size averages the
#' re-estimated sample size; it is infinite when the maximum is infinite.
#'
#' With \code{method = "exact"} (binary endpoints only, the same endpoint at
#' all three analyses), the probabilities are computed exactly by summing
#' binomial probabilities over all numbers of responders at the three stages
#' (Homma and Yoshida, 2026). The interim decision then expands the trial
#' when the observed difference in proportions is at least the cutpoint on
#' the effect scale (\code{design$cutpoint_effect}), and the final analyses
#' use the test chosen in \code{test}: the unpooled Wald test
#' (\code{"wald"}), the one-sided Pearson chi-squared test (\code{"chisq"}),
#' the Fisher exact test (\code{"fisher"}), the Fisher mid-P test
#' (\code{"fisher_midp"}), the Z-pooled exact unconditional test
#' (\code{"zpool"}) or the Boschloo exact unconditional test
#' (\code{"boschloo"}). The numbers of patients in each group,
#' \code{n * allocation} and \code{n * (1 - allocation)}, must be whole
#' numbers. The p-value of the two unconditional tests is the maximum over
#' the common response probability (on \code{seq(0, 1, length.out = 100)})
#' of the probability of the tables whose statistic is at least as extreme,
#' tables with the same value of the statistic included (Homma and Yoshida,
#' 2026, Appendix A). The adaptive2in1binary package accumulates tied tables
#' in their order instead, so its results for these two tests can differ
#' slightly.
#'
#' For a design created by \code{\link{design_kin1}}, the probability of
#' a path is a multivariate normal rectangle probability of the decision
#' statistics, and the probability of rejecting at least one hypothesis on
#' the path is \code{P(region) - P(region, T < b)}, where \code{T} are the
#' test statistics of the path and \code{b} their boundaries (Chen et al.,
#' 2020; Fan et al., 2020). Rectangles are reduced to lower orthant
#' probabilities, computed by \code{pnorm()} in one dimension, the TVPACK
#' algorithm in two and three dimensions and the deterministic algorithm of
#' Miwa et al. (2003) with 4097 grid points in four or more dimensions (all
#' from the mvtnorm package; absolute error below 1e-5, usually below 1e-7,
#' in the checks of \code{inst/validation/validate_kin1_engine.R}).
#'
#' With a graph (argument \code{graph} of \code{\link{design_kin1}}), the
#' probability of rejecting at least one hypothesis is computed in the same
#' way with the boundaries of the first step of the graph, since a
#' hypothesis can be rejected at a later step only after one is rejected at
#' the first; the rejection probabilities of the single hypotheses depend
#' on the later steps and are \code{NA} with \code{method = "normal"}.
#' With \code{method = "simulation"}, all probabilities are proportions in
#' \code{nsim} draws of the decision and test statistics of each path from
#' their multivariate normal distribution (the paths are simulated
#' separately, so that the probabilities of the paths need not sum exactly
#' to 1; \code{prob_no_path} is 0 when the regions of the paths cover all
#' values of the decision statistics). The method \code{"exact"} is not
#' available.
#'
#' @param design An object created by \code{\link{design_2in1}} or
#'   \code{\link{design_kin1}}.
#' @param theta Optional named numeric vector with elements \code{"x"},
#'   \code{"y"} and \code{"z"} giving effects (on the scale of the
#'   \code{theta} element of each endpoint) that replace those of the
#'   endpoints. Missing elements keep the design values. Used only with
#'   \code{method = "normal"}; for a simulation, change the endpoints
#'   instead. The information is not recomputed, so for a binary endpoint
#'   it stays that of the design proportions. With the weighted test of a
#'   design whose X, Y and Z are the same endpoint, give the same value to
#'   all three. For a design created by \code{\link{design_kin1}}, a
#'   numeric vector of means named by statistics, replacing those of the
#'   design (used by both methods).
#' @param method \code{"normal"} (the default), \code{"simulation"} or
#'   \code{"exact"}. The exact calculation is not available with the
#'   weighted test or sample size re-estimation.
#' @param nsim Number of simulated trials for \code{method = "simulation"}
#'   (for a design created by \code{\link{design_kin1}}, the number of draws
#'   for each path). The default is 10000.
#' @param seed Optional random seed for \code{method = "simulation"}.
#' @param test Test of the final analyses for \code{method = "exact"}:
#'   \code{"wald"} (the default), \code{"chisq"}, \code{"fisher"},
#'   \code{"fisher_midp"}, \code{"zpool"} or \code{"boschloo"}. The other
#'   methods use the Wald statistic.
#'
#' @return An object of class \code{oc_2in1}: a list with the elements
#'   \code{prob_expand}, \code{power_phase2}, \code{power_phase3},
#'   \code{power}, \code{expected_n}, \code{expected_n_phase3} (the
#'   expected sample size given expansion: \code{n[3]} without sample size
#'   re-estimation), \code{method}, \code{mc_se} (Monte
#'   Carlo standard errors of the probabilities for a simulation, otherwise
#'   \code{NULL}), \code{test} (the test for \code{method = "exact"},
#'   otherwise \code{NULL}) and \code{design}.
#'
#'   For a design created by \code{\link{design_kin1}}, an object of class
#'   \code{oc_kin1}: a list with the elements \code{paths} (a data frame
#'   with the columns \code{path}, \code{prob} (probability of taking the
#'   path), \code{reject} (probability of taking the path and rejecting at
#'   least one hypothesis) and \code{n}), \code{hypotheses} (a data frame
#'   with the rejection probability of each hypothesis), \code{power} (the
#'   probability of rejecting at least one hypothesis), \code{prob_no_path}
#'   (the probability that no path is taken), \code{expected_n} (the sum of
#'   \code{prob * n} over the paths, \code{NA} when a path has no \code{n}
#'   or when no path can be taken), \code{mean}, \code{method},
#'   \code{mc_se} (for a simulation, a list of the Monte Carlo standard
#'   errors with the elements \code{paths}, \code{hypotheses} and
#'   \code{power}, otherwise \code{NULL}) and \code{design}.
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' Bai X, Deng Q (2019). Applying CHW method to 2-in-1 design: gain or lose?
#' Journal of Biopharmaceutical Statistics, 29(4), 714-721.
#' \doi{10.1080/10543406.2019.1633656}
#'
#' Cui L, Hung HMJ, Wang SJ (2019). Commentary on "Applying CHW method to
#' 2-in-1 design: gain or lose". Journal of Biopharmaceutical Statistics,
#' 29(4), 722-727. \doi{10.1080/10543406.2019.1634088}
#'
#' Li R, Wu L, Liu R, Lin J (2024). Flexible seamless 2-in-1 design with
#' sample size adaptation. Journal of Biopharmaceutical Statistics, 34(6),
#' 1007-1025. \doi{10.1080/10543406.2024.2330211}
#'
#' Chen C, Li W, Deng Q (2020). Extensions of the 2-in-1 adaptive design.
#' Contemporary Clinical Trials, 95, 106053.
#' \doi{10.1016/j.cct.2020.106053}
#'
#' Fan L, Zhao J, Li W (2020). The extension of 2-in-1 adaptive phase 2/3
#' designs and its application in oncology clinical trials. Contemporary
#' Clinical Trials, 98, 106148. \doi{10.1016/j.cct.2020.106148}
#'
#' Miwa T, Hayter AJ, Kuriki S (2003). The evaluation of general
#' non-centred orthant probabilities. Journal of the Royal Statistical
#' Society, Series B, 65(1), 223-234. \doi{10.1111/1467-9868.00382}
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' oc_2in1(des)
#' # Under the null hypothesis
#' oc_2in1(des, theta = c(x = 0, y = 0, z = 0))
#'
#' # Exact calculation for a binary endpoint (Homma and Yoshida, 2026)
#' des_b <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
#'                      n = c(14, 52, 126), cutpoint = 0.15,
#'                      cutpoint_scale = "effect")
#' oc_2in1(des_b, method = "exact", test = "boschloo")
#'
#' # Sample size re-estimation (Cui et al., 2019, Table 2, delta = 0.3)
#' des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                      n = c(160, 200, 1050), cutpoint = 0.794,
#'                      final_test = "chw", chw_weight = 0.6,
#'                      ssr = ssr_2in1("cui2019", p_switch = 0.5,
#'                                     n_switch = 270))
#' oc_2in1(des_c)
#'
#' # General design: dual primary endpoints after expansion (Fan et al.,
#' # 2020, counterexample of Section 3.2, under the null hypothesis)
#' s <- c("X", "Y", "Z1", "Z2")
#' R <- matrix(c(1, 0.86, 0.86, 0.86, 0.86, 1, NA, NA, 0.86, NA, 1, 0.74,
#'               0.86, NA, 0.74, 1), 4, dimnames = list(s, s))
#' d <- design_kin1(corr = R, paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 2.35)),
#'                      tests = c(Y = qnorm(0.975))),
#'   phase3 = path_kin1(region = list(X = c(2.35, Inf)),
#'                      tests = c(Z1 = qnorm(0.98), Z2 = qnorm(0.995)),
#'                      hypothesis = c("H1", "H2"))))
#' oc_2in1(d)
#'
#' @export
oc_2in1 <- function(design, theta = NULL,
                    method = c("normal", "simulation", "exact"),
                    nsim = 10000, seed = NULL,
                    test = c("wald", "chisq", "fisher", "fisher_midp",
                             "zpool", "boschloo")) {
  if (inherits(design, "design_kin1")) {
    return(.oc_kin1(design, theta, match.arg(method), nsim, seed))
  }
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1() or design_kin1().",
         call. = FALSE)
  }
  method <- match.arg(method)
  test <- match.arg(test)
  if (method == "exact") {
    if (!is.null(theta)) {
      stop("'theta' is used only with method = \"normal\".", call. = FALSE)
    }
    if (.is_extended(design)) {
      stop("method = \"exact\" is not available with the weighted test ",
           "or sample size re-estimation.", call. = FALSE)
    }
    N <- .binary_stage_sizes(design)
    res <- .power_2in1_binary(
      design$y$p_trt, design$y$p_ctl, N[["N11"]], N[["N21"]], N[["N12"]],
      N[["N22"]], N[["N13"]], N[["N23"]], design$cutpoint_effect,
      design$alpha[1], design$alpha[2], .test_name(test))[1, ]
    res <- c(prob_expand = res[["Go.prob"]], power_phase2 = res[["Power.2"]],
             power_phase3 = res[["Power.3"]], power = res[["Power.Total"]],
             expected_n = res[["ESS"]], expected_n_phase3 = design$n[3])
    mc_se <- NULL
  } else if (method == "normal") {
    th <- c(x = design$x$theta, y = design$y$theta, z = design$z$theta)
    if (!is.null(theta)) {
      if (!is.numeric(theta) || is.null(names(theta)) ||
          !all(names(theta) %in% c("x", "y", "z"))) {
        stop("'theta' must be a numeric vector named with x, y and z.",
             call. = FALSE)
      }
      th[names(theta)] <- theta
    }
    res <- .oc_normal(design, .final_means(design, th))
    mc_se <- NULL
  } else {
    if (!is.null(theta)) {
      stop("'theta' is used only with method = \"normal\".", call. = FALSE)
    }
    sim <- simulate_2in1(design, nsim = nsim, seed = seed)
    p2 <- mean(!sim$expand & sim$reject)
    p3 <- mean(sim$expand & sim$reject)
    pe <- mean(sim$expand)
    n3 <- if (is.null(design$ssr)) design$n[3] else
      if (any(sim$expand)) mean(sim$n_final[sim$expand]) else NA_real_
    res <- c(prob_expand = pe, power_phase2 = p2, power_phase3 = p3,
             power = p2 + p3, expected_n = mean(sim$n_final),
             expected_n_phase3 = n3)
    se <- function(p) sqrt(p * (1 - p) / nsim)
    mc_se <- c(prob_expand = se(pe), power_phase2 = se(p2),
               power_phase3 = se(p3), power = se(p2 + p3))
  }
  structure(c(as.list(res),
              list(method = method, mc_se = mc_se,
                   test = if (method == "exact") test else NULL,
                   design = design)),
            class = "oc_2in1")
}
