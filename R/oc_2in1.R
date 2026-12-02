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
#' @param design An object created by \code{\link{design_2in1}}.
#' @param theta Optional named numeric vector with elements \code{"x"},
#'   \code{"y"} and \code{"z"} giving effects (on the scale of the
#'   \code{theta} element of each endpoint) that replace those of the
#'   endpoints. Missing elements keep the design values. Used only with
#'   \code{method = "normal"}; for a simulation, change the endpoints
#'   instead. The information is not recomputed, so for a binary endpoint
#'   it stays that of the design proportions.
#' @param method \code{"normal"} (the default), \code{"simulation"} or
#'   \code{"exact"}.
#' @param nsim Number of simulated trials for \code{method = "simulation"}.
#'   The default is 10000.
#' @param seed Optional random seed for \code{method = "simulation"}.
#' @param test Test of the final analyses for \code{method = "exact"}:
#'   \code{"wald"} (the default), \code{"chisq"}, \code{"fisher"},
#'   \code{"fisher_midp"}, \code{"zpool"} or \code{"boschloo"}. The other
#'   methods use the Wald statistic.
#'
#' @return An object of class \code{oc_2in1}: a list with the elements
#'   \code{prob_expand}, \code{power_phase2}, \code{power_phase3},
#'   \code{power}, \code{expected_n}, \code{method}, \code{mc_se} (Monte
#'   Carlo standard errors of the probabilities for a simulation, otherwise
#'   \code{NULL}), \code{test} (the test for \code{method = "exact"},
#'   otherwise \code{NULL}) and \code{design}.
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
#' @export
oc_2in1 <- function(design, theta = NULL,
                    method = c("normal", "simulation", "exact"),
                    nsim = 10000, seed = NULL,
                    test = c("wald", "chisq", "fisher", "fisher_midp",
                             "zpool", "boschloo")) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  method <- match.arg(method)
  test <- match.arg(test)
  if (method == "exact") {
    if (!is.null(theta)) {
      stop("'theta' is used only with method = \"normal\".", call. = FALSE)
    }
    N <- .binary_stage_sizes(design)
    res <- .power_2in1_binary(
      design$y$p_trt, design$y$p_ctl, N[["N11"]], N[["N21"]], N[["N12"]],
      N[["N22"]], N[["N13"]], N[["N23"]], design$cutpoint_effect,
      design$alpha[1], design$alpha[2], .test_name(test))[1, ]
    res <- c(prob_expand = res[["Go.prob"]], power_phase2 = res[["Power.2"]],
             power_phase3 = res[["Power.3"]], power = res[["Power.Total"]],
             expected_n = res[["ESS"]])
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
    res <- .oc_normal(design, th * sqrt(design$info))
    mc_se <- NULL
  } else {
    if (!is.null(theta)) {
      stop("'theta' is used only with method = \"normal\".", call. = FALSE)
    }
    sim <- simulate_2in1(design, nsim = nsim, seed = seed)
    p2 <- mean(!sim$expand & sim$reject)
    p3 <- mean(sim$expand & sim$reject)
    pe <- mean(sim$expand)
    res <- c(prob_expand = pe, power_phase2 = p2, power_phase3 = p3,
             power = p2 + p3,
             expected_n = design$n[2] + pe * (design$n[3] - design$n[2]))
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
