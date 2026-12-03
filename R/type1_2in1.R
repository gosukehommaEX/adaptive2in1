#' Type I Error Rate of a 2-in-1 Design
#'
#' @description
#' Computes the overall type I error rate of a 2-in-1 design under the null
#' hypothesis that the effects on Y and Z are zero, from the normal
#' approximation or, for a binary endpoint, by the exact calculation.
#'
#' @details
#' When X is the same endpoint as Y or Z, the null hypothesis also fixes the
#' effect on X at zero and the type I error rate is a single number. When X
#' is a different endpoint, its effect is a nuisance parameter. The type I
#' error rate then depends on the standardized cutpoint, the cutpoint minus
#' the mean of the statistic of X, and is evaluated over \code{shift}; its
#' maximum is reported together with the value at the effect of X in the
#' design. The type I error rate does not exceed the nominal level for any
#' standardized cutpoint when the correlation of X with Y is not smaller than
#' that with Z and the two final analyses use the same level (Chen et al.,
#' 2018). With the weighted (CHW) test and the same level in both
#' analyses, the type I error rate equals the level (Bai and Deng, 2019).
#' With sample size re-estimation (\code{\link{ssr_2in1}}), this condition
#' does not apply (\code{condition} is \code{NA}); the type I error rate can
#' exceed the level for low cutpoints, and \code{\link{cmin_2in1}} gives the
#' cutpoint above which it does not (Li et al., 2024).
#'
#' With \code{method = "exact"} (the same binary endpoint at all analyses;
#' see \code{\link{oc_2in1}}), the common response probability of the two
#' groups is the nuisance parameter. The type I error rate is computed at the
#' control-group probability of the design and over \code{p_grid}, and the
#' maximum over \code{p_grid} is reported as the test size (Homma and
#' Yoshida, 2026).
#'
#' For a design created by \code{\link{design_kin1}}, the means of the test
#' statistics are set to zero (the global null hypothesis) and the means of
#' the decision statistics that are not tested on any path are nuisance
#' parameters: the type I error rate is computed at their means in the
#' design and over \code{shift}. The element \code{condition} lists the
#' sufficient conditions on the correlations that apply to the structure of
#' the paths, whether they hold, and the bound that the type I error rate
#' then does not exceed for any means of the decision statistics (any
#' cutpoints): nested correlations for one decision statistic with
#' cutpoints (Chen et al., 2018; Chen et al., 2020, Section 2.2), with a
#' group sequential or multiple-test last path the projection condition
#' (2.6) and the equality condition (2.14) of Zhang et al. (2024); the
#' condition of Fan et al. (2020, Section 4) for a boundary of the first
#' path not below one of the second; pairs of tests with Bonferroni
#' boundaries (Chen et al., 2020, Section 4.2); decisions over time (Chen
#' et al., 2020, Section 2.1; Zhang et al., 2024, Theorem 3); and several
#' decision statistics that must all exceed their cutpoints (Chen et al.,
#' 2020, Section 4.1). The bound is the largest level of the paths (the
#' probability that a path rejects at least one hypothesis, ignoring the
#' decision), the level of the second path for the condition of Fan et al.,
#' and the sum of the marginal levels of the second path for the Bonferroni
#' pairs. When no condition holds, the type I error rate can exceed the
#' level for some cutpoints (Fan et al., 2020, Section 3.2; Chen et al.,
#' 2020, Appendix A.2).
#'
#' For a design with a graph (argument \code{graph} of
#' \code{\link{design_kin1}}), the type I error rate under the global null
#' hypothesis is computed with the boundaries of the first step of the
#' graph, and the only condition is \code{graph_hypotheses}: each
#' hypothesis is tested either by one statistic on all paths, or by a
#' statistic Y on paths with a decision statistic X below a cutpoint and by
#' a statistic Z on paths with X at or above it, with
#' \code{corr(X, Y) >= corr(X, Z)}. Its p-value is then valid for any means
#' of the decision statistics (Chen et al., 2018), and the familywise error
#' rate is strongly controlled at \code{alpha * sum(weights)} of the graph
#' (Jin and Zhang, 2021, Section 3.2; 2022, Section 3.4).
#'
#' @param design An object created by \code{\link{design_2in1}} or
#'   \code{\link{design_kin1}}.
#' @param shift Numeric vector of standardized cutpoints (cutpoint minus the
#'   mean of the statistic of X) over which the type I error rate is
#'   evaluated when X is a different endpoint. The default is
#'   \code{seq(-5, 5, by = 0.01)}. Used only with \code{method = "normal"}.
#'   For a design created by \code{\link{design_kin1}}: a numeric vector of
#'   values for the mean of each decision statistic (all combinations are
#'   used), or a data frame or matrix with one column per decision
#'   statistic (named by them) whose rows give the combinations; decision
#'   statistics without a column keep their means in the design. When it is
#'   not given, the values are \code{seq(-5, 5, by = 0.1)} for one decision
#'   statistic, \code{seq(-4, 4, by = 0.5)} for two and
#'   \code{seq(-3, 3, by = 1)} for more.
#' @param method \code{"normal"} (the default) or \code{"exact"}. The exact
#'   calculation is not available with the weighted test or sample size
#'   re-estimation.
#' @param test Test of the final analyses for \code{method = "exact"}; see
#'   \code{\link{oc_2in1}}. The default is \code{"wald"}.
#' @param p_grid Common response probabilities over which the type I error
#'   rate is maximized with \code{method = "exact"}. The default is
#'   \code{seq(0, 1, length.out = 100)}, as in Homma and Yoshida (2026).
#'
#' @return An object of class \code{type1_2in1}: a list with the elements
#'   \code{type1} (the type I error rate at the design effect of X, or at
#'   zero when X is the same endpoint as Y or Z; for \code{method = "exact"},
#'   at the control-group probability of the design), \code{max_type1} (the
#'   maximum over \code{shift}, equal to \code{type1} when there is no
#'   nuisance parameter; for \code{method = "exact"}, the maximum over
#'   \code{p_grid}), \code{shift_at_max} (\code{NA} for
#'   \code{method = "exact"}), \code{p_at_max} (the probability in
#'   \code{p_grid} giving the maximum, \code{NA} for
#'   \code{method = "normal"}), \code{curve} (a data frame of \code{shift}
#'   and \code{type1}, or of \code{p} and \code{type1} for
#'   \code{method = "exact"}, or \code{NULL}), \code{condition} (logical:
#'   whether the correlation of X with Y is not smaller than that with Z;
#'   \code{NA} for \code{method = "exact"} and with sample size
#'   re-estimation), \code{method}, \code{test}
#'   (\code{NULL} for \code{method = "normal"}) and \code{design}.
#'
#'   For a design created by \code{\link{design_kin1}}, an object of class
#'   \code{type1_kin1}: a list with the elements \code{type1} (at the means
#'   of the decision statistics in the design), \code{max_type1} (the
#'   maximum over \code{shift}, or \code{type1} if larger),
#'   \code{mean_at_max} (the means of the decision statistics giving
#'   \code{max_type1}), \code{curve} (a data frame of the means and
#'   \code{type1}, or \code{NULL} without decision statistics),
#'   \code{alpha_paths} (the level of each path), \code{condition} (a data
#'   frame with the columns \code{condition}, \code{reference},
#'   \code{holds} and \code{bound}; no rows when no condition applies),
#'   \code{method} and \code{design}.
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
#' Jin M, Zhang P (2021). An adaptive seamless phase 2-3 design with
#' multiple endpoints. Statistical Methods in Medical Research, 30(4),
#' 1143-1151. \doi{10.1177/0962280220986935}
#'
#' Jin M, Zhang P (2022). A seamless adaptive 2-in-1 design expanding a
#' phase 2 trial for treatment or dose selection into a phase 3 trial.
#' Statistics in Biopharmaceutical Research, 14(3), 334-341.
#' \doi{10.1080/19466315.2021.1914717}
#'
#' Zhang X, Jia H, Xing L, Chen C (2024). Application of group sequential
#' methods to the 2-in-1 design and its extensions for interim monitoring.
#' Statistics in Biopharmaceutical Research, 16(1), 130-139.
#' \doi{10.1080/19466315.2023.2197402}
#'
#' @examples
#' des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
#'                    x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
#'                    cutpoint = 1.5, stat_corr = c(xy = 0.4, xz = 0.3))
#' type1_2in1(des)
#'
#' # Test size of the Boschloo test (Homma and Yoshida, 2026)
#' des_b <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
#'                      n = c(14, 52, 126), cutpoint = 0.15,
#'                      cutpoint_scale = "effect")
#' type1_2in1(des_b, method = "exact", test = "boschloo")$max_type1
#'
#' # Group sequential Phase 3 (Zhang et al., 2024, delta1 = 0.6)
#' b <- bound_2in1(info = c(300, 400), spending = c(0.01, 0.025))
#' R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z1", "Z2"),
#'                                   endpoint = c("A", "A", "B", "B"),
#'                                   info = c(100, 200, 300, 400)),
#'                given = c(X.Z1 = 0.6 * sqrt(100 / 300)), fill = "product")
#' d <- design_kin1(corr = R, paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 0.5)),
#'                      tests = c(Y = qnorm(0.975))),
#'   phase3 = path_kin1(region = list(X = c(0.5, Inf)),
#'                      tests = c(Z1 = b[1], Z2 = b[2]))))
#' type1_2in1(d)
#'
#' @export
type1_2in1 <- function(design, shift = seq(-5, 5, by = 0.01),
                       method = c("normal", "exact"),
                       test = c("wald", "chisq", "fisher", "fisher_midp",
                                "zpool", "boschloo"),
                       p_grid = seq(0, 1, length.out = 100)) {
  if (inherits(design, "design_kin1")) {
    if (match.arg(method) != "normal") {
      stop("For a design created by design_kin1(), only ",
           "method = \"normal\" is available.", call. = FALSE)
    }
    return(.type1_kin1(design, if (missing(shift)) NULL else shift))
  }
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1() or design_kin1().",
         call. = FALSE)
  }
  method <- match.arg(method)
  test <- match.arg(test)
  if (method == "exact") {
    if (.is_extended(design)) {
      stop("method = \"exact\" is not available with the weighted test ",
           "or sample size re-estimation.", call. = FALSE)
    }
    if (!is.numeric(p_grid) || length(p_grid) < 1L || anyNA(p_grid) ||
        any(p_grid < 0) || any(p_grid > 1)) {
      stop("'p_grid' must be a numeric vector of values in [0, 1].",
           call. = FALSE)
    }
    N <- .binary_stage_sizes(design)
    p <- c(design$y$p_ctl, p_grid)
    vals <- .power_2in1_binary(
      p, p, N[["N11"]], N[["N21"]], N[["N12"]], N[["N22"]], N[["N13"]],
      N[["N23"]], design$cutpoint_effect, design$alpha[1], design$alpha[2],
      .test_name(test))[, "Power.Total"]
    curve <- data.frame(p = p_grid, type1 = vals[-1])
    return(structure(list(type1 = vals[1], max_type1 = max(curve$type1),
                          shift_at_max = NA_real_,
                          p_at_max = p_grid[which.max(curve$type1)],
                          curve = curve, condition = NA, method = method,
                          test = test, design = design),
                     class = "type1_2in1"))
  }
  if (!is.numeric(shift) || length(shift) < 1L || any(!is.finite(shift))) {
    stop("'shift' must be a numeric vector of finite values.", call. = FALSE)
  }
  nuisance <- !design$same[["xy"]] && !design$same[["xz"]]
  mean_x <- if (nuisance) design$mean[["x"]] else 0
  type1 <- .oc_normal(design, c(mean_x, 0, 0))[["power"]]
  curve <- NULL
  max_type1 <- type1
  shift_at_max <- design$cutpoint_z - mean_x
  if (nuisance) {
    vals <- vapply(shift, function(s) {
      .oc_normal(design, c(design$cutpoint_z - s, 0, 0))[["power"]]
    }, numeric(1))
    curve <- data.frame(shift = shift, type1 = vals)
    if (max(vals) > type1) {
      max_type1 <- max(vals)
      shift_at_max <- shift[which.max(vals)]
    }
  }
  structure(list(type1 = type1, max_type1 = max_type1,
                 shift_at_max = shift_at_max, p_at_max = NA_real_,
                 curve = curve,
                 condition = if (is.null(design$ssr))
                   design$corr[["xy"]] >= design$corr[["xz"]] else NA,
                 method = method, test = NULL, design = design),
            class = "type1_2in1")
}
