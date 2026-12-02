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
#' @param design An object created by \code{\link{design_2in1}}.
#' @param shift Numeric vector of standardized cutpoints (cutpoint minus the
#'   mean of the statistic of X) over which the type I error rate is
#'   evaluated when X is a different endpoint. The default is
#'   \code{seq(-5, 5, by = 0.01)}. Used only with \code{method = "normal"}.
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
#' sample size adaptation. Journal of Biopharmaceutical Statistics.
#' \doi{10.1080/10543406.2024.2330211}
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
#' @export
type1_2in1 <- function(design, shift = seq(-5, 5, by = 0.01),
                       method = c("normal", "exact"),
                       test = c("wald", "chisq", "fisher", "fisher_midp",
                                "zpool", "boschloo"),
                       p_grid = seq(0, 1, length.out = 100)) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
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
