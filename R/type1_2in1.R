#' Type I Error Rate of a 2-in-1 Design
#'
#' @description
#' Computes the overall type I error rate of a 2-in-1 design under the null
#' hypothesis that the effects on Y and Z are zero, from the normal
#' approximation.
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
#' 2018).
#'
#' @param design An object created by \code{\link{design_2in1}}.
#' @param shift Numeric vector of standardized cutpoints (cutpoint minus the
#'   mean of the statistic of X) over which the type I error rate is
#'   evaluated when X is a different endpoint. The default is
#'   \code{seq(-5, 5, by = 0.01)}.
#'
#' @return An object of class \code{type1_2in1}: a list with the elements
#'   \code{type1} (the type I error rate at the design effect of X, or at
#'   zero when X is the same endpoint as Y or Z), \code{max_type1} (the
#'   maximum over \code{shift}, equal to \code{type1} when there is no
#'   nuisance parameter), \code{shift_at_max}, \code{curve} (a data frame of
#'   \code{shift} and \code{type1}, or \code{NULL}), \code{condition} (logical:
#'   whether the correlation of X with Y is not smaller than that with Z) and
#'   \code{design}.
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' @examples
#' des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
#'                    x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
#'                    cutpoint = 1.5, stat_corr = c(xy = 0.4, xz = 0.3))
#' type1_2in1(des)
#'
#' @export
type1_2in1 <- function(design, shift = seq(-5, 5, by = 0.01)) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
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
                 shift_at_max = shift_at_max, curve = curve,
                 condition = design$corr[["xy"]] >= design$corr[["xz"]],
                 design = design),
            class = "type1_2in1")
}
