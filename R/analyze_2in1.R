#' Final Analysis of a 2-in-1 Trial
#'
#' @description
#' Applies the decision rule and the final test of a 2-in-1 design to the
#' observed test statistics.
#'
#' @param design An object created by \code{\link{design_2in1}}.
#' @param z_x Observed statistic of X at the interim analysis.
#' @param z_final Observed statistic of the final analysis of the path taken:
#'   Y at the Phase 2 analysis if \code{z_x} is below the cutpoint,
#'   otherwise Z at the Phase 3 analysis. \code{NULL} (the default) returns
#'   only the interim decision.
#'
#' @return An object of class \code{analysis_2in1}: a list with the elements
#'   \code{path} (\code{"phase2"} or \code{"phase3"}), \code{z_x},
#'   \code{cutpoint_z}, \code{z_final}, \code{critical} (the critical value
#'   of the path), \code{p_value} (the one-sided p-value of the final
#'   analysis) and \code{reject} (logical, \code{NA} without
#'   \code{z_final}).
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' analyze_2in1(des, z_x = 1.8, z_final = 2.4)
#'
#' @importFrom stats pnorm
#' @export
analyze_2in1 <- function(design, z_x, z_final = NULL) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (!is.numeric(z_x) || length(z_x) != 1L || !is.finite(z_x)) {
    stop("'z_x' must be a single finite number.", call. = FALSE)
  }
  if (!is.null(z_final) && (!is.numeric(z_final) || length(z_final) != 1L ||
                            !is.finite(z_final))) {
    stop("'z_final' must be NULL or a single finite number.", call. = FALSE)
  }
  expand <- z_x >= design$cutpoint_z
  path <- if (expand) "phase3" else "phase2"
  critical <- design$crit[if (expand) 2L else 1L]
  p_value <- if (is.null(z_final)) NA_real_ else
    pnorm(z_final, lower.tail = FALSE)
  reject <- if (is.null(z_final)) NA else z_final > critical
  structure(list(path = path, z_x = z_x, cutpoint_z = design$cutpoint_z,
                 z_final = if (is.null(z_final)) NA_real_ else z_final,
                 critical = critical, p_value = p_value, reject = reject),
            class = "analysis_2in1")
}
