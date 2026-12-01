#' Cutpoint for a Target Probability of Expansion
#'
#' @description
#' Finds the cutpoint of the interim decision that gives a target
#' probability of expanding to Phase 3 when the effect on X is
#' \code{theta_x}.
#'
#' @details
#' The statistic of X is normal with mean \code{theta_x * sqrt(I)} and unit
#' variance, where \code{I} is the information of X at the interim analysis,
#' so the cutpoint on the standardized scale is
#' \code{qnorm(1 - prob_expand) + theta_x * sqrt(I)}.
#'
#' @param design An object created by \code{\link{design_2in1}}; its
#'   cutpoint is ignored.
#' @param prob_expand Target probability of expansion, a single number in
#'   (0, 1).
#' @param theta_x Effect on X at which the probability is targeted. The
#'   default is the effect of X in the design.
#'
#' @return A named numeric vector with the elements \code{z} (the cutpoint on
#'   the standardized scale) and \code{effect} (the cutpoint on the effect
#'   scale).
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' cutpoint_2in1(des, prob_expand = 0.6)
#'
#' @importFrom stats qnorm
#' @export
cutpoint_2in1 <- function(design, prob_expand, theta_x = design$x$theta) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (!is.numeric(prob_expand) || length(prob_expand) != 1L ||
      prob_expand <= 0 || prob_expand >= 1) {
    stop("'prob_expand' must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(theta_x) || length(theta_x) != 1L || !is.finite(theta_x)) {
    stop("'theta_x' must be a single finite number.", call. = FALSE)
  }
  root_i <- sqrt(design$info[["x"]])
  cz <- qnorm(1 - prob_expand) + theta_x * root_i
  c(z = cz, effect = cz / root_i)
}
