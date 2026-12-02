#' Operating Characteristics from the Normal Approximation
#'
#' @description
#' Internal helper that computes the probability of expansion and the
#' rejection probabilities of a 2-in-1 design for given means of the three
#' test statistics.
#'
#' With the weighted (CHW) test, \code{design$corr} and \code{means} refer
#' to the weighted statistics. Designs with sample size re-estimation are
#' passed to \code{.oc_ssr()}.
#'
#' @param design An object of class \code{design_2in1}.
#' @param means Numeric vector of length 3: the means of the statistics of X
#'   and of the two final analyses (see \code{.final_means()}).
#'
#' @return A named numeric vector with the elements \code{prob_expand},
#'   \code{power_phase2}, \code{power_phase3}, \code{power},
#'   \code{expected_n} and \code{expected_n_phase3}.
#'
#' @importFrom stats pnorm
#' @keywords internal
#' @noRd
.oc_normal <- function(design, means) {
  if (!is.null(design$ssr)) return(.oc_ssr(design, means))
  means <- unname(means)
  a <- design$cutpoint_z - means[1]
  b2 <- design$crit[1] - means[2]
  b3 <- design$crit[2] - means[3]
  p_stay <- pnorm(a)
  # P(X < c, Y > w2) and P(X >= c, Z > w3)
  power2 <- p_stay - .pbvnorm(a, b2, design$corr[["xy"]])
  power3 <- pnorm(b3, lower.tail = FALSE) -
    (p_stay - .pbvnorm(a, b3, design$corr[["xz"]]))
  power2 <- max(0, power2)
  power3 <- max(0, power3)
  p_expand <- 1 - p_stay
  c(prob_expand = p_expand, power_phase2 = power2, power_phase3 = power3,
    power = power2 + power3,
    expected_n = design$n[2] + p_expand * (design$n[3] - design$n[2]),
    expected_n_phase3 = design$n[3])
}
