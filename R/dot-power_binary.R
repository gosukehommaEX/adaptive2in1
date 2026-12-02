#' Exact Power of a Two-Group Test for Binary Endpoints
#'
#' @description
#' Internal function ported from \code{power.binary()} of the
#' adaptive2in1binary package. Computes the exact power of a one-sided test
#' comparing two proportions by summing binomial probabilities over the
#' rejection region given by \code{.rr_binary()}.
#'
#' @param p1 Response probabilities of group 1 (treatment group). A scalar or
#'   a vector.
#' @param p2 Response probabilities of group 2 (control group), of the same
#'   length as \code{p1}.
#' @param N1 Sample size of group 1.
#' @param N2 Sample size of group 2.
#' @param alpha One-sided level of significance.
#' @param Test Test name, as in \code{.rr_binary()}.
#'
#' @return A numeric vector of powers, one for each pair of \code{p1} and
#'   \code{p2}.
#'
#' @keywords internal
#' @noRd
.power_binary <- function(p1, p2, N1, N2, alpha, Test) {
  # Check that p1 and p2 are the same length.
  if (length(p1) != length(p2)) stop("p1 and p2 should be the same length")
  # Set rejection region
  RR <- .rr_binary(N1, N2, alpha, Test)
  # Return power. The probabilities are summed over all tables of the
  # rejection region; adaptive2in1binary sums pbinom() over the rows, which
  # gives the same value when each row of the region starts at x2 = 0.
  sapply(seq(length(p1)), function(i) {
    sum(outer(dbinom(0:N1, N1, p1[i]), dbinom(0:N2, N2, p2[i]))[RR])
  })
}
