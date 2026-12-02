#' Sample Size of a Two-Group Trial for Binary Endpoints
#'
#' @description
#' Internal function ported from \code{sample.size.binary()} of the
#' adaptive2in1binary package. Finds the sample size of a traditional
#' (single-stage) trial that gives the target power for a one-sided test
#' comparing two proportions (Homma and Yoshida, 2026). The search starts
#' from the normal approximation for the Pearson chi-squared test and moves
#' down or up by one patient of group 2 at a time.
#'
#' @param p1 Response probability of group 1 (treatment group).
#' @param p2 Response probability of group 2 (control group).
#' @param r Allocation ratio (group 1 : group 2 = r : 1).
#' @param alpha One-sided level of significance.
#' @param tar.power Target power.
#' @param Test Test name, as in \code{.rr_binary()}.
#' @param N2.max Largest sample size of group 2 searched.
#'
#' @return A named numeric vector with the elements \code{N1}, \code{N2},
#'   \code{N} and \code{Power}.
#'
#' @keywords internal
#' @noRd
.size_binary <- function(p1, p2, r, alpha, tar.power, Test, N2.max = Inf) {
  # Step 0 (calculate the required sample size for the one-sided Pearson
  # chi-squared test)
  p <- (r * p1 + p2) / (1 + r)
  init_N2 <- "*"(
    (1 + 1 / r) / ((p1 - p2) ^ 2),
    (qnorm(alpha) * sqrt(p * (1 - p)) + qnorm(1 - tar.power) *
       sqrt((p1 * (1 - p1) / r + p2 * (1 - p2)) / (1 + 1 / r))) ^ 2
  )
  # Step 1 (power calculation given initial sample size)
  N2 <- ceiling(init_N2)
  N1 <- ceiling(r * N2)
  Power <- .power_binary(p1, p2, N1, N2, alpha, Test)
  # Step 2 (sample size calculation via a grid search algorithm)
  if (.fp_compare(Power, tar.power, ">=")) {
    # The search stops at one patient per group
    while (.fp_compare(Power, tar.power, ">=") && N2 > 1) {
      N2 <- N2 - 1
      N1 <- ceiling(r * N2)
      Power <- .power_binary(p1, p2, N1, N2, alpha, Test)
    }
    if (.fp_compare(Power, tar.power, "<<")) N2 <- N2 + 1
  } else {
    while (.fp_compare(Power, tar.power, "<<")) {
      N2 <- N2 + 1
      if (N2 > N2.max) {
        stop("The target power is not reached within 'max_factor'.",
             call. = FALSE)
      }
      N1 <- ceiling(r * N2)
      Power <- .power_binary(p1, p2, N1, N2, alpha, Test)
    }
  }
  # Step 3 (determine the final sample size)
  N1 <- ceiling(r * N2)
  N <- N1 + N2
  Power <- .power_binary(p1, p2, N1, N2, alpha, Test)
  # Return result
  c(N1 = N1, N2 = N2, N = N, Power = Power)
}
