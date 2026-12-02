#' Exact Operating Characteristics of a 2-in-1 Design with a Binary Endpoint
#'
#' @description
#' Internal function. Exact probability of expansion, rejection
#' probabilities of the Phase 2 and Phase 3 parts, overall rejection
#' probability and expected sample size of a 2-in-1 design with the same
#' binary endpoint at all analyses (Homma and Yoshida, 2026). It follows
#' \code{power.2in1.binary()} of the adaptive2in1binary package (same
#' variable names, the same rejection regions and the same summation over all
#' numbers of responders) for a single cutpoint, with the sums over stage 2
#' or stage 3 written as matrix products instead of joins of data frames.
#'
#' @param p1,p2 Response probabilities of group 1 (treatment) and group 2
#'   (control); vectors of the same length.
#' @param N11,N21 Sample sizes of groups 1 and 2 at stage 1 (interim).
#' @param N12,N22 Sample sizes of groups 1 and 2 at stage 2 (added in the
#'   Phase 2 part).
#' @param N13,N23 Sample sizes of groups 1 and 2 at stage 3 (added in the
#'   Phase 3 part).
#' @param cutpoint Cutpoint of the observed risk difference at stage 1: the
#'   trial is expanded when the risk difference is at least the cutpoint.
#' @param alpha2,alpha3 One-sided levels of the Phase 2 and Phase 3 tests.
#' @param Test Name of the test passed to \code{\link{.rr_binary}}.
#'
#' @return A matrix with one row per element of \code{p1} and the columns
#'   \code{Go.prob}, \code{Power.2}, \code{Power.3}, \code{Power.Total} and
#'   \code{ESS}.
#'
#' @references
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' @importFrom stats dbinom
#' @keywords internal
#' @noRd
.power_2in1_binary <- function(p1, p2, N11, N21, N12, N22, N13, N23,
                               cutpoint, alpha2, alpha3, Test) {
  if (length(p1) != length(p2)) stop("p1 and p2 should be the same length")
  # Sample sizes at stage s(=2,3) and totals for the stage s analyses
  N1s <- c(N12, N13)
  N2s <- c(N22, N23)
  N1s.ast <- N11 + N1s
  N2s.ast <- N21 + N2s
  alpha <- c(alpha2, alpha3)
  # Rejection regions (1 = reject) for the stage 2 and stage 3 analyses
  RR <- lapply(1:2, function(k) {
    1 * .rr_binary(N1s.ast[k], N2s.ast[k], alpha[k], Test)
  })
  # Observed risk difference at stage 1 and the decision (TRUE = stage 3)
  x11 <- 0:N11
  x21 <- 0:N21
  hat.delta.1 <- outer(N21 * x11, N11 * x21, "-") / (N11 * N21)
  Go <- !.fp_compare(hat.delta.1, cutpoint, "<<")
  # A[x1 + 1, x1 + xs + 1] = P(xs responders among Ns patients)
  shift_matrix <- function(N1, Ns, p) {
    A <- matrix(0, N1 + 1, N1 + Ns + 1)
    d <- dbinom(0:Ns, Ns, p)
    for (x in 0:N1) A[x + 1, x + seq_len(Ns + 1)] <- d
    A
  }
  res <- vapply(seq_along(p1), function(i) {
    # Joint probabilities of (x11, x21)
    P1 <- outer(dbinom(x11, N11, p1[i]), dbinom(x21, N21, p2[i]))
    Go.prob <- sum(P1[Go])
    Power <- vapply(1:2, function(k) {
      # Conditional rejection probability given (x11, x21)
      G <- shift_matrix(N11, N1s[k], p1[i]) %*% RR[[k]] %*%
        t(shift_matrix(N21, N2s[k], p2[i]))
      region <- if (k == 1) !Go else Go
      sum(P1[region] * G[region])
    }, numeric(1))
    c(Go.prob = Go.prob, Power.2 = Power[1], Power.3 = Power[2],
      Power.Total = sum(Power),
      ESS = (N11 + N21) + (1 - Go.prob) * (N12 + N22) +
        Go.prob * (N13 + N23))
  }, numeric(5))
  t(res)
}
