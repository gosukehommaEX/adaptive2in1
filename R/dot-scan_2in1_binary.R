#' Exact Operating Characteristics of a Binary 2-in-1 Design over Cutpoints
#'
#' @description
#' Internal function. Exact probability of expansion and rejection
#' probabilities of the Phase 2 and Phase 3 parts of a 2-in-1 design with
#' the same binary endpoint at all analyses (Homma and Yoshida, 2026), for
#' several cutpoints at once. The conditional rejection probabilities given
#' the stage 1 data are computed once, as in \code{.power_2in1_binary()},
#' and summed over the stage 1 outcomes in the order of the observed risk
#' difference, so that each cutpoint only needs a cumulative sum.
#'
#' @param p1,p2 Response probabilities of group 1 (treatment) and group 2
#'   (control); vectors of the same length.
#' @param N11,N21,N12,N22,N13,N23 Sample sizes of the two groups at the three
#'   stages, as in \code{.power_2in1_binary()}.
#' @param cutpoint Numeric vector of cutpoints of the observed risk
#'   difference at stage 1. \code{NULL} means all values that the observed
#'   risk difference can take.
#' @param alpha2,alpha3 One-sided levels of the Phase 2 and Phase 3 tests.
#' @param Test Name of the test passed to \code{.rr_binary()}.
#'
#' @return A list with the elements \code{cutpoint} (the cutpoints) and
#'   \code{Go.prob}, \code{Power.2} and \code{Power.3}: matrices with one row
#'   per element of \code{p1} and one column per cutpoint.
#'
#' @references
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' @importFrom stats dbinom
#' @keywords internal
#' @noRd
.scan_2in1_binary <- function(p1, p2, N11, N21, N12, N22, N13, N23,
                              cutpoint, alpha2, alpha3, Test) {
  if (length(p1) != length(p2)) stop("p1 and p2 should be the same length")
  N1s <- c(N12, N13)
  N2s <- c(N22, N23)
  N1s.ast <- N11 + N1s
  N2s.ast <- N21 + N2s
  alpha <- c(alpha2, alpha3)
  RR <- lapply(1:2, function(k) {
    1 * .rr_binary(N1s.ast[k], N2s.ast[k], alpha[k], Test)
  })
  x11 <- 0:N11
  x21 <- 0:N21
  hat.delta.1 <- outer(N21 * x11, N11 * x21, "-") / (N11 * N21)
  if (is.null(cutpoint)) cutpoint <- sort(unique(as.vector(hat.delta.1)))
  # Stage 1 outcomes in increasing order of the risk difference; the
  # outcomes below a cutpoint (with the tolerance of .fp_compare(), "<<")
  # stay in Phase 2 and the others are expanded
  ord <- order(hat.delta.1)
  below <- findInterval(cutpoint - .Machine$double.eps^0.5,
                        hat.delta.1[ord], left.open = TRUE)
  shift_matrix <- function(N1, Ns, p) {
    A <- matrix(0, N1 + 1, N1 + Ns + 1)
    d <- dbinom(0:Ns, Ns, p)
    for (x in 0:N1) A[x + 1, x + seq_len(Ns + 1)] <- d
    A
  }
  # Cumulative sum over the first k outcomes in the order, for k = below
  cum_at <- function(v) c(0, cumsum(v[ord]))[below + 1]
  out <- lapply(seq_along(p1), function(i) {
    P1 <- outer(dbinom(x11, N11, p1[i]), dbinom(x21, N21, p2[i]))
    G <- lapply(1:2, function(k) {
      shift_matrix(N11, N1s[k], p1[i]) %*% RR[[k]] %*%
        t(shift_matrix(N21, N2s[k], p2[i]))
    })
    stay <- cum_at(P1)
    c3 <- P1 * G[[2]]
    list(Go.prob = 1 - stay,
         Power.2 = cum_at(P1 * G[[1]]),
         Power.3 = sum(c3) - cum_at(c3))
  })
  pick <- function(nm) {
    matrix(vapply(out, function(o) o[[nm]], numeric(length(cutpoint))),
           nrow = length(p1), byrow = TRUE)
  }
  list(cutpoint = cutpoint, Go.prob = pick("Go.prob"),
       Power.2 = pick("Power.2"), Power.3 = pick("Power.3"))
}
