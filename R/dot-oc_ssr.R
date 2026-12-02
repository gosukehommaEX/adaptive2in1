#' Operating Characteristics with Sample Size Re-estimation
#'
#' @description
#' Internal helper of \code{.oc_normal()} for designs with sample size
#' re-estimation. The Phase 2 path is computed as without re-estimation.
#' The probability of rejection through the Phase 3 path is the integral
#' over the interim statistic \code{z1} of Z (of X for rule
#' \code{"cui2019"}) of \code{P(X >= c | z1) * P(reject | z1, n*(z1)) *
#' dnorm(z1 - mu1)} (Li et al., 2024, equations (7) to (9); Cui et al.,
#' 2019), where the statistic of the patients after the interim analysis is
#' independent of \code{(X, z1)}. The integral is split at the points where
#' the re-estimated sample size changes form and is taken over
#' \code{mu1 +/- 12}.
#'
#' @param design An object of class \code{design_2in1} with \code{ssr}.
#' @param means Numeric vector of length 3: the mean of the statistic of X,
#'   the mean of the statistic of the Phase 2 analysis, and the mean of the
#'   conventional statistic of Z at \code{n[3]}.
#'
#' @return A named numeric vector with the elements \code{prob_expand},
#'   \code{power_phase2}, \code{power_phase3}, \code{power},
#'   \code{expected_n} and \code{expected_n_phase3}.
#'
#' @importFrom stats pnorm dnorm integrate
#' @keywords internal
#' @noRd
.oc_ssr <- function(design, means) {
  means <- unname(means)
  s <- design$ssr
  n <- design$n
  a <- design$cutpoint_z - means[1]
  b2 <- design$crit[1] - means[2]
  p_stay <- pnorm(a)
  power2 <- max(0, p_stay - .pbvnorm(a, b2, design$corr[["xy"]]))
  p_expand <- 1 - p_stay

  ni <- s$n_interim
  # theta * sqrt(information per unit of sample size) of Z
  root <- means[3] / sqrt(n[3])
  # Mean of the interim statistic (with rule "cui2019" it is X itself)
  mu1 <- if (s$rule == "cui2019") means[1] else root * sqrt(ni)
  crit <- design$crit[2]
  chw <- identical(design$final_test, "chw")
  w <- design$chw_weight
  rho <- s$corr_xz1
  linked <- rho >= 1 - 1e-12  # X is the interim statistic of Z itself

  reject <- function(z1, ns) {
    inc <- ns - ni
    q <- if (chw) (crit - sqrt(w) * z1) / sqrt(1 - w) else
      (crit * sqrt(ns) - z1 * sqrt(ni)) / sqrt(inc)
    out <- pnorm(q - root * sqrt(inc), lower.tail = FALSE)
    inf <- !is.finite(ns)
    if (any(inf)) {
      lim <- if (chw) pnorm(q[inf], lower.tail = FALSE) else
        rep(pnorm(crit, lower.tail = FALSE), sum(inf))
      out[inf] <- if (root > 0) 1 else if (root < 0) 0 else lim
    }
    out
  }
  p_x <- function(z1) {
    if (linked) {
      as.numeric(z1 - mu1 >= a)
    } else {
      pnorm((a - rho * (z1 - mu1)) / sqrt(1 - rho ^ 2), lower.tail = FALSE)
    }
  }
  lo <- mu1 - 12
  hi <- mu1 + 12
  if (linked) lo <- max(lo, a + mu1)
  pts <- .ssr_breaks(design)
  pts <- sort(unique(c(lo, pts[pts > lo & pts < hi], hi)))
  integral <- function(f) {
    if (lo >= hi) return(0)
    total <- 0
    for (k in seq_len(length(pts) - 1L)) {
      total <- total + integrate(f, pts[k], pts[k + 1L], rel.tol = 1e-10,
                                 abs.tol = 1e-14, subdivisions = 1000L)$value
    }
    total
  }
  power3 <- integral(function(z1) {
    reject(z1, .n_star(design, z1)) * p_x(z1) * dnorm(z1 - mu1)
  })
  power3 <- max(0, power3)
  e3 <- if (s$rule == "li2024" && !is.finite(s$n_max) && p_expand > 0) {
    Inf
  } else {
    integral(function(z1) .n_star(design, z1) * p_x(z1) * dnorm(z1 - mu1))
  }
  n3 <- if (p_expand > 0) e3 / p_expand else n[3]
  c(prob_expand = p_expand, power_phase2 = power2, power_phase3 = power3,
    power = power2 + power3, expected_n = p_stay * n[2] + e3,
    expected_n_phase3 = n3)
}
