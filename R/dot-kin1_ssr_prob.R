#' Probabilities of a Path With Sample Size Re-Estimation
#'
#' @description
#' Internal helper for \code{.kin1_path_prob()} when the path has sample
#' size re-estimation (\code{ssr} of \code{path_kin1()}). With \code{Z1} the
#' interim statistic, \code{n*(Z1)} the re-estimated sample size of rule
#' "li2024" and \code{T} the final statistic, the probability of taking the
#' path and rejecting is the integral over \code{Z1} of the density of
#' \code{Z1}, the conditional probability of the region of the decision
#' statistics given \code{Z1} and the conditional probability that
#' \code{T} exceeds its boundary given \code{Z1} and \code{n*(Z1)} (Tian et
#' al., 2025, equations (7) and (8)).
#'
#' @param path An object of class \code{path_kin1} with \code{ssr}.
#' @param corr Correlation matrix of the statistics.
#' @param mu Named numeric vector of means of the statistics; the mean of
#'   the test statistic is the mean at the planned sample size.
#' @param sets Named list of character vectors of test statistics.
#'
#' @return A named numeric vector: \code{region} and one element per set,
#'   with the attribute \code{n_sum}, the expected value of
#'   \code{n*(Z1)} on the path (the expected sample size of the path times
#'   the probability of the path).
#'
#' @importFrom stats dnorm integrate pnorm setNames
#' @keywords internal
#' @noRd
.kin1_ssr_prob <- function(path, corr, mu, sets) {
  rs <- names(path$region)
  ts <- names(path$tests)
  iv <- path$interim
  s <- path$ssr
  N <- path$n
  ni <- s$n_interim
  crit <- path$tests[[1]]
  root <- mu[[ts]] / sqrt(N)
  mu1 <- root * sqrt(ni)
  lo <- vapply(path$region, function(v) v[1], numeric(1))
  hi <- vapply(path$region, function(v) v[2], numeric(1))
  k <- length(rs)
  p_region <- if (k > 0L) {
    .kin1_rect(lo, hi, mu[rs], corr[rs, rs, drop = FALSE])
  } else {
    1
  }
  # Conditional distribution of the decision statistics given Z1
  if (k > 0L) {
    r <- corr[rs, iv]
    rc <- corr[rs, rs, drop = FALSE] - outer(r, r)
    sdc <- sqrt(diag(rc))
    rcc <- rc / outer(sdc, sdc)
    region_given <- function(z1) {
      vapply(z1, function(u) {
        m <- mu[rs] + r * (u - mu1)
        .kin1_rect((lo - m) / sdc, (hi - m) / sdc, rep(0, k), rcc)
      }, numeric(1))
    }
  } else {
    region_given <- function(z1) rep(1, length(z1))
  }
  pseudo <- list(ssr = s, n = c(NA_real_, NA_real_, N), crit = c(NA, crit))
  reject <- function(z1, ns) {
    inc <- ns - ni
    q <- (crit * sqrt(ns) - z1 * sqrt(ni)) / sqrt(inc)
    out <- pnorm(q - root * sqrt(inc), lower.tail = FALSE)
    inf <- !is.finite(ns)
    if (any(inf)) {
      out[inf] <- if (root > 0) 1 else if (root < 0) 0 else
        pnorm(crit, lower.tail = FALSE)
    }
    out
  }
  zlo <- mu1 - 12
  zhi <- mu1 + 12
  pts <- .ssr_breaks(pseudo)
  pts <- sort(unique(c(zlo, pts[pts > zlo & pts < zhi], zhi)))
  integral <- function(f) {
    total <- 0
    for (j in seq_len(length(pts) - 1L)) {
      total <- total + integrate(f, pts[j], pts[j + 1L], rel.tol = 1e-10,
                                 abs.tol = 1e-14,
                                 subdivisions = 1000L)$value
    }
    total
  }
  rej <- integral(function(z1) {
    reject(z1, .n_star(pseudo, z1)) * region_given(z1) * dnorm(z1 - mu1)
  })
  rej <- min(p_region, max(0, rej))
  n_sum <- if (!is.finite(s$n_max) && p_region > 0) Inf else
    integral(function(z1) {
      .n_star(pseudo, z1) * region_given(z1) * dnorm(z1 - mu1)
    })
  out <- c(region = p_region, setNames(rep(rej, length(sets)), names(sets)))
  attr(out, "n_sum") <- n_sum
  out
}
