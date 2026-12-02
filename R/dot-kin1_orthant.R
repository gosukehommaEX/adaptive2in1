#' Lower Orthant Probability of a Standard Multivariate Normal Vector
#'
#' @description
#' Internal helper that returns P(W_1 < u_1, ..., W_d < u_d) for a vector W
#' of standard normal variables with correlation matrix \code{corr}.
#' Components with an upper limit of \code{Inf} are integrated out. One and
#' two dimensions use \code{pnorm()} and \code{.pbvnorm()}, three dimensions
#' the TVPACK algorithm, and four or more dimensions the algorithm of Miwa,
#' Hayter and Kuriki (2003) with 4097 grid points, the largest number that
#' mvtnorm allows (with 1024 points, errors up to 1e-4 occurred in four to
#' seven dimensions; with 4097 points the error against the algorithm of
#' Genz and Bretz was below 1e-7 in most checks and at most a few times
#' 1e-6). All of them are deterministic, so that the results are
#' reproducible.
#'
#' @param upper Numeric vector of upper limits.
#' @param corr Positive definite correlation matrix of the same dimension.
#'
#' @return A single probability.
#'
#' @importFrom mvtnorm pmvnorm TVPACK Miwa
#' @importFrom stats pnorm
#' @keywords internal
#' @noRd
.kin1_orthant <- function(upper, corr) {
  if (any(upper == -Inf)) return(0)
  keep <- is.finite(upper)
  u <- upper[keep]
  d <- length(u)
  if (d == 0L) return(1)
  u <- unname(u)
  if (d == 1L) return(pnorm(u))
  r <- unname(corr[keep, keep, drop = FALSE])
  if (d == 2L) return(.pbvnorm(u[1], u[2], r[1, 2]))
  algorithm <- if (d == 3L) mvtnorm::TVPACK(abseps = 1e-12) else
    mvtnorm::Miwa(steps = 4097)
  p <- mvtnorm::pmvnorm(upper = u, corr = r, algorithm = algorithm)
  min(1, max(0, as.numeric(p)))
}
