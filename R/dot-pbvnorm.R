#' Standard Bivariate Normal Distribution Function
#'
#' @description
#' Internal helper that returns P(U <= h, V <= k) for a standard bivariate
#' normal vector (U, V) with correlation r. Infinite limits and correlations
#' of +1 or -1 are handled in closed form; otherwise the TVPACK algorithm of
#' the mvtnorm package is used.
#'
#' @param h Numeric vector of upper limits for U.
#' @param k Numeric vector of upper limits for V (recycled to the length of
#'   \code{h}).
#' @param r Correlation, a single number in \code{[-1, 1]}.
#'
#' @return A numeric vector of probabilities.
#'
#' @importFrom mvtnorm pmvnorm TVPACK
#' @importFrom stats pnorm
#' @keywords internal
#' @noRd
.pbvnorm <- function(h, k, r) {
  len <- max(length(h), length(k))
  h <- rep_len(h, len)
  k <- rep_len(k, len)
  vapply(seq_len(len), function(i) {
    hi <- h[i]
    ki <- k[i]
    if (hi == -Inf || ki == -Inf) return(0)
    if (hi == Inf) return(pnorm(ki))
    if (ki == Inf) return(pnorm(hi))
    if (r >= 1 - 1e-12) return(pnorm(min(hi, ki)))
    if (r <= -1 + 1e-12) return(max(0, pnorm(hi) - pnorm(-ki)))
    if (abs(r) < 1e-14) return(pnorm(hi) * pnorm(ki))
    corr <- matrix(c(1, r, r, 1), 2L, 2L)
    p <- mvtnorm::pmvnorm(upper = c(hi, ki), corr = corr,
                          algorithm = mvtnorm::TVPACK(abseps = 1e-12))
    as.numeric(p)
  }, numeric(1))
}
