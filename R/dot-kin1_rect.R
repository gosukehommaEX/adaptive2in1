#' Rectangle Probability of a Multivariate Normal Vector
#'
#' @description
#' Internal helper that returns P(lower <= W < upper) for a multivariate
#' normal vector W with unit variances, mean \code{mean} and correlation
#' matrix \code{corr}. Components with a finite lower limit and an infinite
#' upper limit are turned into upper limits by changing the sign of the
#' component; components with two finite limits are handled by inclusion and
#' exclusion. Each term is a lower orthant probability computed by
#' \code{.kin1_orthant()}.
#'
#' @param lower,upper Numeric vectors of limits.
#' @param mean Numeric vector of means.
#' @param corr Positive definite correlation matrix.
#'
#' @return A single probability.
#'
#' @keywords internal
#' @noRd
.kin1_rect <- function(lower, upper, mean, corr) {
  a <- lower - mean
  b <- upper - mean
  if (any(a >= b)) return(0)
  keep <- is.finite(a) | is.finite(b)
  if (!any(keep)) return(1)
  a <- a[keep]
  b <- b[keep]
  r <- corr[keep, keep, drop = FALSE]
  # Components bounded only from below: W >= a is -W <= -a
  flip <- is.finite(a) & !is.finite(b)
  s <- ifelse(flip, -1, 1)
  r <- r * outer(s, s)
  up <- ifelse(flip, -a, b)
  both <- which(is.finite(a) & is.finite(b))
  if (length(both) == 0L) return(.kin1_orthant(up, r))
  # Inclusion and exclusion over the components with two finite limits
  total <- 0
  for (m in 0:(2^length(both) - 1L)) {
    pick <- bitwAnd(m, 2^(seq_along(both) - 1L)) > 0
    u <- up
    u[both[pick]] <- a[both[pick]]
    total <- total + (-1)^sum(pick) * .kin1_orthant(u, r)
  }
  min(1, max(0, total))
}
