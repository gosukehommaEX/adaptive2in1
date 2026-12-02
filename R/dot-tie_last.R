#' Last Position of Each Group of Tied Values
#'
#' @description
#' Internal function. For a sorted vector, finds the groups of tied values
#' (consecutive values whose relative difference is at most \code{tol}) and
#' returns, for each position, the last position of its group. Values of a
#' test statistic that are equal in exact arithmetic can differ in the last
#' bits in floating point, hence the tolerance.
#'
#' @param x Numeric vector sorted in increasing or decreasing order.
#' @param tol Relative tolerance. The default is 1e-10.
#'
#' @return Integer vector of the same length as \code{x}.
#'
#' @keywords internal
#' @noRd
.tie_last <- function(x, tol = 1e-10) {
  n <- length(x)
  if (n == 0L) return(integer(0))
  new <- c(TRUE, abs(diff(x)) > tol * pmax(abs(x[-1]), abs(x[-n])))
  ends <- c(which(new)[-1] - 1L, n)
  ends[cumsum(new)]
}
