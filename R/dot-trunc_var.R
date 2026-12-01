#' Variance of a Truncated Standard Normal Variable
#'
#' @description
#' Internal helper that returns the variance of a standard normal variable
#' truncated to \code{(-Inf, a)} (\code{upper = TRUE}) or to \code{[a, Inf)}
#' (\code{upper = FALSE}).
#'
#' @param a Truncation point.
#' @param upper Logical; \code{TRUE} for truncation from above.
#'
#' @return A single number in (0, 1].
#'
#' @importFrom stats dnorm pnorm
#' @keywords internal
#' @noRd
.trunc_var <- function(a, upper) {
  if (upper) {
    m <- dnorm(a) / pnorm(a)
    1 - a * m - m ^ 2
  } else {
    m <- dnorm(a) / pnorm(a, lower.tail = FALSE)
    1 + a * m - m ^ 2
  }
}
