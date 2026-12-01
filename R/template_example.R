#' Normal Confidence Interval of a Mean (Template Example)
#'
#' @description
#' Example of the documentation and coding style of the template. Delete this
#' file, its test, and its entries in NAMESPACE, NEWS.md, README.md and
#' _pkgdown.yml when the first real function is added.
#'
#' @param x Numeric vector of length 2 or more.
#' @param level Confidence level, a single number in (0, 1). The default is
#'   0.95.
#'
#' @return A numeric vector of length 2 with the lower and upper limits
#'   \code{mean(x) - z * sd(x) / sqrt(length(x))} and
#'   \code{mean(x) + z * sd(x) / sqrt(length(x))}, where \code{z} is the
#'   \code{(1 + level) / 2} quantile of the standard normal distribution.
#'
#' @examples
#' template_example(c(1.2, 0.8, 1.5, 1.1))
#'
#' @importFrom stats qnorm sd
#' @export
template_example <- function(x, level = 0.95) {
  if (!is.numeric(x) || length(x) < 2L) {
    stop("'x' must be a numeric vector of length 2 or more.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("'level' must be a single number in (0, 1).", call. = FALSE)
  }
  # Normal quantile of the two-sided interval
  z  <- qnorm((1 + level) / 2)
  se <- sd(x) / sqrt(length(x))
  mean(x) + c(-1, 1) * z * se
}
