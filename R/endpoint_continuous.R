#' Continuous Endpoint
#'
#' @description
#' Specifies a continuous endpoint compared between a treatment group and a
#' control group by the difference in means. The effect estimate is the
#' difference in sample means and its variance is treated as known.
#'
#' @param delta Difference in means (treatment minus control) under the
#'   scenario of interest. A positive value favors the treatment.
#' @param sd Common standard deviation of the endpoint in each group. The
#'   default is 1, in which case \code{delta} is a standardized effect size.
#'
#' @return An object of class \code{endpoint_2in1}: a list with the elements
#'   \code{type} (\code{"continuous"}), \code{theta} (equal to \code{delta}),
#'   \code{delta} and \code{sd}.
#'
#' @examples
#' endpoint_continuous(delta = 0.3, sd = 1)
#'
#' @export
endpoint_continuous <- function(delta, sd = 1) {
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta)) {
    stop("'delta' must be a single finite number.", call. = FALSE)
  }
  if (!is.numeric(sd) || length(sd) != 1L || !is.finite(sd) || sd <= 0) {
    stop("'sd' must be a single positive number.", call. = FALSE)
  }
  structure(list(type = "continuous", theta = delta, delta = delta, sd = sd),
            class = "endpoint_2in1")
}
