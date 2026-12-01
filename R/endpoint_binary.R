#' Binary Endpoint
#'
#' @description
#' Specifies a binary endpoint compared between a treatment group and a
#' control group by the difference in response proportions. The effect
#' estimate is the difference in sample proportions and the test statistic is
#' the Wald statistic with the unpooled variance.
#'
#' @param p_trt Response probability in the treatment group.
#' @param p_ctl Response probability in the control group.
#'
#' @return An object of class \code{endpoint_2in1}: a list with the elements
#'   \code{type} (\code{"binary"}), \code{theta} (equal to
#'   \code{p_trt - p_ctl}), \code{p_trt} and \code{p_ctl}.
#'
#' @examples
#' endpoint_binary(p_trt = 0.4, p_ctl = 0.2)
#'
#' @export
endpoint_binary <- function(p_trt, p_ctl) {
  ok <- function(p) is.numeric(p) && length(p) == 1L && is.finite(p) &&
    p > 0 && p < 1
  if (!ok(p_trt) || !ok(p_ctl)) {
    stop("'p_trt' and 'p_ctl' must be single numbers in (0, 1).",
         call. = FALSE)
  }
  structure(list(type = "binary", theta = p_trt - p_ctl, p_trt = p_trt,
                 p_ctl = p_ctl),
            class = "endpoint_2in1")
}
