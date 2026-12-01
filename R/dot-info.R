#' Statistical Information of an Endpoint
#'
#' @description
#' Internal helper that returns the statistical information (the reciprocal
#' of the variance of the effect estimate) for an endpoint observed on
#' \code{n} patients in total (or \code{n} events for a time-to-event
#' endpoint) under the allocation proportion \code{allocation}.
#'
#' @param endpoint An object of class \code{endpoint_2in1}.
#' @param n Numeric vector of total sample sizes (or numbers of events).
#' @param allocation Proportion of patients allocated to the treatment group.
#'
#' @return A numeric vector of the same length as \code{n}.
#'
#' @keywords internal
#' @noRd
.info <- function(endpoint, n, allocation) {
  a <- allocation
  switch(endpoint$type,
    continuous = n * a * (1 - a) / endpoint$sd ^ 2,
    binary = {
      v_trt <- endpoint$p_trt * (1 - endpoint$p_trt)
      v_ctl <- endpoint$p_ctl * (1 - endpoint$p_ctl)
      1 / (v_trt / (n * a) + v_ctl / (n * (1 - a)))
    },
    tte = n * a * (1 - a),
    stop("Unknown endpoint type.", call. = FALSE)
  )
}
