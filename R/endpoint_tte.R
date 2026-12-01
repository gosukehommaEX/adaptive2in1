#' Time-to-Event Endpoint
#'
#' @description
#' Specifies a time-to-event endpoint compared between a treatment group and a
#' control group by the hazard ratio. The effect is measured by the negative
#' log hazard ratio, so that a positive value favors the treatment, and the
#' information is approximated by Schoenfeld's formula: the number of events
#' times \code{allocation * (1 - allocation)}. For a time-to-event endpoint
#' the sample sizes in \code{\link{design_2in1}} are numbers of events.
#'
#' @param hr Hazard ratio (treatment versus control).
#' @param median_ctl Median survival time in the control group. It is used
#'   only by \code{\link{simulate_2in1}}, which generates exponential survival
#'   times. The default is 12.
#'
#' @return An object of class \code{endpoint_2in1}: a list with the elements
#'   \code{type} (\code{"tte"}), \code{theta} (equal to \code{-log(hr)}),
#'   \code{hr} and \code{median_ctl}.
#'
#' @examples
#' endpoint_tte(hr = 0.7)
#'
#' @export
endpoint_tte <- function(hr, median_ctl = 12) {
  if (!is.numeric(hr) || length(hr) != 1L || !is.finite(hr) || hr <= 0) {
    stop("'hr' must be a single positive number.", call. = FALSE)
  }
  if (!is.numeric(median_ctl) || length(median_ctl) != 1L ||
      !is.finite(median_ctl) || median_ctl <= 0) {
    stop("'median_ctl' must be a single positive number.", call. = FALSE)
  }
  structure(list(type = "tte", theta = -log(hr), hr = hr,
                 median_ctl = median_ctl),
            class = "endpoint_2in1")
}
