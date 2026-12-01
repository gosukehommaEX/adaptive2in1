#' Print an Endpoint
#'
#' @description
#' Print method for objects created by \code{\link{endpoint_continuous}},
#' \code{\link{endpoint_binary}} and \code{\link{endpoint_tte}}.
#'
#' @param x An object of class \code{endpoint_2in1}.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(endpoint_binary(p_trt = 0.4, p_ctl = 0.2))
#'
#' @export
print.endpoint_2in1 <- function(x, ...) {
  desc <- switch(x$type,
    continuous = sprintf("Continuous endpoint: delta = %g, sd = %g",
                         x$delta, x$sd),
    binary = sprintf("Binary endpoint: p_trt = %g, p_ctl = %g",
                     x$p_trt, x$p_ctl),
    tte = sprintf("Time-to-event endpoint: hr = %g, median_ctl = %g",
                  x$hr, x$median_ctl)
  )
  cat(desc, "\n", sep = "")
  cat(sprintf("Effect on the analysis scale (theta): %g\n", x$theta))
  invisible(x)
}
