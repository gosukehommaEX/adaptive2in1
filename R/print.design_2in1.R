#' Print a 2-in-1 Design
#'
#' @description
#' Print method for objects created by \code{\link{design_2in1}}.
#'
#' @param x An object of class \code{design_2in1}.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(design_2in1(y = endpoint_continuous(delta = 0.3),
#'                   n = c(100, 200, 600), cutpoint = 1.5))
#'
#' @export
print.design_2in1 <- function(x, ...) {
  label <- function(ep) {
    switch(ep$type, continuous = "continuous", binary = "binary",
           tte = "time-to-event")
  }
  unit <- if (x$y$type == "tte") "events" else "patients"
  cat("2-in-1 adaptive design\n")
  cat(sprintf("  Endpoints: X %s, Y %s, Z %s%s\n", label(x$x), label(x$y),
              label(x$z),
              if (all(x$same)) " (the same endpoint)" else ""))
  cat(sprintf("  Sample sizes (%s): interim %g, Phase 2 %g, Phase 3 %g\n",
              unit, x$n[1], x$n[2], x$n[3]))
  cat(sprintf("  Cutpoint: %.4f (z scale), %.4f (effect scale)\n",
              x$cutpoint_z, x$cutpoint_effect))
  cat(sprintf("  One-sided alpha: Phase 2 %g, Phase 3 %g\n", x$alpha[1],
              x$alpha[2]))
  cat(sprintf("  Correlation of statistics: X-Y %.4f, X-Z %.4f\n",
              x$corr[["xy"]], x$corr[["xz"]]))
  invisible(x)
}
