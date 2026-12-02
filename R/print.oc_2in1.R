#' Print Operating Characteristics
#'
#' @description
#' Print method for objects created by \code{\link{oc_2in1}}.
#'
#' @param x An object of class \code{oc_2in1}.
#' @param digits Number of decimal places. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(oc_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
#'                           n = c(100, 200, 600), cutpoint = 1.5)))
#'
#' @export
print.oc_2in1 <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  unit <- if (x$design$y$type == "tte") "events" else "patients"
  label <- if (is.null(x[["test"]])) x$method else
    sprintf("%s, %s test", x$method, x[["test"]])
  cat(sprintf("Operating characteristics of the 2-in-1 design (%s)\n",
              label))
  cat("  Probability of expansion to Phase 3:", f(x$prob_expand), "\n")
  cat("  Rejection probability, Phase 2 path:", f(x$power_phase2), "\n")
  cat("  Rejection probability, Phase 3 path:", f(x$power_phase3), "\n")
  cat("  Overall rejection probability:      ", f(x$power), "\n")
  cat(sprintf("  Expected sample size (%s): %s\n", unit,
              formatC(x$expected_n, format = "f", digits = 1)))
  if (!is.null(x$design$ssr)) {
    cat(sprintf("  Expected sample size given expansion (%s): %s\n", unit,
                formatC(x$expected_n_phase3, format = "f", digits = 1)))
  }
  if (!is.null(x$mc_se)) {
    cat("  Monte Carlo standard error of the overall probability:",
        f(x$mc_se[["power"]]), "\n")
  }
  invisible(x)
}
