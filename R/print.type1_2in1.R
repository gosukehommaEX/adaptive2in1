#' Print a Type I Error Rate
#'
#' @description
#' Print method for objects created by \code{\link{type1_2in1}}.
#'
#' @param x An object of class \code{type1_2in1}.
#' @param digits Number of decimal places. The default is 5.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(type1_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
#'                              n = c(100, 200, 600), cutpoint = 1.5)))
#'
#' @export
print.type1_2in1 <- function(x, digits = 5, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  if (identical(x[["method"]], "exact")) {
    cat(sprintf("Type I error rate of the 2-in-1 design (exact, %s test)\n",
                x[["test"]]))
    cat("  At the control-group probability of the design:", f(x$type1),
        "\n")
    cat("  Maximum over the common probability (test size):",
        f(x$max_type1), sprintf("(at %.4f)", x$p_at_max), "\n")
    cat(sprintf("  Nominal levels: Phase 2 %g, Phase 3 %g\n",
                x$design$alpha[1], x$design$alpha[2]))
    return(invisible(x))
  }
  cat("Type I error rate of the 2-in-1 design (normal approximation)\n")
  cat("  At the design:", f(x$type1), "\n")
  if (!is.null(x$curve)) {
    cat("  Maximum over the standardized cutpoint:", f(x$max_type1),
        sprintf("(at %.2f)", x$shift_at_max), "\n")
  }
  cat(sprintf("  Nominal levels: Phase 2 %g, Phase 3 %g\n",
              x$design$alpha[1], x$design$alpha[2]))
  if (is.na(x$condition)) {
    cat("  Correlation condition: not applicable with sample size",
        "re-estimation (see cmin_2in1())\n")
  } else {
    cat("  Correlation condition (X-Y >= X-Z):",
        if (x$condition) "holds" else "does not hold", "\n")
  }
  invisible(x)
}
