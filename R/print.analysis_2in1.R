#' Print a 2-in-1 Analysis
#'
#' @description
#' Print method for objects created by \code{\link{analyze_2in1}}.
#'
#' @param x An object of class \code{analysis_2in1}.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' print(analyze_2in1(des, z_x = 1.8, z_final = 2.4))
#'
#' @export
print.analysis_2in1 <- function(x, ...) {
  cat("2-in-1 analysis\n")
  cat(sprintf("  Interim statistic %.4f vs cutpoint %.4f: %s\n", x$z_x,
              x$cutpoint_z,
              if (x$path == "phase3") "expand to Phase 3" else
                "stay in Phase 2"))
  if (!is.null(x$n_final)) {
    cat(sprintf("  Final sample size: %g\n", x$n_final))
  }
  if (!is.na(x$z_final)) {
    if (isTRUE(x$weighted)) {
      cat(sprintf("  Conventional final statistic %.4f\n", x$z_final))
      cat(sprintf("  Weighted (CHW) statistic %.4f vs critical value %.4f ",
                  x$statistic, x$critical))
    } else {
      cat(sprintf("  Final statistic %.4f vs critical value %.4f ",
                  x$z_final, x$critical))
    }
    cat(sprintf("(one-sided p = %.4g): %s\n", x$p_value,
                if (x$reject) "reject H0" else "do not reject H0"))
  }
  invisible(x)
}
