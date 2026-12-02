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
  if (identical(x$final_test, "chw")) {
    cat(sprintf("  Final test: weighted (CHW) statistic, weight %.4f%s\n",
                x$chw_weight,
                if (isTRUE(x$chw_phase2)) "" else " (Phase 3 path only)"))
    cat(sprintf(paste0("  Correlation of X with the final statistics: ",
                       "Phase 2 %.4f, Phase 3 %.4f\n"),
                x$corr[["xy"]], x$corr[["xz"]]))
  } else {
    cat(sprintf("  Correlation of statistics: X-Y %.4f, X-Z %.4f\n",
                x$corr[["xy"]], x$corr[["xz"]]))
  }
  if (!is.null(x$ssr)) {
    s <- x$ssr
    unit_z <- if (x$z$type == "tte") "events" else "patients"
    if (s$rule == "li2024") {
      cat(sprintf(paste0("  Sample size re-estimation (Li et al., 2024): ",
                         "interim %g, planned %g, maximum %g (%s)\n"),
                  s$n_interim, x$n[3], s$n_max, unit_z))
      cat(sprintf(paste0("    Target conditional power %g; correlation of X ",
                         "with the interim statistic of Z %.4f\n"),
                  s$power, s$corr_xz1))
    } else {
      cat(sprintf(paste0("  Sample size re-estimation (Cui et al., 2019): ",
                         "between %g and %g (%s)\n"), x$n[2], x$n[3],
                  unit_z))
      cat(sprintf(paste0("    Target conditional power %g, used when the ",
                         "conditional power at %g exceeds %g\n"),
                  s$power, s$n_switch, s$p_switch))
    }
  }
  invisible(x)
}
