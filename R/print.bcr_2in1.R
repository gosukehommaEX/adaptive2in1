#' Print the Benefit-Cost Ratio
#'
#' @description
#' Print method for objects created by \code{\link{bcr_2in1}}.
#'
#' @param x An object of class \code{bcr_2in1}.
#' @param digits Number of decimal places. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' sun <- function(p_trt, hr) {
#'   design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
#'               z = endpoint_tte(hr = hr), n = c(80, 240, 460),
#'               cutpoint = 0.1, cutpoint_scale = "effect",
#'               stat_corr = c(xy = sqrt(80 / 240), xz = 0))
#' }
#' print(bcr_2in1(list(alternative = sun(0.5, 0.74), null = sun(0.3, 1)),
#'                prior = c(0.5, 0.5), cutpoint = seq(0, 0.2, by = 0.02)))
#'
#' @export
print.bcr_2in1 <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  o <- x$optimum
  cat(sprintf(paste0("Benefit-cost ratio of the 2-in-1 design (%d ",
                     "scenarios, %d cutpoints on the grid)\n"),
              length(x$prior), nrow(x$results)))
  cat("  Prior probabilities:", paste(f(x$prior), collapse = ", "), "\n")
  cat(sprintf(paste0("  Relative values: Phase 2 %g, Phase 3 %g; costs: ",
                     "Phase 2 %g, expansion %g\n"),
              x$value[["phase2"]], x$value[["phase3"]], x$cost[["phase2"]],
              x$cost[["expansion"]]))
  cat("  Optimal cutpoint:", f(o$cutpoint), " BCR:",
      formatC(o$bcr, format = "g", digits = digits), "\n")
  pe <- grep("^prob_expand_", names(o), value = TRUE)
  for (p in pe) {
    cat(sprintf("  Probability of expansion (%s): %s\n",
                sub("^prob_expand_", "", p), f(o[[p]])))
  }
  cat("  Probability of a negative Phase 3 result:",
      f(o$prob_negative_phase3), "\n")
  invisible(x)
}
