#' Print the Type I Error Rate of a General Design
#'
#' @description
#' Print method for the result of \code{\link{type1_2in1}} for a design
#' created by \code{\link{design_kin1}}.
#'
#' @param x An object of class \code{type1_kin1}.
#' @param digits Number of decimal places. The default is 5.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z"),
#'                                   endpoint = "A",
#'                                   info = c(100, 200, 600)))
#' d <- design_kin1(corr = R, paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 1.5)),
#'                      tests = c(Y = qnorm(0.975))),
#'   phase3 = path_kin1(region = list(X = c(1.5, Inf)),
#'                      tests = c(Z = qnorm(0.975)))))
#' print(type1_2in1(d, shift = seq(-2, 2, by = 0.5)))
#'
#' @export
print.type1_kin1 <- function(x, digits = 5, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  cat("Type I error rate of the general design (normal approximation)\n")
  cat("  At the design means of the decision statistics:", f(x$type1), "\n")
  if (!is.null(x$curve)) {
    cat("  Maximum over the means of the decision statistics:",
        f(x$max_type1),
        sprintf("(at %s)", paste(sprintf("%s = %.2f", names(x$mean_at_max),
                                         x$mean_at_max), collapse = ", ")),
        "\n")
  }
  cat("  Level of each path:",
      paste(sprintf("%s %s", names(x$alpha_paths), f(x$alpha_paths)),
            collapse = ", "), "\n")
  cond <- x$condition
  if (nrow(cond) == 0L) {
    cat("  Correlation conditions: none available for this structure\n")
  } else {
    cat("  Correlation conditions (type I error rate <= bound for any",
        "cutpoints):\n")
    for (i in seq_len(nrow(cond))) {
      cat(sprintf("    %s (%s): %s, bound %s\n", cond$condition[i],
                  cond$reference[i],
                  if (cond$holds[i]) "holds" else "does not hold",
                  f(cond$bound[i])))
    }
  }
  invisible(x)
}
