#' Print the Full Data Strategy
#'
#' @description
#' Print method for objects created by \code{\link{fulldata_2in1}}.
#'
#' @param x An object of class \code{fulldata_2in1}.
#' @param digits Number of decimal places. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.4),
#'                    x = endpoint_continuous(delta = 0.3),
#'                    n = c(90, 120, 200), cutpoint = 0.3,
#'                    alpha = c(0.15, 0.05), endpoint_corr = c(xy = 0.6),
#'                    cutpoint_scale = "effect")
#' print(fulldata_2in1(des, n_final = 60, cutpoint = 0.3, nsim = 2000,
#'                     seed = 1))
#'
#' @export
print.fulldata_2in1 <- function(x, digits = 4, ...) {
  n <- x$design$n
  cat(sprintf(paste0("Full data strategy (simulation, %d trials): %d ",
                     "interim patients, %d with the final endpoint\n"),
              x$nsim, n[1], x$n_final))
  r <- x$results
  f <- function(v) formatC(v, format = "f", digits = digits)
  tab <- data.frame(cutpoint = formatC(r$cutpoint, format = "g"),
                    prob_expand = f(r$prob_expand),
                    power_phase2 = f(r$power_phase2),
                    power_phase3 = f(r$power_phase3), power = f(r$power),
                    expected_n = formatC(r$expected_n, format = "f",
                                         digits = 1))
  print(tab, row.names = FALSE)
  cat("  Monte Carlo standard error of the probabilities: at most",
      f(max(r$mc_se_prob_expand, r$mc_se_power)), "\n")
  invisible(x)
}
