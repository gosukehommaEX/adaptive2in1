#' Plot the Operating Characteristics of a 2-in-1 Design
#'
#' @description
#' Plot method for objects created by \code{\link{oc_2in1}}: the
#' probability of each path (staying in Phase 2 or expanding to Phase 3),
#' split into the probability of taking the path and rejecting the null
#' hypothesis and of taking it without rejecting.
#'
#' @param x An object of class \code{oc_2in1}.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. The number above each bar is the
#'   probability of the path, and the subtitle gives the overall rejection
#'   probability and the expected sample size.
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' plot(oc_2in1(des))
#'
#' @export
plot.oc_2in1 <- function(x, ...) {
  unit <- if (x$design$y$type == "tte") "events" else "patients"
  .plot_paths(path = c("Phase 2 path", "Phase 3 path"),
              prob = c(1 - x$prob_expand, x$prob_expand),
              reject = c(x$power_phase2, x$power_phase3),
              subtitle = sprintf(paste0("Overall rejection probability %s\n",
                                        "Expected sample size %s %s"),
                                 formatC(x$power, format = "f", digits = 3),
                                 formatC(x$expected_n, format = "f",
                                         digits = 1), unit))
}
