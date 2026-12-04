#' Plot the Operating Characteristics of a Design Specified by Paths
#'
#' @description
#' Plot method for objects created by \code{\link{oc_2in1}} from a design
#' of \code{\link{design_kin1}}: the probability of each path, split into
#' the probability of taking the path and rejecting at least one hypothesis
#' and of taking it without rejecting. When the regions of the paths do not
#' cover all outcomes, a bar "No path" is added.
#'
#' @param x An object of class \code{oc_kin1}.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. The number above each bar is the
#'   probability of the path, and the subtitle gives the probability of
#'   rejecting at least one hypothesis and the expected sample size when it
#'   is available.
#'
#' @examples
#' R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z"),
#'                                   endpoint = "A",
#'                                   info = c(100, 200, 600)))
#' d <- design_kin1(corr = R, mean = c(X = 2.1, Y = 3, Z = 5.2),
#'                  paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 1.5)),
#'                      tests = c(Y = qnorm(0.975)), n = 200),
#'   phase3 = path_kin1(region = list(X = c(1.5, Inf)),
#'                      tests = c(Z = qnorm(0.975)), n = 600)))
#' plot(oc_2in1(d))
#'
#' @export
plot.oc_kin1 <- function(x, ...) {
  p <- x$paths
  path <- as.character(p$path)
  prob <- p$prob
  reject <- p$reject
  if (x$prob_no_path > 1e-12) {
    path <- c(path, "No path")
    prob <- c(prob, x$prob_no_path)
    reject <- c(reject, 0)
  }
  subtitle <- sprintf("Probability of rejecting at least one hypothesis %s",
                      formatC(x$power, format = "f", digits = 3))
  if (!is.na(x$expected_n)) {
    subtitle <- sprintf("%s\nExpected sample size %s", subtitle,
                        formatC(x$expected_n, format = "f", digits = 1))
  }
  .plot_paths(path = path, prob = prob, reject = reject,
              subtitle = subtitle)
}
