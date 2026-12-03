#' Print the Operating Characteristics of a General Design
#'
#' @description
#' Print method for the result of \code{\link{oc_2in1}} for a design
#' created by \code{\link{design_kin1}}.
#'
#' @param x An object of class \code{oc_kin1}.
#' @param digits Number of decimal places. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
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
#' print(oc_2in1(d))
#'
#' @export
print.oc_kin1 <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  sim <- identical(x$method, "simulation")
  se <- function(v) if (sim) sprintf(" (SE %s)", f(v)) else ""
  cat(sprintf("Operating characteristics of the general design (%s)\n",
              x$method))
  for (k in seq_len(nrow(x$paths))) {
    cat(sprintf("  Path \"%s\": probability %s%s, rejection %s%s\n",
                x$paths$path[k], f(x$paths$prob[k]),
                se(x$mc_se$paths$prob[k]), f(x$paths$reject[k]),
                se(x$mc_se$paths$reject[k])))
  }
  if (x$prob_no_path > 1e-10) {
    cat("  Probability that no path is taken:", f(x$prob_no_path), "\n")
  }
  if (nrow(x$hypotheses) > 1L) {
    for (h in seq_len(nrow(x$hypotheses))) {
      v <- x$hypotheses$reject[h]
      cat(sprintf("  Rejection probability of %s: %s\n",
                  x$hypotheses$hypothesis[h],
                  if (is.na(v)) "NA (with a graph, use method = \"simulation\")"
                  else paste0(f(v), se(x$mc_se$hypotheses$reject[h]))))
    }
  }
  cat("  Probability of rejecting at least one hypothesis:",
      paste0(f(x$power), se(x$mc_se$power)), "\n")
  if (!is.na(x$expected_n)) {
    cat(sprintf("  Expected sample size: %s\n",
                formatC(x$expected_n, format = "f", digits = 1)))
  }
  invisible(x)
}
