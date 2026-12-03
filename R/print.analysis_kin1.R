#' Print the Analysis of a Trial with a General Design
#'
#' @description
#' Print method for the result of \code{\link{analyze_2in1}} for a design
#' created by \code{\link{design_kin1}}.
#'
#' @param x An object of class \code{analysis_kin1}.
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
#' print(analyze_2in1(d, z_x = c(X = 1.8), z_final = c(Z = 2.4)))
#'
#' @export
print.analysis_kin1 <- function(x, ...) {
  cat("Analysis of the general design\n")
  if (length(x$z_x) > 0L && !is.null(names(x$z_x))) {
    cat("  Decision statistics:",
        paste(sprintf("%s = %.4f", names(x$z_x), x$z_x), collapse = ", "),
        "\n")
  }
  if (is.na(x$path)) {
    cat("  No path is taken: the trial stops without a test\n")
    return(invisible(x))
  }
  cat(sprintf("  Path taken: \"%s\"\n", x$path))
  if (!is.null(x$graph)) {
    cat(sprintf(paste0("  Hypotheses tested by the graph (alpha = %s); ",
                       "boundaries of the step of each test\n"),
                format(x$graph$alpha)))
  }
  t <- x$tests
  for (i in seq_len(nrow(t))) {
    res <- if (is.na(t$z[i])) "not available" else
      sprintf("%.4f, %s", t$z[i],
              if (t$reject[i]) "above the boundary" else
                "not above the boundary")
    cat(sprintf("    %s (%s): boundary %.4f, statistic %s\n", t$statistic[i],
                t$hypothesis[i], t$boundary[i], res))
  }
  cat("  Rejected hypotheses:",
      if (length(x$rejected) > 0L) paste(x$rejected, collapse = ", ") else
        "none", "\n")
  invisible(x)
}
