#' Print a General Design
#'
#' @description
#' Print method for objects created by \code{\link{design_kin1}}.
#'
#' @param x An object of class \code{design_kin1}.
#' @param digits Number of decimal places of the limits and boundaries. The
#'   default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z"),
#'                                   endpoint = "A",
#'                                   info = c(100, 200, 600)))
#' print(design_kin1(corr = R, paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 1.5)),
#'                      tests = c(Y = qnorm(0.975)), n = 200),
#'   phase3 = path_kin1(region = list(X = c(1.5, Inf)),
#'                      tests = c(Z = qnorm(0.975)), n = 600))))
#'
#' @export
print.design_kin1 <- function(x, digits = 4, ...) {
  f <- function(v) {
    ifelse(is.finite(v), formatC(v, format = "f", digits = digits),
           ifelse(v > 0, "Inf", "-Inf"))
  }
  label <- c(cutpoints = "one decision statistic with cutpoints",
             sequential = "decisions over time",
             rectangle = "all decision statistics above their cutpoints",
             general = "general")
  cat(sprintf("General design with %d path%s (design_kin1)\n",
              length(x$paths), if (length(x$paths) > 1L) "s" else ""))
  cat(sprintf("  Structure: %s\n", label[[x$structure$type]]))
  g <- x$graph
  if (!is.null(g)) {
    cat(sprintf("  Graph (alpha = %s): weights %s\n", format(g$alpha),
                paste(sprintf("%s %s", names(g$weights), f(g$weights)),
                      collapse = ", ")))
    tr <- which(g$transitions > 0, arr.ind = TRUE)
    if (nrow(tr) > 0L) {
      tr <- tr[order(tr[, 1], tr[, 2]), , drop = FALSE]
      cat("    Transitions: ",
          paste(sprintf("%s -> %s %s", rownames(g$transitions)[tr[, 1]],
                        colnames(g$transitions)[tr[, 2]],
                        f(g$transitions[tr])), collapse = ", "), "\n",
          sep = "")
    }
    cat("    Boundaries of the paths: first step of the graph\n")
  }
  if (length(x$decision) > 0L) {
    cat("  Decision statistics (mean): ",
        paste(sprintf("%s (%s)", x$decision, f(x$mean[x$decision])),
              collapse = ", "), "\n", sep = "")
  }
  for (k in seq_along(x$paths)) {
    p <- x$paths[[k]]
    reg <- if (length(p$region) == 0L) "always" else
      paste(vapply(names(p$region), function(v) {
        sprintf("%s in [%s, %s)", v, f(p$region[[v]][1]),
                f(p$region[[v]][2]))
      }, character(1)), collapse = " and ")
    if (p$complement) reg <- sprintf("not (%s)", reg)
    cat(sprintf("  Path \"%s\": %s\n", names(x$paths)[k], reg))
    tst <- vapply(names(p$tests), function(v) {
      sprintf("%s > %s [%s, mean %s]", v, f(p$tests[[v]]), p$hypothesis[[v]],
              f(x$mean[[v]]))
    }, character(1))
    cat("    Tests: ", paste(tst, collapse = ", "), "\n", sep = "")
    if (!is.null(p$ssr)) {
      cat(sprintf(paste0("    Sample size re-estimation (li2024) from %s: ",
                         "planned %g, interim %g, at most %g\n"),
                  p$interim, p$n, p$ssr$n_interim, p$ssr$n_max))
    } else if (!is.na(p$n)) {
      cat(sprintf("    Sample size: %g\n", p$n))
    }
  }
  invisible(x)
}
