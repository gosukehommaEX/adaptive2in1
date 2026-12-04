#' Print a Path of a General Design
#'
#' @description
#' Print method for objects created by \code{\link{path_kin1}}.
#'
#' @param x An object of class \code{path_kin1}.
#' @param digits Number of decimal places of the limits and boundaries. The
#'   default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' path_kin1(region = list(X = c(1.5, Inf)), tests = c(Z = qnorm(0.975)),
#'           n = 600)
#'
#' @export
print.path_kin1 <- function(x, digits = 4, ...) {
  f <- function(v) {
    ifelse(is.na(v), "NA",
           ifelse(is.finite(v), formatC(v, format = "f", digits = digits),
                  ifelse(v > 0, "Inf", "-Inf")))
  }
  cat("Path of a general design (path_kin1)\n")
  reg <- if (length(x$region) == 0L) "always" else
    paste(vapply(names(x$region), function(v) {
      sprintf("%s in [%s, %s)", v, f(x$region[[v]][1]), f(x$region[[v]][2]))
    }, character(1)), collapse = " and ")
  if (x$complement) reg <- sprintf("not (%s)", reg)
  cat(sprintf("  Region: %s\n", reg))
  tst <- vapply(names(x$tests), function(v) {
    sprintf("%s > %s [%s]", v, f(x$tests[[v]]), x$hypothesis[[v]])
  }, character(1))
  cat("  Tests: ", paste(tst, collapse = ", "), "\n", sep = "")
  if (anyNA(x$tests)) {
    cat("  Boundaries NA: set by the graph of design_kin1()\n")
  }
  if (!is.null(x$ssr)) {
    cat(sprintf(paste0("  Sample size re-estimation (li2024) from %s: ",
                       "planned %g, interim %g, at most %g\n"),
                x$interim, x$n, x$ssr$n_interim, x$ssr$n_max))
  } else if (!is.na(x$n)) {
    cat(sprintf("  Sample size: %g\n", x$n))
  }
  invisible(x)
}
