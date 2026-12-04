#' Print the Operating Characteristics over Cutpoints
#'
#' @description
#' Print method for objects created by \code{\link{scan_2in1}}.
#'
#' @param x An object of class \code{scan_2in1}.
#' @param digits Number of decimal places. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
#'                    n = c(18, 36, 60), cutpoint = 0.4,
#'                    cutpoint_scale = "effect")
#' print(scan_2in1(des, method = "exact", test = c("fisher", "boschloo")))
#'
#' @export
print.scan_2in1 <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  r <- x$results
  scale <- if (x$cutpoint_scale == "z") "standardized scale" else
    "effect scale"
  cat(sprintf("Operating characteristics over %d cutpoints (%s, %s)\n",
              length(unique(r$cutpoint)), scale,
              if (x$method == "exact") "exact" else "normal approximation"))
  cat(sprintf("  Cutpoints from %s to %s\n", f(min(r$cutpoint)),
              f(max(r$cutpoint))))
  lab1 <- if (x$method == "exact") "test size" else "type I error rate"
  groups <- if (x$method == "exact") x$test else NA_character_
  for (g in groups) {
    s <- if (is.na(g)) r else r[r$test == g, ]
    head <- if (is.na(g)) "  " else sprintf("  %s: ", .test_name(g))
    cat(sprintf("%spower %s to %s, maximum %s %s\n", head,
                f(min(s$power)), f(max(s$power)), lab1, f(max(s$type1))))
  }
  cat("  All values are in $results; plot() draws them.\n")
  invisible(x)
}
