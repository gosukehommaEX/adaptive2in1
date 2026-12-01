#' Print Estimates after a 2-in-1 Trial
#'
#' @description
#' Print method for objects created by \code{\link{estimate_2in1}}.
#'
#' @param x An object of class \code{estimate_2in1}.
#' @param digits Number of decimal places. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' print(estimate_2in1(des, theta_x = 0.35, theta_final = 0.28))
#'
#' @export
print.estimate_2in1 <- function(x, digits = 4, ...) {
  cat(sprintf("Estimates after the 2-in-1 trial (path: %s, %g%% intervals)\n",
              attr(x, "path"), 100 * attr(x, "conf_level")))
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  num <- c("estimate", "se", "lower", "upper")
  df[num] <- lapply(df[num], function(v) {
    ifelse(is.na(v), "-", formatC(v, format = "f", digits = digits))
  })
  print(df, row.names = FALSE, right = TRUE)
  invisible(x)
}
