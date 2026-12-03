#' Print a Graph
#'
#' @description
#' Print method for objects created by \code{\link{graph_2in1}}.
#'
#' @param x An object of class \code{graph_2in1}.
#' @param digits Number of decimal places of the weights. The default is 4.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(graph_2in1(weights = c(PFS = 0.5, OS = 0.5),
#'                  transitions = rbind(c(0, 1), c(1, 0))))
#'
#' @export
print.graph_2in1 <- function(x, digits = 4, ...) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  cat(sprintf("Graph of a sequentially rejective test (alpha = %s)\n",
              format(x$alpha)))
  cat("  Weights:", paste(sprintf("%s %s", names(x$weights), f(x$weights)),
                          collapse = ", "), "\n")
  tr <- which(x$transitions > 0, arr.ind = TRUE)
  if (nrow(tr) == 0L) {
    cat("  Transitions: none\n")
  } else {
    tr <- tr[order(tr[, 1], tr[, 2]), , drop = FALSE]
    cat("  Transitions:", paste(sprintf("%s -> %s %s",
                                        rownames(x$transitions)[tr[, 1]],
                                        colnames(x$transitions)[tr[, 2]],
                                        f(x$transitions[tr])),
                                collapse = ", "), "\n")
  }
  invisible(x)
}
