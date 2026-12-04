#' Line Types of the Plots
#'
#' @description
#' Internal function. Line types of the plot methods, in the order of the
#' colours of \code{.plot_colours()}.
#'
#' @param k Number of line types, at most 6.
#'
#' @return A character vector of \code{k} line types.
#'
#' @keywords internal
#' @noRd
.plot_linetypes <- function(k) {
  types <- c("solid", "dotted", "dashed", "dotdash", "longdash", "twodash")
  if (k > length(types)) {
    stop("At most 6 line types are available.", call. = FALSE)
  }
  types[seq_len(k)]
}
