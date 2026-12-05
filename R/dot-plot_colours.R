#' Colours of the Plots
#'
#' @description
#' Internal function. Colours of the plot methods, taken from the package
#' logo (slate, teal and blue-grey) and extended with three further colours
#' (amber, rose and purple) that stay distinct under colour vision
#' deficiency.
#'
#' @param k Number of colours, at most 6.
#'
#' @return A character vector of \code{k} colours.
#'
#' @keywords internal
#' @noRd
.plot_colours <- function(k) {
  cols <- c("#334E68", "#0F9D8A", "#7B93AD", "#C98320", "#B5485D",
            "#6C5B9E")
  if (k > length(cols)) {
    stop("At most 6 colours are available.", call. = FALSE)
  }
  cols[seq_len(k)]
}
