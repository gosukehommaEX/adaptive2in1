#' Colours of the Plots
#'
#' @description
#' Internal function. Colours of the plot methods, taken from the package
#' logo (navy, orange and grey) and extended with three further colours.
#'
#' @param k Number of colours, at most 6.
#'
#' @return A character vector of \code{k} colours.
#'
#' @keywords internal
#' @noRd
.plot_colours <- function(k) {
  cols <- c("#1B2A49", "#D2522F", "#6E7787", "#1B6FA8", "#3A8E3A",
            "#8E5BA8")
  if (k > length(cols)) {
    stop("At most 6 colours are available.", call. = FALSE)
  }
  cols[seq_len(k)]
}
