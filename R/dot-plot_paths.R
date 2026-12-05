#' Bar Chart of the Paths of a Design
#'
#' @description
#' Internal function used by the plot methods of \code{oc_2in1} and
#' \code{oc_kin1}: one bar per path with the probability of taking the path,
#' split into the probability of taking it and rejecting and of taking it
#' without rejecting.
#'
#' @param path Character vector of the path labels, in the order of the
#'   bars.
#' @param prob Probabilities of taking the paths.
#' @param reject Probabilities of taking the paths and rejecting.
#' @param subtitle Subtitle of the plot.
#'
#' @return A \code{ggplot} object.
#'
#' @importFrom ggplot2 .data
#' @keywords internal
#' @noRd
.plot_paths <- function(path, prob, reject, subtitle) {
  outcome <- c("Rejected", "Not rejected")
  d <- data.frame(path = factor(rep(path, 2), levels = path),
                  outcome = factor(rep(outcome, each = length(path)),
                                   levels = rev(outcome)),
                  prob = c(reject, prob - reject))
  top <- data.frame(path = factor(path, levels = path), prob = prob,
                    label = formatC(prob, format = "f", digits = 3))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$path, y = .data$prob)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$outcome), width = 0.6) +
    ggplot2::geom_text(data = top, ggplot2::aes(label = .data$label),
                       vjust = -0.5, size = 3.5) +
    ggplot2::scale_fill_manual(
      values = c("Rejected" = .plot_colours(1),
                 "Not rejected" = "#CCD3D9"),
      breaks = outcome, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1.08),
                                breaks = seq(0, 1, by = 0.25)) +
    ggplot2::labs(x = NULL, y = "Probability", subtitle = subtitle) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
}
