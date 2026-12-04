#' Plot the Full Data Strategy over the Cutpoint
#'
#' @description
#' Plot method for objects created by \code{\link{fulldata_2in1}}. Without
#' \code{null}, the probability of expansion and the power against the
#' cutpoint. With \code{null}, the result of the same cutpoints under the
#' null hypothesis, the ROC curve of Bai and Deng (2023): the probability of
#' expansion under the alternative hypothesis (\code{x}) against that under
#' the null hypothesis (\code{null}), one point per cutpoint.
#'
#' @param x An object of class \code{fulldata_2in1}.
#' @param null \code{NULL} (the default) or an object of class
#'   \code{fulldata_2in1} with the same cutpoints, computed under the null
#'   hypothesis.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. In the ROC curve, the dashed line is the
#'   diagonal, on which the decision does not separate the two hypotheses.
#'
#' @references
#' Bai X, Deng Q (2023). Incorporating intermediate endpoint in two-stage
#' design decision making. Statistics in Biopharmaceutical Research, 15(3),
#' 510-518. \doi{10.1080/19466315.2022.2108134}
#'
#' @examples
#' bai <- function(delta) {
#'   design_2in1(y = endpoint_continuous(delta = delta),
#'               x = endpoint_continuous(delta = 0.3),
#'               n = c(90, 120, 200), cutpoint = 0.3,
#'               alpha = c(0.15, 0.05), endpoint_corr = c(xy = 0.6),
#'               cutpoint_scale = "effect")
#' }
#' cuts <- seq(0, 0.6, by = 0.05)
#' alt <- fulldata_2in1(bai(0.4), n_final = 60, cutpoint = cuts,
#'                      nsim = 1000, seed = 1)
#' h0 <- fulldata_2in1(bai(0), n_final = 60, cutpoint = cuts, nsim = 1000,
#'                     seed = 2)
#' plot(alt)
#' plot(alt, null = h0)
#'
#' @importFrom ggplot2 .data
#' @export
plot.fulldata_2in1 <- function(x, null = NULL, ...) {
  r <- x$results
  if (is.null(null)) {
    lab <- c("Probability of expansion", "Power")
    d <- data.frame(cutpoint = rep(r$cutpoint, 2),
                    value = c(r$prob_expand, r$power),
                    what = factor(rep(lab, each = nrow(r)), levels = lab))
    return(
      ggplot2::ggplot(d, ggplot2::aes(x = .data$cutpoint, y = .data$value,
                                      colour = .data$what,
                                      linetype = .data$what)) +
        ggplot2::geom_line(linewidth = 0.7) +
        ggplot2::scale_colour_manual(values = .plot_colours(2),
                                     name = NULL) +
        ggplot2::scale_linetype_manual(values = .plot_linetypes(2),
                                       name = NULL) +
        ggplot2::labs(x = "Cutpoint (difference in means of Y)",
                      y = "Probability") +
        ggplot2::theme_bw() +
        ggplot2::theme(legend.position = "bottom")
    )
  }
  if (!inherits(null, "fulldata_2in1")) {
    stop("'null' must be created by fulldata_2in1().", call. = FALSE)
  }
  r0 <- null$results
  if (nrow(r0) != nrow(r) ||
      max(abs(r0$cutpoint - r$cutpoint)) > 1e-12) {
    stop("'x' and 'null' must have the same cutpoints.", call. = FALSE)
  }
  d <- data.frame(fpr = r0$prob_expand, tpr = r$prob_expand,
                  cutpoint = r$cutpoint)
  d <- d[order(d$cutpoint, decreasing = TRUE), ]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$fpr, y = .data$tpr)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                         colour = "grey50") +
    ggplot2::geom_path(linewidth = 0.7, colour = .plot_colours(1)) +
    ggplot2::geom_point(size = 1.5, colour = .plot_colours(1)) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Probability of expansion under the null hypothesis",
                  y = paste("Probability of expansion under the",
                            "alternative hypothesis")) +
    ggplot2::theme_bw()
}
