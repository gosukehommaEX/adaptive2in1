#' Plot the Benefit-Cost Ratio over the Cutpoint
#'
#' @description
#' Plot method for objects created by \code{\link{bcr_2in1}}: the
#' benefit-cost ratio (BCR) against the cutpoint, with the cutpoint that
#' maximizes it (Sun et al., 2020).
#'
#' @param x An object of class \code{bcr_2in1}.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. The point and the dashed line mark the
#'   optimal cutpoint.
#'
#' @references
#' Sun LZ, Li W, Chen C, Zhao J (2020). Advanced utilization of
#' intermediate endpoints for making optimized cost-effective decisions in
#' seamless Phase II/III oncology trials. Statistics in Biopharmaceutical
#' Research, 12(2), 224-233. \doi{10.1080/19466315.2019.1665578}
#'
#' @examples
#' sun <- function(p_trt, hr) {
#'   design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
#'               z = endpoint_tte(hr = hr), n = c(80, 240, 460),
#'               cutpoint = 0.1, cutpoint_scale = "effect",
#'               stat_corr = c(xy = sqrt(80 / 240), xz = 0))
#' }
#' plot(bcr_2in1(list(alternative = sun(0.5, 0.74), null = sun(0.3, 1)),
#'               prior = c(0.5, 0.5), cutpoint = seq(-0.1, 0.3, by = 0.01)))
#'
#' @importFrom ggplot2 .data
#' @export
plot.bcr_2in1 <- function(x, ...) {
  r <- x$results
  o <- x$optimum
  ggplot2::ggplot(r, ggplot2::aes(x = .data$cutpoint, y = .data$bcr)) +
    ggplot2::geom_vline(xintercept = o$cutpoint, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.7, colour = .plot_colours(1)) +
    ggplot2::geom_point(data = o, size = 2.5,
                        colour = .plot_colours(2)[2]) +
    ggplot2::labs(x = "Cutpoint", y = "Benefit-cost ratio",
                  subtitle = sprintf("Optimal cutpoint %s, BCR %s",
                                     formatC(o$cutpoint, format = "f",
                                             digits = 3),
                                     formatC(o$bcr, format = "g",
                                             digits = 4))) +
    ggplot2::theme_bw()
}
